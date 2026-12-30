// num.hpp — exact arithmetic layer: BigInt, rational Q with cached interval,
// interval arithmetic, filtered predicates. No external dependencies.
#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace geonel::exact {

// ---------------------------------------------------------------- BigInt
// How much the big integers have multiplied and divided so far (limbs times limbs): a measure of work that does not
// depend on the machine. boolean() uses it to give the generic engine a budget where another way exists (mixed.hpp).
inline unsigned long long g_bigWork = 0, g_bigBudget = 0;  // (budget 0: none)
// The limbs of a BigInt: up to four of them (128 bits) inside the number itself, more on the heap. Most numbers of the
// kernel are small - coordinates, coefficients of low degree - and with a std::vector each of them cost an allocation:
// measured 2026-12-02, 40 to 50% of the time of a Boolean of two boxes or two cones went into new and free.
// (the part of std::vector<uint32_t> that BigInt uses)
class LimbVec {
 public:
  LimbVec() : p_(in_) {}
  explicit LimbVec(size_t n, uint32_t v = 0) : p_(in_) { grow(n); n_ = (uint32_t)n; for (size_t i = 0; i < n; ++i) p_[i] = v; }
  LimbVec(const LimbVec& o) : p_(in_) { grow(o.n_); n_ = o.n_; for (uint32_t i = 0; i < n_; ++i) p_[i] = o.p_[i]; }
  LimbVec(LimbVec&& o) noexcept : p_(in_) { take(o); }
  LimbVec& operator=(const LimbVec& o) { if (this != &o) { grow(o.n_); n_ = o.n_; for (uint32_t i = 0; i < n_; ++i) p_[i] = o.p_[i]; } return *this; }
  LimbVec& operator=(LimbVec&& o) noexcept { if (this != &o) { if (p_ != in_) delete[] p_; p_ = in_; cap_ = K; n_ = 0; take(o); } return *this; }
  ~LimbVec() { if (p_ != in_) delete[] p_; }
  size_t size() const { return n_; }
  bool empty() const { return n_ == 0; }
  uint32_t& operator[](size_t i) { return p_[i]; }
  const uint32_t& operator[](size_t i) const { return p_[i]; }
  uint32_t& back() { return p_[n_ - 1]; }
  const uint32_t& back() const { return p_[n_ - 1]; }
  void push_back(uint32_t v) { grow((size_t)n_ + 1); p_[n_++] = v; }
  void pop_back() { --n_; }
  void clear() { n_ = 0; }
  void assign(size_t n, uint32_t v) { n_ = 0; grow(n); n_ = (uint32_t)n; for (size_t i = 0; i < n; ++i) p_[i] = v; }
  uint32_t* begin() { return p_; }
  uint32_t* end() { return p_ + n_; }
  const uint32_t* begin() const { return p_; }
  const uint32_t* end() const { return p_ + n_; }
  friend bool operator==(const LimbVec& a, const LimbVec& b) { if (a.n_ != b.n_) return false; for (uint32_t i = 0; i < a.n_; ++i) if (a.p_[i] != b.p_[i]) return false; return true; }
  friend bool operator!=(const LimbVec& a, const LimbVec& b) { return !(a == b); }
 private:
  static const uint32_t K = 4;
  uint32_t n_ = 0, cap_ = K; uint32_t* p_; uint32_t in_[K];
  void grow(size_t c) {
    if (c <= cap_) return;
    const size_t nc = c > 2 * (size_t)cap_ ? c : 2 * (size_t)cap_; uint32_t* q = new uint32_t[nc];
    for (uint32_t i = 0; i < n_; ++i) q[i] = p_[i];
    if (p_ != in_) delete[] p_;
    p_ = q; cap_ = (uint32_t)nc;
  }
  void take(LimbVec& o) {  // (this is empty and inside itself)
    if (o.p_ != o.in_) { p_ = o.p_; cap_ = o.cap_; n_ = o.n_; o.p_ = o.in_; o.cap_ = K; }
    else { n_ = o.n_; for (uint32_t i = 0; i < n_; ++i) in_[i] = o.in_[i]; }
    o.n_ = 0;
  }
};
class BigInt {
 public:
  using V = LimbVec;
  BigInt() {}
  BigInt(long long x) {
    neg_ = x < 0;
    uint64_t u = neg_ ? 0 - (uint64_t)x : (uint64_t)x;
    while (u) { m_.push_back((uint32_t)u); u >>= 32; }
  }
  static BigInt pow2(unsigned k) {
    BigInt r; r.m_.assign(k / 32 + 1, 0); r.m_[k / 32] = 1u << (k % 32); return r;
  }
  bool isZero() const { return m_.empty(); }
  bool isOne() const { return !neg_ && m_.size() == 1 && m_[0] == 1; }
  int sign() const { return m_.empty() ? 0 : (neg_ ? -1 : 1); }
  BigInt operator-() const { BigInt r = *this; if (!r.m_.empty()) r.neg_ = !r.neg_; return r; }

  friend BigInt operator+(const BigInt& a, const BigInt& b) {
    BigInt r;
    if (a.neg_ == b.neg_) { r.m_ = addM(a.m_, b.m_); r.neg_ = a.neg_; }
    else {
      int c = cmpM(a.m_, b.m_);
      if (c == 0) return r;
      if (c > 0) { r.m_ = subM(a.m_, b.m_); r.neg_ = a.neg_; }
      else { r.m_ = subM(b.m_, a.m_); r.neg_ = b.neg_; }
    }
    r.trim(); return r;
  }
  friend BigInt operator-(const BigInt& a, const BigInt& b) { return a + (-b); }
  friend BigInt operator*(const BigInt& a, const BigInt& b) {
    g_bigWork += (unsigned long long)a.m_.size() * b.m_.size();
    BigInt r; r.m_ = mulM(a.m_, b.m_); r.neg_ = a.neg_ != b.neg_; r.trim(); return r;
  }
  // truncated division: a = q*b + r, sign(r) == sign(a)
  static void divMod(const BigInt& a, const BigInt& b, BigInt& q, BigInt& r) {
    if (b.isZero()) throw std::domain_error("BigInt division by zero");
    g_bigWork += (unsigned long long)a.m_.size() * b.m_.size();
    V qm, rm; divModM(a.m_, b.m_, qm, rm);
    q.m_ = std::move(qm); q.neg_ = a.neg_ != b.neg_; q.trim();
    r.m_ = std::move(rm); r.neg_ = a.neg_; r.trim();
  }
  friend BigInt operator/(const BigInt& a, const BigInt& b) { BigInt q, r; divMod(a, b, q, r); return q; }
  friend BigInt operator%(const BigInt& a, const BigInt& b) { BigInt q, r; divMod(a, b, q, r); return r; }
  friend int cmp(const BigInt& a, const BigInt& b) {
    if (a.neg_ != b.neg_) return a.neg_ ? -1 : 1;
    int c = cmpM(a.m_, b.m_);
    return a.neg_ ? -c : c;
  }
  friend bool operator==(const BigInt& a, const BigInt& b) { return a.neg_ == b.neg_ && a.m_ == b.m_; }
  friend bool operator!=(const BigInt& a, const BigInt& b) { return !(a == b); }
  // Lehmer's gcd: simulates many Euclid steps on the leading 61 bits, so the
  // number of multi-limb divisions drops by an order of magnitude.
  static BigInt gcd(BigInt a, BigInt b) {
    a.neg_ = false; b.neg_ = false;
    if (cmpM(a.m_, b.m_) < 0) std::swap(a, b);
    while (b.m_.size() > 2) {
      size_t sh = a.bitLen() - 61;
      int64_t ah = (int64_t)shr64(a.m_, sh), bh = (int64_t)shr64(b.m_, sh);
      int64_t A = 1, B = 0, C = 0, D = 1;
      for (;;) {
        if (bh + C <= 0 || bh + D <= 0) break;
        int64_t q = (ah + A) / (bh + C), q2 = (ah + B) / (bh + D);
        if (q != q2) break;
        int64_t T = A - q * C; A = C; C = T;
        T = B - q * D; B = D; D = T;
        T = ah - q * bh; ah = bh; bh = T;
      }
      if (B == 0) { BigInt r = a % b; a = std::move(b); b = std::move(r); }
      else {
        V na, nb; lincomb(a.m_, A, b.m_, B, na); lincomb(a.m_, C, b.m_, D, nb);  // the transform is unimodular, so the gcd is preserved
        a.m_ = std::move(na); b.m_ = std::move(nb);
        if (cmpM(a.m_, b.m_) < 0) std::swap(a, b);
      }
    }
    if (b.isZero()) return a;
    if (a.m_.size() > 2) { BigInt r = a % b; a = std::move(b); b = std::move(r); }
    uint64_t x = a.u64(), y = b.u64();
    while (y) { uint64_t t = x % y; x = y; y = t; }
    BigInt r; if (x) { r.m_.push_back((uint32_t)x); if (x >> 32) r.m_.push_back((uint32_t)(x >> 32)); }
    return r;
  }
  static BigInt gcdEuclid(BigInt a, BigInt b) {  // reference implementation (used by tests)
    a.neg_ = false; b.neg_ = false;
    while (!b.isZero()) { BigInt r = a % b; a = std::move(b); b = std::move(r); }
    return a;
  }
  // value ~= returned * 2^e, relative error of a few ulp
  double approx(long long& e) const {
    size_t n = m_.size();
    if (n == 0) { e = 0; return 0.0; }
    size_t k = n > 3 ? n - 3 : 0;
    double d = 0;
    for (size_t i = n; i-- > k;) d = d * 4294967296.0 + (double)m_[i];
    e = 32 * (long long)k;
    return neg_ ? -d : d;
  }
  std::string str() const {
    if (m_.empty()) return "0";
    V t = m_; std::string s;
    while (!t.empty()) {
      uint64_t rem = 0;
      for (size_t i = t.size(); i-- > 0;) {
        uint64_t cur = (rem << 32) | t[i];
        t[i] = (uint32_t)(cur / 1000000000u); rem = cur % 1000000000u;
      }
      while (!t.empty() && t.back() == 0) t.pop_back();
      for (int i = 0; i < 9; ++i) { s.push_back((char)('0' + rem % 10)); rem /= 10; if (t.empty() && rem == 0) break; }
    }
    if (neg_) s.push_back('-');
    std::reverse(s.begin(), s.end());
    return s;
  }
  size_t limbs() const { return m_.size(); }
  size_t bitLen() const { return m_.empty() ? 0 : 32 * m_.size() - __builtin_clz(m_.back()); }

 private:
  V m_;  // little-endian magnitude, no leading zero limbs
  bool neg_ = false;
  uint64_t u64() const { return m_.empty() ? 0 : (m_.size() == 1 ? m_[0] : ((uint64_t)m_[1] << 32) | m_[0]); }
  // |x*X + y*Y| for magnitudes x, y and signed 64-bit cofactors, in one pass
  static void lincomb(const V& x, int64_t X, const V& y, int64_t Y, V& out) {
    size_t n = std::max(x.size(), y.size()); out.assign(n + 3, 0);
    __int128 carry = 0;
    for (size_t i = 0; i < n + 3; ++i) {
      __int128 t = carry;
      if (i < x.size()) t += (__int128)X * x[i];
      if (i < y.size()) t += (__int128)Y * y[i];
      out[i] = (uint32_t)(t & 0xffffffffu); carry = t >> 32;  // arithmetic shift: floor division
    }
    if (carry < 0) {  // negative result: two's complement negate
      uint64_t c = 1;
      for (size_t i = 0; i < out.size(); ++i) { uint64_t t = (uint64_t)(uint32_t)~out[i] + c; out[i] = (uint32_t)t; c = t >> 32; }
    }
    while (!out.empty() && out.back() == 0) out.pop_back();
  }
  static uint64_t shr64(const V& v, size_t sh) {  // low 64 bits of (v >> sh)
    size_t w = sh / 32, o = sh % 32; uint64_t r = 0;
    for (int k = 2; k >= 0; --k) {
      uint64_t limb = w + k < v.size() ? v[w + k] : 0;
      if (k == 2) r = o ? limb << (64 - o) : 0;
      else if (k == 1) r |= o ? limb << (32 - o) : limb << 32;
      else r |= limb >> o;
    }
    return r;
  }
  void trim() { while (!m_.empty() && m_.back() == 0) m_.pop_back(); if (m_.empty()) neg_ = false; }
  static int cmpM(const V& a, const V& b) {
    if (a.size() != b.size()) return a.size() < b.size() ? -1 : 1;
    for (size_t i = a.size(); i-- > 0;) if (a[i] != b[i]) return a[i] < b[i] ? -1 : 1;
    return 0;
  }
  static V addM(const V& a, const V& b) {
    const V& x = a.size() >= b.size() ? a : b; const V& y = a.size() >= b.size() ? b : a;
    V r(x.size() + 1); uint64_t c = 0;
    for (size_t i = 0; i < x.size(); ++i) {
      uint64_t s = (uint64_t)x[i] + (i < y.size() ? y[i] : 0) + c;
      r[i] = (uint32_t)s; c = s >> 32;
    }
    r[x.size()] = (uint32_t)c; return r;
  }
  static V subM(const V& a, const V& b) {  // requires a >= b
    V r(a.size()); int64_t br = 0;
    for (size_t i = 0; i < a.size(); ++i) {
      int64_t t = (int64_t)a[i] - br - (i < b.size() ? (int64_t)b[i] : 0);
      br = t < 0; r[i] = (uint32_t)t;
    }
    return r;
  }
  static V mulM(const V& a, const V& b) {
    if (a.empty() || b.empty()) return {};
    V r(a.size() + b.size(), 0);
    for (size_t i = 0; i < a.size(); ++i) {
      uint64_t c = 0;
      for (size_t j = 0; j < b.size(); ++j) {
        uint64_t cur = (uint64_t)r[i + j] + (uint64_t)a[i] * b[j] + c;
        r[i + j] = (uint32_t)cur; c = cur >> 32;
      }
      r[i + b.size()] = (uint32_t)c;
    }
    return r;
  }
  static void divModM(const V& a, const V& b, V& q, V& r) {  // Knuth algorithm D
    if (cmpM(a, b) < 0) { q.clear(); r = a; return; }
    if (b.size() == 1) {
      uint64_t rem = 0; q.assign(a.size(), 0);
      for (size_t i = a.size(); i-- > 0;) {
        uint64_t cur = (rem << 32) | a[i]; q[i] = (uint32_t)(cur / b[0]); rem = cur % b[0];
      }
      r.clear(); if (rem) r.push_back((uint32_t)rem);
      return;
    }
    const uint64_t B = 1ull << 32;
    int s = __builtin_clz(b.back());
    size_t n = b.size(), m = a.size() - n;
    V u(a.size() + 1), v(n);
    for (size_t i = n - 1; i > 0; --i) v[i] = (b[i] << s) | (s ? b[i - 1] >> (32 - s) : 0);
    v[0] = b[0] << s;
    u[a.size()] = s ? a.back() >> (32 - s) : 0;
    for (size_t i = a.size() - 1; i > 0; --i) u[i] = (a[i] << s) | (s ? a[i - 1] >> (32 - s) : 0);
    u[0] = a[0] << s;
    q.assign(m + 1, 0);
    for (size_t j = m + 1; j-- > 0;) {
      uint64_t num = ((uint64_t)u[j + n] << 32) | u[j + n - 1];
      uint64_t qh = num / v[n - 1], rh = num % v[n - 1];
      while (qh >= B || qh * v[n - 2] > ((rh << 32) | u[j + n - 2])) {
        --qh; rh += v[n - 1]; if (rh >= B) break;
      }
      int64_t br = 0; uint64_t c = 0;
      for (size_t i = 0; i < n; ++i) {
        uint64_t p = qh * v[i] + c; c = p >> 32;
        int64_t t = (int64_t)u[i + j] - br - (int64_t)(p & 0xffffffffu);
        u[i + j] = (uint32_t)t; br = t < 0;
      }
      int64_t t = (int64_t)u[j + n] - br - (int64_t)c;
      u[j + n] = (uint32_t)t;
      if (t < 0) {
        --qh; uint64_t cc = 0;
        for (size_t i = 0; i < n; ++i) {
          uint64_t s2 = (uint64_t)u[i + j] + v[i] + cc; u[i + j] = (uint32_t)s2; cc = s2 >> 32;
        }
        u[j + n] += (uint32_t)cc;
      }
      q[j] = (uint32_t)qh;
    }
    r.assign(n, 0);
    for (size_t i = 0; i < n; ++i) r[i] = (u[i] >> s) | (s ? (uint32_t)((uint64_t)u[i + 1] << (32 - s)) : 0);
  }
};

// ---------------------------------------------------------------- stats
struct PredStats { unsigned long long fast = 0, exact = 0; };
inline PredStats g_pred;

// ---------------------------------------------------------------- Q
// Exact rational, always normalized (gcd 1, den > 0), with a cached double
// interval [lo,hi] that is guaranteed to contain the exact value.
struct Q {
  BigInt n, d{1};
  double lo = 0, hi = 0;
  Q() {}
  Q(int v) : n(v) { refresh(); }
  Q(long long v) : n(v) { refresh(); }
  Q(double) = delete;  // use Q::fromDouble (exact) explicitly
  Q(BigInt nn, BigInt dd) : n(std::move(nn)), d(std::move(dd)) { normalize(); }
  static Q fromDouble(double x) {  // exact: every finite double is a rational
    if (!std::isfinite(x)) throw std::domain_error("Q::fromDouble: non-finite");
    if (x == 0) return Q();
    int e; double f = std::frexp(x, &e);
    long long mant = (long long)std::ldexp(f, 53); e -= 53;
    if (e >= 0) return Q(BigInt(mant) * BigInt::pow2((unsigned)e), BigInt(1));
    return Q(BigInt(mant), BigInt::pow2((unsigned)(-e)));
  }
  static Q half() { return Q(BigInt(1), BigInt(2)); }
  int sign() const { return n.sign(); }
  double toDouble() const {
    if (std::isfinite(lo) && std::isfinite(hi)) return 0.5 * (lo + hi);
    return 0.0;
  }
  std::string str() const { return d.isOne() ? n.str() : n.str() + "/" + d.str(); }
  Q operator-() const { Q r = *this; r.n = -r.n; r.lo = -hi; r.hi = -lo; return r; }

  // Knuth 4.5.1: keep the gcds small instead of reducing the full products
  friend Q operator+(const Q& a, const Q& b) { return addSub(a, b, false); }
  friend Q operator-(const Q& a, const Q& b) { return addSub(a, b, true); }
  friend Q operator*(const Q& a, const Q& b) {
    if (a.n.isZero() || b.n.isZero()) return Q();
    if (a.d.isOne() && b.d.isOne()) return raw(a.n * b.n);
    BigInt g1 = BigInt::gcd(a.n, b.d), g2 = BigInt::gcd(b.n, a.d);
    return raw((g1.isOne() ? a.n : a.n / g1) * (g2.isOne() ? b.n : b.n / g2), (g2.isOne() ? a.d : a.d / g2) * (g1.isOne() ? b.d : b.d / g1));
  }
  friend Q operator/(const Q& a, const Q& b) {
    if (b.n.isZero()) throw std::domain_error("Q division by zero");
    Q r; r.n = b.n.sign() < 0 ? -b.d : b.d; r.d = b.n.sign() < 0 ? -b.n : b.n; r.lo = 0; r.hi = 0;  // reciprocal (only n, d are used below)
    return a * r;
  }

 private:
  static Q raw(BigInt nn) { Q r; r.n = std::move(nn); r.refresh(); return r; }
  static Q raw(BigInt nn, BigInt dd) { Q r; r.n = std::move(nn); r.d = std::move(dd); r.refresh(); return r; }  // already in lowest terms, dd > 0
  static Q addSub(const Q& a, const Q& b, bool sub) {
    if (a.d.isOne() && b.d.isOne()) return raw(sub ? a.n - b.n : a.n + b.n);
    if (a.d == b.d) return Q(sub ? a.n - b.n : a.n + b.n, a.d);
    BigInt g = BigInt::gcd(a.d, b.d);
    if (g.isOne()) { BigInt x = a.n * b.d, y = b.n * a.d; BigInt nn = sub ? x - y : x + y; return nn.isZero() ? Q() : raw(std::move(nn), a.d * b.d); }
    BigInt da = a.d / g, db = b.d / g, x = a.n * db, y = b.n * da;
    BigInt nn = sub ? x - y : x + y;
    if (nn.isZero()) return Q();
    BigInt g2 = BigInt::gcd(nn, g);
    if (g2.isOne()) return raw(std::move(nn), da * b.d);
    return raw(nn / g2, da * (b.d / g2));
  }
  void normalize() {
    if (d.sign() < 0) { n = -n; d = -d; }
    if (n.isZero()) { d = BigInt(1); }
    else if (!d.isOne()) {
      BigInt g = BigInt::gcd(n, d);
      if (!g.isOne()) { n = n / g; d = d / g; }
    }
    refresh();
  }
  void refresh() {
    if (n.isZero()) { lo = hi = 0; return; }
    long long en, ed; double a = n.approx(en), b = d.approx(ed);
    long long de = en - ed;
    double x = (de > 4000 || de < -4000) ? std::numeric_limits<double>::infinity() : std::ldexp(a / b, (int)de);
    double ax = std::fabs(x);
    if (!(ax > 1e-290 && ax < 1e290)) {
      lo = -std::numeric_limits<double>::infinity(); hi = std::numeric_limits<double>::infinity(); return;
    }
    double w = ax * 1e-13; lo = x - w; hi = x + w;
  }
};

inline int cmp(const Q& a, const Q& b) {
  if (a.hi < b.lo) { ++g_pred.fast; return -1; }
  if (a.lo > b.hi) { ++g_pred.fast; return 1; }
  ++g_pred.exact;
  if (a.n == b.n && a.d == b.d) return 0;
  if (a.d == b.d) return cmp(a.n, b.n);
  return cmp(a.n * b.d, b.n * a.d);
}
inline bool operator<(const Q& a, const Q& b) { return cmp(a, b) < 0; }
inline bool operator>(const Q& a, const Q& b) { return cmp(a, b) > 0; }
inline bool operator<=(const Q& a, const Q& b) { return cmp(a, b) <= 0; }
inline bool operator>=(const Q& a, const Q& b) { return cmp(a, b) >= 0; }
inline bool operator==(const Q& a, const Q& b) { return cmp(a, b) == 0; }
inline bool operator!=(const Q& a, const Q& b) { return cmp(a, b) != 0; }

// ---------------------------------------------------------------- Interval
struct Iv { double lo, hi; };
inline Iv iv(const Q& q) { return {q.lo, q.hi}; }
inline Iv ivAll() { return {-std::numeric_limits<double>::infinity(), std::numeric_limits<double>::infinity()}; }
inline bool fin(const Iv& a) { return std::isfinite(a.lo) && std::isfinite(a.hi); }
inline double dn(double x) { return std::nextafter(x, -std::numeric_limits<double>::infinity()); }
inline double up(double x) { return std::nextafter(x, std::numeric_limits<double>::infinity()); }
inline Iv operator+(const Iv& a, const Iv& b) { if (!fin(a) || !fin(b)) return ivAll(); return {dn(a.lo + b.lo), up(a.hi + b.hi)}; }
inline Iv operator-(const Iv& a, const Iv& b) { if (!fin(a) || !fin(b)) return ivAll(); return {dn(a.lo - b.hi), up(a.hi - b.lo)}; }
inline Iv operator*(const Iv& a, const Iv& b) {
  if (!fin(a) || !fin(b)) return ivAll();
  double p1 = a.lo * b.lo, p2 = a.lo * b.hi, p3 = a.hi * b.lo, p4 = a.hi * b.hi;
  return {dn(std::min(std::min(p1, p2), std::min(p3, p4))), up(std::max(std::max(p1, p2), std::max(p3, p4)))};
}
inline Iv operator/(const Iv& a, const Iv& b) {
  if (!fin(a) || !fin(b) || !(b.lo > 0 || b.hi < 0)) return ivAll();
  Iv r{dn(1.0 / b.hi), up(1.0 / b.lo)};
  return a * r;
}
// three-valued sign: -1, +1, or 2 = "cannot decide" (0 is never certified here)
inline int sgn(const Iv& a) { if (a.lo > 0) return 1; if (a.hi < 0) return -1; return 2; }

// ---------------------------------------------------------------- predicates
// sign of (b-a) x (c-a); interval filter first, exact fallback.
inline int orient2d(const Q& ax, const Q& ay, const Q& bx, const Q& by, const Q& cx, const Q& cy) {
  Iv r = (iv(bx) - iv(ax)) * (iv(cy) - iv(ay)) - (iv(by) - iv(ay)) * (iv(cx) - iv(ax));
  int s = sgn(r);
  if (s != 2) { ++g_pred.fast; return s; }
  ++g_pred.exact;
  return ((bx - ax) * (cy - ay) - (by - ay) * (cx - ax)).sign();
}

// A short dyadic rational strictly between x and y (x < y), if one is found.
inline bool pickBetween(double x, double y, Q& out) {
  if (!(std::isfinite(x) && std::isfinite(y) && x < y)) return false;
  double w = y - x;
  if (!(w > 0) || !std::isfinite(w)) return false;
  int e; std::frexp(w, &e);
  double step = std::ldexp(1.0, e - 2);  // step <= w/2
  double q = std::floor(x / step);
  if (std::fabs(q) < 4e15) {
    double m = (q + 1) * step;
    if (m > x && m < y) { out = Q::fromDouble(m); return true; }
  }
  double m = x + w / 2;
  if (m > x && m < y) { out = Q::fromDouble(m); return true; }
  return false;
}

}  // namespace geonel::exact
