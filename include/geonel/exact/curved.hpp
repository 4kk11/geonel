// curved.hpp — stage 1 of curved-surface support.
//
//  * Poly / Sturm sequences over Q, exact real-root isolation
//  * AlgReal: a real algebraic number (root of a rational polynomial with an
//    isolating interval) with exact comparison — no tolerance anywhere
//  * Cylinder, exact plane x cylinder classification (empty / tangent line /
//    two lines / circle / ellipse) with exact rational invariants
//  * exact line x cylinder intersection parameters
//  * conicInFace: the arcs of (face plane ∩ cylinder) that lie inside a planar
//    B-rep face, with exact combinatorics (crossings, tangencies, vertices on
//    the cylinder). This is the intersection + trimming step of a Boolean.
#pragma once
#include <map>
#include <array>
#include "brep.hpp"
#include <memory>

namespace geonel::exact {
// The budget of work boolean() gives the generic engine where another way exists (num.hpp, g_bigBudget; mixed.hpp):
// checked where nothing is half done - before a system is solved, and while the roots of one polynomial are told
// apart (only local values there).
inline void workCheck() { if (g_bigBudget && g_bigWork > g_bigBudget) throw BoolError("unsupported", "the generic engine's budget of work is used up (another way is tried)"); }

// ---------------------------------------------------------------- polynomials over Q
struct Poly {
  std::vector<Q> c;  // c[i] is the coefficient of x^i
  Poly() {}
  Poly(std::vector<Q> v) : c(std::move(v)) { trim(); }
  void trim() { while (!c.empty() && c.back().sign() == 0) c.pop_back(); }
  int deg() const { return (int)c.size() - 1; }
  Q eval(const Q& x) const { Q r; for (size_t i = c.size(); i-- > 0;) r = r * x + c[i]; return r; }
  // Exact sign of the value at x: a certified interval evaluation first, then integers only (no gcds).
  int signAt(const Q& x) const {
    if (c.empty()) return 0;
    Iv xi = iv(x), r = iv(c.back());
    for (size_t i = c.size() - 1; i-- > 0;) r = r * xi + iv(c[i]);
    int s = sgn(r);
    if (s != 2) return s;
    BigInt N = c.back().n, D = c.back().d;  // value so far = N / D with D > 0, not reduced
    for (size_t i = c.size() - 1; i-- > 0;) {
      N = N * x.n * c[i].d + c[i].n * D * x.d;
      if (i > 0) D = D * x.d * c[i].d;
    }
    return N.sign();
  }
};
// A polynomial as integers over one denominator: products and remainders are computed there, and the fractions are
// reduced once at the end (rational arithmetic term by term takes a gcd for every single operation).
namespace ipoly {
using IP = std::vector<BigInt>;  // coefficients, lowest first
inline bool integral(const Poly& p) { for (const Q& c : p.c) if (!c.d.isOne()) return false; return true; }
inline BigInt split(const Poly& p, IP& n) {  // p = n / (the returned denominator)
  BigInt l(1);
  for (const Q& c : p.c) if (!c.d.isOne()) { const BigInt g = BigInt::gcd(l, c.d); l = l * (g.isOne() ? c.d : c.d / g); }
  n.clear(); n.reserve(p.c.size());
  for (const Q& c : p.c) n.push_back(c.d.isOne() ? (l.isOne() ? c.n : c.n * l) : c.n * (l / c.d));
  return l;
}
inline Poly join(const IP& n, const BigInt& d) {
  std::vector<Q> c; c.reserve(n.size());
  if (d.isOne()) { for (const BigInt& x : n) c.push_back(Q(x, BigInt(1))); return Poly(std::move(c)); }
  BigInt g = d;  // what all coefficients and the denominator have in common goes first, in one pass
  for (const BigInt& x : n) { if (x.isZero()) continue; g = BigInt::gcd(g, x); if (g.isOne()) break; }
  const BigInt d2 = g.isOne() ? d : d / g;
  for (const BigInt& x : n) c.push_back(x.isZero() ? Q() : Q(g.isOne() ? x : x / g, d2));
  return Poly(std::move(c));
}
}  // namespace ipoly
inline Poly operator*(const Poly& a, const Poly& b) {
  if (a.c.empty() || b.c.empty()) return Poly();
  if (a.c.size() < 3 || b.c.size() < 3 || (ipoly::integral(a) && ipoly::integral(b))) {
    std::vector<Q> r(a.c.size() + b.c.size() - 1);
    for (size_t i = 0; i < a.c.size(); ++i) for (size_t j = 0; j < b.c.size(); ++j) r[i + j] = r[i + j] + a.c[i] * b.c[j];
    return Poly(r);
  }
  ipoly::IP x, y; const BigInt dx = ipoly::split(a, x), dy = ipoly::split(b, y);
  ipoly::IP r(x.size() + y.size() - 1);
  for (size_t i = 0; i < x.size(); ++i) { if (x[i].isZero()) continue; for (size_t j = 0; j < y.size(); ++j) if (!y[j].isZero()) r[i + j] = r[i + j] + x[i] * y[j]; }
  return ipoly::join(r, dx * dy);
}
inline Poly operator+(const Poly& a, const Poly& b) {
  std::vector<Q> r(std::max(a.c.size(), b.c.size()));
  for (size_t i = 0; i < r.size(); ++i) r[i] = (i < a.c.size() ? a.c[i] : Q(0)) + (i < b.c.size() ? b.c[i] : Q(0));
  return Poly(r);
}
inline Poly scaled(const Poly& a, const Q& s) { std::vector<Q> r = a.c; for (auto& x : r) x = x * s; return Poly(r); }
inline Poly polyRem(Poly a, const Poly& b) {
  if (a.deg() < b.deg() || a.deg() < 0) return a;
  if (b.deg() <= 1 || a.deg() - b.deg() < 1) {  // (short divisions: term by term)
    while (a.deg() >= b.deg() && a.deg() >= 0) {
      Q f = a.c.back() / b.c.back(); size_t sh = a.c.size() - b.c.size();
      for (size_t i = 0; i < b.c.size(); ++i) a.c[i + sh] = a.c[i + sh] - f * b.c[i];
      a.c.pop_back(); a.trim();
    }
    return a;
  }
  // in integers: every step multiplies the dividend by the leading coefficient of the divisor
  ipoly::IP x, y; BigInt den = ipoly::split(a, x); ipoly::split(b, y);
  const BigInt& lb = y.back(); const bool neg = lb.sign() < 0; const BigInt alb = neg ? -lb : lb;
  while (x.size() >= y.size()) {
    if (x.back().isZero()) { x.pop_back(); continue; }
    const BigInt la = neg ? -x.back() : x.back(); const size_t sh = x.size() - y.size();
    if (!alb.isOne()) { for (size_t i = 0; i + 1 < x.size(); ++i) if (!x[i].isZero()) x[i] = x[i] * alb; den = den * alb; }
    for (size_t i = 0; i + 1 < y.size(); ++i) if (!y[i].isZero()) x[i + sh] = x[i + sh] - la * y[i];
    x.pop_back();
  }
  return ipoly::join(x, den);
}
inline Poly polyDiv(Poly a, const Poly& b) {  // exact quotient
  if (a.deg() < b.deg()) return Poly();
  std::vector<Q> q(a.c.size() - b.c.size() + 1);
  while (a.deg() >= b.deg() && a.deg() >= 0) {
    Q f = a.c.back() / b.c.back(); size_t sh = a.c.size() - b.c.size();
    q[sh] = f;
    for (size_t i = 0; i < b.c.size(); ++i) a.c[i + sh] = a.c[i + sh] - f * b.c[i];
    a.c.pop_back(); a.trim();
  }
  return Poly(q);
}
inline Poly derivative(const Poly& a) {
  std::vector<Q> r;
  for (size_t i = 1; i < a.c.size(); ++i) r.push_back(a.c[i] * Q((long long)i));
  return Poly(r);
}
// ---- integer coefficients: remainder sequences without rational arithmetic (the coefficients stay as short as they can be)
namespace ipoly {
inline void strip(IP& a) {  // divide by the gcd of the coefficients (a positive number: signs stay)
  while (!a.empty() && a.back().isZero()) a.pop_back();
  BigInt g;
  for (const BigInt& c : a) { if (c.isZero()) continue; g = g.isZero() ? (c.sign() < 0 ? -c : c) : BigInt::gcd(g, c); if (g.isOne()) return; }
  if (!g.isZero() && !g.isOne()) for (BigInt& c : a) if (!c.isZero()) c = c / g;
}
// p times a positive rational, with integer coefficients without a common factor
inline IP of(const Poly& p) {
  BigInt l(1);
  for (const Q& c : p.c) if (!c.d.isOne()) { BigInt g = BigInt::gcd(l, c.d); l = l * (g.isOne() ? c.d : c.d / g); }
  IP a; a.reserve(p.c.size());
  for (const Q& c : p.c) a.push_back(c.d.isOne() ? (l.isOne() ? c.n : c.n * l) : c.n * (l / c.d));
  strip(a); return a;
}
inline Poly poly(const IP& a) { std::vector<Q> c; c.reserve(a.size()); for (const BigInt& x : a) c.push_back(Q(x, BigInt(1))); return Poly(std::move(c)); }
// a positive multiple of the remainder of a by b, stripped
inline IP rem(IP a, const IP& b) {
  const BigInt& lb = b.back(); const bool neg = lb.sign() < 0; const BigInt alb = neg ? -lb : lb;
  int since = 0;
  while (a.size() >= b.size()) {
    BigInt la = neg ? -a.back() : a.back(); const size_t sh = a.size() - b.size();
    if (!alb.isOne()) for (size_t i = 0; i + 1 < a.size(); ++i) if (!a[i].isZero()) a[i] = a[i] * alb;
    for (size_t i = 0; i + 1 < b.size(); ++i) if (!b[i].isZero()) a[i + sh] = a[i + sh] - la * b[i];
    a.pop_back();
    while (!a.empty() && a.back().isZero()) a.pop_back();
    if (++since == 4) { strip(a); since = 0; }
  }
  strip(a); return a;
}
}  // namespace ipoly
// p times a positive rational: integer coefficients without a common factor (same roots, same signs, shorter numbers)
inline Poly primitive(const Poly& p) { return p.deg() < 0 ? p : ipoly::poly(ipoly::of(p)); }
inline Poly polyGcd(Poly a, Poly b) {  // monic
  if (a.deg() < 0 || b.deg() < 0) { Poly& r = a.deg() < 0 ? b : a; if (r.deg() >= 0) r = scaled(r, Q(1) / r.c.back()); return r; }
  ipoly::IP x = ipoly::of(a), y = ipoly::of(b);
  if (x.size() < y.size()) std::swap(x, y);
  while (!y.empty()) { ipoly::IP r = ipoly::rem(x, y); x = std::move(y); y = std::move(r); }
  Poly g = ipoly::poly(x);
  return scaled(g, Q(1) / g.c.back());
}
inline Poly squareFree(const Poly& a) {
  Poly g = polyGcd(a, derivative(a));
  return g.deg() >= 1 ? polyDiv(a, g) : a;
}

struct Sturm {
  std::vector<Poly> s;
  explicit Sturm(const Poly& p) {
    if (p.deg() < 0) { s.push_back(p); s.push_back(p); return; }
    std::vector<ipoly::IP> c{ipoly::of(p), ipoly::of(derivative(p))};  // every member times a positive number: the sign changes are the same
    while (c.back().size() >= 2) { ipoly::IP r = ipoly::rem(c[c.size() - 2], c.back()); if (r.empty()) break; for (BigInt& x : r) x = -x; c.push_back(std::move(r)); }
    for (const auto& x : c) s.push_back(ipoly::poly(x));
  }
  int variations(const Q& x) const {
    int v = 0, last = 0;
    for (const auto& q : s) { int sg = q.signAt(x); if (sg != 0) { if (last != 0 && sg != last) ++v; last = sg; } }
    return v;
  }
};

// ---------------------------------------------------------------- real algebraic numbers
// value = a0 + a1 * root, where `root` is one real root of a square-free rational
// polynomial, held with an isolating interval and shared between copies.
// Affine images stay cheap this way, and two numbers built on the same root
// are compared without any polynomial arithmetic.
class AlgReal {
 public:
  AlgReal() {}
  explicit AlgReal(const Q& r) : a0_(r) {}
  bool isRational() const { return !b_ || b_->rat; }  // true only when known to be rational
  // a double interval that contains the value (cheap: no exact arithmetic; may be wide)
  Iv approx() const {
    if (!b_) return iv(a0_);
    if (b_->rat) { const Q v = ratValue(); return iv(v); }
    const Iv xi{b_->lo.lo, b_->hi.hi};
    if (!general()) return iv(a0_) + iv(a1_) * xi;
    Iv r = iv(ext_.c.back());
    for (size_t i = ext_.c.size() - 1; i-- > 0;) r = r * xi + iv(ext_.c[i]);
    return (r * xi + iv(a1_)) * xi + iv(a0_);
  }
  // ---- access for code that moves numbers to another field (bipoly.hpp: withSqrt)
  Poly basePoly() const { return b_->p; }                                   // the polynomial of the root this number is built on (not rational)
  Poly inBase() const { return gpoly(); }                                   // the value as a polynomial in that root
  AlgReal baseRoot() const { AlgReal r; r.b_ = b_; return r; }             // that root itself
  static bool sameBase(const AlgReal& a, const AlgReal& b) { return a.b_ == b.b_; }
  Q lo() const { if (general()) return encl().first; return isRational() ? ratValue() : (a1_.sign() > 0 ? a0_ + a1_ * b_->lo : a0_ + a1_ * b_->hi); }
  Q hi() const { if (general()) return encl().second; return isRational() ? ratValue() : (a1_.sign() > 0 ? a0_ + a1_ * b_->hi : a0_ + a1_ * b_->lo); }

  struct RootLess { bool operator()(const ipoly::IP& a, const ipoly::IP& b) const { if (a.size() != b.size()) return a.size() < b.size(); for (size_t i = a.size(); i-- > 0;) { const int c = (a[i] - b[i]).sign(); if (c) return c < 0; } return false; } };
  typedef std::map<ipoly::IP, std::vector<AlgReal>, RootLess> RootCache;
  static RootCache& rootCache() { static RootCache cache; return cache; }
  // (for a tool: how many polynomials are kept, how long the ends of the isolating intervals of their roots are - the
  //  bits of the two denominators -, and how narrow the narrowest interval is: `digits` binary places, 2^-digits wide)
  static void rootCacheStats(size_t& polys, size_t& rootsN, size_t& maxBits, size_t& sumBits, long long& digits) {
    polys = rootCache().size(); rootsN = maxBits = sumBits = 0; digits = 0;
    for (const auto& kv : rootCache()) for (const AlgReal& r : kv.second) { if (!r.b_ || r.b_->rat) continue; ++rootsN; const size_t b = (size_t)r.b_->lo.d.bitLen() + (size_t)r.b_->hi.d.bitLen(); sumBits += b; if (b > maxBits) maxBits = b;
      const Q w = r.b_->hi - r.b_->lo; const long long dg = (long long)w.d.bitLen() - (long long)w.n.bitLen(); if (dg > digits) digits = dg; }
  }
  // All distinct real roots of p, ascending.
  static std::vector<AlgReal> roots(const Poly& p) {
    if (p.deg() < 0) throw std::domain_error("AlgReal::roots: zero polynomial");
    std::vector<AlgReal> out;
    if (p.deg() == 0) return out;
    // Degree one, and degree two with a square discriminant: the roots are rational numbers, and are given as such
    // (everything is cheaper with them: comparing, substituting, and the cases that code treats apart for rational x).
    if (p.deg() == 1) { out.push_back(AlgReal(Q(0) - p.c[0] / p.c[1])); return out; }
    if (p.deg() == 2) {
      const Q disc = p.c[1] * p.c[1] - Q(4) * p.c[2] * p.c[0];
      if (disc.sign() < 0) return out;
      auto isqrt = [](const BigInt& n, BigInt& r) {
        if (n.isZero()) { r = BigInt(0); return true; }
        unsigned k = 1; while ((BigInt::pow2(2 * k) - n).sign() <= 0) k *= 2;
        BigInt x = BigInt::pow2(k);
        for (;;) { BigInt y = (x + n / x) / BigInt(2); if ((y - x).sign() >= 0) break; x = y; }
        r = x; return (x * x - n).sign() == 0;
      };
      BigInt rn, rd;
      if (isqrt(disc.n, rn) && isqrt(disc.d, rd)) {
        const Q sq(rn, rd), den = Q(2) * p.c[2]; Q r1 = (Q(0) - p.c[1] - sq) / den, r2 = (Q(0) - p.c[1] + sq) / den;
        if (r2 < r1) std::swap(r1, r2);
        out.push_back(AlgReal(r1)); if (r1 < r2) out.push_back(AlgReal(r2));
        return out;
      }
    }
    // The roots of one polynomial are kept: asked for again (the same point reached through another chart or another
    // pair of curves), the numbers come back built on the same roots, and comparing them is then cheap - two equal
    // numbers on different roots can only be told equal through their minimal polynomials.
    RootCache& cache = rootCache();
    ipoly::IP key;
    if (p.deg() >= 3) {
      key = ipoly::of(p); if (key.back().sign() < 0) for (BigInt& x : key) x = -x;
      auto it = cache.find(key);
      if (it != cache.end()) return it->second;
    }
    Poly sf = squareFree(p);
    Q bound(1);
    for (int i = 0; i < sf.deg(); ++i) { Q a = sf.c[i] / sf.c.back(); if (a.sign() < 0) a = -a; if (a + Q(1) > bound) bound = a + Q(1); }
    Sturm st(sf);
    isolate(sf, st, -bound, bound, st.variations(-bound), st.variations(bound), out);
    if (p.deg() >= 3) { if (cache.size() > 4000) cache.clear(); cache.emplace(std::move(key), out); }
    return out;
  }

  void refine() const {  // halves the isolating interval (shared by all copies)
    if (isRational()) return;
    Base& b = *b_;
    Q m = (b.lo + b.hi) * Q::half(); int s = b.p.signAt(m);
    b.known = false;
    if (s == 0) { b.rat = true; b.lo = b.hi = m; }
    else if (s == b.slo) b.lo = m;
    else b.hi = m;
  }
  // width of the isolating interval of the root, relative to its size (the double enclosures of the ends are too wide to tell)
  double relWidth() const { const Q w = b_->hi - b_->lo; return w.toDouble() / std::max(1.0, std::fabs(b_->lo.toDouble())); }
  // Narrows the isolating interval by at least a half, and by much more once the root is well separated (quadratic
  // interval refinement, Abbott): the interval is cut into n parts, the secant through the end values says which part
  // should hold the root, and two exact signs confirm it. Then n is squared; when the guess was wrong, n goes back.
  void tighten() const {
    if (isRational()) return;
    Base& b = *b_;
    if (!b.known) { valueAt(b.p, b.lo, b.vlo); valueAt(b.p, b.hi, b.vhi); b.known = true; }
    double r = b.vhi.m / b.vlo.m; const long long de = b.vhi.e - b.vlo.e;  // value at hi / value at lo: negative
    r = de > 2000 ? -std::numeric_limits<double>::infinity() : de < -2000 ? 0.0 : std::ldexp(r, (int)de);
    const double f = 1.0 / (1.0 - r); const long long n = b.n;
    long long k = std::isfinite(f) ? (long long)std::llround(f * (double)n) : n / 2;
    k = std::max(1LL, std::min(n - 1, k));
    const Q w = b.hi - b.lo;
    auto at = [&](long long j) { return b.lo + w * Q(BigInt((long long)j), BigInt((long long)n)); };
    Q x = at(k); Val vx; int sx = valueAt(b.p, x, vx);
    if (sx == 0) { b.rat = true; b.lo = b.hi = x; return; }
    bool hit;
    if (sx == b.slo) {
      if (k + 1 == n) { b.lo = x; b.vlo = vx; hit = true; }
      else {
        Q y = at(k + 1); Val vy; const int sy = valueAt(b.p, y, vy);
        if (sy == 0) { b.rat = true; b.lo = b.hi = y; return; }
        if (sy != b.slo) { b.lo = x; b.vlo = vx; b.hi = y; b.vhi = vy; hit = true; } else { b.lo = y; b.vlo = vy; hit = false; }
      }
    } else {
      if (k == 1) { b.hi = x; b.vhi = vx; hit = true; }
      else {
        Q y = at(k - 1); Val vy; const int sy = valueAt(b.p, y, vy);
        if (sy == 0) { b.rat = true; b.lo = b.hi = y; return; }
        if (sy == b.slo) { b.lo = y; b.vlo = vy; b.hi = x; b.vhi = vx; hit = true; } else { b.hi = y; b.vhi = vy; hit = false; }
      }
    }
    if (hit) b.n = std::min(n * n, 65536LL);
    else { long long q = 4; while (q * q < n) q *= 2; b.n = n <= 4 ? 4 : std::max(4LL, q); }
  }
  int cmp(const Q& r) const {  // sign of (this - r), exact, no refinement needed
    if (isRational()) return geonel::exact::cmp(ratValue(), r);
    if (general()) return signAtRoot(gpoly() + Poly({Q(0) - r}));
    int c = rootCmp((r - a0_) / a1_);
    return a1_.sign() > 0 ? c : -c;
  }
  int sign() const { return cmp(Q(0)); }
  static int cmp(const AlgReal& a, const AlgReal& b) {  // exact three-way comparison
    if (a.isRational()) return -b.cmp(a.ratValue());
    if (b.isRational()) return a.cmp(b.ratValue());
    if (a.b_ == b.b_) {  // same root: sign of (a0-b0) + (a1-b1)*root
      if (a.general() || b.general()) return a.signAtRoot(a.gpoly() + scaled(b.gpoly(), Q(-1)));
      Q d0 = a.a0_ - b.a0_, d1 = a.a1_ - b.a1_;
      if (d1.sign() == 0) return d0.sign();
      int c = a.rootCmp((Q(0) - d0) / d1);
      return d1.sign() > 0 ? c : -c;
    }
    for (int i = 0; i < (a.degree() > 8 || b.degree() > 8 ? 5 : 3); ++i) {  // different numbers usually separate after a few steps (the exact path is costly for high degrees)
      if (a.hi() <= b.lo()) return -1;
      if (b.hi() <= a.lo()) return 1;
      // Both intervals are already narrow and still overlap: the numbers are most likely equal. Narrowing further would
      // only make every later operation on them slower (equal numbers are compared again and again when sorting).
      if (a.b_->hi.d.limbs() > 4 && b.b_->hi.d.limbs() > 4) break;
      // (only the wider of the two is narrowed: narrowing a number that is already known to thousands of bits costs
      // more with every comparison, and it is the wide one that keeps the intervals from separating)
      if (a.b_->hi.d.limbs() > 4) b.tighten(); else if (b.b_->hi.d.limbs() > 4) a.tighten(); else { a.tighten(); b.tighten(); }
      if (a.isRational()) return -b.cmp(a.ratValue());
      if (b.isRational()) return a.cmp(b.ratValue());
    }
    // One of them a polynomial in its root (a coordinate of a point computed through a chart): its own polynomial costs
    // a lot to find, so only ONE of the two is brought to that form - the one that has it already, or the simpler one.
    // The other is equal to it exactly when it lies in its isolating interval and is a zero of its polynomial.
    if (a.general() || b.general()) {
      const bool hostA = a.mat_ ? true : b.mat_ ? false : !a.general() ? true : !b.general() ? false : a.degree() <= b.degree();
      const AlgReal& O = hostA ? b : a; AlgReal m = (hostA ? a : b).materialized();
      int state = 0;  // 0: not known yet, 1: different, 2: the other one is a zero of the polynomial too
      std::unique_ptr<Sturm> st;
      for (;;) {
        if (m.isRational()) { const int c = O.cmp(m.ratValue()); return hostA ? -c : c; }
        if (O.isRational()) { const int c = m.cmp(O.ratValue()); return hostA ? c : -c; }
        const Q ol = O.lo(), oh = O.hi(); const Q& ml = m.b_->lo; const Q& mh = m.b_->hi;
        if (ol == oh) { const int c = m.cmp(ol); return hostA ? c : -c; }  // (the enclosure of the other has shrunk to one rational: that is its value - narrowing it further gets nowhere)
        if (oh <= ml) return hostA ? 1 : -1;
        if (mh <= ol) return hostA ? -1 : 1;
        if (state == 0) state = O.signOf(m.b_->p) == 0 ? 2 : 1;
        if (state == 2) {  // equal exactly when the polynomial has no second zero in the span of the two intervals
          if (!st) st.reset(new Sturm(squareFree(m.b_->p)));
          const Q& l = ol < ml ? ol : ml; const Q& h = mh < oh ? oh : mh;
          if (st->variations(l) - st->variations(h) == 1 && m.b_->p.signAt(l) != 0) return 0;
        }
        // different numbers: only the wider enclosure is narrowed (narrowing the other as well, step for step, took it to
        // thousands of bits while the wide one was still the reason for the overlap)
        if (state == 1) { if (oh - ol < mh - ml) m.tighten(); else O.tighten(); } else O.tighten();
      }
    }
    // exact path: the values as roots of their own polynomials
    AlgReal x = a.materialized(), y = b.materialized();
    if (x.isRational()) return -b.cmp(x.ratValue());
    if (y.isRational()) return a.cmp(y.ratValue());
    Base& A = *x.b_; Base& B = *y.b_;
    Poly g = polyGcd(A.p, B.p);
    bool maybeEq = g.deg() >= 1 && g.signAt(A.lo) * g.signAt(A.hi) < 0 && g.signAt(B.lo) * g.signAt(B.hi) < 0;
    for (;;) {
      if (A.hi <= B.lo) return -1;
      if (B.hi <= A.lo) return 1;
      if (maybeEq) {
        // Equal exactly when g has a root in the overlap of the two intervals: such a root is a root of both
        // polynomials, and each has only one root in its interval. g is square-free with at most one root there,
        // so a sign change decides it. No refinement: refining here made the intervals of equal numbers shrink
        // with every comparison (the denominators reached thousands of bits).
        { const Q& l = A.lo < B.lo ? B.lo : A.lo; const Q& h = A.hi < B.hi ? A.hi : B.hi;
          int sl = g.signAt(l), sh = g.signAt(h);
          if (sl && sh) { if (sl * sh < 0) return 0; maybeEq = false; continue; } }
        // (an endpoint is a root of g: fall back to refinement) both are roots of g, hence of A's polynomial, which
        // has exactly one root in A's interval: if B's interval fits inside, they coincide
        if (A.lo <= B.lo && B.hi <= A.hi) return 0;
        y.tighten();
        if (B.rat) return x.cmp(B.lo);
      } else {
        x.tighten(); y.tighten();
        if (A.rat) return -y.cmp(A.lo);
        if (B.rat) return x.cmp(B.lo);
      }
    }
  }
  // Exact sign of g(this) for any polynomial g with rational coefficients: the general form of a
  // "one algebraic number" predicate (the affine case is cmp / signAffine).
  int signOf(const Poly& g) const {
    if (g.deg() < 0) return 0;
    if (isRational()) return g.signAt(ratValue());
    return signAtRoot(inField(g));
  }
  // ---- arithmetic inside the field of this number's root: the results are again "one algebraic number"
  // f(this) for a polynomial f
  AlgReal apply(const Poly& f) const { return isRational() ? AlgReal(f.eval(ratValue())) : make(inField(f)); }
  // num(this) / den(this); den(this) must not vanish
  AlgReal quotient(const Poly& num, const Poly& den) const {
    if (isRational()) { Q d = den.eval(ratValue()); if (d.sign() == 0) throw std::domain_error("AlgReal::quotient: division by zero"); return AlgReal(num.eval(ratValue()) / d); }
    if (signOf(den) == 0) throw std::domain_error("AlgReal::quotient: division by zero");
    if (b_->rat) return AlgReal(num.eval(ratValue()) / den.eval(ratValue()));
    Poly D = inField(den), common = polyGcd(b_->p, D);
    if (common.deg() >= 1) {  // the root is not a zero of den, so it is a zero of the cofactor: continue with that polynomial
      b_->p = primitive(polyDiv(b_->p, common)); b_->slo = b_->p.signAt(b_->lo); b_->known = false; D = polyRem(D, b_->p);
    }
    Poly r0 = b_->p, r1 = D, s0, s1({Q(1)});  // extended Euclid: s1 * D = r1 (mod p)
    while (r1.deg() > 0) {
      workCheck();  // (only local values from here on: a budget of work may end the division - see workCheck)
      // quotient and remainder in one pass; then the pair (r, s) is scaled so that r has integer coefficients without a
      // common factor (the numbers of a rational remainder sequence grow very fast otherwise)
      Poly r2 = r0; std::vector<Q> qc(r0.deg() - r1.deg() + 1);
      while (r2.deg() >= r1.deg()) {
        const Q f = r2.c.back() / r1.c.back(); const size_t sh = r2.c.size() - r1.c.size(); qc[sh] = f;
        for (size_t i = 0; i < r1.c.size(); ++i) r2.c[i + sh] = r2.c[i + sh] - f * r1.c[i];
        r2.c.pop_back(); r2.trim();
      }
      Poly s2 = s0 + scaled(Poly(qc) * s1, Q(-1));
      if (r2.deg() >= 0) {
        BigInt l(1), g;
        for (const Q& c : r2.c) if (!c.d.isOne()) { const BigInt h = BigInt::gcd(l, c.d); l = l * (h.isOne() ? c.d : c.d / h); }
        for (const Q& c : r2.c) if (c.sign() != 0) { const BigInt n = c.n * (l / c.d), a = n.sign() < 0 ? -n : n; g = g.isZero() ? a : BigInt::gcd(g, a); }
        const Q k(l, g); r2 = scaled(r2, k); s2 = scaled(s2, k);
      }
      r0 = r1; r1 = r2; s0 = s1; s1 = s2;
    }
    if (r1.deg() < 0) throw std::logic_error("AlgReal::quotient: no inverse");
    return make(polyRem(inField(num) * scaled(s1, Q(1) / r1.c[0]), b_->p));
  }
  // l0 + la*a + lb*b + lc*c for numbers that are rational or share one root (e.g. the coordinates of one point)
  static AlgReal combine(const Q& l0, const Q& la, const AlgReal& a, const Q& lb, const AlgReal& b, const Q& lc, const AlgReal& c) {
    const AlgReal* t[3] = {&a, &b, &c}; const Q* l[3] = {&la, &lb, &lc}; const AlgReal* host = nullptr; Poly sum({l0});
    for (int i = 0; i < 3; ++i) {
      if (l[i]->sign() == 0) continue;
      if (t[i]->isRational()) { sum = sum + Poly({*l[i] * t[i]->ratValue()}); continue; }
      if (host && host->b_ != t[i]->b_) throw std::logic_error("AlgReal::combine: numbers built on different roots");
      host = t[i]; sum = sum + scaled(t[i]->gpoly(), *l[i]);
    }
    return host ? host->make(sum) : AlgReal(sum.deg() < 0 ? Q(0) : sum.c[0]);
  }
  static AlgReal sum(const AlgReal& a, const AlgReal& b) { return combine(Q(0), Q(1), a, Q(1), b, Q(0), a); }
  // a * b for numbers that are rational or share one root
  static AlgReal times(const AlgReal& a, const AlgReal& b) {
    if (a.isRational()) return b.affine(Q(0), a.ratValue());
    if (b.isRational()) return a.affine(Q(0), b.ratValue());
    if (a.b_ != b.b_) throw std::logic_error("AlgReal::times: numbers built on different roots");
    return a.make(a.gpoly() * b.gpoly());
  }
  int degree() const { return isRational() ? 1 : b_->p.deg(); }  // of the polynomial the root is taken from (an upper bound)
  // p + q * this, still a single algebraic number (and built on the same root)
  AlgReal affine(const Q& p, const Q& q) const {
    if (q.sign() == 0) return AlgReal(p);
    if (isRational()) return AlgReal(p + q * ratValue());
    AlgReal r = *this; r.a0_ = p + q * a0_; r.a1_ = q * a1_; r.mat_.reset();
    if (general()) r.ext_ = scaled(ext_, q);
    return r;
  }
  // The value rounded to a double. The value is a polynomial in the root; evaluating that in doubles would lose digits
  // (all of them, when large terms nearly cancel), so the root is refined until the exact enclosure of the value is narrow.
  double toDouble() const {
    for (int i = 0; i < 80 && !isRational(); ++i) {
      if (relWidth() <= 4e-16) break;
      tighten();
    }
    for (int i = 0; i < 400 && !isRational(); ++i) {
      const double l = lo().toDouble(), h = hi().toDouble();
      if (std::isfinite(l) && std::isfinite(h) && h - l <= 1e-14 * std::max(1.0, std::fabs(l))) return 0.5 * (l + h);
      tighten();
    }
    if (isRational()) return ratValue().toDouble();
    return 0.5 * (lo().toDouble() + hi().toDouble());
  }
  // a rational strictly between a and b (requires a < b)
  // The rational with the smallest denominator strictly between two rationals lo < hi (continued fractions).
  // Sample points built from it keep the numbers in everything that follows short.
  static Q simplestBetween(const Q& lo, const Q& hi) {
    if (lo.sign() < 0 && hi.sign() > 0) return Q(0);
    if (hi.sign() <= 0) return Q(0) - simplestBetween(Q(0) - hi, Q(0) - lo);
    BigInt f = lo.n / lo.d;  // floor, since lo >= 0
    Q fq(f, BigInt(1)), next = fq + Q(1);
    if (next < hi) return next;
    if (lo == fq) { Q inv = Q(1) / (hi - fq); return fq + Q(1) / (Q(inv.n / inv.d, BigInt(1)) + Q(1)); }
    return fq + Q(1) / simplestBetween(Q(1) / (hi - fq), Q(1) / (lo - fq));
  }
  static Q between(const AlgReal& a, const AlgReal& b) {
    for (;;) {
      Q ah = a.hi(), bl = b.lo();
      if (ah < bl) return simplestBetween(ah, bl);
      if (a.isRational() && b.isRational()) return (ah + bl) * Q::half();
      a.tighten(); b.tighten();
    }
  }

 private:
  struct Val { double m = 0; long long e = 0; };  // m * 2^e
  struct Base { Poly p; bool rat = false; Q lo, hi; int slo = 0; long long n = 4; bool known = false; Val vlo, vhi; };  // one root of p in (lo, hi); rat: the root is lo. n, known, vlo, vhi: state of tighten()
  // exact sign of p(x), and the value to a few digits
  static int valueAt(const Poly& p, const Q& x, Val& v) {
    Iv xi = iv(x), r = iv(p.c.back());
    for (size_t i = p.c.size() - 1; i-- > 0;) r = r * xi + iv(p.c[i]);
    const int s = sgn(r);
    if (s != 2 && r.hi - r.lo <= 0.125 * std::fabs(r.lo + r.hi)) { int e2; v.m = std::frexp(0.5 * (r.lo + r.hi), &e2); v.e = e2; return s; }
    BigInt N = p.c.back().n, D = p.c.back().d;
    for (size_t i = p.c.size() - 1; i-- > 0;) { N = N * x.n * p.c[i].d + p.c[i].n * D * x.d; D = D * x.d * p.c[i].d; }
    if (N.isZero()) { v.m = 0; v.e = 0; return 0; }
    long long en, ed; const double a = N.approx(en), d = D.approx(ed); int e2; v.m = std::frexp(a / d, &e2); v.e = e2 + en - ed;
    return N.sign();
  }
  mutable std::shared_ptr<Base> b_;  // null for a plain rational
  Q a0_, a1_{1};                     // the value is a0 + a1*root + (ext)(root)*root^2
  Poly ext_;                         // coefficients of root^2, root^3, ...: empty for almost all numbers (points on rational lines)
  mutable std::shared_ptr<AlgReal> mat_;  // general numbers: the value as a root of its own polynomial (cached)

  bool general() const { return !ext_.c.empty(); }
  Poly gpoly() const { std::vector<Q> c{a0_, a1_}; c.insert(c.end(), ext_.c.begin(), ext_.c.end()); return Poly(c); }
  // f(value) as a polynomial in the root, reduced
  Poly inField(const Poly& f) const {
    Poly g = gpoly(), h;
    for (size_t i = f.c.size(); i-- > 0;) { h = h * g + Poly({f.c[i]}); if (h.deg() >= b_->p.deg()) h = polyRem(h, b_->p); }
    return h;
  }
  // the number h(root)
  AlgReal make(const Poly& h0) const {
    Poly h = h0.deg() >= b_->p.deg() ? polyRem(h0, b_->p) : h0;
    if (h.deg() <= 0) return AlgReal(h.deg() < 0 ? Q(0) : h.c[0]);
    if (b_->rat) return AlgReal(h.eval(b_->lo));
    AlgReal r; r.b_ = b_; r.a0_ = h.c[0]; r.a1_ = h.c[1];
    if (h.deg() >= 2) r.ext_ = Poly(std::vector<Q>(h.c.begin() + 2, h.c.end()));
    return r;
  }
  // exact enclosure of the value over the isolating interval of the root
  std::pair<Q, Q> encl() const {
    if (isRational()) { Q v = ratValue(); return {v, v}; }
    // In integers: the value is G(root) / dg with integer coefficients G, and the root lies in [a, b] / 2^k, where the
    // ends of its isolating interval are rounded outwards to k binary places (a quarter of its width at most). The
    // interval form of Horner's rule then needs no fractions; one reduction at the end.
    const Poly g = gpoly(); const Q& xl = b_->lo; const Q& xh = b_->hi;
    ipoly::IP G; const BigInt dg = ipoly::split(g, G);
    const Q w = xh - xl;
    const long long kk = (long long)w.d.bitLen() - (long long)w.n.bitLen() + 3; const unsigned k = kk > 0 ? (unsigned)kk : 0u;
    const BigInt sc = BigInt::pow2(k);
    auto fl = [&](const Q& v) { BigInt q0, r0; BigInt::divMod(v.n * sc, v.d, q0, r0); return r0.sign() < 0 ? q0 - BigInt(1) : q0; };  // floor(v 2^k)
    const BigInt a = fl(xl); BigInt b = fl(xh); { BigInt q0, r0; BigInt::divMod(xh.n * sc, xh.d, q0, r0); if (!r0.isZero()) b = b + BigInt(1); }
    BigInt L = G.back(), H = G.back(), pw(1);
    for (size_t i = G.size() - 1; i-- > 0;) {
      const BigInt c[4] = {L * a, L * b, H * a, H * b}; L = c[0]; H = c[0];
      for (int j = 1; j < 4; ++j) { if ((c[j] - L).sign() < 0) L = c[j]; if ((c[j] - H).sign() > 0) H = c[j]; }
      pw = pw * sc; const BigInt t = G[i] * pw; L = L + t; H = H + t;
    }
    const BigInt den = dg * pw;
    return {Q(L, den), Q(H, den)};
  }
  // exact sign of h(root)
  int signAtRoot(const Poly& h0) const {
    if (b_->rat) return h0.signAt(b_->lo);
    Poly h = h0.deg() >= b_->p.deg() ? polyRem(h0, b_->p) : h0;
    if (h.deg() <= 0) return h.deg() < 0 ? 0 : h.c[0].sign();
    // filter: an interval evaluation of h over the isolating interval. Refining the interval costs later (its ends get
    // longer), so numbers of low degree go to the exact zero test at once; for high degrees that test is the costly part.
    auto filter = [&]() {
      Iv xi{b_->lo.lo, b_->hi.hi}, r = iv(h.c.back());
      for (size_t i = h.c.size() - 1; i-- > 0;) r = r * xi + iv(h.c[i]);
      return sgn(r);
    };
    { const int sg = filter(); if (sg != 2) return sg; }
    if (b_->p.deg() >= 10) for (int it = 0; it < 8; ++it) {
      if (!(relWidth() > 1e-15)) break;  // doubles cannot see any further
      tighten();
      if (b_->rat) return h.signAt(b_->lo);
      const int sg = filter(); if (sg != 2) return sg;
    }
    {
      const Base& b = *b_;
      Poly d = polyGcd(b.p, h);  // the root is a zero of h exactly when it is a zero of this common factor
      if (d.deg() >= 1 && d.signAt(b.lo) * d.signAt(b.hi) < 0) return 0;
    }
    if (b_->p.deg() >= 10) for (int it = 0; it < 12; ++it) {  // not zero: a few halvings usually settle it without the Sturm sequence
      if (!(relWidth() > 1e-15)) break;
      tighten();
      if (b_->rat) return h.signAt(b_->lo);
      const int sg = filter(); if (sg != 2) return sg;
    }
    // h is not zero at the root. For a field of higher degree, enclosures of h over the shrinking interval in exact
    // rationals settle its sign (the interval shrinks fast: tighten() is quadratic); the Sturm sequence of h below - of
    // high degree, with long coefficients - was by far the slowest step for points of NURBS patches.
    if (b_->p.deg() >= 6) for (int it = 0; it < 40; ++it) {
      if (b_->rat) return h.signAt(b_->lo);
      const Q& xa = b_->lo; const Q& xb = b_->hi; Q lo = h.c.back(), hi = h.c.back();
      for (size_t i = h.c.size() - 1; i-- > 0;) {
        const Q p1 = lo * xa, p2 = lo * xb, p3 = hi * xa, p4 = hi * xb;
        Q mn = p1, mx = p1; for (const Q* v : {&p2, &p3, &p4}) { if (*v < mn) mn = *v; if (mx < *v) mx = *v; }
        lo = mn + h.c[i]; hi = mx + h.c[i];
      }
      if (lo.sign() > 0) return 1;
      if (hi.sign() < 0) return -1;
      tighten();
    }
    Sturm st(squareFree(h));
    for (;;) {  // h does not vanish at the root: shrink the interval until h has no zero in it
      if (b_->rat) return h.signAt(b_->lo);
      int sl = h.signAt(b_->lo), sh = h.signAt(b_->hi);
      if (sl != 0 && sl == sh && st.variations(b_->lo) == st.variations(b_->hi)) return sl;
      tighten();
    }
  }

  Q ratValue() const { if (!b_) return a0_; return general() ? gpoly().eval(b_->lo) : a0_ + a1_ * b_->lo; }
  int rootCmp(const Q& r) const {  // sign of (root - r)
    const Base& b = *b_;
    if (b.rat) return geonel::exact::cmp(b.lo, r);
    if (r <= b.lo) return 1;
    if (r >= b.hi) return -1;
    int s = b.p.signAt(r);
    if (s == 0) return 0;
    return s == b.slo ? 1 : -1;
  }
  // the same value as a root of its own polynomial (a0 = 0, a1 = 1), with a private interval
  AlgReal materialized() const {
    if (general()) {
      if (mat_) return *mat_;
      // the minimal polynomial of the value in Q[root]/(p): the first linear dependence among 1, g, g^2, ... (mod p)
      const Poly& p = b_->p; const int n = p.deg(); const Poly g = polyRem(gpoly(), p);
      std::vector<std::vector<Q>> rows, combos; std::vector<int> piv; Poly pw({Q(1)}); std::vector<Q> ch;
      for (int k = 0; k <= n && ch.empty(); ++k) {
        std::vector<Q> w(n), cb(k + 1); for (int i = 0; i <= pw.deg(); ++i) w[i] = pw.c[i];
        cb[k] = Q(1);
        for (size_t r = 0; r < rows.size(); ++r) {
          const Q f = w[piv[r]];
          if (f.sign() == 0) continue;
          for (int i = 0; i < n; ++i) if (rows[r][i].sign() != 0) w[i] = w[i] - f * rows[r][i];
          for (size_t i = 0; i < combos[r].size(); ++i) cb[i] = cb[i] - f * combos[r][i];
        }
        int pv = -1; for (int i = 0; i < n && pv < 0; ++i) if (w[i].sign() != 0) pv = i;
        if (pv < 0) { ch = cb; break; }
        const Q inv = Q(1) / w[pv];
        for (auto& x : w) x = x * inv;
        for (auto& x : cb) x = x * inv;
        rows.push_back(std::move(w)); combos.push_back(std::move(cb)); piv.push_back(pv);
        pw = polyRem(pw * g, p);
      }
      if (ch.empty()) throw std::logic_error("AlgReal: no minimal polynomial found");
      std::vector<AlgReal> cand = roots(Poly(ch));
      for (;;) {  // the candidate that stays inside the enclosure of the value
        if (isRational()) return AlgReal(ratValue());
        auto e = encl(); int hit = -1, cnt = 0;
        for (size_t i = 0; i < cand.size(); ++i) { if (cand[i].hi() < e.first || cand[i].lo() > e.second) continue; ++cnt; hit = (int)i; }
        if (cnt == 0) throw std::logic_error("AlgReal: value lost while changing its representation");
        if (cnt == 1) { mat_ = std::make_shared<AlgReal>(cand[hit]); return cand[hit]; }
        tighten(); for (auto& c : cand) c.tighten();
      }
    }
    AlgReal o; o.b_ = std::make_shared<Base>();
    if (a0_.sign() == 0 && a1_ == Q(1)) { *o.b_ = *b_; return o; }
    Poly lin({Q(0) - a0_ / a1_, Q(1) / a1_}), r;  // (x - a0)/a1
    for (size_t i = b_->p.c.size(); i-- > 0;) r = r * lin + Poly({b_->p.c[i]});
    o.b_->p = primitive(r); o.b_->lo = lo(); o.b_->hi = hi(); o.b_->slo = o.b_->p.signAt(o.b_->lo);
    return o;
  }
  static AlgReal open(const Poly& p, const Q& a, const Q& b) {
    AlgReal o; o.b_ = std::make_shared<Base>(); o.b_->p = primitive(p); o.b_->lo = a; o.b_->hi = b; o.b_->slo = o.b_->p.signAt(a); return o;
  }
  // roots in (a, b], given Sturm variation counts at a and b
  static void isolate(const Poly& p, const Sturm& st, Q a, Q b, int va, int vb, std::vector<AlgReal>& out) {
    workCheck();
    int n = va - vb;
    if (n <= 0) return;
    if (n > 1) {
      Q m = (a + b) * Q::half(); int vm = st.variations(m);
      isolate(p, st, a, m, va, vm, out); isolate(p, st, m, b, vm, vb, out);
      return;
    }
    if (p.signAt(b) == 0) { out.push_back(AlgReal(b)); return; }
    while (p.signAt(a) == 0) {  // a is a different root: move it past
      Q m = (a + b) * Q::half();
      if (p.signAt(m) == 0) { out.push_back(AlgReal(m)); return; }
      if (st.variations(m) - vb == 1) a = m; else { b = m; vb = st.variations(m); }
    }
    out.push_back(open(p, a, b));
  }
};

// Two quadratics a2 v^2 + a1 v + a0 and b2 v^2 + b1 v + b0 whose coefficients are polynomials in u.
// res(u) vanishes exactly where they have a common root v (or both leading coefficients vanish); at such a u
// with den(u) != 0 the common root is v = num(u) / den(u). This is the elimination step for a point on a
// plane and two quadrics (first step towards cylinders that are not parallel, see docs/M4_CROSSING_CYLINDERS.md).
struct QuadPair { Poly res, num, den; };
inline QuadPair eliminate(const Poly& a2, const Poly& a1, const Poly& a0, const Poly& b2, const Poly& b1, const Poly& b0) {
  auto neg = [](const Poly& x) { return scaled(x, Q(-1)); };
  Poly p = a2 * b0 + neg(a0 * b2), q = a2 * b1 + neg(a1 * b2), r = a1 * b0 + neg(a0 * b1);
  return QuadPair{p * p + neg(q * r), neg(p), q};
}

// A conic in the coordinates (u, v) of a plane: c[0] u^2 + c[1] u v + c[2] v^2 + c[3] u + c[4] v + c[5] = 0.
struct Quad2 { Q c[6]; };
struct Point2 { AlgReal u, v; };  // both coordinates are built on one root: one algebraic number
// All real common points of two conics (up to four; their coordinates are algebraic of degree up to four and in
// general lie on no rational line). `overlap` is set instead when the conics share a whole curve.
struct ConicPair { bool overlap = false; std::vector<Point2> pts; };
inline ConicPair conicConic(const Quad2& A, const Quad2& B) {
  ConicPair out; int zero = 0;
  for (int k = 0; k < 12; ++k) {  // coordinates (U, v) with u = U + k v, until no two common points share their U
    auto polys = [&](const Quad2& c, Poly& p2, Poly& p1, Poly& p0) {
      Q kk(k);
      p2 = Poly({kk * kk * c.c[0] + kk * c.c[1] + c.c[2]}); p1 = Poly({kk * c.c[3] + c.c[4], Q(2) * kk * c.c[0] + c.c[1]}); p0 = Poly({c.c[5], c.c[3], c.c[0]});
    };
    Poly a2, a1, a0, b2, b1, b0; polys(A, a2, a1, a0); polys(B, b2, b1, b0);
    QuadPair e = eliminate(a2, a1, a0, b2, b1, b0);
    if (e.res.deg() < 0) { if (++zero >= 3) { out.overlap = true; return out; } continue; }
    if (e.res.deg() == 0) return out;
    std::vector<AlgReal> us = AlgReal::roots(e.res); bool ok = true;
    for (AlgReal& U : us) if (U.signOf(e.den) == 0) { ok = false; break; }
    if (!ok) continue;
    for (AlgReal& U : us) { Point2 pt; pt.v = U.quotient(e.num, e.den); pt.u = AlgReal::combine(Q(0), Q(1), U, Q(k), pt.v, Q(0), U); out.pts.push_back(pt); }
    return out;
  }
  throw std::runtime_error("conicConic: no separating direction found");
}
// the value of the conic at a point (exact; zero exactly on the conic)
inline AlgReal evalQuad(const Quad2& c, const Point2& p) {
  AlgReal uu = AlgReal::times(p.u, p.u), uv = AlgReal::times(p.u, p.v), vv = AlgReal::times(p.v, p.v);
  AlgReal q = AlgReal::combine(Q(0), c.c[0], uu, c.c[1], uv, c.c[2], vv);
  return AlgReal::combine(c.c[5], Q(1), q, c.c[3], p.u, c.c[4], p.v);
}

// 1 / b
inline AlgReal algInverse(const AlgReal& b) {
  if (b.isRational()) return AlgReal(Q(1) / b.lo());
  return b.quotient(Poly({Q(1)}), Poly({Q(0), Q(1)}));
}
// a / b for numbers that are rational or share one root
inline AlgReal algDivide(const AlgReal& a, const AlgReal& b) {
  if (b.isRational()) return a.affine(Q(0), Q(1) / b.lo());
  return AlgReal::times(a, b.quotient(Poly({Q(1)}), Poly({Q(0), Q(1)})));
}
// ---------------------------------------------------------------- three surfaces through one point
// Points of a cylinder are X = c + u*e1 + v*e2 + h*a with (u, v) on the circle gu u^2 + gv v^2 = K (e1, e2 at right angles
// to each other and to the axis). On the ruling through (u, v) another quadric reads
//     A h^2 + 2 (b0 + b1 u + b2 v) h + (c0 u^2 + c1 u v + c2 v^2 + c3 u + c4 v + c5) = 0        (an "HForm").
// rulingTriple finds the points of the cylinder that satisfy two such forms - the common points of three quadrics, up
// to eight - with u, v and h all built on ONE algebraic number (of degree up to eight). When two of them share both
// their points on a ruling (surfaces placed symmetrically, e.g. three axes through one point), h is not a rational
// function of (u, v); then the number is a root of a polynomial in t = h + lambda*u instead.
struct HForm { Q A; Q b[3]; Q c[6]; };
struct RulingPoint { AlgReal u, v, h; };
namespace ipoly {
inline BigInt ipow(const BigInt& x, int e) { BigInt r(1); for (int i = 0; i < e; ++i) r = r * x; return r; }
// The resultant of two integer polynomials by the subresultant sequence (Collins, Brown; as in Cohen, A Course in
// Computational Algebraic Number Theory, 3.3.7): pseudo-remainders, each divided by a number that is known to divide it.
// No fractions and no gcds; the numbers stay as short as the subresultants are.
inline BigInt resultant(IP a, IP b) {
  auto trim = [](IP& x) { while (!x.empty() && x.back().isZero()) x.pop_back(); };
  trim(a); trim(b); if (a.empty() || b.empty()) return BigInt(0);
  auto content = [](IP& x) { BigInt g; for (const BigInt& c : x) { if (c.isZero()) continue; g = g.isZero() ? (c.sign() < 0 ? -c : c) : BigInt::gcd(g, c); if (g.isOne()) break; } if (!g.isOne()) for (BigInt& c : x) if (!c.isZero()) c = c / g; return g; };
  bool neg = false;
  if (a.size() < b.size()) { std::swap(a, b); if ((a.size() - 1) % 2 && (b.size() - 1) % 2) neg = true; }
  const BigInt ca = content(a), cb = content(b); const BigInt t = ipow(ca, (int)b.size() - 1) * ipow(cb, (int)a.size() - 1);
  BigInt g(1), h(1);
  while (b.size() > 1) {
    const int da = (int)a.size() - 1, db = (int)b.size() - 1, delta = da - db;
    if (da % 2 && db % 2) neg = !neg;
    // r = lc(b)^(delta + 1) * a mod b
    IP r = std::move(a); const BigInt& lb = b.back(); int left = delta + 1;
    while (r.size() >= b.size()) {
      const BigInt lr = r.back(); const size_t sh = r.size() - b.size();
      for (size_t i = 0; i + 1 < r.size(); ++i) if (!r[i].isZero()) r[i] = r[i] * lb;
      for (size_t i = 0; i + 1 < b.size(); ++i) if (!b[i].isZero()) r[i + sh] = r[i + sh] - lr * b[i];
      r.pop_back(); --left; trim(r);
    }
    if (r.empty()) return BigInt(0);  // (a common factor)
    BigInt div = g * ipow(h, delta); if (left > 0) { const BigInt m = ipow(lb, left); for (BigInt& c : r) if (!c.isZero()) c = c * m; }
    if (!div.isOne()) for (BigInt& c : r) if (!c.isZero()) c = c / div;
    a = std::move(b); b = std::move(r);
    g = a.back(); if (delta == 1) h = g; else if (delta > 1) h = ipow(g, delta) / ipow(h, delta - 1);
  }
  const int da = (int)a.size() - 1;
  const BigInt res = da == 0 ? h : da == 1 ? b[0] : ipow(b[0], da) / ipow(h, da - 1);
  return neg ? -(t * res) : t * res;
}
}  // namespace ipoly
namespace detail {
inline Q resultantQEuclid(Poly a, Poly b);
inline Q resultantQ(const Poly& a, const Poly& b) {  // lc(a)^deg(b) * product of b over the roots of a
  if (a.deg() < 0 || b.deg() < 0) return Q(0);
  // in integers (measured on a real part, 2026-12-05: the remainders in fractions below took 39 % of a Boolean of three crossing quadrics)
  ipoly::IP x, y; const BigInt dx = ipoly::split(a, x), dy = ipoly::split(b, y);
  return Q(ipoly::resultant(std::move(x), std::move(y)), ipoly::ipow(dx, b.deg()) * ipoly::ipow(dy, a.deg()));
}
inline Q resultantQEuclid(Poly a, Poly b) {  // the same by remainders in fractions: the reference implementation (used by tests)
  if (a.deg() < 0 || b.deg() < 0) return Q(0);
  Q sign(1), acc(1);
  for (;;) {
    if (b.deg() == 0) { Q r(1); for (int i = 0; i < a.deg(); ++i) r = r * b.c[0]; return sign * acc * r; }
    if (a.deg() < b.deg()) { if ((a.deg() * b.deg()) % 2) sign = Q(0) - sign; std::swap(a, b); continue; }
    Poly r = polyRem(a, b);
    if (r.deg() < 0) return Q(0);
    if ((a.deg() * b.deg()) % 2) sign = Q(0) - sign;
    for (int i = 0; i < a.deg() - r.deg(); ++i) acc = acc * b.c.back();
    a = b; b = r;
  }
}
inline Poly interpolate(const std::vector<Q>& xs, const std::vector<Q>& ys) {  // Newton's form
  std::vector<Q> dd = ys; const size_t n = xs.size();
  for (size_t j = 1; j < n; ++j) for (size_t i = n - 1; i >= j; --i) dd[i] = (dd[i] - dd[i - 1]) / (xs[i] - xs[i - j]);
  Poly r, basis({Q(1)});
  for (size_t i = 0; i < n; ++i) { r = r + scaled(basis, dd[i]); basis = basis * Poly({Q(0) - xs[i], Q(1)}); }
  return r;
}
inline bool polyInvMod(const Poly& x, const Poly& p, Poly& inv) {  // inv * x = 1 (mod p), if x and p are coprime
  Poly r0 = p, r1 = polyRem(x, p), s0, s1({Q(1)});
  while (r1.deg() > 0) { Poly qt = polyDiv(r0, r1), r2 = polyRem(r0, r1), s2 = s0 + scaled(qt * s1, Q(-1)); r0 = r1; r1 = r2; s0 = s1; s1 = s2; }
  if (r1.deg() < 0) return false;
  inv = polyRem(scaled(s1, Q(1) / r1.c[0]), p); return true;
}
struct RingEl { Poly p0, p1; };  // p0(u) + v * p1(u), with v^2 = g(u)
}  // namespace detail
inline std::vector<RulingPoint> rulingTripleCompute(const Q& gu, const Q& gv, const Q& K, const HForm& f2in, const HForm& f3in) {
  using detail::RingEl;
  const bool bothLinear = f2in.A.sign() == 0 && f3in.A.sign() == 0;  // then the common root exists where B2 C3 - B3 C2 = 0
  const bool sw = f2in.A.sign() == 0;  // (otherwise the first form must have A != 0)
  const HForm& g2 = sw ? f3in : f2in; const HForm& g3 = sw ? f2in : f3in;
  static const int frames[6][2] = {{1, 0}, {1, 1}, {2, 1}, {1, 2}, {3, 1}, {1, 3}};
  for (int fr = 0; fr < 6; ++fr) {
    // another pair of directions at right angles: f1 = al e1 + be e2, f2 = -be gv e1 + al gu e2, i.e. u = al u' - be gv v', v = be u' + al gu v'
    const Q al(frames[fr][0]), be(frames[fr][1]), m00 = al, m01 = Q(0) - be * gv, m10 = be, m11 = al * gu;
    const Q gu2 = al * al * gu + be * be * gv, gv2 = gu * gv * gu2;
    auto subst = [&](const HForm& f) {
      HForm r; r.A = f.A; r.b[0] = f.b[0]; r.b[1] = f.b[1] * m00 + f.b[2] * m10; r.b[2] = f.b[1] * m01 + f.b[2] * m11;
      r.c[0] = f.c[0] * m00 * m00 + f.c[1] * m00 * m10 + f.c[2] * m10 * m10;
      r.c[1] = Q(2) * f.c[0] * m00 * m01 + f.c[1] * (m00 * m11 + m01 * m10) + Q(2) * f.c[2] * m10 * m11;
      r.c[2] = f.c[0] * m01 * m01 + f.c[1] * m01 * m11 + f.c[2] * m11 * m11;
      r.c[3] = f.c[3] * m00 + f.c[4] * m10; r.c[4] = f.c[3] * m01 + f.c[4] * m11; r.c[5] = f.c[5];
      return r;
    };
    const HForm f2 = subst(g2), f3 = subst(g3);
    const Poly g({K / gv2, Q(0), Q(0) - gu2 / gv2});  // v^2 = g(u)
    auto mul = [&](const RingEl& x, const RingEl& y) { return RingEl{x.p0 * y.p0 + g * (x.p1 * y.p1), x.p0 * y.p1 + x.p1 * y.p0}; };
    auto lin = [&](const Q& s, const RingEl& x, const Q& t, const RingEl& y) { return RingEl{scaled(x.p0, s) + scaled(y.p0, t), scaled(x.p1, s) + scaled(y.p1, t)}; };
    auto Bof = [&](const HForm& f) { return RingEl{Poly({f.b[0], f.b[1]}), Poly({f.b[2]})}; };
    auto Cof = [&](const HForm& f) { return RingEl{Poly({f.c[5], f.c[3], f.c[0]}) + scaled(g, f.c[2]), Poly({f.c[4], f.c[1]})}; };
    const RingEl B2 = Bof(f2), C2 = Cof(f2), B3 = Bof(f3), C3 = Cof(f3);
    // the two forms have a common root in h where N^2 - 4 M S = 0
    const RingEl M = lin(f2.A, B3, Q(0) - f3.A, B2), N = lin(f2.A, C3, Q(0) - f3.A, C2), S = lin(Q(1), mul(B2, C3), Q(-1), mul(B3, C2));
    const RingEl R = bothLinear ? S : lin(Q(1), mul(N, N), Q(-4), mul(M, S));
    if (R.p0.deg() < 0 && R.p1.deg() < 0) throw std::runtime_error("rulingTriple: the three surfaces share a curve");
    Poly pp = squareFree(R.p0 * R.p0 + scaled(g * (R.p1 * R.p1), Q(-1)));
    if (pp.deg() < 0) { if (R.p1.deg() < 0) throw std::runtime_error("rulingTriple: degenerate position"); continue; }  // R = (something) * (v^2 - g)-like: try another frame
    if (pp.deg() == 0) return {};
    pp = scaled(pp, Q(1) / pp.c.back());
    Poly inv;
    if (!detail::polyInvMod(R.p1, pp, inv)) continue;  // two solutions share their u: another frame
    const Poly vu = polyRem(scaled(R.p0 * inv, Q(-1)), pp);  // v as a polynomial in u, valid at every root of pp
    auto red = [&](const RingEl& x) { return polyRem(x.p0 + x.p1 * vu, pp); };
    const Poly b2 = red(B2), c2 = red(C2), b3 = red(B3), c3 = red(C3);
    // E_k(t, u) = A_k (t - lam u)^2 + 2 B_k(u) (t - lam u) + C_k(u); its norm over the roots of pp is a polynomial in t whose
    // roots are t = h + lam*u for all points of the cylinder on form k
    auto normPoly = [&](const Q& A, const Poly& b, const Poly& c, const Q& lam) {
      const int D = (A.sign() != 0 ? 2 : 1) * pp.deg(); std::vector<Q> xs, ys;
      for (int i = 0; i <= D; ++i) {
        Q t((i + 1) / 2 * (i % 2 ? 1 : -1)); Poly w({t, Q(0) - lam});
        xs.push_back(t); ys.push_back(detail::resultantQ(pp, polyRem(scaled(w * w, A) + scaled(b * w, Q(2)) + c, pp)));
      }
      return detail::interpolate(xs, ys);
    };
    // F(lam; t) for enough values of lam to differentiate with respect to lam: for a simple root t of F, u = -(dF/dlam) / (dF/dt)
    const int DL = 2 * pp.deg(); std::vector<Q> lams; std::vector<Poly> Fs;
    for (int k = 0; k <= DL; ++k) { lams.push_back(Q(k + 1)); Fs.push_back(normPoly(f2.A, b2, c2, lams.back())); }
    for (int li = 0; li <= DL; ++li) {
      const Q lam = lams[li]; const Poly& F = Fs[li];
      if (F.deg() < 1) return {};
      if (polyGcd(F, derivative(F)).deg() > 0) continue;  // two points share t = h + lam*u: another lambda
      std::vector<Q> dl;
      for (int jx = 0; jx <= F.deg(); ++jx) {
        std::vector<Q> ys; for (int k = 0; k <= DL; ++k) ys.push_back(jx < (int)Fs[k].c.size() ? Fs[k].c[jx] : Q(0));
        dl.push_back(derivative(detail::interpolate(lams, ys)).eval(lam));
      }
      const Poly Fl(dl), Ft = derivative(F);
      Poly G = polyGcd(F, normPoly(f3.A, b3, c3, lam));
      if (G.deg() < 1) return {};
      std::vector<RulingPoint> out;
      for (AlgReal& t : AlgReal::roots(squareFree(G))) {
        RulingPoint pt; pt.u = t.quotient(scaled(Fl, Q(-1)), Ft);
        pt.v = AlgReal(Q(0)); for (size_t i = vu.c.size(); i-- > 0;) pt.v = AlgReal::times(pt.v, pt.u).affine(vu.c[i], Q(1));
        pt.h = AlgReal::combine(Q(0), Q(1), t, Q(0) - lam, pt.u, Q(0), t);
        // t is a root of both norms, but possibly through two different points: the second form decides
        const HForm& f = f3;
        AlgReal bb = AlgReal::combine(f.b[0], f.b[1], pt.u, f.b[2], pt.v, Q(0), pt.u), uu = AlgReal::times(pt.u, pt.u), uv = AlgReal::times(pt.u, pt.v), vv = AlgReal::times(pt.v, pt.v);
        AlgReal cc = AlgReal::combine(Q(0), Q(1), AlgReal::combine(f.c[5], f.c[0], uu, f.c[1], uv, f.c[2], vv), f.c[3], pt.u, f.c[4], pt.v);
        if (AlgReal::combine(Q(0), f.A, AlgReal::times(pt.h, pt.h), Q(2), AlgReal::times(bb, pt.h), Q(1), cc).sign() != 0) continue;
        // back to the frame of the caller
        RulingPoint o; o.h = pt.h; o.u = AlgReal::combine(Q(0), m00, pt.u, m01, pt.v, Q(0), pt.u); o.v = AlgReal::combine(Q(0), m10, pt.u, m11, pt.v, Q(0), pt.u);
        out.push_back(o);
      }
      return out;
    }
  }
  throw std::runtime_error("rulingTriple: no separating coordinates found");
}
// The same, remembered: the common points of three surfaces are asked for again and again with the same numbers - by the
// intersection and by the difference of the same two solids, and by every later Boolean of their pieces (a file's curve
// of two curved surfaces is cut by one surface after another, step.hpp 3a; measured 2026-12-05: 58 % of that time was
// spent here, nearly all of it on triples computed before). The answer depends on the arguments alone, so the first
// one is kept, under the arguments written out in full (no hashing of values: equal keys are equal numbers).
// Numbers that come from one entry share their root, so comparing them needs no polynomial arithmetic.
// GEONEL_NOTRIPLEMEMO=1: computed every time.
struct TripleMemo { std::map<std::string, std::vector<RulingPoint>> known; unsigned long long asked = 0, found = 0; };
inline TripleMemo& tripleMemo() { static TripleMemo m; return m; }
inline std::vector<RulingPoint> rulingTriple(const Q& gu, const Q& gv, const Q& K, const HForm& f2, const HForm& f3) {
  static const bool off = std::getenv("GEONEL_NOTRIPLEMEMO") != nullptr;
  if (off) return rulingTripleCompute(gu, gv, K, f2, f3);
  TripleMemo& M = tripleMemo(); ++M.asked;
  std::string key; auto put = [&](const Q& x) { key += x.str(); key += ' '; };
  put(gu); put(gv); put(K);
  for (const HForm* f : {&f2, &f3}) { put(f->A); for (const Q& x : f->b) put(x); for (const Q& x : f->c) put(x); }
  auto it = M.known.find(key); if (it != M.known.end()) { ++M.found; return it->second; }
  std::vector<RulingPoint> r = rulingTripleCompute(gu, gv, K, f2, f3);  // (what it refuses - an exception - is not kept: asked again, refused again)
  if (M.known.size() >= 4096) M.known.clear();  // (a bound on the memory, nothing more)
  M.known.emplace(std::move(key), r);
  return r;
}

// The form of a quadric |L(X - oc)|^2 = K on the rulings X = c + u*e1 + v*e2 + h*a of a cylinder, where L(x) = x x oa for
// a cylinder with axis oa (K = r^2 oa.oa) and L(x) = x for a sphere (oa = null, K = r^2).
inline HForm hformQuadric(const V3& c, const V3& e1, const V3& e2, const V3& a, const V3& oc, const V3* oa, const Q& K) {
  auto L = [&](const V3& x) { return oa ? cross(x, *oa) : x; };
  const V3 P0 = L(c - oc), P1 = L(e1), P2 = L(e2), n = L(a);
  HForm f; f.A = dot(n, n); f.b[0] = dot(P0, n); f.b[1] = dot(P1, n); f.b[2] = dot(P2, n);
  f.c[0] = dot(P1, P1); f.c[1] = Q(2) * dot(P1, P2); f.c[2] = dot(P2, P2); f.c[3] = Q(2) * dot(P0, P1); f.c[4] = Q(2) * dot(P0, P2); f.c[5] = dot(P0, P0) - K;
  return f;
}
// The points of the curve cylinder x sphere where its tangent is at a right angle to the direction s (where the curve
// turns, seen along s): s . ((X - sc) x rho) = 0 with rho = u*e1 + v*e2. No square term in h.
inline HForm hformTurning(const V3& c, const V3& e1, const V3& e2, const V3& a, const V3& sc, const V3& s) {
  const V3 w0 = c - sc; HForm f; f.A = Q(0);
  f.b[0] = Q(0); f.b[1] = dot(s, cross(a, e1)) * Q::half(); f.b[2] = dot(s, cross(a, e2)) * Q::half();
  f.c[0] = Q(0); f.c[1] = Q(0); f.c[2] = Q(0); f.c[3] = dot(s, cross(w0, e1)); f.c[4] = dot(s, cross(w0, e2)); f.c[5] = Q(0);
  return f;
}

// ---------------------------------------------------------------- cylinder
struct Cylinder {
  V3 c, a;  // a point on the axis, axis direction (any non-zero rational vector)
  Q r2;     // radius squared
};
// < 0 inside, 0 on the surface, > 0 outside (exact)
inline int cylinderSide(const Cylinder& cy, const V3& x) {
  V3 w = cross(x - cy.c, cy.a);
  return (dot(w, w) - cy.r2 * dot(cy.a, cy.a)).sign();
}
// F(p0 + t d) as a polynomial in t (degree <= 2)
inline Poly lineCylinderPoly(const Cylinder& cy, const V3& p0, const V3& d) {
  V3 w0 = cross(p0 - cy.c, cy.a), w1 = cross(d, cy.a);
  return Poly({dot(w0, w0) - cy.r2 * dot(cy.a, cy.a), Q(2) * dot(w0, w1), dot(w1, w1)});
}
// Exact parameters where the line p0 + t d meets the cylinder (0, 1 or 2 values;
// a tangent line gives exactly one). Throws if the line lies on the cylinder.
inline std::vector<AlgReal> lineCylinder(const Cylinder& cy, const V3& p0, const V3& d) {
  Poly f = lineCylinderPoly(cy, p0, d);
  if (f.deg() < 0) throw BoolError("curved", "line lies on the cylinder");
  return AlgReal::roots(f);
}

enum class ConicType { Empty, TangentLine, TwoLines, Circle, Ellipse, Hyperbola, Parabola, OneRay, TwoRays };
inline bool closedConic(ConicType t) { return t == ConicType::Circle || t == ConicType::Ellipse; }
inline bool openConic(ConicType t) { return t == ConicType::Hyperbola || t == ConicType::Parabola; }
struct Conic {
  ConicType type = ConicType::Empty;
  // Circle / Ellipse: with x = (X-center).u and y = (X-center).w for X in the
  // plane, the curve is x^2/alpha + y^2/beta = 1; u is the minor axis direction.
  // Sections of a (half) cone that run to infinity, in the same frame, always with y > 0:
  //   Hyperbola (one branch):  y^2/beta - x^2/alpha = 1        Parabola:  y = beta + x^2/alpha
  // so the same keys (quadrant, x) order their points; the sense "counter-clockwise" is that of decreasing x.
  // OneRay / TwoRays (plane through the apex = center): the rays center + s*(w +- offset*u), s >= 0 (offset = 0 for OneRay)
  V3 center, u, w;
  Q alpha, beta, semiMinor2, semiMajor2;
  // Lines: X = base + s*offsetDir + t*dir with s = +-offset (0 for a tangent line)
  V3 base, dir, offsetDir;
  AlgReal offset;
};

inline Conic planeCylinder(const Plane& pl, const Cylinder& cy) {
  Conic k; const V3& n = pl.n; const V3& a = cy.a;
  Q na = dot(n, a), nn = dot(n, n), aa = dot(a, a);
  if (na.sign() != 0) {
    k.center = cy.c + a * ((pl.d - dot(n, cy.c)) / na);
    k.u = cross(n, a);
    if (isZero(k.u)) {  // plane perpendicular to the axis
      k.type = ConicType::Circle;
      int m = 0;
      for (int c = 1; c < 3; ++c) if (std::fabs(n[c].toDouble()) < std::fabs(n[m].toDouble())) m = c;
      V3 e(Q(m == 0), Q(m == 1), Q(m == 2));
      k.u = cross(n, e);
    } else k.type = ConicType::Ellipse;
    k.w = cross(n, k.u);
    k.semiMinor2 = cy.r2; k.semiMajor2 = cy.r2 * nn * aa / (na * na);
    k.alpha = k.semiMinor2 * dot(k.u, k.u); k.beta = k.semiMajor2 * dot(k.w, k.w);
    return k;
  }
  Q e = dot(n, cy.c) - pl.d, dist2 = e * e / nn;
  int s = cmp(dist2, cy.r2);
  if (s > 0) return k;
  k.base = cy.c - n * (e / nn); k.dir = a; k.offsetDir = cross(n, a);
  if (s == 0) { k.type = ConicType::TangentLine; k.offset = AlgReal(Q(0)); return k; }
  k.type = ConicType::TwoLines;
  k.offset = AlgReal::roots(Poly({Q(0) - (cy.r2 - dist2) / dot(k.offsetDir, k.offsetDir), Q(0), Q(1)})).back();
  return k;
}

// ---------------------------------------------------------------- sphere
struct Sphere { V3 c; Q r2; };  // centre, radius squared
// F(p0 + t d) as a polynomial in t (degree 2)
inline Poly lineSpherePoly(const Sphere& s, const V3& p0, const V3& d) {
  V3 w = p0 - s.c;
  return Poly({dot(w, w) - s.r2, Q(2) * dot(w, d), dot(d, d)});
}
// A torus: the points at distance r from the circle of radius R about the axis c + s*a (R > r > 0, both rational).
// Its equation, with w = X - c and aa = a.a:  (aa (w.w + R^2 - r^2))^2 = 4 R^2 aa (aa w.w - (w.a)^2).
struct Torus { V3 c, a; Q R, r; };
inline Q torusForm(const Torus& t, const V3& x) {
  const V3 w = x - t.c; const Q aa = dot(t.a, t.a), ww = dot(w, w), wa = dot(w, t.a), s = aa * (ww + t.R * t.R - t.r * t.r);
  return s * s - Q(4) * t.R * t.R * aa * (aa * ww - wa * wa);
}
inline int torusSide(const Torus& t, const V3& x) { return torusForm(t, x).sign(); }  // -1 inside the tube, 0 on the surface, +1 outside
inline Poly lineTorusPoly(const Torus& t, const V3& p0, const V3& d) {
  const V3 w = p0 - t.c; const Q aa = dot(t.a, t.a);
  const Poly ww({dot(w, w), Q(2) * dot(w, d), dot(d, d)}), wa({dot(w, t.a), dot(d, t.a)});
  const Poly s = scaled(ww + Poly({t.R * t.R - t.r * t.r}), aa);
  return s * s + scaled(scaled(ww, aa) + scaled(wa * wa, Q(-1)), Q(-4) * t.R * t.R * aa);
}
// Plane x sphere: a circle (same frame conventions as planeCylinder), or Empty.
// A tangent plane meets the sphere in one point, which bounds nothing: Empty as well.
inline Conic planeSphere(const Plane& pl, const Sphere& s) {
  Conic k; const V3& n = pl.n; Q nn = dot(n, n), e = pl.d - dot(n, s.c), rho2 = s.r2 - e * e / nn;
  if (rho2.sign() <= 0) return k;
  k.type = ConicType::Circle; k.center = s.c + n * (e / nn);
  int m = 0;
  for (int c = 1; c < 3; ++c) if (std::fabs(n[c].toDouble()) < std::fabs(n[m].toDouble())) m = c;
  k.u = cross(n, V3(Q(m == 0), Q(m == 1), Q(m == 2))); k.w = cross(n, k.u);
  k.semiMinor2 = rho2; k.semiMajor2 = rho2; k.alpha = rho2 * dot(k.u, k.u); k.beta = rho2 * dot(k.w, k.w);
  return k;
}

// ---------------------------------------------------------------- cone (the algebra; not yet used by the Boolean)
// A right circular double cone: apex v, axis direction a (any non-zero rational vector), k = tan^2 of the half angle.
// X is on it where E(X - v) = 0 with E(w) = (a.a)(w.w) - (1 + k)(w.a)^2; E < 0 inside (both nappes), E > 0 outside.
struct Cone { V3 v, a; Q k; };
inline Q coneBilinear(const Cone& c, const V3& x, const V3& y) { return dot(c.a, c.a) * dot(x, y) - (Q(1) + c.k) * dot(x, c.a) * dot(y, c.a); }
inline Q coneForm(const Cone& c, const V3& w) { return coneBilinear(c, w, w); }
// < 0 inside, 0 on the surface, > 0 outside (exact) - the same convention as cylinderSide
inline int coneSide(const Cone& c, const V3& x) { return coneForm(c, x - c.v).sign(); }
// E(p0 + t d - v) as a polynomial in t (degree <= 2; identically zero when the line is a ruling)
inline Poly lineConePoly(const Cone& c, const V3& p0, const V3& d) {
  V3 w0 = p0 - c.v;
  return Poly({coneForm(c, w0), Q(2) * coneBilinear(c, w0, d), coneForm(c, d)});
}
inline std::vector<AlgReal> lineCone(const Cone& c, const V3& p0, const V3& d) {
  Poly f = lineConePoly(c, p0, d);
  if (f.deg() < 0) throw BoolError("curved", "line lies on the cone");
  return AlgReal::roots(f);
}
// The ruling through a point X of the cone (not the apex) meets the reference plane (Y - v).a = a.a in one point Y.
// Both nappes map onto the same circle there (radius^2 = k a.a), so Y orders the rulings - and with them the points
// of any plane section, whether it is an ellipse, a parabola or a hyperbola - cyclically.
inline std::array<AlgReal, 3> coneRulingPoint(const Cone& c, const std::array<AlgReal, 3>& X) {
  AlgReal h = AlgReal::combine(Q(0) - dot(c.v, c.a), c.a[0], X[0], c.a[1], X[1], c.a[2], X[2]);  // (X - v).a
  if (h.sign() == 0) throw std::domain_error("coneRulingPoint: the apex lies on every ruling");
  AlgReal f = algDivide(AlgReal(dot(c.a, c.a)), h); std::array<AlgReal, 3> Y;
  for (int i = 0; i < 3; ++i) Y[i] = AlgReal::times(X[i].affine(Q(0) - c.v[i], Q(1)), f).affine(c.v[i], Q(1));
  return Y;
}

// Plane x cone. The plane through the axis along the plane's normal is a plane of symmetry of the section; with
// u = n x a (at a right angle to it) and w = n x u (in it), points of the plane are X = o + s*w + t*u and the section is
//   Circle / Ellipse:  s^2/a2 + t^2/b2 = 1   (o: centre)        Hyperbola:  s^2/a2 - t^2/b2 = 1   (o: centre; one branch on each nappe)
//   Parabola:          t^2 = p*s             (o: vertex)
// and for a plane through the apex (o: the apex)
//   Point: only the apex      Ruling: the line o + s*w (the plane touches the cone along it)      TwoRulings: o + s*(w +- slope*u)
enum class SectionType { Point, Ruling, TwoRulings, Circle, Ellipse, Parabola, Hyperbola };
struct ConeSection {
  SectionType type = SectionType::Point;
  V3 o, u, w;
  Q a2, b2, p;
  AlgReal slope;
  Conic conic;  // Circle / Ellipse: the same curve in the form used for cylinders and spheres
};
inline ConeSection planeCone(const Plane& pl, const Cone& c) {
  ConeSection x; const V3& n = pl.n; const Q nn = dot(n, n), h = pl.d - dot(n, c.v);
  x.u = cross(n, c.a);
  const bool perp = isZero(x.u);  // the plane is at a right angle to the axis: every direction in it will do
  if (perp) { int m = 0; for (int i = 1; i < 3; ++i) if (std::fabs(n[i].toDouble()) < std::fabs(n[m].toDouble())) m = i; x.u = cross(n, V3(Q(m == 0), Q(m == 1), Q(m == 2))); }
  x.w = cross(n, x.u);
  const V3 o0 = c.v + n * (h / nn), w0 = o0 - c.v;  // the foot of the apex on the plane: a point of the plane in the plane of symmetry
  // E(w0 + s*w + t*u) = A s^2 + B s + C + Dt t^2 (no odd powers of t, by symmetry); Dt > 0 because u is at a right angle to the axis
  const Q A = coneForm(c, x.w), B = Q(2) * coneBilinear(c, w0, x.w), C = coneForm(c, w0), Dt = coneForm(c, x.u);
  if (A.sign() == 0) {  // the plane is parallel to exactly one ruling (direction w)
    if (h.sign() == 0) { x.type = SectionType::Ruling; x.o = c.v; return x; }
    x.type = SectionType::Parabola; x.o = o0 + x.w * (Q(0) - C / B); x.p = Q(0) - B / Dt;
    return x;
  }
  const Q sc = Q(0) - B / (Q(2) * A), Cc = C - B * B / (Q(4) * A);  // centre, and the value of E there
  x.o = o0 + x.w * sc;
  if (h.sign() == 0) {  // through the apex (then B = C = 0 and o is the apex)
    x.o = c.v;
    if (A.sign() > 0) { x.type = SectionType::Point; return x; }
    x.type = SectionType::TwoRulings; x.slope = AlgReal::roots(Poly({A / Dt, Q(0), Q(1)})).back();
    return x;
  }
  if (A.sign() > 0) {  // parallel to no ruling: a closed curve around the axis
    x.type = perp ? SectionType::Circle : SectionType::Ellipse; x.a2 = Q(0) - Cc / A; x.b2 = Q(0) - Cc / Dt;
    Conic& k = x.conic; k.type = perp ? ConicType::Circle : ConicType::Ellipse; k.center = x.o; k.u = x.u; k.w = x.w;
    k.semiMinor2 = x.b2 * dot(x.u, x.u); k.semiMajor2 = x.a2 * dot(x.w, x.w);
    k.alpha = k.semiMinor2 * dot(k.u, k.u); k.beta = k.semiMajor2 * dot(k.w, k.w);
    return x;
  }
  x.type = SectionType::Hyperbola; x.a2 = Q(0) - Cc / A; x.b2 = Cc / Dt;  // parallel to two rulings
  return x;
}
// The rulings a plane section never reaches (it runs away to infinity along them): the directions of the plane that
// lie on the cone. None for an ellipse, one for a parabola (w), two for a hyperbola: w +- t*u with these t.
inline std::vector<AlgReal> sectionAsymptotes(const ConeSection& x, const Cone& c) {
  if (x.type != SectionType::Hyperbola) return {};
  return AlgReal::roots(Poly({coneForm(c, x.w) / coneForm(c, x.u), Q(0), Q(1)}));
}

// The section of the half cone (the nappe (X - v).a >= 0) with a plane, in the form used by the Boolean.
// Empty when the plane meets that nappe not at all or only in the apex.
inline Conic coneConic(const Plane& pl, const Cone& c) {
  ConeSection x = planeCone(pl, c); Conic k;
  if (x.type == SectionType::Point) return k;
  if (x.type == SectionType::Circle || x.type == SectionType::Ellipse) { if (dot(x.o - c.v, c.a).sign() > 0) k = x.conic; return k; }
  V3 u = x.u, w = x.w;
  if (x.type == SectionType::Parabola) {
    if (dot(x.o - c.v, c.a).sign() < 0) return k;  // on the other nappe
    if (x.p.sign() < 0) { u = u * Q(-1); w = w * Q(-1); }
    const Q uu = dot(u, u), ww = dot(w, w), ap = x.p.sign() < 0 ? Q(0) - x.p : x.p;
    k.type = ConicType::Parabola; k.center = x.o - w; k.u = u; k.w = w; k.beta = ww; k.alpha = ap * uu * uu / ww;
    return k;
  }
  if (dot(w, c.a).sign() < 0) { u = u * Q(-1); w = w * Q(-1); }  // now w points along the nappe
  k.center = x.o; k.u = u; k.w = w;
  if (x.type == SectionType::Hyperbola) { k.type = ConicType::Hyperbola; k.alpha = x.b2 * dot(u, u) * dot(u, u); k.beta = x.a2 * dot(w, w) * dot(w, w); return k; }
  if (x.type == SectionType::Ruling) { k.type = ConicType::OneRay; k.offset = AlgReal(Q(0)); return k; }
  k.type = ConicType::TwoRays; k.offset = x.slope;
  return k;
}

// ---------------------------------------------------------------- quadrics on the rulings of a cylinder or a cone
// A quadric polynomial T(X) = X.MX + 2 l.X + k (M symmetric).
struct Quadric {
  Q m[3][3]; V3 l; Q k;
  Q bil(const V3& x, const V3& y) const { Q r; for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) r = r + m[i][j] * x[i] * y[j]; return r; }
  V3 mul(const V3& x) const { V3 r; for (int i = 0; i < 3; ++i) r[i] = m[i][0] * x[0] + m[i][1] * x[1] + m[i][2] * x[2]; return r; }
  Q at(const V3& x) const { return bil(x, x) + Q(2) * dot(l, x) + k; }
};
// B(X - c, X - c) - K for the bilinear form B = p * (x.y) - q * (x.a)(y.a)
inline Quadric centredQuadric(const V3& c, const Q& p, const Q& q, const V3& a, const Q& K) {
  Quadric t;
  for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) t.m[i][j] = (i == j ? p : Q(0)) - q * a[i] * a[j];
  t.l = t.mul(c) * Q(-1); t.k = t.bil(c, c) - K;
  return t;
}
inline Quadric quadricOf(const Sphere& s) { return centredQuadric(s.c, Q(1), Q(0), V3(Q(0), Q(0), Q(0)), s.r2); }
inline Quadric quadricOf(const Cylinder& cy) { return centredQuadric(cy.c, dot(cy.a, cy.a), Q(1), cy.a, cy.r2 * dot(cy.a, cy.a)); }
inline Quadric quadricOf(const Cone& co) { return centredQuadric(co.v, dot(co.a, co.a), Q(1) + co.k, co.a, Q(0)); }  // (both nappes)
// The rulings of a cylinder or of a cone, numbered by the points (u, v) of the circle gu u^2 + gv v^2 = K:
//   cylinder:  X = o + u e1 + v e2 + h a           (h: position along the axis)
//   cone:      X = o + (a + u e1 + v e2) / h       (o: the apex; h > 0 on the nappe; h = 1/t grows towards the apex, h -> 0 far out)
// With the position written that way, any quadric reads A h^2 + 2 b(u, v) h + c(u, v) = 0 on a ruling in both cases (an HForm):
// seen through h, a cone is a cylinder whose "far end" h = 0 is at infinity.
struct RuledFrame { bool cone = false; V3 o, a, e1, e2; Q gu, gv, K, aa; };
inline RuledFrame ruledFrame(const Cylinder& cy) {
  Conic ref = planeCylinder(Plane{cy.a, dot(cy.a, cy.c)}, cy);
  return RuledFrame{false, cy.c, cy.a, ref.u, ref.w, dot(ref.u, ref.u), dot(ref.w, ref.w), cy.r2, dot(cy.a, cy.a)};
}
inline RuledFrame ruledFrame(const Cone& co) {
  ConeSection ref = planeCone(Plane{co.a, dot(co.a, co.v) + dot(co.a, co.a)}, co);
  return RuledFrame{true, co.v, co.a, ref.u, ref.w, dot(ref.u, ref.u), dot(ref.w, ref.w), co.k * dot(co.a, co.a), dot(co.a, co.a)};
}
inline HForm hformOn(const RuledFrame& f, const Quadric& t) {
  HForm r; const V3 mo = t.mul(f.o) + t.l;  // half the gradient at o
  r.c[0] = t.bil(f.e1, f.e1); r.c[1] = Q(2) * t.bil(f.e1, f.e2); r.c[2] = t.bil(f.e2, f.e2);
  if (!f.cone) {
    r.A = t.bil(f.a, f.a); r.b[0] = dot(mo, f.a); r.b[1] = t.bil(f.a, f.e1); r.b[2] = t.bil(f.a, f.e2);
    r.c[3] = Q(2) * dot(mo, f.e1); r.c[4] = Q(2) * dot(mo, f.e2); r.c[5] = t.at(f.o);
  } else {
    r.A = t.at(f.o); r.b[0] = dot(mo, f.a); r.b[1] = dot(mo, f.e1); r.b[2] = dot(mo, f.e2);
    r.c[3] = Q(2) * t.bil(f.a, f.e1); r.c[4] = Q(2) * t.bil(f.a, f.e2); r.c[5] = t.bil(f.a, f.a);
  }
  return r;
}
// Where the curve (quadric T1) x (sphere about sc) turns, seen along the direction s: (grad T1 / 2) . ((X - sc) x s) = 0, a quadric again.
inline Quadric turningQuadric(const Quadric& t1, const V3& sc, const V3& s) {
  // (M X + l) . S (X - sc) with S y = y x s:  X.(M^T S) X - (M^T S sc).X + (S^T l).X - l.(S sc)
  Q S[3][3];
  for (int j = 0; j < 3; ++j) { V3 ej(Q(j == 0), Q(j == 1), Q(j == 2)), col = cross(ej, s); for (int i = 0; i < 3; ++i) S[i][j] = col[i]; }
  Quadric t; Q MS[3][3];
  for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) { Q v; for (int k = 0; k < 3; ++k) v = v + t1.m[k][i] * S[k][j]; MS[i][j] = v; }
  for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) t.m[i][j] = (MS[i][j] + MS[j][i]) * Q::half();
  V3 lin;
  for (int i = 0; i < 3; ++i) { Q v; for (int j = 0; j < 3; ++j) v = v - MS[i][j] * sc[j] + S[j][i] * t1.l[j]; lin[i] = v; }
  t.l = lin * Q::half(); t.k = Q(0) - dot(t1.l, cross(sc, s));
  return t;
}

// ---------------------------------------------------------------- conic arcs inside a planar face
struct CurvePoint {
  int loop = -1, edge = -1;  // boundary edge the point lies on (edge = index of its start vertex in the loop)
  AlgReal t;                 // exact parameter along that edge, 0 <= t < 1
  int quad = 0; AlgReal x;   // exact position on the conic: quadrant and x coordinate
  double xyz[3] = {0, 0, 0};
};
struct Arc { CurvePoint from, to; };  // counter-clockwise in the (u, w) frame
struct FaceCurve {
  Conic conic;
  bool closed = false;              // the whole circle/ellipse lies in the face
  std::vector<Arc> arcs;            // maximal arcs inside the face (when !closed)
  std::vector<CurvePoint> touches;  // boundary contacts that do not split the curve
  size_t boundaryPoints = 0;
};

namespace detail {
// sign of c0 + c1*y for an algebraic y
inline int signAffine(const Q& c0, const Q& c1, const AlgReal& y) {
  if (c1.sign() == 0) return c0.sign();
  return c1.sign() * y.cmp(Q(0) - c0 / c1);
}
// Point-in-face for the point base + y*dir (y algebraic) lying in the face plane.
inline int locateOnLine(const Solid& s, const Face& f, const V3& base, const V3& dir, const AlgReal& y) {
  int k = 0;
  for (int c = 1; c < 3; ++c) if (std::fabs(f.pl.n[c].toDouble()) > std::fabs(f.pl.n[k].toDouble())) k = c;
  while (f.pl.n[k].sign() == 0) k = (k + 1) % 3;
  int i = (k + 1) % 3, j = (k + 2) % 3; bool in = false;
  for (const auto& l : f.loops)
    for (size_t e = 0; e < l.v.size(); ++e) {
      const V3& a = s.verts[l.v[e]]; const V3& b = s.verts[l.v[(e + 1) % l.v.size()]];
      int ca = signAffine(a[j] - base[j], Q(0) - dir[j], y), cb = signAffine(b[j] - base[j], Q(0) - dir[j], y);
      if ((ca > 0 && cb > 0) || (ca < 0 && cb < 0)) continue;
      // orient2d(a, b, P) = (bx-ax)(py-ay) - (by-ay)(px-ax), affine in y
      Q ex = b[i] - a[i], ey = b[j] - a[j];
      int sg = signAffine(ex * (base[j] - a[j]) - ey * (base[i] - a[i]), ex * dir[j] - ey * dir[i], y);
      if (sg == 0) {
        int c1 = signAffine(a[i] - base[i], Q(0) - dir[i], y), c2 = signAffine(b[i] - base[i], Q(0) - dir[i], y);
        if (c1 * c2 <= 0) return 0;
        continue;
      }
      if ((ca > 0) != (cb > 0)) { bool upw = cb > 0; if (upw == (sg > 0)) in = !in; }
    }
  return in ? 1 : -1;
}
}  // namespace detail

// Arcs of (plane of face) ∩ cylinder inside the face. Circle / ellipse case.
inline FaceCurve conicInFace(const Solid& s, int faceIndex, const Cylinder& cy) {
  const Face& f = s.faces[faceIndex];
  FaceCurve out; out.conic = planeCylinder(f.pl, cy);
  const Conic& k = out.conic;
  if (k.type == ConicType::Empty) return out;
  if (k.type != ConicType::Circle && k.type != ConicType::Ellipse)
    throw BoolError("curved", "plane parallel to the cylinder axis: line trimming is not part of stage 1");
  const Q uu = dot(k.u, k.u), ww = dot(k.w, k.w);
  AlgReal zero(Q(0));
  std::vector<AlgReal> sq = AlgReal::roots(Poly({Q(0) - k.alpha, Q(0), Q(1)}));
  AlgReal xmin = sq.front(), xmax = sq.back();  // -sqrt(alpha), +sqrt(alpha)

  // cyclic order on the conic: quadrant, then x (decreasing in quadrants 0,1; increasing in 2,3)
  auto less = [](CurvePoint& a, CurvePoint& b) {
    if (a.quad != b.quad) return a.quad < b.quad;
    int c = AlgReal::cmp(a.x, b.x);
    return a.quad < 2 ? c > 0 : c < 0;
  };
  auto same = [](CurvePoint& a, CurvePoint& b) { return a.quad == b.quad && AlgReal::cmp(a.x, b.x) == 0; };

  // 1. all contacts between the conic and the face boundary
  std::vector<CurvePoint> B;
  for (size_t li = 0; li < f.loops.size(); ++li) {
    const auto& lv = f.loops[li].v;
    for (size_t e = 0; e < lv.size(); ++e) {
      const V3& p0 = s.verts[lv[e]]; V3 d = s.verts[lv[(e + 1) % lv.size()]] - p0;
      for (AlgReal& t : lineCylinder(cy, p0, d)) {
        if (t.cmp(Q(0)) < 0 || t.cmp(Q(1)) >= 0) continue;  // half-open: a vertex belongs to the edge it starts
        CurvePoint b; b.loop = (int)li; b.edge = (int)e; b.t = t;
        Q px = dot(p0 - k.center, k.u), qx = dot(d, k.u), py = dot(p0 - k.center, k.w), qy = dot(d, k.w);
        b.x = t.affine(px, qx);
        int sx = b.x.sign(), sy = detail::signAffine(py, qy, t);
        b.quad = (sx > 0 && sy >= 0) ? 0 : (sx <= 0 && sy > 0) ? 1 : (sx < 0 && sy <= 0) ? 2 : 3;
        double td = t.toDouble();
        for (int c = 0; c < 3; ++c) b.xyz[c] = p0[c].toDouble() + td * d[c].toDouble();
        B.push_back(std::move(b));
      }
    }
  }
  std::sort(B.begin(), B.end(), less);
  { std::vector<CurvePoint> U; for (auto& b : B) if (U.empty() || !same(U.back(), b)) U.push_back(b); B = std::move(U); }
  out.boundaryPoints = B.size();

  // exact inside test for the conic point with given quadrant and rational x
  auto sampleInside = [&](int quad, const Q& xr) {
    AlgReal y = AlgReal::roots(Poly({Q(0) - k.beta * (Q(1) - xr * xr / k.alpha), Q(0), Q(1)}))[quad < 2 ? 1 : 0];
    int loc = detail::locateOnLine(s, f, k.center + k.u * (xr / uu), k.w * (Q(1) / ww), y);
    if (loc == 0) throw BoolError("curved", "arc sample on the face boundary");
    return loc > 0;
  };
  if (B.empty()) {  // no contact: the curve is entirely inside or entirely outside
    out.closed = sampleInside(0, AlgReal::between(zero, xmax));
    return out;
  }
  // 2. classify the open arc after each boundary point
  const size_t nb = B.size(); std::vector<char> in(nb);
  for (size_t i = 0; i < nb; ++i) {
    CurvePoint& b = B[i]; CurvePoint& nx = B[(i + 1) % nb];
    bool nextSameQuad = nb > 1 && nx.quad == b.quad && less(b, nx);
    Q xr;
    if (b.quad < 2) {  // x decreases along the curve
      AlgReal lower = nextSameQuad ? nx.x : (b.quad == 0 ? zero : xmin);
      xr = AlgReal::between(lower, b.x);
    } else {
      AlgReal upper = nextSameQuad ? nx.x : (b.quad == 2 ? zero : xmax);
      xr = AlgReal::between(b.x, upper);
    }
    in[i] = sampleInside(b.quad, xr);
  }
  // 3. merge consecutive inside arcs into maximal arcs
  bool all = true, none = true;
  for (char c : in) { all = all && c; none = none && !c; }
  if (all) { out.closed = true; out.touches = B; return out; }
  if (none) { out.touches = B; return out; }
  size_t start = 0;
  while (!(in[start] && !in[(start + nb - 1) % nb])) ++start;
  for (size_t cnt = 0, i = start; cnt < nb;) {
    if (!in[i]) {  // boundary point between two outside arcs: a mere contact
      if (!in[(i + nb - 1) % nb]) out.touches.push_back(B[i]);
      i = (i + 1) % nb; ++cnt; continue;
    }
    Arc a; a.from = B[i];
    size_t j = i;
    while (in[j]) { j = (j + 1) % nb; ++cnt; if (in[j]) out.touches.push_back(B[j]); }
    a.to = B[j]; out.arcs.push_back(std::move(a));
    i = j;
  }
  return out;
}

}  // namespace geonel::exact
