// bipoly.hpp — polynomials in two variables over Q, and the common zeros of two of them as points whose two
// coordinates are built on ONE algebraic number. First part of the generic engine (docs/GENERIC_ENGINE.md).
//
// Nothing here is specific to a kind of surface: a curve on a surface is F(x, y) = 0 in a rational chart of it.
//   * resultants and subresultants in y are polynomials in x; they are computed from their values (determinants over Q
//     at rational x) by interpolation, which needs no polynomial arithmetic in two variables and no care about
//     leading coefficients that vanish at some x.
//   * solveSystem(F, G): every real common zero as (x, y) in Q(xi)^2 for one real root xi of a resultant. Zeros that lie
//     above one another (the same x) are separated by a shear x' = x + k*y; the common root y above a root xi is then
//     unique and is read from a subresultant as a rational function of xi.
#pragma once
#include <functional>
#include "curved.hpp"

namespace geonel::exact {

struct BiPoly {
  std::vector<Poly> c;  // c[j] = coefficient of y^j, a polynomial in x
  BiPoly() {}
  explicit BiPoly(std::vector<Poly> v) : c(std::move(v)) { trim(); }
  static BiPoly constant(const Q& q) { return BiPoly({Poly({q})}); }
  static BiPoly X() { return BiPoly({Poly({Q(0), Q(1)})}); }
  static BiPoly Y() { return BiPoly({Poly(), Poly({Q(1)})}); }
  static BiPoly ofX(const Poly& p) { return BiPoly({p}); }
  static BiPoly ofY(const Poly& p) { std::vector<Poly> v; for (const Q& q : p.c) v.push_back(Poly({q})); return BiPoly(v); }
  void trim() { while (!c.empty() && c.back().deg() < 0) c.pop_back(); }
  bool isZero() const { return c.empty(); }
  int degY() const { return (int)c.size() - 1; }
  int degX() const { int d = -1; for (const Poly& p : c) d = std::max(d, p.deg()); return d; }
  Q coef(int i, int j) const { return j < (int)c.size() && i <= c[j].deg() ? c[j].c[i] : Q(0); }  // of x^i y^j
  Poly atX(const Q& x0) const { std::vector<Q> r; for (const Poly& p : c) r.push_back(p.eval(x0)); return Poly(r); }  // a polynomial in y
  Poly atY(const Q& y0) const { Poly r; for (size_t j = c.size(); j-- > 0;) r = scaled(r, y0) + c[j]; return r; }     // a polynomial in x
  Q at(const Q& x0, const Q& y0) const { return atX(x0).eval(y0); }
  BiPoly dY() const { std::vector<Poly> r; for (size_t j = 1; j < c.size(); ++j) r.push_back(scaled(c[j], Q((long long)j))); return BiPoly(r); }
  BiPoly dX() const { std::vector<Poly> r; for (const Poly& p : c) r.push_back(derivative(p)); return BiPoly(r); }
  BiPoly swapXY() const {
    const int dx = degX(); std::vector<Poly> r;
    for (int i = 0; i <= dx; ++i) { std::vector<Q> v; for (int j = 0; j <= degY(); ++j) v.push_back(coef(i, j)); r.push_back(Poly(v)); }
    return BiPoly(r);
  }
};
inline BiPoly operator+(const BiPoly& a, const BiPoly& b) {
  std::vector<Poly> r(std::max(a.c.size(), b.c.size()));
  for (size_t j = 0; j < r.size(); ++j) r[j] = (j < a.c.size() ? a.c[j] : Poly()) + (j < b.c.size() ? b.c[j] : Poly());
  return BiPoly(r);
}
inline BiPoly scaled(const BiPoly& a, const Q& s) { std::vector<Poly> r; for (const Poly& p : a.c) r.push_back(scaled(p, s)); return BiPoly(r); }
inline BiPoly operator-(const BiPoly& a, const BiPoly& b) { return a + scaled(b, Q(-1)); }
inline BiPoly operator*(const BiPoly& a, const BiPoly& b) {
  if (a.isZero() || b.isZero()) return BiPoly();
  std::vector<Poly> r(a.c.size() + b.c.size() - 1);
  for (size_t i = 0; i < a.c.size(); ++i) { if (a.c[i].deg() < 0) continue; for (size_t j = 0; j < b.c.size(); ++j) if (b.c[j].deg() >= 0) r[i + j] = r[i + j] + a.c[i] * b.c[j]; }
  return BiPoly(r);
}
inline BiPoly timesX(const BiPoly& a, const Poly& p) { std::vector<Poly> r; for (const Poly& q : a.c) r.push_back(q * p); return BiPoly(r); }
inline BiPoly power(const BiPoly& a, int n) { BiPoly r = BiPoly::constant(Q(1)); for (int i = 0; i < n; ++i) r = r * a; return r; }
// F(x - k*y, y): in the new variables (x' = x + k*y, y) the same curve
inline BiPoly sheared(const BiPoly& F, const Q& k) {
  if (k.sign() == 0) return F;
  const BiPoly S = F.swapXY(), lin = BiPoly::X() - scaled(BiPoly::Y(), k);  // S.c[i] = coefficient of x^i, a polynomial in y
  BiPoly r;
  for (size_t i = S.c.size(); i-- > 0;) r = r * lin + BiPoly::ofY(S.c[i]);
  return r;
}
// (c*x + d)^degX * F((a*x + b) / (c*x + d), y): the curve in another chart of the same line of x values
inline BiPoly mobiusX(const BiPoly& F, const Q& a, const Q& b, const Q& c, const Q& d) {
  const int dx = F.degX(); const Poly num({b, a}), den({d, c});
  std::vector<Poly> pn{Poly({Q(1)})}, pd{Poly({Q(1)})};
  for (int i = 1; i <= dx; ++i) { pn.push_back(pn.back() * num); pd.push_back(pd.back() * den); }
  std::vector<Poly> r;
  for (const Poly& p : F.c) { Poly s; for (int i = 0; i <= p.deg(); ++i) s = s + scaled(pn[i] * pd[dx - i], p.c[i]); r.push_back(s); }
  return BiPoly(r);
}
inline BiPoly mobiusY(const BiPoly& F, const Q& a, const Q& b, const Q& c, const Q& d) { return mobiusX(F.swapXY(), a, b, c, d).swapXY(); }

// ---------------------------------------------------------------- exact intervals with rational ends
struct QI { Q lo, hi; };
inline QI operator+(const QI& a, const QI& b) { return {a.lo + b.lo, a.hi + b.hi}; }
inline QI operator*(const QI& a, const QI& b) {
  Q p[4] = {a.lo * b.lo, a.lo * b.hi, a.hi * b.lo, a.hi * b.hi}; QI r{p[0], p[0]};
  for (int i = 1; i < 4; ++i) { if (p[i] < r.lo) r.lo = p[i]; if (p[i] > r.hi) r.hi = p[i]; }
  return r;
}
inline QI rangeOn(const Poly& p, const QI& x) { QI r{Q(0), Q(0)}; for (size_t i = p.c.size(); i-- > 0;) r = r * x + QI{p.c[i], p.c[i]}; return r; }
inline QI rangeOn(const BiPoly& F, const QI& x, const QI& y) { QI r{Q(0), Q(0)}; for (size_t j = F.c.size(); j-- > 0;) r = r * y + rangeOn(F.c[j], x); return r; }
inline bool excludesZero(const QI& r) { return r.lo.sign() > 0 || r.hi.sign() < 0; }

// ---------------------------------------------------------------- values at points with algebraic coordinates
// p(x) for a number x; F(x, y) for two numbers that are rational or share one root
inline AlgReal valueAt(const Poly& p, const AlgReal& x) { return x.apply(p); }
inline AlgReal valueAt(const BiPoly& F, const AlgReal& x, const AlgReal& y) {
  AlgReal r(Q(0));
  for (size_t j = F.c.size(); j-- > 0;) r = AlgReal::sum(AlgReal::times(r, y), valueAt(F.c[j], x));
  return r;
}
// exact sign of F(x, y); an interval evaluation over the enclosures of x and y comes first
inline int signAt(const BiPoly& F, const AlgReal& x, const AlgReal& y) {
  if (F.isZero()) return 0;
  for (int it = 0; it < 3; ++it) {
    const Iv xi = x.approx(), yi = y.approx(); Iv r{0, 0};
    for (size_t j = F.c.size(); j-- > 0;) {
      Iv cj{0, 0};
      for (size_t i = F.c[j].c.size(); i-- > 0;) cj = cj * xi + iv(F.c[j].c[i]);
      r = r * yi + cj;
    }
    const int s = sgn(r);
    if (s != 2) return s;
    x.tighten(); y.tighten();
  }
  return valueAt(F, x, y).sign();
}

// ---------------------------------------------------------------- resultants and subresultants by interpolation
namespace detail {
inline Q detQ(std::vector<std::vector<Q>> M) {
  const size_t n = M.size(); Q det(1);
  for (size_t col = 0; col < n; ++col) {
    size_t piv = col; while (piv < n && M[piv][col].sign() == 0) ++piv;
    if (piv == n) return Q(0);
    if (piv != col) { std::swap(M[piv], M[col]); det = Q(0) - det; }
    det = det * M[col][col];
    const Q inv = Q(1) / M[col][col];
    for (size_t r = col + 1; r < n; ++r) {
      if (M[r][col].sign() == 0) continue;
      const Q f = M[r][col] * inv;
      for (size_t k = col + 1; k < n; ++k) if (M[col][k].sign() != 0) M[r][k] = M[r][k] - f * M[col][k];
    }
  }
  return det;
}
// coefficient of y^j in the k-th subresultant of a (formal degree m) and b (formal degree n): polynomials in y over Q
inline Q subresValue(const std::vector<Q>& a, const std::vector<Q>& b, int k, int j) {
  const int m = (int)a.size() - 1, n = (int)b.size() - 1, N = m + n - 2 * k;
  if (N == 0) return Q(1);
  std::vector<std::vector<Q>> M(N, std::vector<Q>(N));
  auto fill = [&](int row, const std::vector<Q>& p, int shift) {  // the polynomial y^shift * p
    auto at = [&](int e) { const int i = e - shift; return i >= 0 && i < (int)p.size() ? p[i] : Q(0); };
    for (int t = 0; t + 1 < N; ++t) M[row][t] = at(m + n - k - 1 - t);
    M[row][N - 1] = at(j);
  };
  for (int r = 0; r < n - k; ++r) fill(r, a, n - k - 1 - r);
  for (int r = 0; r < m - k; ++r) fill(n - k + r, b, m - k - 1 - r);
  return detQ(std::move(M));
}
// determinant of an integer matrix without fractions (Bareiss): every division is exact
inline BigInt detZ(std::vector<std::vector<BigInt>> M) {
  const size_t n = M.size(); BigInt prev(1); bool neg = false;
  for (size_t col = 0; col + 1 < n; ++col) {
    size_t piv = col; while (piv < n && M[piv][col].isZero()) ++piv;
    if (piv == n) return BigInt(0);
    if (piv != col) { std::swap(M[piv], M[col]); neg = !neg; }
    for (size_t r = col + 1; r < n; ++r) {
      for (size_t k = col + 1; k < n; ++k) {
        BigInt v = M[r][k] * M[col][col];
        if (!M[r][col].isZero() && !M[col][k].isZero()) v = v - M[r][col] * M[col][k];
        M[r][k] = prev.isOne() || v.isZero() ? v : v / prev;
      }
    }
    prev = M[col][col];
  }
  return neg ? -M[n - 1][n - 1] : M[n - 1][n - 1];
}
// the same as subresValue for integer coefficients
inline BigInt subresValueZ(const std::vector<BigInt>& a, const std::vector<BigInt>& b, int k, int j) {
  const int m = (int)a.size() - 1, n = (int)b.size() - 1, N = m + n - 2 * k;
  if (N == 0) return BigInt(1);
  std::vector<std::vector<BigInt>> M(N, std::vector<BigInt>(N));
  auto fill = [&](int row, const std::vector<BigInt>& p, int shift) {
    auto at = [&](int e) { const int i = e - shift; return i >= 0 && i < (int)p.size() ? p[i] : BigInt(0); };
    for (int t = 0; t + 1 < N; ++t) M[row][t] = at(m + n - k - 1 - t);
    M[row][N - 1] = at(j);
  };
  for (int r = 0; r < n - k; ++r) fill(r, a, n - k - 1 - r);
  for (int r = 0; r < m - k; ++r) fill(n - k + r, b, m - k - 1 - r);
  return detZ(std::move(M));
}
// F times the smallest positive integer that makes all coefficients integers; returns that integer
inline BigInt clearDenominators(const BiPoly& F, std::vector<std::vector<BigInt>>& out) {
  BigInt l(1);
  for (const Poly& p : F.c) for (const Q& c : p.c) if (!c.d.isOne()) { const BigInt g = BigInt::gcd(l, c.d); l = l * (g.isOne() ? c.d : c.d / g); }
  out.clear();
  for (const Poly& p : F.c) { out.emplace_back(); for (const Q& c : p.c) out.back().push_back(c.d.isOne() ? (l.isOne() ? c.n : c.n * l) : c.n * (l / c.d)); }
  return l;
}
inline BigInt evalZ(const std::vector<BigInt>& p, long long x) { BigInt r(0); const BigInt X(x); for (size_t i = p.size(); i-- > 0;) r = r * X + p[i]; return r; }
inline Q samplePoint(int i) { return Q((long long)((i + 1) / 2 * ((i & 1) ? 1 : -1))); }  // 0, 1, -1, 2, -2, ...
}  // namespace detail
// The coefficient of y^j in the k-th subresultant of F and G with respect to y, a polynomial in x.
// k = 0, j = 0 is the resultant (with the formal degrees degY of both).
inline Poly subresCoef(const BiPoly& F, const BiPoly& G, int k, int j) {
  const int m = F.degY(), n = G.degY();
  if (m < 0 || n < 0) return Poly();
  if (k == m && k == n) return j < (int)G.c.size() ? G.c[j] : Poly();  // (by convention the last subresultant is the polynomial itself)
  const int D = (n - k) * std::max(0, F.degX()) + (m - k) * std::max(0, G.degX());
  // integers throughout: the determinant of (lF F, lG G) is lF^(n-k) lG^(m-k) times the one wanted
  std::vector<std::vector<BigInt>> FZ, GZ; const BigInt lF = detail::clearDenominators(F, FZ), lG = detail::clearDenominators(G, GZ);
  BigInt scale(1); for (int i = 0; i < n - k; ++i) scale = scale * lF; for (int i = 0; i < m - k; ++i) scale = scale * lG;
  std::vector<Q> xs, ys;
  for (int i = 0; i <= D; ++i) {
    const long long x0 = (long long)((i + 1) / 2) * ((i & 1) ? 1 : -1);
    std::vector<BigInt> a, b;
    for (const auto& p : FZ) a.push_back(detail::evalZ(p, x0));
    for (const auto& p : GZ) b.push_back(detail::evalZ(p, x0));
    xs.push_back(Q(x0)); ys.push_back(Q(detail::subresValueZ(a, b, k, j), scale));
  }
  return detail::interpolate(xs, ys);
}
inline Poly resultantY(const BiPoly& F, const BiPoly& G) { return subresCoef(F, G, 0, 0); }

// ---------------------------------------------------------------- factors
inline Poly contentX(const BiPoly& F) { Poly g; for (const Poly& p : F.c) { workCheck(); g = polyGcd(g, p); } return g; }  // monic gcd of the coefficients: the factor in x alone
inline BiPoly divideX(const BiPoly& F, const Poly& p) { std::vector<Poly> r; for (const Poly& q : F.c) r.push_back(polyDiv(q, p)); return BiPoly(r); }
// removes the factor p(x) as often as it divides F; returns how often
inline int stripX(BiPoly& F, const Poly& p) {
  int n = 0;
  for (;; ++n) { bool all = !F.isZero(); for (const Poly& q : F.c) if (polyRem(q, p).deg() >= 0) all = false; if (!all) return n; F = divideX(F, p); }
}
inline int stripY(BiPoly& F, const Poly& p) { BiPoly S = F.swapXY(); const int n = stripX(S, p); if (n) F = S.swapXY(); return n; }
namespace detail {
inline BiPoly primitiveY(const BiPoly& F) { const Poly g = contentX(F); return g.deg() >= 1 ? divideX(F, g) : F; }
inline BiPoly pseudoRem(BiPoly a, const BiPoly& b) {  // lc(b)^e * a mod b, with respect to y
  const int n = b.degY(); const Poly& lb = b.c.back();
  while (a.degY() >= n && !a.isZero()) {
    const int d = a.degY() - n; const Poly la = a.c.back();
    BiPoly t = timesX(a, lb);
    for (int j = 0; j <= n; ++j) t.c[j + d] = t.c[j + d] + scaled(b.c[j] * la, Q(-1));
    t.trim(); a = std::move(t);
  }
  return a;
}
}  // namespace detail
// the greatest common divisor of two polynomials, up to a constant factor (y-primitive part times the common factor in x)
inline BiPoly biGcd(const BiPoly& F, const BiPoly& G) {
  if (F.isZero()) return G;
  if (G.isZero()) return F;
  const Poly cg = polyGcd(contentX(F), contentX(G));
  BiPoly a = detail::primitiveY(F), b = detail::primitiveY(G);
  if (a.degY() < b.degY()) std::swap(a, b);
  while (!b.isZero() && b.degY() >= 1) { workCheck(); BiPoly r = detail::primitiveY(detail::pseudoRem(a, b)); a = std::move(b); b = std::move(r); }
  BiPoly g = b.isZero() ? a : BiPoly::constant(Q(1));
  if (!g.isZero() && g.c.back().deg() >= 0) g = scaled(g, Q(1) / g.c.back().c.back());
  return cg.deg() >= 1 ? timesX(g, cg) : g;
}
// exact quotient F / G (G must divide F)
inline BiPoly biDivide(BiPoly F, const BiPoly& G) {
  const int n = G.degY(); const Poly& lg = G.c.back();
  if (F.isZero()) return F;
  std::vector<Poly> q(std::max(0, F.degY() - n) + 1);
  while (!F.isZero() && F.degY() >= n) {
    const int d = F.degY() - n; const Poly f = polyDiv(F.c.back(), lg);
    if (polyRem(F.c.back(), lg).deg() >= 0) throw std::logic_error("biDivide: not divisible");
    q[d] = f;
    for (int j = 0; j <= n; ++j) F.c[j + d] = F.c[j + d] + scaled(G.c[j] * f, Q(-1));
    F.trim();
  }
  if (!F.isZero()) throw std::logic_error("biDivide: not divisible");
  return BiPoly(q);
}
inline bool isConstant(const BiPoly& F) { return F.degY() <= 0 && F.degX() <= 0; }
// no factor occurs twice (as a curve: the same zero set)
inline BiPoly squareFree(const BiPoly& F) {
  if (F.isZero()) return F;
  const Poly cx = contentX(F); BiPoly P = cx.deg() >= 1 ? divideX(F, cx) : F;  // P: primitive with respect to y
  if (P.degY() >= 1) { const BiPoly g = biGcd(P, P.dY()); if (!isConstant(g)) P = biDivide(P, g); }
  return cx.deg() >= 1 ? timesX(P, squareFree(cx)) : P;
}

// ---------------------------------------------------------------- common zeros of two curves
struct Pt2 {
  AlgReal x, y;  // rational, or both built on one root
  AlgReal xw;    // the same value as x, but as a root of the resultant in x where that is known (cheap to sort and to compare)
};
struct NotCoprime : std::runtime_error { NotCoprime() : std::runtime_error("solveSystem: the two curves share a component") {} };
// All real common zeros of F and G (which must not share a factor). Each zero once, whatever its multiplicity.
// keepX (optional): only the zeros whose x passes are wanted - the others are dropped before their y is computed (the
// expensive step, in the field of that x). The caller's test must be exact.
// alsoOn (optional): only the zeros that lie on this third curve too are wanted. Their x (in each direction tried) is
// then built as a root of the common factor of the two resultants - a field of much lower degree to compute y in.
// (Zeros that are not on the third curve may still be returned.)
inline std::vector<Pt2> solveSystem(const BiPoly& F, const BiPoly& G, const std::function<bool(const AlgReal&)>* keepX = nullptr, const BiPoly* alsoOn = nullptr) {
  workCheck();
  if (F.isZero() || G.isZero()) throw NotCoprime();
  if (isConstant(F) || isConstant(G)) return {};
  if (F.degX() <= 1 && F.degY() <= 1 && G.degX() <= 1 && G.degY() <= 1 && F.coef(1, 1).sign() == 0 && G.coef(1, 1).sign() == 0) {  // two straight lines: Cramer's rule
    const Q a1 = F.coef(1, 0), b1 = F.coef(0, 1), c1 = F.coef(0, 0), a2 = G.coef(1, 0), b2 = G.coef(0, 1), c2 = G.coef(0, 0), det = a1 * b2 - a2 * b1;
    if (det.sign() == 0) { if ((a1 * c2 - a2 * c1).sign() == 0 && (b1 * c2 - b2 * c1).sign() == 0) throw NotCoprime(); return {}; }
    Pt2 p; p.x = p.xw = AlgReal((b1 * c2 - b2 * c1) / det); p.y = AlgReal((a2 * c1 - a1 * c2) / det); return {p};
  }
  // the x values of all zeros: roots of the plain resultant (or of the polynomial in x alone)
  Poly R0;
  if (F.degY() == 0 && G.degY() == 0) { if (polyGcd(F.c[0], G.c[0]).deg() >= 1) throw NotCoprime(); return {}; }
  if (F.degY() == 0) R0 = F.c[0]; else if (G.degY() == 0) R0 = G.c[0]; else R0 = resultantY(F, G);
  if (R0.deg() < 0) throw NotCoprime();
  std::vector<AlgReal> xs = AlgReal::roots(R0);
  if (xs.empty()) return {};
  static const long long shears[][2] = {{0, 1}, {1, 1}, {-1, 1}, {1, 2}, {-1, 2}, {2, 1}, {-2, 1}, {1, 3}, {-1, 3}, {3, 1}, {-3, 1}, {2, 3}, {-2, 3}, {3, 2}, {-3, 2}, {1, 5}, {-1, 5}, {5, 1}, {-5, 1}};
  for (const auto& sh : shears) {
    const Q k = Q(BigInt(sh[0]), BigInt(sh[1]));
    const BiPoly Fs = sheared(F, k), Gs = sheared(G, k);
    const int m = Fs.degY(), n = Gs.degY();
    if (m < 1 || n < 1) continue;
    Poly R = k.sign() == 0 ? R0 : resultantY(Fs, Gs);
    if (R.deg() < 0) continue;  // (this direction is not generic)
    if (alsoOn) {
      const BiPoly Hs = sheared(*alsoOn, k);
      if (Hs.degY() >= 1) { const Poly R2 = resultantY(Fs, Hs); if (R2.deg() >= 1) { R = polyGcd(R, R2); if (R.deg() < 1) return {}; } }
    }
    const Poly& lcF = Fs.c.back(); const Poly& lcG = Gs.c.back();
    std::vector<std::vector<Poly>> sres(std::min(m, n) + 1);  // sres[k'][j], computed when first needed
    auto coef = [&](int kk, int j) -> const Poly& { if (sres[kk].empty()) for (int jj = 0; jj <= kk; ++jj) sres[kk].push_back(subresCoef(Fs, Gs, kk, jj)); return sres[kk][j]; };
    std::vector<Pt2> pts; bool ok = true;
    for (AlgReal& xi : AlgReal::roots(R)) {
      if (keepX && k.sign() == 0 && !(*keepX)(xi)) continue;
      if ((lcF.deg() > 0 || lcG.deg() > 0) && xi.signOf(lcF) == 0 && xi.signOf(lcG) == 0) { ok = false; break; }  // a common zero at infinity above xi
      int kk = 1;
      while (kk <= std::min(m, n) && xi.signOf(coef(kk, kk)) == 0) ++kk;
      if (kk > std::min(m, n)) { ok = false; break; }
      // the common factor above xi is the kk-th subresultant; it must be c * (y - y0)^kk
      std::vector<AlgReal> cj; for (int j = 0; j <= kk; ++j) cj.push_back(xi.apply(coef(kk, j)));
      const AlgReal y0 = algDivide(cj[kk - 1], cj[kk]).affine(Q(0), Q(-1) / Q((long long)kk));
      if (kk >= 2) {
        AlgReal pw = cj[kk]; long long binom = 1;  // c * C(kk, j) * (-y0)^(kk - j) for j = kk, kk - 1, ...
        const AlgReal my0 = y0.affine(Q(0), Q(-1));
        for (int j = kk - 1; j >= 0 && ok; --j) {
          pw = AlgReal::times(pw, my0); binom = binom * (j + 1) / (kk - j);
          if (AlgReal::cmp(cj[j], pw.affine(Q(0), Q(binom))) != 0) ok = false;
        }
        if (!ok) break;
      }
      Pt2 p; p.y = y0; p.x = k.sign() == 0 ? xi : AlgReal::combine(Q(0), Q(1), xi, Q(0) - k, y0, Q(0), xi); p.xw = p.x;
      pts.push_back(std::move(p));
    }
    if (!ok) continue;
    if (k.sign() != 0) {  // name each x as a root of the plain resultant: it is one of them, and they are apart from each other
      for (Pt2& p : pts) {
        for (int guard = 0;; ++guard) {
          if (guard > 400) throw std::logic_error("solveSystem: a zero does not match any root of the resultant");
          const Q lo = p.x.lo(), hi = p.x.hi(); int hit = -1, cnt = 0;
          for (size_t i = 0; i < xs.size(); ++i) { if (xs[i].hi() < lo || xs[i].lo() > hi) continue; ++cnt; hit = (int)i; }
          if (cnt == 1) { p.xw = xs[hit]; break; }
          if (cnt == 0) throw std::logic_error("solveSystem: a zero does not match any root of the resultant");
          p.x.tighten(); for (AlgReal& a : xs) a.tighten();
        }
      }
    }
    return pts;
  }
  throw std::runtime_error("solveSystem: no separating direction found");
}

// A square root joins a field: e and all of nums are rational or built on one root (like the coordinates of a point).
// On return w = sign * sqrt(e), and w and nums are built on ONE root again (a new one, when the old field does not hold
// the square root). False when e < 0. The predicates stay "a polynomial at one algebraic number".
inline bool withSqrt(const AlgReal& e, int sign, std::vector<AlgReal*> nums, AlgReal& w) {
  const int se = e.sign();
  if (se < 0) return false;
  if (se == 0) { w = AlgReal(Q(0)); return true; }
  const AlgReal* host = e.isRational() ? nullptr : &e;
  for (AlgReal* n : nums) if (!host && !n->isRational()) host = n;
  auto pick = [&](std::vector<AlgReal> rs) { for (AlgReal& r : rs) if (r.sign() == sign) { w = r; return true; } return false; };
  if (!host) {  // everything rational: w is rational or a root of t^2 - e
    if (!pick(AlgReal::roots(Poly({Q(0) - e.lo(), Q(0), Q(1)})))) throw std::logic_error("withSqrt: no root");
    return true;
  }
  for (AlgReal* n : nums) if (!n->isRational() && !AlgReal::sameBase(*n, *host)) throw std::logic_error("withSqrt: numbers built on different roots");
  const AlgReal r0 = host->baseRoot(); const Poly ge = e.isRational() ? Poly({e.lo()}) : e.inBase();
  const BiPoly F = BiPoly::ofX(r0.basePoly()), G = BiPoly::Y() * BiPoly::Y() - BiPoly::ofX(ge);
  for (const Pt2& pt : solveSystem(F, G)) {
    if (pt.y.sign() != sign) continue;
    if (std::fabs(pt.x.toDouble() - r0.toDouble()) > 1e-6 * (1 + std::fabs(r0.toDouble())) || AlgReal::cmp(pt.x, r0) != 0) continue;
    for (AlgReal* n : nums) if (!n->isRational()) *n = pt.x.apply(n->inBase());
    w = pt.y; return true;
  }
  throw std::logic_error("withSqrt: the root was not found again");
}

}  // namespace geonel::exact
