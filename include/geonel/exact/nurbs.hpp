// nurbs.hpp — NURBS surfaces with rational data, and their exact decomposition into rational Bezier patches.
//
// First step of M5 (docs/M5_NURBS.md, N0). Nothing here is approximate: control points, weights and knots are
// rationals (every finite double is one: Q::fromDouble), knot insertion uses only + - * /, so the patches are the same
// surface as the input, piece by piece. A patch over (s, t) in [0, 1]^2 is a rational chart in the sense of the
// generic engine: its homogeneous coordinates are polynomials in s and t with rational coefficients (power()).
//
// Also here: NURBS curves, and the surfaces made from them by moving along a line (extrude) or turning round an axis
// (revolve), exactly.
//
// Not here yet: solids with NURBS faces, intersections, trimming. This header does not touch the Boolean.
#pragma once
#include "brep.hpp"
#include <array>
#include <vector>

namespace geonel::exact {

using H4 = std::array<Q, 4>;  // homogeneous point (w x, w y, w z, w)
inline H4 toH(const V3& p, const Q& w) { return {p[0] * w, p[1] * w, p[2] * w, w}; }
inline V3 fromH(const H4& h) {
  if (h[3].sign() == 0) throw std::domain_error("fromH: weight zero");
  return V3(h[0] / h[3], h[1] / h[3], h[2] / h[3]);
}

namespace nurbs_detail {
using Pt = std::vector<Q>;  // a control "point" of any dimension (a whole row or column of homogeneous points)
inline Pt lerp(const Pt& a, const Pt& b, const Q& t) {  // (1 - t) a + t b
  Pt r(a.size()); const Q s = Q(1) - t;
  for (size_t i = 0; i < a.size(); ++i) r[i] = a[i] * s + b[i] * t;
  return r;
}
// knots: non-decreasing, size = (number of control points) + deg + 1, no knot repeated more than deg + 1 times, inner
// knots (strictly inside the domain) at most deg times (the surface stays connected), a domain of positive length
inline void checkKnots(int deg, const std::vector<Q>& k, size_t n, const char* dir) {
  auto bad = [&](const std::string& m) { throw BoolError("input", std::string("NURBS (") + dir + "): " + m); };
  if (deg < 1) bad("degree must be at least 1");
  if (n < (size_t)deg + 1) bad("fewer control points than degree + 1");
  if (k.size() != n + deg + 1) bad("the number of knots must be the number of control points + degree + 1");
  for (size_t i = 0; i + 1 < k.size(); ++i) if (k[i] > k[i + 1]) bad("knots must not decrease");
  const Q &a = k[deg], &b = k[n];
  if (!(a < b)) bad("empty parameter domain");
  for (size_t i = 0; i < k.size();) {
    size_t j = i; while (j < k.size() && k[j] == k[i]) ++j;
    const size_t mult = j - i; const bool inner = a < k[i] && k[i] < b;
    if (mult > (size_t)deg + 1 || (inner && mult > (size_t)deg)) bad("a knot is repeated too often (the surface would fall apart there)");
    i = j;
  }
}
// index s with k[s] <= u < k[s+1] inside the domain [k[deg], k[n]]; for u = k[n] the last non-empty span
inline int findSpan(int deg, const std::vector<Q>& k, size_t n, const Q& u) {
  if (u < k[deg] || u > k[n]) throw std::domain_error("NURBS: parameter outside the domain");
  int s = (int)n - 1;
  if (u < k[n]) { s = deg; while (!(u < k[s + 1])) ++s; }
  else while (k[s] == k[s + 1]) --s;
  return s;
}
// de Boor's algorithm: the point at u
inline Pt deBoor(int deg, const std::vector<Q>& k, const std::vector<Pt>& c, const Q& u) {
  const int s = findSpan(deg, k, c.size(), u);
  std::vector<Pt> d(c.begin() + (s - deg), c.begin() + s + 1);
  for (int r = 1; r <= deg; ++r)
    for (int j = deg; j >= r; --j) {
      const int i = s - deg + j;
      const Q al = (u - k[i]) / (k[i + deg - r + 1] - k[i]);
      d[j] = lerp(d[j - 1], d[j], al);
    }
  return d[deg];
}
// Boehm's knot insertion: the same curve with u added to the knots once (u inside the domain, below its end)
inline void insertKnot(int deg, std::vector<Q>& k, std::vector<Pt>& c, const Q& u) {
  int s = 0; while (!(k[s] <= u && u < k[s + 1])) ++s;
  std::vector<Pt> nc; nc.reserve(c.size() + 1);
  for (int i = 0; i <= (int)c.size(); ++i) {
    if (i <= s - deg) nc.push_back(c[i]);
    else if (i > s) nc.push_back(c[i - 1]);
    else nc.push_back(lerp(c[i - 1], c[i], (u - k[i]) / (k[i + deg] - k[i])));
  }
  k.insert(k.begin() + s + 1, u); c = std::move(nc);
}
struct Segment { Q a, b; std::vector<Pt> c; };  // one Bezier piece over [a, b]: deg + 1 control points
// Cuts the curve into its Bezier pieces: every breakpoint of the domain is inserted until it has multiplicity deg.
inline std::vector<Segment> bezierSegments(int deg, std::vector<Q> k, std::vector<Pt> c) {
  const Q a = k[deg], b = k[c.size()];
  std::vector<Q> breaks;
  for (const Q& x : k) if (a <= x && x <= b && (breaks.empty() || breaks.back() < x)) breaks.push_back(x);
  for (const Q& x : breaks) {
    int mult = 0; for (const Q& y : k) mult += y == x;
    if (x == b) {  // the end of the domain: knots are added from the left side of it, which needs a mirrored insertion
      if (mult >= deg) continue;
      // mirror the parameter (u -> -u), insert at the start of the mirrored domain, mirror back
      std::vector<Q> mk(k.rbegin(), k.rend()); for (Q& y : mk) y = -y;
      std::vector<Pt> mc(c.rbegin(), c.rend());
      for (; mult < deg; ++mult) insertKnot(deg, mk, mc, -x);
      k.assign(mk.rbegin(), mk.rend()); for (Q& y : k) y = -y;
      c.assign(mc.rbegin(), mc.rend());
      continue;
    }
    for (; mult < deg; ++mult) insertKnot(deg, k, c, x);
  }
  std::vector<Segment> out;
  for (size_t i = 0; i + 1 < breaks.size(); ++i) {
    int s = 0; while (!(k[s] == breaks[i] && breaks[i] < k[s + 1])) ++s;  // the last knot equal to the left end
    out.push_back({breaks[i], breaks[i + 1], std::vector<Pt>(c.begin() + (s - deg), c.begin() + s + 1)});
  }
  return out;
}
inline Q binom(int n, int k) { Q r(1); for (int i = 1; i <= k; ++i) r = r * Q(n - k + i) / Q(i); return r; }
}  // namespace nurbs_detail

// One rational Bezier patch: the piece of the surface over [u0, u1] x [v0, v1], with its own parameters (s, t) in [0, 1]^2
// (u = u0 + s (u1 - u0), v = v0 + t (v1 - v0)).
struct BezierPatch {
  int du = 0, dv = 0;
  Q u0, u1, v0, v1;
  std::vector<H4> h;  // (du + 1) x (dv + 1) homogeneous control points, h[i * (dv + 1) + j]
  const H4& at(int i, int j) const { return h[(size_t)i * (dv + 1) + j]; }
  // the homogeneous point at (s, t), by de Casteljau
  H4 evalH(const Q& s, const Q& t) const {
    std::vector<H4> col(du + 1);
    for (int i = 0; i <= du; ++i) {
      std::vector<H4> r(h.begin() + (size_t)i * (dv + 1), h.begin() + (size_t)(i + 1) * (dv + 1));
      for (int lvl = dv; lvl >= 1; --lvl) for (int j = 0; j < lvl; ++j) for (int c = 0; c < 4; ++c) r[j][c] = r[j][c] * (Q(1) - t) + r[j + 1][c] * t;
      col[i] = r[0];
    }
    for (int lvl = du; lvl >= 1; --lvl) for (int i = 0; i < lvl; ++i) for (int c = 0; c < 4; ++c) col[i][c] = col[i][c] * (Q(1) - s) + col[i + 1][c] * s;
    return col[0];
  }
  V3 eval(const Q& s, const Q& t) const { return fromH(evalH(s, t)); }
  // The chart as polynomials: component c of the homogeneous point is the sum of power()[c][a][b] s^a t^b.
  std::array<std::vector<std::vector<Q>>, 4> power() const {
    using nurbs_detail::binom;
    std::array<std::vector<std::vector<Q>>, 4> out;
    for (int c = 0; c < 4; ++c) {
      out[c].assign(du + 1, std::vector<Q>(dv + 1));
      for (int a = 0; a <= du; ++a) for (int b = 0; b <= dv; ++b) {
        Q sum;
        for (int i = 0; i <= a; ++i) for (int j = 0; j <= b; ++j) {
          Q term = binom(du, a) * binom(a, i) * binom(dv, b) * binom(b, j) * at(i, j)[c];
          sum = ((a - i + b - j) % 2) ? sum - term : sum + term;
        }
        out[c][a][b] = sum;
      }
    }
    return out;
  }
};

struct NurbsSurface {
  int du = 0, dv = 0;
  std::vector<Q> ku, kv;  // knots
  int nu = 0, nv = 0;     // numbers of control points
  std::vector<H4> h;      // homogeneous control points, h[i * nv + j]
  const H4& at(int i, int j) const { return h[(size_t)i * nv + j]; }

  // From points and weights (weights must be positive; an empty list means all 1). Throws BoolError("input") when the
  // data is not a surface this kernel accepts.
  static NurbsSurface make(int du, int dv, std::vector<Q> ku, std::vector<Q> kv, const std::vector<V3>& pts, const std::vector<Q>& w = {}) {
    NurbsSurface s; s.du = du; s.dv = dv; s.ku = std::move(ku); s.kv = std::move(kv);
    if (du < 1 || dv < 1) throw BoolError("input", "NURBS: degree must be at least 1");
    const long long cu = (long long)s.ku.size() - du - 1, cv = (long long)s.kv.size() - dv - 1;
    if (cu < du + 1 || cv < dv + 1 || (size_t)(cu * cv) != pts.size()) throw BoolError("input", "NURBS: the numbers of knots and control points do not fit");
    if (!w.empty() && w.size() != pts.size()) throw BoolError("input", "NURBS: one weight per control point");
    s.nu = (int)cu; s.nv = (int)cv;
    for (size_t i = 0; i < pts.size(); ++i) {
      const Q wi = w.empty() ? Q(1) : w[i];
      if (wi.sign() <= 0) throw BoolError("input", "NURBS: weights must be positive");
      s.h.push_back(toH(pts[i], wi));
    }
    nurbs_detail::checkKnots(du, s.ku, (size_t)s.nu, "u");
    nurbs_detail::checkKnots(dv, s.kv, (size_t)s.nv, "v");
    return s;
  }
  Q uMin() const { return ku[du]; }
  Q uMax() const { return ku[nu]; }
  Q vMin() const { return kv[dv]; }
  Q vMax() const { return kv[nv]; }

  // The homogeneous point at (u, v), by de Boor's algorithm on the control net as given (no decomposition).
  H4 evalH(const Q& u, const Q& v) const {
    using namespace nurbs_detail;
    std::vector<Pt> rows(nu);
    for (int i = 0; i < nu; ++i) for (int j = 0; j < nv; ++j) for (int c = 0; c < 4; ++c) rows[i].push_back(at(i, j)[c]);
    const Pt row = deBoor(du, ku, rows, u);  // a curve in v
    std::vector<Pt> cs(nv);
    for (int j = 0; j < nv; ++j) cs[j] = Pt(row.begin() + 4 * j, row.begin() + 4 * j + 4);
    const Pt p = deBoor(dv, kv, cs, v);
    return {p[0], p[1], p[2], p[3]};
  }
  V3 eval(const Q& u, const Q& v) const { return fromH(evalH(u, v)); }

  // The surface as rational Bezier patches, exactly: ordered by u interval, then by v interval.
  std::vector<BezierPatch> patches() const {
    using namespace nurbs_detail;
    std::vector<Pt> rows(nu);
    for (int i = 0; i < nu; ++i) for (int j = 0; j < nv; ++j) for (int c = 0; c < 4; ++c) rows[i].push_back(at(i, j)[c]);
    std::vector<BezierPatch> out;
    for (const Segment& su : bezierSegments(du, ku, rows)) {
      std::vector<Pt> cols(nv);  // the strip over [su.a, su.b]: control "points" along v are columns of du + 1 homogeneous points
      for (int j = 0; j < nv; ++j) for (int i = 0; i <= du; ++i) for (int c = 0; c < 4; ++c) cols[j].push_back(su.c[i][4 * j + c]);
      for (const Segment& sv : bezierSegments(dv, kv, cols)) {
        BezierPatch p; p.du = du; p.dv = dv; p.u0 = su.a; p.u1 = su.b; p.v0 = sv.a; p.v1 = sv.b;
        p.h.resize((size_t)(du + 1) * (dv + 1));
        for (int i = 0; i <= du; ++i) for (int j = 0; j <= dv; ++j) for (int c = 0; c < 4; ++c) p.h[(size_t)i * (dv + 1) + j][c] = sv.c[j][4 * i + c];
        out.push_back(std::move(p));
      }
    }
    return out;
  }
};

// ---------------------------------------------------------------- curves, and the surfaces made from them (N1)

struct BezierCurve {  // one rational Bezier piece over [u0, u1], with its own parameter s in [0, 1]
  int deg = 0; Q u0, u1; std::vector<H4> h;
  H4 evalH(const Q& s) const {
    std::vector<H4> r = h;
    for (int lvl = deg; lvl >= 1; --lvl) for (int i = 0; i < lvl; ++i) for (int c = 0; c < 4; ++c) r[i][c] = r[i][c] * (Q(1) - s) + r[i + 1][c] * s;
    return r[0];
  }
  V3 eval(const Q& s) const { return fromH(evalH(s)); }
};

struct NurbsCurve {
  int deg = 0; std::vector<Q> k; std::vector<H4> h;  // knots, homogeneous control points
  static NurbsCurve make(int deg, std::vector<Q> knots, const std::vector<V3>& pts, const std::vector<Q>& w = {}) {
    NurbsCurve c; c.deg = deg; c.k = std::move(knots);
    if (!w.empty() && w.size() != pts.size()) throw BoolError("input", "NURBS: one weight per control point");
    for (size_t i = 0; i < pts.size(); ++i) {
      const Q wi = w.empty() ? Q(1) : w[i];
      if (wi.sign() <= 0) throw BoolError("input", "NURBS: weights must be positive");
      c.h.push_back(toH(pts[i], wi));
    }
    if (deg < 1) throw BoolError("input", "NURBS: degree must be at least 1");
    nurbs_detail::checkKnots(deg, c.k, c.h.size(), "curve");
    return c;
  }
  Q uMin() const { return k[deg]; }
  Q uMax() const { return k[h.size()]; }
  H4 evalH(const Q& u) const {
    std::vector<nurbs_detail::Pt> c; for (const H4& x : h) c.push_back({x[0], x[1], x[2], x[3]});
    const nurbs_detail::Pt p = nurbs_detail::deBoor(deg, k, c, u);
    return {p[0], p[1], p[2], p[3]};
  }
  V3 eval(const Q& u) const { return fromH(evalH(u)); }
  std::vector<BezierCurve> pieces() const {
    std::vector<nurbs_detail::Pt> c; for (const H4& x : h) c.push_back({x[0], x[1], x[2], x[3]});
    std::vector<BezierCurve> out;
    for (const nurbs_detail::Segment& s : nurbs_detail::bezierSegments(deg, k, c)) {
      BezierCurve b; b.deg = deg; b.u0 = s.a; b.u1 = s.b;
      for (const auto& x : s.c) b.h.push_back({x[0], x[1], x[2], x[3]});
      out.push_back(std::move(b));
    }
    return out;
  }
};

namespace nurbs_detail {
inline bool rationalSqrt(const Q& v, Q& out) {  // the square root of a rational number, if it is rational
  if (v.sign() < 0) return false;
  auto isqrt = [](const BigInt& n, BigInt& r) {
    if (n.isZero()) { r = BigInt(0); return true; }
    unsigned b = 1; while (cmp(BigInt::pow2(2 * b), n) <= 0) b *= 2;
    BigInt x = BigInt::pow2(b);  // above the root; Newton's iteration decreases to floor(sqrt(n))
    for (;;) { BigInt y = (x + n / x) / BigInt(2); if (cmp(y, x) >= 0) break; x = y; }
    r = x; return cmp(x * x, n) == 0;
  };
  BigInt rn, rd;
  if (!isqrt(v.n, rn) || !isqrt(v.d, rd)) return false;
  out = Q(rn, rd); return true;
}
}  // namespace nurbs_detail

// The full circle as a rational curve of degree 2 with rational weights: four quarter circles with weights (1, 1, 2),
// the homogeneous points of each scaled by 2 against the one before, so that shared points have one weight.
// Corner pattern (x, y) of the 9 control points and their weights; knots 0,0,0,1,1,2,2,3,3,4,4,4.
namespace nurbs_detail {
inline const int* circleX() { static const int v[9] = {1, 1, 0, -1, -1, -1, 0, 1, 1}; return v; }
inline const int* circleY() { static const int v[9] = {0, 1, 1, 1, 0, -1, -1, -1, 0}; return v; }
inline const int* circleW() { static const int v[9] = {1, 1, 2, 2, 4, 4, 8, 8, 16}; return v; }
inline std::vector<Q> circleKnots() { std::vector<Q> k; for (int x : {0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4}) k.push_back(Q(x)); return k; }
}  // namespace nurbs_detail

// The curve moved along d: S(u, v) = C(u) + v d for v in [0, 1]. Degree (deg, 1).
inline NurbsSurface extrude(const NurbsCurve& c, const V3& d) {
  if (isZero(d)) throw BoolError("input", "extrude: the direction is zero");
  NurbsSurface s; s.du = c.deg; s.dv = 1; s.ku = c.k; s.kv = {Q(0), Q(0), Q(1), Q(1)}; s.nu = (int)c.h.size(); s.nv = 2;
  for (const H4& x : c.h) { s.h.push_back(x); s.h.push_back({x[0] + d[0] * x[3], x[1] + d[1] * x[3], x[2] + d[2] * x[3], x[3]}); }
  return s;
}

// The curve turned once round the axis through c with direction a: degree (deg, 2), v runs round (0 to 4).
// The length of a must be rational (a.a a rational square), so that the turned copies of a point are rational:
// otherwise BoolError("unsupported"). The curve may touch the axis (a pole) but should not cross it.
inline NurbsSurface revolve(const NurbsCurve& c, const V3& centre, const V3& a) {
  using namespace nurbs_detail;
  const Q aa = dot(a, a); Q len;
  if (aa.sign() == 0) throw BoolError("input", "revolve: the axis direction is zero");
  if (!nurbs_detail::rationalSqrt(aa, len)) throw BoolError("unsupported", "revolve: the length of the axis direction is not rational");
  NurbsSurface s; s.du = c.deg; s.dv = 2; s.ku = c.k; s.kv = circleKnots(); s.nu = (int)c.h.size(); s.nv = 9;
  for (const H4& x : c.h) {
    // the control point is P = (x0, x1, x2) / w. With foot F on the axis, rho = P - F and v = (a x rho) / |a|:
    // the circle of P has the control points F + X_j rho + Y_j v. All of it times w, to stay with polynomials.
    const Q w = x[3]; const V3 wp(x[0], x[1], x[2]);
    const V3 rel = wp - centre * w;                      // w (P - centre)
    const V3 along = a * (dot(rel, a) / aa);            // w (F - centre)
    const V3 rho = rel - along, v = cross(a, rho) * (Q(1) / len);
    const V3 foot = centre * w + along;                  // w F
    for (int j = 0; j < 9; ++j) {
      const Q W(circleW()[j]);
      const V3 p = foot + rho * Q(circleX()[j]) + v * Q(circleY()[j]);  // w (point of the circle's control polygon)
      s.h.push_back({p[0] * W, p[1] * W, p[2] * W, w * W});
    }
  }
  return s;
}

}  // namespace geonel::exact
