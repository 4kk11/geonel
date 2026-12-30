// tb_tangent.hpp — tangent edges in a B-rep of trimmed faces (tb.hpp): edges along which the two faces touch (a rounded
// edge: a fillet). docs/DESIGN.md, "接する辺（tb_tangent.hpp）".
//
// Two faces that touch along a curve c have no transversal intersection there: no proved arc, and the determinant of a
// vertex on c is zero. What is kept instead:
//   * c is a RATIONAL curve (a line, a circle) that lies on both surfaces exactly, and along which their normals are
//     parallel exactly - identities of polynomials with rational coefficients, checked here (the surfaces have
//     equations: planes, cylinders, spheres, cones, tori with rational numbers; whoever reads a file has to put them so
//     that they touch - the only place of a tolerance);
//   * an AUXILIARY surface M through c, transversal to both (a plane through a line; the plane of a circle, or a
//     cylinder through it): the edge is held twice, as the curve of M on the one surface and as the curve of M on the
//     other - two ordinary edges of tb.hpp (proved arcs of transversal intersections), each with one face: twins. The
//     side of a face along its half is the side of M on which it lies: the side of c on its own surface.
//   * the ends of c are points of three surfaces as always - the face's surface, M and whatever the next edge of that
//     face is the curve of (a surface of the solid that crosses c, or the auxiliary surface of the next tangent edge).
//     The corners of different faces at one end of c are vertices of different triples at ONE point (TbSolid::same).
// Proved here (ttProve; exact, or intervals that decide): every patch lies on the equation of its surface; c lies on the
// three surfaces; the normals of the two are parallel along c and nowhere zero on the edge; each end vertex is the
// point of c where the third surface's equation vanishes (the three equations are one-to-one on a box round both); the
// ends of the two halves are the same root (a common root of the two polynomials on c); each half IS the piece of c
// between its ends (it leaves its first end along c, and a curve on a transversal intersection cannot leave it).
// With that, tb.hpp's own checks and its cut by a plane go through unchanged but for the books (twins, same points).
// A surface without an equation (a free-form surface: TtForm kind -1) may be anywhere but at a tangent edge. A tangent
// edge may END on one: its end vertex is then proved to be a point of c by intervals (the two equations and one
// coordinate are one-to-one on a box round the vertex and the piece of c, and c passes through the box), and the ends of
// the two halves to be one point by the patch of that surface (see pin and samePoint in ttProve).
// A tangent edge ON a surface without an equation (tb_tangent_free.hpp in words; here in ttProve): the curve c is a
// line of constant parameter of that surface's patches (TtSeam::iso, isoAt - whoever reads a file has put the border
// row of control points on c and the row next to it so that the surface touches, and has continued the patches beyond
// the border, so that c runs inside them). Proved with rational numbers, for every patch the edge passes: the line of
// constant parameter lies on c (its points at enough parameters: an identity of polynomials), and along it the
// derivative across is at right angles to the gradient of the other surface's equation (again an identity). With
// that, a point of the surface and of the auxiliary surface M near the line is ON the line (M's equation along the
// patch is strictly monotone across the line, on a box: intervals), so the end vertices of the half on that surface
// are points of c - and of the other surface, whose equation then stands in for the missing one in everything else.
// Not here: tangent edges between two surfaces without equations; tangent curves other than lines and circles.
#pragma once
#include <functional>
#include "tb.hpp"

namespace geonel::exact {

struct TtForm {  // a surface with an equation; kind 0 plane, 1 cylinder, 2 sphere, 3 cone (both nappes), 4 torus; -1: none
  int kind = -1; Plane pl; Cylinder cy; Sphere sp; Cone co; Torus to;
};
// A line p + t d, or the circle p + ((1 - t^2) d + 2 t e) / (1 + t^2) (d . e = 0, d . d = e . e: the centre p, the point
// p + d at t = 0, p + e at t = 1; the point p - d is not reached). With any two independent d, e (two conjugate half
// diameters) the same formula is an ELLIPSE: p + cos d + sin e. Nothing below asks for more than that.
// (2026-12-09) s: the circle or ellipse is p + ((1 - s t^2) d + 2 t e) / (1 + s t^2), s > 0 rational (1 until then): the
// ellipse p + cos d + sin e / sqrt(s). With e . e = s d . d and d . e = 0 it is a CIRCLE whose second half diameter has
// no rational length - the circle round an axis a that is no unit vector (d a rational vector across a, e = a x d,
// s = a . a): the section of a cylinder whose axis is at right angles to two planes not at a rational sine to each other.
struct TtCurve { bool circle = false; V3 p, d, e; Q s = Q(1); };
struct TtSeam { int sa = -1, sb = -1, aux = -1; TtCurve c; int ea = -1, eb = -1; int iso = -1; Q isoAt; bool cross = false; bool rail = false; };  // the surfaces that touch, the auxiliary one, the curve; ea, eb: the two halves (indices of TbSpec::edges), on sa and on sb  // iso, isoAt: when one of sa, sb has no equation - c is the line u = isoAt (iso 0) or v = isoAt (iso 1) of each of its patches that the edge passes
// cross: sa and sb do not touch along c - they CROSS along it (TbTouch::cross; the ridge between two roundings that
// ends where the two touch each other). c lies on both and on the auxiliary surface; the halves are twins all the same.
// rail (2026-12-16): one of sa, sb has no equation (F), the other is a PLANE (G), and the curve along which they touch
// is the line u = isoAt (iso 0) or v = isoAt (iso 1) of F's patches ITSELF - any curve of the plane that a row of
// control points can be (a spline: no line, no circle); c is not used. The auxiliary surface has no equation either:
// it is the WALL over that line, every patch of it the line of one patch of F moved along the plane's normal
// (ttProve, "a rail"; whoever reads a file makes it - step_tb_tangent.hpp, railWall).
struct TtSpec { TbSpec tb; std::vector<TtForm> forms; std::vector<TtSeam> seams; };  // forms: one per surface of tb

namespace tt_detail {
using namespace tb_detail;
inline BoolError bad(const std::string& m) { return BoolError("unsupported", "trimmed B-rep, a tangent edge: " + m); }
inline Q cv(const Q& x, const Q*) { return x; }
inline Z cv(const Q& x, const Z*) { return zOf(x); }
template <class S> inline S cq(const Q& x) { return cv(x, (const S*)nullptr); }
template <class S> using A3 = std::array<S, 3>;
template <class S> inline S dotT(const A3<S>& a, const A3<S>& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
template <class S> inline A3<S> vq(const V3& v) { return {cq<S>(v[0]), cq<S>(v[1]), cq<S>(v[2])}; }
template <class S> inline A3<S> subT(const A3<S>& x, const V3& o) { return {x[0] - cq<S>(o[0]), x[1] - cq<S>(o[1]), x[2] - cq<S>(o[2])}; }
template <class S> inline A3<S> lin(const S& a, const A3<S>& x, const S& b, const A3<S>& y) { return {a * x[0] - b * y[0], a * x[1] - b * y[1], a * x[2] - b * y[2]}; }  // a x - b y
inline int formDegree(const TtForm& f) { return f.kind == 0 ? 1 : f.kind == 4 ? 4 : 2; }
// the equation of the surface at x, and its gradient (S: rational numbers, or intervals)
template <class S> inline S formValue(const TtForm& f, const A3<S>& x) {
  switch (f.kind) {
    case 0: return dotT(vq<S>(f.pl.n), x) - cq<S>(f.pl.d);
    case 1: { const A3<S> w = subT(x, f.cy.c), a = vq<S>(f.cy.a); const Q aa = dot(f.cy.a, f.cy.a); const S wa = dotT(w, a); return cq<S>(aa) * dotT(w, w) - wa * wa - cq<S>(f.cy.r2 * aa); }
    case 2: { const A3<S> w = subT(x, f.sp.c); return dotT(w, w) - cq<S>(f.sp.r2); }
    case 3: { const A3<S> w = subT(x, f.co.v), a = vq<S>(f.co.a); const S wa = dotT(w, a); return cq<S>(dot(f.co.a, f.co.a)) * dotT(w, w) - cq<S>(Q(1) + f.co.k) * wa * wa; }
    case 4: { const A3<S> w = subT(x, f.to.c), a = vq<S>(f.to.a); const Q aa = dot(f.to.a, f.to.a); const S ww = dotT(w, w), wa = dotT(w, a), s = cq<S>(aa) * (ww + cq<S>(f.to.R * f.to.R - f.to.r * f.to.r));
      return s * s - cq<S>(Q(4) * f.to.R * f.to.R * aa) * (cq<S>(aa) * ww - wa * wa); }
  }
  throw BoolError("internal", "trimmed B-rep: a surface without an equation");
}
template <class S> inline A3<S> formGrad(const TtForm& f, const A3<S>& x) {
  const S two = cq<S>(Q(2));
  switch (f.kind) {
    case 0: return vq<S>(f.pl.n);
    case 1: { const A3<S> w = subT(x, f.cy.c), a = vq<S>(f.cy.a); return lin(two * cq<S>(dot(f.cy.a, f.cy.a)), w, two * dotT(w, a), a); }
    case 2: { const A3<S> w = subT(x, f.sp.c); return {two * w[0], two * w[1], two * w[2]}; }
    case 3: { const A3<S> w = subT(x, f.co.v), a = vq<S>(f.co.a); return lin(two * cq<S>(dot(f.co.a, f.co.a)), w, two * cq<S>(Q(1) + f.co.k) * dotT(w, a), a); }
    case 4: { const A3<S> w = subT(x, f.to.c), a = vq<S>(f.to.a); const Q aa = dot(f.to.a, f.to.a), RR = f.to.R * f.to.R; const S ww = dotT(w, w), wa = dotT(w, a), s = cq<S>(aa) * (ww + cq<S>(RR - f.to.r * f.to.r));
      return lin(cq<S>(Q(4) * aa) * s - cq<S>(Q(8) * RR * aa * aa), w, cq<S>(Q(0) - Q(8) * RR * aa) * wa, a); }
  }
  throw BoolError("internal", "trimmed B-rep: a surface without an equation");
}
inline V3 curveAt(const TtCurve& c, const Q& t) { if (!c.circle) return c.p + c.d * t; const Q tt = c.s * t * t, w = Q(1) / (Q(1) + tt); return c.p + c.d * ((Q(1) - tt) * w) + c.e * (Q(2) * t * w); }
inline Z recip(const Z& w) { return Z{lower(1 / w.hi), upper(1 / w.lo)}; }  // (w > 0)
inline Z sq(const Z& t) { if (t.lo >= 0) return Z{lower(t.lo * t.lo), upper(t.hi * t.hi)}; if (t.hi <= 0) return Z{lower(t.hi * t.hi), upper(t.lo * t.lo)}; return Z{0, upper(std::max(t.lo * t.lo, t.hi * t.hi))}; }
inline A3<Z> curveBox(const TtCurve& c, const Z& t) {
  const A3<Z> p = vq<Z>(c.p), d = vq<Z>(c.d); A3<Z> x;
  if (!c.circle) { for (size_t k = 0; k < 3; ++k) x[k] = p[k] + t * d[k]; return x; }
  const A3<Z> e = vq<Z>(c.e); const Z tt = cq<Z>(c.s) * sq(t), one = thin(1.0), w = recip(one + tt), cs = (one - tt) * w, sn = thin(2.0) * t * w;
  for (size_t k = 0; k < 3; ++k) x[k] = p[k] + cs * d[k] + sn * e[k];
  return x;
}
inline A3<Z> curveDirBox(const TtCurve& c, const Z& t) {  // a positive multiple of the derivative
  const A3<Z> d = vq<Z>(c.d); if (!c.circle) return d;
  const A3<Z> e = vq<Z>(c.e); const Z ss = cq<Z>(c.s), tt = ss * sq(t), one = thin(1.0); A3<Z> x; for (size_t k = 0; k < 3; ++k) x[k] = (one - tt) * e[k] - thin(2.0) * ss * t * d[k]; return x;
}
// w = al d + be e + (a rest at right angles to d and e), for the circle or ellipse c: al, be (exact)
inline void conicCoords(const TtCurve& c, const V3& w, Q& al, Q& be) {
  const Q dd = dot(c.d, c.d), ee = dot(c.e, c.e), de = dot(c.d, c.e), wd = dot(w, c.d), we = dot(w, c.e), det = dd * ee - de * de;
  al = (ee * wd - de * we) / det; be = (dd * we - de * wd) / det;
}
// the parameter of the point of c nearest to x (doubles: a first guess); false near the point of a circle that has none
inline bool curveParam(const TtCurve& c, const double x[3], double& t) {
  double w[3], dd = 0, wd = 0, we = 0, ee = 0, de = 0; for (int k = 0; k < 3; ++k) { w[k] = x[k] - c.p[k].toDouble(); dd += c.d[k].toDouble() * c.d[k].toDouble(); wd += w[k] * c.d[k].toDouble(); if (c.circle) { we += w[k] * c.e[k].toDouble(); ee += c.e[k].toDouble() * c.e[k].toDouble(); de += c.d[k].toDouble() * c.e[k].toDouble(); } }
  if (!c.circle) { t = wd / dd; return true; }
  double cs = wd / dd, sn = we / dd;
  if (de != 0 || ee != dd) { const double det = dd * ee - de * de; cs = (ee * wd - de * we) / det; sn = (dd * we - de * wd) / det; const double l = std::sqrt(cs * cs + c.s.toDouble() * sn * sn); if (!(l > 0)) return false; cs /= l; sn /= l; }  // (an ellipse: the angle of its own two half diameters)
  if (!(1 + cs > 0.05)) return false; t = sn / (1 + cs); return true;
}
// (1 + t^2)^D F(c(t)) as a polynomial in t, F the equation of the surface (degree D): zero when c lies on the surface
inline Poly formAlong(const TtForm& f, const TtCurve& c) {
  const int D = formDegree(f), n = (c.circle ? 2 : 1) * D; std::vector<Q> xs, ys;
  for (int i = 0; i <= n; ++i) { const Q t(i - n / 2); Q w(1); if (c.circle) for (int k = 0; k < D; ++k) w = w * (Q(1) + c.s * t * t); const V3 x = curveAt(c, t); xs.push_back(t); ys.push_back(formValue<Q>(f, {x[0], x[1], x[2]}) * w); }
  return detail::interpolate(xs, ys);
}
inline int rootsIn(const Poly& g, const Q& lo, const Q& hi) {  // the roots in (lo, hi), or -1 when an end is a root, or g is zero
  if (g.deg() < 0 || g.signAt(lo) == 0 || g.signAt(hi) == 0) return -1; if (g.deg() == 0) return 0;
  const Sturm st(squareFree(g)); return st.variations(lo) - st.variations(hi);
}
// (1 + t^2)^(2 (D - 1)) |grad F(c(t))|^2 as a polynomial in t: its roots are where the gradient vanishes on c
inline Poly gradAlong(const TtForm& f, const TtCurve& c) {
  const int D = formDegree(f), k = 2 * (D - 1), n = (c.circle ? 2 : 1) * k; std::vector<Q> xs, ys;
  for (int i = 0; i <= n; ++i) { const Q t(i - n / 2); Q w(1); if (c.circle) for (int j = 0; j < k; ++j) w = w * (Q(1) + c.s * t * t); const V3 x = curveAt(c, t); const A3<Q> g = formGrad<Q>(f, {x[0], x[1], x[2]}); xs.push_back(t); ys.push_back(dotT(g, g) * w); }
  return detail::interpolate(xs, ys);
}
// The line u = at (iso 0) or v = at (iso 1) of the patch B: does it lie on the curve c, and is the patch's derivative
// across it at right angles to the gradient of f all along it (c lies on f: then the patch touches f along the line)?
// Rational numbers at enough parameters: both are identities of polynomials of known degree. "" when both hold.
inline std::string isoTouches(const BezierPatch& B, int iso, const Q& at, const TtCurve& c, const TtForm& f) {
  if ((iso != 0 && iso != 1) || at.sign() <= 0 || !(at < Q(1))) return "its line of constant parameter is not inside the patches";
  const int n = iso == 0 ? B.dv : B.du, na = iso == 0 ? B.du : B.dv; if (na < 1) return "a patch of degree 0 across it";
  // the derivative across, as a patch of homogeneous points
  BezierPatch Dp; Dp.du = iso == 0 ? B.du - 1 : B.du; Dp.dv = iso == 0 ? B.dv : B.dv - 1; Dp.u0 = B.u0; Dp.u1 = B.u1; Dp.v0 = B.v0; Dp.v1 = B.v1;
  for (int i = 0; i <= Dp.du; ++i) for (int j = 0; j <= Dp.dv; ++j) { const H4 &lo = B.at(i, j), &hi = iso == 0 ? B.at(i + 1, j) : B.at(i, j + 1); Dp.h.push_back({hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2], hi[3] - lo[3]}); }
  const V3 nrm = c.circle ? cross(c.d, c.e) : V3(Q(0), Q(0), Q(0)); const Q rr = dot(c.d, c.d); const bool round = c.circle && dot(c.d, c.e).sign() == 0 && dot(c.e, c.e) == rr;
  const int cnt = (formDegree(f) + 1) * std::max(n, 1) + 1;
  for (int i = 0; i < cnt; ++i) {
    const Q r = Q(BigInt(i), BigInt(cnt - 1)); const H4 h = iso == 0 ? B.evalH(at, r) : B.evalH(r, at), d = iso == 0 ? Dp.evalH(at, r) : Dp.evalH(r, at);
    if (h[3].sign() <= 0) return "a patch with a weight that is not positive";
    const V3 x = fromH(h), w = x - c.p;
    if (!c.circle) { if (!isZero(cross(w, c.d))) return "the border of the surface without an equation does not lie on its line exactly"; }
    else if (round) { if (dot(w, nrm).sign() != 0 || dot(w, w) != rr) return "the border of the surface without an equation does not lie on its circle exactly"; }
    else { Q al, be; conicCoords(c, w, al, be); if (!isZero(w - c.d * al - c.e * be) || al * al + c.s * be * be != Q(1)) return "the border of the surface without an equation does not lie on its ellipse exactly"; }
    const A3<Q> g = formGrad<Q>(f, {x[0], x[1], x[2]}); const V3 across(d[0] * h[3] - h[0] * d[3], d[1] * h[3] - h[1] * d[3], d[2] * h[3] - h[2] * d[3]);
    if ((g[0] * across[0] + g[1] * across[1] + g[2] * across[2]).sign() != 0) return "the surface without an equation does not touch the other along its border exactly";
  }
  return "";
}
// Has the surface S (its patches; no equation) no point on the surface with the equation f (degree D) but the line
// u = at (iso 0) or v = at (iso 1) of its patches, along which it touches f? Proved patch by patch with rational
// numbers: q = W^D f(N / W) is a polynomial in (u, v) (found from its values on a grid). Where it has the factor
// (u - at)^2 - the patches the line runs in - the quotient, elsewhere q itself, has Bernstein coefficients of one strict
// sign: no zero on the patch. false: not proved (then nothing is said).
inline bool isoTouchOnly(const std::vector<BezierPatch>& S, int iso, const Q& at, const TtForm& f) {
  if (f.kind < 0 || (iso != 0 && iso != 1)) return false; const int D = formDegree(f);
  for (const BezierPatch& B : S) {
    const int nU = D * B.du, nV = D * B.dv; std::vector<std::vector<Q>> val((size_t)nU + 1, std::vector<Q>((size_t)nV + 1));
    for (int i = 0; i <= nU; ++i) for (int j = 0; j <= nV; ++j) { const H4 h = B.evalH(Q(BigInt(i), BigInt(std::max(nU, 1))), Q(BigInt(j), BigInt(std::max(nV, 1)))); if (h[3].sign() <= 0) return false;
      const V3 x = fromH(h); Q v = formValue<Q>(f, {x[0], x[1], x[2]}); for (int k = 0; k < D; ++k) v = v * h[3]; val[(size_t)i][(size_t)j] = v; }
    // the coefficients of u^m v^k, as a[m][k] with m the degree in the parameter across the line
    std::vector<std::vector<Q>> cf((size_t)nU + 1, std::vector<Q>((size_t)nV + 1, Q(0)));
    { std::vector<Q> xu, xv; for (int i = 0; i <= nU; ++i) xu.push_back(Q(BigInt(i), BigInt(std::max(nU, 1)))); for (int j = 0; j <= nV; ++j) xv.push_back(Q(BigInt(j), BigInt(std::max(nV, 1))));
      std::vector<std::vector<Q>> rowc((size_t)nU + 1, std::vector<Q>((size_t)nV + 1, Q(0)));
      for (int i = 0; i <= nU; ++i) { const Poly pv = detail::interpolate(xv, val[(size_t)i]); for (size_t k = 0; k < pv.c.size() && k <= (size_t)nV; ++k) rowc[(size_t)i][k] = pv.c[k]; }
      for (int k = 0; k <= nV; ++k) { std::vector<Q> ys; for (int i = 0; i <= nU; ++i) ys.push_back(rowc[(size_t)i][(size_t)k]); const Poly pu = detail::interpolate(xu, ys); for (size_t m = 0; m < pu.c.size() && m <= (size_t)nU; ++m) cf[m][(size_t)k] = pu.c[m]; } }
    int nA = iso == 0 ? nU : nV; const int nL = iso == 0 ? nV : nU; std::vector<std::vector<Q>> a((size_t)nA + 1, std::vector<Q>((size_t)nL + 1));
    for (int m = 0; m <= nA; ++m) for (int k = 0; k <= nL; ++k) a[(size_t)m][(size_t)k] = iso == 0 ? cf[(size_t)m][(size_t)k] : cf[(size_t)k][(size_t)m];
    if (nA >= 2) {  // the factor (x - at)^2, if it is one
      std::vector<std::vector<Q>> h = a; bool divides = true; int n = nA;
      for (int round = 0; round < 2 && divides; ++round) {
        std::vector<std::vector<Q>> qt((size_t)n, std::vector<Q>((size_t)nL + 1));
        for (int k = 0; k <= nL && divides; ++k) { Q b = h[(size_t)n][(size_t)k]; for (int m = n - 1; m >= 0; --m) { qt[(size_t)m][(size_t)k] = b; b = h[(size_t)m][(size_t)k] + at * b; } if (b.sign() != 0) divides = false; }
        if (divides) { h = qt; --n; }
      }
      if (divides) { a = h; nA = n; }
    }
    // Bernstein coefficients (both parameters): b_j = sum_{i <= j} C(j, i) / C(n, i) a_i
    auto binom = [](int n, int k) { Q r(1); for (int i = 1; i <= k; ++i) r = r * Q(BigInt(n - k + i), BigInt(i)); return r; };
    auto toBern = [&](std::vector<Q> p) { const int n = (int)p.size() - 1; std::vector<Q> b((size_t)n + 1, Q(0)); for (int j = 0; j <= n; ++j) for (int i = 0; i <= j; ++i) b[(size_t)j] = b[(size_t)j] + binom(j, i) / binom(n, i) * p[(size_t)i]; return b; };
    for (int k = 0; k <= nL; ++k) { std::vector<Q> col; for (int m = 0; m <= nA; ++m) col.push_back(a[(size_t)m][(size_t)k]); col = toBern(col); for (int m = 0; m <= nA; ++m) a[(size_t)m][(size_t)k] = col[(size_t)m]; }
    for (int m = 0; m <= nA; ++m) a[(size_t)m] = toBern(a[(size_t)m]);
    // one strict sign of all coefficients: no zero. Otherwise halve (de Casteljau) the longer way, a few times; a corner with the other sign or zero: not so.
    std::function<bool(const std::vector<std::vector<Q>>&, int, int)> oneSign = [&](const std::vector<std::vector<Q>>& b, int sg, int depth) -> bool {
      const int n = (int)b.size() - 1, l = (int)b[0].size() - 1; const int corner[4] = {b[0][0].sign(), b[(size_t)n][0].sign(), b[0][(size_t)l].sign(), b[(size_t)n][(size_t)l].sign()};
      for (int c : corner) if (c != sg) return false;
      bool all = true; for (const auto& r : b) for (const Q& x : r) if (x.sign() != sg) all = false;
      if (all) return true; if (depth >= 12) return false;
      std::vector<std::vector<Q>> lo = b, hi = b; const Q half(BigInt(1), BigInt(2));
      if (depth % 2 == 0 && n > 0) { for (int k = 0; k <= l; ++k) { std::vector<Q> c; for (int m = 0; m <= n; ++m) c.push_back(b[(size_t)m][(size_t)k]);
          for (int r = 0; r <= n; ++r) { lo[(size_t)r][(size_t)k] = c[0]; hi[(size_t)(n - r)][(size_t)k] = c[(size_t)(n - r)]; for (int m = 0; m + r < n; ++m) c[(size_t)m] = (c[(size_t)m] + c[(size_t)m + 1]) * half; } } }
      else if (l > 0) { for (int m = 0; m <= n; ++m) { std::vector<Q> c = b[(size_t)m];
          for (int r = 0; r <= l; ++r) { lo[(size_t)m][(size_t)r] = c[0]; hi[(size_t)m][(size_t)(l - r)] = c[(size_t)(l - r)]; for (int k = 0; k + r < l; ++k) c[(size_t)k] = (c[(size_t)k] + c[(size_t)k + 1]) * half; } } }
      else return false;
      return oneSign(lo, sg, depth + 1) && oneSign(hi, sg, depth + 1); };
    if (std::getenv("GEONEL_TBDBG")) { std::fprintf(stderr, "dbg: isoTouchOnly: patch %dx%d iso %d at %g, nA %d (of %d), corners %g %g %g %g\n", B.du, B.dv, iso, at.toDouble(), nA, iso == 0 ? nU : nV, a[0][0].toDouble(), a[(size_t)nA][0].toDouble(), a[0][(size_t)nL].toDouble(), a[(size_t)nA][(size_t)nL].toDouble()); }
    const int sg0 = a[0][0].sign(); if (sg0 == 0 || !oneSign(a, sg0, 0)) return false;
  }
  return true;
}
// ---- a rail (TtSeam::rail): the line of constant parameter of a patch as a rational Bezier curve, and what is asked of it
// the homogeneous control points of the line u = at (iso 0) or v = at (iso 1) of the patch B (de Casteljau across: exact)
inline std::vector<H4> isoRowH(const BezierPatch& B, int iso, const Q& at) {
  const int n = iso == 0 ? B.dv : B.du, m = iso == 0 ? B.du : B.dv; std::vector<H4> out((size_t)n + 1);
  for (int k = 0; k <= n; ++k) { std::vector<H4> r((size_t)m + 1); for (int a = 0; a <= m; ++a) r[(size_t)a] = iso == 0 ? B.at(a, k) : B.at(k, a);
    for (int lvl = m; lvl >= 1; --lvl) for (int a = 0; a < lvl; ++a) for (int c = 0; c < 4; ++c) r[(size_t)a][c] = r[(size_t)a][c] * (Q(1) - at) + r[(size_t)a + 1][c] * at;
    out[(size_t)k] = r[0]; }
  return out;
}
inline H4 rowAtH(std::vector<H4> r, const Q& s) { for (size_t lvl = r.size() - 1; lvl >= 1; --lvl) for (size_t a = 0; a < lvl; ++a) for (int c = 0; c < 4; ++c) r[a][c] = r[a][c] * (Q(1) - s) + r[a + 1][c] * s; return r[0]; }
// W(s)^D F(C(s)) as a polynomial in s: the equation F (degree D) along the rational Bezier curve C = N / W (found from its values: exact)
inline Poly formAlongRow(const TtForm& f, const std::vector<H4>& C) {
  const int D = formDegree(f), n = D * std::max((int)C.size() - 1, 1); std::vector<Q> xs, ys;
  for (int i = 0; i <= n; ++i) { const Q s = Q(BigInt(i), BigInt(n)); const H4 h = rowAtH(C, s); const V3 x = fromH(h); Q w(1); for (int k = 0; k < D; ++k) w = w * h[3]; xs.push_back(s); ys.push_back(formValue<Q>(f, {x[0], x[1], x[2]}) * w); }
  return detail::interpolate(xs, ys);
}
// one homogeneous coordinate of the rational Bezier curve C as a polynomial in s
inline Poly rowCoord(const std::vector<H4>& C, int k) {
  const int n = (int)C.size() - 1; std::vector<Q> xs, ys; for (int i = 0; i <= n; ++i) { const Q s = Q(BigInt(i), BigInt(std::max(n, 1))); xs.push_back(s); ys.push_back(rowAtH(C, s)[k]); }
  return detail::interpolate(xs, ys);
}
// The line u = at (iso 0) or v = at (iso 1) of the patch B lies on the surface with the equation f, and the patch's
// derivative across the line is at right angles to the gradient of f all along it: the patch touches f along the
// line. Rational numbers at more parameters than the degrees of the two polynomials: identities. "" when both hold.
inline std::string isoTouchesForm(const BezierPatch& B, int iso, const Q& at, const TtForm& f) {
  if ((iso != 0 && iso != 1) || at.sign() <= 0 || !(at < Q(1))) return "its line of constant parameter is not inside the patches";
  const int n = iso == 0 ? B.dv : B.du, na = iso == 0 ? B.du : B.dv; if (na < 1) return "a patch of degree 0 across it";
  BezierPatch Dp; Dp.du = iso == 0 ? B.du - 1 : B.du; Dp.dv = iso == 0 ? B.dv : B.dv - 1; Dp.u0 = B.u0; Dp.u1 = B.u1; Dp.v0 = B.v0; Dp.v1 = B.v1;
  for (int i = 0; i <= Dp.du; ++i) for (int j = 0; j <= Dp.dv; ++j) { const H4 &lo = B.at(i, j), &hi = iso == 0 ? B.at(i + 1, j) : B.at(i, j + 1); Dp.h.push_back({hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2], hi[3] - lo[3]}); }
  const int cnt = (formDegree(f) + 1) * std::max(n, 1) + 1;
  for (int i = 0; i < cnt; ++i) {
    const Q r = Q(BigInt(i), BigInt(cnt - 1)); const H4 h = iso == 0 ? B.evalH(at, r) : B.evalH(r, at), d = iso == 0 ? Dp.evalH(at, r) : Dp.evalH(r, at);
    if (h[3].sign() <= 0) return "a patch with a weight that is not positive";
    const V3 x = fromH(h); if (formValue<Q>(f, {x[0], x[1], x[2]}).sign() != 0) return "the border of the surface without an equation does not lie on the other surface exactly";
    const A3<Q> g = formGrad<Q>(f, {x[0], x[1], x[2]}); const V3 across(d[0] * h[3] - h[0] * d[3], d[1] * h[3] - h[1] * d[3], d[2] * h[3] - h[2] * d[3]);
    if ((g[0] * across[0] + g[1] * across[1] + g[2] * across[2]).sign() != 0) return "the surface without an equation does not touch the other along its border exactly";
  }
  return "";
}
// Do two surfaces that touch along a curve have no other common point? (From what they are; false: not known.)
inline bool touchOnly(const TtForm& a0, const TtForm& b0) {
  const TtForm &a = a0.kind <= b0.kind ? a0 : b0, &b = a0.kind <= b0.kind ? b0 : a0;
  if (a.kind == 0 && (b.kind == 1 || b.kind == 3 || b.kind == 4)) return true;  // a plane that touches a cylinder, a cone, a torus along a curve: the curve is all they share
  if (a.kind == 1 && (b.kind == 1 || b.kind == 2)) return true;                // two cylinders along a line (parallel axes); a cylinder round a sphere
  if (a.kind == 2 && b.kind == 3) return true;                                 // a sphere in a cone
  if (a.kind == 1 && b.kind == 4) return isZero(cross(a.cy.a, b.to.a)) && isZero(cross(b.to.c - a.cy.c, a.cy.a));  // a cylinder round the same axis as the torus (its outermost or innermost circle)
  if (a.kind == 2 && b.kind == 4) return true;  // a sphere centred on the circle of the torus; or on its axis: in the half plane through the axis two circles that touch have one common point
  if (a.kind == 3 && b.kind == 3) {  // one cone moved along a ruling of its own: Q(x - v1) - Q(x - v2) is the equation of the plane that touches both along that ruling
    if (!isZero(cross(a.co.a, b.co.a)) || a.co.k != b.co.k || dot(a.co.a, a.co.a) != dot(b.co.a, b.co.a)) return false;
    const V3 d = b.co.v - a.co.v; const Q da = dot(d, a.co.a); return !isZero(d) && (dot(a.co.a, a.co.a) * dot(d, d) - (Q(1) + a.co.k) * da * da).sign() == 0; }
  if (a.kind == 3 && b.kind == 4) {  // round one axis: in the half plane through it, the tube's circle and the two lines rho = +-m (z - tip) of the cone - one touches it, the other must pass it by
    const V3 w = b.to.c - a.co.v; Q m; if (!isZero(cross(a.co.a, b.to.a)) || !isZero(cross(w, a.co.a)) || dot(a.co.a, a.co.a) != Q(1) || !rationalSqrt(a.co.k, m)) return false;
    const Q H = dot(w, a.co.a), d1 = (b.to.R - m * H) * (b.to.R - m * H), d2 = (b.to.R + m * H) * (b.to.R + m * H), rr = b.to.r * b.to.r * (Q(1) + a.co.k);
    return (d1 == rr && rr < d2) || (d2 == rr && rr < d1); }
  if (a.kind == 4 && b.kind == 4) return isZero(cross(a.to.a, b.to.a)) && isZero(cross(b.to.c - a.to.c, a.to.a));  // round one axis: the circles of the two tubes touch in one point, and a tube does not reach the other side of the axis
  return false;
}
}  // namespace tt_detail

// Everything of the head of this file, for the solid T built from sp (edgeMap: from tbBuild). Throws
// BoolError("unsupported") with the reason.
inline void ttProve(const TbSolid& T, const TtSpec& sp, const std::vector<int>& edgeMap, const SsiOptions& opt = SsiOptions()) {
  using namespace tt_detail; Ctx C(T); C.opt = opt;
  if (sp.forms.size() != T.surfaces.size()) throw BoolError("input", "trimmed B-rep: one equation (or none) per surface is asked");
  // ---- a surface: its patches lie on its equation, and on which side of them the gradient points
  std::map<int, int> sigma;
  auto surfaceOf = [&](int s) -> int {
    const auto known = sigma.find(s); if (known != sigma.end()) return known->second;
    const TtForm& f = sp.forms[(size_t)s]; if (f.kind < 0) throw bad("it lies on, or ends on, a surface without an equation (a free-form surface: not yet)");
    const int D = formDegree(f); int sg = 0;
    for (size_t p = 0; p < T.surfaces[(size_t)s].size(); ++p) {
      const BezierPatch& B = T.surfaces[(size_t)s][p]; const int nu = D * B.du, nv = D * B.dv;
      for (int i = 0; i <= nu; ++i) for (int j = 0; j <= nv; ++j) { const H4 h = B.evalH(Q(BigInt(i), BigInt(std::max(nu, 1))), Q(BigInt(j), BigInt(std::max(nv, 1)))); if (h[3].sign() == 0) throw BoolError("internal", "trimmed B-rep: a patch with a point at infinity");
        const V3 x = fromH(h); if (formValue<Q>(f, {x[0], x[1], x[2]}).sign() != 0) throw BoolError("internal", "trimmed B-rep: a patch does not lie on the equation of its surface"); }
      Z N[3], X[3]; const Z U = thin(0.37), V = thin(0.41); normalZ(C.I(s, (int)p), U, V, N); if (!boxInSpace(C.I(s, (int)p).f, U, V, X)) throw bad("a point of a patch is not enclosed");
      const A3<Z> G = formGrad<Z>(f, {X[0], X[1], X[2]}); const int one = sgn(dotZ(N, G.data()));
      if (one == 2 || (sg && one != sg)) throw bad("on which side of a patch the gradient of its equation points is not decided");
      sg = one;
    }
    return sigma[s] = sg;
  };
  auto boxOfVertex = [&](const TbVertex& V) { Z X[3]; if (!boxInSpace(C.I(V.s[0], V.p[0]).f, zOf(V.pt.x[0]), zOf(V.pt.x[1]), X)) throw bad("the place of a vertex is not enclosed"); return A3<Z>{X[0], X[1], X[2]}; };
  auto hull = [](const A3<Z>& a, const A3<Z>& b) { A3<Z> u; for (size_t k = 0; k < 3; ++k) u[k] = Z{std::min(a[k].lo, b[k].lo), std::max(a[k].hi, b[k].hi)}; return u; };
  // a short piece of the curve round the point x (a box): its parameters [lo, hi]
  auto piece = [&](const TtCurve& c, const A3<Z>& X, Q& lo, Q& hi) {
    const double m[3] = {0.5 * (X[0].lo + X[0].hi), 0.5 * (X[1].lo + X[1].hi), 0.5 * (X[2].lo + X[2].hi)}; double t;
    if (!curveParam(c, m, t)) throw bad("it ends near the one point of its circle that has no parameter");
    const double dl = 1e-7 * (c.circle ? 1 + t * t : 1.0); lo = Q::fromDouble(t - dl); hi = Q::fromDouble(t + dl);
  };
  struct Pin { Q lo, hi; Poly g; bool free = false; int third = -1, patch = -1; Z u{0, 0}, v{0, 0}; };  // free: the third surface has no equation - then its patch and the vertex's parameters on it
  // The vertex v at an end of the half on surface S of a tangent edge (auxiliary surface M, curve c): the point of c
  // where the equation of the vertex's third surface vanishes - the only root in [lo, hi].
  auto pin = [&](int v, int S, int M, const TtCurve& c, const TtForm* standIn = nullptr) {  // (standIn: the equation of another surface on which the vertex and c are known to lie, where S has none)
    const TbVertex& V = T.vertices[(size_t)v]; int third = -1, cnt = 0; for (int k = 0; k < 3; ++k) { if (V.s[k] == S || V.s[k] == M) ++cnt; else third = V.s[k]; }
    if (cnt != 2 || third < 0) throw BoolError("internal", "trimmed B-rep: a tangent edge ends in a vertex of other surfaces");
    const TtForm &fS = standIn ? *standIn : sp.forms[(size_t)S], &fM = sp.forms[(size_t)M], &fZ = sp.forms[(size_t)third];
    Pin P; P.third = third; const A3<Z> X = boxOfVertex(V); piece(c, X, P.lo, P.hi);
    const A3<Z> U = hull(X, curveBox(c, Z{P.lo.toDouble(), P.hi.toDouble()}));
    const A3<Z> g0 = formGrad<Z>(fS, U), g1 = formGrad<Z>(fM, U);
    if (fZ.kind < 0) {
      // The third surface has no equation (a free-form surface). The vertex is a point of S and M in the box X; on the
      // box U (X and the piece of c) the two equations and one coordinate x_k are one-to-one (the k-th entry of
      // grad S x grad M keeps its sign), and c - which lies on S and M - passes from below x_k of X to above it: the
      // vertex is a point of that piece of c. (Which point: samePoint, with the patch of the third surface.)
      Z tn[3]; crossZ(g0.data(), g1.data(), tn);
      int k = -1; double best = 0; for (int x = 0; x < 3; ++x) if (sgn(tn[x]) != 2 && std::min(std::fabs(tn[x].lo), std::fabs(tn[x].hi)) > best) { best = std::min(std::fabs(tn[x].lo), std::fabs(tn[x].hi)); k = x; }
      if (k < 0) throw bad("at its end (on a surface without an equation) its surface and its auxiliary surface are not proved to cross");
      const Q yl = curveAt(c, P.lo)[k], yh = curveAt(c, P.hi)[k], xl = Q::fromDouble(X[(size_t)k].lo), xh = Q::fromDouble(X[(size_t)k].hi);
      if (!((yl < xl && xh < yh) || (yh < xl && xh < yl))) throw bad("its curve is not proved to pass through its end vertex (on a surface without an equation)");
      P.free = true; for (int x = 0; x < 3; ++x) if (V.s[x] == third) { P.patch = V.p[x]; P.u = zOf(V.pt.x[2 * x]); P.v = zOf(V.pt.x[2 * x + 1]); }
      return P;
    }
    surfaceOf(third); const A3<Z> g2 = formGrad<Z>(fZ, U);
    if (sgn(det3(g0.data(), g1.data(), g2.data())) == 2) throw bad("at its end the three surfaces are not proved to cross (the surface it ends on touches it, or nearly)");
    P.g = formAlong(fZ, c);
    if (rootsIn(P.g, P.lo, P.hi) != 1) throw bad("its curve does not cross the surface it ends on exactly once near its end vertex (the surfaces of the file do not fit: the tangent edge and its end)");
    return P;
  };
  auto samePoint = [&](const Pin& a, const Pin& b, const TtCurve& c) {
    if (a.free || b.free) {
      // Both are points of the piece [lo, hi] of c and of one patch of the same surface without an equation, in a box
      // W of its parameters: zeros of G(u, v, t) = w(t) N(u, v) - W(u, v) n(t) (the patch N / W, the curve n / w) in
      // the box W x [lo, hi]. G is one-to-one there when the determinant of its three derivatives keeps its sign over
      // the box (every entry an interval): then the two are one point.
      if (!a.free || !b.free || a.third != b.third || a.patch != b.patch) return false;
      const Q lo = a.lo < b.lo ? a.lo : b.lo, hi = a.hi < b.hi ? b.hi : a.hi; const Z t{lo.toDouble(), hi.toDouble()}, Uu{std::min(a.u.lo, b.u.lo), std::max(a.u.hi, b.u.hi)}, Vv{std::min(a.v.lo, b.v.lo), std::max(a.v.hi, b.v.hi)};
      const Jet j = jet(C.I(a.third, a.patch), Uu, Vv, 1); const A3<Z> p = vq<Z>(c.p), d = vq<Z>(c.d); A3<Z> n, dn; Z w = thin(1.0), dw = thin(0.0);
      if (!c.circle) for (size_t k = 0; k < 3; ++k) { n[k] = p[k] + t * d[k]; dn[k] = d[k]; }
      else { const A3<Z> e = vq<Z>(c.e); const Z ss = cq<Z>(c.s), tt = ss * sq(t), one = thin(1.0), two = thin(2.0); w = one + tt; dw = two * ss * t; for (size_t k = 0; k < 3; ++k) { n[k] = w * p[k] + (one - tt) * d[k] + two * t * e[k]; dn[k] = dw * p[k] - dw * d[k] + two * e[k]; } }
      Z c0[3], c1[3], c2[3]; for (int k = 0; k < 3; ++k) { c0[k] = w * j.u[k] - j.u[3] * n[(size_t)k]; c1[k] = w * j.v[k] - j.v[3] * n[(size_t)k]; c2[k] = dw * j.f[k] - j.f[3] * dn[(size_t)k]; }
      return sgn(det3(c0, c1, c2)) != 2;
    }
    const Q lo = a.lo < b.lo ? b.lo : a.lo, hi = a.hi < b.hi ? a.hi : b.hi; if (!(lo < hi)) return false;
    return rootsIn(polyGcd(a.g, b.g), lo, hi) >= 1;
  };
  // the direction of an edge (si < sj: N_sj x N_si) at one of its end vertices, against the direction of c there: +1, -1
  auto leaves = [&](const TbEdge& e, int v, const TtCurve& c, const Pin& P) {
    const TbVertex& V = T.vertices[(size_t)v]; Z Ni[3], Nj[3], dir[3];
    for (int k = 0; k < 3; ++k) { if (V.s[k] == e.si) normalZ(C.I(V.s[k], V.p[k]), zOf(V.pt.x[2 * k]), zOf(V.pt.x[2 * k + 1]), Ni); if (V.s[k] == e.sj) normalZ(C.I(V.s[k], V.p[k]), zOf(V.pt.x[2 * k]), zOf(V.pt.x[2 * k + 1]), Nj); }
    crossZ(Nj, Ni, dir); const A3<Z> D = curveDirBox(c, Z{P.lo.toDouble(), P.hi.toDouble()});
    const int s = sgn(dotZ(dir, D.data())); if (s == 2) throw bad("whether its half runs along its curve or against it is not decided");
    return s;
  };
  std::vector<int> cls(T.vertices.size()); for (size_t v = 0; v < cls.size(); ++v) cls[v] = (int)v;
  std::function<int(int)> top = [&](int x) { return cls[(size_t)x] == x ? x : cls[(size_t)x] = top(cls[(size_t)x]); };
  std::set<int> proved;
  std::set<std::pair<int, int>> provedTouch, provedOnly;
  // (what each edge held as two halves is known to cover of its curve: all of it (a closed one), or the parameters
  //  between the boxes of its two ends - for the last check below, that no two of them run along one another)
  struct Extent { const TtCurve* c; bool closed; Q lo, hi; }; std::vector<Extent> extents;
  auto noteExtent = [&](const TtCurve& c, const Pin* p0, const Pin* p1) { Extent x; x.c = &c; x.closed = !p0; if (p0) { const bool up = p0->hi < p1->lo; x.lo = up ? p0->hi : p1->hi; x.hi = up ? p1->lo : p0->lo; } extents.push_back(x); };
  // (a rail - TtSeam::rail: the walls over the lines of constant parameter, in the order of the wall's patches; what the edge covers of them)
  struct RailWall { int p = -1; std::vector<H4> C; };
  struct RailExt { std::vector<RailWall> w; std::vector<int> next; V3 n; Q d; int qa = -1, qb = -1; Q a, b; };  // the edge: from the parameter a of wall qa to b of wall qb, qb reached from qa by `next`
  std::vector<RailExt> rails;
  for (const TtSeam& sm : sp.seams) {
    if (sm.ea < 0 && sm.eb < 0) {
      if (sm.cross) throw BoolError("input", "trimmed B-rep: two surfaces said to cross along a ridge, without its halves");
      // Two surfaces that touch along a line with no edge of the solid along it (the other surfaces of two edges of a
      // face that meet without crossing): the line lies on both and on the auxiliary surface; the gradients are parallel
      // along it, and their product is one number, not zero.
      if (sm.sa < 0 || sm.sb < 0 || sm.aux < 0 || sm.sa >= (int)sp.forms.size() || sm.sb >= (int)sp.forms.size() || sm.aux >= (int)sp.forms.size() || sm.c.circle || isZero(sm.c.d)) throw BoolError("input", "trimmed B-rep: two surfaces said to touch, without their line");
      const int sgA = surfaceOf(sm.sa), sgB = surfaceOf(sm.sb); surfaceOf(sm.aux);
      const TtForm &fA = sp.forms[(size_t)sm.sa], &fB = sp.forms[(size_t)sm.sb], &fM = sp.forms[(size_t)sm.aux];
      if (formAlong(fA, sm.c).deg() >= 0 || formAlong(fB, sm.c).deg() >= 0 || formAlong(fM, sm.c).deg() >= 0) throw bad("two surfaces whose curves meet in a corner of a face without crossing: the line along which they should touch does not lie on them exactly (the surfaces of the file do not fit there)");
      const int DD = formDegree(fA) + formDegree(fB) - 2; Q h0(0);
      for (int i = 0; i <= DD + 1; ++i) { const V3 x = curveAt(sm.c, Q(i - DD / 2)); const A3<Q> gA = formGrad<Q>(fA, {x[0], x[1], x[2]}), gB = formGrad<Q>(fB, {x[0], x[1], x[2]});
        if (!isZero(cross(V3(gA[0], gA[1], gA[2]), V3(gB[0], gB[1], gB[2])))) throw bad("two surfaces whose curves meet in a corner of a face without crossing do not touch along their line exactly");
        const Q h = dotT(gA, gB); if (h.sign() == 0 || (i > 0 && h != h0)) throw bad("two surfaces that touch along a line: their normals are not the same all along it"); h0 = h; }
      const auto tc = T.touch.find({std::min(sm.sa, sm.sb), std::max(sm.sa, sm.sb)});
      if (tc == T.touch.end() || tc->second.aux != sm.aux || tc->second.cross || tc->second.nn != h0.sign() * sgA * sgB) throw BoolError("input", "trimmed B-rep: what is said of two surfaces that touch (the auxiliary surface, whether their normals agree) is not what is proved");
      if (tc->second.only && !touchOnly(fA, fB)) throw BoolError("input", "trimmed B-rep: two surfaces that touch are said to have no other common point, and that is not known of them");
      provedTouch.insert(tc->first); continue;
    }
    if (sm.sa < 0 || sm.sb < 0 || sm.aux < 0 || sm.ea < 0 || sm.eb < 0 || sm.ea >= (int)edgeMap.size() || sm.eb >= (int)edgeMap.size() || edgeMap[(size_t)sm.ea] < 0 || edgeMap[(size_t)sm.eb] < 0) throw BoolError("input", "trimmed B-rep: a tangent edge without its surfaces or its halves");
    const int ka = edgeMap[(size_t)sm.ea], kb = edgeMap[(size_t)sm.eb]; const TbEdge &ea = T.edges[(size_t)ka], &eb = T.edges[(size_t)kb];
    if (ea.si != sm.sa || ea.sj != sm.aux || eb.si != sm.sb || eb.sj != sm.aux || tbTwin(T, ka) != kb) throw BoolError("input", "trimmed B-rep: the halves of a tangent edge are not the curves of its auxiliary surface (which must come after the two surfaces)");
    if (sm.rail) {
      // ---- A RAIL (2026-12-16; docs/DESIGN.md, "レール"): F (no equation) touches the PLANE G along a line of constant
      // parameter of F that is no line and no circle - the border of a free-form rounding on a flat face, a spline in
      // the plane. No rational curve c is given: the curve is the line of F itself, and the auxiliary surface M (no
      // equation either) is the WALL over it. Proved, with rational numbers and with intervals that decide:
      //  (W1) every patch q of M is  C_q(s) + mu n  (n the plane's normal; one degree across, the same weights on both
      //       rows, the two rows apart by a positive multiple of n W): a ruled wall along n over the curve C_q, its
      //       line in G. So the points of M in G are the points of the curves C_q and no others (n.x - d = mu n.n);
      //  (W2) C_q is the line u = isoAt (v = isoAt) of ONE patch p(q) of F, control point by control point (the same
      //       curve with the same parameter), and F touches G along it (isoTouchesForm: identities);
      //  (W3) an end vertex of the half on G is a point of G and of a patch q of M: by (W1) the point C_q(s), s in the
      //       box of its parameter on M;
      //  (W4) an end vertex of the half on F - a point F_p(u, v) = C_q(s) + mu n of F and M: with two rational vectors
      //       e1, e2 across n the map (u, v) -> (e1 . F_p, e2 . F_p) is one-to-one on the box that holds (u, v) and
      //       (isoAt, s) (the determinant of its derivatives, every entry an interval over the box, keeps its sign;
      //       where F touches G its normal is along n, so this is the well-conditioned way to look), and it takes the
      //       same value at both (C_q(s) = F_p(isoAt, s) when p = p(q)): (u, v) = (isoAt, s), the vertex is C_q(s);
      //  (W5) which point: the vertex is on its third surface Z too, so s is a root of Z's equation along C_q (a
      //       polynomial with rational coefficients) - the only one in the box (Sturm). The ends of the two halves
      //       are the same point when the two polynomials have a common root in both boxes;
      //  (W6) each half IS the chain of the C_q between its ends: a proved arc of a transversal intersection (tb.hpp)
      //       that starts in a point of the chain cannot leave it before the chain ends (about any point inside the
      //       chain the curve of the two surfaces is the chain), and the second end lies further along the chain in
      //       the direction in which the half leaves the first (the walls in the order in which their curves join,
      //       end point to first point, exactly).
      // The normals agree or not: N_F . n at the first end of the half on F, times how G's patches lie to n.
      const bool freeA = sp.forms[(size_t)sm.sa].kind < 0;
      if (freeA == (sp.forms[(size_t)sm.sb].kind < 0) || sp.forms[(size_t)sm.aux].kind >= 0 || (sm.iso != 0 && sm.iso != 1) || sm.isoAt.sign() <= 0 || !(sm.isoAt < Q(1))) throw BoolError("input", "trimmed B-rep: a rail asks for one surface without an equation, one with an equation, and a wall without one over a line of constant parameter");
      const int sF = freeA ? sm.sa : sm.sb, sG = freeA ? sm.sb : sm.sa, kF = freeA ? ka : kb, kG = freeA ? kb : ka; const TbEdge &eF = T.edges[(size_t)kF], &eG = T.edges[(size_t)kG];
      const TtForm& fG = sp.forms[(size_t)sG]; if (fG.kind != 0) throw bad("it runs along a border of a surface without an equation that is no line and no circle, on a surface that is no plane (not yet)");
      const int sgG = surfaceOf(sG); const V3 nG = fG.pl.n; const Q nn2 = dot(nG, nG); if (nn2.sign() == 0) throw BoolError("input", "trimmed B-rep: a plane without a normal");
      if (eF.closed || eG.closed) throw bad("a closed edge along a border of a surface without an equation that is no line and no circle (not yet)");
      const std::vector<BezierPatch> &FP = T.surfaces[(size_t)sF], &MP = T.surfaces[(size_t)sm.aux];
      RailExt R; R.n = nG; R.d = fG.pl.d; R.w.resize(MP.size()); R.next.assign(MP.size(), -1);
      for (size_t q = 0; q < MP.size(); ++q) {  // (W1), (W2)
        const BezierPatch& M = MP[q]; if (M.dv != 1 || M.du < 1) throw bad("the wall of a rail is not of degree one across");
        Q k0, th0; std::vector<H4> Cq((size_t)M.du + 1);
        for (int i = 0; i <= M.du; ++i) { const H4 &a = M.at(i, 0), &b = M.at(i, 1); if (a[3] != b[3] || a[3].sign() <= 0) throw bad("the wall of a rail: its two rows have not the same positive weights");
          const V3 dl(b[0] - a[0], b[1] - a[1], b[2] - a[2]), ax(a[0], a[1], a[2]); if (!isZero(cross(dl, nG))) throw bad("the wall of a rail is not ruled along the normal of the plane");
          const Q k = dot(dl, nG) / (nn2 * a[3]); if (k.sign() <= 0) throw bad("the wall of a rail is not ruled along the normal of the plane");
          const Q th = (fG.pl.d * a[3] - dot(nG, ax)) / (k * a[3] * nn2); if (i > 0 && (k != k0 || th != th0)) throw bad("the wall of a rail is not a curve of the plane moved along its normal");
          k0 = k; th0 = th; Cq[(size_t)i] = H4{a[0] + dl[0] * th, a[1] + dl[1] * th, a[2] + dl[2] * th, a[3]}; }
        if (th0.sign() <= 0 || !(th0 < Q(1))) throw bad("the wall of a rail does not cross the plane inside its patches");
        int found = -1; for (size_t p = 0; p < FP.size() && found < 0; ++p) { if ((sm.iso == 0 ? FP[p].dv : FP[p].du) != M.du) continue; const std::vector<H4> row = isoRowH(FP[p], sm.iso, sm.isoAt); bool eq = true; for (size_t i = 0; i < row.size() && eq; ++i) for (int x = 0; x < 4; ++x) if (row[i][x] != Cq[i][x]) { eq = false; break; } if (eq) found = (int)p; }
        if (found < 0) throw bad("the wall of a rail does not stand on a line of constant parameter of the surface without an equation");
        const std::string w = isoTouchesForm(FP[(size_t)found], sm.iso, sm.isoAt, fG); if (!w.empty()) throw bad(w);
        R.w[q].p = found; R.w[q].C = std::move(Cq);
      }
      // (the walls in a row: the last point of one is the first point of the next - of one next only, and never round to itself)
      { std::vector<int> prev(MP.size(), -1);
        for (size_t q = 0; q < MP.size(); ++q) for (size_t r = 0; r < MP.size(); ++r) if (isZero(fromH(R.w[q].C.back()) - fromH(R.w[r].C.front()))) {
          if (q == r || R.next[q] >= 0 || prev[r] >= 0) throw bad("the border it runs along meets itself (a closed border, or one through a point twice: not yet)");
          R.next[q] = (int)r; prev[r] = (int)q; }
        for (size_t q = 0; q < MP.size(); ++q) { int x = (int)q; for (size_t guard = 0; guard <= MP.size() && x >= 0; ++guard) { x = R.next[(size_t)x]; if (x == (int)q) throw bad("the border it runs along is closed (not yet)"); } } }
      // two rational vectors across n, independent
      V3 e1, e2; { int k = 0; for (int x = 1; x < 3; ++x) { const Q a = nG[x].sign() < 0 ? Q(0) - nG[x] : nG[x], b = nG[k].sign() < 0 ? Q(0) - nG[k] : nG[k]; if (a < b) k = x; } V3 ax(Q(0), Q(0), Q(0)); ax[k] = Q(1); e1 = cross(nG, ax); e2 = cross(nG, e1); }
      struct RPin { int q = -1; Q lo, hi; Poly g; int nF = 2; };
      auto rpin = [&](int v, bool onF) {
        const TbVertex& V = T.vertices[(size_t)v]; int kM = -1, kS = -1, third = -1; const int S = onF ? sF : sG;
        for (int k = 0; k < 3; ++k) { if (V.s[k] == sm.aux) kM = k; else if (V.s[k] == S) kS = k; else third = V.s[k]; }
        if (kM < 0 || kS < 0 || third < 0) throw BoolError("internal", "trimmed B-rep: a tangent edge ends in a vertex of other surfaces");
        RPin P; P.q = V.p[kM]; if (P.q < 0 || P.q >= (int)R.w.size()) throw BoolError("internal", "trimmed B-rep: a vertex on a patch that is none");
        const Z sM = zOf(V.pt.x[2 * kM]);
        if (onF) {  // (W4)
          if (V.p[kS] != R.w[(size_t)P.q].p) throw bad("an end of its half on the surface without an equation is not proved to lie on that surface's line of constant parameter (it lies where two patches meet)");
          Z U = zOf(V.pt.x[2 * kS]), W = zOf(V.pt.x[2 * kS + 1]); Z& across = sm.iso == 0 ? U : W; Z& along = sm.iso == 0 ? W : U; const double at = sm.isoAt.toDouble();
          across = Z{std::min(across.lo, lower(at)), std::max(across.hi, upper(at))}; along = Z{std::min(along.lo, sM.lo), std::max(along.hi, sM.hi)};
          if (!(jet(C.I(sF, V.p[kS]), U, W, 0).f[3].lo > 0)) throw bad("an end of its half on the surface without an equation is not proved to lie on that surface's line of constant parameter (the weight of the patch is not proved positive there)");
          Z Du[3], Dv[3], N[3]; frameZ(C.I(sF, V.p[kS]), U, W, Du, Dv); const A3<Z> a = vq<Z>(e1), b = vq<Z>(e2), nz = vq<Z>(nG);
          if (sgn(dotZ(a.data(), Du) * dotZ(b.data(), Dv) - dotZ(a.data(), Dv) * dotZ(b.data(), Du)) == 2) throw bad("an end of its half on the surface without an equation is not proved to lie on that surface's line of constant parameter (the surface is not proved to lie flat over the plane there)");
          crossZ(Du, Dv, N); P.nF = sgn(dotZ(N, nz.data()));
        }
        const TtForm& fZ = sp.forms[(size_t)third]; if (fZ.kind < 0) throw bad("it ends on a surface without an equation, and runs along a border that is no line and no circle (not yet)");
        surfaceOf(third); P.lo = Q::fromDouble(sM.lo - 1e-9); P.hi = Q::fromDouble(sM.hi + 1e-9); P.g = formAlongRow(fZ, R.w[(size_t)P.q].C);  // (W5)
        if (P.g.deg() < 1 || rootsIn(P.g, P.lo, P.hi) != 1) throw bad("its curve does not cross the surface it ends on exactly once near its end vertex (the surfaces of the file do not fit: the tangent edge and its end)");
        return P;
      };
      auto reaches = [&](int from, int to) { int q = from; for (size_t guard = 0; guard <= R.next.size(); ++guard) { q = R.next[(size_t)q]; if (q < 0) return false; if (q == to) return true; } return false; };
      auto before = [&](const RPin& x, const RPin& y) { return x.q == y.q ? x.hi < y.lo : reaches(x.q, y.q); };
      auto sameR = [&](const RPin& x, const RPin& y) { if (x.q != y.q) return false; const Q lo = x.lo < y.lo ? y.lo : x.lo, hi = x.hi < y.hi ? x.hi : y.hi; if (!(lo < hi)) return false; return rootsIn(polyGcd(x.g, y.g), lo, hi) >= 1; };
      // the direction of a half (si < sj = the wall: N_sj x N_si) at an end vertex, against the direction of the wall's curve there (its derivative along s is the curve's): +1, -1
      auto leavesR = [&](const TbEdge& e, int v) {
        if (e.sj != sm.aux) throw BoolError("internal", "trimmed B-rep: a half of a tangent edge whose second surface is not the auxiliary surface");
        const TbVertex& V = T.vertices[(size_t)v]; Z Ni[3], Nj[3], dir[3], Du[3] = {thin(0.0), thin(0.0), thin(0.0)}, Dv[3];
        for (int k = 0; k < 3; ++k) { if (V.s[k] == e.si) normalZ(C.I(V.s[k], V.p[k]), zOf(V.pt.x[2 * k]), zOf(V.pt.x[2 * k + 1]), Ni); if (V.s[k] == e.sj) { normalZ(C.I(V.s[k], V.p[k]), zOf(V.pt.x[2 * k]), zOf(V.pt.x[2 * k + 1]), Nj); frameZ(C.I(V.s[k], V.p[k]), zOf(V.pt.x[2 * k]), zOf(V.pt.x[2 * k + 1]), Du, Dv); } }
        crossZ(Nj, Ni, dir); const int s = sgn(dotZ(dir, Du)); if (s == 2) throw bad("whether its half runs along its curve or against it is not decided");
        return s;
      };
      const RPin f0 = rpin(eF.v0, true), f1 = rpin(eF.v1, true), g0 = rpin(eG.v0, false), g1 = rpin(eG.v1, false);
      for (int half = 0; half < 2; ++half) {  // (W6)
        const TbEdge& e = half ? eG : eF; const RPin &p0 = half ? g0 : f0, &p1 = half ? g1 : f1; const int s = leavesR(e, e.v0);
        if (!(s > 0 ? before(p0, p1) : before(p1, p0))) throw bad("its half does not run along its curve from its first end to its second");
      }
      if (f0.nF == 2) throw bad("whether the normals of the two surfaces agree at its end is not decided");
      const int nn = f0.nF * sgG; const bool along = nn > 0;
      if (!sameR(f0, along ? g0 : g1) || !sameR(f1, along ? g1 : g0)) throw bad("its two halves do not end in the same points (the surfaces of the file do not fit there)");
      for (const auto& pr : {std::make_pair(eF.v0, along ? eG.v0 : eG.v1), std::make_pair(eF.v1, along ? eG.v1 : eG.v0)}) { const int x = top(pr.first), y = top(pr.second); if (x != y) cls[(size_t)std::max(x, y)] = std::min(x, y); }
      const auto tc = T.touch.find({std::min(sm.sa, sm.sb), std::max(sm.sa, sm.sb)});
      if (tc == T.touch.end() || tc->second.aux != sm.aux || tc->second.cross || tc->second.nn != nn) throw BoolError("input", "trimmed B-rep: what is said of two surfaces that touch (the auxiliary surface, whether their normals agree) is not what is proved");
      if (tc->second.only && !provedOnly.count(tc->first)) { if (!isoTouchOnly(FP, sm.iso, sm.isoAt, fG)) throw BoolError("input", "trimmed B-rep: two surfaces that touch are said to have no other common point, and that is not known of them"); provedOnly.insert(tc->first); }
      { const bool up = before(f0, f1); const RPin &lo = up ? f0 : f1, &hi = up ? f1 : f0; R.qa = lo.q; R.a = lo.hi; R.qb = hi.q; R.b = hi.lo; }
      rails.push_back(std::move(R)); proved.insert(ka); proved.insert(kb); provedTouch.insert(tc->first); continue;
    }
    const TtCurve& c = sm.c;
    if (isZero(c.d) || (c.circle && (isZero(cross(c.d, c.e)) || c.s.sign() <= 0))) throw BoolError("input", "trimmed B-rep: the curve of a tangent edge");  // (a circle; or an ellipse by two conjugate half diameters)
    if (sm.cross) {
      // ---- The two surfaces CROSS along c (TbTouch::cross): an edge whose two surfaces touch each other in an end of
      // it (two roundings of one plane, where their ridge reaches the plane: the curve of the two has a double point
      // there, and the point is no point of three surfaces in general position with either tangent edge). Held as a
      // tangent edge is - the curves of the auxiliary surface on the one and on the other. Proved, as there: c lies on
      // the three surfaces exactly (identities); every end vertex is the one root, near it, of its third surface's
      // equation on c; each half leaves its first end along c and its ends come in that order (a curve of a
      // transversal intersection - which each half is, by tb.hpp - cannot leave c, a curve of the same two
      // surfaces: the half IS the piece of c between its ends); the ends of the two halves are the same roots.
      // And instead of "the normals are parallel along c": the two surfaces cross in every point of the edge between
      // its ends - |grad A x grad B|^2 along c, a polynomial with rational coefficients, has no root strictly
      // between the ends; a root near an end is that end itself (a common root with the equation that pins the end).
      // Whether the two halves run the same way is the product of how each leaves its first end along c.
      if (sp.forms[(size_t)sm.sa].kind < 0 || sp.forms[(size_t)sm.sb].kind < 0) throw bad("a ridge held as two halves on an auxiliary surface lies on a surface without an equation (not yet)");
      surfaceOf(sm.sa); surfaceOf(sm.sb); surfaceOf(sm.aux);
      const TtForm &fA = sp.forms[(size_t)sm.sa], &fB = sp.forms[(size_t)sm.sb], &fM = sp.forms[(size_t)sm.aux];
      if (formAlong(fA, c).deg() >= 0 || formAlong(fB, c).deg() >= 0) throw bad("a ridge held as two halves on an auxiliary surface: its curve does not lie on both surfaces exactly (the surfaces of the file do not fit there)");
      if (formAlong(fM, c).deg() >= 0) throw BoolError("internal", "trimmed B-rep: the curve of a ridge does not lie on its auxiliary surface");
      if (ea.closed || eb.closed) throw bad("a closed ridge held as two halves on an auxiliary surface (not yet)");
      const Pin a0 = pin(ea.v0, sm.sa, sm.aux, c), a1 = pin(ea.v1, sm.sa, sm.aux, c), b0 = pin(eb.v0, sm.sb, sm.aux, c), b1 = pin(eb.v1, sm.sb, sm.aux, c);
      int way[2] = {0, 0};
      for (int half = 0; half < 2; ++half) {
        const TbEdge& e = half ? eb : ea; const Pin &p0 = half ? b0 : a0, &p1 = half ? b1 : a1; const int s = leaves(e, e.v0, c, p0); way[half] = s;
        if (!(s > 0 ? p0.hi < p1.lo : p1.hi < p0.lo)) throw bad("a ridge held as two halves on an auxiliary surface: a half does not run along its curve from its first end to its second (the point of the curve without a parameter must not be on the edge)");
      }
      const int dd = way[0] * way[1]; const bool along = dd > 0;
      if (!samePoint(a0, along ? b0 : b1, c) || !samePoint(a1, along ? b1 : b0, c)) throw bad("a ridge held as two halves on an auxiliary surface: the halves do not end in the same points (the surfaces of the file do not fit there)");
      for (const auto& pr : {std::make_pair(ea.v0, along ? eb.v0 : eb.v1), std::make_pair(ea.v1, along ? eb.v1 : eb.v0)}) { const int x = top(pr.first), y = top(pr.second); if (x != y) cls[(size_t)std::max(x, y)] = std::min(x, y); }
      { const int DD = formDegree(fA) + formDegree(fB) - 2, n = (c.circle ? 4 : 2) * DD; std::vector<Q> xs, ys;
        for (int i = 0; i <= n; ++i) {
          const Q t(i - n / 2); const V3 x = curveAt(c, t); const A3<Q> gA = formGrad<Q>(fA, {x[0], x[1], x[2]}), gB = formGrad<Q>(fB, {x[0], x[1], x[2]});
          const V3 cr = cross(V3(gA[0], gA[1], gA[2]), V3(gB[0], gB[1], gB[2])); Q w(1); if (c.circle) for (int k = 0; k < 2 * DD; ++k) w = w * (Q(1) + c.s * t * t);
          xs.push_back(t); ys.push_back(dot(cr, cr) * w);
        }
        const Poly w = detail::interpolate(xs, ys);  // ((1 + t^2)^(2 DD) |grad A x grad B|^2 along c: zero where the two surfaces touch, or a normal vanishes)
        if (w.deg() < 0) throw bad("a ridge held as two halves on an auxiliary surface: its two surfaces touch all along it (a tangent edge, to be said as one)");
        const Pin &pl = a0.lo < a1.lo ? a0 : a1, &ph = a0.lo < a1.lo ? a1 : a0;
        if (!(pl.hi < ph.lo) || rootsIn(w, pl.hi, ph.lo) != 0) throw bad("a ridge held as two halves on an auxiliary surface: its two surfaces touch in a point of it between its ends, or that they do not is not decided");
        for (const Pin* P : {&pl, &ph}) { const int k = rootsIn(w, P->lo, P->hi); if (k == 0) continue;
          if (k != 1 || P->free || rootsIn(polyGcd(w, P->g), P->lo, P->hi) < 1) throw bad("a ridge held as two halves on an auxiliary surface: its two surfaces touch near an end of it, and that they touch in that end only is not proved"); } }
      const auto tc = T.touch.find({std::min(sm.sa, sm.sb), std::max(sm.sa, sm.sb)});
      if (tc == T.touch.end() || tc->second.aux != sm.aux || !tc->second.cross || tc->second.only || tc->second.nn != dd) throw BoolError("input", "trimmed B-rep: what is said of two surfaces that cross along a ridge held as two halves (the auxiliary surface, whether the halves run the same way) is not what is proved");
      proved.insert(ka); proved.insert(kb); provedTouch.insert(tc->first); noteExtent(c, &a0, &a1); continue;
    }
    if (sp.forms[(size_t)sm.sa].kind < 0 || sp.forms[(size_t)sm.sb].kind < 0) {
      // ---- one of the two surfaces has no equation (F); the other (G) and the auxiliary surface have
      const bool freeA = sp.forms[(size_t)sm.sa].kind < 0;
      if (sp.forms[(size_t)sm.sb].kind < 0 && freeA) throw bad("it lies between two surfaces without equations (two free-form surfaces: not yet)");
      const int sF = freeA ? sm.sa : sm.sb, sG = freeA ? sm.sb : sm.sa, kF = freeA ? ka : kb, kG = freeA ? kb : ka; const TbEdge &eF = T.edges[(size_t)kF], &eG = T.edges[(size_t)kG];
      const TtForm &fG = sp.forms[(size_t)sG], &fM = sp.forms[(size_t)sm.aux]; const int sgG = surfaceOf(sG); surfaceOf(sm.aux);
      if (formAlong(fG, c).deg() >= 0) throw bad("its curve does not lie on the surface with an equation exactly (it was not put so that the two touch)");
      if (formAlong(fM, c).deg() >= 0) throw BoolError("internal", "trimmed B-rep: the curve of a tangent edge does not lie on its auxiliary surface");
      // every patch of F that the half on F passes: its line of constant parameter lies on c, and F touches G along it
      std::set<int> isoOk;
      auto isoPatch = [&](int p) { if (isoOk.count(p)) return; const std::string w = isoTouches(T.surfaces[(size_t)sF][(size_t)p], sm.iso, sm.isoAt, c, fG); if (!w.empty()) throw bad(w); isoOk.insert(p); };
      const TbPair& prF = C.pair(eF.si, eF.sj);
      for (const TbStep& st : eF.steps) isoPatch(prF.pa[(size_t)st.a]);
      // A point of F (patch p, parameters in U x V) and of M is on the line of constant parameter, when on the box - widened
      // to reach the line - the equation of M along the patch is strictly monotone across the line: the line is all of
      // M there (it lies on c, and c on M). Returns the sign of N_F . grad G on the box (2: not decided).
      auto onIso = [&](int p, Z U, Z V) {
        isoPatch(p); Z& X = sm.iso == 0 ? U : V; const double at = sm.isoAt.toDouble(); X = Z{std::min(X.lo, lower(at)), std::max(X.hi, upper(at))};
        Z P3[3], Du[3], Dv[3], N[3]; if (!boxInSpace(C.I(sF, p).f, U, V, P3)) throw bad("a point of a patch is not enclosed"); frameZ(C.I(sF, p), U, V, Du, Dv);
        const A3<Z> gM = formGrad<Z>(fM, {P3[0], P3[1], P3[2]}); if (sgn(dotZ(gM.data(), sm.iso == 0 ? Du : Dv)) == 2) throw bad("a point of its half on the surface without an equation is not proved to lie on that surface's line of constant parameter (the auxiliary surface is not proved to cross the surface there)");
        crossZ(Du, Dv, N); const A3<Z> gG = formGrad<Z>(fG, {P3[0], P3[1], P3[2]}); return sgn(dotZ(N, gG.data()));
      };
      auto onIsoVertex = [&](int v) { const TbVertex& V = T.vertices[(size_t)v]; for (int k = 0; k < 3; ++k) if (V.s[k] == sF) return onIso(V.p[k], zOf(V.pt.x[2 * k]), zOf(V.pt.x[2 * k + 1])); throw BoolError("internal", "trimmed B-rep: a tangent edge ends in a vertex of other surfaces"); };
      const Poly gg = gradAlong(fG, c); int nn = 0;
      if (eF.closed != eG.closed) throw BoolError("internal", "trimmed B-rep: the two halves of a tangent edge: one closed, one not");
      if (!eF.closed) {
        const int s0 = onIsoVertex(eF.v0); onIsoVertex(eF.v1);
        if (s0 == 2) throw bad("whether the normals of the two surfaces agree at its end is not decided");
        const Pin f0 = pin(eF.v0, sF, sm.aux, c, &fG), f1 = pin(eF.v1, sF, sm.aux, c, &fG), g0 = pin(eG.v0, sG, sm.aux, c), g1 = pin(eG.v1, sG, sm.aux, c);
        for (int half = 0; half < 2; ++half) {
          const TbEdge& e = half ? eG : eF; const Pin &p0 = half ? g0 : f0, &p1 = half ? g1 : f1; const int s = leaves(e, e.v0, c, p0);
          if (!(s > 0 ? p0.hi < p1.lo : p1.hi < p0.lo)) throw bad("its half does not run along its curve from its first end to its second (a circle is to be given so that the point without a parameter is not on the edge)");
        }
        const Q lo = f0.lo < f1.lo ? f0.lo : f1.lo, hi = f0.hi < f1.hi ? f1.hi : f0.hi;
        if (rootsIn(gg, lo, hi) != 0) throw bad("the normal of the surface with an equation vanishes on it (the tip of a cone)");
        nn = s0 * sgG; const bool along = nn > 0;
        if (!samePoint(f0, along ? g0 : g1, c) || !samePoint(f1, along ? g1 : g0, c)) throw bad("its two halves do not end in the same points (the surfaces of the file do not fit there)");
        for (const auto& pr : {std::make_pair(eF.v0, along ? eG.v0 : eG.v1), std::make_pair(eF.v1, along ? eG.v1 : eG.v0)}) { const int x = top(pr.first), y = top(pr.second); if (x != y) cls[(size_t)std::max(x, y)] = std::min(x, y); }
        noteExtent(c, &f0, &f1);
      } else {
        if (!c.circle) throw BoolError("input", "trimmed B-rep: a closed tangent edge along a line");
        noteExtent(c, nullptr, nullptr);
        // the half on F: one of its points is on the line of constant parameter (so on c); the half on G: as always
        { bool done = false; for (size_t s = 0; s < eF.steps.size() && !done; ++s) { const TbStep& st = eF.steps[s]; const SsiNode& nd = prF.I.pairs[(size_t)st.a][(size_t)st.b].nodes[(size_t)st.n0];
            const int sg = onIso(prF.pa[(size_t)st.a], zOf(nd.x[0]), zOf(nd.x[1])); if (sg == 2) continue; nn = sg * sgG; done = true; }
          if (!done) throw bad("a closed one: whether the normals of the two surfaces agree is not decided"); }
        { const TbPair& pr = C.pair(eG.si, eG.sj); bool done = false; std::string last = "none of its points found";
          for (size_t s = 0; s < eG.steps.size() && !done; ++s) {
            const TbStep& st = eG.steps[s]; const SsiNode& nd = pr.I.pairs[(size_t)st.a][(size_t)st.b].nodes[(size_t)st.n0]; Z X0[3];
            if (!boxInSpace(C.I(eG.si, pr.pa[(size_t)st.a]).f, zOf(nd.x[0]), zOf(nd.x[1]), X0)) continue;
            const A3<Z> X{X0[0], X0[1], X0[2]}; const double m[3] = {0.5 * (X[0].lo + X[0].hi), 0.5 * (X[1].lo + X[1].hi), 0.5 * (X[2].lo + X[2].hi)}; double t;
            if (!curveParam(c, m, t) || std::fabs(t) > 8) continue;
            Q lo, hi; piece(c, X, lo, hi); const A3<Z> U = hull(X, curveBox(c, Z{lo.toDouble(), hi.toDouble()}));
            const A3<Z> g0 = formGrad<Z>(fG, U), g1 = formGrad<Z>(fM, U); Z tn[3]; crossZ(g0.data(), g1.data(), tn);
            int k = -1; double best = 0; for (int x = 0; x < 3; ++x) if (sgn(tn[x]) != 2 && std::min(std::fabs(tn[x].lo), std::fabs(tn[x].hi)) > best) { best = std::min(std::fabs(tn[x].lo), std::fabs(tn[x].hi)); k = x; }
            if (k < 0) { last = "the two surfaces are not proved to cross at a point of its half"; continue; }
            const Q yl = curveAt(c, lo)[k], yh = curveAt(c, hi)[k], xl = Q::fromDouble(X[(size_t)k].lo), xh = Q::fromDouble(X[(size_t)k].hi);
            if ((yl < xl && xh < yh) || (yh < xl && xh < yl)) done = true; else last = "its curve is not proved to pass through a point of its half";
          }
          if (!done) throw bad("a closed one: " + last); }
        // the gradient of G nowhere zero on the whole circle (the point without a parameter too)
        { const V3 far = c.p - c.d; const A3<Q> g = formGrad<Q>(fG, {far[0], far[1], far[2]}); if (dotT(g, g).sign() == 0 || gg.deg() < 0) throw bad("the normal of the surface with an equation vanishes on it");
          Q K(1); for (const Q& x : gg.c) { const Q r = x / gg.c.back(); const Q ab = r.sign() < 0 ? Q(0) - r : r; if (K < ab + Q(1)) K = ab + Q(1); }
          if (gg.deg() > 0 && rootsIn(gg, Q(0) - K, K) != 0) throw bad("the normal of the surface with an equation vanishes on it"); }
      }
      const auto tc = T.touch.find({std::min(sm.sa, sm.sb), std::max(sm.sa, sm.sb)});
      if (tc == T.touch.end() || tc->second.aux != sm.aux || tc->second.cross || tc->second.nn != nn) throw BoolError("input", "trimmed B-rep: what is said of two surfaces that touch (the auxiliary surface, whether their normals agree) is not what is proved");
      if (tc->second.only && !provedOnly.count(tc->first)) { if (!isoTouchOnly(T.surfaces[(size_t)sF], sm.iso, sm.isoAt, fG)) throw BoolError("input", "trimmed B-rep: two surfaces that touch are said to have no other common point, and that is not known of them"); provedOnly.insert(tc->first); }
      proved.insert(ka); proved.insert(kb); provedTouch.insert(tc->first); continue;
    }
    const int sgA = surfaceOf(sm.sa), sgB = surfaceOf(sm.sb); surfaceOf(sm.aux);
    const TtForm &fA = sp.forms[(size_t)sm.sa], &fB = sp.forms[(size_t)sm.sb], &fM = sp.forms[(size_t)sm.aux];
    // c on the three surfaces; the normals of the two parallel along c
    if (formAlong(fA, c).deg() >= 0 || formAlong(fB, c).deg() >= 0) throw bad("its curve does not lie on both surfaces exactly (they were not put so that they touch)");
    if (formAlong(fM, c).deg() >= 0) throw BoolError("internal", "trimmed B-rep: the curve of a tangent edge does not lie on its auxiliary surface");
    const int DD = formDegree(fA) + formDegree(fB) - 2, n = (c.circle ? 2 : 1) * DD; std::vector<Q> xs, ys;
    for (int i = 0; i <= n; ++i) {
      const Q t(i - n / 2); const V3 x = curveAt(c, t); const A3<Q> gA = formGrad<Q>(fA, {x[0], x[1], x[2]}), gB = formGrad<Q>(fB, {x[0], x[1], x[2]});
      if (!isZero(cross(V3(gA[0], gA[1], gA[2]), V3(gB[0], gB[1], gB[2])))) throw bad("the two surfaces do not touch along its curve exactly (they were not put so that they touch)");
      Q w(1); if (c.circle) for (int k = 0; k < DD; ++k) w = w * (Q(1) + c.s * t * t); xs.push_back(t); ys.push_back(dotT(gA, gB) * w);
    }
    const Poly h = detail::interpolate(xs, ys);  // (the two gradients, one times the other, along c: its sign says whether they agree)
    int nn = 0;
    if (ea.closed != eb.closed) throw BoolError("internal", "trimmed B-rep: the two halves of a tangent edge: one closed, one not");
    if (!ea.closed) {
      const Pin a0 = pin(ea.v0, sm.sa, sm.aux, c), a1 = pin(ea.v1, sm.sa, sm.aux, c), b0 = pin(eb.v0, sm.sb, sm.aux, c), b1 = pin(eb.v1, sm.sb, sm.aux, c);
      // each half is the piece of c between its ends: it leaves its first end along c (or against it), and its ends come in that order
      for (int half = 0; half < 2; ++half) {
        const TbEdge& e = half ? eb : ea; const Pin &p0 = half ? b0 : a0, &p1 = half ? b1 : a1; const int s = leaves(e, e.v0, c, p0);
        if (!(s > 0 ? p0.hi < p1.lo : p1.hi < p0.lo)) throw bad("its half does not run along its curve from its first end to its second (a circle is to be given so that the point without a parameter is not on the edge)");
      }
      const Q lo = a0.lo < a1.lo ? a0.lo : a1.lo, hi = a0.hi < a1.hi ? a1.hi : a0.hi;
      if (rootsIn(h, lo, hi) != 0) throw bad("a normal of one of the two surfaces vanishes on it (the tip of a cone)");
      nn = h.signAt((lo + hi) * Q(BigInt(1), BigInt(2))) * sgA * sgB;
      const bool along = nn > 0;  // (both halves run N_aux x N_surface: the same way when the two normals agree)
      if (!samePoint(a0, along ? b0 : b1, c) || !samePoint(a1, along ? b1 : b0, c)) throw bad("its two halves do not end in the same points (the surfaces of the file do not fit there)");
      for (const auto& pr : {std::make_pair(ea.v0, along ? eb.v0 : eb.v1), std::make_pair(ea.v1, along ? eb.v1 : eb.v0)}) { const int x = top(pr.first), y = top(pr.second); if (x != y) cls[(size_t)std::max(x, y)] = std::min(x, y); }
      noteExtent(c, &a0, &a1);
    } else {
      if (!c.circle) throw BoolError("input", "trimmed B-rep: a closed tangent edge along a line");
      noteExtent(c, nullptr, nullptr);
      // each half is the whole circle: one of its points lies on c (on a box round it the two equations and one coordinate are one-to-one, and c passes through the box from below that coordinate of the point to above it)
      for (int half = 0; half < 2; ++half) {
        const TbEdge& e = half ? eb : ea; const TtForm& fS = half ? fB : fA; const TbPair& pr = C.pair(e.si, e.sj); bool done = false; std::string last = "none of its points found";
        for (size_t s = 0; s < e.steps.size() && !done; ++s) {
          const TbStep& st = e.steps[s]; const SsiNode& nd = pr.I.pairs[(size_t)st.a][(size_t)st.b].nodes[(size_t)st.n0]; Z X0[3];
          if (!boxInSpace(C.I(e.si, pr.pa[(size_t)st.a]).f, zOf(nd.x[0]), zOf(nd.x[1]), X0)) continue;
          const A3<Z> X{X0[0], X0[1], X0[2]}; const double m[3] = {0.5 * (X[0].lo + X[0].hi), 0.5 * (X[1].lo + X[1].hi), 0.5 * (X[2].lo + X[2].hi)}; double t;
          if (!curveParam(c, m, t) || std::fabs(t) > 8) continue;
          Q lo, hi; piece(c, X, lo, hi); const A3<Z> U = hull(X, curveBox(c, Z{lo.toDouble(), hi.toDouble()}));
          const A3<Z> g0 = formGrad<Z>(fS, U), g1 = formGrad<Z>(fM, U); Z tn[3]; crossZ(g0.data(), g1.data(), tn);
          int k = -1; double best = 0; for (int x = 0; x < 3; ++x) if (sgn(tn[x]) != 2 && std::min(std::fabs(tn[x].lo), std::fabs(tn[x].hi)) > best) { best = std::min(std::fabs(tn[x].lo), std::fabs(tn[x].hi)); k = x; }
          if (k < 0) { last = "the two surfaces are not proved to cross at a point of its half"; continue; }
          const Q yl = curveAt(c, lo)[k], yh = curveAt(c, hi)[k], xl = Q::fromDouble(X[(size_t)k].lo), xh = Q::fromDouble(X[(size_t)k].hi);
          if ((yl < xl && xh < yh) || (yh < xl && xh < yl)) done = true; else last = "its curve is not proved to pass through a point of its half";
        }
        if (!done) throw bad("a closed one: " + last);
      }
      if (h.deg() != n || h.c[0].sign() == 0) throw bad("a normal of one of the two surfaces vanishes on it");
      Q K(1); for (const Q& x : h.c) { const Q r = x / h.c.back(); const Q ab = r.sign() < 0 ? Q(0) - r : r; if (K < ab + Q(1)) K = ab + Q(1); }
      if (rootsIn(h, Q(0) - K, K) != 0) throw bad("a normal of one of the two surfaces vanishes on it");
      nn = h.c[0].sign() * sgA * sgB;
    }
    const auto tc = T.touch.find({std::min(sm.sa, sm.sb), std::max(sm.sa, sm.sb)});
    if (tc == T.touch.end() || tc->second.aux != sm.aux || tc->second.cross || tc->second.nn != nn) throw BoolError("input", "trimmed B-rep: what is said of two surfaces that touch (the auxiliary surface, whether their normals agree) is not what is proved");
    if (tc->second.only && !touchOnly(fA, fB)) throw BoolError("input", "trimmed B-rep: two surfaces that touch are said to have no other common point, and that is not known of them");
    proved.insert(ka); proved.insert(kb); provedTouch.insert(tc->first);
  }
  // ---- No two edges held as two halves run along one another (2026-12-12; docs/DESIGN.md, "尖りの辺" - the reader).
  // Each is proved above to BE a piece of its rational curve c, with two faces that touch (or cross) along it: about a
  // point inside it the boundary is those two faces and nothing else. A point of another such edge (its ends too)
  // inside this one is then a place where the boundary touches itself - two bodies that lie against each other along
  // a line, each side of it a groove of angle zero (a rod on a plate): no solid, though every edge has its two faces
  // and no curve of two surfaces carries two edges (tbBuild refuses THAT: the plate's plane on both sides). Exact:
  // three points of the one edge - inside the boxes of its ends, and between - are rational points; whether such a
  // point lies on the other's curve, and strictly between the boxes of its ends there, is asked with rational numbers.
  // (Two edges that lie along one another by less than the boxes of their ends - 1e-7 of the curve's parameter - are
  //  not found: like every place where two faces meet away from their common edges, see the head of tb.hpp.)
  { auto paramOn = [](const TtCurve& c, const V3& X, Q& t) -> int {  // 0: X is not on the curve; 1: at the parameter t; 2: the point of a circle that has no parameter
      const V3 w = X - c.p;
      if (!c.circle) { if (!isZero(cross(w, c.d))) return 0; t = dot(w, c.d) / dot(c.d, c.d); return 1; }
      Q al, be; conicCoords(c, w, al, be); if (!isZero(w - c.d * al - c.e * be) || al * al + c.s * be * be != Q(1)) return 0;
      if ((Q(1) + al).sign() == 0) return 2; t = be / (Q(1) + al); return 1; };
    for (size_t i = 0; i < extents.size(); ++i) for (size_t j = 0; j < extents.size(); ++j) { if (i == j) continue; const Extent &I = extents[i], &J = extents[j];
      const Q three[3] = {J.closed ? Q(-1) : J.lo, J.closed ? Q(0) : (J.lo + J.hi) * Q(BigInt(1), BigInt(2)), J.closed ? Q(1) : J.hi};
      for (const Q& tj : three) { Q t; const int on = paramOn(*I.c, curveAt(*J.c, tj), t); if (on == 0) continue;
        if (I.closed || (on == 1 && I.lo < t && t < I.hi)) throw bad("two tangent edges run along one another (the boundary touches itself along a curve there: two bodies that lie against each other, not a solid)"); } } }
  // (the same for the rails - their curves are chains of rational Bezier curves: three rational points of every edge
  //  held as two halves, asked of every rail; three rational points of every rail, asked of every other edge)
  if (!rails.empty()) {
    auto railPoints = [&](const RailExt& J) { std::vector<V3> out; out.push_back(fromH(rowAtH(J.w[(size_t)J.qa].C, J.a))); out.push_back(fromH(rowAtH(J.w[(size_t)J.qb].C, J.b)));
      out.push_back(fromH(rowAtH(J.w[(size_t)J.qa].C, J.qa == J.qb ? (J.a + J.b) * Q(BigInt(1), BigInt(2)) : Q(1)))); return out; };
    // is X a point of the rail strictly between its ends? (X on the plane; then on a wall's curve: a common root of N_k(s) - X_k W(s), k = 0, 1, 2)
    auto insideRail = [&](const RailExt& I, const V3& X) {
      if (dot(I.n, X) != I.d) return false;
      int q = I.qa; for (size_t guard = 0; guard <= I.w.size() && q >= 0; ++guard) {
        const std::vector<H4>& Cq = I.w[(size_t)q].C; const Poly W = rowCoord(Cq, 3); Poly g; for (int k = 0; k < 3; ++k) g = polyGcd(g, rowCoord(Cq, k) + W * Poly(std::vector<Q>{Q(0) - X[k]}));
        const Q lo = q == I.qa ? I.a : Q(0), hi = q == I.qb ? I.b : Q(1);
        if (g.deg() >= 1 && lo < hi) { Poly sf = squareFree(g); const bool zLo = sf.signAt(lo) == 0, zHi = sf.signAt(hi) == 0;
          if ((zLo && q != I.qa) || (zHi && q != I.qb)) return true;  // (a joint of two walls inside the edge)
          if (zLo) sf = polyDiv(sf, Poly(std::vector<Q>{Q(0) - lo, Q(1)})); if (zHi && sf.deg() >= 1) sf = polyDiv(sf, Poly(std::vector<Q>{Q(0) - hi, Q(1)}));  // (the ends of the edge themselves do not count)
          if (sf.deg() >= 1) { const Sturm st(sf); if (st.variations(lo) - st.variations(hi) > 0) return true; } }
        if (q == I.qb) break; q = I.next[(size_t)q]; }
      return false; };
    const char* msg = "two tangent edges run along one another (the boundary touches itself along a curve there: two bodies that lie against each other, not a solid)";
    for (size_t i = 0; i < rails.size(); ++i) {
      for (size_t j = 0; j < rails.size(); ++j) if (i != j) for (const V3& X : railPoints(rails[j])) if (insideRail(rails[i], X)) throw bad(msg);
      for (const Extent& J : extents) { const Q three[3] = {J.closed ? Q(-1) : J.lo, J.closed ? Q(0) : (J.lo + J.hi) * Q(BigInt(1), BigInt(2)), J.closed ? Q(1) : J.hi}; for (const Q& tj : three) if (insideRail(rails[i], curveAt(*J.c, tj))) throw bad(msg); }
    }
    auto paramOn2 = [](const TtCurve& c, const V3& X, Q& t) -> int { const V3 w = X - c.p;
      if (!c.circle) { if (!isZero(cross(w, c.d))) return 0; t = dot(w, c.d) / dot(c.d, c.d); return 1; }
      Q al, be; conicCoords(c, w, al, be); if (!isZero(w - c.d * al - c.e * be) || al * al + c.s * be * be != Q(1)) return 0;
      if ((Q(1) + al).sign() == 0) return 2; t = be / (Q(1) + al); return 1; };
    for (const Extent& I : extents) for (const RailExt& J : rails) for (const V3& X : railPoints(J)) { Q t; const int on = paramOn2(*I.c, X, t); if (on == 0) continue; if (I.closed || (on == 1 && I.lo < t && t < I.hi)) throw bad(msg); }
  }
  for (const auto& kv : T.touch) if (!provedTouch.count(kv.first)) throw BoolError("input", "trimmed B-rep: two surfaces said to touch, without a proof");
  for (size_t k = 0; k < T.edges.size(); ++k) if (tbTwin(T, (int)k) >= 0 && !proved.count((int)k)) throw BoolError("input", "trimmed B-rep: a tangent edge without its curve");
  // ---- three surfaces said to have ONE common point, where their curves touch (TbSolid::kiss; tbCheck has proved that
  // the vertices there are the given point X and that the three surfaces pass through it). Proved here for two planes
  // and a surface with an equation: the common points of the three are the points of the line of the two planes,
  // X + t u (u the cross product of the normals), on the third surface - the real roots of g(t), its equation along
  // the line (rational coefficients). The third surface is of degree two (a cylinder, a sphere, a cone): g is a
  // quadratic c0 + c1 t + c2 t^2. X is a common point: c0 = 0. The line touches there: c1 = 0 as well - with c0 = 0
  // that is the discriminant c1^2 - 4 c0 c2, exactly zero. And c2 is not zero (else the whole line lies on the
  // surface): g = c2 t^2 has the one root t = 0, so X is the only common point. Other kinds (a torus) are refused.
  for (const auto& kv : T.kiss) {
    int pl[2] = {-1, -1}, np = 0, cv = -1; for (int x : kv.first) { if (sp.forms[(size_t)x].kind == 0 && np < 2) pl[np++] = x; else cv = x; }
    if (np != 2 || cv < 0 || sp.forms[(size_t)cv].kind <= 0 || formDegree(sp.forms[(size_t)cv]) != 2) throw bad("three surfaces said to have one common point: not two planes and a cylinder, a sphere or a cone (not yet)");
    const TtForm &fa = sp.forms[(size_t)pl[0]], &fc = sp.forms[(size_t)pl[1]], &fb = sp.forms[(size_t)cv]; const V3& X = kv.second.X; const V3 u = cross(fa.pl.n, fc.pl.n);
    if (isZero(u)) throw bad("three surfaces said to have one common point: the two planes are parallel");
    for (const TtForm* f : {&fa, &fc, &fb}) if (formValue<Q>(*f, {X[0], X[1], X[2]}).sign() != 0) throw BoolError("input", "trimmed B-rep: three surfaces said to have one common point: the point is not on them");
    TtCurve L; L.p = X; L.d = u; const Poly g = formAlong(fb, L);
    if (g.deg() != 2 || g.c[0].sign() != 0 || g.c[1].sign() != 0) throw bad("three surfaces said to have one common point: the line of the two planes does not touch the third surface there (it crosses it, or lies on it)");
    TbCorner K; K.X = X; std::set<int> ss; const int c = tbSame(T, kv.second.v);
    for (size_t w = 0; w < T.vertices.size(); ++w) if (tbSame(T, (int)w) == c) { K.vertices.push_back((int)w); for (int i = 0; i < 3; ++i) ss.insert(T.vertices[w].s[i]); }
    K.surfaces.assign(ss.begin(), ss.end()); cornerCheck(T, K);
    for (int w : K.vertices) { const int x = top(K.vertices[0]), y = top(w); if (x != y) cls[(size_t)std::max(x, y)] = std::min(x, y); }
  }
  // (the vertices of a vertex of four or more surfaces - TbCorner - are one point: every one of them is the corner's exact point. Proved here again: cornerCheck)
  for (const TbCorner& K : T.corners) { cornerCheck(T, K); for (int w : K.vertices) { const int x = top(K.vertices[0]), y = top(w); if (x != y) cls[(size_t)std::max(x, y)] = std::min(x, y); } }
  for (size_t v = 0; v < T.vertices.size(); ++v) if (tbSame(T, (int)v) != (int)v && top((int)v) != top(tbSame(T, (int)v))) throw bad("vertices of different surfaces are said to be one point where no tangent edge ends (four or more surfaces through a point: not yet)");
}

// A B-rep with tangent edges from its description: tbBuild, then ttProve.
inline TbSolid ttBuild(const TtSpec& sp, const SsiOptions& opt = SsiOptions()) {
  std::vector<int> edgeMap; TbSolid T = tbBuild(sp.tb, opt, &edgeMap); ttProve(T, sp, edgeMap, opt); return T;
}

// ---------------------------------------------------------------- surfaces with equations, as patches
// A rotation with rational entries whose third column is the unit vector a (rational), turned about a by an angle of no
// special kind (another for every salt): the seams of what is made in this frame lie along nothing.
struct TtFrame { V3 e1, e2, e3; };
inline TtFrame ttFrame(const V3& a, int salt = 0) {
  if (dot(a, a) != Q(1)) throw BoolError("input", "trimmed B-rep: the axis of a frame must be a unit vector");
  Q q[4]; const Q half(BigInt(1), BigInt(2));
  if (a[2] > Q(0) - half) { q[0] = Q(1) + a[2]; q[1] = Q(0) - a[1]; q[2] = a[0]; q[3] = Q(0); } else { q[0] = Q(0) - a[1]; q[1] = Q(1) - a[2]; q[2] = Q(0); q[3] = a[0]; }
  { const int k = salt < 0 ? -salt : salt; const Q c(2 * k + 11), s(k + 3), w = q[0], x = q[1], y = q[2], z = q[3]; q[0] = w * c - z * s; q[1] = x * c + y * s; q[2] = y * c - x * s; q[3] = w * s + z * c; }
  const Q &w = q[0], &x = q[1], &y = q[2], &z = q[3], N = w * w + x * x + y * y + z * z, two(2); if (N.sign() == 0) throw BoolError("internal", "trimmed B-rep: a frame");
  TtFrame f;
  f.e1 = V3(w * w + x * x - y * y - z * z, two * (x * y + w * z), two * (x * z - w * y)) * (Q(1) / N); f.e2 = V3(two * (x * y - w * z), w * w - x * x + y * y - z * z, two * (y * z + w * x)) * (Q(1) / N);
  f.e3 = V3(two * (x * z + w * y), two * (y * z - w * x), w * w - x * x - y * y + z * z) * (Q(1) / N);
  if (!isZero(f.e3 - a) || !isZero(cross(f.e1, f.e2) - f.e3) || dot(f.e1, f.e1) != Q(1)) throw BoolError("internal", "trimmed B-rep: a frame is not one");
  return f;
}
// the circle c + cos u + sin v (u, v: orthogonal and of one length - the radius), once round
inline NurbsCurve ttCircle(const V3& c, const V3& u, const V3& v) {
  using namespace nurbs_detail; std::vector<V3> cp; std::vector<Q> cw;
  for (int i = 0; i < 9; ++i) { cp.push_back(c + u * Q(circleX()[i]) + v * Q(circleY()[i])); cw.push_back(Q(circleW()[i])); }
  return NurbsCurve::make(2, circleKnots(), cp, cw);
}
// the cylinder of radius r round the line o + t e3, for t from q0 to q1
inline std::vector<BezierPatch> ttCylinder(const V3& o, const TtFrame& f, const Q& r, const Q& q0, const Q& q1, TtForm& form) {
  form = TtForm(); form.kind = 1; form.cy = Cylinder{o, f.e3, r * r};
  return extrude(ttCircle(o + f.e3 * q0, f.e1 * r, f.e2 * r), f.e3 * (q1 - q0)).patches();
}
// (2026-12-09) The cylinder of radius r round the line o + t a, where a is NO unit vector (a . a = s, any positive rational
// number): e1 is a rational unit vector across a, and e2 = a x e1 (e2 . e2 = s). Its circle is o + X e1 + Y e2 with
// X^2 + s Y^2 = r^2 - a conic with the rational point (r, 0), so (X, Y) = r ((1 - s t^2), 2 t) / (1 + s t^2): four arcs
// of rational points, t in [-tau, 0] and [0, tau] of this chart and of the chart turned by half a turn
// (tau' = 1 / (s tau)); the first arc starts at an angle of no special kind (turn: a rational t, another for every salt).
// The heights q0, q1 are in units of the length of a.
inline V3 ttSkewTurn(const V3& a, const V3& e1, const Q& t) { const Q s = dot(a, a), den = Q(1) + s * t * t; return e1 * ((Q(1) - s * t * t) / den) + cross(a, e1) * (Q(2) * t / den); }  // (the unit vector across a at the parameter t of the conic from e1: rational)
inline std::vector<BezierPatch> ttCylinderSkew(const V3& o, const V3& a, const V3& e10, const Q& r, const Q& q0, const Q& q1, TtForm& form, int salt = 0) {
  const Q s = dot(a, a); if (s.sign() <= 0 || dot(a, e10).sign() != 0 || dot(e10, e10) != Q(1) || r.sign() <= 0) throw BoolError("input", "trimmed B-rep: a cylinder round an axis that is no unit vector asks for a unit vector across it");
  const int k = salt < 0 ? -salt : salt; const V3 e1 = ttSkewTurn(a, e10, Q(BigInt(k % 9 + 3), BigInt(2 * (k % 9) + 11))), e2 = cross(a, e1);
  if (dot(e1, e1) != Q(1) || dot(a, e1).sign() != 0) throw BoolError("internal", "trimmed B-rep: a unit vector across an axis is not one");
  const Q tau = Q::fromDouble(std::ldexp(std::round(std::ldexp(1 / std::sqrt(s.toDouble()), 6)), -6)), tau2 = Q(1) / (s * tau);  // (tau: 1 / sqrt(s) to 1/64 - the four arcs are quarters, nearly)
  const V3 base = o + a * q0; std::vector<V3> cp; std::vector<Q> cw;
  // one arc, t from t0 to t1 of the chart sg (+1, -1): the three control points of N(t) = base W + sg r ((1 - s t^2) e1 + 2 t e2), W = 1 + s t^2
  auto arc = [&](int sg, const Q& t0, const Q& t1, const Q& scale, bool first) {
    auto W = [&](const Q& x, const Q& y) { return Q(1) + s * x * y; };  // (the blossoms of 1 + s t^2, 1 - s t^2 and 2 t at (x, y))
    auto P = [&](const Q& x, const Q& y) { return base + (e1 * (Q(1) - s * x * y) + e2 * (x + y)) * (r * Q(sg) / W(x, y)); };
    const Q xs[3][2] = {{t0, t0}, {t0, t1}, {t1, t1}};
    for (int i = first ? 0 : 1; i < 3; ++i) { cp.push_back(P(xs[i][0], xs[i][1])); cw.push_back(W(xs[i][0], xs[i][1]) * scale); }
  };
  const Q z(0); Q sc(1);
  arc(1, z - tau, z, sc, true); arc(1, z, tau, sc, false);
  sc = cw.back() / (Q(1) + s * tau2 * tau2); arc(-1, z - tau2, z, sc, false); arc(-1, z, tau2, sc, false);
  form = TtForm(); form.kind = 1; form.cy = Cylinder{o, a, r * r};
  return extrude(NurbsCurve::make(2, nurbs_detail::circleKnots(), cp, cw), a * (q1 - q0)).patches();
}
// the torus round the line o + t e3: its circle of radius R round o, its tube of radius r (the tube's own circle starts
// at an angle of no special kind, so that no seam is the outermost, innermost, highest or lowest circle)
// (tube: which of a few such angles - a tangent circle's plane or cylinder must not meet the torus along a seam; see ttTubeFor)
inline std::pair<Q, Q> ttTubeAngle(int tube) { static const long long T[5][3] = {{3, 4, 5}, {5, 12, 13}, {8, 15, 17}, {20, 21, 29}, {7, 24, 25}}; const long long* t = T[((tube % 5) + 5) % 5]; return {Q(BigInt(t[0]), BigInt(t[2])), Q(BigInt(t[1]), BigInt(t[2]))}; }
// the first tube angle none of whose four seams lies, in the half plane through the axis, in one of the directions (+-C, +-S) from the centre of the tube
inline int ttTubeFor(const std::vector<std::pair<Q, Q>>& avoid) {
  auto ab = [](const Q& x) { return x.sign() < 0 ? Q(0) - x : x; };
  for (int k = 0; k < 5; ++k) { const std::pair<Q, Q> cs = ttTubeAngle(k); bool bad = false; for (const auto& a : avoid) { const Q C = ab(a.first), S = ab(a.second); if ((C == cs.first && S == cs.second) || (C == cs.second && S == cs.first)) bad = true; } if (!bad) return k; }
  return 0;
}
inline std::vector<BezierPatch> ttTorus(const V3& o, const TtFrame& f, const Q& R, const Q& r, TtForm& form, int tube = 0) {
  form = TtForm(); form.kind = 4; form.to = Torus{o, f.e3, R, r};
  const std::pair<Q, Q> cs = ttTubeAngle(tube); const Q c = cs.first, s = cs.second;
  return revolve(ttCircle(o + f.e1 * R, (f.e1 * c + f.e3 * s) * r, (f.e3 * c - f.e1 * s) * r), o, f.e3).patches();
}
// the sphere of radius r round o (its poles on the line o + t e3: give a frame that looks nowhere special)
inline std::vector<BezierPatch> ttSphere(const V3& o, const TtFrame& f, const Q& r, TtForm& form) {
  form = TtForm(); form.kind = 2; form.sp = Sphere{o, r * r};
  const long long X[5] = {0, 1, 1, 1, 0}, Zc[5] = {-1, -1, 0, 1, 1}, W[5] = {1, 1, 2, 2, 4}; std::vector<V3> cp; std::vector<Q> cw, k;
  for (int i = 0; i < 5; ++i) { cp.push_back(o + f.e1 * (r * Q(X[i])) + f.e3 * (r * Q(Zc[i]))); cw.push_back(Q(W[i])); }
  for (int i : {0, 0, 0, 1, 1, 2, 2, 2}) k.push_back(Q(i));
  return revolve(NurbsCurve::make(2, k, cp, cw), o, f.e3).patches();
}
// the plane n . x = d as one patch (tbPlane)
inline BezierPatch ttPlane(const V3& n, const Q& d, const V3& mid, double reach, int salt, TtForm& form) { form = TtForm(); form.kind = 0; form.pl = Plane{n, d}; return tbPlane(n, d, mid, reach, salt); }

}  // namespace geonel::exact
