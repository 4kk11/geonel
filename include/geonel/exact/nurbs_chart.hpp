// nurbs_chart.hpp — a rational Bezier patch as a chart of the generic engine: the curves that other surfaces cut on
// it, and their exact arrangement in the parameter square.
//
// Second piece of M5 (docs/M5_NURBS.md, N0/N2). A patch gives X(s, t) = (N0, N1, N2) / D with polynomials in (s, t);
// D > 0 on the square because the weights are positive. Substituting into the equation G = 0 of a plane, a quadric or
// a torus gives one polynomial F(s, t): the cut curve, exactly. The arrangement of such curves in [0, 1]^2 is computed
// by cad.hpp, the same code that arranges curves on planes, cylinders, cones and tori.
//
// Not here yet: solids with NURBS faces and the Boolean. This header only reads the generic engine; it changes nothing.
#pragma once
#include "generic.hpp"
#include "nurbs.hpp"

namespace geonel::exact {

// the chart of a patch: x = s, y = t
struct PatchChart { BiPoly N[3], D; };
inline PatchChart chartOf(const BezierPatch& p) {
  auto pw = p.power();
  PatchChart c;
  for (int k = 0; k < 4; ++k) {
    std::vector<Poly> rows;  // coefficient of t^b: a polynomial in s
    for (int b = 0; b <= p.dv; ++b) { std::vector<Q> cs; for (int a = 0; a <= p.du; ++a) cs.push_back(pw[k][a][b]); rows.push_back(Poly(cs)); }
    (k < 3 ? c.N[k] : c.D) = BiPoly(rows);
  }
  return c;
}

// equations of surfaces, as the generic engine writes them
using SurfaceEq = detail::Tri;
inline SurfaceEq equationOf(const V3& n, const Q& d) { return detail::triOf(n, d); }  // the plane n.X = d
inline SurfaceEq equationOf(const Sphere& s) { return detail::triOf(quadricOf(s)); }
inline SurfaceEq equationOf(const Cylinder& c) { return detail::triOf(quadricOf(c)); }
inline SurfaceEq equationOf(const Cone& c) { return detail::triOf(quadricOf(c)); }      // both nappes
inline SurfaceEq equationOf(const Torus& t) { return detail::triOf(t); }

// What a surface cuts on a patch.
struct PatchCut {
  bool onSurface = false;       // the whole patch lies on the surface (F is identically zero)
  BiPoly raw;                   // G(X(s, t)) D^deg: zero exactly on the cut
  BiPoly curve;                 // the part of the cut that is not a line s = const and not a side of the square;
                                // square-free, constant when there is no such part
  Poly sLines;                  // the lines s = const of the cut: the roots of this polynomial (monic, square-free; constant: none)
  bool side[4] = {false, false, false, false};  // the cut contains the side s = 0, s = 1, t = 0, t = 1 of the square
};
// G(X(s, t)) D^deg: the equation of the surface on the patch, as it comes (not square-free, lines and sides still in it)
inline BiPoly equationOnPatch(const PatchChart& c, const SurfaceEq& G) { return detail::pullBack(G, c.N, c.D); }
inline PatchCut cutOnPatch(const PatchChart& c, const SurfaceEq& G) {
  PatchCut r; r.raw = equationOnPatch(c, G);
  if (r.raw.isZero()) { r.onSurface = true; return r; }
  BiPoly F = squareFree(r.raw);
  // the factor in s alone: lines s = const (rulings and the like)
  Poly g = contentX(F);
  r.sLines = Poly({Q(1)});
  if (g.deg() >= 1) {
    F = divideX(F, g);
    r.side[0] = g.eval(Q(0)).sign() == 0; r.side[1] = g.eval(Q(1)).sign() == 0;
    if (r.side[0]) g = polyDiv(g, Poly({Q(0), Q(1)}));
    if (r.side[1]) g = polyDiv(g, Poly({Q(-1), Q(1)}));
    r.sLines = g.deg() >= 1 ? scaled(g, Q(1) / g.c.back()) : Poly({Q(1)});
  }
  // the bottom and the top of the square are curves of the arrangement already
  r.side[2] = stripY(F, Poly({Q(0), Q(1)})) > 0;
  r.side[3] = stripY(F, Poly({Q(-1), Q(1)})) > 0;
  // a factor in t alone without a root in [0, 1] is no curve (the weight of a rational patch, 1 + t^2, comes out of a
  // plane square to the axis of a solid of revolution and out of a coaxial cylinder alike: left in, two such cuts would
  // seem to share a curve)
  { const BiPoly S = F.swapXY(); const Poly gy = contentX(S);
    if (gy.deg() >= 1) { bool root = false; for (const AlgReal& a : AlgReal::roots(gy)) if (a.cmp(Q(0)) >= 0 && a.cmp(Q(1)) <= 0) root = true;
      if (!root) F = divideX(S, gy).swapXY(); } }
  r.curve = F;
  return r;
}

struct PatchArrangeError : std::runtime_error { explicit PatchArrangeError(const std::string& m) : std::runtime_error("patch arrangement: " + m) {} };

// The exact arrangement, in the square [0, 1]^2 of the patch, of the cuts of several surfaces. Throws PatchArrangeError
// when the patch lies on one of the surfaces or two cuts share a curve (these need the Boolean's handling of coincident
// faces and are not treated here).
inline Cad arrangeOnPatch(const std::vector<PatchCut>& cuts) {
  Cad cad;
  Poly lines({Q(1)});
  for (const PatchCut& c : cuts) {
    if (c.onSurface) throw PatchArrangeError("the patch lies on one of the surfaces");
    if (!isConstant(c.curve)) {
      for (const BiPoly& o : cad.curves) if (!isConstant(biGcd(o, c.curve))) throw PatchArrangeError("two cuts share a curve");
      cad.curves.push_back(c.curve);
    }
    if (c.sLines.deg() >= 1) { const Poly g = polyGcd(lines, c.sLines); lines = lines * (g.deg() >= 1 ? polyDiv(c.sLines, g) : c.sLines); }
  }
  cad.setWindow(Q(0), Q(1), Q(0), Q(1));
  if (lines.deg() >= 1) for (const AlgReal& a : AlgReal::roots(lines)) if (a.cmp(Q(0)) > 0 && a.cmp(Q(1)) < 0) cad.verticals.push_back(a);
  // the vertices (as computeVertices, plus lines s = const at irrational s: their points are common zeros with `lines`)
  const int nC = (int)cad.curves.size();
  auto inside = [&](const Pt2& p) { return p.xw.cmp(Q(0)) >= 0 && p.xw.cmp(Q(1)) <= 0 && p.y.cmp(Q(0)) >= 0 && p.y.cmp(Q(1)) <= 0; };
  auto add = [&](const std::vector<Pt2>& pts) { for (const Pt2& p : pts) if (inside(p)) addVertex(cad.verts, p); };
  for (int x = 0; x <= 1; ++x) for (int y = 0; y <= 1; ++y) { Pt2 p; p.x = p.xw = AlgReal(Q(x)); p.y = AlgReal(Q(y)); addVertex(cad.verts, p); }
  for (int i = 0; i < nC; ++i) {
    if (cad.curves[i].degY() >= 1) add(solveSystem(cad.curves[i], cad.curves[i].dY()));
    for (int j = i + 1; j < nC; ++j) add(solveSystem(cad.curves[i], cad.curves[j]));
    for (int x = 0; x <= 1; ++x) for (AlgReal& y : AlgReal::roots(cad.curves[i].atX(Q(x)))) { Pt2 p; p.x = p.xw = AlgReal(Q(x)); p.y = y; if (inside(p)) addVertex(cad.verts, p); }
    if (lines.deg() >= 1) add(solveSystem(cad.curves[i], BiPoly::ofX(lines)));
  }
  cad.build();
  return cad;
}

}  // namespace geonel::exact
