// nurbs_foreign.hpp - what an arrangement on another surface's chart needs to know about a curve cut on NURBS
// patches (M5; docs/M5_NURBS.md, "b" and "c": the curve has an equation on the patch's chart, none on the other's).
//
//   - the points of a solid's patches on two surfaces at once (three surfaces meeting): vertices of the arrangement
//     of the two cuts on a patch;
//   - for a plane section, seen in a rational frame (x, y) of its plane: the turning points, where x is stationary
//     along the section (between two of them an arc is monotone in x), and the points of the section at a rational x,
//     in the order of their y.
// Every point comes with its exact coordinates (MVertex: one algebraic number).
#pragma once
#include "nurbs_vertex.hpp"
#include "nurbs_point.hpp"

namespace geonel::exact {

struct PatchPoint { int patch = -1; AlgReal s, t; MVertex v; };

namespace nforeign_detail {
inline void addUnique(std::vector<PatchPoint>& out, PatchPoint&& p) { for (const PatchPoint& o : out) if (samePoint(o.v, p.v)) return; out.push_back(std::move(p)); }
}

// The points of the solid's patches that lie on both surfaces, each once (a point on an edge shared by two patches is
// reported for the first of them). Throws PatchArrangeError when a patch lies on one of the surfaces or the two cuts
// share a curve on it, ncut_detail::Unsupported when both cuts contain parameter lines of one patch (where two such
// lines meet is not a vertex of the arrangement).
inline std::vector<PatchPoint> pointsOnTwoSurfaces(const NurbsSolid& A, const SurfaceEq& g1, const SurfaceEq& g2) {
  std::vector<PatchPoint> out;
  for (size_t p = 0; p < A.patches.size(); ++p) {
    const PatchChart ch = chartOf(A.patches[p]); const PatchCut c1 = cutOnPatch(ch, g1), c2 = cutOnPatch(ch, g2);
    if (npoint_detail::hasParameterLine(c1) && npoint_detail::hasParameterLine(c2)) throw ncut_detail::Unsupported("pointsOnTwoSurfaces: both cuts contain parameter lines of a patch");
    const Cad cad = arrangeOnPatch({c1, c2});
    for (size_t v = 0; v < cad.verts.size(); ++v) {
      if (cad.wallOf[v] < 0) continue;
      const CadVertex& cv = cad.verts[v];
      if (signAt(c1.raw, cv.x, cv.y) != 0 || signAt(c2.raw, cv.x, cv.y) != 0) continue;
      nforeign_detail::addUnique(out, PatchPoint{(int)p, cv.x, cv.y, vertexOnPatch(ch, cv)});
    }
  }
  return out;
}

// The turning points of the section of the solid's patches by the plane n.X = d, with respect to the coordinate
// x = e1.X (e1 a rational direction in the plane): the points of the section where x is stationary along it, and the
// singular points of the cut curves. On a patch they are the common zeros of the cut F = (n.N - d D) and of
// K = F_s (U_t D - U D_t) - F_t (U_s D - U D_s), U = e1.N: the Jacobian of (F, U / D) times D^2. Pieces of the section
// along parameter lines of the patch (a level plane on a solid of revolution) are treated by the derivative along the line.
// Throws ncut_detail::Unsupported when a piece of the section runs at constant x (a segment square to e1: the system
// has a curve of solutions).
inline std::vector<PatchPoint> turningPoints(const NurbsSolid& A, const V3& n, const Q& d, const V3& e1) {
  if (dot(n, e1).sign() != 0 || isZero(e1)) throw BoolError("input", "turningPoints: e1 must be a non-zero direction in the plane");
  std::vector<PatchPoint> out; const SurfaceEq eq = equationOf(n, d);
  for (size_t p = 0; p < A.patches.size(); ++p) {
    const PatchChart ch = chartOf(A.patches[p]); const PatchCut cut = cutOnPatch(ch, eq);
    if (cut.onSurface) continue;  // a flat patch in the plane: no curve
    const BiPoly U = scaled(ch.N[0], e1[0]) + scaled(ch.N[1], e1[1]) + scaled(ch.N[2], e1[2]);
    const BiPoly xs = U.dX() * ch.D - U * ch.D.dX(), xt = U.dY() * ch.D - U * ch.D.dY();  // D^2 times the derivatives of x = U / D
    std::vector<Pt2> pts; auto add = [&](const std::vector<Pt2>& v) { pts.insert(pts.end(), v.begin(), v.end()); };
    try {
      if (!isConstant(cut.curve)) add(solveSystem(cut.curve, cut.curve.dX() * xt - cut.curve.dY() * xs));
      // the pieces of the section along parameter lines: lines s = const (x stationary in t), and sides of the square
      if (cut.sLines.deg() >= 1) add(solveSystem(BiPoly::ofX(cut.sLines), xt));
      if (cut.side[0]) add(solveSystem(BiPoly::X(), xt));
      if (cut.side[1]) add(solveSystem(BiPoly::X() - BiPoly::constant(Q(1)), xt));
      if (cut.side[2]) add(solveSystem(BiPoly::Y(), xs));
      if (cut.side[3]) add(solveSystem(BiPoly::Y() - BiPoly::constant(Q(1)), xs));
    } catch (const NotCoprime&) { throw ncut_detail::Unsupported("turningPoints: a piece of the section runs at constant x"); }
    for (const Pt2& q : pts) {
      if (q.xw.cmp(Q(0)) < 0 || q.xw.cmp(Q(1)) > 0 || q.y.cmp(Q(0)) < 0 || q.y.cmp(Q(1)) > 0) continue;
      nforeign_detail::addUnique(out, PatchPoint{(int)p, q.x, q.y, vertexOnPatch(ch, q.x, q.y)});
    }
  }
  return out;
}

// The points where the section by the plane n.X = d meets the edges of the patches (corners included), each once.
// Across an edge the solid may have a crease, and the section a corner: the pieces of the section that are monotone
// in x are those inside one patch between two neighbouring points of turningPoints and edgePoints together.
inline std::vector<PatchPoint> edgePoints(const NurbsSolid& A, const V3& n, const Q& d) {
  std::vector<PatchPoint> out; const SurfaceEq eq = equationOf(n, d);
  for (size_t p = 0; p < A.patches.size(); ++p) {
    const PatchChart ch = chartOf(A.patches[p]); const PatchCut cut = cutOnPatch(ch, eq);
    if (cut.onSurface) continue;
    const Cad cad = arrangeOnPatch({cut});
    for (size_t v = 0; v < cad.verts.size(); ++v) {
      if (cad.wallOf[v] < 0) continue;
      const CadVertex& cv = cad.verts[v];
      const bool onSide = cv.xw.cmp(Q(0)) == 0 || cv.xw.cmp(Q(1)) == 0 || cv.y.cmp(Q(0)) == 0 || cv.y.cmp(Q(1)) == 0;
      if (!onSide || signAt(cut.raw, cv.x, cv.y) != 0) continue;
      nforeign_detail::addUnique(out, PatchPoint{(int)p, cv.x, cv.y, vertexOnPatch(ch, cv)});
    }
  }
  return out;
}

// The points of the section of the solid's patches by the plane n.X = d at x = e1.X = x0, in the order of
// y = e2.X (e2 = n x e1). Exact; the y of a point is v.lin(0, e2), a number that can be enclosed as narrowly as wanted.
inline std::vector<PatchPoint> sectionAt(const NurbsSolid& A, const V3& n, const Q& d, const V3& e1, const Q& x0) {
  if (dot(n, e1).sign() != 0 || isZero(e1)) throw BoolError("input", "sectionAt: e1 must be a non-zero direction in the plane");
  std::vector<PatchPoint> pts = pointsOnTwoSurfaces(A, equationOf(n, d), equationOf(e1, x0)); const V3 e2 = cross(n, e1);
  std::sort(pts.begin(), pts.end(), [&](const PatchPoint& a, const PatchPoint& b) { return AlgReal::cmp(a.v.lin(Q(0), e2), b.v.lin(Q(0), e2)) < 0; });
  return pts;
}

}  // namespace geonel::exact
