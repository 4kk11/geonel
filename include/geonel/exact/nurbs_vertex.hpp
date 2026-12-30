// nurbs_vertex.hpp - points of NURBS patches as vertices of the kernel's solids (M5; docs/M5_NURBS.md, "a").
//
// A vertex of an arrangement on a patch has parameters (s, t) built on one root (bipoly.hpp, Pt2). Its three
// coordinates N_k(s, t) / D(s, t) are then numbers of the same field: exactly the form MVertex wants ("rational, or
// all built on one root"), so that every predicate on the vertex is the sign of one algebraic number.
#pragma once
#include "nurbs_chart.hpp"
#include "mixed.hpp"

namespace geonel::exact {

// the point of the patch at exact parameters (both rational, or both built on one root)
inline MVertex vertexOnPatch(const PatchChart& ch, const AlgReal& s, const AlgReal& t) {
  MVertex v; const AlgReal inv = algInverse(valueAt(ch.D, s, t));  // (one inverse in the field for the three coordinates; D > 0 on the patch)
  for (int k = 0; k < 3; ++k) { v.c[k] = AlgReal::times(valueAt(ch.N[k], s, t), inv); v.p[k] = v.c[k].toDouble(); }
  return v;
}
// a vertex of the arrangement on a patch
inline MVertex vertexOnPatch(const PatchChart& ch, const CadVertex& cv) { return vertexOnPatch(ch, cv.x, cv.y); }
// a rational point (a corner, a pole, the end of a chord across a cap)
inline MVertex vertexAt(const V3& x) { MVertex v; for (int k = 0; k < 3; ++k) { v.c[k] = AlgReal(x[k]); v.p[k] = x[k].toDouble(); } return v; }
// exactly the same point?
inline bool samePoint(const MVertex& a, const MVertex& b) { for (int k = 0; k < 3; ++k) if (AlgReal::cmp(a.c[k], b.c[k]) != 0) return false; return true; }

}  // namespace geonel::exact
