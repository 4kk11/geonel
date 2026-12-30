// nurbs_section.hpp - the section of a NURBS solid by a plane as ordered, directed loops (M5; docs/M5_NURBS.md:
// what a planar face of a B-rep needs - its rim as rings of edges between exact vertices).
//
// splitByPlane finds the pieces of the outline and joins them at numbered points. Here each loop is walked once round,
// directed so that the section lies on the left seen from the side the normal n points to (outer rims run
// counter-clockwise, holes clockwise), and every point is given its exact coordinates.
// The direction is decided exactly, piece by piece, from the arrangement: along an arc of the cut on a patch, taken in
// the direction of growing s, the section lies on the left exactly when (the side of the plane of the cell above the
// arc) x (the patch's orientation) is positive - the sign of (n x T).N works out to -F_t |F_t X_s - F_s X_t|^2 / F_t^2.
// Pieces of patch sides lying in the plane go by the same rule with the one cell the patch has beside them. All such
// pieces of a loop must agree with the walk (checked); chords across caps follow it.
#pragma once
#include "nurbs_vertex.hpp"
#include "nurbs_cut2.hpp"

namespace geonel::exact {

struct SectionEdge {
  int kind = 0, owner = -1, piece = -1;  // as OutlinePiece: 0 an arc on patch `owner` (piece of its arrangement), 1 a piece of a line s = const,
                                         // 2 a piece of a patch side in the plane, 3 a chord across cap `owner`
  int from = -1, to = -1;                // its end points (indices into SectionRings::points), in the direction of the ring
  bool reversed = false;                 // kinds 0, 1, 2: the ring runs against the piece's own direction (growing s; for pieces of lines s = const, growing t)
};
struct SectionRings {
  std::vector<MVertex> points;                  // the points of the outline, exactly
  std::vector<std::vector<SectionEdge>> rings;  // each closed: rings[i][k].to == rings[i][k + 1].from, the last back to the first
  std::vector<int> loopOf;                      // per ring: its number among the loops of splitByPlane's outline
  PlaneSplit split;                             // the split they were read from (arrangements, sides)
};

// Throws ncut_detail::Unsupported when the outline is not made of simple closed curves, a face of the solid lies in
// the plane, or a loop consists of chords across caps alone.
inline SectionRings sectionRings(const NurbsSolid& A, const V3& n, const Q& d) {
  using namespace ncut_detail;
  SectionRings R; R.split = splitByPlane(A, n, d); const PlaneSplit& sp = R.split;
  if (!sp.sectionSimple) throw Unsupported("sectionRings: the outline is not made of simple closed curves");
  for (const PatchSplit& ps : sp.patches) if (ps.inPlane) throw Unsupported("sectionRings: a face of the solid lies in the plane");
  // the points
  std::map<int, int> pointOfNode; std::vector<PatchChart> charts; for (const BezierPatch& p : A.patches) charts.push_back(chartOf(p));
  auto pointOf = [&](int node) {
    auto it = pointOfNode.find(node); if (it != pointOfNode.end()) return it->second;
    const auto at = sp.pointAt.find(node); if (at == sp.pointAt.end()) throw Unsupported("sectionRings: a point of the outline was not found on a patch");
    R.points.push_back(vertexOnPatch(charts[at->second.first], sp.patches[at->second.first].cad.verts[at->second.second]));
    return pointOfNode[node] = (int)R.points.size() - 1;
  };
  // the direction of an arc (kinds 0, 1) with the section on its left: +1 along the piece, -1 against it
  auto direction = [&](const OutlinePiece& o) {
    const PatchSplit& ps = sp.patches[o.owner]; const Cad& cad = ps.cad; const CadPiece& c = cad.pieces[o.piece];
    const int fl = (size_t)o.owner < A.flip.size() && A.flip[o.owner] ? -1 : 1;
    if (o.kind == 0) {
      const CadSlab& sl = cad.slabs[c.s0]; const int k = (int)(std::find(sl.order.begin(), sl.order.end(), o.piece) - sl.order.begin());
      if (k < 1 || k + 1 >= (int)sl.order.size()) throw PatchArrangeError("an arc of the outline is not inside its slab (internal error)");
      return ps.side[c.s0][k] * fl > 0 ? 1 : -1;  // the cell above: on the plane's positive side <=> F_t > 0
    }
    if (o.kind == 1) {
      if (c.gapR < 0) throw PatchArrangeError("a line of the outline has no cell on its right (internal error)");
      return ps.side[c.wall][c.gapR] * fl < 0 ? 1 : -1;   // the cell on the right: F_s
    }
    // a piece of a side of the patch that lies in the plane: the same two rules, with the one cell the patch has there
    if (c.curve == cad.bottom) return ps.side[c.s0].front() * fl > 0 ? 1 : -1;     // t = 0: the cell above
    if (c.curve == cad.top) return ps.side[c.s0].back() * fl < 0 ? 1 : -1;         // t = 1: the cell below (F_t has the opposite sign)
    if (c.curve >= 0) throw PatchArrangeError("a piece of a patch side is on a curve inside the patch (internal error)");
    if (c.gapR >= 0) return ps.side[c.wall][c.gapR] * fl < 0 ? 1 : -1;             // s = 0: the cell on the right
    if (c.gapL >= 0) return ps.side[c.wall - 1][c.gapL] * fl > 0 ? 1 : -1;         // s = 1: the cell on the left
    throw PatchArrangeError("a piece of a patch side has no cell beside it (internal error)");
  };
  // the pieces round each point, and the walk
  std::map<int, std::vector<int>> at; for (size_t i = 0; i < sp.outline.size(); ++i) { at[sp.outline[i].a].push_back((int)i); at[sp.outline[i].b].push_back((int)i); }
  std::vector<char> used(sp.outline.size(), 0);
  for (size_t start = 0; start < sp.outline.size(); ++start) {
    if (used[start]) continue;
    // collect the loop in walking order from `start`, leaving through its point b
    std::vector<int> order; std::vector<int> fromNode; int cur = (int)start, node = sp.outline[start].a;
    while (!used[cur]) {
      used[cur] = 1; order.push_back(cur); fromNode.push_back(node);
      node = sp.outline[cur].a == node ? sp.outline[cur].b : sp.outline[cur].a;
      const std::vector<int>& pcs = at[node]; if (pcs.size() != 2) throw PatchArrangeError("a point of a simple outline has not two pieces (internal error)");
      cur = pcs[0] == cur ? pcs[1] : pcs[0];
    }
    if (cur != (int)start) throw PatchArrangeError("a loop of the outline does not close (internal error)");
    // does the walk agree with the arcs' own directions?
    int sense = 0; std::vector<SectionEdge> ring;
    for (size_t i = 0; i < order.size(); ++i) {
      const OutlinePiece& o = sp.outline[order[i]]; const int toNode = o.a == fromNode[i] ? o.b : o.a;
      SectionEdge e; e.kind = o.kind; e.owner = o.owner; e.piece = o.piece; e.from = pointOf(fromNode[i]); e.to = pointOf(toNode);
      if (o.kind != 3) {
        // the piece's own direction: from its vertex vS to vE; which of the two is the walk's `from`?
        const Cad& cad = sp.patches[o.owner].cad; const CadPiece& c = cad.pieces[o.piece];
        const MVertex vs = vertexOnPatch(charts[o.owner], cad.verts[c.vS]);
        const bool along = samePoint(vs, R.points[e.from]);
        if (!along && !samePoint(vertexOnPatch(charts[o.owner], cad.verts[c.vE]), R.points[e.from])) throw PatchArrangeError("an arc of the outline does not start at its point (internal error)");
        e.reversed = !along; const int want = direction(o) * (along ? 1 : -1);  // +1: the walk has the section on its left here
        if (sense == 0) sense = want; else if (sense != want) throw PatchArrangeError("the arcs of a loop of the outline disagree about its direction (internal error)");
      }
      ring.push_back(e);
    }
    if (sense == 0) throw Unsupported("sectionRings: a loop of the outline consists of chords alone");
    if (sense < 0) { std::reverse(ring.begin(), ring.end()); for (SectionEdge& e : ring) { std::swap(e.from, e.to); if (e.kind != 3) e.reversed = !e.reversed; } }
    R.rings.push_back(std::move(ring)); R.loopOf.push_back(sp.outline[start].loop);
  }
  return R;
}

}  // namespace geonel::exact
