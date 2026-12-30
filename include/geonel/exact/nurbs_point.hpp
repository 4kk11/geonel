// nurbs_point.hpp - is a rational point inside a NURBS solid? (M5; docs/M5_NURBS.md)
//
// The classification every Boolean needs for the pieces of the *other* solid. Decided exactly, with what the plane cuts
// already have: a rational line through the point (two rational planes through it), its crossings with the outline of
// the section by the first plane (crossingsAlongLine: each crossing is one vertex of one patch's arrangement, or a
// rational point on a cap), and for each crossing the sign of (its position along the line) - (the point's position) -
// one algebraic point in a rational polynomial, or two rationals. Along the line the solid is entered and left
// alternately, so the point is inside exactly when an odd number of crossings lie beyond it.
#pragma once
#include "nurbs_cut2.hpp"
#include <functional>

namespace geonel::exact {

struct PointClass {
  int where = -1;     // +1 inside, 0 on the boundary, -1 outside
  int crossings = 0;  // the crossings of the line that decided it
  int tries = 0;      // the lines tried (a line that touches the boundary, or runs through an edge, is given up)
};

namespace npoint_detail {
// Quadrature nodes (position in (0, 1), weight) for integrals over a slab of an arrangement, by the slab's x. At a
// wall an arc's height may behave like a root of the distance to the wall: a square root at an ordinary vertical
// tangent, a fourth root where the curve touches the wall to higher order (two cylinders did this to a test: a Gauss
// rule with the nodes pushed to the walls by a cosine was then only good to 1e-5). So x = P(u) with
// P(u) = u^4 (35 - 84 u + 70 u^2 - 20 u^3), P' = 140 u^3 (1 - u)^3: both kinds of root become smooth in u, and a
// composite Gauss rule in u does the rest. (A doubly exponential rule was tried and is worse here: its nodes come
// closer to the walls than the 2^-44 to which the positions are rounded.)
inline const std::vector<std::pair<double, double>>& wallNodes() {
  static const std::vector<std::pair<double, double>> g = [] {
    std::vector<std::pair<double, double>> r; const int parts = 8;
    for (int ci = 0; ci < parts; ++ci) for (auto [gu, wu] : nsolid_detail::gauss()) {
      const double u = (ci + gu) / parts; r.push_back({u * u * u * u * (35 + u * (-84 + u * (70 - 20 * u))), 140 * u * u * u * (1 - u) * (1 - u) * (1 - u) * wu / parts});
    }
    return r;
  }();
  return g;
}
// (The adaptive rule that replaced these fixed nodes - wallIntegrate, wallRational, slabNode - is in nurbs_quad.hpp.)
using nquad_detail::wallIntegrate; using nquad_detail::wallRational; using nquad_detail::slabNode;
// does the cut contain a side of the square or a line s = const inside it? (sLines may have no root in [0, 1]: the
// weight's factor of a rational patch is such a polynomial)
inline bool hasParameterLine(const PatchCut& c) {
  if (c.side[0] || c.side[1] || c.side[2] || c.side[3]) return true;
  if (c.sLines.deg() >= 1) for (const AlgReal& a : AlgReal::roots(c.sLines)) if (a.cmp(Q(0)) >= 0 && a.cmp(Q(1)) <= 0) return true;
  return false;
}
// the sign of (position of the crossing along dir) - r
inline int cmpCrossing(const NurbsSolid& A, const PlaneSplit& s2, const V3& dir, const LineCrossing& cr, const Q& r) {
  if (cr.rational) return cmp(cr.lam, r);
  const PatchChart ch = chartOf(A.patches[cr.patch]);
  const BiPoly G = scaled(ch.N[0], dir[0]) + scaled(ch.N[1], dir[1]) + scaled(ch.N[2], dir[2]) - scaled(ch.D, r);  // (dir.N - r D): D > 0
  const CadVertex& cv = s2.patches[cr.patch].cad.verts[cr.vert];
  return signAt(G, cv.x, cv.y);
}
// One attempt with the line of the planes n.X = n.p and m.X = m.p. False when the line cannot be used.
inline bool tryLine(const NurbsSolid& A, const V3& p, const V3& n, const V3& m, PointClass& R) {
  const Q d = dot(n, p), d2 = dot(m, p); const V3 dir = cross(n, m); const Q lp = dot(dir, p);
  std::vector<LineCrossing> xs; int beyond = 0; bool on = false;
  try {
    const PlaneSplit s2 = splitByPlane(A, n, d, {{m, d2}});
    // Is the point on a patch? Asked directly, not through the outline (a plane that only touches the solid at the
    // point leaves no outline there): a point of the patch on the line is a common zero of the two planes' equations
    // on the patch, hence a vertex of the patch's arrangement - and then its position along the line is compared.
    for (size_t i = 0; i < A.patches.size() && !on; ++i) {
      const PatchSplit& ps = s2.patches[i];
      if (ps.inPlane || ps.extraEq[0].isZero()) return false;  // the patch lies in one of the planes: another line
      const PatchChart ch = chartOf(A.patches[i]);
      const PatchCut cn = cutOnPatch(ch, equationOf(n, d)), cm = cutOnPatch(ch, equationOf(m, d2));
      auto straight = [](const PatchCut& c) { return hasParameterLine(c); };
      // both cuts contain parameter lines of the patch: where two such lines meet is not a vertex of the arrangement
      if (straight(cn) && straight(cm)) return false;
      const BiPoly K = scaled(ch.N[0], dir[0]) + scaled(ch.N[1], dir[1]) + scaled(ch.N[2], dir[2]) - scaled(ch.D, lp);
      for (const CadVertex& v : ps.cad.verts)
        if (signAt(cn.raw, v.x, v.y) == 0 && signAt(cm.raw, v.x, v.y) == 0 && signAt(K, v.x, v.y) == 0) { on = true; break; }
    }
    if (on) { R.where = 0; R.crossings = 0; return true; }
    if (!crossingsAlongLine(A, n, d, m, d2, s2, xs)) return false;
    for (const LineCrossing& x : xs) { const int s = cmpCrossing(A, s2, dir, x, lp); if (s == 0) on = true; else if (s > 0) ++beyond; }
  } catch (const ncut_detail::Unsupported&) { return false; } catch (const PatchArrangeError&) { return false; }
  R.crossings = (int)xs.size(); R.where = on ? 0 : (beyond % 2 ? 1 : -1);
  return true;
}
}  // namespace npoint_detail

// The loops of a rim: the curves on the boundary of a solid along which a cutting surface enters and leaves it, given
// as pieces of the arrangements on the patches (cads[p], with side[p][slab][gap] the side of each cell). A piece is rim
// when the cells on its two sides differ. The pieces are joined at their end points; the same point seen from two
// patches is one node: a point inside a patch is its own, a point on an edge shared by two patches is told by its
// place along the edge (both patches see the same number of points on it), a corner or a pole by its rational point.
// Nothing is compared across patches but counts and rational points. loops: the connected components; simple: every
// node has exactly two pieces (no crossing, no end).
struct RimLoops {
  int loops = 0, pieces = 0, nodes = 0; bool simple = true;
  std::vector<std::vector<int>> nodeOfVertex;  // per patch, per vertex of its arrangement: its node (-1: not on the rim)
  std::vector<int> loopOfNode;                 // per node: its loop, numbered 0 .. (loops on patches) - 1 (-1: not on the rim)
  std::vector<std::vector<int>> rimPieces;     // per patch: the pieces of its arrangement that are rim
  std::vector<int> loopOfLink;                 // per link (a piece of rim across a cap): its loop
  std::vector<std::array<int, 2>> linkNodes;   // per link: the nodes at its two ends
  int namedLoops = 0;                          // the loops that pass through nodes: 0 .. namedLoops - 1; the free loops (closed curves
                                               // inside a cap) follow, in the order they were counted: namedLoops + k
};
// What a cylinder or a sphere cuts on a cap that it crosses (kept for the faces of the surface's part: nurbs_faces.hpp).
// The ellipse (circle) about cp, the points where it crosses the cap's edges (in the order of their angle about cp), the rational
// directions from cp that were used to tell the arcs inside the cap from those outside (status 1: the ellipse's point
// in that direction is inside the cap; between two neighbouring directions lies at most one crossing: wedgeOf), and
// for every gap between two neighbouring crossings the loop of the rim that its arc belongs to (-1: the arc is outside
// the cap). Without crossings: the loop of the whole ellipse (or -1).
struct CapRim {
  int cap = -1; V3 cp;
  struct Crossing { int edge; AlgReal u; double angle; };  // edge: its number in the cap's list of edges; u: the parameter along that edge
  std::vector<Crossing> crossings;
  std::vector<V3> dirs; std::vector<double> dirAngles; std::vector<int> status, wedgeOf, gapFirst;
  std::vector<int> loopOfGap; int freeLoop = -1;
};
// A piece of rim that does not lie on a patch (an arc across a cap): it joins two points on patch edges, each given by
// its patch, the side of the patch, its place among the cut points on that side (counted upward along the side) and
// the number of cut points there.
struct RimLink { int patch[2], side[2], idx[2], count[2]; };
// links: such pieces; freeLoops: closed curves of rim that meet no patch edge (a circle inside a cap).
inline RimLoops rimLoops(const NurbsSolid& A, const std::vector<Cad>& cads, const std::vector<std::vector<std::vector<int>>>& side, const std::vector<RimLink>& links = {}, int freeLoops = 0) {
  using namespace ncut_detail; using nsolid_detail::sameCurve; using nsolid_detail::reversed; using nsolid_detail::isPoint;
  const int nP = (int)A.patches.size(), nE = 4 * nP; RimLoops R;
  std::vector<std::vector<H4>> nat(nE); std::vector<int> mate(nE, -1); std::vector<char> mateRev(nE, 0), pole(nE, 0);
  for (int e = 0; e < nE; ++e) { nat[e] = nativeSide(A.patches[e / 4], e % 4); pole[e] = isPoint(nat[e]); }
  for (int i = 0; i < nE; ++i) if (!pole[i]) for (int j = i + 1; j < nE; ++j) if (!pole[j] && mate[i] < 0 && mate[j] < 0) {
    const bool same = sameCurve(nat[i], nat[j]), rev = !same && sameCurve(nat[i], reversed(nat[j]));
    if (same || rev) { mate[i] = j; mate[j] = i; mateRev[i] = mateRev[j] = rev; }
  }
  // per patch and side: the vertices on it that are not corners, upward
  auto flags = [&](const Cad& cad, int v, bool on[4]) { on[0] = cad.verts[v].y.cmp(Q(0)) == 0; on[1] = cad.verts[v].xw.cmp(Q(1)) == 0; on[2] = cad.verts[v].y.cmp(Q(1)) == 0; on[3] = cad.verts[v].xw.cmp(Q(0)) == 0; };
  std::vector<std::vector<std::vector<int>>> sideVerts(nP, std::vector<std::vector<int>>(4));
  for (int p = 0; p < nP; ++p) {
    const Cad& cad = cads[p];
    for (int v = 0; v < (int)cad.verts.size(); ++v) {
      if (cad.wallOf[v] < 0) continue;
      bool on[4]; flags(cad, v, on); if ((on[1] || on[3]) && (on[0] || on[2])) continue;
      for (int k = 0; k < 4; ++k) if (on[k]) sideVerts[p][k].push_back(v);
    }
    for (int k = 0; k < 4; ++k) std::sort(sideVerts[p][k].begin(), sideVerts[p][k].end(), [&](int a, int b) { return (k % 2 == 0) ? AlgReal::cmp(cad.verts[a].xw, cad.verts[b].xw) < 0 : AlgReal::cmp(cad.verts[a].y, cad.verts[b].y) < 0; });
  }
  std::map<V3, int, V3Less> pointNode; std::map<std::pair<int, int>, int> edgeNode; int nodes = 0;
  auto nodeOfPoint = [&](const V3& x) { auto it = pointNode.find(x); if (it == pointNode.end()) it = pointNode.emplace(x, nodes++).first; return it->second; };
  auto nodeOnEdge = [&](int e, int idx, int count) {
    if (mate[e] >= 0) {
      const int m = mate[e];
      if ((int)sideVerts[m / 4][m % 4].size() != count) throw PatchArrangeError("two patches see different numbers of cut points on their common edge (internal error)");
      if (m < e) { e = m; if (mateRev[m]) idx = count - 1 - idx; }
    }
    auto it = edgeNode.find({e, idx}); if (it == edgeNode.end()) it = edgeNode.emplace(std::make_pair(e, idx), nodes++).first; return it->second;
  };
  std::vector<int> uf, deg;
  auto grow = [&]() { while ((int)uf.size() < nodes) { uf.push_back((int)uf.size()); deg.push_back(0); } };
  std::function<int(int)> find = [&](int x) { while (uf[x] != x) x = uf[x] = uf[uf[x]]; return x; };
  for (int p = 0; p < nP; ++p) {
    const Cad& cad = cads[p]; std::vector<int> node(cad.verts.size(), -1), rims;
    auto nodeOf = [&](int v) {
      if (node[v] >= 0) return node[v];
      bool on[4]; flags(cad, v, on); int at = -1, cnt = 0, poleSide = -1;
      for (int k = 0; k < 4; ++k) if (on[k]) { at = k; ++cnt; if (pole[4 * p + k]) poleSide = k; }
      if (poleSide >= 0) node[v] = nodeOfPoint(fromH(nat[4 * p + poleSide][0]));
      else if (cnt == 2) node[v] = nodeOfPoint(A.patches[p].eval(Q(on[1] ? 1 : 0), Q(on[2] ? 1 : 0)));
      else if (cnt == 1) { const auto& sv = sideVerts[p][at]; node[v] = nodeOnEdge(4 * p + at, (int)(std::find(sv.begin(), sv.end(), v) - sv.begin()), (int)sv.size()); }
      else node[v] = nodes++;
      grow(); return node[v];
    };
    for (int pc = 0; pc < (int)cad.pieces.size(); ++pc) {
      const CadPiece& c = cad.pieces[pc]; bool rim = false;
      if (c.curve < 0) { if (c.gapL >= 0 && c.gapR >= 0) rim = side[p][c.wall - 1][c.gapL] != side[p][c.wall][c.gapR]; }
      else if (c.curve != cad.bottom && c.curve != cad.top) {
        const CadSlab& sl = cad.slabs[c.s0]; const int k = (int)(std::find(sl.order.begin(), sl.order.end(), pc) - sl.order.begin());
        if (k >= (int)sl.order.size()) throw PatchArrangeError("an arc is missing in its first slab (internal error)");
        if (k >= 1 && k + 1 < (int)sl.order.size()) rim = side[p][c.s0][k - 1] != side[p][c.s0][k];
      }
      if (!rim) continue;
      const int a = nodeOf(c.vS), b = nodeOf(c.vE); ++R.pieces; ++deg[a]; ++deg[b]; uf[find(a)] = find(b); rims.push_back(pc);
    }
    R.nodeOfVertex.push_back(std::move(node)); R.rimPieces.push_back(std::move(rims));
  }
  std::vector<int> linkNode;
  for (const RimLink& l : links) {
    int n[2];
    for (int k = 0; k < 2; ++k) {
      if ((int)sideVerts[l.patch[k]][l.side[k]].size() != l.count[k]) throw PatchArrangeError("a cap and a patch see different numbers of cut points on their common edge (internal error)");
      n[k] = nodeOnEdge(4 * l.patch[k] + l.side[k], l.idx[k], l.count[k]); grow();
    }
    ++R.pieces; ++deg[n[0]]; ++deg[n[1]]; uf[find(n[0])] = find(n[1]); linkNode.push_back(n[0]); R.linkNodes.push_back({n[0], n[1]});
  }
  R.loops = freeLoops;
  R.loopOfNode.assign(uf.size(), -1); int named = 0;
  for (int i = 0; i < (int)uf.size(); ++i) if (deg[i] > 0) { ++R.nodes; if (deg[i] != 2) R.simple = false; if (find(i) == i) { ++R.loops; R.loopOfNode[i] = named++; } }
  for (int i = 0; i < (int)uf.size(); ++i) if (deg[i] > 0) R.loopOfNode[i] = R.loopOfNode[find(i)];
  R.namedLoops = named; for (int nd : linkNode) R.loopOfLink.push_back(R.loopOfNode[nd]);
  return R;
}

// Where the rational point p lies with respect to the solid. Throws ncut_detail::Unsupported when none of the lines
// tried can be used (for instance a point on an edge or at a corner of the solid: every line through it runs through
// a point where the outline of the section is not a simple curve).
inline PointClass classifyPoint(const NurbsSolid& A, const V3& p) {
  static const int N[][6] = {  // pairs of plane normals (n, m): skew ones first, so that edges and tangencies are unlikely
      {3, -7, 19, 11, 5, -2}, {1, 0, 0, 2, 9, 5}, {0, 1, 0, 7, 1, -4}, {0, 0, 1, 5, -3, 1}, {13, 4, -6, -2, 17, 3}, {1, 1, 1, 4, -1, 9}, {-5, 8, 2, 1, 3, -11}, {2, -1, 6, 9, 7, 1}};
  PointClass R;
  for (const auto& c : N) {
    ++R.tries;
    auto qi = [](int v) { return Q(BigInt((long long)v), BigInt(1LL)); };
    const V3 n = V3(qi(c[0]), qi(c[1]), qi(c[2])), m = V3(qi(c[3]), qi(c[4]), qi(c[5]));
    if (npoint_detail::tryLine(A, p, n, m, R)) return R;
  }
  throw ncut_detail::Unsupported("classifyPoint: no line through the point crosses the boundary cleanly");
}

}  // namespace geonel::exact
