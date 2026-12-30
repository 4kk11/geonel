// nurbs_cut2.hpp — a NURBS solid cut by two planes at once: the four parts (below/above the first plane, below/above
// the second), every cell of the boundary classified exactly, and the four volumes.
//
// Fifth piece of M5 (docs/M5_NURBS.md): the step from "solid x half-space" to "solid x wedge" (two half-spaces), on the
// way to cutting with a box. Each patch gets one arrangement with both cut curves; a cell's part is the pair of signs of
// the two plane equations in a rational point of the cell.
// The volumes (doubles, for checking): with X0 on the line where the planes meet, the flux of X - X0 through both
// sections is zero, so each part's volume comes from its pieces of the solid's own boundary alone.
//
// Not here: the sections and their outlines for two planes (nurbs_cut.hpp has them for one), more than two planes.
#pragma once
#include "nurbs_cut.hpp"

namespace geonel::exact {

struct WedgeSplit {
  // part k: bit 0 set = above the first plane (n1.X > d1), bit 1 set = above the second
  double volume[4] = {0, 0, 0, 0};
  int cells[4] = {0, 0, 0, 0};  // cells of the patch arrangements in each part
  bool parallel = false;        // the planes are parallel (then one of the four parts is empty by position)
  // for wedgeClosure: the vector area of each part's piece of the solid's own boundary (patch cells and caps), and
  // whether a patch or a cap lies in one of the planes (those are left out here)
  double vecArea[4][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
  bool faceInPlane = false;
};

// Throws BoolError("input") for a zero normal or two equal planes; ncut_detail::Unsupported where a cap is crossed by
// both planes along parallel lines; PatchArrangeError where an arrangement cannot be built.
inline WedgeSplit splitByTwoPlanes(const NurbsSolid& A, const V3& n1, const Q& d1, const V3& n2, const Q& d2) {
  using namespace ncut_detail;
  if (isZero(n1) || isZero(n2)) throw BoolError("input", "splitByTwoPlanes: a normal is zero");
  WedgeSplit R; const V3 dir = cross(n1, n2);
  if (isZero(dir)) {
    // Parallel planes: the parts are slabs, and their volumes follow from two single cuts.
    R.parallel = true;
    const Q c = dot(n1, n2) / dot(n1, n1);  // n2 = c n1
    if (d2 == c * d1) throw BoolError("input", "splitByTwoPlanes: the two planes are the same");
    const PlaneSplit a = splitByPlane(A, n1, d1), b = splitByPlane(A, n2, d2);
    // along n1: plane 1 at height d1, plane 2 at height d2 / c (both divided by n1.n1)
    const bool sameWay = c.sign() > 0, secondHigher = (d2 / c) > d1;
    const double b1 = a.volumeBelow, a1 = a.volumeAbove, b2 = sameWay ? b.volumeBelow : b.volumeAbove, a2 = sameWay ? b.volumeAbove : b.volumeBelow;  // below / above in the direction of n1
    double v[4];  // indexed by (above 1, above 2 in the direction of n1)
    if (secondHigher) { v[0] = b1; v[1] = b2 - b1; v[2] = 0; v[3] = a2; }  // 1 is the lower plane: "above 1, below 2" is the slab, "below 1, above 2" is empty
    else { v[0] = b2; v[1] = 0; v[2] = b1 - b2; v[3] = a1; }
    // v index: bit0 = above 1, bit1 = above 2 (direction n1); "v[1]" = above 1 and below 2
    for (int k = 0; k < 4; ++k) { const int bit0 = k & 1, bit1n1 = (k >> 1) & 1, bit1 = sameWay ? bit1n1 : 1 - bit1n1; R.volume[bit0 | (bit1 << 1)] = v[bit0 | (bit1n1 << 1)]; }
    return R;
  }
  // a point on both planes: X0 = a n1 + b n2
  const Q n11 = dot(n1, n1), n22 = dot(n2, n2), n12 = dot(n1, n2), det = n11 * n22 - n12 * n12;
  const V3 x0q = n1 * ((d1 * n22 - d2 * n12) / det) + n2 * ((d2 * n11 - d1 * n12) / det); const D3 X0 = toD(x0q);
  const SurfaceEq eq1 = equationOf(n1, d1), eq2 = equationOf(n2, d2);
  double flux[4] = {0, 0, 0, 0};
  auto signs = [&](const H4& h) {
    const int s1 = (n1[0] * h[0] + n1[1] * h[1] + n1[2] * h[2] - d1 * h[3]).sign(), s2 = (n2[0] * h[0] + n2[1] * h[1] + n2[2] * h[2] - d2 * h[3]).sign();
    return std::make_pair(s1, s2);
  };
  // ---- patches
  for (size_t pi = 0; pi < A.patches.size(); ++pi) {
    const BezierPatch& p = A.patches[pi]; const PatchChart ch = chartOf(p);
    const PatchCut c1 = cutOnPatch(ch, eq1), c2 = cutOnPatch(ch, eq2);
    if (c1.onSurface || c2.onSurface) {
      // A patch in one of the planes adds nothing to any volume (X - X0 lies in that plane); it is not classified here.
      R.faceInPlane = true; continue;
    }
    const Cad cad = arrangeOnPatch({c1, c2});
    const PatchD pd(p); const double sign = pi < A.flip.size() && A.flip[pi] ? -1 : 1;
    const int W = (int)cad.walls.size();
    for (int s = 0; s + 1 < W; ++s) {
      const CadSlab& sl = cad.slabs[s]; std::vector<int> part;
      for (size_t g = 0; g + 1 < sl.order.size(); ++g) {
        const auto [s1, s2] = signs(p.evalH(sl.xs, sl.gapY(g)));
        if (s1 == 0 || s2 == 0) throw PatchArrangeError("a cell's sample point lies in a plane (internal error)");
        part.push_back((s1 > 0 ? 1 : 0) | (s2 > 0 ? 2 : 0)); ++R.cells[part.back()];
      }
      const double a = cad.walls[s].toDouble(), b = cad.walls[s + 1].toDouble();
      const Q wallA = nquad_detail::wallRational(cad.walls[s]), wallB = nquad_detail::wallRational(cad.walls[s + 1]); double left = 0;
      const std::vector<double> got = nquad_detail::wallIntegrate(16, [&](double gu, double gc, std::vector<double>& out) {
        const Q xq = nquad_detail::slabNode(wallA, wallB, gu, gc);
        if (cad.walls[s].cmp(xq) >= 0 || cad.walls[s + 1].cmp(xq) <= 0) return;
        const std::vector<double> ys = arcHeights(cad, sl, xq);
        for (size_t g = 0; g + 1 < ys.size(); ++g) {
          const double y0 = ys[g], y1 = ys[g + 1]; double f = 0; D3 va{0, 0, 0};
          for (int cj = 0; cj < 3; ++cj) for (auto [gt, wt] : gauss()) { D3 X, Xs, Xt; pd.at(xq.toDouble(), y0 + (y1 - y0) * (cj + gt) / 3, X, Xs, Xt); const D3 c = crossD(Xs, Xt); f += dotD(X - X0, c) * wt / 3; va = va + c * (wt / 3); }
          const double wv = sign * (y1 - y0) * (b - a); const int pt = part[g];
          out[pt] += f * wv; out[4 + 3 * pt] += va.x * wv; out[5 + 3 * pt] += va.y * wv; out[6 + 3 * pt] += va.z * wv;
        }
      }, &left);
      if (left > 1e-6) throw Unsupported("splitByTwoPlanes: the volume did not converge on a patch (a cut that turns too sharply)");
      for (int pt = 0; pt < 4; ++pt) { flux[pt] += got[pt]; for (int j = 0; j < 3; ++j) R.vecArea[pt][j] += got[4 + 3 * pt + j]; }
    }
  }
  // ---- caps: the rim is split where either plane crosses it. With P0 on the cap's plane and on both lines in which
  // the planes cross it, no chord adds to the integral of (X - P0) x dX.
  const std::vector<nsolid_detail::Edge> es = nsolid_detail::edgesOf(A);
  for (const NurbsSolid::Cap& c : A.caps) {
    struct Stretch { std::vector<H4> cv; double a, b; int s1, s2; };
    std::vector<Stretch> rim; bool seen1[2] = {false, false}, seen2[2] = {false, false};
    for (auto [pi, k] : c.edges) {
      const std::vector<H4> cv = nsolid_detail::reversed(es[4 * pi + k].c);
      const Poly g1 = planeAlong(cv, n1, d1), g2 = planeAlong(cv, n2, d2);
      std::vector<AlgReal> cuts{AlgReal(Q(0))};
      for (const Poly* g : {&g1, &g2}) if (g->deg() >= 1) for (const AlgReal& r : AlgReal::roots(*g)) if (r.cmp(Q(0)) > 0 && r.cmp(Q(1)) < 0) cuts.push_back(r);
      cuts.push_back(AlgReal(Q(1)));
      std::sort(cuts.begin(), cuts.end(), [](const AlgReal& x, const AlgReal& y) { return AlgReal::cmp(x, y) < 0; });
      for (size_t i = 0; i + 1 < cuts.size(); ++i) {
        if (AlgReal::cmp(cuts[i], cuts[i + 1]) == 0) continue;  // both planes cross the rim in one point
        const Q m = AlgReal::between(cuts[i], cuts[i + 1]);
        const int s1 = g1.deg() < 0 ? 0 : g1.signAt(m), s2 = g2.deg() < 0 ? 0 : g2.signAt(m);
        rim.push_back({cv, cuts[i].toDouble(), cuts[i + 1].toDouble(), s1, s2});
        if (s1) seen1[s1 > 0] = true;
        if (s2) seen2[s2 > 0] = true;
      }
    }
    const bool in1 = !seen1[0] && !seen1[1], in2 = !seen2[0] && !seen2[1];  // the cap lies in that plane
    if (in1 || in2) { R.faceInPlane = true; continue; }                     // then it adds nothing to any volume
    const bool crossed1 = seen1[0] && seen1[1], crossed2 = seen2[0] && seen2[1];
    // P0: on the cap's plane, and on the line of every plane that crosses the cap
    const Q cc = dot(c.n, c.n); V3 p0 = c.n * (c.d / cc);
    auto onBoth = [&](const V3& m, const Q& e) { const Q cm = dot(c.n, m), mm = dot(m, m), dt = cc * mm - cm * cm; return c.n * ((c.d * mm - e * cm) / dt) + m * ((e * cc - c.d * cm) / dt); };
    if (crossed1 && crossed2) {
      const Q triple = dot(c.n, dir);
      if (triple.sign() == 0) throw Unsupported("both planes cross a cap along parallel lines");
      // the point of the three planes: X = (c.d (n1 x n2) + d1 (n2 x c.n) + d2 (c.n x n1)) / (c.n . (n1 x n2))
      p0 = (dir * c.d + cross(n2, c.n) * d1 + cross(c.n, n1) * d2) * (Q(1) / triple);
    } else if (crossed1) { if (isZero(cross(c.n, n1))) throw PatchArrangeError("a plane parallel to a cap crosses it (internal error)"); p0 = onBoth(n1, d1); }
    else if (crossed2) { if (isZero(cross(c.n, n2))) throw PatchArrangeError("a plane parallel to a cap crosses it (internal error)"); p0 = onBoth(n2, d2); }
    const D3 P0 = toD(p0); D3 area[4] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
    // a stretch of the rim that lies in a plane takes the side the cap has there: the cap is on one side of a plane that
    // does not cross it, and where the plane crosses the cap (X - P0) x dX vanishes along the stretch anyway
    const int whole1 = crossed1 ? 0 : (seen1[1] ? 1 : -1), whole2 = crossed2 ? 0 : (seen2[1] ? 1 : -1);
    for (const Stretch& st : rim) {
      const int s1 = st.s1 ? st.s1 : whole1, s2 = st.s2 ? st.s2 : whole2;
      if (s1 == 0 || s2 == 0) continue;
      const int part = (s1 > 0 ? 1 : 0) | (s2 > 0 ? 2 : 0);
      for (int ci = 0; ci < 4; ++ci) for (auto [gs, ws] : gauss()) { D3 X, dX; nsolid_detail::curveAt(st.cv, st.a + (st.b - st.a) * (ci + gs) / 4, X, dX); area[part] = area[part] + crossD(X - P0, dX) * (0.5 * ws * (st.b - st.a) / 4); }
    }
    for (int k = 0; k < 4; ++k) { flux[k] += dotD(P0 - X0, area[k]); R.vecArea[k][0] += area[k].x; R.vecArea[k][1] += area[k].y; R.vecArea[k][2] += area[k].z; }
  }
  for (int k = 0; k < 4; ++k) R.volume[k] = flux[k] / 3;
  return R;
}

// ---------------------------------------------------------------- which loops of a section are outer rims, which are holes

struct SectionTopology {
  int outer = 0, holes = 0;        // loops of the outline that bound the section from outside / are holes in it
  long long chiSection = 0;             // the Euler characteristic of the section: outer - holes
  long long chiBelow = 0, chiAbove = 0; // of the whole boundary of the part below / above (its piece of the solid's boundary plus the section)
  std::vector<char> isHole;        // per loop of the outline (numbered as in PlaneSplit::outline)
  // The faces of the section: each is bounded by one outer rim and the holes inside it. faceOfLoop: per loop, the face
  // it bounds (0 .. faces - 1); holesOfFace: per face, how many holes it has.
  int faces = 0; std::vector<int> faceOfLoop, holesOfFace;
  // The cut solids themselves: the number of separate pieces (shells of the boundary) below / above the plane, and the
  // sum of their genera (0: like balls, 1: one handle, ...). A piece of the solid's boundary and the faces of the
  // section it rims form one shell.
  int shellsBelow = 0, shellsAbove = 0; long long genusBelow = 0, genusAbove = 0;
  int lines = 0;                   // how many lines through the section were needed
};

// One crossing of a line in the cutting plane with the outline of the section. loop: the outline's loop it lies on
// (numbered as in the PlaneSplit it was found in); est: its position dir.X along the line in doubles (dir = n x m);
// exact: a rational position (a chord across a cap), or the vertex of a patch's arrangement.
struct LineCrossing { int loop; double est; bool rational; Q lam; int patch, vert; };

// The crossings of the line (plane n.X = d) and (plane m.X = d2) with the outline of the section of A by the first
// plane, in order along the line; s2 must be splitByPlane(A, n, d, {{m, d2}}). Returns false when the line cannot be
// used: it touches the outline somewhere, passes through a point where the outline is not a simple curve, or two
// crossings are too close for the doubles that propose the separating rationals. What is decided is exact (see
// sectionTopology).
inline bool crossingsAlongLine(const NurbsSolid& A, const V3& n, const Q& d, const V3& m, const Q& d2, const PlaneSplit& s2, std::vector<LineCrossing>& xs) {
  using namespace ncut_detail;
  // ---- the crossings of L with the outline
  xs.clear(); bool bad = false; const V3 dir = cross(n, m);
  std::vector<PatchD> pds; for (const BezierPatch& p : A.patches) pds.emplace_back(p);
  auto where = [&](int node) { const auto [p, v] = s2.pointAt.at(node); const CadVertex& cv = s2.patches[p].cad.verts[v]; D3 X, Xs, Xt; pds[p].at(cv.x.toDouble(), cv.y.toDouble(), X, Xs, Xt); return X; };
  std::map<int, std::vector<const OutlinePiece*>> at; for (const OutlinePiece& o : s2.outline) { at[o.a].push_back(&o); at[o.b].push_back(&o); }
  auto nodeSign = [&](int node) { const auto [p, v] = s2.pointAt.at(node); const PatchSplit& ps = s2.patches[p]; return ps.extraEq[0].isZero() ? 0 : signAt(ps.extraEq[0], ps.cad.verts[v].x, ps.cad.verts[v].y); };
  // the side of the second plane on which an outline piece runs (it does not cross it: it would have been cut there)
  auto pieceSign = [&](const OutlinePiece& o, int from) {
    if (o.kind == 3) return nodeSign(o.a == from ? o.b : o.a);  // a straight chord: the side of its other end
    const PatchSplit& ps = s2.patches[o.owner]; const Cad& cad = ps.cad; const CadPiece& pc = cad.pieces[o.piece];
    if (pc.curve >= 0) { const Pt2 q2 = cad.pointOn(o.piece); return signAt(ps.extraEq[0], q2.x, q2.y); }
    return signAt(ps.extraEq[0], cad.walls[pc.wall], AlgReal(AlgReal::between(cad.verts[pc.vS].y, cad.verts[pc.vE].y)));
  };
  for (const auto& [node, pcs] : at) {
    if (!s2.pointExtra.count(node)) continue;
    if (pcs.size() != 2) { bad = true; break; }
    const int s0 = pieceSign(*pcs[0], node), s1 = pieceSign(*pcs[1], node);
    if (s0 == 0 || s1 == 0) { bad = true; break; }
    if (s0 == s1) { bad = true; break; }  // the line touches the outline there: take another line
    const auto [p, v] = s2.pointAt.at(node);
    xs.push_back({pcs[0]->loop, dotD(toD(dir), where(node)), false, Q(0), p, v});
  }
  if (bad) return false;
  // chords crossed in their interior: the point is where the three planes meet
  for (const OutlinePiece& o : s2.outline) {
    if (o.kind != 3 || s2.pointExtra.count(o.a) || s2.pointExtra.count(o.b)) continue;
    const int sa = nodeSign(o.a), sb = nodeSign(o.b);
    if (sa == 0 || sb == 0) { bad = true; break; }
    if (sa == sb) continue;
    const NurbsSolid::Cap& cap = A.caps[o.owner]; const Q triple = dot(cap.n, dir);
    if (triple.sign() == 0) { bad = true; break; }
    const V3 X = (dir * cap.d + cross(m, cap.n) * d + cross(cap.n, n) * d2) * (Q(1) / triple);
    const Q lam = dot(dir, X);
    xs.push_back({o.loop, lam.toDouble(), true, lam, -1, -1});
  }
  if (bad || xs.size() % 2) return false;
  // ---- their order along L (by dir.X), verified exactly: a rational strictly between each two neighbours
  std::sort(xs.begin(), xs.end(), [](const LineCrossing& a, const LineCrossing& b) { return a.est < b.est; });
  std::map<int, PatchChart> charts;
  auto cmpToRational = [&](const LineCrossing& cr, const Q& r) {  // the sign of (position of the crossing) - r
    if (cr.rational) return cmp(cr.lam, r);
    auto it = charts.find(cr.patch); if (it == charts.end()) it = charts.emplace(cr.patch, chartOf(A.patches[cr.patch])).first;
    const PatchChart& ch = it->second;
    const BiPoly G = scaled(ch.N[0], dir[0]) + scaled(ch.N[1], dir[1]) + scaled(ch.N[2], dir[2]) - scaled(ch.D, r);  // (dir.N - r D): D > 0
    const CadVertex& cv = s2.patches[cr.patch].cad.verts[cr.vert];
    return signAt(G, cv.x, cv.y);
  };
  for (size_t i = 0; i + 1 < xs.size() && !bad; ++i) {
    if (!(xs[i + 1].est - xs[i].est > 1e-9)) { bad = true; break; }
    const Q r = nearQ(0.5 * (xs[i].est + xs[i + 1].est));
    if (cmpToRational(xs[i], r) >= 0 || cmpToRational(xs[i + 1], r) <= 0) bad = true;
  }
  return !bad;
}

// Decides, exactly, for every loop of the section's outline whether the section lies inside it (an outer rim) or
// outside it (a hole). A line L in the cutting plane - the plane's intersection with a second, rational plane - is run
// through the section; its crossings with the outline are put in order along L, and along L the section is entered at
// the 1st, 3rd, ... crossing and left at the 2nd, 4th, ... . A loop whose first crossing is an entry is an outer rim.
//
// What is exact: the crossings (points where the second plane's cut curve meets an outline piece: vertices of the
// arrangement with both curves), that each is a real crossing and not a touching (the two outline pieces at the point
// lie on opposite sides of the second plane), and their order along L. The order needs no comparison of two algebraic
// numbers: the position of a crossing is N/D with D > 0 (weights are positive), so "left of the rational r" is the
// sign of one polynomial at the point; a rational between two neighbours separates them.
// Doubles only choose where to put the lines (through the middle of a loop's points) and which rationals to try;
// the loops of two runs are matched through points that are exactly equal.
// Throws ncut_detail::Unsupported for an outline that is not made of simple loops, or when no suitable line is found.
inline SectionTopology sectionTopology(const NurbsSolid& A, const V3& n, const Q& d) {
  using namespace ncut_detail;
  const PlaneSplit sp = splitByPlane(A, n, d);
  SectionTopology T; T.isHole.assign(sp.sectionLoops, 0);
  if (!sp.sectionSimple) throw Unsupported("the outline is not made of simple closed curves");
  std::vector<int> state(sp.sectionLoops, -1);  // -1 unknown, 0 outer, 1 hole
  // loops that bound the same face: along a line, the section is crossed from an entry to the next exit inside one face
  std::vector<int> fu(sp.sectionLoops); std::iota(fu.begin(), fu.end(), 0);
  auto ffind = [&](int x) { while (fu[x] != x) x = fu[x] = fu[fu[x]]; return x; };
  // where the points of each loop are (doubles): to aim the lines
  std::vector<PatchD> pds; for (const BezierPatch& p : A.patches) pds.emplace_back(p);
  auto where = [&](const PlaneSplit& s, int node) { const auto [p, v] = s.pointAt.at(node); const CadVertex& cv = s.patches[p].cad.verts[v]; D3 X, Xs, Xt; pds[p].at(cv.x.toDouble(), cv.y.toDouble(), X, Xs, Xt); return X; };
  std::vector<D3> centre(sp.sectionLoops, D3{0, 0, 0}); std::vector<int> cnt(sp.sectionLoops, 0);
  for (const OutlinePiece& o : sp.outline) for (int nd : {o.a, o.b}) { centre[o.loop] = centre[o.loop] + where(sp, nd); ++cnt[o.loop]; }
  // the outline's points with their loops, to recognise the loops in the runs with a second plane: a point is kept as
  // (patch, the vertex of that patch's arrangement) - the first patch that has it, which is the same patch in every run
  struct SpPoint { int patch; const CadVertex* v; int loop; };
  std::vector<SpPoint> spPoints;
  for (const OutlinePiece& o : sp.outline) for (int nd : {o.a, o.b}) { const auto [p, v] = sp.pointAt.at(nd); spPoints.push_back({p, &sp.patches[p].cad.verts[v], o.loop}); }
  const Q nn = dot(n, n);
  const V3 trials[] = {V3(Q(1), Q(0), Q(0)), V3(Q(0), Q(1), Q(0)), V3(Q(0), Q(0), Q(1)), V3(Q(1), Q(1), Q(0)), V3(Q(1), Q(0), Q(1)), V3(Q(0), Q(1), Q(1)), V3(Q(1), Q(2), Q(3)), V3(Q(3), Q(-1), Q(2))};
  for (int target = 0; target < sp.sectionLoops; ++target) {
    if (state[target] >= 0) continue;
    bool done = false;
    for (const V3& m : trials) {
      if (isZero(cross(m, n))) continue;
      // a rational point of the cutting plane near the middle of the loop's points, and the second plane through it
      const D3 c = centre[target] * (1.0 / cnt[target]);
      V3 cq(nearQ(std::round(c.x * 4096) / 4096), nearQ(std::round(c.y * 4096) / 4096), nearQ(std::round(c.z * 4096) / 4096));
      cq = cq - n * ((dot(n, cq) - d) / nn);
      const Q d2 = dot(m, cq); const V3 dir = cross(n, m);
      PlaneSplit s2;
      try { s2 = splitByPlane(A, n, d, {{m, d2}}); } catch (const PatchArrangeError&) { continue; }
      if (s2.sectionLoops != sp.sectionLoops || !s2.sectionSimple) continue;
      // the loops of s2 are the loops of sp, possibly numbered differently: match them by a point they share
      std::vector<int> toSp(s2.sectionLoops, -1);
      { // every point of the outline without an extra plane through it is a point of the first run too (exactly the same point):
        // a loop here is the loop there that has those points (all of them must agree)
        bool ok = true;
        for (const OutlinePiece& o : s2.outline) for (int nd : {o.a, o.b}) {
          if (s2.pointExtra.count(nd)) continue;
          // the same point: on the same patch, with exactly the same parameters (doubles only skip the hopeless candidates)
          const auto [p2, v2] = s2.pointAt.at(nd); const CadVertex& w = s2.patches[p2].cad.verts[v2]; const double wx = w.x.toDouble(), wy = w.y.toDouble(); int found = -1;
          for (const SpPoint& q : spPoints) {
            if (q.patch != p2 || std::fabs(q.v->x.toDouble() - wx) > 1e-6 || std::fabs(q.v->y.toDouble() - wy) > 1e-6) continue;
            if (AlgReal::cmp(q.v->xw, w.xw) == 0 && AlgReal::cmp(q.v->y, w.y) == 0) { found = q.loop; break; }
          }
          if (found < 0 || (toSp[o.loop] >= 0 && toSp[o.loop] != found)) { ok = false; break; }
          toSp[o.loop] = found;
        }
        std::vector<int> seen(sp.sectionLoops, 0); for (int l2 = 0; l2 < s2.sectionLoops && ok; ++l2) if (toSp[l2] < 0 || seen[toSp[l2]]++) ok = false;
        if (!ok) continue; }
      std::vector<LineCrossing> xs;
      if (!crossingsAlongLine(A, n, d, m, d2, s2, xs) || xs.empty()) continue;
      for (LineCrossing& x : xs) x.loop = toSp[x.loop];
      // ---- entries and exits: the first crossing of each loop decides
      std::vector<char> met(sp.sectionLoops, 0); bool consistent = true;
      for (size_t i = 0; i < xs.size(); ++i) {
        const int l = xs[i].loop; if (met[l]) continue; met[l] = 1;
        const int st = i % 2 ? 1 : 0;  // entering the section at an even position: an outer rim
        if (state[l] >= 0 && state[l] != st) consistent = false;
        state[l] = st;
      }
      if (!consistent) throw PatchArrangeError("two lines disagree about a loop of the section (internal error)");
      for (size_t i = 0; i + 1 < xs.size(); i += 2) fu[ffind(xs[i].loop)] = ffind(xs[i + 1].loop);
      ++T.lines;
      if (state[target] >= 0) { done = true; break; }
    }
    if (!done) throw Unsupported("no line was found that crosses a loop of the section cleanly");
  }
  for (int l = 0; l < sp.sectionLoops; ++l) { T.isHole[l] = (char)state[l]; (state[l] ? T.holes : T.outer)++; }
  // the faces: every hole was joined, along the line through it, to the loops round the same face, and so to its outer rim
  { std::map<int, int> num; T.faceOfLoop.assign(sp.sectionLoops, -1);
    for (int l = 0; l < sp.sectionLoops; ++l) if (!state[l]) { const int r = ffind(l); if (num.count(r)) throw PatchArrangeError("two outer rims round one face of the section (internal error)"); num[r] = T.faces++; }
    T.holesOfFace.assign(T.faces, 0);
    for (int l = 0; l < sp.sectionLoops; ++l) { const auto it = num.find(ffind(l)); if (it == num.end()) throw PatchArrangeError("a hole of the section without an outer rim (internal error)"); T.faceOfLoop[l] = it->second; if (state[l]) ++T.holesOfFace[it->second]; } }
  T.chiSection = T.outer - T.holes; T.chiBelow = sp.chiBelow + T.chiSection; T.chiAbove = sp.chiAbove + T.chiSection;
  // shells: the pieces of the boundary on that side, joined where they rim the same face of the section
  for (int sd = 0; sd < 2; ++sd) {
    const int parts = sd ? sp.partsAbove : sp.partsBelow; std::vector<int> su(parts); std::iota(su.begin(), su.end(), 0);
    auto sfind = [&](int x) { while (su[x] != x) x = su[x] = su[su[x]]; return x; };
    std::vector<int> partOfFace(T.faces, -1);
    for (const OutlinePiece& o : sp.outline) { const int f = T.faceOfLoop[o.loop], pt = sd ? o.partAbove : o.partBelow; if (partOfFace[f] < 0) partOfFace[f] = pt; else su[sfind(partOfFace[f])] = sfind(pt); }
    int shells = 0; for (int i = 0; i < parts; ++i) shells += sfind(i) == i;
    const long long chi = sd ? T.chiAbove : T.chiBelow; if (chi % 2) throw PatchArrangeError("an odd Euler characteristic for a closed surface (internal error)");
    (sd ? T.shellsAbove : T.shellsBelow) = shells; (sd ? T.genusAbove : T.genusBelow) = shells - chi / 2;
  }
  return T;
}

// The chords in which a second plane crosses the section of A by the plane n.X = d: the stretches of the line of the
// two planes that lie inside the solid. (This is how a planar face is cut by a plane: its rim is walked, the points
// where the side changes are put in order along the line, and they are joined in pairs.)
struct SectionChords {
  std::vector<std::pair<LineCrossing, LineCrossing>> chords;  // in order along the line; each from its entry to its exit
  double length = 0;                                          // their total length (doubles)
};
// Throws ncut_detail::Unsupported when the line touches the outline or the outline is not made of simple loops there.
inline SectionChords sectionChords(const NurbsSolid& A, const V3& n, const Q& d, const V3& m, const Q& d2) {
  if (isZero(cross(n, m))) throw BoolError("input", "sectionChords: the planes are parallel");
  const PlaneSplit s2 = splitByPlane(A, n, d, {{m, d2}});
  std::vector<LineCrossing> xs;
  if (!crossingsAlongLine(A, n, d, m, d2, s2, xs)) throw ncut_detail::Unsupported("the second plane does not cross the outline of the section cleanly");
  SectionChords R; const V3 dir = cross(n, m); const double dl = std::sqrt(dot(dir, dir).toDouble());
  for (size_t i = 0; i + 1 < xs.size(); i += 2) { R.chords.push_back({xs[i], xs[i + 1]}); R.length += (xs[i + 1].est - xs[i].est) / dl; }
  return R;
}

// How well the boundary of each of the four parts of a wedge cut closes up (doubles, for checking): the vector areas
// of the part's patch cells and caps, of its piece of the first section and of its piece of the second section must
// add up to zero. Returns the length of that sum for the parts 0 .. 3 (numbered as in WedgeSplit). The pieces of the
// sections come from the single cuts with the other plane as an extra plane - other arrangements than the wedge's own.
// Not for parallel planes, nor when a face of the solid lies in one of the planes (then the result is -1 for every part).
struct WedgeClosure { double gap[4] = {-1, -1, -1, -1}; double sectionArea1[2] = {0, 0}, sectionArea2[2] = {0, 0}; };
inline WedgeClosure wedgeClosure(const NurbsSolid& A, const V3& n1, const Q& d1, const V3& n2, const Q& d2) {
  WedgeClosure C; const WedgeSplit w = splitByTwoPlanes(A, n1, d1, n2, d2);
  if (w.parallel || w.faceInPlane) return C;
  const PlaneSplit s1 = splitByPlane(A, n1, d1, {{n2, d2}}), s2 = splitByPlane(A, n2, d2, {{n1, d1}});
  const double l1 = std::sqrt(dot(n1, n1).toDouble()), l2 = std::sqrt(dot(n2, n2).toDouble());
  for (int sd = 0; sd < 2; ++sd) {
    C.sectionArea1[sd] = (s1.sectionVecExtra[sd][0] * n1[0].toDouble() + s1.sectionVecExtra[sd][1] * n1[1].toDouble() + s1.sectionVecExtra[sd][2] * n1[2].toDouble()) / l1;
    C.sectionArea2[sd] = (s2.sectionVecExtra[sd][0] * n2[0].toDouble() + s2.sectionVecExtra[sd][1] * n2[1].toDouble() + s2.sectionVecExtra[sd][2] * n2[2].toDouble()) / l2;
  }
  for (int k = 0; k < 4; ++k) {
    const int a1 = k & 1, a2 = (k >> 1) & 1; double sum[3];
    // the first section closes a part below the first plane with normal +n1, a part above it with -n1; likewise the second
    for (int c = 0; c < 3; ++c) sum[c] = w.vecArea[k][c] + (a1 ? -1 : 1) * s1.sectionVecExtra[a2][c] + (a2 ? -1 : 1) * s2.sectionVecExtra[a1][c];
    C.gap[k] = std::sqrt(sum[0] * sum[0] + sum[1] * sum[1] + sum[2] * sum[2]);
  }
  return C;
}

}  // namespace geonel::exact
