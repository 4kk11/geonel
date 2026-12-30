// nurbs_cut.hpp — a NURBS solid cut by a plane: on every patch the exact arrangement of the cut curve, every cell
// classified exactly as below or above the plane, and the volumes of the two parts.
//
// Fourth piece of M5 (docs/M5_NURBS.md, N1): the first Boolean-like operation on NURBS solids (solid x half-space).
// What is exact: the cut curve on each patch (a polynomial in the patch's parameters), its arrangement in the parameter
// square (cad.hpp), the side of every cell (the sign of the plane's equation in a rational point of the cell), and the
// points where the plane crosses the edges of the caps (roots of one polynomial each).
// What is in doubles: the two volumes (numbers for checking, as everywhere in this kernel).
//
// Not here yet: the result as a solid of its own (trimmed faces and the section face joined into a B-rep).
#pragma once
#include "nurbs_chart.hpp"
#include "nurbs_solid.hpp"
#include "nurbs_quad.hpp"
#include <set>

namespace geonel::exact {

struct PatchSplit {
  bool inPlane = false;           // the whole patch lies in the plane
  bool sideInPlane[4] = {false, false, false, false};  // the plane contains the side t = 0, s = 1, t = 1, s = 0 (the numbering of nurbs_solid.hpp)
  Cad cad;                        // the arrangement of the cut in the patch's square (empty when inPlane)
  std::vector<std::vector<int>> side;  // per slab, per gap: -1 below the plane (n.X < d), +1 above
  int cellsBelow = 0, cellsAbove = 0;
  std::vector<BiPoly> extraEq;  // the equations of the extra planes on this patch (see splitByPlane)
};
// One piece of the outline of a section. kind 0: an arc of the cut curve on a patch (owner = patch, piece = the piece
// of that patch's arrangement); 1: a piece of a line s = const of the cut (same); 2: a piece of a patch side lying in
// the plane (owner = patch, piece = the piece of its arrangement); 3: a chord across a cap (owner = cap, piece = its
// number among the cap's chords along the line). a, b: the two end points, numbered over the whole outline (the same
// point seen from two patches has one number). loop: the connected component of the outline it belongs to.
struct OutlinePiece { int kind, owner, piece, a, b, loop; int partBelow = -1, partAbove = -1; };  // partBelow / partAbove: the connected piece of the boundary below / above the plane that it rims

struct PlaneSplit {
  std::vector<PatchSplit> patches;     // one per patch of the solid
  std::vector<int> capSide;            // per cap: -1 / +1 wholly on one side, 0 crossed by the plane, 2 in the plane
  double volumeBelow = 0, volumeAbove = 0;
  bool cuts = false;                   // the plane separates the boundary: some of it lies below and some above
  // The outline of the section: the curves on the boundary of the solid across which the side changes (cut curves on
  // the patches, patch edges lying in the plane, chords across the caps), joined exactly at their end points.
  int sectionEdges = 0;                // pieces of the outline
  std::vector<OutlinePiece> outline;   // the pieces themselves
  // With extra planes (see splitByPlane): the points of the outline through which extra plane j passes have bit j set
  // in pointExtra; pointAt gives one place where a point was found: (patch, vertex of that patch's arrangement).
  std::map<int, int> pointExtra; std::map<int, std::pair<int, int>> pointAt;
  // With an extra plane (the first of them): the vector area (along +n) of the part of the section below / above that
  // extra plane, from the pieces of the outline on that side alone (doubles, for checking). The line in which the two
  // planes meet bounds both parts and adds nothing, because the integral is taken about a point of that line.
  double sectionVecExtra[2][3] = {{0, 0, 0}, {0, 0, 0}};
  int sectionLoops = 0;                // its connected components
  bool sectionClosed = false;          // every point of the outline has an even number of pieces (true for an empty outline)
  bool sectionSimple = false;          // ... exactly two: the components are simple closed curves
  // The section as a face (doubles, for checking): its area from line integrals along the outline alone, and how well
  // the boundary of each part closes up as a surface: the sum of the vector areas of the kept patch cells, of the kept
  // parts of the caps and of the section must vanish. This does not use the volumes and catches a missing, doubled or
  // wrongly directed piece of the outline.
  // The Euler characteristic of the part of the solid's boundary below / above the plane, each with its rim (the
  // outline) included; exact, from the cells of the arrangements. Faces lying in the plane count for the part they
  // bound. outlineChi: vertices minus pieces of the outline (0 when it consists of simple closed curves).
  // Always: chiBelow + chiAbove - outlineChi = the Euler characteristic of the whole boundary.
  long long chiBelow = 0, chiAbove = 0, outlineChi = 0;
  // the number of connected pieces of the solid's boundary below / above the plane (before the section joins them)
  int partsBelow = 0, partsAbove = 0;
  double sectionArea = 0;
  double closureBelow = 0, closureAbove = 0;  // the length of that sum for the part below / above (0 for a perfect result)
};

namespace ncut_detail {
using nsolid_detail::D3; using nsolid_detail::crossD; using nsolid_detail::dotD; using nsolid_detail::gauss;
// a patch in doubles: point and partial derivatives
struct PatchD {
  int du, dv; std::vector<std::vector<double>> cf[4];
  explicit PatchD(const BezierPatch& p) : du(p.du), dv(p.dv) {
    auto pw = p.power();
    for (int k = 0; k < 4; ++k) { cf[k].assign(du + 1, std::vector<double>(dv + 1)); for (int a = 0; a <= du; ++a) for (int b = 0; b <= dv; ++b) cf[k][a][b] = pw[k][a][b].toDouble(); }
  }
  void at(double s, double t, D3& X, D3& Xs, D3& Xt) const {
    double v[4], vs[4], vt[4];
    for (int k = 0; k < 4; ++k) {
      v[k] = vs[k] = vt[k] = 0;
      for (int a = du; a >= 0; --a) { double r = 0, rt = 0; for (int b = dv; b >= 0; --b) { rt = rt * t + r; r = r * t + cf[k][a][b]; } vs[k] = vs[k] * s + v[k]; v[k] = v[k] * s + r; vt[k] = vt[k] * s + rt; }
    }
    X = {v[0] / v[3], v[1] / v[3], v[2] / v[3]};
    Xs = {(vs[0] - X.x * vs[3]) / v[3], (vs[1] - X.y * vs[3]) / v[3], (vs[2] - X.z * vs[3]) / v[3]};
    Xt = {(vt[0] - X.x * vt[3]) / v[3], (vt[1] - X.y * vt[3]) / v[3], (vt[2] - X.z * vt[3]) / v[3]};
  }
};
inline D3 toD(const V3& v) { return {v[0].toDouble(), v[1].toDouble(), v[2].toDouble()}; }
// a rational number near x (exact arithmetic wants rationals; the quadrature does not care where exactly the node is)
inline Q nearQ(double x) { return Q::fromDouble(std::round(x * 17592186044416.0) / 17592186044416.0); }  // a multiple of 2^-44
// The heights of all arcs of the arrangement on the vertical line x, in the order of the slab (from below).
// Exact root isolation, so that close arcs near a wall cannot be confused.
inline std::vector<double> arcHeights(const Cad& cad, const CadSlab& sl, const Q& x) {
  std::vector<std::vector<double>> roots(cad.curves.size());
  std::vector<char> done(cad.curves.size(), 0);
  std::vector<double> ys(sl.order.size());
  for (size_t k = 0; k < sl.order.size(); ++k) {
    const int c = sl.curve[k];
    if (!done[c]) {
      done[c] = 1; const Poly g = cad.curves[c].atX(x);
      if (g.deg() >= 1) for (const AlgReal& y : AlgReal::roots(g)) if (y.cmp(cad.Y0) >= 0 && y.cmp(cad.Y1) <= 0) roots[c].push_back(y.toDouble());
    }
    if (sl.rank[k] >= (int)roots[c].size()) throw PatchArrangeError("an arc is missing on a line inside its slab (internal error)");
    ys[k] = roots[c][sl.rank[k]];
  }
  return ys;
}
}  // namespace ncut_detail

namespace ncut_detail {
// The sides of a patch with the parameter running upward: 0: t = 0 (s up), 1: s = 1 (t up), 2: t = 1 (s up), 3: s = 0 (t up).
inline std::vector<H4> nativeSide(const BezierPatch& p, int k) {
  std::vector<H4> c;
  if (k == 0) for (int i = 0; i <= p.du; ++i) c.push_back(p.at(i, 0));
  if (k == 1) for (int j = 0; j <= p.dv; ++j) c.push_back(p.at(p.du, j));
  if (k == 2) for (int i = 0; i <= p.du; ++i) c.push_back(p.at(i, p.dv));
  if (k == 3) for (int j = 0; j <= p.dv; ++j) c.push_back(p.at(0, j));
  return c;
}
// n.X - d along a rational Bezier curve, times the weight: a polynomial in the curve's parameter
inline Poly planeAlong(const std::vector<H4>& cv, const V3& n, const Q& d) {
  const int deg = (int)cv.size() - 1; std::vector<Q> bern, pc(deg + 1);
  for (const H4& h : cv) bern.push_back(n[0] * h[0] + n[1] * h[1] + n[2] * h[2] - d * h[3]);
  for (int a = 0; a <= deg; ++a) { Q sum; for (int i = 0; i <= a; ++i) { const Q term = nurbs_detail::binom(deg, a) * nurbs_detail::binom(a, i) * bern[i]; sum = ((a - i) % 2) ? sum - term : sum + term; } pc[a] = sum; }
  return Poly(pc);
}
inline Poly bernToPower(const std::vector<Q>& bern) {
  const int deg = (int)bern.size() - 1; std::vector<Q> pc(deg + 1);
  for (int a = 0; a <= deg; ++a) { Q sum; for (int i = 0; i <= a; ++i) { const Q term = nurbs_detail::binom(deg, a) * nurbs_detail::binom(a, i) * bern[i]; sum = ((a - i) % 2) ? sum - term : sum + term; } pc[a] = sum; }
  return Poly(pc);
}
struct Unsupported : PatchArrangeError { explicit Unsupported(const std::string& m) : PatchArrangeError("section outline (unsupported): " + m) {} };

// Fills the section fields of R (after the patches have been arranged and classified).
// Returns the vector area of the section (directed along +n), from line integrals along the pieces of the outline.
inline D3 sectionOutline(const NurbsSolid& A, const V3& n, const Q& d, PlaneSplit& R, const std::vector<std::pair<V3, Q>>& also = {}) {
  const D3 nD = toD(n); const D3 P0 = toD(n * (d / dot(n, n)));  // a point of the plane
  D3 areaVec{0, 0, 0};
  // One step along a piece of the outline: at X, direction T (any length: it carries the parameter's weight), with the
  // outward normal N of the face of the solid that the piece lies on. Seen from +n the section is on the left of the
  // direction of travel, and the section lies inside the solid: (n x t).N < 0.
  // with an extra plane m.X = d2 that is not parallel: the same integral about a point of the common line, per side of it
  bool split = false; D3 mD{0, 0, 0}, P0L{0, 0, 0}; double d2D = 0; D3 areaSplit[2] = {{0, 0, 0}, {0, 0, 0}};
  if (!also.empty() && !isZero(cross(n, also[0].first))) {
    const V3& m = also[0].first; const Q& d2 = also[0].second; split = true; mD = toD(m); d2D = d2.toDouble();
    const Q a11 = dot(n, n), a22 = dot(m, m), a12 = dot(n, m), det = a11 * a22 - a12 * a12;
    P0L = toD(n * ((d * a22 - d2 * a12) / det) + m * ((d2 * a11 - d * a12) / det));
  }
  auto step = [&](const D3& X, const D3& T, const D3& N) {
    const double s = dotD(crossD(nD, T), N) < 0 ? 1 : -1; areaVec = areaVec + crossD(X - P0, T) * (0.5 * s);
    if (split) { const int sd = dotD(mD, X) > d2D; areaSplit[sd] = areaSplit[sd] + crossD(X - P0L, T) * (0.5 * s); }  // (a piece of the outline does not cross the extra plane: it was cut there)
  };
  // a straight chord from Xa to Xb may cross the extra plane: it is divided there
  auto chordStep = [&](const D3& Xa, const D3& Xb, const D3& N) {
    const double s = dotD(crossD(nD, Xb - Xa), N) < 0 ? 1 : -1; areaVec = areaVec + crossD(Xa - P0, Xb - Xa) * (0.5 * s);
    if (!split) return;
    const double fa = dotD(mD, Xa) - d2D, fb = dotD(mD, Xb) - d2D;
    if ((fa > 0 && fb < 0) || (fa < 0 && fb > 0)) { const D3 Xm = Xa + (Xb - Xa) * (fa / (fa - fb)); areaSplit[fa > 0] = areaSplit[fa > 0] + crossD(Xa - P0L, Xm - Xa) * (0.5 * s); areaSplit[fb > 0] = areaSplit[fb > 0] + crossD(Xm - P0L, Xb - Xm) * (0.5 * s); }
    else { const int sd = (fa + fb) > 0; areaSplit[sd] = areaSplit[sd] + crossD(Xa - P0L, Xb - Xa) * (0.5 * s); }
  };
  std::vector<PatchD> pds; for (const BezierPatch& p : A.patches) pds.emplace_back(p);
  auto flipOf = [&](int p) { return (size_t)p < A.flip.size() && A.flip[p] ? -1.0 : 1.0; };
  // a piece of a line s = const or of a side s = 0 / 1 of patch p, between two heights
  auto alongT = [&](int p, double x, double ya, double yb) { for (int ci = 0; ci < 4; ++ci) for (auto [g, w] : gauss()) { D3 X, Xs, Xt; pds[p].at(x, ya + (yb - ya) * (ci + g) / 4, X, Xs, Xt); step(X, Xt * (w * (yb - ya) / 4), crossD(Xs, Xt) * flipOf(p)); } };
  // a piece of a side t = 0 / 1 of patch p
  auto alongS = [&](int p, double y, double xa, double xb) { for (int ci = 0; ci < 4; ++ci) for (auto [g, w] : gauss()) { D3 X, Xs, Xt; pds[p].at(xa + (xb - xa) * (ci + g) / 4, y, X, Xs, Xt); step(X, Xs * (w * (xb - xa) / 4), crossD(Xs, Xt) * flipOf(p)); } };
  // an arc of the cut curve F = 0 on patch p (a piece of its arrangement): by x, slab by slab, the nodes pushed to the walls
  auto alongArc = [&](int p, const Cad& cad, int piece) {
    const CadPiece& pc = cad.pieces[piece]; const BiPoly& F = cad.curves[pc.curve];
    std::vector<std::vector<double>> cf; for (const Poly& py : F.c) { std::vector<double> r; for (const Q& c : py.c) r.push_back(c.toDouble()); cf.push_back(r); }
    auto grad = [&](double x, double y, double& fx, double& fy) { fx = fy = 0; double f = 0; for (size_t j = cf.size(); j-- > 0;) { double r = 0, rx = 0; for (size_t i = cf[j].size(); i-- > 0;) { rx = rx * x + r; r = r * x + cf[j][i]; } fy = fy * y + f; f = f * y + r; fx = fx * y + rx; } };
    for (int sidx = pc.s0; sidx < cad.wallOf[pc.vE]; ++sidx) {
      const CadSlab& sl = cad.slabs[sidx]; const int k = (int)(std::find(sl.order.begin(), sl.order.end(), piece) - sl.order.begin());
      if (k >= (int)sl.order.size()) throw PatchArrangeError("an arc of the cut is missing in a slab it crosses (internal error)");
      // adaptively in x (nurbs_quad.hpp). What `step` adds up is not known here, so the rule is steered by the tangent
      // and by X x tangent, and the samples are handed to `step` afterwards with their weights.
      const double a = cad.walls[sidx].toDouble(), b = cad.walls[sidx + 1].toDouble();
      const Q wallA = nquad_detail::wallRational(cad.walls[sidx]), wallB = nquad_detail::wallRational(cad.walls[sidx + 1]);
      struct At { bool has = false; D3 X, T, N; }; std::vector<At> at; std::vector<std::pair<int, double>> used; double left = 0;
      nquad_detail::wallIntegrate(6, [&](double gu, double gc, std::vector<double>& out) {
        at.emplace_back();
        const Q xq = nquad_detail::slabNode(wallA, wallB, gu, gc);
        if (cad.walls[sidx].cmp(xq) >= 0 || cad.walls[sidx + 1].cmp(xq) <= 0) return;
        const double y = arcHeights(cad, sl, xq)[k]; double fx, fy; grad(xq.toDouble(), y, fx, fy);
        D3 X, Xs, Xt; pds[p].at(xq.toDouble(), y, X, Xs, Xt);
        if (std::fabs(fy) < 1e-300) return;
        const D3 T = (Xs + Xt * (-fx / fy)) * (b - a), M = crossD(X, T);
        at.back() = {true, X, T, crossD(Xs, Xt) * flipOf(p)};
        out[0] += T.x; out[1] += T.y; out[2] += T.z; out[3] += M.x; out[4] += M.y; out[5] += M.z;
      }, &left, &used);
      if (left > 1e-6) throw Unsupported("the line integral along an arc of the cut did not converge (a cut that turns too sharply)");
      for (const auto& [call, wgt] : used) if (at[call].has) step(at[call].X, at[call].T * wgt, at[call].N);
    }
  };
  using nsolid_detail::sameCurve; using nsolid_detail::reversed; using nsolid_detail::isPoint;
  const int nP = (int)A.patches.size(), nE = 4 * nP;
  // ---- the edges of the patches: partner, direction, cap, pole
  std::vector<std::vector<H4>> nat(nE); std::vector<int> mate(nE, -1), capOf(nE, -1); std::vector<char> mateRev(nE, 0), pole(nE, 0);
  for (int e = 0; e < nE; ++e) { nat[e] = nativeSide(A.patches[e / 4], e % 4); pole[e] = isPoint(nat[e]); }
  for (int i = 0; i < nE; ++i) if (!pole[i]) for (int j = i + 1; j < nE; ++j) if (!pole[j] && mate[i] < 0 && mate[j] < 0) {
    const bool same = sameCurve(nat[i], nat[j]), rev = !same && sameCurve(nat[i], reversed(nat[j]));
    if (same || rev) { mate[i] = j; mate[j] = i; mateRev[i] = mateRev[j] = rev; }
  }
  for (size_t c = 0; c < A.caps.size(); ++c) for (auto [p, k] : A.caps[c].edges) capOf[4 * p + k] = (int)c;
  // ---- the nodes: points of the outline, each with one number however many patches see it
  std::map<V3, int, V3Less> pointNode; std::map<std::pair<int, int>, int> edgeNode; int nodes = 0;
  auto nodeOfPoint = [&](const V3& x) { auto it = pointNode.find(x); if (it == pointNode.end()) it = pointNode.emplace(x, nodes++).first; return it->second; };
  std::vector<std::vector<int>> onSideCount(nP, std::vector<int>(4, 0));
  std::vector<std::vector<std::vector<int>>> sideVerts(nP, std::vector<std::vector<int>>(4));  // per patch and side: its vertices that are not corners, upward
  for (int p = 0; p < nP; ++p) {
    const PatchSplit& ps = R.patches[p]; if (ps.inPlane) continue;
    const Cad& cad = ps.cad;
    for (int v = 0; v < (int)cad.verts.size(); ++v) {
      if (cad.wallOf[v] < 0) continue;
      const bool s0 = cad.verts[v].xw.cmp(Q(0)) == 0, s1 = cad.verts[v].xw.cmp(Q(1)) == 0, t0 = cad.verts[v].y.cmp(Q(0)) == 0, t1 = cad.verts[v].y.cmp(Q(1)) == 0;
      if ((s0 || s1) && (t0 || t1)) continue;
      const bool on[4] = {t0, s1, t1, s0};
      for (int k = 0; k < 4; ++k) if (on[k]) sideVerts[p][k].push_back(v);
    }
    for (int k = 0; k < 4; ++k) std::sort(sideVerts[p][k].begin(), sideVerts[p][k].end(), [&](int a, int b) { return (k % 2 == 0) ? AlgReal::cmp(cad.verts[a].xw, cad.verts[b].xw) < 0 : AlgReal::cmp(cad.verts[a].y, cad.verts[b].y) < 0; });
  }
  // the number of a point on an edge: counted on the edge with the smaller number of the two partners
  auto nodeOnEdge = [&](int e, int idx, int count) {
    if (mate[e] >= 0) {
      const int m = mate[e], pm = m / 4;
      if (!R.patches[pm].inPlane && (int)sideVerts[pm][m % 4].size() != count) throw PatchArrangeError("two patches see different numbers of cut points on their common edge (internal error)");
      if (m < e) { e = m; if (mateRev[m]) idx = count - 1 - idx; }
    }
    auto it = edgeNode.find({e, idx}); if (it == edgeNode.end()) it = edgeNode.emplace(std::make_pair(e, idx), nodes++).first; return it->second;
  };
  std::vector<std::vector<int>> node(nP);
  for (int p = 0; p < nP; ++p) {
    const PatchSplit& ps = R.patches[p]; if (ps.inPlane) continue;
    const Cad& cad = ps.cad; node[p].assign(cad.verts.size(), -1);
    for (int v = 0; v < (int)cad.verts.size(); ++v) {
      if (cad.wallOf[v] < 0) continue;
      const bool s0 = cad.verts[v].xw.cmp(Q(0)) == 0, s1 = cad.verts[v].xw.cmp(Q(1)) == 0, t0 = cad.verts[v].y.cmp(Q(0)) == 0, t1 = cad.verts[v].y.cmp(Q(1)) == 0;
      const int sides[4] = {t0, s1, t1, s0}; int on = -1, cnt = 0, poleSide = -1;
      for (int k = 0; k < 4; ++k) if (sides[k]) { on = k; ++cnt; if (pole[4 * p + k]) poleSide = k; }
      if (poleSide >= 0) node[p][v] = nodeOfPoint(fromH(nat[4 * p + poleSide][0]));
      else if (cnt == 2) node[p][v] = nodeOfPoint(A.patches[p].eval(Q(s1 ? 1 : 0), Q(t1 ? 1 : 0)));
      else if (cnt == 1) { const auto& sv = sideVerts[p][on]; const int idx = (int)(std::find(sv.begin(), sv.end(), v) - sv.begin()); node[p][v] = nodeOnEdge(4 * p + on, idx, (int)sv.size()); }
      else node[p][v] = nodes++;
      R.pointAt.emplace(node[p][v], std::make_pair(p, v));
      for (size_t j = 0; j < ps.extraEq.size(); ++j) if (!ps.extraEq[j].isZero() && signAt(ps.extraEq[j], cad.verts[v].x, cad.verts[v].y) == 0) R.pointExtra[node[p][v]] |= 1 << j;
    }
  }
  // ---- for the Euler characteristics: faces (as 2 - number of boundary components), edges with the sides they border
  long long faceChi[2] = {0, 0};
  using EKey = std::array<int, 4>;
  std::map<EKey, int> edgeMask; std::map<EKey, std::pair<int, int>> edgeEnds;  // mask: 1 = borders a face below, 2 = above
  auto bit = [](int sg) { return sg < 0 ? 1 : sg > 0 ? 2 : 0; };
  auto addEdge = [&](const EKey& k, int a, int b, int mask) { edgeMask[k] |= mask; edgeEnds[k] = {a, b}; };
  std::vector<std::pair<int, int>> faceJoin[2];  // per side: points joined through a face (a face with several rims connects them)
  // the part that a face lying in the plane bounds: the part behind it
  auto capWhole = [&](int c) { return R.capSide[c] == 2 ? (dot(A.caps[c].n, n).sign() > 0 ? -1 : 1) : R.capSide[c]; };
  std::vector<int> inPlanePatchSide(nP, 0);
  for (int p = 0; p < nP; ++p) if (R.patches[p].inPlane) { D3 X, Xs, Xt; pds[p].at(0.5, 0.5, X, Xs, Xt); inPlanePatchSide[p] = dotD(crossD(Xs, Xt) * flipOf(p), nD) > 0 ? -1 : 1; }
  // the number of an edge shared by two patches (or a patch and a cap): by its place along the lower-numbered partner
  auto sideKey = [&](int e, int idx, int count) { if (mate[e] >= 0 && mate[e] < e) { if (mateRev[e]) idx = count - idx; e = mate[e]; } return EKey{1, e, idx, 0}; };
  for (int p = 0; p < nP; ++p) {
    const PatchSplit& ps = R.patches[p];
    if (ps.inPlane) {  // one face; its edges are counted by the neighbours that have an arrangement, or here
      faceChi[inPlanePatchSide[p] > 0] += 1;
      for (int k = 0; k < 4; ++k) {
        const int e = 4 * p + k; if (pole[e]) continue;
        if (mate[e] >= 0 && !R.patches[mate[e] / 4].inPlane) continue;
        int mask = bit(inPlanePatchSide[p]);
        if (capOf[e] >= 0) mask |= bit(capWhole(capOf[e])); else if (mate[e] >= 0) mask |= bit(inPlanePatchSide[mate[e] / 4]);
        addEdge(sideKey(e, 0, 0), nodeOfPoint(fromH(nat[e].front())), nodeOfPoint(fromH(nat[e].back())), mask);
      }
      continue;
    }
    const Cad& cad = ps.cad; const int W = (int)cad.walls.size();
    // faces: the gaps of the slabs joined across the walls that are not curves
    std::vector<int> off(W, 0); for (int sl = 0; sl + 1 < W; ++sl) off[sl + 1] = off[sl] + (int)cad.slabs[sl].order.size() - 1;
    std::vector<int> fu(off[W - 1]); std::iota(fu.begin(), fu.end(), 0);
    auto ffind = [&](int x) { while (fu[x] != x) x = fu[x] = fu[fu[x]]; return x; };
    for (int w = 1; w + 1 < W; ++w) if (!cad.wallIsCurve[w]) for (auto& [gl, gr] : cad.wallLinks(w)) fu[ffind(off[w - 1] + gl)] = ffind(off[w] + gr);
    std::vector<int> faceSide(fu.size(), 0); for (int sl = 0; sl + 1 < W; ++sl) for (size_t g = 0; g < ps.side[sl].size(); ++g) faceSide[ffind(off[sl] + (int)g)] = ps.side[sl][g];
    // the connected components of the curves (with the frame of the square)
    std::vector<int> cu(cad.verts.size()); std::iota(cu.begin(), cu.end(), 0);
    auto cfind = [&](int x) { while (cu[x] != x) x = cu[x] = cu[cu[x]]; return x; };
    for (const CadPiece& pc : cad.pieces) cu[cfind(pc.vS)] = cfind(pc.vE);
    std::vector<std::set<int>> rim(fu.size());        // per face: the components on its boundary
    std::vector<int> pieceMask(cad.pieces.size(), 0);  // per piece: the sides of the faces next to it
    std::vector<int> firstNode(fu.size(), -1);
    auto touch = [&](int piece, int sl, int gap) {
      const int f = ffind(off[sl] + gap); rim[f].insert(cfind(cad.pieces[piece].vS)); pieceMask[piece] |= bit(faceSide[f]);
      const int nd = node[p][cad.pieces[piece].vS];
      if (firstNode[f] < 0) firstNode[f] = nd; else if (faceSide[f] != 0) faceJoin[faceSide[f] > 0].push_back({firstNode[f], nd});
    };
    for (int sl = 0; sl + 1 < W; ++sl) { const auto& ord = cad.slabs[sl].order; for (int k = 0; k < (int)ord.size(); ++k) { if (k >= 1) touch(ord[k], sl, k - 1); if (k + 1 < (int)ord.size()) touch(ord[k], sl, k); } }
    for (int i = 0; i < (int)cad.pieces.size(); ++i) { const CadPiece& pc = cad.pieces[i]; if (pc.curve >= 0) continue; if (pc.gapL >= 0) touch(i, pc.wall - 1, pc.gapL); if (pc.gapR >= 0) touch(i, pc.wall, pc.gapR); }
    for (size_t f = 0; f < fu.size(); ++f) if (ffind((int)f) == (int)f) faceChi[faceSide[f] > 0] += 2 - (long long)rim[f].size();
    for (int i = 0; i < (int)cad.pieces.size(); ++i) {
      const CadPiece& pc = cad.pieces[i];
      int k = -1;  // the side of the square the piece lies on, if any
      if (pc.curve == cad.bottom) k = 0; else if (pc.curve == cad.top) k = 2; else if (pc.curve < 0 && pc.wall == 0) k = 3; else if (pc.curve < 0 && pc.wall == W - 1) k = 1;
      if (k < 0) { addEdge({0, p, i, 0}, node[p][pc.vS], node[p][pc.vE], pieceMask[i]); continue; }
      const int e = 4 * p + k; if (pole[e]) continue;
      const auto& sv = sideVerts[p][k]; const auto it = std::find(sv.begin(), sv.end(), pc.vS);
      const int idx = it == sv.end() ? 0 : (int)(it - sv.begin()) + 1; int mask = pieceMask[i];
      if (capOf[e] >= 0) mask |= ps.sideInPlane[k] ? bit(capWhole(capOf[e])) : pieceMask[i];
      else if (mate[e] >= 0 && R.patches[mate[e] / 4].inPlane) mask |= bit(inPlanePatchSide[mate[e] / 4]);
      addEdge(sideKey(e, idx, (int)sv.size()), node[p][pc.vS], node[p][pc.vE], mask);
    }
  }
  // ---- the pieces of the outline
  std::vector<std::pair<int, int>> edges; std::vector<std::array<int, 3>> what;  // per piece of the outline: its ends, and (kind, owner, piece)
  struct SidePiece { int a, b, sign; int patch; bool alongS; double fixed, from, to; int piece; };  // a piece of a patch side lying in the plane: its end nodes (upward) and the side of the cell next to it
  std::vector<std::vector<SidePiece>> inPlaneSide(nE);
  for (int p = 0; p < nP; ++p) {
    const PatchSplit& ps = R.patches[p]; if (ps.inPlane) continue;
    const Cad& cad = ps.cad; const int W = (int)cad.walls.size();
    for (int i = 0; i < (int)cad.pieces.size(); ++i) {
      const CadPiece& pc = cad.pieces[i];
      if (pc.curve >= 0 && pc.curve != cad.bottom && pc.curve != cad.top) {  // an arc of the cut curve
        const CadSlab& sl = cad.slabs[pc.s0]; const int k = (int)(std::find(sl.order.begin(), sl.order.end(), i) - sl.order.begin());
        if (k < 1 || k + 1 >= (int)sl.order.size()) throw PatchArrangeError("an arc of the cut is not inside its slab (internal error)");
        if (ps.side[pc.s0][k - 1] != ps.side[pc.s0][k]) { edges.push_back({node[p][pc.vS], node[p][pc.vE]}); what.push_back({0, p, i}); alongArc(p, cad, i); }
      } else if (pc.curve < 0 && pc.wall > 0 && pc.wall + 1 < W) {             // a piece of a line s = const of the cut
        if (pc.gapL >= 0 && pc.gapR >= 0 && ps.side[pc.wall - 1][pc.gapL] != ps.side[pc.wall][pc.gapR]) { edges.push_back({node[p][pc.vS], node[p][pc.vE]}); what.push_back({1, p, i}); alongT(p, cad.walls[pc.wall].toDouble(), cad.verts[pc.vS].y.toDouble(), cad.verts[pc.vE].y.toDouble()); }
      } else {                                                                  // a piece of a side of the square
        int k = -1, sg = 0;
        if (pc.curve == cad.bottom) { k = 0; sg = ps.side[pc.s0].front(); }
        else if (pc.curve == cad.top) { k = 2; sg = ps.side[pc.s0].back(); }
        else if (pc.wall == 0) { k = 3; sg = pc.gapR >= 0 ? ps.side[0][pc.gapR] : 0; }
        else { k = 1; sg = pc.gapL >= 0 ? ps.side[W - 2][pc.gapL] : 0; }
        if (ps.sideInPlane[k] && !pole[4 * p + k]) {
          const bool s = k == 0 || k == 2;
          inPlaneSide[4 * p + k].push_back({node[p][pc.vS], node[p][pc.vE], sg, p, s, s ? (k == 0 ? 0.0 : 1.0) : (k == 3 ? 0.0 : 1.0),
                                            s ? cad.verts[pc.vS].x.toDouble() : cad.verts[pc.vS].y.toDouble(), s ? cad.verts[pc.vE].x.toDouble() : cad.verts[pc.vE].y.toDouble(), i});
        }
      }
    }
  }
  // patch sides lying in the plane: part of the outline where the cells on the two sides of the edge differ
  auto capSign = [&](int c) { return R.capSide[c] == 2 ? 0 : R.capSide[c]; };
  auto addSide = [&](const SidePiece& sp) { if (sp.alongS) alongS(sp.patch, sp.fixed, sp.from, sp.to); else alongT(sp.patch, sp.fixed, sp.from, sp.to); };
  for (int e = 0; e < nE; ++e) {
    auto& mine = inPlaneSide[e]; if (mine.empty()) continue;
    if (capOf[e] >= 0) {
      if (R.capSide[capOf[e]] == 0) throw Unsupported("an edge of a cap lies in the plane and the plane also crosses that cap");
      for (const SidePiece& sp : mine) if (capSign(capOf[e]) != 0 && sp.sign != capSign(capOf[e])) { edges.push_back({sp.a, sp.b}); what.push_back({2, sp.patch, sp.piece}); addSide(sp); }
      continue;
    }
    const int m = mate[e]; if (m < 0 || m < e) continue;       // each pair once (an edge without partner cannot be: the solid is closed)
    if (R.patches[m / 4].inPlane) continue;                     // next to a face that lies in the plane: not a crossing
    auto theirs = inPlaneSide[m];
    if (theirs.size() != mine.size()) throw PatchArrangeError("two patches divide their common edge differently (internal error)");
    if (mateRev[e]) std::reverse(theirs.begin(), theirs.end());
    for (size_t i = 0; i < mine.size(); ++i) if (mine[i].sign != theirs[i].sign) { edges.push_back({mine[i].a, mine[i].b}); what.push_back({2, mine[i].patch, mine[i].piece}); addSide(mine[i]); }
  }
  // caps crossed by the plane: chords between the points where their boundary changes side, paired along the line
  for (size_t c = 0; c < A.caps.size(); ++c) {
    if (R.capSide[c] != 0) { faceChi[capWhole((int)c) > 0] += 1; continue; }  // a whole cap: one disk
    const NurbsSolid::Cap& cap = A.caps[c]; const V3 dir = cross(cap.n, n);
    struct Ev { AlgReal lam; int node; D3 pos; int at; };  // at: the stretch of the ring before the point
    std::vector<Ev> evs;
    // walk round the cap: the sign of the plane's equation on each stretch of the boundary, and the points between
    struct Stretch { int sign; int nodeAfter; AlgReal lamAfter; D3 posAfter; };  // a stretch, and the point at its end (in the walking direction)
    std::vector<Stretch> ring;
    for (auto [p, k] : cap.edges) {
      const int e = 4 * p + k; const std::vector<H4>& cv = nat[e];
      // the cap runs every edge against the patch's counter-clockwise direction; in upward terms that is downward for the
      // sides 0 and 1 of a patch that is not flipped, upward for 2 and 3, and the other way round for a flipped patch
      const bool flipped = (size_t)p < A.flip.size() && A.flip[p]; const bool up = (k >= 2) != flipped;
      const Poly g = planeAlong(cv, n, d);
      std::vector<Q> lb, wb; for (const H4& h : cv) { lb.push_back(dir[0] * h[0] + dir[1] * h[1] + dir[2] * h[2]); wb.push_back(h[3]); }
      const Poly lnum = bernToPower(lb), lden = bernToPower(wb);
      std::vector<AlgReal> roots; if (g.deg() >= 1) for (const AlgReal& r : AlgReal::roots(g)) if (r.cmp(Q(0)) > 0 && r.cmp(Q(1)) < 0) roots.push_back(r);
      // the place of each root among the points of the patch's arrangement on this side (extra planes add points there)
      std::vector<int> rootAt(roots.size(), -1); const int nSide = R.patches[p].inPlane ? (int)roots.size() : (int)sideVerts[p][k].size();
      if (R.patches[p].inPlane) std::iota(rootAt.begin(), rootAt.end(), 0);
      else for (size_t i = 0; i < roots.size(); ++i) {
        const Cad& cd = R.patches[p].cad;
        for (size_t j = 0; j < sideVerts[p][k].size(); ++j) { const CadVertex& cv2 = cd.verts[sideVerts[p][k][j]]; if (AlgReal::cmp(k % 2 == 0 ? cv2.xw : cv2.y, roots[i]) == 0) { rootAt[i] = (int)j; break; } }
        if (rootAt[i] < 0) throw PatchArrangeError("a cut point on the rim of a cap is missing in its patch's arrangement (internal error)");
      }
      const int m = (int)roots.size();
      std::vector<Stretch> part;  // upward
      for (int i = 0; i <= m; ++i) {
        const AlgReal lo = i == 0 ? AlgReal(Q(0)) : roots[i - 1], hi = i == m ? AlgReal(Q(1)) : roots[i];
        Stretch st; st.sign = g.deg() < 0 ? 0 : g.signAt(AlgReal::between(lo, hi));
        if (i < m) { st.nodeAfter = nodeOnEdge(e, rootAt[i], nSide); st.lamAfter = roots[i].quotient(lnum, lden); D3 dX; nsolid_detail::curveAt(cv, roots[i].toDouble(), st.posAfter, dX); }
        else { const V3 X = fromH(cv.back()); st.nodeAfter = nodeOfPoint(X); st.lamAfter = AlgReal(dot(dir, X)); st.posAfter = toD(X); }
        part.push_back(std::move(st));
      }
      if (!up) {  // walk it downward: the point after a stretch becomes the one before it
        std::vector<Stretch> rev;
        for (int i = m; i >= 0; --i) { Stretch st; st.sign = part[i].sign; if (i > 0) { st.nodeAfter = part[i - 1].nodeAfter; st.lamAfter = part[i - 1].lamAfter; st.posAfter = part[i - 1].posAfter; } else { const V3 X = fromH(cv.front()); st.nodeAfter = nodeOfPoint(X); st.lamAfter = AlgReal(dot(dir, X)); st.posAfter = toD(X); } rev.push_back(std::move(st)); }
        part = std::move(rev);
      }
      for (Stretch& st : part) ring.push_back(std::move(st));
    }
    const int N = (int)ring.size();
    for (int i = 0; i < N; ++i) {
      if (ring[i].sign == 0) throw Unsupported("the plane crosses a cap and contains part of its boundary");
      if (ring[i].sign != ring[(i + 1) % N].sign) evs.push_back({ring[i].lamAfter, ring[i].nodeAfter, ring[i].posAfter, i});
    }
    if (evs.size() % 2) throw PatchArrangeError("an odd number of crossings round a cap (internal error)");
    std::sort(evs.begin(), evs.end(), [](const Ev& a, const Ev& b) { return AlgReal::cmp(a.lam, b.lam) < 0; });
    for (size_t i = 0; i + 1 < evs.size(); i += 2) { edges.push_back({evs[i].node, evs[i + 1].node}); what.push_back({3, (int)c, (int)(i / 2)}); chordStep(evs[i].pos, evs[i + 1].pos, toD(cap.n)); }  // a straight chord: X x dX is constant along it
    // the pieces into which the chords cut the cap: stretches of the rim on one side, joined across each chord
    std::vector<int> ru(N); std::iota(ru.begin(), ru.end(), 0);
    auto rfind = [&](int x) { while (ru[x] != x) x = ru[x] = ru[ru[x]]; return x; };
    for (int i = 0; i < N; ++i) if (ring[i].sign == ring[(i + 1) % N].sign) ru[rfind(i)] = rfind((i + 1) % N);
    for (size_t i = 0; i + 1 < evs.size(); i += 2) for (int sg : {-1, 1}) {
      const int a = ring[evs[i].at].sign == sg ? evs[i].at : (evs[i].at + 1) % N, b = ring[evs[i + 1].at].sign == sg ? evs[i + 1].at : (evs[i + 1].at + 1) % N;
      ru[rfind(a)] = rfind(b);
    }
    for (int i = 0; i < N; ++i) if (rfind(i) == i) faceChi[ring[i].sign > 0] += 1;
    for (size_t i = 0; i + 1 < evs.size(); i += 2) addEdge({2, (int)c, (int)i, 0}, evs[i].node, evs[i + 1].node, 3);
  }
  // ---- count
  std::vector<int> deg(nodes, 0), uf(nodes); std::iota(uf.begin(), uf.end(), 0);
  auto find = [&](int x) { while (uf[x] != x) x = uf[x] = uf[uf[x]]; return x; };
  for (auto [a, b] : edges) { if (a < 0 || b < 0) throw PatchArrangeError("a piece of the outline ends in no vertex (internal error)"); ++deg[a]; ++deg[b]; uf[find(a)] = find(b); }
  R.sectionEdges = (int)edges.size(); R.sectionClosed = R.sectionSimple = true; R.sectionLoops = 0;
  for (int v = 0; v < nodes; ++v) { if (deg[v] == 0) continue; if (deg[v] % 2) R.sectionClosed = false; if (deg[v] != 2) R.sectionSimple = false; if (find(v) == v) ++R.sectionLoops; }
  if (!R.sectionClosed) R.sectionSimple = false;
  for (int sd = 0; sd < 2; ++sd) { R.sectionVecExtra[sd][0] = areaSplit[sd].x; R.sectionVecExtra[sd][1] = areaSplit[sd].y; R.sectionVecExtra[sd][2] = areaSplit[sd].z; }
  { std::map<int, int> loopOf;  // component -> its number, in the order of first appearance
    for (size_t i = 0; i < edges.size(); ++i) { const int r = find(edges[i].first); auto it = loopOf.find(r); if (it == loopOf.end()) it = loopOf.emplace(r, (int)loopOf.size()).first;
      R.outline.push_back({what[i][0], what[i][1], what[i][2], edges[i].first, edges[i].second, it->second}); } }
  {
    long long E[2] = {0, 0}, Eo = 0; std::set<int> V[2], Vo;
    for (const auto& [k, mask] : edgeMask) {
      const auto& ends = edgeEnds[k];
      for (int sd = 0; sd < 2; ++sd) if (mask & (1 << sd)) { ++E[sd]; V[sd].insert(ends.first); V[sd].insert(ends.second); }
      if (mask == 3) { ++Eo; Vo.insert(ends.first); Vo.insert(ends.second); }
    }
    R.chiBelow = faceChi[0] - E[0] + (long long)V[0].size(); R.chiAbove = faceChi[1] - E[1] + (long long)V[1].size(); R.outlineChi = (long long)Vo.size() - Eo;
    // the connected pieces of each part of the boundary: points joined by its edges and through its faces
    for (int sd = 0; sd < 2; ++sd) {
      std::vector<int> pu(nodes); std::iota(pu.begin(), pu.end(), 0);
      auto pfind = [&](int x) { while (pu[x] != x) x = pu[x] = pu[pu[x]]; return x; };
      for (const auto& [k, mask] : edgeMask) if (mask & (1 << sd)) { const auto& ends = edgeEnds[k]; pu[pfind(ends.first)] = pfind(ends.second); }
      for (const auto& [a, b] : faceJoin[sd]) pu[pfind(a)] = pfind(b);
      std::map<int, int> num; for (int v : V[sd]) { const int r = pfind(v); if (!num.count(r)) { const int id = (int)num.size(); num[r] = id; } }
      (sd ? R.partsAbove : R.partsBelow) = (int)num.size();
      for (OutlinePiece& o : R.outline) (sd ? o.partAbove : o.partBelow) = num.at(pfind(o.a));
    }
  }
  return areaVec;
}
}  // namespace ncut_detail

// Cuts the solid by the plane n.X = d. Throws BoolError("input") for a zero normal; PatchArrangeError where the
// arrangement on a patch cannot be built.
// `also`: extra planes whose cut curves are put into the arrangements as well. They change nothing in the result (the
// sides, the volumes, the outline as a set of curves); the outline's pieces are cut where an extra plane crosses them,
// and those points are marked (pointExtra). This is how a second plane, or a line in the section, is brought in.
inline PlaneSplit splitByPlane(const NurbsSolid& A, const V3& n, const Q& d, const std::vector<std::pair<V3, Q>>& also = {}) {
  using namespace ncut_detail;
  if (isZero(n)) throw BoolError("input", "splitByPlane: the normal is zero");
  PlaneSplit R; const SurfaceEq eq = equationOf(n, d);
  const Q nn = dot(n, n); const V3 x0q = n * (d / nn); const D3 X0 = toD(x0q);  // a point of the plane: the flux of X - X0 through the section is zero
  double flux[2] = {0, 0};  // [below, above]: the integral of (X - X0).dA over the part of the boundary on that side
  D3 vecArea[2] = {{0, 0, 0}, {0, 0, 0}};  // the vector area of the same parts
  bool any[2] = {false, false};
  // ---- patches
  for (size_t pi = 0; pi < A.patches.size(); ++pi) {
    const BezierPatch& p = A.patches[pi]; PatchSplit ps;
    const PatchChart ch = chartOf(p); const PatchCut cut = cutOnPatch(ch, eq);
    if (cut.onSurface) {
      // A face in the plane bounds the part that lies behind it (it adds nothing to the volume: X - X0 is in the plane).
      ps.inPlane = true; const PatchD pd0(p); D3 va{0, 0, 0};
      for (auto [gs, ws] : gauss()) for (auto [gt, wt] : gauss()) { D3 X, Xs, Xt; pd0.at(gs, gt, X, Xs, Xt); va = va + crossD(Xs, Xt) * (ws * wt); }
      va = va * (pi < A.flip.size() && A.flip[pi] ? -1.0 : 1.0);
      const int sd = dotD(va, toD(n)) > 0 ? 0 : 1; vecArea[sd] = vecArea[sd] + va;
      R.patches.push_back(std::move(ps)); continue;
    }
    ps.sideInPlane[0] = cut.side[2]; ps.sideInPlane[1] = cut.side[1]; ps.sideInPlane[2] = cut.side[3]; ps.sideInPlane[3] = cut.side[0];  // PatchCut numbers them s = 0, s = 1, t = 0, t = 1
    { std::vector<PatchCut> cuts{cut};  // the extra planes only refine the arrangement: more cells, more pieces, the same sides
      for (const auto& [en, ed] : also) { PatchCut ec = cutOnPatch(ch, equationOf(en, ed)); ps.extraEq.push_back(ec.raw); if (!ec.onSurface) cuts.push_back(std::move(ec)); }
      ps.cad = arrangeOnPatch(cuts); }
    const PatchD pd(p); const double sign = pi < A.flip.size() && A.flip[pi] ? -1 : 1;
    const int W = (int)ps.cad.walls.size();
    for (int s = 0; s + 1 < W; ++s) {
      const CadSlab& sl = ps.cad.slabs[s]; std::vector<int> sides;
      // the side of each cell, exactly: the sign of n.X - d in a rational point of the cell
      for (size_t g = 0; g + 1 < sl.order.size(); ++g) {
        const H4 h = p.evalH(sl.xs, sl.gapY(g));
        const int sg = (n[0] * h[0] + n[1] * h[1] + n[2] * h[2] - d * h[3]).sign();
        if (sg == 0) throw PatchArrangeError("a cell's sample point lies in the plane (internal error)");
        sides.push_back(sg); (sg < 0 ? ps.cellsBelow : ps.cellsAbove)++; any[sg > 0] = true;
      }
      // the flux through each cell: Gauss in x with the nodes pushed towards the walls (arcs may have vertical tangents
      // there, where the height behaves like a square root), Gauss in y between the two arcs
      const double a = ps.cad.walls[s].toDouble(), b = ps.cad.walls[s + 1].toDouble();
      const Q wallA = nquad_detail::wallRational(ps.cad.walls[s]), wallB = nquad_detail::wallRational(ps.cad.walls[s + 1]); double left = 0;
      const std::vector<double> got = nquad_detail::wallIntegrate(8, [&](double gu, double gc, std::vector<double>& out) {
        const Q xq = nquad_detail::slabNode(wallA, wallB, gu, gc);
        if (ps.cad.walls[s].cmp(xq) >= 0 || ps.cad.walls[s + 1].cmp(xq) <= 0) return;
        const std::vector<double> ys = arcHeights(ps.cad, sl, xq);
        for (size_t g = 0; g + 1 < ys.size(); ++g) {
          const double y0 = ys[g], y1 = ys[g + 1]; double f = 0;
          D3 va{0, 0, 0};
          for (int cj = 0; cj < 3; ++cj) for (auto [gt, wt] : gauss()) { D3 X, Xs, Xt; pd.at(xq.toDouble(), y0 + (y1 - y0) * (cj + gt) / 3, X, Xs, Xt); const D3 c = crossD(Xs, Xt); f += dotD(X - X0, c) * wt / 3; va = va + c * (wt / 3); }
          const int sd = sides[g] > 0; const double wv = sign * (y1 - y0) * (b - a);
          out[sd] += f * wv; out[2 + 3 * sd] += va.x * wv; out[3 + 3 * sd] += va.y * wv; out[4 + 3 * sd] += va.z * wv;
        }
      }, &left);
      if (left > 1e-6) throw Unsupported("splitByPlane: the volume did not converge on a patch (a cut that turns too sharply)");
      for (int sd = 0; sd < 2; ++sd) { flux[sd] += got[sd]; vecArea[sd] = vecArea[sd] + D3{got[2 + 3 * sd], got[3 + 3 * sd], got[4 + 3 * sd]}; }
      ps.side.push_back(std::move(sides));
    }
    R.patches.push_back(std::move(ps));
  }
  // ---- caps: the part of each cap on either side, from its boundary curves alone. With P0 on the cap's plane and on the
  // cutting plane, the chord along which the plane crosses the cap adds nothing to the integral of (X - P0) x dX.
  const std::vector<nsolid_detail::Edge> es = nsolid_detail::edgesOf(A);
  for (const NurbsSolid::Cap& c : A.caps) {
    const V3 dir = cross(c.n, n); const Q cc = dot(c.n, c.n);
    V3 p0 = c.n * (c.d / cc);  // a point of the cap's plane
    const bool parallel = isZero(dir);
    if (!parallel) {  // a point on both planes: p0 = a c.n + b n with (a, b) from the two equations
      const Q cn = dot(c.n, n), det = cc * nn - cn * cn;
      p0 = c.n * ((c.d * nn - d * cn) / det) + n * ((d * cc - c.d * cn) / det);
    }
    const D3 P0 = toD(p0);
    D3 area[2] = {{0, 0, 0}, {0, 0, 0}}; bool seen[2] = {false, false}; bool inPlane = parallel && dot(n, p0) == d;
    for (auto [pi, k] : c.edges) {
      const std::vector<H4> cv = nsolid_detail::reversed(es[4 * pi + k].c);  // in the cap's direction
      // g(s) = n.X - d along the edge, times the weight: a polynomial; its roots in (0, 1) split the edge
      const int deg = (int)cv.size() - 1; std::vector<Q> bern;
      for (const H4& h : cv) bern.push_back(n[0] * h[0] + n[1] * h[1] + n[2] * h[2] - d * h[3]);
      Poly g;  // Bernstein -> powers
      { std::vector<Q> pc(deg + 1); for (int a = 0; a <= deg; ++a) { Q sum; for (int i = 0; i <= a; ++i) { const Q term = nurbs_detail::binom(deg, a) * nurbs_detail::binom(a, i) * bern[i]; sum = ((a - i) % 2) ? sum - term : sum + term; } pc[a] = sum; } g = Poly(pc); }
      if (g.deg() < 0) continue;  // the edge lies in the plane: (X - P0) x dX is zero along it, or the cap is in the plane
      std::vector<AlgReal> cuts{AlgReal(Q(0))};
      if (g.deg() >= 1) for (const AlgReal& r : AlgReal::roots(g)) if (r.cmp(Q(0)) > 0 && r.cmp(Q(1)) < 0) cuts.push_back(r);
      cuts.push_back(AlgReal(Q(1)));
      for (size_t i = 0; i + 1 < cuts.size(); ++i) {
        const int sg = g.signAt(AlgReal::between(cuts[i], cuts[i + 1]));
        if (sg == 0) continue;
        const double a = cuts[i].toDouble(), b = cuts[i + 1].toDouble(); seen[sg > 0] = true;
        for (int ci = 0; ci < 4; ++ci) for (auto [gs, ws] : gauss()) { D3 X, dX; nsolid_detail::curveAt(cv, a + (b - a) * (ci + gs) / 4, X, dX); area[sg > 0] = area[sg > 0] + crossD(X - P0, dX) * (0.5 * ws * (b - a) / 4); }
      }
    }
    if (inPlane) {  // as for a patch in the plane: the cap bounds the part behind it
      D3 va{0, 0, 0};
      for (auto [pi, k] : c.edges) { const std::vector<H4> cv = nsolid_detail::reversed(es[4 * pi + k].c); for (int ci = 0; ci < 4; ++ci) for (auto [gs, ws] : gauss()) { D3 X, dX; nsolid_detail::curveAt(cv, (ci + gs) / 4, X, dX); va = va + crossD(X - P0, dX) * (0.5 * ws / 4); } }
      const int sd = dotD(va, toD(n)) > 0 ? 0 : 1; vecArea[sd] = vecArea[sd] + va;
      R.capSide.push_back(2); continue;
    }
    R.capSide.push_back(seen[0] && seen[1] ? 0 : seen[1] ? 1 : -1);
    for (int sd = 0; sd < 2; ++sd) { flux[sd] += dotD(P0 - X0, area[sd]); vecArea[sd] = vecArea[sd] + area[sd]; any[sd] = any[sd] || seen[sd]; }
  }
  R.volumeBelow = flux[0] / 3; R.volumeAbove = flux[1] / 3; R.cuts = any[0] && any[1];
  const D3 secArea = sectionOutline(A, n, d, R, also);  // the vector area of the section, directed along +n
  const D3 nd = toD(n); const double nl = std::sqrt(dotD(nd, nd));
  R.sectionArea = dotD(secArea, nd) / nl;
  const D3 cb = vecArea[0] + secArea, ca = vecArea[1] - secArea;  // the section closes the part below with normal +n, the part above with -n
  R.closureBelow = std::sqrt(dotD(cb, cb)); R.closureAbove = std::sqrt(dotD(ca, ca));
  return R;
}

}  // namespace geonel::exact
