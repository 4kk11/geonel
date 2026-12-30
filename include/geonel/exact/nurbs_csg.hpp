// nurbs_csg.hpp — Booleans of several free-form solids at once, from proved curves and proved common points
// (M5, N3: third step). This is how a result is used again: a result is "these solids, combined like this", and an
// operation on results is one arrangement of all the solids involved, evaluated by the combined formula.
//
// Solids S_0 .. S_{n-1}, closed, bounded by whole patches (caps become fans of flat patches: withoutCaps). On every
// patch the curves of all OTHER solids are drawn (intersectSurfaces), cut where two of them cross - a point on three
// surfaces, found and proved by triplePoints, and given to the tracing of each of the three curves through it so
// that all three know it as the same point. A patch is then a square cut by curves that end on its sides or cross
// each other: a planar map whose faces follow from combinatorial data only -
//   * the order of the points on the sides of the square (boxes that are apart),
//   * the order of the points along each curve (the order in which the tracing met them),
//   * at a crossing, which of the two curves turns left of the other (the sign of one number, with intervals).
// A curve that reaches no side of its patch (alone or through crossings) would make a face with a hole; the patch is
// split through it first, as in nurbs_boolean.hpp.
// Every face is inside or outside each other solid: beside a curve of that solid by the sign test of nurbs_boolean.hpp,
// handed on across seams and across the curves of the remaining solids; for a solid whose curves touch no face of a
// whole component of the boundary, by one exactly classified point. A face belongs to the result when the formula
// changes as one steps through it.
//
// An edge of a patch that lies in a flat patch of another solid, the solid crossing that plane along it, is a curve of
// its own kind (SsiCurve::seamOf): a chord of the flat patch, but for the two patches along the edge a piece of their
// seam. The faces beside it are inside or outside the other solid by the side of the plane they lie on (exact); that
// status is not handed across this piece of the seam; and the piece is one edge of the result for all four faces
// around it.
//
// A third solid's surface may cross such an edge inside the flat patch: the point on the three surfaces then lies on
// an edge of two patches. It is found as the crossing of the edge curve with the third patch (seamTriples), is a point
// of the edge's arc - a crossing of two chords in the flat patch - and the end of the third solid's curves on the two
// patches along the edge; in the third patch's map the curve with those two patches passes through it as one curve.
//
// Refused (Unsupported), never answered wrongly: what nurbs_ssi.hpp refuses, three surfaces through one point on an
// edge of a patch (other than the case above), four surfaces through one point, two curves that touch.
#pragma once
#include "nurbs_boolean.hpp"
#include <exception>

namespace geonel::exact {

struct CsgFace {
  int solid = 0, patch = 0; bool flipped = false;
  std::vector<std::array<double, 2>> polygon;  // its boundary, counter-clockwise in the patch's parameters
  std::vector<int> edges;                      // the edges along it, in order (numbers shared by the two faces of an edge)
  std::vector<int> first;                      // edges[i] starts at polygon[first[i]] and runs up to the start of the next one (as TrimFace::first)
  std::vector<std::array<int, 2>> ends;        // edges[i] runs from vertex ends[i][0] to vertex ends[i][1] (numbers shared by all faces)
  std::vector<char> onSide;                    // edges[i] is a piece of a side of the patch (1: a straight line in the parameters, from its first point to the next edge's) or of an intersection curve (0)
  std::vector<int> tail;                       // empty, or per edge: the number of polygon points after the end of edges[i] and before the start of the next edge -
                                               // points of a side of the patch that is a pole (the same point of space as the edge's end, other parameters)
  std::vector<signed char> side;               // (only in the table of all cells handed to a CsgPick) per solid: 1 the cell lies inside it, -1 outside, 2 / 3 flush with a
                                               // face of it (the outward normals agree / are opposite), 0 its own solid
};
struct NurbsCsg {
  std::vector<std::vector<BezierPatch>> patches;  // per solid, as used (some split)
  std::vector<std::vector<char>> flip;
  std::vector<CsgFace> faces;                     // the faces of the result (edges: numbers shared by the two faces of an edge)
  size_t V = 0, E = 0, F = 0, S = 0; bool closed = false; long long genus = -1; double volume = 0;
  int triples = 0, splits = 0;                    // points on three surfaces; patches split
};
// Another way to choose the faces than a formula in "inside solid i" (nurbs_trim.hpp: solids of which only a part of
// the boundary counts). A pick is handed every cell of the arrangement - every piece of every patch between the
// curves, as a CsgFace with `side` filled in, the edge numbers shared by all the cells along an edge (four along a
// curve of two solids, two along a piece of a seam) - and says of each: 0 no face of the result, +1 a face whose
// inside is its own solid's inside, -1 a face the other way round.
using CsgPick = std::function<std::vector<int>(const NurbsCsg& cells)>;

namespace ncsg_detail {
using namespace nbool_detail;

// denser points along a piece of a curve of two patches: between two samples, points pulled onto the curve (doubles)
inline std::vector<std::array<double, 4>> denser(const IPatch& IA, const IPatch& IB, const std::vector<std::array<double, 4>>& full, int sub0) {
  std::vector<std::array<double, 4>> out;
  for (size_t k = 0; k + 1 < full.size(); ++k) {
   // (as many points as before on a short step, more on a long one: a step is as long as its proof allowed, and the
   // polygon between the points is what the volume is measured with - at most 1 / 2048 of a patch between two points)
   double len = 0; for (int c = 0; c < 4; ++c) len = std::max(len, std::fabs(full[k + 1][c] - full[k][c]));
   const int sub = std::max(sub0, std::min(8 * sub0, (int)std::ceil(len * 2048)));
   for (int e = 0; e < sub; ++e) {
    std::array<double, 4> y; for (int c = 0; c < 4; ++c) y[c] = full[k][c] + (full[k + 1][c] - full[k][c]) * e / sub;
    if (e > 0) {
      int fix = 0; for (int c = 1; c < 4; ++c) if (std::fabs(full[k + 1][c] - full[k][c]) > std::fabs(full[k + 1][fix] - full[k][fix])) fix = c;
      for (int it = 0; it < 4; ++it) {
        Z X[4]; for (int c = 0; c < 4; ++c) X[c] = thin(y[c]);
        const FJ fj = evalF(IA, IB, X, 1); double Am[6][6], Cm[6][6]; int fr[3], m = 0; for (int c = 0; c < 4; ++c) if (c != fix) fr[m++] = c;
        for (int r = 0; r < 3; ++r) for (int c = 0; c < 3; ++c) Am[r][c] = mid(fj.J[r][fr[c]]);
        if (!invert(3, Am, Cm)) break;
        double big = 0; for (int r = 0; r < 3; ++r) { double d = 0; for (int c = 0; c < 3; ++c) d += Cm[r][c] * mid(fj.F[c]); y[fr[r]] -= d; big = std::max(big, std::fabs(d)); }
        if (big <= 1e-13) break;  // (there already: the steps square the distance)
      }
    }
    out.push_back(y);
   }
  }
  if (!full.empty()) out.push_back(full.back());
  return out;
}

// (capVariant: which point the fans of the caps with two edges get - withoutCaps. booleanMany, below.)
inline std::vector<NurbsCsg> booleanManyWith(const std::vector<NurbsSolid>& solids, const std::vector<std::function<bool(unsigned)>>& formulas, const SsiOptions& opt, int capVariant, const std::vector<CsgPick>* picks = nullptr) {
  const int nS = (int)solids.size();
  if (nS < 1 || nS > 16) throw Unsupported("booleanMany: between 1 and 16 solids");
  NurbsCsg R; std::vector<NurbsCsg> results; R.patches.resize(nS); R.flip.resize(nS);
  for (int s = 0; s < nS; ++s) { const NurbsSolid T = solids[s].caps.empty() ? solids[s] : withoutCaps(solids[s], capVariant); R.patches[s] = T.patches; R.flip[s].assign(T.patches.size(), 0); for (size_t i = 0; i < T.flip.size() && i < T.patches.size(); ++i) R.flip[s][i] = T.flip[i]; }

  // ---- An edge of a patch that lies in a flat patch of another solid, the solid crossing that plane along it (the
  // equator of an ellipsoid in the bottom of the body it stands in): nurbs_ssi.hpp gives it as a curve of its own kind
  // (SsiCurve::seamOf) when the patch meets the plane in that edge only. A patch that meets the plane again further in
  // is cut here first, beside the edge, as far as sideOnPlane proves the strip to be free of the plane.
  SsiOptions sopt = opt; sopt.edgeOnPlane = true;
  for (int guard = 0;; ++guard) {
    if (guard > 64) throw Unsupported("booleanMany: too many patches to cut beside edges that lie in flat faces of other solids");
    std::vector<std::vector<FlatPatch>> fl(nS); for (int s = 0; s < nS; ++s) for (const BezierPatch& p : R.patches[s]) fl[s].push_back(flatPatch(p));
    int cs = -1, cp = -1; bool alongS = true; Q value;
    for (int s = 0; s < nS && cs < 0; ++s) for (int o = 0; o < nS && cs < 0; ++o) if (o != s) for (int po = 0; po < (int)R.patches[o].size() && cs < 0; ++po) if (fl[o][po].flat)
      for (int p = 0; p < (int)R.patches[s].size() && cs < 0; ++p) if (seamStripCut(R.patches[s][p], R.patches[o][po], fl[o][po], alongS, value)) { cs = s; cp = p; }
    if (cs < 0) break;
    // (planCut plans a cut at a value of s: for one at a value of t the patch is handed to it with its two parameters exchanged)
    std::vector<BezierPatch> Ps = R.patches[cs]; if (!alongS) Ps[cp] = transposed(Ps[cp]);
    std::vector<Cut> plan = planCut(Ps, cp, value); plan[0].alongS = alongS;
    for (const Cut& c : plan) {
      const std::array<BezierPatch, 2> halves = c.alongS ? splitS(R.patches[cs][c.patch], c.value) : splitT(R.patches[cs][c.patch], c.value);
      R.patches[cs][c.patch] = halves[0]; R.patches[cs].push_back(halves[1]); R.flip[cs].push_back(R.flip[cs][c.patch]);
    }
    ++R.splits;
  }

  // A patch that holds a closed curve is cut through it, at a round value. That seam is this function's own choice,
  // and it can land on a special position (in the plane of a face of another solid, through a point on three
  // surfaces): what is refused after a cut is tried again with that cut at another value, a few times.
  struct LastSplit { bool have = false; std::vector<std::vector<BezierPatch>> patches; std::vector<std::vector<char>> flip; int splits = 0, solid = -1, patch = -1, attempt = 0; double lo = 0, hi = 0; bool alongS = true; } last;
  int retries = 0;
  // (alongS: the cut is at a value of the patch's first parameter; otherwise of its second - planCut plans a cut at a
  // value of s, and is handed the patch with its two parameters exchanged, as above)
  auto applySplit = [&](int solid, int patch, const Q& at, bool alongS) {
    std::vector<Cut> plan;
    if (alongS) plan = planCut(R.patches[solid], patch, at);
    else { std::vector<BezierPatch> Ps = R.patches[solid]; Ps[patch] = transposed(Ps[patch]); plan = planCut(Ps, patch, at); plan[0].alongS = false; }
    for (const Cut& c : plan) {
      const std::array<BezierPatch, 2> halves = c.alongS ? splitS(R.patches[solid][c.patch], c.value) : splitT(R.patches[solid][c.patch], c.value);
      R.patches[solid][c.patch] = halves[0]; R.patches[solid].push_back(halves[1]); R.flip[solid].push_back(R.flip[solid][c.patch]);
    }
    ++R.splits;
  };
  for (int round = 0;; ++round) {
    if (round > 40) throw Unsupported("booleanMany: too many patches hold closed curves");
    try {
    std::vector<int> nP(nS); for (int s = 0; s < nS; ++s) nP[s] = (int)R.patches[s].size();

    // ---- the points on three surfaces, each handed to the three pairs of patches through it
    // A point on an edge of a patch is refused by triplePoints - except here: the edge lies in a flat patch of the second
    // solid (the curve of those two IS the edge) and the third solid's surface crosses it there. The point is then the
    // crossing of the edge curve with the third patch (seamTriples: proved, and all of them). Such a point has
    //   us, ut: which of the three is the patch with the edge (the strip) and which the third;
    //   k: the side of the strip; p2, k2, same: the patch across the edge, its side, and whether the two run it the same way;
    //   x2: the point in the parameters of the patch across; uniq: the box in which the root "edge on third patch" is the only one.
    // It is a node of the edge's arc (for the flat patch: a crossing of two chords), and the end of the third solid's
    // curves on the two patches along the edge.
    struct Tri { int s[3], p[3]; TriplePoint pt; int us = -1, ut = -1, k = 0, p2 = -1, k2 = 0; bool same = true; Iv x2[2]; Z uniq[4]; };
    std::vector<Tri> tris;
    std::set<std::array<int, 6>> seamDone;
    auto turned = [](const Z& z) { return Z{lower(1.0 - z.hi), upper(1.0 - z.lo)}; };
    auto seamTriple = [&](const int sol[3], const int pat[3]) {
      for (int u = 0; u < 3; ++u) for (int w = u + 1; w < 3; ++w) {
        const BezierPatch& Pu = R.patches[sol[u]][pat[u]]; const BezierPatch& Pw = R.patches[sol[w]][pat[w]];
        const FlatPatch fu = flatPatch(Pu), fw = flatPatch(Pw); if (!fu.flat && !fw.flat) continue;
        SeamCand cd; if (!seamFind(Pu, Pw, fu, fw, {}, cd) || cd.arcs.empty()) continue;
        const int us = cd.role ? w : u, ufl = cd.role ? u : w, ut = 3 - u - w;
        const BezierPatch& S = R.patches[sol[us]][pat[us]]; const std::vector<H4> c = nsolid_detail::side(S, cd.k);
        int p2 = -1, k2 = -1; bool same = false;
        for (int j = 0; j < nP[sol[us]] && p2 < 0; ++j) for (int kk = 0; kk < 4; ++kk) {
          if (j == pat[us] && kk == cd.k) continue;
          const std::vector<H4> d = nsolid_detail::side(R.patches[sol[us]][j], kk); if (nsolid_detail::isPoint(d)) continue;
          if (nsolid_detail::sameCurve(c, d)) { p2 = j; k2 = kk; same = true; break; }
          if (nsolid_detail::sameCurve(c, nsolid_detail::reversed(d))) { p2 = j; k2 = kk; same = false; break; }
        }
        if (p2 < 0) throw Unsupported("booleanMany: a patch edge without a partner (the solid is not closed)");
        if (!seamDone.insert({sol[us], std::min(4 * pat[us] + cd.k, 4 * p2 + k2), sol[ufl], pat[ufl], sol[ut], pat[ut]}).second) return true;  // (found from the patch across already)
        const int k = cd.k, aP = k % 2 == 0 ? 0 : 1, aP2 = k2 % 2 == 0 ? 0 : 1;
        for (const SeamTriple& st : seamTriples(S, k, R.patches[sol[ufl]][pat[ufl]], cd.role ? fu : fw, cd.arcs, R.patches[sol[ut]][pat[ut]], opt)) {
          Tri T; for (int a = 0; a < 3; ++a) { T.s[a] = sol[a]; T.p[a] = pat[a]; }
          T.us = us; T.ut = ut; T.k = k; T.p2 = p2; T.k2 = k2; T.same = same;
          for (int cc = 0; cc < 2; ++cc) {
            T.pt.x[2 * us + cc] = T.pt.unique[2 * us + cc] = Iv{st.xs[cc].lo, st.xs[cc].hi}; T.pt.x[2 * ufl + cc] = T.pt.unique[2 * ufl + cc] = Iv{st.xf[cc].lo, st.xf[cc].hi};
            T.pt.x[2 * ut + cc] = T.pt.unique[2 * ut + cc] = Iv{st.xt[cc].lo, st.xt[cc].hi}; T.uniq[cc] = st.us[cc]; T.uniq[2 + cc] = st.ut[cc];
          }
          // the same point in the parameters of the patch across the edge: the edge's own parameter is the same, or runs the other way
          const Z tau = k < 2 ? st.xs[aP] : turned(st.xs[aP]), tau2 = same ? tau : turned(tau), al2 = k2 < 2 ? tau2 : turned(tau2);
          T.x2[aP2] = Iv{al2.lo, al2.hi}; const double e2 = (k2 == 1 || k2 == 2) ? 1.0 : 0.0; T.x2[1 - aP2] = Iv{e2, e2};
          tris.push_back(T);
        }
        return true;
      }
      return false;
    };
    // ---- Three flat patches (flatQuad) of three solids: their common point is the point of three planes, a rational
    // point, and where it lies on each of the three (inside, on a side, in a corner) is known by exact signs
    // (flatTriple). No search, and no Tri: such a point is named by the rational point itself (EXACT + pointId), and
    // every curve of two flat patches that passes through it strictly inside gets it as a node (below, extras); where
    // it is an end of a curve it is a node already, with the same rational point. A patch's map then joins whatever
    // meets in one rational point inside it (below, the crossings).
    std::map<V3, int, V3Less> pointNo;
    auto pointId = [&](const V3& X) { const auto it = pointNo.find(X); if (it != pointNo.end()) return it->second; const int k = (int)pointNo.size(); pointNo.emplace(X, k); return k; };
    const int EXACT = 1 << 20;
    std::vector<std::vector<FlatQuad>> fqs(nS); std::vector<std::vector<std::array<double, 6>>> bxs(nS);
    for (int s = 0; s < nS; ++s) for (const BezierPatch& bp : R.patches[s]) {
      fqs[s].push_back(flatQuad(bp, flatPatch(bp)));
      std::array<double, 6> bx{1e300, 1e300, 1e300, -1e300, -1e300, -1e300};
      for (const H4& c : bp.h) { const double w = c[3].toDouble(); for (int k = 0; k < 3; ++k) { const double x = c[k].toDouble() / w, m = 1e-9 * (1 + std::fabs(x)); bx[(size_t)k] = std::min(bx[(size_t)k], x - m); bx[(size_t)k + 3] = std::max(bx[(size_t)k + 3], x + m); } }
      bxs[s].push_back(bx);
    }
    struct FlatPt { V3 Y; FlatEnd on[2]; };
    std::map<std::array<int, 4>, std::vector<FlatPt>> flatPts;  // {solid, patch, solid, patch} (the first solid the smaller) -> the points of flat patches of third solids on both
    auto addFlatPt = [&](int s1, int p1, const FlatEnd& on1, int s2, int p2, const FlatEnd& on2, const V3& Y) {
      std::vector<FlatPt>& v = flatPts[{s1, p1, s2, p2}]; for (const FlatPt& e : v) if (cmpV(e.Y, Y) == 0) return;
      v.push_back(FlatPt{Y, {on1, on2}});
    };
    for (int i = 0; i < nS; ++i) for (int j = i + 1; j < nS; ++j) for (int k = j + 1; k < nS; ++k)
      for (int p = 0; p < nP[i]; ++p) for (int q = 0; q < nP[j]; ++q) for (int x = 0; x < nP[k]; ++x) {
        if (fqs[i][p].ok && fqs[j][q].ok && fqs[k][x].ok) {
          const std::array<double, 6> &b0 = bxs[i][p], &b1 = bxs[j][q], &b2 = bxs[k][x]; bool apartB = false;
          for (int c = 0; c < 3; ++c) if (std::max(b0[(size_t)c], std::max(b1[(size_t)c], b2[(size_t)c])) > std::min(b0[(size_t)c + 3], std::min(b1[(size_t)c + 3], b2[(size_t)c + 3]))) apartB = true;
          if (apartB) continue;  // (a patch lies in the box of its corners: no point in common)
          const FlatTriple ft = flatTriple(fqs[i][p], fqs[j][q], fqs[k][x]);
          if (!ft.cuts.empty()) {
            // Two curves run on one another in a patch's map (kind 3), or edges and curves do along an edge (kind 0). Every end of one of the three pieces of the line is a
            // node of each curve it lies strictly inside: the two curves are then cut at the same points, and the
            // pieces that are one segment are found as such in the map (below: strands on one another).
            const FlatQuad* T3[3] = {&fqs[i][p], &fqs[j][q], &fqs[k][x]}; const int ss[3] = {i, j, k}, pp[3] = {p, q, x};
            for (const V3& Y : ft.cuts) { FlatEnd on[3]; for (int u = 0; u < 3; ++u) on[u] = flatLocate(*T3[u], Y);
              for (int u = 0; u < 3; ++u) for (int w = u + 1; w < 3; ++w) if (on[u].on >= 0 && on[w].on >= 0) addFlatPt(ss[u], pp[u], on[u], ss[w], pp[w], on[w], Y); }
            continue;
          }
          if (ft.kind == 1) { addFlatPt(i, p, ft.on[0], j, q, ft.on[1], ft.Y); addFlatPt(i, p, ft.on[0], k, x, ft.on[2], ft.Y); addFlatPt(j, q, ft.on[1], k, x, ft.on[2], ft.Y); }
          continue;
        }
        try { for (const TriplePoint& t : triplePoints(R.patches[i][p], R.patches[j][q], R.patches[k][x], opt)) { Tri T; T.s[0] = i; T.s[1] = j; T.s[2] = k; T.p[0] = p; T.p[1] = q; T.p[2] = x; T.pt = t; tris.push_back(T); } }
        catch (const Unsupported&) { const int sol[3] = {i, j, k}, pat[3] = {p, q, x}; if (!seamTriple(sol, pat)) throw; }  // (refused: a point on an edge, perhaps of this kind)
      }
    R.triples = (int)tris.size();

    // ---- the curves of every two solids
    std::vector<std::vector<SurfaceIntersection>> I(nS, std::vector<SurfaceIntersection>(nS));
    for (int i = 0; i < nS; ++i) for (int j = i + 1; j < nS; ++j) {
      I[i][j] = intersectSurfaces(R.patches[i], R.patches[j], sopt, [&](int a, int b) {
        std::vector<SsiNode> ex;
        for (size_t t = 0; t < tris.size(); ++t) {
          const Tri& T = tris[t]; int ui = -1, uj = -1; bool ai = false, aj = false;  // (ai, aj: it is the patch across the edge)
          for (int u = 0; u < 3; ++u) {
            if (T.s[u] == i && (T.p[u] == a || (u == T.us && T.p2 == a))) { ui = u; ai = T.p[u] != a; }
            if (T.s[u] == j && (T.p[u] == b || (u == T.us && T.p2 == b))) { uj = u; aj = T.p[u] != b; }
          }
          if (ui < 0 || uj < 0) continue;
          if (T.us >= 0 && ((ui == T.us && uj == T.ut) || (ui == T.ut && uj == T.us))) continue;  // (the third solid's curve ends on the edge there: a node of its own, matched below)
          SsiNode n; n.kind = 2; n.coord = (int)t;
          for (int c = 0; c < 2; ++c) {
            if (ai) n.x[c] = n.unique[c] = T.x2[c]; else { n.x[c] = T.pt.x[2 * ui + c]; n.unique[c] = T.pt.unique[2 * ui + c]; }
            if (aj) n.x[2 + c] = n.unique[2 + c] = T.x2[c]; else { n.x[2 + c] = T.pt.x[2 * uj + c]; n.unique[2 + c] = T.pt.unique[2 * uj + c]; }
          }
          ex.push_back(n);
        }
        // (two flat patches: the points of flat patches of third solids strictly inside their segment - inside both
        // patches - or, where an edge of one lies in the other, strictly inside that edge and inside the other patch)
        if (fqs[i][a].ok && fqs[j][b].ok) { const auto it = flatPts.find({i, a, j, b}); if (it != flatPts.end()) for (const FlatPt& fp : it->second) {
          bool give = fp.on[0].on == 8 && fp.on[1].on == 8;
          for (int w = 0; w < 2 && !give; ++w) {
            const int on = fp.on[w].on; if (on < 0 || on >= 4 || fp.on[1 - w].on != 8) continue;
            const FlatQuad& S = w ? fqs[j][b] : fqs[i][a]; const FlatQuad& F = w ? fqs[i][a] : fqs[j][b];
            if ((dot(F.n, S.c[on]) - F.d).sign() == 0 && (dot(F.n, S.c[(on + 1) % 4]) - F.d).sign() == 0) give = true;
          }
          if (!give) continue;
          SsiNode n; n.kind = 2; n.exact = true; n.X = fp.Y; n.coord = EXACT + pointId(fp.Y); n.onP = fp.on[0].on; n.onQ = fp.on[1].on;
          flatParams(fqs[i][a], fp.Y, fp.on[0], n.x); flatParams(fqs[j][b], fp.Y, fp.on[1], n.x + 2); for (int c = 0; c < 4; ++c) n.unique[c] = n.x[c];
          ex.push_back(n);
        } }
        return ex;
      });
      for (const SurfaceCurve& c : I[i][j].curves) if (!c.closed && !c.junction) throw Unsupported("booleanMany: a curve between two boundaries ends (a boundary is not closed)");
    }
    auto pi = [&](int s, int o, int ps, int po) -> const PatchIntersection& { return s < o ? I[s][o].pairs[ps][po] : I[o][s].pairs[po][ps]; };
    // A third surface through an edge that lies in a flat patch: the third solid's curve on each of the two patches
    // along the edge ends there, in a node found by the search of that pair - a root of the same system "the edge on
    // the third patch" as the point (for the patch across: the same system in the edge's parameter turned round), so
    // it is that point as soon as its box lies in the box in which the point is the only root.
    std::map<std::array<int, 5>, int> seamTriNode;  // {i, j, a, b, node} (i < j) -> the point
    for (size_t t = 0; t < tris.size(); ++t) {
      const Tri& T = tris[t]; if (T.us < 0) continue;
      const int ss = T.s[T.us], sx = T.s[T.ut], px = T.p[T.ut], aP = T.k % 2 == 0 ? 0 : 1;
      for (int which = 0; which < 2; ++which) {
        const int ps = which ? T.p2 : T.p[T.us], kk = which ? T.k2 : T.k, base = ss < sx ? 0 : 2, ob = 2 - base;
        const PatchIntersection& J = pi(ss, sx, ps, px);
        const int fc = base + (kk % 2 == 0 ? 1 : 0), fside = (kk == 1 || kk == 2) ? 1 : 0, ac = base + (kk % 2 == 0 ? 0 : 1); int hit = -1;
        for (int m = 0; m < (int)J.nodes.size(); ++m) {
          const SsiNode& nd = J.nodes[m]; if (nd.kind != 0 || nd.coord != fc || nd.side != fside || nd.coord2 >= 0) continue;
          Z al = zOf(nd.x[ac]);
          if (which) { const Z tau2 = kk < 2 ? al : turned(al), tau = T.same ? tau2 : turned(tau2); al = T.k < 2 ? tau : turned(tau); }
          if (!within(al, T.uniq[aP]) || !within(zOf(nd.x[ob]), T.uniq[2]) || !within(zOf(nd.x[ob + 1]), T.uniq[3])) continue;
          if (hit >= 0) throw BoolError("internal", "booleanMany: two ends of curves in a box with one point of an edge on a third surface");
          hit = m;
        }
        if (hit < 0) throw Unsupported("booleanMany: a third solid's surface crosses an edge that lies in a flat face of another solid, and its curve on a patch along the edge could not be matched to that point");
        seamTriNode[{std::min(ss, sx), std::max(ss, sx), ss < sx ? ps : px, ss < sx ? px : ps, hit}] = (int)t;
      }
    }
    auto triOfNode = [&](int s, int o, int ps, int po, int node) { const auto it = seamTriNode.find({std::min(s, o), std::max(s, o), s < o ? ps : po, s < o ? po : ps, node}); return it == seamTriNode.end() ? -1 : it->second; };
    // curves along seams (an edge of a patch on another solid's surface) are found with both patches at the seam: the ends of the one that is not used
    std::set<std::array<int, 5>> shadowNode;  // {i, j, a, b, node}, i < j
    for (int i = 0; i < nS; ++i) for (int j = i + 1; j < nS; ++j) for (int a = 0; a < nP[i]; ++a) for (int b = 0; b < nP[j]; ++b) for (int c = 0; c < (int)I[i][j].pairs[a][b].curves.size(); ++c)
      if (I[i][j].shadow[a][b][c]) for (int n : I[i][j].pairs[a][b].curves[c].nodes) shadowNode.insert({i, j, a, b, n});

    // ---- vertices: corners, points on seams (with their mates), points on three surfaces
    std::map<std::array<int, 5>, int> vid; std::vector<int> uf;
    auto find = [&](int v) { while (uf[v] != v) v = uf[v] = uf[uf[v]]; return v; };
    auto idOf = [&](const std::array<int, 5>& k) { const auto it = vid.find(k); if (it != vid.end()) return it->second; const int v = (int)uf.size(); uf.push_back(v); vid[k] = v; return v; };
    // (a point on three surfaces by its number; one named by its rational point is that point's vertex)
    auto triVertex = [&](int tid) { const int v = idOf({2, tid, 0, 0, 0}); if (tid >= EXACT) uf[find(v)] = find(idOf({4, tid - EXACT, 0, 0, 0})); return find(v); };
    auto nodeId = [&](int i, int j, int a, int b, int n) {  // of pairs[a][b] of I[i][j] (i < j)
      const SsiNode& nd = I[i][j].pairs[a][b].nodes[n];
      if (nd.kind == 2) return triVertex(nd.coord);
      const int v = idOf({1, i * nS + j, a, b, n}); const auto& m = I[i][j].mate[a][b][n];
      if (m[0] >= 0) uf[find(v)] = find(idOf({1, i * nS + j, m[0], m[1], m[2]}));
      return find(v);
    };
    // (the nodes of two flat patches are rational points: the same point is the same vertex, whichever pairs found it - pointId, above)
    for (int s = 0; s < nS; ++s) {
      auto corner = [&](int p, int k) -> const H4& { const BezierPatch& q = R.patches[s][p]; return q.at((k == 1 || k == 2) ? q.du : 0, (k >= 2) ? q.dv : 0); };
      for (int p = 0; p < nP[s]; ++p) for (int k = 0; k < 4; ++k) idOf({0, s, p, k, 0});
      for (int p = 0; p < nP[s]; ++p) for (int k = 0; k < 4; ++k) for (int p2 = p; p2 < nP[s]; ++p2) for (int k2 = 0; k2 < 4; ++k2)
        if ((p2 > p || k2 > k) && nsolid_detail::samePoint(corner(p, k), corner(p2, k2))) uf[find(idOf({0, s, p, k, 0}))] = find(idOf({0, s, p2, k2, 0}));
    }
    for (int i = 0; i < nS; ++i) for (int j = i + 1; j < nS; ++j) for (int a = 0; a < nP[i]; ++a) for (int b = 0; b < nP[j]; ++b) for (int n = 0; n < (int)I[i][j].pairs[a][b].nodes.size(); ++n) {
      const SsiNode& nd = I[i][j].pairs[a][b].nodes[n]; if (nd.kind == 1) continue;
      const int v = nodeId(i, j, a, b, n);
      { const auto st = seamTriNode.find({i, j, a, b, n}); if (st != seamTriNode.end()) uf[find(v)] = triVertex(st->second); }  // (the end of a third solid's curve on an edge in a flat face: that point)
      // a corner of a patch on another solid's boundary: the point of the curve there is that corner's vertex
      // (the same crossing of the same two seams, in whichever pairs: one vertex. Where the rims of two flush faces cross, three curves end in it.)
      if (nd.kind == 0 && nd.cross >= 0) uf[find(v)] = find(idOf({3, i * nS + j, nd.cross, 0, 0}));
      // (an end of a curve in a pole of a patch that lies in a flat patch of the other solid - blownUp: the pole's vertex)
      { const auto pn = I[i][j].poleNode.find({a, b, n}); if (pn != I[i][j].poleNode.end()) uf[find(v)] = find(idOf({0, pn->second / 4 ? j : i, pn->second / 4 ? b : a, pn->second % 4, 0})); }
      if (nd.kind == 0 && nd.exact) {  // (two flat patches: the rational point itself, and the corners of the two patches it lies in)
        uf[find(v)] = find(idOf({4, pointId(nd.X), 0, 0, 0}));
        if (nd.onP >= 4 && nd.onP < 8) uf[find(v)] = find(idOf({0, i, a, nd.onP - 4, 0}));
        if (nd.onQ >= 4 && nd.onQ < 8) uf[find(v)] = find(idOf({0, j, b, nd.onQ - 4, 0}));
      }
      // (a vertex of one solid on an edge of the other - rimPair: the corner of the patch whose edge runs there (-5), or the corner of the flat patch the edge passes through (-6))
      if (nd.kind == 0 && nd.seamEnd && (nd.cross == -5 || nd.cross == -6 || nd.cross == -7)) {
        for (int w = 0; w < 2; ++w) {  // (-7: both - a corner on a corner)
          if (nd.cross == -5 && w == 1) continue; if (nd.cross == -6 && w == 0) continue;
          const bool first = w == 0 ? nd.coord2 < 2 : nd.coord < 2; const int o0 = first ? 0 : 2, cu = nd.x[o0].lo > 0.5, cv = nd.x[o0 + 1].lo > 0.5;
          uf[find(v)] = find(idOf({0, first ? i : j, first ? a : b, cv ? (cu ? 2 : 3) : (cu ? 1 : 0), 0}));
        }
      }
      if (nd.kind == 0 && nd.cross == -2) { const bool first = nd.coord < 2; const int cu = nd.coord % 2 == 0 ? nd.side : nd.side2, cv = nd.coord % 2 == 0 ? nd.side2 : nd.side; uf[find(v)] = find(idOf({0, first ? i : j, first ? a : b, cv ? (cu ? 2 : 3) : (cu ? 1 : 0), 0})); }
      // (an end of an edge that lies in a flat patch, on a side of that patch: likewise that corner; its two coordinates are exact in x)
      if (nd.kind == 0 && nd.seam != 0 && nd.cross == -3) { const bool first = nd.coord < 2; const int o0 = first ? 0 : 2, cu = nd.x[o0].lo > 0.5, cv = nd.x[o0 + 1].lo > 0.5; uf[find(v)] = find(idOf({0, first ? i : j, first ? a : b, cv ? (cu ? 2 : 3) : (cu ? 1 : 0), 0})); }
    }

    // (the two finds of a curve along a seam: their ends are the same points)
    for (int i = 0; i < nS; ++i) for (int j = i + 1; j < nS; ++j) for (int a = 0; a < nP[i]; ++a) for (int b = 0; b < nP[j]; ++b) for (int c = 0; c < (int)I[i][j].pairs[a][b].curves.size(); ++c) {
      const std::array<int, 4>& tw = I[i][j].twin[a][b][c]; if (tw[0] < 0) continue;
      const SsiCurve& c1 = I[i][j].pairs[a][b].curves[c]; const SsiCurve& c2 = I[i][j].pairs[tw[0]][tw[1]].curves[tw[2]];
      for (int e = 0; e < 2; ++e) { const int n1 = e ? c1.nodes.back() : c1.nodes.front(), n2 = (e != 0) != (tw[3] != 0) ? c2.nodes.back() : c2.nodes.front(); const int v1 = nodeId(i, j, a, b, n1), v2 = nodeId(i, j, tw[0], tw[1], n2); uf[find(v1)] = find(v2); }
    }

    // ---- seams of each solid
    struct SideInfo { int seam = -1; bool point = false; int matePatch = -1, mateSide = -1; bool mateSame = false; };  // (mate: the patch and side across the seam; same: the two edges run the same way)
    std::vector<std::vector<std::array<SideInfo, 4>>> sideInfo(nS);
    for (int s = 0; s < nS; ++s) {
      const int n = nP[s]; sideInfo[s].resize(n);
      std::vector<std::vector<H4>> c; for (const BezierPatch& p : R.patches[s]) for (int k = 0; k < 4; ++k) c.push_back(nsolid_detail::side(p, k));
      for (int i = 0; i < 4 * n; ++i) {
        SideInfo& si = sideInfo[s][i / 4][i % 4]; si.point = nsolid_detail::isPoint(c[i]); if (si.point) continue;
        int mate = -1;
        for (int j = 0; j < 4 * n; ++j) if (j != i && !nsolid_detail::isPoint(c[j]) && (nsolid_detail::sameCurve(c[i], c[j]) || nsolid_detail::sameCurve(c[i], nsolid_detail::reversed(c[j])))) { if (mate >= 0) throw Unsupported("booleanMany: an edge shared by more than two patches"); mate = j; }
        if (mate < 0) throw Unsupported("booleanMany: a patch edge without a partner (the solid is not closed)");
        si.seam = std::min(i, mate); si.matePatch = mate / 4; si.mateSide = mate % 4; si.mateSame = nsolid_detail::sameCurve(c[i], c[mate]);
      }
    }
    // ---- Edges of two solids that lie on one another: corners that coincide (one vertex), and seams that overlap along
    // a piece - two straight edges on one line, or the very same edge (the same control points). All exact: rational
    // points. The ends of the overlap are corners of one edge inside the other: vertices on that edge's patches
    // (ringExtra). Between its ends the piece is one edge of the result whichever solid's faces lie along it
    // (coincide -> the alias of the edge numbers, below). No curve runs there: the pairs of patches along such edges
    // have none (flush faces, or "along the border" in nurbs_ssi.hpp). Curved edges that overlap only in part are not found
    // here - the pairs along them are refused before this matters.
    struct RingExtra { int side; Z tau; int vertex; };
    struct Coincide { int o, seamO, vLo, vHi; int po = -1, ko = -1; };  // (po, ko: the other solid's patch and side)
    std::vector<std::vector<std::vector<RingExtra>>> ringExtra(nS); std::vector<std::vector<std::array<std::vector<Coincide>, 4>>> coincide(nS);
    for (int s = 0; s < nS; ++s) { ringExtra[s].resize(nP[s]); coincide[s].resize(nP[s]); }
    {
      auto cornerH = [&](int s, int p, int k) -> const H4& { const BezierPatch& q = R.patches[s][p]; return q.at((k == 1 || k == 2) ? q.du : 0, (k >= 2) ? q.dv : 0); };
      auto near3 = [](const H4& a, const H4& b) { for (int c = 0; c < 3; ++c) { const double x = a[c].toDouble() / a[3].toDouble(), y = b[c].toDouble() / b[3].toDouble(); if (std::fabs(x - y) > 1e-6 * (1 + std::fabs(x))) return false; } return true; };  // (a sieve before the exact comparison)
      std::vector<std::vector<std::array<std::vector<H4>, 4>>> sides(nS);
      for (int s = 0; s < nS; ++s) { sides[s].resize(nP[s]); for (int p = 0; p < nP[s]; ++p) for (int k = 0; k < 4; ++k) sides[s][p][k] = nsolid_detail::side(R.patches[s][p], k); }
      for (int s = 0; s < nS; ++s) for (int o = s + 1; o < nS; ++o) for (int p = 0; p < nP[s]; ++p) for (int po = 0; po < nP[o]; ++po) {
        for (int k = 0; k < 4; ++k) for (int ko = 0; ko < 4; ++ko) {
          if (sideInfo[s][p][k].point || sideInfo[o][po][ko].point) continue;
          const std::vector<H4>& cA = sides[s][p][k]; const std::vector<H4>& cB = sides[o][po][ko];
          if (cA.size() != cB.size()) continue;
          if (cA.size() != 2 && !(near3(cA.front(), cB.front()) && near3(cA.back(), cB.back())) && !(near3(cA.front(), cB.back()) && near3(cA.back(), cB.front()))) continue;  // (a sieve: not the same edge)
          // The overlap, and which corners its two ends are: {0: this edge's start, 1: its end, 2: the other's start, 3: its end}.
          // A corner of one edge strictly inside the other is a vertex there, at that edge's own parameter.
          const bool same = nsolid_detail::sameCurve(cA, cB), turned = !same && nsolid_detail::sameCurve(cA, nsolid_detail::reversed(cB));
          int endLo = 0, endHi = 1;
          auto vertexOf = [&](int e) { return e < 2 ? idOf({0, s, p, e == 0 ? k : (k + 1) % 4, 0}) : idOf({0, o, po, e == 2 ? ko : (ko + 1) % 4, 0}); };
          if (!same && !turned) {
            if (cA.size() != 2 || cB.size() != 2) continue;
            { double a[2][3], b[2][3]; for (int e = 0; e < 2; ++e) for (int c = 0; c < 3; ++c) { a[e][c] = cA[(size_t)e][c].toDouble() / cA[(size_t)e][3].toDouble(); b[e][c] = cB[(size_t)e][c].toDouble() / cB[(size_t)e][3].toDouble(); }
              bool off = false;  // (a sieve: clearly not on one line)
              for (int e = 0; e < 2 && !off; ++e) { const double d[3] = {a[1][0] - a[0][0], a[1][1] - a[0][1], a[1][2] - a[0][2]}, w[3] = {b[e][0] - a[0][0], b[e][1] - a[0][1], b[e][2] - a[0][2]};
                const double cx = d[1] * w[2] - d[2] * w[1], cy = d[2] * w[0] - d[0] * w[2], cz = d[0] * w[1] - d[1] * w[0], sc = (std::fabs(d[0]) + std::fabs(d[1]) + std::fabs(d[2])) * (std::fabs(w[0]) + std::fabs(w[1]) + std::fabs(w[2]));
                if (std::fabs(cx) + std::fabs(cy) + std::fabs(cz) > 1e-6 * (sc + 1e-300)) off = true; }
              if (off) continue; }
            const V3 a0 = fromH(cA[0]), a1 = fromH(cA[1]), b0 = fromH(cB[0]), b1 = fromH(cB[1]), d = a1 - a0;
            if (!isZero(cross(d, b0 - a0)) || !isZero(cross(d, b1 - a0))) continue;
            // along the line, as a fraction of this edge's length: this edge from 0 to 1, the other from tb0 to tb1
            const Q dd = dot(d, d), tb0 = dot(b0 - a0, d) / dd, tb1 = dot(b1 - a0, d) / dd;
            const bool up = tb0 < tb1; const Q bl = up ? tb0 : tb1, bh = up ? tb1 : tb0;
            const Q lo = Q(0) < bl ? bl : Q(0), hi = bh < Q(1) ? bh : Q(1);
            if (!(lo < hi)) continue;  // (apart, or only a point in common)
            endLo = Q(0) < bl ? (up ? 2 : 3) : 0; endHi = bh < Q(1) ? (up ? 3 : 2) : 1;
            // an edge's own parameter of the point at the fraction t of its length (the two weights may differ)
            auto tauOf = [](const Q& t, const std::vector<H4>& c) { return t * c[0][3] / (c[1][3] * (Q(1) - t) + t * c[0][3]); };
            const Q ends[2] = {lo, hi}; const int endKind[2] = {endLo, endHi};
            for (int e = 0; e < 2; ++e) {
              if (endKind[e] >= 2) { const Q tau = tauOf(ends[e], cA); ringExtra[s][p].push_back({k, Z{tau.lo, tau.hi}, vertexOf(endKind[e])}); }
              else { const Q f = (ends[e] - tb0) / (tb1 - tb0); if (Q(0) < f && f < Q(1)) { const Q tau = tauOf(f, cB); ringExtra[o][po].push_back({ko, Z{tau.lo, tau.hi}, vertexOf(endKind[e])}); } }
            }
          }
          const int vLo = vertexOf(endLo), vHi = vertexOf(endHi);
          // (the ends of the overlap are rational points: the same vertex as whatever curve of flat patches ends there -
          // a third solid's corner in the same point of the edge was a second vertex in one place of a side)
          for (const int e : {endLo, endHi}) { const V3 X = fromH(e < 2 ? cornerH(s, p, e == 0 ? k : (k + 1) % 4) : cornerH(o, po, e == 2 ? ko : (ko + 1) % 4)); const int pv = idOf({4, pointId(X), 0, 0, 0}); uf[find(vertexOf(e))] = find(pv); }
          // (an end of the overlap that is a corner of both edges: one vertex. Only here - corners of two solids that
          // merely touch in a point stay two vertices.)
          for (int e = 0; e < 2; ++e) for (int f = 2; f < 4; ++f) if (nsolid_detail::samePoint(cornerH(s, p, e == 0 ? k : (k + 1) % 4), cornerH(o, po, f == 2 ? ko : (ko + 1) % 4))) uf[find(vertexOf(e))] = find(vertexOf(f));
          coincide[s][p][k].push_back({o, sideInfo[o][po][ko].seam, vLo, vHi, po, ko});
          coincide[o][po][ko].push_back({s, sideInfo[s][p][k].seam, vLo, vHi, p, k});
        }
      }
    }
    std::vector<std::vector<IPatch>> prep(nS); for (int s = 0; s < nS; ++s) for (const BezierPatch& p : R.patches[s]) prep[s].push_back(prepare(p));
    // (the patch p of solid s as its pair with the patch po of solid o was solved: itself, or blown up at a pole that
    // lies in the other, flat patch - nssi_detail::blownUp. The directions and normals at the nodes of that pair, and
    // the points of its curves, are asked of these.)
    auto usedPatch = [&](int s, int p, int o, int po) -> const BezierPatch& { return s < o ? I[s][o].usedA(R.patches[s], p, po) : I[o][s].usedB(R.patches[s], po, p); };
    std::map<std::array<int, 4>, IPatch> blownPrep;
    for (int i = 0; i < nS; ++i) for (int j = i + 1; j < nS; ++j) for (const auto& kv : I[i][j].blown) { blownPrep[{i, kv.first.first, j, kv.first.second}] = prepare(kv.second[0]); blownPrep[{j, kv.first.second, i, kv.first.first}] = prepare(kv.second[1]); }
    auto usedPrep = [&](int s, int p, int o, int po) -> const IPatch& { const auto it = blownPrep.find({s, p, o, po}); return it == blownPrep.end() ? prep[s][p] : it->second; };

    // ---- the pieces of seams that are curves between two solids: {solid, seam, vertex, vertex} -> {the other solid, then the curve used for it: i, j, a, b, curve}
    // (A rim of a flush face may carry points of third solids' flat patches (kind 2, two flat patches): it is then
    // several pieces of the seam, one from each node to the next. arcOf's last number, and keyOfArc's: the place of the
    // piece's first node in the curve's list of nodes.)
    std::map<std::array<int, 4>, std::vector<int>> arcMore;
    std::map<std::array<int, 4>, std::array<int, 7>> arcOf; std::map<std::array<int, 6>, std::array<int, 4>> keyOfArc;  // {i, j, a, b, curve, first node of the piece} of a curve that is used -> its piece of seam
    for (int i = 0; i < nS; ++i) for (int j = i + 1; j < nS; ++j) for (int a = 0; a < nP[i]; ++a) for (int b = 0; b < nP[j]; ++b) for (int c = 0; c < (int)I[i][j].pairs[a][b].curves.size(); ++c) {
      const SsiCurve& cv = I[i][j].pairs[a][b].curves[c]; if (cv.seam < 0) continue;
      const int coord = cv.seam / 2, sd = coord % 2 == 0 ? (cv.seam % 2 ? 1 : 3) : (cv.seam % 2 ? 2 : 0), own = coord < 2 ? i : j, p = coord < 2 ? a : b, oth = coord < 2 ? j : i;
      const SideInfo& si = sideInfo[own][p][sd]; if (si.point) throw Unsupported("booleanMany: a curve along a side of a patch that is a point");
      const std::array<int, 4>& tw = I[i][j].twin[a][b][c]; const bool sh = I[i][j].shadow[a][b][c] != 0;
      std::vector<int> stops; for (int g = 0; g < (int)cv.nodes.size(); ++g) if (I[i][j].pairs[a][b].nodes[cv.nodes[g]].kind != 1) stops.push_back(g);
      if (stops.size() < 2) throw BoolError("internal", "booleanMany: a curve along a seam without its ends");
      if (stops.size() > 2 && (sh || tw[0] >= 0 || !cv.dense)) throw Unsupported("booleanMany: the surface of a third solid crosses a curve that runs along a seam (not yet, but for the rim of a flush flat face)");
      for (size_t g = 0; g + 1 < stops.size(); ++g) {
        const int v0 = nodeId(i, j, a, b, cv.nodes[(size_t)stops[g]]), v1 = nodeId(i, j, a, b, cv.nodes[(size_t)stops[g + 1]]);
        if (v0 == v1) throw Unsupported("booleanMany: a curve along a seam that closes on itself");
        const std::array<int, 4> k{own, si.seam, std::min(v0, v1), std::max(v0, v1)};
        const std::array<int, 7> owner{oth, i, j, sh ? tw[0] : a, sh ? tw[1] : b, sh ? tw[2] : c, stops[g]};
        // (one piece of a seam may be the rim of flush faces of two other solids at once - both in that plane: the
        // first curve stands for the piece, the others are remembered - arcMore - and the edge takes even points)
        const auto it = arcOf.find(k);
        if (it != arcOf.end() && it->second != owner) { if (it->second[0] == owner[0] || !cv.dense) throw Unsupported("booleanMany: two curves along one piece of a seam"); arcMore[k].push_back(owner[0]); }
        else arcOf[k] = owner;
        if (!sh) keyOfArc[{i, j, a, b, c, stops[g]}] = k;
      }
    }

    // ---- per patch: the planar map
    struct RingPt { bool corner = false; int side = 0; Z tau{0, 0}; int vertex = -1; double st[2] = {0, 0}; int strand = -1; std::vector<int> rest; /* more curves that end here (several curves in one point of a side: the first to turn into coming along the ring is `strand`, then these in their order) */ };
    struct Piece { int o, po, curve, from, to, step; };                  // nodes from .. to (indices into the curve's node list, from < to or from > to) of the curve of this patch with patch po of solid o
    // (into, layers: two curves of this flat patch with flat patches of two other solids that run on one another - one
    // segment between two rational points - are one strand of the map: `into` >= 0: this one is carried by that strand
    // and is no strand of its own; layers: the strands this one carries, {strand, 1: it runs the other way})
    struct Strand { int v0 = -1, v1 = -1; int ring0 = -1, ring1 = -1; int x0 = -1, x1 = -1, slot0 = -1, slot1 = -1; std::vector<Piece> pieces; int other = -1; bool leftInside = false;
                    int into = -1; std::vector<std::array<int, 2>> layers;
                   
                    int onSide = 0, onStatus = 0; };  // onSide: +1 / -1: the face on the left / right lies in a flat face of the other solid (flush); onStatus: 2 the two outward normals agree, 3 they are opposite
    struct Cross { int vertex; std::vector<int> out; };            // a crossing: the strands leaving it (four; any number where curves of flat patches meet in a rational point), counter-clockwise (strand * 2 + (0: it starts here, 1: it ends here))
    struct Face { int solid, patch; std::vector<std::array<int, 2>> items; /* {0, ring index} or {1 + strand, 0 forward / 1 backward} */ std::vector<int> status; };
    std::vector<Face> faces;
    // segSeam[i]: the piece of a side from ring point i to the next lies in a flat face of another solid (an edge in a
    // flat patch: SsiCurve::seamOf) - {that solid, +1 / -1: this patch is inside / outside it beside that piece, the number of samples of the chord along it}
    // (also: by the two rational points of a segment, the names of edges of other solids that touch this patch along
    // it - no chord, no strand; where a piece of a curve of this patch is that segment, it is the same edge)
    struct PatchMap { std::vector<RingPt> ring; std::vector<Strand> strands; std::vector<Cross> crosses; std::vector<std::vector<std::array<int, 3>>> segSeam; std::map<std::array<int, 2>, std::vector<std::array<int, 5>>> also; };
    std::vector<std::vector<PatchMap>> maps(nS);
    std::map<std::array<int, 3>, std::array<int, 2>> strandFaces;   // {solid, patch, strand} -> faces on its left, forward and backward
    int splitSolid = -1, splitPatch = -1; Q splitAt; double splitLo = 0, splitHi = 0; bool splitAlongS = true;

    // The points of every patch's ring first (all patches), then the maps: a point on a side is a vertex for the
    // patch across that side too, whether or not a curve ends there on its side (below).
    struct RingData {
      std::vector<RingPt> pts; std::vector<std::array<int, 3>> keyOf;
      std::map<int, std::vector<std::array<int, 3>>> key2;  // more curves that end in the same point of the ring (index into pts -> {o, po, node} of each)
      // (edges in flat patches) seamPt: {o, po, node} of a curve that is a side of this patch -> its point (index into pts);
      // crossPt: {o, EdgeCross::id, side} -> the point where that crossing of two seams lies on this patch's side; bySeam: points made for such curves
      std::map<std::array<int, 3>, int> seamPt, crossPt; std::set<int> bySeam;
    };
    std::vector<std::vector<RingData>> ringData(nS);
    for (int s = 0; s < nS; ++s) {
      ringData[s].resize(nP[s]);
      for (int p = 0; p < nP[s]; ++p) {
        RingData& RD = ringData[s][p];
        std::vector<RingPt>& pts = RD.pts; std::vector<std::array<int, 3>>& keyOf = RD.keyOf; std::map<int, std::vector<std::array<int, 3>>>& key2 = RD.key2;
        std::map<std::array<int, 3>, int>& seamPt = RD.seamPt; std::map<std::array<int, 3>, int>& crossPt = RD.crossPt; std::set<int>& bySeam = RD.bySeam;
        // a curve that ends in corner kc of this patch: the corner is its point (two curves may end in one corner)
        auto cornerKey = [&](int kc, const std::array<int, 3>& k) {
          if (keyOf[(size_t)kc][0] < 0) keyOf[(size_t)kc] = k; else key2[kc].push_back(k);  // (any number: they are put in order where they leave - attach, below - or refused there)
        };
        for (int k = 0; k < 4; ++k) { RingPt c; c.corner = true; c.side = k; c.tau = thin(0.0); c.vertex = find(idOf({0, s, p, k, 0})); c.st[0] = (k == 1 || k == 2) ? 1 : 0; c.st[1] = k >= 2 ? 1 : 0; pts.push_back(c); keyOf.push_back({-1, -1, -1}); }
        for (int o = 0; o < nS; ++o) if (o != s) for (int po = 0; po < nP[o]; ++po) {
          const PatchIntersection& J = pi(s, o, p, po); const int base = s < o ? 0 : 2;
          for (int m = 0; m < (int)J.nodes.size(); ++m) {
            const SsiNode& nd = J.nodes[m]; if (nd.kind != 0) continue;
            bool vertexOnly = false;  // the end of a curve along a seam of THIS solid: a vertex on the side, no strand starts there
            if (nd.seamEnd) {
              if ((nd.coord2 >= 2) == (base == 2)) { if (nd.cross == -2 || nd.cross == -5 || nd.cross == -7) continue; vertexOnly = true; }  // (at a corner: the corner is the vertex)
              else if (nd.cross == -6 || nd.cross == -7) {  // (a rim of the other solid's flush face that ends in a corner of this patch)
                const int cu = nd.x[base].lo > 0.5, cv = nd.x[base + 1].lo > 0.5, kc = cv ? (cu ? 2 : 3) : (cu ? 1 : 0);
                cornerKey(kc, {o, po, m}); continue;
              }
              else if (shadowNode.count({std::min(s, o), std::max(s, o), s < o ? p : po, s < o ? po : p, m})) continue;  // the double of a curve along a seam of the other solid
            }
            if (nd.seam != 0) {
              // An end of a curve that is a side of one of the two patches. For that patch it is a point of its ring
              // (a corner, or the point where the side crosses a seam of the other solid - the same point as the end of
              // the ordinary curve that arrives there, if one does), but no chord ends in it. For the other, flat patch
              // it is the end of a chord like any other (below) - once: the copy of the patch across the side is passed over.
              const bool mine = (nd.coord >= 2) == (base == 2);
              if (!mine && nd.seam == 2) continue;
              if (mine) {
                if (nd.x[base].lo == nd.x[base].hi && nd.x[base + 1].lo == nd.x[base + 1].hi) { const int cu = nd.x[base].lo > 0.5, cv = nd.x[base + 1].lo > 0.5; seamPt[{o, po, m}] = cv ? (cu ? 2 : 3) : (cu ? 1 : 0); continue; }
                if (nd.cross < 0 && nd.cross != -10) throw BoolError("internal", "booleanMany: an end of an edge in a flat patch that is neither a corner nor a crossing of two seams");
                RingPt q; const int c = nd.coord % 2; q.side = c == 0 ? (nd.side ? 1 : 3) : (nd.side ? 2 : 0);
                const Iv& fr = nd.x[base + (c == 0 ? 1 : 0)];
                q.tau = q.side < 2 ? Z{fr.lo, fr.hi} : Z{lower(1.0 - fr.hi), upper(1.0 - fr.lo)};
                if (!(q.tau.lo > 0 && q.tau.hi < 1)) throw Unsupported("booleanMany: a curve passes through a corner of a patch");
                q.vertex = s < o ? nodeId(s, o, p, po, m) : nodeId(o, s, po, p, m);
                q.st[0] = 0.5 * (nd.x[base].lo + nd.x[base].hi); q.st[1] = 0.5 * (nd.x[base + 1].lo + nd.x[base + 1].hi);
                if (nd.cross == -10) {  // (two flat patches: the edge leaves the flat patch through a corner of it - that corner is a vertex on this side)
                  int at = -1; for (size_t i = 4; i < pts.size(); ++i) if (pts[i].side == q.side && pts[i].vertex == q.vertex) at = (int)i;
                  if (at < 0) { at = (int)pts.size(); pts.push_back(q); keyOf.push_back({-1, -1, -1}); }
                  seamPt[{o, po, m}] = at; continue;
                }
                const std::array<int, 3> ck{o, nd.cross, q.side}; const auto it = crossPt.find(ck);
                if (it != crossPt.end()) { if (pts[it->second].vertex != q.vertex) throw BoolError("internal", "booleanMany: one crossing of two seams, two vertices"); seamPt[{o, po, m}] = it->second; continue; }
                // (the point may be there already, as the end of a third solid's curve in the same rational point of this side)
                { int at = -1; if (nd.exact) for (size_t i = 4; i < pts.size(); ++i) if (pts[i].side == q.side && pts[i].vertex == q.vertex) at = (int)i;
                  if (at >= 0) { crossPt[ck] = at; seamPt[{o, po, m}] = at; continue; } }
                crossPt[ck] = (int)pts.size(); bySeam.insert((int)pts.size()); seamPt[{o, po, m}] = (int)pts.size(); pts.push_back(q); keyOf.push_back({-1, -1, -1}); continue;
              }
            }
            // (two flat patches, a corner of one on a side or in a corner of the other: for the patch with the corner the
            // corner is the point; for the other it is a point of the side, below)
            if (nd.exact && !nd.seamEnd && (nd.cross == -8 || nd.cross == -9 || nd.cross == -10 || nd.cross == -11)) { const int on = base == 0 ? nd.onP : nd.onQ; if (on >= 4 && on < 8) { cornerKey(on - 4, {o, po, m}); continue; } }
            int fc = -1, fs = 0; if ((nd.coord >= 2) == (base == 2)) { fc = nd.coord; fs = nd.side; } else if (nd.coord2 >= 0 && (nd.coord2 >= 2) == (base == 2)) { fc = nd.coord2; fs = nd.side2; }
            if (fc < 0) continue;
            if (nd.cross == -2) {  // the curve ends in a corner of this patch: the corner itself is the point
              const int cu = nd.coord % 2 == 0 ? nd.side : nd.side2, cv = nd.coord % 2 == 0 ? nd.side2 : nd.side, kc = cv ? (cu ? 2 : 3) : (cu ? 1 : 0);
              cornerKey(kc, {o, po, m}); continue;
            }
            RingPt q; const int c = fc % 2; q.side = c == 0 ? (fs ? 1 : 3) : (fs ? 2 : 0);
            const Iv& fr = nd.x[base + (c == 0 ? 1 : 0)];
            q.tau = q.side < 2 ? Z{fr.lo, fr.hi} : Z{lower(1.0 - fr.hi), upper(1.0 - fr.lo)};
            if (!(q.tau.lo > 0 && q.tau.hi < 1)) throw Unsupported("booleanMany: a curve passes through a corner of a patch");
            // (a pole: only where it lies in the other, flat patch and the pair was solved with this patch blown up there -
            // the curve then ends on that side as on any other, and the point is the pole's vertex)
            if (sideInfo[s][p][q.side].point && !(s < o ? I[s][o].poleNode.count({p, po, m}) : I[o][s].poleNode.count({po, p, m}))) throw Unsupported("booleanMany: a curve passes through a pole of a patch");
            q.vertex = s < o ? nodeId(s, o, p, po, m) : nodeId(o, s, po, p, m);
            q.st[0] = 0.5 * (nd.x[base].lo + nd.x[base].hi); q.st[1] = 0.5 * (nd.x[base + 1].lo + nd.x[base + 1].hi);
            bool newCross = false; const std::array<int, 3> ckOf{o, nd.cross, q.side};
            if (!vertexOnly && nd.cross >= 0) {  // (the point may be there already, made for an edge of this patch that lies in a flat patch and ends in this crossing)
              const std::array<int, 3> ck{o, nd.cross, q.side}; const auto it = crossPt.find(ck);
              if (it != crossPt.end() && bySeam.count(it->second) && keyOf[it->second][0] < 0) { if (pts[it->second].vertex != q.vertex) throw BoolError("internal", "booleanMany: one crossing of two seams, two vertices"); keyOf[it->second] = {o, po, m}; continue; }
              newCross = it == crossPt.end();  // (its place is noted where the point is made or found, below: a development version noted the next free place here, and a point that turned out to be there already left it pointing at whatever was made next)
            }
            // (one point found more than once - where a curve along a seam ends and another goes on: one point, the one with a curve)
            { int same = -1; for (size_t i = 4; i < pts.size(); ++i) if (pts[i].side == q.side && pts[i].vertex == q.vertex && (vertexOnly || keyOf[i][0] < 0)) same = (int)i;
              if (same >= 0) { if (newCross) crossPt[ckOf] = same; if (!vertexOnly && keyOf[(size_t)same][0] < 0) keyOf[(size_t)same] = {o, po, m}; continue; } }
            // (a second curve that ends in the same crossing of two seams - the two patches along an edge of the other solid
            // both cut this patch from that point, the edge only touching the next face: one point, two curves)
            // (two flat patches: any number of curves that end in one rational point of the side)
            if (!vertexOnly && (nd.cross >= 0 || nd.cross == -5 || nd.cross == -8 || nd.cross == -3 || nd.exact)) { int twoAt = -1; for (size_t i = 4; i < pts.size(); ++i) if (pts[i].side == q.side && pts[i].vertex == q.vertex && keyOf[i][0] >= 0 && (nd.exact || !key2.count((int)i))) twoAt = (int)i;
              if (twoAt >= 0) { if (newCross) crossPt[ckOf] = twoAt; key2[twoAt].push_back({o, po, m}); continue; } }
            if (newCross) crossPt[ckOf] = (int)pts.size();
            pts.push_back(q); keyOf.push_back(vertexOnly ? std::array<int, 3>{-1, -1, -1} : std::array<int, 3>{o, po, m});
          }
          // (the rim of a flush face along a side of this patch, with points of third solids' flat patches on it: each is a
          // vertex on this side, whether or not a curve of the third solid ends there on this patch - its edge may only
          // touch this patch in that point, and its curves start from there in the flat face the rim lies in)
          for (const SsiCurve& cv : J.curves) {
            if (cv.seam < 0 || (cv.seam / 2 >= 2) != (base == 2) || cv.nodes.size() <= 2) continue;
            const int c = (cv.seam / 2) % 2, sd = c == 0 ? (cv.seam % 2 ? 1 : 3) : (cv.seam % 2 ? 2 : 0);
            for (size_t g = 1; g + 1 < cv.nodes.size(); ++g) {
              const SsiNode& nd = J.nodes[cv.nodes[g]]; if (nd.kind != 2 || !nd.exact) continue;
              RingPt q; q.side = sd; const Iv& fr = nd.x[base + (c == 0 ? 1 : 0)];
              q.tau = sd < 2 ? Z{fr.lo, fr.hi} : Z{lower(1.0 - fr.hi), upper(1.0 - fr.lo)};
              if (!(q.tau.lo > 0 && q.tau.hi < 1)) throw BoolError("internal", "booleanMany: a point inside the rim of a flush face that is not inside the side");
              q.vertex = triVertex(nd.coord); q.st[0] = 0.5 * (nd.x[base].lo + nd.x[base].hi); q.st[1] = 0.5 * (nd.x[base + 1].lo + nd.x[base + 1].hi);
              bool there = false; for (size_t i = 4; i < pts.size(); ++i) if (pts[i].side == q.side && pts[i].vertex == q.vertex) there = true;
              if (!there) { pts.push_back(q); keyOf.push_back({-1, -1, -1}); }
            }
          }
        }
        // (flush faces) A seam of this solid, between this flat patch and its neighbour, is crossed by a seam of another
        // solid whose patch lies in this patch's plane. The crossing was found with the neighbour only (this patch and
        // the other one have no curve); it is a vertex on this patch's side all the same.
        for (int k = 0; k < 4; ++k) {
          const SideInfo& si = sideInfo[s][p][k]; if (si.point || si.matePatch < 0) continue;
          for (int o = 0; o < nS; ++o) if (o != s) for (int po = 0; po < nP[o]; ++po) {
            if ((s < o ? I[s][o].coplanar[p][po] : I[o][s].coplanar[po][p]) == 0) continue;
            const PatchIntersection& J = pi(s, o, si.matePatch, po); const int base = s < o ? 0 : 2;
            for (int m = 0; m < (int)J.nodes.size(); ++m) {
              const SsiNode& nd = J.nodes[m]; if (nd.kind != 0 || !nd.seamEnd || nd.cross == -2 || nd.cross == -5 || nd.cross == -7 || nd.coord2 < 0 || (nd.coord2 >= 2) != (base == 2)) continue;
              const int c2 = nd.coord2 % 2, sdM = c2 == 0 ? (nd.side2 ? 1 : 3) : (nd.side2 ? 2 : 0); if (sdM != si.mateSide) continue;
              const Iv& fr = nd.x[base + (c2 == 0 ? 1 : 0)];
              Z tau = sdM < 2 ? Z{fr.lo, fr.hi} : Z{lower(1.0 - fr.hi), upper(1.0 - fr.lo)}; if (!si.mateSame) tau = Z{lower(1.0 - tau.hi), upper(1.0 - tau.lo)};
              if (!(tau.lo > 0 && tau.hi < 1)) throw Unsupported("booleanMany: a curve passes through a corner of a patch");
              RingPt q; q.side = k; q.tau = tau; q.vertex = s < o ? nodeId(s, o, si.matePatch, po, m) : nodeId(o, s, po, si.matePatch, m);
              const double t = 0.5 * (tau.lo + tau.hi); q.st[0] = k == 0 ? t : k == 1 ? 1 : k == 2 ? 1 - t : 0; q.st[1] = k == 0 ? 0 : k == 1 ? t : k == 2 ? 1 : 1 - t;
              bool there = false; for (size_t i = 4; i < pts.size(); ++i) if (pts[i].side == q.side && pts[i].vertex == q.vertex) there = true;
              if (!there) { pts.push_back(q); keyOf.push_back({-1, -1, -1}); }
            }
          }
        }
        // (edges of another solid along this patch's sides: the corners of those edges that lie inside a side are vertices on it)
        for (const RingExtra& x : ringExtra[s][p]) {
          RingPt q; q.side = x.side; q.tau = x.tau; q.vertex = find(x.vertex); const int k = x.side; const double t = 0.5 * (x.tau.lo + x.tau.hi);
          if (!(q.tau.lo > 0 && q.tau.hi < 1)) throw BoolError("internal", "booleanMany: the end of an overlap of two edges is not inside the edge");
          q.st[0] = k == 0 ? t : k == 1 ? 1 : k == 2 ? 1 - t : 0; q.st[1] = k == 0 ? 0 : k == 1 ? t : k == 2 ? 1 : 1 - t;
          bool there = false; for (size_t i = 4; i < pts.size(); ++i) if (pts[i].side == q.side && pts[i].vertex == q.vertex) there = true;
          if (!there) { pts.push_back(q); keyOf.push_back({-1, -1, -1}); }
        }
      }
    }
    // Edges of two solids on one another: a rational point that is a vertex on the one edge and lies inside the other
    // is a vertex there as well (a third solid's curve may end on the one solid's side only - the other's face there
    // lying in the third solid's plane: the two edges were then cut differently, and the result did not close).
    { std::map<int, V3> pointOf; for (const auto& kv : pointNo) pointOf[find(idOf({4, kv.second, 0, 0, 0}))] = kv.first;
      for (int s = 0; s < nS; ++s) for (int p = 0; p < nP[s]; ++p) {
        const size_t n0 = ringData[s][p].pts.size();
        for (size_t i = 4; i < n0; ++i) {
          const RingPt u = ringData[s][p].pts[i]; const auto px = pointOf.find(find(u.vertex)); if (px == pointOf.end()) continue;
          for (const Coincide& cc : coincide[s][p][u.side]) {
            const std::vector<H4> cB = nsolid_detail::side(R.patches[cc.o][cc.po], cc.ko); if (cB.size() != 2) continue;
            const V3 b0 = fromH(cB[0]), b1 = fromH(cB[1]), d = b1 - b0; if (!isZero(cross(d, px->second - b0))) continue;
            const Q t = dot(px->second - b0, d) / dot(d, d); if (!(Q(0) < t && t < Q(1))) continue;
            const Q tau = t * cB[0][3] / (cB[1][3] * (Q(1) - t) + t * cB[0][3]);
            std::vector<RingPt>& other = ringData[cc.o][cc.po].pts;
            bool there = false; for (size_t j = 4; j < other.size(); ++j) if (other[j].side == cc.ko && find(other[j].vertex) == find(u.vertex)) there = true;
            if (there) continue;
            RingPt q; q.side = cc.ko; q.tau = Z{tau.lo, tau.hi}; q.vertex = u.vertex; const int k = cc.ko; const double tm = 0.5 * (q.tau.lo + q.tau.hi);
            q.st[0] = k == 0 ? tm : k == 1 ? 1 : k == 2 ? 1 - tm : 0; q.st[1] = k == 0 ? 0 : k == 1 ? tm : k == 2 ? 1 : 1 - tm;
            other.push_back(q); ringData[cc.o][cc.po].keyOf.push_back({-1, -1, -1});
          }
        }
      } }
    // A point on a side of a patch is a vertex of the patch across that side as well. Where the two patches both have a
    // curve ending there they both know it (the same vertex: the mate of the node, the same crossing, the same rational
    // point). Where only one has - a corner of another solid on this edge, from which a curve runs into one of the two
    // patches only - the other gets the point too, with no curve.
    for (int s = 0; s < nS; ++s) for (int p = 0; p < nP[s]; ++p) {
      const size_t n0 = ringData[s][p].pts.size();
      for (size_t i = 4; i < n0; ++i) {
        const RingPt u = ringData[s][p].pts[i]; const SideInfo& si = sideInfo[s][p][u.side]; if (si.point || si.matePatch < 0) continue;
        std::vector<RingPt>& other = ringData[s][si.matePatch].pts; const int k = si.mateSide;
        bool there = false; for (size_t j = 4; j < other.size(); ++j) if (other[j].side == k && find(other[j].vertex) == find(u.vertex)) there = true;
        if (there) continue;
        RingPt q; q.side = k; q.tau = si.mateSame ? u.tau : Z{lower(1.0 - u.tau.hi), upper(1.0 - u.tau.lo)}; q.vertex = u.vertex; const double t = 0.5 * (q.tau.lo + q.tau.hi);
        q.st[0] = k == 0 ? t : k == 1 ? 1 : k == 2 ? 1 - t : 0; q.st[1] = k == 0 ? 0 : k == 1 ? t : k == 2 ? 1 : 1 - t;
        other.push_back(q); ringData[s][si.matePatch].keyOf.push_back({-1, -1, -1});
      }
    }
    for (int s = 0; s < nS && splitSolid < 0; ++s) {
      maps[s].resize(nP[s]);
      for (int p = 0; p < nP[s] && splitSolid < 0; ++p) {
        PatchMap& M = maps[s][p];
        RingData& RD = ringData[s][p];
        std::vector<RingPt>& pts = RD.pts; std::vector<std::array<int, 3>>& keyOf = RD.keyOf; std::map<int, std::vector<std::array<int, 3>>>& key2 = RD.key2;
        std::map<std::array<int, 3>, int>& seamPt = RD.seamPt; std::map<std::array<int, 3>, int>& crossPt = RD.crossPt; std::set<int>& bySeam = RD.bySeam;
        (void)crossPt; (void)bySeam;
        std::map<std::array<int, 4>, int> ringKey;  // {o, po, node} -> index (after sorting)
        std::vector<int> order(pts.size()); for (size_t i = 0; i < pts.size(); ++i) order[i] = (int)i;
        std::sort(order.begin(), order.end(), [&](int i, int j) { if (pts[i].side != pts[j].side) return pts[i].side < pts[j].side; return pts[i].tau.hi < pts[j].tau.lo; });
        for (size_t i = 0; i + 1 < order.size(); ++i) { const RingPt& u = pts[order[i]]; const RingPt& v = pts[order[i + 1]]; if (u.side == v.side && !(u.tau.hi < v.tau.lo)) throw Unsupported("booleanMany: two points on a side of a patch cannot be told apart"); }
        for (size_t i = 0; i < order.size(); ++i) { M.ring.push_back(pts[order[i]]); const auto& k = keyOf[order[i]]; if (k[0] >= 0) ringKey[{k[0], k[1], k[2], 0}] = (int)i; const auto k2 = key2.find((int)order[i]); if (k2 != key2.end()) for (const auto& kk : k2->second) ringKey[{kk[0], kk[1], kk[2], 0}] = (int)i; }
        const int m = (int)M.ring.size();
        // the pieces of this patch's sides that lie in flat faces of other solids
        M.segSeam.assign(m, {});
        { std::vector<int> posOf(pts.size()); for (size_t i = 0; i < order.size(); ++i) posOf[order[i]] = (int)i;
          for (int o = 0; o < nS; ++o) if (o != s) for (int po = 0; po < nP[o]; ++po) {
            const PatchIntersection& J = pi(s, o, p, po);
            for (const SsiCurve& cv : J.curves) {
              if (cv.seamOf < 0 || (cv.seamOf == 0) != (s < o)) continue;
              const auto f0 = seamPt.find({o, po, cv.nodes.front()}), f1 = seamPt.find({o, po, cv.nodes.back()});
              if (f0 == seamPt.end() || f1 == seamPt.end()) throw BoolError("internal", "booleanMany: an edge in a flat patch without its ends");
              const int i0 = posOf[f0->second], i1 = posOf[f1->second];
              // The ends follow each other on the ring, with exactly the arc's points on three surfaces between them (where
              // a third solid's surface crosses the edge: the ends of its curves on this patch), in the arc's order.
              // Anything else that ends on the side between them is refused.
              const int nMid = (int)cv.nodes.size() - 2; int from = -1; bool rev = false;
              if ((i0 + nMid + 1) % m == i1) from = i0; else if ((i1 + nMid + 1) % m == i0) { from = i1; rev = true; }
              if (from < 0) throw Unsupported("booleanMany: a curve ends on an edge of a patch where that edge lies in a flat face of another solid");
              for (int g = 0; g <= nMid; ++g) {
                const int seg = (from + g) % m;
                // (the piece of the arc from node lo to node lo + 1, in the arc's own order)
                const int lo = rev ? nMid - g : g;
                if (g > 0) { const SsiNode& md = J.nodes[cv.nodes[(size_t)(rev ? lo + 1 : lo)]]; if (md.kind != 2 || M.ring[seg].vertex != triVertex(md.coord)) throw Unsupported("booleanMany: a curve ends on an edge of a patch where that edge lies in a flat face of another solid"); }
                if (M.ring[seg].side != cv.seamSide) throw BoolError("internal", "booleanMany: an edge in a flat patch on the wrong side of its patch");
                for (const auto& e : M.segSeam[seg]) if (e[0] == o) throw BoolError("internal", "booleanMany: an edge in two flat patches of one solid at once");
                // beside the edge this patch lies on the side of the flat patch its own normal X_s x X_t points to (seamSign > 0)
                // or on the other; that normal points out of solid o unless the patch is flipped
                const bool outside = (cv.seamSign > 0) != (R.flip[o][po] != 0);
                M.segSeam[seg].push_back({o, outside ? -1 : 1, cv.nodeSample[(size_t)lo + 1] - cv.nodeSample[(size_t)lo]});
              }
            }
          } }

        // the strands: from every ring point and every crossing, along the curve, through turning points and the other solid's seams, to the next ring point or crossing
        std::map<int, int> crossOf;  // triple id -> index into M.crosses
        std::set<std::array<int, 4>> usedSeg;  // {o, po, curve, lower node index}
        struct Dir { int o, po, curve, at; int step; };  // standing at node index `at` of the curve, going step = +1 / -1
        // (a curve that is a side of this patch, or the copy of the patch across that side, is no chord here)
        // (... and so is a curve along a seam where it runs along a side of this patch: the rim of a flush face, seen from the patch whose side it is)
        // (... and an edge of the other solid that touches this flat patch without crossing it: this patch is outside that
        // solid on both sides of it, and the exact Boolean of planar solids does not cut the face there either. Points of
        // third solids on it are vertices of the edge's own patches only.)
        auto notChord = [&](int o, const SsiCurve& cv) { return cv.touching || (cv.seamOf >= 0 && (cv.shadow || (cv.seamOf == 0) == (s < o))) || (cv.seam >= 0 && (cv.seam / 2 >= 2) == (s > o)); };
        // Rational points inside this patch where its curves with flat patches meet (two flat patches: every node is a
        // rational point). Such a point is a crossing of this map when a curve passes through it as a point of a third
        // solid's flat patch (kind 2, EXACT + pointId), or when three or more curves end in it; all the curves that end
        // there are then ways out of it. (Where exactly two end, the curve goes on from one into the other as it always
        // did: the mate of the node.)
        std::set<int> meet;
        { std::map<int, int> endsAt;
          for (int o = 0; o < nS; ++o) if (o != s) for (int po = 0; po < nP[o]; ++po) {
            const PatchIntersection& J = pi(s, o, p, po); const int base = s < o ? 0 : 2;
            for (const SsiCurve& cv : J.curves) {
              if (notChord(o, cv) || cv.closed) continue;
              for (size_t k = 0; k < cv.nodes.size(); ++k) {
                const SsiNode& nd = J.nodes[cv.nodes[k]]; if (!nd.exact) continue;
                if (nd.kind == 2 && nd.coord >= EXACT) meet.insert(nd.coord);
                else if (nd.kind == 0 && (k == 0 || k + 1 == cv.nodes.size()) && (base == 0 ? nd.onP : nd.onQ) == 8) ++endsAt[EXACT + pointId(nd.X)];
              }
            }
          }
          for (const auto& kv : endsAt) if (kv.second >= 3) meet.insert(kv.first); }
        auto meetOfEnd = [&](int o, const SsiNode& nd) { if (nd.kind != 0 || !nd.exact || ((s < o ? 0 : 2) == 0 ? nd.onP : nd.onQ) != 8) return -1; const int t = EXACT + pointId(nd.X); return meet.count(t) ? t : -1; };
        auto run = [&](Dir d, Strand& st) {  // follows from d until a ring point or a crossing; fills pieces; returns the end as (ring index or -1, triple id or -1, slot info)
          st.other = d.o;
          for (int guard = 0;; ++guard) {
            if (guard > 100000) throw BoolError("internal", "booleanMany: a strand does not end");
            const PatchIntersection& J = pi(s, d.o, p, d.po); const SsiCurve& cv = J.curves[d.curve]; const int nn = (int)cv.nodes.size();
            int at = d.at;
            for (;;) {
              int nx = at + d.step;
              if (cv.closed) nx = (nx % nn + nn) % nn; else if (nx < 0 || nx >= nn) throw BoolError("internal", "booleanMany: a strand runs off its curve");
              usedSeg.insert({d.o, d.po, d.curve, cv.closed ? (d.step > 0 ? at : nx) : std::min(at, nx)});
              st.pieces.push_back(Piece{d.o, d.po, d.curve, at, nx, d.step}); at = nx;
              const SsiNode& nd = J.nodes[cv.nodes[at]];
              if (nd.kind == 1) continue;
              if (nd.kind == 2) return std::array<int, 4>{-1, nd.coord, d.curve, d.step};
              // an end of the curve: on this patch's side, or on a seam of the other solid
              const auto r = ringKey.find({d.o, d.po, cv.nodes[at], 0});
              if (r != ringKey.end()) return std::array<int, 4>{r->second, -1, 0, 0};
              { const int tid = meetOfEnd(d.o, nd); if (tid >= 0) return std::array<int, 4>{-1, tid, d.curve, d.step}; }  // (a rational point inside this flat patch where curves meet: a crossing)
              { const int tid = triOfNode(s, d.o, p, d.po, cv.nodes[at]); if (tid >= 0) return std::array<int, 4>{-1, tid, d.curve, d.step}; }  // (a point on three surfaces on that seam: a crossing)
              const auto& mt = (s < d.o ? I[s][d.o] : I[d.o][s]).mate[s < d.o ? p : d.po][s < d.o ? d.po : p][cv.nodes[at]];
              if (mt[0] < 0) throw BoolError("internal", "booleanMany: a curve ends inside a patch");
              const int po2 = s < d.o ? mt[1] : mt[0]; const PatchIntersection& J2 = pi(s, d.o, p, po2); int c2 = -1, at2 = -1;
              for (int c = 0; c < (int)J2.curves.size(); ++c) { if (J2.curves[c].closed) continue; if (J2.curves[c].nodes.front() == mt[2]) { c2 = c; at2 = 0; } else if (J2.curves[c].nodes.back() == mt[2]) { c2 = c; at2 = (int)J2.curves[c].nodes.size() - 1; } }
              if (c2 < 0) throw BoolError("internal", "booleanMany: a point on a seam without a curve");
              d = Dir{d.o, po2, c2, at2, at2 == 0 ? 1 : -1}; break;
            }
          }
        };
        // An end of a curve on a seam of the other solid that is a point on three surfaces (that seam lies in a flat
        // face of a third solid, whose curve on this patch passes through the point): a crossing here, with one way
        // out along this curve - the curve goes on beyond the seam as the curve with the patch across. -1: not one.
        auto crossingEnd = [&](int o, int po, const PatchIntersection& J, int c, int k) {
          const SsiCurve& cv = J.curves[c]; if (cv.closed || (k != 0 && k != (int)cv.nodes.size() - 1)) return -1;
          const SsiNode& nd = J.nodes[cv.nodes[k]];
          if (ringKey.count({o, po, cv.nodes[k], 0})) return -1;
          { const int tid = meetOfEnd(o, nd); if (tid >= 0) return cv.touching ? -1 : tid; }
          if (nd.kind != 0 || (nd.coord >= 2) == ((s < o ? 0 : 2) == 2)) return -1;  // (on a side of this patch: a point of its ring)
          return triOfNode(s, o, p, po, cv.nodes[k]);
        };
        // crossings first: their four ways out, in order around the point
        for (int o = 0; o < nS; ++o) if (o != s) for (int po = 0; po < nP[o]; ++po) {
          const PatchIntersection& J = pi(s, o, p, po);
          for (int c = 0; c < (int)J.curves.size(); ++c) for (int k = 0; k < (int)J.curves[c].nodes.size(); ++k) {
            if (notChord(o, J.curves[c])) continue;
            const SsiNode& nd = J.nodes[J.curves[c].nodes[k]]; const int tid = nd.kind == 2 ? nd.coord : crossingEnd(o, po, J, c, k); if (tid < 0) continue;
            if (!crossOf.count(tid)) { crossOf[tid] = (int)M.crosses.size(); M.crosses.push_back(Cross{triVertex(tid), {}}); }
          }
        }
        // start strands
        struct Start { Dir d; int ring; int tid; };
        std::vector<Start> starts;
        for (int i = 0; i < m; ++i) {
          // the curve that ends at this ring point
          for (const auto& kv : ringKey) if (kv.second == i) {
            const int o = kv.first[0], po = kv.first[1], node = kv.first[2]; const PatchIntersection& J = pi(s, o, p, po);
            for (int c = 0; c < (int)J.curves.size(); ++c) { if (J.curves[c].closed) continue;
              // (an edge of the other solid that touches this flat patch without crossing it: no chord - the patch is outside
              // that solid on both sides of it, and the exact Boolean of planar solids does not cut the face there either.
              // Its ends on the sides of this patch stay points of the ring.)
              if (J.curves[c].touching) continue;
              if (J.curves[c].nodes.front() == node) starts.push_back(Start{Dir{o, po, c, 0, 1}, i, -1}); else if (J.curves[c].nodes.back() == node) starts.push_back(Start{Dir{o, po, c, (int)J.curves[c].nodes.size() - 1, -1}, i, -1}); }
          }
        }
        for (int o = 0; o < nS; ++o) if (o != s) for (int po = 0; po < nP[o]; ++po) {
          const PatchIntersection& J = pi(s, o, p, po);
          for (int c = 0; c < (int)J.curves.size(); ++c) for (int k = 0; k < (int)J.curves[c].nodes.size(); ++k) {
            if (notChord(o, J.curves[c])) continue;
            const SsiNode& nd = J.nodes[J.curves[c].nodes[k]];
            if (nd.kind != 2) { const int tid = crossingEnd(o, po, J, c, k); if (tid >= 0) starts.push_back(Start{Dir{o, po, c, k, k == 0 ? 1 : -1}, -1, tid}); continue; }
            starts.push_back(Start{Dir{o, po, c, k, 1}, -1, nd.coord}); starts.push_back(Start{Dir{o, po, c, k, -1}, -1, nd.coord});
          }
        }
        // the direction (in this patch's parameters) in which a start leaves its point, as two intervals
        auto leaving = [&](const Dir& d, Z out[2]) {
          const PatchIntersection& J = pi(s, d.o, p, d.po); const SsiCurve& cv = J.curves[d.curve]; const SsiNode& nd = J.nodes[cv.nodes[d.at]];
          const BezierPatch& Uown = usedPatch(s, p, d.o, d.po); const BezierPatch& Uoth = usedPatch(d.o, d.po, s, p);
          const std::array<Iv, 4> T = s < d.o ? curveDirection(Uown, Uoth, nd.x) : curveDirection(Uoth, Uown, nd.x);
          const bool withField = cv.along == (d.step > 0); const int base = s < d.o ? 0 : 2;
          for (int c = 0; c < 2; ++c) out[c] = withField ? zOf(T[base + c]) : Z{-T[base + c].hi, -T[base + c].lo};
        };
        std::map<int, std::vector<std::pair<int, Dir>>> ringDir;  // ring point -> the curves that end there (strand end, the way it leaves the point), in the order of the walk
        std::map<std::array<int, 5>, int> startStrand;  // {o, po, curve, at, step} -> strand * 2 + end (0: the strand starts with it, 1: it is the strand's end seen backwards)
        std::vector<std::tuple<int, int, Dir>> toAttach;  // (ring point, strand end, the way it leaves) - attached when it is known which strands are carried by others
        // (two curves may end in one point of a side - a wedge of the other solid with its edge through that point: they
        // are taken in the order in which they leave it. The ring runs counter-clockwise in the parameters; coming
        // along it the face on the left is bounded by the curve that leaves furthest round counter-clockwise.)
        // (Any number of them, kept in that order: each one put before the first that it leaves counter-clockwise of.)
        auto attach = [&](int rg, int endId, const Dir& d) {
          RingPt& rp = M.ring[rg]; std::vector<std::pair<int, Dir>>& all = ringDir[rg];
          size_t pos = 0; Z db[2]; leaving(d, db);
          for (; pos < all.size(); ++pos) {
            Z da[2]; leaving(all[pos].second, da);
            const int sg = sgn(da[0] * db[1] - da[1] * db[0]); if (sg == 2) throw Unsupported("booleanMany: two curves that end in one point of a side touch there");
            if (sg > 0) break;
          }
          all.insert(all.begin() + (long long)pos, std::make_pair(endId, d));
          rp.strand = all[0].first; rp.rest.clear(); for (size_t k = 1; k < all.size(); ++k) rp.rest.push_back(all[k].first);
        };
        for (const Start& st0 : starts) {
          const std::array<int, 5> key{st0.d.o, st0.d.po, st0.d.curve, st0.d.at, st0.d.step};
          if (startStrand.count(key)) continue;
          Strand st; const std::array<int, 4> end = run(st0.d, st);
          st.ring0 = st0.ring; st.x0 = st0.tid; st.ring1 = end[0]; st.x1 = end[1];
          const int id = (int)M.strands.size(); startStrand[key] = id * 2;
          // the same strand seen from its other end
          const Piece& last = st.pieces.back(); startStrand[{last.o, last.po, last.curve, last.to, -last.step}] = id * 2 + 1;
          st.v0 = st0.ring >= 0 ? M.ring[st0.ring].vertex : triVertex(st0.tid); st.v1 = end[0] >= 0 ? M.ring[end[0]].vertex : triVertex(end[1]);
          // which side of it is inside the other solid: at its first point
          // (leaving the node d.at of a curve in the direction d.step: is the face on the left inside the other solid, judged by that pair's patch of the other solid)
          auto leftOf = [&](const Dir& d) {
            const PatchIntersection& J = pi(s, d.o, p, d.po); const SsiCurve& cv = J.curves[d.curve]; const SsiNode& nd = J.nodes[cv.nodes[d.at]];
            Z dirP[2]; leaving(d, dirP); const int base = s < d.o ? 0 : 2;
            Cross3 Xs, Xt, Os, Ot; tangents(usedPrep(s, p, d.o, d.po), zOf(nd.x[base]), zOf(nd.x[base + 1]), Xs, Xt); tangents(usedPrep(d.o, d.po, s, p), zOf(nd.x[2 - base]), zOf(nd.x[3 - base]), Os, Ot);
            const Cross3 nrm = cross(Xs, Xt), other = cross(Os, Ot); Cross3 dir; for (int c = 0; c < 3; ++c) dir.v[c] = Xs.v[c] * dirP[0] + Xt.v[c] * dirP[1];
            const int sg = sgn(dot(cross(nrm, dir), other)); if (sg == 2) throw Unsupported("booleanMany: the side of a curve could not be decided");
            return (sg < 0) != (R.flip[d.o][d.po] != 0);
          };
          st.leftInside = leftOf(st0.d);
          // A piece along a seam of the other solid lies on two of its patches, and both must say the same: where the
          // face on the left is behind one and in front of the other, the other solid only touches this surface along
          // its edge (or this surface passes through a reflex edge without leaving the solid) - no cut there.
          for (const Piece& q : st.pieces) {
            const SsiCurve& cv = pi(s, q.o, p, q.po).curves[q.curve]; if (cv.seam < 0) continue;
            if (leftOf(Dir{q.o, q.po, q.curve, q.from, q.step}) != st.leftInside) throw BoolError("internal", "booleanMany: the pieces of a strand disagree about its side");
            const std::array<int, 4>& tw = s < q.o ? I[s][q.o].twin[p][q.po][q.curve] : I[q.o][s].twin[q.po][p][q.curve];
            if (tw[0] < 0) {
              // No twin: the other solid's patch across this seam is flat and lies in this patch's plane (the faces are
              // flush there). On that patch's side of the curve this face lies IN the other solid's boundary; on the
              // other side it is inside or outside as the patch the curve was found with says.
              const int sdO = (cv.seam / 2) % 2 == 0 ? (cv.seam % 2 ? 1 : 3) : (cv.seam % 2 ? 2 : 0); const SideInfo& si = sideInfo[q.o][q.po][sdO];
              const int cop = si.matePatch < 0 ? 0 : (s < q.o ? I[s][q.o].coplanar[p][si.matePatch] : I[q.o][s].coplanar[si.matePatch][p]);
              if (cop == 0) throw Unsupported("booleanMany: a curve along a seam is found from one side of the seam only");
              const PatchIntersection& J = pi(s, q.o, p, q.po); const SsiNode& nd = J.nodes[cv.nodes[q.from]]; const int base = s < q.o ? 0 : 2;
              Z dirP[2]; leaving(Dir{q.o, q.po, q.curve, q.from, q.step}, dirP);
              Cross3 Xs, Xt, Fs, Ft; tangents(usedPrep(s, p, q.o, q.po), zOf(nd.x[base]), zOf(nd.x[base + 1]), Xs, Xt);
              Cross3 dir; for (int c = 0; c < 3; ++c) dir.v[c] = Xs.v[c] * dirP[0] + Xt.v[c] * dirP[1];
              // the same point on the flat patch across the seam: on its side mateSide, at the same place along the edge
              const Iv& along = nd.x[(2 - base) + ((cv.seam / 2) % 2 == 0 ? 1 : 0)];
              Z tau = sdO < 2 ? zOf(along) : Z{lower(1.0 - along.hi), upper(1.0 - along.lo)}; if (!si.mateSame) tau = Z{lower(1.0 - tau.hi), upper(1.0 - tau.lo)};
              const Z back = si.mateSide < 2 ? tau : Z{lower(1.0 - tau.hi), upper(1.0 - tau.lo)}; const double fixedV = (si.mateSide == 1 || si.mateSide == 2) ? 1.0 : 0.0;
              const bool fixedIsS = si.mateSide % 2 == 1;  // sides 1 and 3 fix the first parameter
              tangents(prep[q.o][si.matePatch], fixedIsS ? thin(fixedV) : back, fixedIsS ? back : thin(fixedV), Fs, Ft);
              const Cross3& across = fixedIsS ? Fs : Ft;  // moving off the side into the flat patch: along it where the side is at 0, against it at 1
              const int sg = sgn(dot(cross(cross(Xs, Xt), dir), across)); if (sg == 2) throw Unsupported("booleanMany: the side of a curve along the edge of a flush face could not be decided");
              const int on = (sg > 0) == (fixedV == 0.0) ? 1 : -1;
              const int status = ((cop > 0) == (R.flip[s][p] == R.flip[q.o][si.matePatch])) ? 2 : 3;
              if (st.onSide != 0 && (st.onSide != on || st.onStatus != status)) throw Unsupported("booleanMany: a curve along the edges of two flush faces that do not agree");
              st.onSide = on; st.onStatus = status; continue;
            }
            const int po2 = s < q.o ? tw[1] : tw[0], n2 = (int)pi(s, q.o, p, po2).curves[tw[2]].nodes.size();
            if (leftOf(Dir{q.o, po2, tw[2], tw[3] ? n2 - 1 - q.from : q.from, tw[3] ? -q.step : q.step}) != st.leftInside) throw Unsupported("booleanMany: the solids touch along an edge (a surface through an edge of another solid without crossing it)");
          }
          if (st0.ring >= 0) toAttach.push_back({st0.ring, id * 2, st0.d});
          if (end[0] >= 0) toAttach.push_back({end[0], id * 2 + 1, Dir{last.o, last.po, last.curve, last.to, -last.step}});
          M.strands.push_back(st);
        }
        // Strands on one another: each a single straight piece between two rational points, the same two. They are one
        // segment (curves of this flat patch with flat patches of different solids, cut at the same points - the
        // ends of the pieces of the common line, given to both as nodes). The first carries the others.
        if (fqs[s][p].ok) {
          std::map<std::array<int, 2>, int> carrier;
          for (int id = 0; id < (int)M.strands.size(); ++id) {
            Strand& st = M.strands[id]; if (st.pieces.size() != 1) continue;
            const Piece& q = st.pieces[0]; const PatchIntersection& J = pi(s, q.o, p, q.po); const SsiCurve& cv = J.curves[q.curve]; if (cv.closed) continue;
            const SsiNode &n0 = J.nodes[cv.nodes[q.from]], &n1 = J.nodes[cv.nodes[q.to]]; if (!n0.exact || !n1.exact) continue;
            const int a = pointId(n0.X), b = pointId(n1.X); const auto it = carrier.find({std::min(a, b), std::max(a, b)});
            if (it == carrier.end()) { carrier[{std::min(a, b), std::max(a, b)}] = id; continue; }
            Strand& top = M.strands[it->second]; const Piece& q0 = top.pieces[0]; const int a0 = pointId(pi(s, q0.o, p, q0.po).nodes[pi(s, q0.o, p, q0.po).curves[q0.curve].nodes[q0.from]].X);
            if (st.other == top.other) throw Unsupported("booleanMany: two curves with one solid run on one another in a flat face");
            for (const auto& l : top.layers) if (M.strands[l[0]].other == st.other) throw Unsupported("booleanMany: two curves with one solid run on one another in a flat face");
            st.into = it->second; top.layers.push_back({id, a0 == a ? 0 : 1});
          }
          // (an edge of another solid that touches this patch along such a segment: no chord here, but the same edge)
          for (int o = 0; o < nS; ++o) if (o != s) for (int po = 0; po < nP[o]; ++po) {
            const PatchIntersection& J = pi(s, o, p, po);
            for (const SsiCurve& cv : J.curves) {
              if (!cv.touching || cv.shadow || cv.seamOf < 0 || (cv.seamOf == 0) == (s < o)) continue;
              for (size_t g = 0; g + 1 < cv.nodes.size(); ++g) {  // (its pieces, from node to node)
                const SsiNode &n0 = J.nodes[cv.nodes[g]], &n1 = J.nodes[cv.nodes[g + 1]]; if (!n0.exact || !n1.exact) continue;
                const int a = pointId(n0.X), b = pointId(n1.X);
                const int v0 = s < o ? nodeId(s, o, p, po, cv.nodes[g]) : nodeId(o, s, po, p, cv.nodes[g]), v1 = s < o ? nodeId(s, o, p, po, cv.nodes[g + 1]) : nodeId(o, s, po, p, cv.nodes[g + 1]);
                M.also[{std::min(a, b), std::max(a, b)}].push_back({0, o, sideInfo[o][po][cv.seamSide].seam, std::min(v0, v1), std::max(v0, v1)});
              }
            }
          }
        }
        for (const auto& ta : toAttach) if (M.strands[std::get<1>(ta) / 2].into < 0) attach(std::get<0>(ta), std::get<1>(ta), std::get<2>(ta));
        // a piece of curve on this patch that no strand used: a closed curve without crossings. And strands that reach no side: islands. Split the patch through one.
        {
          const int nStr = (int)M.strands.size(); std::vector<int> su(nStr + 1); for (int i = 0; i <= nStr; ++i) su[i] = i;  // nStr: the ring
          auto sfind = [&](int v) { while (su[v] != v) v = su[v] = su[su[v]]; return v; };
          std::map<int, int> firstAt;  // crossing -> a strand through it
          for (int i = 0; i < nStr; ++i) { const Strand& st = M.strands[i]; if (st.ring0 >= 0 || st.ring1 >= 0) su[sfind(i)] = sfind(nStr); for (int x : {st.x0, st.x1}) if (x >= 0) { const auto it = firstAt.find(x); if (it == firstAt.end()) firstAt[x] = i; else su[sfind(i)] = sfind(it->second); } }
          // (a piece that is narrow in the patch's first parameter - a short piece, or one that runs along the second - is
          // passed over: any other piece of a curve that reaches no side will do. Refused only when every piece is narrow.
          // The engine's side changed this, 2026-12-02: the first narrow piece used to be the refusal.)
          // (Every piece narrow in the first parameter: the first of them that is not narrow in the second is cut through
          // at a value of the second - a closed curve around a thin tube whose first parameter runs along the tube.)
          bool narrow = false, have2 = false; Q at2; double lo2 = 0, hi2 = 0;
          auto splitThrough = [&](const std::vector<std::array<double, 4>>& sm, int base) {
            double lo = 2, hi = -1; for (const auto& x : sm) { lo = std::min(lo, x[base]); hi = std::max(hi, x[base]); }
            const Q t = Q::fromDouble(std::round(0.5 * (lo + hi) * 1024) / 1024);
            if (!(t > Q(0)) || !(t < Q(1)) || !(hi - lo > 1.0 / 256)) {
              narrow = true;
              if (!have2) { double l = 2, h = -1; for (const auto& x : sm) { l = std::min(l, x[base + 1]); h = std::max(h, x[base + 1]); }
                const Q u = Q::fromDouble(std::round(0.5 * (l + h) * 1024) / 1024);
                if (u > Q(0) && u < Q(1) && h - l > 1.0 / 256) { have2 = true; at2 = u; lo2 = l; hi2 = h; } }
              return;
            }
            splitSolid = s; splitPatch = p; splitAt = t; splitLo = lo; splitHi = hi; splitAlongS = true;
          };
          for (int i = 0; i < nStr && splitSolid < 0; ++i) if (sfind(i) != sfind(nStr)) { const Piece& f = M.strands[i].pieces.front(); splitThrough(pi(s, f.o, p, f.po).curves[f.curve].samples, s < f.o ? 0 : 2); }
          for (int o = 0; o < nS && splitSolid < 0; ++o) if (o != s) for (int po = 0; po < nP[o] && splitSolid < 0; ++po) {
            const PatchIntersection& J = pi(s, o, p, po);
            for (int c = 0; c < (int)J.curves.size() && splitSolid < 0; ++c) {
              if (J.curves[c].seam >= 0 && ((J.curves[c].seam / 2 >= 2) == (s > o) || (s < o ? I[s][o].shadow[p][po][c] : I[o][s].shadow[po][p][c]))) continue;  // along a side of this patch, or the double of one
              if (J.curves[c].seamOf >= 0 && (J.curves[c].shadow || J.curves[c].touching || (J.curves[c].seamOf == 0) == (s < o))) continue;  // (a side of this patch, the copy of the patch across the side, or an edge that only touches: no chord here)
              const int segs = (int)J.curves[c].nodes.size() - (J.curves[c].closed ? 0 : 1); bool all = true; for (int k = 0; k < segs; ++k) if (!usedSeg.count({o, po, c, k})) all = false; if (!all) splitThrough(J.curves[c].samples, s < o ? 0 : 2);
            }
          }
          if (splitSolid < 0 && narrow && have2) { splitSolid = s; splitPatch = p; splitAt = at2; splitLo = lo2; splitHi = hi2; splitAlongS = false; }
          if (splitSolid < 0 && narrow) throw Unsupported("booleanMany: a closed curve inside a patch that is too narrow to split (not yet)");
        }
        if (splitSolid >= 0) break;
        // the order of the four ways out of every crossing
        for (const auto& kv : crossOf) {
          Cross& X = M.crosses[kv.second]; std::vector<std::pair<Dir, int>> outs;  // (start, strand end)
          for (const Start& st0 : starts) if (st0.tid == kv.first) { const int se = startStrand.at({st0.d.o, st0.d.po, st0.d.curve, st0.d.at, st0.d.step}); if (M.strands[se / 2].into < 0) outs.push_back({st0.d, se}); }
          // (Curves of flat patches in this flat patch: every way out is a straight segment between two rational points.
          // Their order around the point is then exact - the signs of rational numbers - whatever their number, and
          // whether they cross there or only touch: the walk needs the order only.)
          { std::vector<V3> dirs; bool exactDirs = fqs[s][p].ok;
            for (const auto& ot : outs) {
              if (!exactDirs) break;
              const Dir& d = ot.first; const PatchIntersection& J = pi(s, d.o, p, d.po); const SsiCurve& cv = J.curves[d.curve]; const int nn = (int)cv.nodes.size();
              int nx = d.at + d.step; if (cv.closed) nx = (nx % nn + nn) % nn; if (nx < 0 || nx >= nn) throw BoolError("internal", "booleanMany: a way out of a crossing runs off its curve");
              const SsiNode &n0 = J.nodes[cv.nodes[d.at]], &n1 = J.nodes[cv.nodes[nx]];
              if (!n0.exact || !n1.exact) exactDirs = false; else dirs.push_back(n1.X - n0.X);
            }
            if (exactDirs) {
              const FlatPatch fl = flatPatch(R.patches[s][p]); const V3 N = fl.n * Q((long long)fl.orient);
              const int no = (int)outs.size(); if (no > 60) throw Unsupported("booleanMany: too many curves through one point of a patch");
              // (counter-clockwise about N from the first: the half turn it lies in, then the side of each of the other)
              auto halfOf = [&](int k) { if (k == 0) return 0; const int c = dot(N, cross(dirs[0], dirs[(size_t)k])).sign(); if (c != 0) return c > 0 ? 0 : 1; if (dot(dirs[0], dirs[(size_t)k]).sign() > 0) throw Unsupported("booleanMany: two curves leave a point of a flat patch in one direction (they run on one another)"); return 1; };
              std::vector<int> ord, hf((size_t)no); for (int k = 0; k < no; ++k) hf[(size_t)k] = halfOf(k);
              for (int k = 0; k < no; ++k) {
                size_t pos = 0;
                for (; pos < ord.size(); ++pos) {
                  const int e = ord[pos]; if (hf[(size_t)e] != hf[(size_t)k]) { if (hf[(size_t)k] < hf[(size_t)e]) break; continue; }
                  const int c = dot(N, cross(dirs[(size_t)e], dirs[(size_t)k])).sign();
                  if (c == 0) throw Unsupported("booleanMany: two curves leave a point of a flat patch in one direction (they run on one another)");
                  if (c < 0) break;  // (k comes before e)
                }
                ord.insert(ord.begin() + (long long)pos, k);
              }
              X.out.clear(); for (int k : ord) X.out.push_back(outs[(size_t)k].second);
              const int c = kv.second; for (int k = 0; k < no; ++k) { Strand& st = M.strands[X.out[(size_t)k] / 2]; if (X.out[(size_t)k] % 2 == 0) st.slot0 = c * 64 + k; else st.slot1 = c * 64 + k; }
              continue;
            } }
          if (outs.size() != 4) throw Unsupported("booleanMany: more than two curves through one point of a patch (four surfaces through a point)");
          // outs[0], outs[1]: one curve forward and backward; find the pair of the other curve
          // (the two ways of one curve: those with the same other solid - the same curve at the same node, or, where the
          // point lies on a seam of that solid, the curves with the two patches along the seam)
          int a0 = 0, a1 = -1; for (int k = 1; k < 4; ++k) if (outs[k].first.o == outs[0].first.o) { if (a1 >= 0) throw BoolError("internal", "booleanMany: a crossing with three ways out along one curve"); a1 = k; }
          if (a1 < 0) throw BoolError("internal", "booleanMany: a crossing without its two curves");
          int b0 = -1, b1 = -1; for (int k = 1; k < 4; ++k) if (k != a1) { if (b0 < 0) b0 = k; else b1 = k; }
          Z da[2], db[2]; leaving(outs[a0].first, da); leaving(outs[b0].first, db);
          const int sg = sgn(da[0] * db[1] - da[1] * db[0]); if (sg == 2) throw Unsupported("booleanMany: two curves touch on a patch");
          // (across a seam a curve may have a corner: its two ways need not be opposite. They must lie on the two sides of the other curve.)
          { Z da1[2], db1[2]; leaving(outs[a1].first, da1); leaving(outs[b1].first, db1);
            const int s2 = sgn(da1[0] * db[1] - da1[1] * db[0]), s3 = sgn(da[0] * db1[1] - da[1] * db1[0]);
            if (s2 == 2 || s3 == 2 || s2 == sg || s3 == sg) throw Unsupported("booleanMany: two curves touch on a patch (a curve with a corner on a seam does not cross the other)"); }
          const int ord[4] = {a0, sg > 0 ? b0 : b1, a1, sg > 0 ? b1 : b0};
          X.out.assign(4, -1); for (int k = 0; k < 4; ++k) X.out[(size_t)k] = outs[ord[k]].second;
          const int c = kv.second; for (int k = 0; k < 4; ++k) { Strand& st = M.strands[X.out[(size_t)k] / 2]; if (X.out[(size_t)k] % 2 == 0) st.slot0 = c * 64 + k; else st.slot1 = c * 64 + k; }
        }
        // the faces: walk with the face on the left
        std::vector<char> ringUsed(m, 0); std::vector<std::array<char, 2>> strUsed(M.strands.size(), {0, 0});
        auto walkFace = [&](int startKind, int startIdx, int startDir) {
          Face f; f.solid = s; f.patch = p; f.status.assign(nS, 0);
          int kind = startKind, idx = startIdx, dir = startDir;
          for (int guard = 0;; ++guard) {
            if (guard > 8 * (m + (int)M.strands.size()) + 16) throw BoolError("internal", "booleanMany: a face does not close");
            int ringAt = -1, slotAt = -1;  // where this half-edge arrives
            if (kind == 0) {
              ringUsed[idx] = 1; f.items.push_back({0, idx}); ringAt = (idx + 1) % m;
              for (const auto& e : M.segSeam[idx]) {  // (this piece of the side lies in a face of solid e[0]: the face beside it is on a known side of that solid)
                if (f.status[e[0]] != 0 && f.status[e[0]] != e[1]) throw BoolError("internal", "booleanMany: the curves around a face disagree about its side");
                f.status[e[0]] = e[1];
              }
            }
            else {
              const Strand& st = M.strands[idx]; strUsed[idx][dir] = 1; f.items.push_back({1 + idx, dir});
              // (the face on this side of the strand: flush with a face of the other solid, or inside / outside it)
              auto sideOfStrand = [&](const Strand& t, int d) { return t.onSide != 0 && (t.onSide > 0) == (d == 0) ? t.onStatus : (d == 0 ? t.leftInside : !t.leftInside) ? 1 : -1; };
              const int sv = sideOfStrand(st, dir);
              if (f.status[st.other] != 0 && f.status[st.other] != sv) throw BoolError("internal", "booleanMany: the curves around a face disagree about its side");
              f.status[st.other] = sv;
              for (const auto& l : st.layers) {  // (the curves this one carries: each says the side of its own solid)
                const Strand& t = M.strands[l[0]]; const int sl = sideOfStrand(t, l[1] ? 1 - dir : dir);
                if (f.status[t.other] != 0 && f.status[t.other] != sl) throw BoolError("internal", "booleanMany: the curves around a face disagree about its side");
                f.status[t.other] = sl;
              }
              if (dir == 0) { ringAt = st.ring1; slotAt = st.slot1; } else { ringAt = st.ring0; slotAt = st.slot0; }
            }
            if (ringAt >= 0) {
              const RingPt& rp = M.ring[ringAt]; int next = -1;
              if (kind == 0) next = rp.strand;  // turn into the (first) curve that ends here
              else {  // (from one of several curves that end here into the next of them)
                const int me = idx * 2 + (dir == 0 ? 1 : 0);
                if (rp.strand == me) { if (!rp.rest.empty()) next = rp.rest[0]; }
                else for (size_t r = 0; r + 1 < rp.rest.size(); ++r) if (rp.rest[r] == me) next = rp.rest[r + 1];
              }
              if (next >= 0) { kind = 1; idx = next / 2; dir = next % 2; }
              else { kind = 0; idx = ringAt; }
            } else {
              if (slotAt < 0) throw BoolError("internal", "booleanMany: a strand ends nowhere");
              const Cross& X = M.crosses[slotAt / 64]; const int no = (int)X.out.size(); const int out = X.out[(size_t)((slotAt % 64 + no - 1) % no)];  // the next way out clockwise from the way we came
              kind = 1; idx = out / 2; dir = out % 2;
            }
            if (kind == startKind && idx == startIdx && (kind == 0 || dir == startDir)) break;
          }
          for (const auto& it : f.items) if (it[0] > 0) strandFaces[{s, p, it[0] - 1}][it[1]] = (int)faces.size();
          faces.push_back(f);
        };
        for (int i = 0; i < m; ++i) if (!ringUsed[i]) walkFace(0, i, 0);
        for (int i = 0; i < (int)M.strands.size(); ++i) for (int d = 0; d < 2; ++d) if (!strUsed[i][d] && M.strands[i].into < 0) walkFace(1, i, d);
      }
    }
    if (splitSolid >= 0) {
      last.have = true; last.patches = R.patches; last.flip = R.flip; last.splits = R.splits; last.solid = splitSolid; last.patch = splitPatch; last.lo = splitLo; last.hi = splitHi; last.alongS = splitAlongS; last.attempt = 0;
      applySplit(splitSolid, splitPatch, splitAt, splitAlongS); continue;
    }

    // (edges of two solids that overlap: a piece of seam of one solid is the same edge as the piece of the other's seam
    // between the same two vertices - one number for both, the one of the solid with the smaller number)
    // (And nothing is handed across such a piece for the other solid: its face may lie along one of the two faces here
    // and not along the other - a box on a plate with an edge lined up: the plate's top is under the box, its side is not.)
    std::set<std::pair<std::array<int, 5>, std::array<int, 5>>> alias; std::set<std::array<int, 5>> coincideNoHand;  // (pairs of names of edges - as edgeOf takes them - that are one edge)
    for (int s = 0; s < nS; ++s) for (int p = 0; p < nP[s]; ++p) {
      const std::vector<RingPt>& ring = maps[s][p].ring; const int m = (int)ring.size();
      for (int k = 0; k < 4; ++k) for (const Coincide& cc : coincide[s][p][k]) {
        // the points of side k in order: its first corner, the points on it, the next corner
        std::vector<int> at; for (int i = 0; i < m; ++i) if (ring[i].side == k) at.push_back(i);
        if (at.empty()) continue;
        at.push_back((at.back() + 1) % m);
        int a = -1, b = -1; for (int i = 0; i < (int)at.size(); ++i) { if (ring[at[i]].vertex == find(cc.vLo)) a = i; if (ring[at[i]].vertex == find(cc.vHi)) b = i; }
        if (a < 0 || b < 0 || a == b) throw Unsupported("booleanMany: edges of two solids overlap along a piece whose ends are not vertices of both");
        for (int i = std::min(a, b); i < std::max(a, b); ++i) {
          const int v0 = ring[at[i]].vertex, v1 = ring[at[i + 1]].vertex;
          coincideNoHand.insert({s, sideInfo[s][p][k].seam, std::min(v0, v1), std::max(v0, v1), cc.o});
          if (cc.o < s) alias.insert({std::array<int, 5>{0, s, sideInfo[s][p][k].seam, std::min(v0, v1), std::max(v0, v1)}, std::array<int, 5>{0, cc.o, cc.seamO, std::min(v0, v1), std::max(v0, v1)}});  // (the other solid's pieces take the numbers of the solid with the smaller number)
        }
      }
    }
    // ---- inside / outside each other solid: handed on across seams and across the curves of the remaining solids
    const int nF = (int)faces.size();
    auto segKey = [&](const Face& f, int i, bool& degenerate) {
      const std::vector<RingPt>& ring = maps[f.solid][f.patch].ring; const RingPt& u = ring[i]; const RingPt& v = ring[(i + 1) % ring.size()];
      const SideInfo& si = sideInfo[f.solid][f.patch][u.side]; degenerate = si.point;
      return std::array<int, 4>{f.solid, si.seam, std::min(u.vertex, v.vertex), std::max(u.vertex, v.vertex)};
    };
    std::map<std::array<int, 4>, std::vector<int>> segFaces;
    for (int fi = 0; fi < nF; ++fi) for (const auto& it : faces[fi].items) if (it[0] == 0) { bool deg = false; const auto k = segKey(faces[fi], it[1], deg); if (!deg) segFaces[k].push_back(fi); }
    for (const auto& kv : segFaces) if (kv.second.size() != 2) {
      // (One of the two patches along a seam has a vertex on it that the other does not know. In a special position -
      // faces in one plane, edges that overlap, an edge that touches a face, a vertex on an edge - that is a position
      // not handled yet: refused. Anywhere else it is an error of this code.)
      bool special = false;
      for (int i = 0; i < nS && !special; ++i) for (int j = i + 1; j < nS && !special; ++j) {
        for (const auto& row : I[i][j].coplanar) for (int c : row) if (c != 0) special = true;
        for (const auto& row : I[i][j].pairs) for (const PatchIntersection& J : row) { for (const SsiCurve& cv : J.curves) if (cv.touching || cv.seamOf >= 0 || cv.seam >= 0) special = true; for (const SsiNode& nd : J.nodes) if (nd.cross <= -5 || nd.cross >= 0) special = true; }
      }
      for (int s = 0; s < nS && !special; ++s) for (int p = 0; p < nP[s] && !special; ++p) for (int k = 0; k < 4; ++k) if (!coincide[s][p][k].empty()) special = true;
      if (special) throw Unsupported("booleanMany: a vertex on a seam that only one of the two patches along it knows (a special position that is not handled yet: a vertex of one solid on an edge of another, or solids that touch)");
      throw BoolError("internal", "booleanMany: a piece of a seam does not have two faces");
    }
    // (a curve along a seam must be one whole piece of the seam, from vertex to vertex)
    for (const auto& kv : arcOf) if (!segFaces.count(kv.first)) throw Unsupported("booleanMany: a vertex lies inside a curve that runs along a seam");
    // (a piece of a seam that lies in a flat face of solid o: its two faces are on opposite sides of o - nothing is handed across it for o)
    std::set<std::array<int, 5>> noHand;
    for (int fi = 0; fi < nF; ++fi) for (const auto& it : faces[fi].items) if (it[0] == 0) for (const auto& e : maps[faces[fi].solid][faces[fi].patch].segSeam[it[1]]) { bool deg = false; const auto k = segKey(faces[fi], it[1], deg); noHand.insert({k[0], k[1], k[2], k[3], e[0]}); }
    for (int o = 0; o < nS; ++o) {
      std::vector<int> ru(nF); for (int i = 0; i < nF; ++i) ru[i] = i;
      auto rfind = [&](int v) { while (ru[v] != v) v = ru[v] = ru[ru[v]]; return v; };
      for (const auto& kv : segFaces) {
        const auto arc = arcOf.find(kv.first); if (arc != arcOf.end() && arc->second[0] == o) continue;  // a curve of solid o runs along this piece of seam: the two faces are on different sides of it
        { const auto more = arcMore.find(kv.first); if (more != arcMore.end() && std::find(more->second.begin(), more->second.end(), o) != more->second.end()) continue; }
        if (coincideNoHand.count({kv.first[0], kv.first[1], kv.first[2], kv.first[3], o})) continue;  // an edge of solid o lies along this piece of seam
        if (!noHand.count({kv.first[0], kv.first[1], kv.first[2], kv.first[3], o})) ru[rfind(kv.second[0])] = rfind(kv.second[1]);
      }
      for (const auto& kv : strandFaces) { const Strand& st = maps[kv.first[0]][kv.first[1]].strands[kv.first[2]]; bool ofO = st.other == o; for (const auto& l : st.layers) if (maps[kv.first[0]][kv.first[1]].strands[l[0]].other == o) ofO = true; if (!ofO) ru[rfind(kv.second[0])] = rfind(kv.second[1]); }
      std::map<int, int> status;
      for (int fi = 0; fi < nF; ++fi) { if (faces[fi].solid == o || faces[fi].status[o] == 0) continue; const int r = rfind(fi); const auto it = status.find(r); if (it != status.end() && it->second != faces[fi].status[o]) throw BoolError("internal", "booleanMany: a region lies on both sides of a solid"); status[r] = faces[fi].status[o]; }
      NurbsSolid other; other.patches = R.patches[o]; other.flip = R.flip[o];
      // (the boxes of the patches of solid o - of their control points, exact; a patch lies in the box of its control
      // points, its weights being positive. A point from which a ray along a coordinate axis meets none of the boxes is
      // outside the solid: no crossing at all. This settles two solids that are apart without the exact section, which
      // for patches with long numbers - another system's file - does not end. The engine's side added it, 2026-12-02.)
      std::vector<std::array<Q, 6>> boxO; bool boxesOk = true;
      for (const BezierPatch& bp : other.patches) {
        std::array<Q, 6> bx; bool first = true;
        for (const H4& h : bp.h) { if (h[3].sign() <= 0) { boxesOk = false; break; } for (int c = 0; c < 3; ++c) { const Q x = h[c] / h[3]; if (first || x < bx[c]) bx[c] = x; if (first || bx[3 + c] < x) bx[3 + c] = x; } first = false; }
        boxO.push_back(bx);
      }
      auto clearlyOutside = [&](const V3& pnt) {
        if (!boxesOk) return false;
        for (int ax = 0; ax < 3; ++ax) for (int dir = 0; dir < 2; ++dir) {
          bool hit = false;
          for (const auto& bx : boxO) {
            bool in = dir ? !(bx[3 + ax] < pnt[ax]) : !(pnt[ax] < bx[ax]);  // the box reaches the point's position that way
            for (int c = 0; c < 3 && in; ++c) if (c != ax) in = !(pnt[c] < bx[c]) && !(bx[3 + c] < pnt[c]);
            if (in) { hit = true; break; }
          }
          if (!hit) return true;
        }
        return false;
      };
      for (int fi = 0; fi < nF; ++fi) {
        if (faces[fi].solid == o) continue;
        const int r = rfind(fi);
        if (!status.count(r)) {  // no curve of solid o touches this region: a whole component of a boundary. One exact point.
          // (The point may happen to lie on the other solid's boundary without the region lying in it: an edge of that
          // solid that only touches this face - no curve is drawn for it - through the middle of the patch. Then
          // another point of the patch is taken: the region has one status, whichever of its points off that boundary says it.)
          static const int at[5][4] = {{1, 2, 1, 2}, {1, 3, 2, 5}, {3, 5, 2, 7}, {2, 7, 5, 7}, {5, 7, 3, 5}};
          int found = 0;
          for (int tryNo = 0; tryNo < 5 && found == 0; ++tryNo) {
            const V3 pnt = R.patches[faces[fi].solid][faces[fi].patch].eval(Q(BigInt(at[tryNo][0]), BigInt(at[tryNo][1])), Q(BigInt(at[tryNo][2]), BigInt(at[tryNo][3])));
            if (clearlyOutside(pnt)) { found = -1; break; }
            const PointClass pc = classifyPoint(other, pnt);
            if (pc.where != 0) { found = pc.where > 0 ? 1 : -1; break; }
            // on the other solid's boundary: flush with one of its flat faces (the whole region is - no curve of that solid touches it), or another point
            const int fs = faces[fi].solid, fp = faces[fi].patch;
            for (int po = 0; po < nP[o] && found == 0; ++po) {
              const int cop = fs < o ? I[fs][o].coplanar[fp][po] : I[o][fs].coplanar[po][fp]; if (cop == 0) continue;
              if (!pointOnPatch(R.patches[o][po], toH(pnt, Q(1))).empty()) found = ((cop > 0) == (R.flip[fs][fp] == R.flip[o][po])) ? 2 : 3;
            }
          }
          if (found == 0) throw Unsupported("booleanMany: the boundaries touch");
          status[r] = found;
        }
        faces[fi].status[o] = status[r];
      }
    }

    // ---- the faces that each formula keeps
    const NurbsCsg base = R;
    for (size_t fo = 0, nFo = picks ? picks->size() : formulas.size(); fo < nFo; ++fo) {
    // (picks: phase 0 lists every cell and asks the pick; phase 1 keeps what it chose. A formula: phase 1 only.)
    std::vector<int> picked;
    for (int phase = picks ? 0 : 1; phase < 2; ++phase) {
    R = base;
    std::map<std::array<int, 5>, int> edgeId; std::map<int, int> edgeUse; std::set<int> verts;
    std::set<int> touchEdge;  // edges along which the result may meet itself (four faces): an edge that touches a flat face, two edges that coincide
    std::set<int> resample;   // edges that curves on one another make: every face along one takes the same points (below)
    auto edgeOf = [&](const std::array<int, 5>& k) { const auto it = edgeId.find(k); if (it != edgeId.end()) return it->second; const int e = (int)edgeId.size(); edgeId[k] = e; return e; };
    for (int fi = 0; fi < nF; ++fi) {
      // Just behind the face (inside its own solid) and just in front of it: which solids hold each of the two points.
      // A solid the face is flush with holds the point behind it when the two outward normals agree (status 2), the
      // point in front when they are opposite (3). The face is kept when the formula tells the two points apart. Two
      // flush faces are one piece of surface twice: the one of the solid with the smaller number stands for both.
      const Face& f = faces[fi]; unsigned bits = 0, front = 0; bool doubled = false;
      for (int o = 0; o < nS; ++o) if (o != f.solid) { const int st = f.status[o]; if (st == 1 || st == 2) bits |= 1u << o; if (st == 1 || st == 3) front |= 1u << o; if ((st == 2 || st == 3) && o < f.solid) doubled = true; }
      bool in1, in0;
      if (picks) { const int d = phase == 0 ? 1 : picked[(size_t)fi]; in1 = d > 0; in0 = d == 0 ? in1 : !in1; doubled = false; }
      else { in1 = formulas[fo](bits | (1u << f.solid)); in0 = formulas[fo](front); }
      if (in1 == in0 || doubled) continue;
      CsgFace cf; cf.solid = f.solid; cf.patch = f.patch; cf.flipped = !in1;
      if (phase == 0) cf.side.assign(f.status.begin(), f.status.end());
      const PatchMap& M = maps[f.solid][f.patch]; const int m = (int)M.ring.size(); const int s = f.solid, p = f.patch;
      std::vector<int> poleAt;  // (the polygon points that start a piece of a side that is a pole)
      for (const auto& it : f.items) {
        if (it[0] == 0) {
          const RingPt& u = M.ring[it[1]]; const RingPt& v = M.ring[(it[1] + 1) % m]; verts.insert(u.vertex); verts.insert(v.vertex);
          cf.polygon.push_back({u.st[0], u.st[1]});
          bool deg = false; const auto k = segKey(f, it[1], deg); if (deg) { poleAt.push_back((int)cf.polygon.size() - 1); continue; }
          const auto arc = arcOf.find(k);
          if (arc != arcOf.end()) {
            // A curve between two solids runs along this piece of seam. The same edge is a curve in the other solid's
            // face: here it gets the same points (the curve's samples, put on this patch's side), so that the two
            // faces along the edge list it alike.
            const int ai = arc->second[1], aj = arc->second[2], aa = arc->second[3], ab = arc->second[4], ac = arc->second[5];
            const SsiCurve& cv = I[ai][aj].pairs[aa][ab].curves[ac]; const int base = s == ai ? 0 : 2, along = base + 1 - (cv.seam / 2) % 2;
            const bool other = p != (s == ai ? aa : ab); bool opposite = other && I[ai][aj].twin[aa][ab][ac][3] != 0;
            // (a rim of a flush face: the curve was found with one of the two patches along the seam only - no twin. The
            // other patch's coordinate along the side runs with or against the first one's as the two sides do. Without
            // this the face across got the first patch's parameters as its own: right at the two ends, mirrored between
            // them wherever the two sides run opposite ways - the display mesh of such a face had openings.)
            if (other && I[ai][aj].twin[aa][ab][ac][0] < 0) {
              const int sdW = (cv.seam / 2) % 2 == 0 ? (cv.seam % 2 ? 1 : 3) : (cv.seam % 2 ? 2 : 0); const SideInfo& sw = sideInfo[s][s == ai ? aa : ab][sdW];
              if (sw.matePatch != p || sw.mateSide != u.side) throw BoolError("internal", "booleanMany: a curve along a seam on a patch that is not across that seam");
              opposite = (sdW < 2) != (u.side < 2) ? sw.mateSame : !sw.mateSame;
            }
            // (the piece from this node of the curve to its next node that is not a turning point)
            const int g0 = arc->second[6]; int g1 = g0 + 1; while (g1 + 1 < (int)cv.nodes.size() && I[ai][aj].pairs[aa][ab].nodes[cv.nodes[(size_t)g1]].kind == 1) ++g1;
            const std::vector<std::array<double, 4>> piece(cv.samples.begin() + cv.nodeSample[(size_t)g0], cv.samples.begin() + cv.nodeSample[(size_t)g1] + 1);
            std::vector<std::array<double, 4>> dense = cv.dense ? piece : denser(usedPrep(ai, aa, aj, ab), usedPrep(aj, ab, ai, aa), piece, 32);
            if (u.vertex != nodeId(ai, aj, aa, ab, cv.nodes[(size_t)g0])) std::reverse(dense.begin(), dense.end());
            const int c = u.side % 2 == 0 ? 1 : 0; const double fixed = (u.side == 1 || u.side == 2) ? 1.0 : 0.0;  // this patch's coordinate that is fixed on the side, and its value
            const int e = edgeOf({0, k[0], k[1], k[2], k[3]}); ++edgeUse[e]; cf.edges.push_back(e); cf.first.push_back((int)cf.polygon.size() - 1); cf.ends.push_back({u.vertex, v.vertex}); cf.onSide.push_back(0);
            if (arcMore.count(k)) resample.insert(e);
            for (size_t q = 1; q + 1 < dense.size(); ++q) { const double t = opposite ? 1.0 - dense[q][along] : dense[q][along]; std::array<double, 2> pt; pt[c] = fixed; pt[1 - c] = t; cf.polygon.push_back(pt); }
            continue;
          }
          // (a piece that lies in a flat face of another solid is an edge between the two solids: it gets the points of
          // the other face's chord - as many, evenly spaced along the side - and is not marked as a mere piece of a side)
          const bool seam = !M.segSeam[it[1]].empty();
          const int e = edgeOf({0, k[0], k[1], k[2], k[3]}); ++edgeUse[e]; cf.edges.push_back(e); cf.first.push_back((int)cf.polygon.size() - 1); cf.ends.push_back({u.vertex, v.vertex}); cf.onSide.push_back(seam ? 0 : 1);
          if (seam) for (int j = 1, nj = M.segSeam[it[1]][0][2]; j < nj; ++j) { const double w = (double)j / nj; cf.polygon.push_back({u.st[0] + (v.st[0] - u.st[0]) * w, u.st[1] + (v.st[1] - u.st[1]) * w}); }
        } else {
          // the name of the edge a piece of a curve is: by the seam where it is a piece of one, by the curve and its node otherwise
          auto pieceName = [&](const Piece& q) {
            const PatchIntersection& J = pi(s, q.o, p, q.po); const SsiCurve& cv = J.curves[q.curve]; const int nn = (int)cv.nodes.size();
            const int fwd0 = q.step > 0 ? q.from : q.to, fwd1 = q.step > 0 ? q.to : q.from;
            const int i = std::min(s, q.o), j = std::max(s, q.o), a = s < q.o ? p : q.po, b = s < q.o ? q.po : p;
            int lead = fwd0; for (int g = 0; g < nn && J.nodes[cv.nodes[lead]].kind == 1; ++g) lead = (lead - 1 + nn) % nn;
            auto vOf = [&](int nd) { return s < q.o ? nodeId(s, q.o, p, q.po, cv.nodes[nd]) : nodeId(q.o, s, q.po, p, cv.nodes[nd]); };
            const auto ka = keyOfArc.find({i, j, a, b, q.curve, lead});
            return cv.seamOf >= 0 ? std::array<int, 5>{0, q.o, sideInfo[q.o][q.po][cv.seamSide].seam, std::min(vOf(fwd0), vOf(fwd1)), std::max(vOf(fwd0), vOf(fwd1))}
                 : ka != keyOfArc.end() ? std::array<int, 5>{0, ka->second[0], ka->second[1], ka->second[2], ka->second[3]} : std::array<int, 5>{1 + i * nS + j, a, b, q.curve, lead};
          };
          const Strand& st = M.strands[it[0] - 1]; std::vector<Piece> ps = st.pieces; if (it[1]) { std::reverse(ps.begin(), ps.end()); for (Piece& q : ps) { std::swap(q.from, q.to); q.step = -q.step; } }
          // the pieces between two vertices of the result (turning points are not vertices) share one edge number with the other solid's face
          for (const Piece& q : ps) {
            const PatchIntersection& J = pi(s, q.o, p, q.po); const SsiCurve& cv = J.curves[q.curve]; const int nn = (int)cv.nodes.size();
            const int fwd0 = q.step > 0 ? q.from : q.to, fwd1 = q.step > 0 ? q.to : q.from;  // the piece in the curve's own order
            const int i = std::min(s, q.o), j = std::max(s, q.o), a = s < q.o ? p : q.po, b = s < q.o ? q.po : p;
            // an edge of the result runs between two nodes that are not turning points: name it by the node it starts from
            int lead = fwd0; for (int g = 0; g < nn && J.nodes[cv.nodes[lead]].kind == 1; ++g) lead = (lead - 1 + nn) % nn;
            auto vOf = [&](int nd) { return s < q.o ? nodeId(s, q.o, p, q.po, cv.nodes[nd]) : nodeId(q.o, s, q.po, p, cv.nodes[nd]); };
            // (a chord that is a side of the other solid's patch: the same edge as that piece of the seam, by the seam's name)
            // (the same for a curve along a seam of the other solid found by the general proof - nurbs_ssi.hpp, seamRun)
            const auto ka = keyOfArc.find({i, j, a, b, q.curve, lead});
            const std::array<int, 5> name = pieceName(q);
            const int e = edgeOf(name); (void)ka;
            // (curves on one another: the pieces this strand carries are the same edge under their own names - the names
            // the faces of the other solids' patches use. All faces along it then take the same points: below.)
            for (const auto& l : st.layers) { const std::array<int, 5> other = pieceName(M.strands[l[0]].pieces[0]); alias.insert({name, other}); const int eo = edgeOf(other); if (!edgeUse.count(eo)) edgeUse[eo] = 0; resample.insert(e); resample.insert(eo); }
            if (!M.also.empty() && !cv.closed && J.nodes[cv.nodes[fwd0]].exact && J.nodes[cv.nodes[fwd1]].exact) {
              const int pa = pointId(J.nodes[cv.nodes[fwd0]].X), pb = pointId(J.nodes[cv.nodes[fwd1]].X); const auto al = M.also.find({std::min(pa, pb), std::max(pa, pb)});
              if (al != M.also.end()) for (const std::array<int, 5>& other : al->second) { alias.insert({name, other}); const int eo = edgeOf(other); if (!edgeUse.count(eo)) edgeUse[eo] = 0; resample.insert(e); resample.insert(eo); }
            }
            if (J.nodes[cv.nodes[fwd0]].kind != 1) ++edgeUse[e];
            // in the direction of travel the edge starts at the piece whose first node is not a turning point, and ends at the one whose last node is not
            if (J.nodes[cv.nodes[q.from]].kind != 1) { cf.edges.push_back(e); cf.first.push_back((int)cf.polygon.size()); cf.ends.push_back({vOf(q.from), -1}); cf.onSide.push_back(0); }
            if (J.nodes[cv.nodes[q.to]].kind != 1) cf.ends.back()[1] = vOf(q.to);
            for (int nd : {q.from, q.to}) if (J.nodes[cv.nodes[nd]].kind != 1) verts.insert(s < q.o ? nodeId(s, q.o, p, q.po, cv.nodes[nd]) : nodeId(q.o, s, q.po, p, cv.nodes[nd]));
            // samples of this piece, in the direction of travel, without its last point
            const int lo = cv.nodeSample[fwd0], hi = (cv.closed && fwd1 == 0) ? (int)cv.samples.size() - 1 : cv.nodeSample[fwd1];
            if (lo > hi) throw BoolError("internal", "booleanMany: the samples of a curve are out of order");
            std::vector<std::array<double, 4>> full(cv.samples.begin() + lo, cv.samples.begin() + hi + 1); if (q.step < 0) std::reverse(full.begin(), full.end());
            const std::vector<std::array<double, 4>> dense = (cv.seamOf >= 0 || cv.dense) ? full : denser(usedPrep(i, a, j, b), usedPrep(j, b, i, a), full, 32); const int base = s < q.o ? 0 : 2;
            for (size_t k = 0; k + 1 < dense.size(); ++k) cf.polygon.push_back({dense[k][base], dense[k][base + 1]});
          }
        }
      }
      // (a curve that ends in a pole: the pieces of the pole's side that follow are points of the polygon after the
      // curve's end - the first of them is that end)
      if (!poleAt.empty() && !cf.edges.empty()) {
        cf.tail.assign(cf.edges.size(), 0);
        for (int d : poleAt) { int e = (int)cf.edges.size() - 1; for (int i = 0; i < (int)cf.edges.size(); ++i) if (cf.first[(size_t)i] < d) e = i; else break; if (d < cf.first[0]) e = (int)cf.edges.size() - 1; ++cf.tail[(size_t)e]; }
        for (size_t i = 0; i < cf.edges.size(); ++i) if (cf.onSide[i]) cf.tail[i] = 0;
      }
      R.faces.push_back(cf);
    }
    if (phase == 0) {
      picked = (*picks)[fo](R);
      if ((int)picked.size() != nF) throw BoolError("internal", "booleanMany: a pick that does not answer for every cell");
      continue;
    }
    // Edges that are one segment under several names - edges of two solids on one another (coincide), curves on one
    // another (layers), an edge that touches a face along a curve - and edges with more than two faces: judged together,
    // by all the faces left along the segment.
    //   * Two of them in one plane with the same outward side are no edge of the solid there: the surface goes on flat
    //     across the segment (a chord left in a face, or two flush faces side by side). They keep an edge of their own
    //     between them and join nothing - as the exact Boolean of planar solids, which makes one face of them.
    //   * The others: two - one edge. Four - two pieces of the result touch along the segment: one edge with four faces.
    //     Anything else is left as it is, and does not close.
    // (Development versions, all found by fuzz_flat with three solids, 2026-12-02/03: judged pair by pair, a third
    // solid's piece was compared with a number that the first two had given up - two shells for one; a chord left in a
    // face was made one edge of four faces with a wedge that touches the face there - one shell for two; and so were two
    // walls of two solids in one plane, side by side, with a third solid's edge along the line between them.)
    { std::map<int, int> grp; std::function<int(int)> gfind = [&](int v) { const auto it = grp.find(v); if (it == grp.end() || it->second == v) { grp[v] = v; return v; } const int r = gfind(it->second); grp[v] = r; return r; };
      for (const auto& al : alias) {
        const auto e1 = edgeId.find(al.first), e2 = edgeId.find(al.second);
        if (e1 == edgeId.end() || e2 == edgeId.end() || e1->second == e2->second) continue;
        if (!edgeUse.count(e1->second) || !edgeUse.count(e2->second)) continue;
        const int a = gfind(e1->second), b = gfind(e2->second); if (a != b) grp[std::max(a, b)] = std::min(a, b);
      }
      for (const auto& kv : edgeUse) if (kv.second > 2 && !touchEdge.count(kv.first)) gfind(kv.first);
      std::map<int, std::vector<int>> members; for (const auto& kv : grp) members[gfind(kv.first)].push_back(kv.first);
      std::map<int, std::vector<std::array<int, 2>>> usesOf;  // edge -> {face, which of its edges}
      for (size_t f = 0; f < R.faces.size(); ++f) for (size_t g = 0; g < R.faces[f].edges.size(); ++g) if (grp.count(R.faces[f].edges[g])) usesOf[R.faces[f].edges[g]].push_back({(int)f, (int)g});
      int nextId = 0; for (const auto& kv : edgeId) nextId = std::max(nextId, kv.second + 1);
      std::map<std::array<int, 2>, FlatPatch> planeOf;
      auto flatPair = [&](const CsgFace& x, const CsgFace& y) {  // in one plane, the same outward side
        for (const CsgFace* cf : {&x, &y}) if (!planeOf.count({cf->solid, cf->patch})) planeOf[{cf->solid, cf->patch}] = flatPatch(R.patches[(size_t)cf->solid][(size_t)cf->patch]);
        const FlatPatch &fx = planeOf[{x.solid, x.patch}], &fy = planeOf[{y.solid, y.patch}]; if (!fx.flat || !fy.flat || !isZero(cross(fx.n, fy.n))) return false;
        int k = 0; while (fx.n[k].sign() == 0) ++k; const Q lam = fy.n[k] / fx.n[k]; if (fy.d != lam * fx.d) return false;
        const int ox = fx.orient * (((bool)R.flip[(size_t)x.solid][(size_t)x.patch] != x.flipped) ? -1 : 1), oy = fy.orient * (((bool)R.flip[(size_t)y.solid][(size_t)y.patch] != y.flipped) ? -1 : 1);
        return lam.sign() * ox * oy > 0;
      };
      for (const auto& mb : members) {
        std::vector<int> ids; std::vector<std::array<int, 2>> all; bool again = false;
        for (int e : mb.second) { if (edgeUse.at(e) == 0) { edgeUse.erase(e); continue; } ids.push_back(e); if (resample.count(e)) again = true; for (const auto& u : usesOf[e]) all.push_back(u); }
        if (ids.empty() || (ids.size() == 1 && all.size() == 2)) continue;
        // (faces that list the segment with different numbers of points - a piece of a side, a chord, a curve along a seam: all take the even points)
        { std::set<int> counts; for (const auto& u : all) { const CsgFace& cf = R.faces[(size_t)u[0]]; const int nE = (int)cf.edges.size(), from = cf.first[(size_t)u[1]], next = u[1] + 1 < nE ? cf.first[(size_t)u[1] + 1] : (int)cf.polygon.size() + cf.first[0]; counts.insert(cf.onSide[(size_t)u[1]] ? 65 : next - from + 1); }
          if (counts.size() > 1) again = true; }
        std::vector<char> paired(all.size(), 0); std::vector<std::array<int, 2>> pairs;
        for (size_t x = 0; x < all.size(); ++x) for (size_t y = x + 1; y < all.size() && !paired[x]; ++y) if (!paired[y] && flatPair(R.faces[(size_t)all[x][0]], R.faces[(size_t)all[y][0]])) { paired[x] = paired[y] = 1; pairs.push_back({(int)x, (int)y}); }
        const int rest = (int)all.size() - 2 * (int)pairs.size();
        if (rest != 0 && rest != 2 && rest != 4) continue;
        if (ids.size() == 1 && pairs.empty() && rest == 4) {
          // (one name, four faces, no two of them one flat piece: a curve of two patches all four of whose sides are
          // left, or an edge in a face of another solid that is left on both sides of the edge facing opposite ways -
          // two pieces of the result touch along it. With two solids this cannot be: of the four, a formula of two keeps two.)
          touchEdge.insert(ids[0]);
          continue;
        }
        const int to = *std::min_element(ids.begin(), ids.end());
        for (int e : ids) { edgeUse.erase(e); touchEdge.erase(e); }
        for (size_t x = 0; x < all.size(); ++x) if (!paired[x]) R.faces[(size_t)all[x][0]].edges[(size_t)all[x][1]] = to;
        if (rest > 0) { edgeUse[to] = rest; if (rest == 4) touchEdge.insert(to); if (again) resample.insert(to); }
        for (size_t q = 0; q < pairs.size(); ++q) {
          const int id = (rest == 0 && q == 0) ? to : nextId++;
          for (int w = 0; w < 2; ++w) { const auto& u = all[(size_t)pairs[q][(size_t)w]]; R.faces[(size_t)u[0]].edges[(size_t)u[1]] = id; }
          edgeUse[id] = 2; if (again) resample.insert(id);
        }
      } }
    // Edges made by curves on one another: the faces along such an edge come from different curves (this patch with
    // the one solid's patch, with the other's), each with its own points. All of them are flat quadrilaterals and the
    // edge is a straight segment: every face takes the same 128 even points of it, each in its own parameters.
    if (!resample.empty()) for (CsgFace& cf : R.faces) {
      bool any = false; for (int e : cf.edges) if (resample.count(e)) any = true; if (!any) continue;
      const FlatQuad& fq = fqs[(size_t)cf.solid][(size_t)cf.patch]; if (!fq.ok) throw Unsupported("booleanMany: curves on one another along an edge of a face that is no flat quadrilateral");
      const FlatQuadD fd = flatQuadD(fq); const int nE = (int)cf.edges.size(), nPts = (int)cf.polygon.size();
      auto space = [&](const std::array<double, 2>& st, double Y[3]) { for (int c = 0; c < 3; ++c) Y[c] = (1 - st[0]) * (1 - st[1]) * fd.C[0][c] + st[0] * (1 - st[1]) * fd.C[1][c] + st[0] * st[1] * fd.C[2][c] + (1 - st[0]) * st[1] * fd.C[3][c]; };
      std::vector<std::array<double, 2>> poly; std::vector<int> first;
      for (int i = 0; i < nE; ++i) {
        const int from = cf.first[(size_t)i], next = i + 1 < nE ? cf.first[(size_t)i + 1] : nPts + cf.first[0];
        first.push_back((int)poly.size());
        if (!resample.count(cf.edges[(size_t)i])) { for (int g = from; g < next; ++g) poly.push_back(cf.polygon[(size_t)(g % nPts)]); continue; }
        const std::array<double, 2> s0 = cf.polygon[(size_t)(from % nPts)], s1 = cf.polygon[(size_t)(next % nPts)]; double A[3], B[3]; space(s0, A); space(s1, B);
        poly.push_back(s0);
        for (int g = 1; g < 128; ++g) { double Y[3], st[2]; for (int c = 0; c < 3; ++c) Y[c] = A[c] + (B[c] - A[c]) * g / 128; flatParamsD(fd, Y, st); poly.push_back({st[0], st[1]}); }
        cf.onSide[(size_t)i] = 0; if (!cf.tail.empty()) cf.tail[(size_t)i] = 0;
      }
      if (cf.first[0] != 0) throw BoolError("internal", "booleanMany: a face whose first edge does not start its polygon");
      cf.polygon = poly; cf.first = first;
    }
    // The vertices of the result: one for every fan of faces around a point. The numbers above name points (the same
    // rational point of two solids is one number); where the result only touches itself in a point - two shells with a
    // corner in common, a solid pinched in a point - the faces there fall into several fans, joined by no edge, and each
    // fan is a vertex of its own, as in the exact Boolean of planar solids (two boxes that touch in a corner have 16
    // vertices). The corners of the faces are joined across the edges they share: (edge, point) names an end of an edge.
    // (A development version counted points: two shells of a difference that touch in a point came out with genus 1 for 0 -
    // fuzz_flat with leaning prisms caught it.)
    { std::vector<int> start; int total = 0; for (const CsgFace& cf : R.faces) { start.push_back(total); total += (int)cf.edges.size(); }
      std::vector<int> cu(total); for (int i = 0; i < total; ++i) cu[i] = i;
      auto cfind = [&](int v) { while (cu[v] != v) v = cu[v] = cu[cu[v]]; return v; };
      std::map<std::array<int, 2>, int> endOf;  // {edge, point} -> a corner of a face there
      for (size_t f = 0; f < R.faces.size(); ++f) { const CsgFace& cf = R.faces[f]; const int n = (int)cf.edges.size();
        for (int i = 0; i < n; ++i) {
          const int prev = (i + n - 1) % n, corner = start[f] + i;  // the corner where edge prev ends and edge i starts
          if (cf.ends[(size_t)prev][1] != cf.ends[(size_t)i][0]) throw BoolError("internal", "booleanMany: the edges around a face do not follow each other");
          for (const int e : {cf.edges[(size_t)prev], cf.edges[(size_t)i]}) { const auto it = endOf.find({e, cf.ends[(size_t)i][0]}); if (it == endOf.end()) endOf[{e, cf.ends[(size_t)i][0]}] = corner; else cu[cfind(corner)] = cfind(it->second); }
        } }
      verts.clear();
      for (size_t f = 0; f < R.faces.size(); ++f) { CsgFace& cf = R.faces[f]; const int n = (int)cf.edges.size();
        for (int i = 0; i < n; ++i) { cf.ends[(size_t)i][0] = cfind(start[f] + i); cf.ends[(size_t)i][1] = cfind(start[f] + (i + 1) % n); verts.insert(cf.ends[(size_t)i][0]); } } }
    R.F = R.faces.size(); R.E = edgeUse.size(); R.V = verts.size(); R.closed = true;
    for (const auto& kv : edgeUse) if (kv.second != 2 && !(kv.second == 4 && touchEdge.count(kv.first))) R.closed = false;
    { const int n = (int)R.faces.size(); std::vector<int> su(n); for (int i = 0; i < n; ++i) su[i] = i;
      auto sfind = [&](int v) { while (su[v] != v) v = su[v] = su[su[v]]; return v; };
      std::map<int, int> first; for (int i = 0; i < n; ++i) for (int e : R.faces[i].edges) { const auto it = first.find(e); if (it == first.end()) first[e] = i; else su[sfind(i)] = sfind(it->second); }
      R.S = 0; for (int i = 0; i < n; ++i) if (sfind(i) == i) ++R.S;
      if (R.closed) { const long long chi = (long long)R.V - (long long)R.E + (long long)R.F; R.genus = (long long)R.S - chi / 2; } }
    R.volume = 0;
    for (const CsgFace& cf : R.faces) { double fl = fluxOver(toD(R.patches[cf.solid][cf.patch]), cf.polygon); if (R.flip[cf.solid][cf.patch]) fl = -fl; if (cf.flipped) fl = -fl; R.volume += fl / 3; }
    results.push_back(R);
    }
    }
    return results;
    } catch (const Unsupported&) {
      // (refused after a cut of our own: the same cut at another value - off the middle, and not a round number)
      static const double at[3] = {0.375, 0.625, 0.3125};
      if (!last.have || last.attempt >= 3 || retries >= 8) throw;
      const Q t = Q::fromDouble(std::round((last.lo + (last.hi - last.lo) * at[last.attempt]) * 1024) / 1024) + Q(BigInt(1), BigInt(1024 * (2 * last.attempt + 7)));
      if (!(t > Q(0)) || !(t < Q(1))) throw;
      ++last.attempt; ++retries;
      R.patches = last.patches; R.flip = last.flip; R.splits = last.splits; R.faces.clear();
      applySplit(last.solid, last.patch, t, last.alongS);
    }
  }
}
}  // namespace ncsg_detail

// The solid { X : formula(bits) }, bit i of `bits` telling whether X is inside solids[i].
// Several formulas at once: the arrangement is the same for all of them.
// (The caps of the solids are made fans of flat patches around a point that is ours to choose. Where the first choice
// is refused and a solid has a cap with two edges - whose first point lies on the chord between the two corners, in
// every plane through that chord - the second choice is tried: the same solids, other patches. What it cannot do
// either is refused with the first refusal.)
inline std::vector<NurbsCsg> booleanMany(const std::vector<NurbsSolid>& solids, const std::vector<std::function<bool(unsigned)>>& formulas, const SsiOptions& opt = SsiOptions(), const std::vector<CsgPick>* picks = nullptr) {
  try { return ncsg_detail::booleanManyWith(solids, formulas, opt, 0, picks); }
  catch (const ncut_detail::Unsupported&) {
    bool two = false;
    for (const NurbsSolid& S : solids) for (const NurbsSolid::Cap& cap : S.caps) { int n = 0; for (const auto& e : cap.edges) if (!nsolid_detail::isPoint(nsolid_detail::side(S.patches[(size_t)e.first], e.second))) ++n; if (n == 2) two = true; }
    if (!two) throw;
    const std::exception_ptr first = std::current_exception();
    try { return ncsg_detail::booleanManyWith(solids, formulas, opt, 1, picks); } catch (const std::exception&) {}
    std::rethrow_exception(first);
  }
}
inline NurbsCsg booleanMany(const std::vector<NurbsSolid>& solids, const std::function<bool(unsigned)>& formula, const SsiOptions& opt = SsiOptions()) {
  return booleanMany(solids, std::vector<std::function<bool(unsigned)>>{formula}, opt).front();
}
// The same arrangement, its faces chosen by a pick (above) instead of a formula.
inline NurbsCsg booleanManyPicked(const std::vector<NurbsSolid>& solids, const CsgPick& pick, const SsiOptions& opt = SsiOptions()) {
  const std::vector<CsgPick> picks{pick};
  return booleanMany(solids, std::vector<std::function<bool(unsigned)>>{}, opt, &picks).front();
}
}  // namespace geonel::exact
#include "nurbs_trim.hpp"  // (solids of which only a part of the boundary counts: CsgGroup, pickWithGroups)
namespace geonel::exact {

// ---------------------------------------------------------------- results used again
// A result is kept as what it is made of: solids and a formula. Combining two of them is combining the formulas; the
// faces are computed (booleanMany) when asked for, from all the solids at once.
struct NurbsExpr {
  std::vector<NurbsSolid> solids;
  std::function<bool(unsigned)> formula;  // bit i: inside solids[i]
  // Trimmed solids (nurbs_trim.hpp): each a set of `solids` - its carriers - of whose boundaries only the cells its table
  // names are its faces. For a carrier, bit i of the formula says "inside the trimmed solid" (the same for all its
  // carriers), not "inside solids[i]". Empty: every solid is whole, and everything is as it always was.
  std::vector<CsgGroup> groups;
};
inline NurbsExpr exprOf(const NurbsSolid& s) { return NurbsExpr{{s}, [](unsigned b) { return (b & 1u) != 0; }}; }
// (the very same solid - patch by patch the same control points, the same sides out, the same caps)
inline bool sameSolid(const NurbsSolid& a, const NurbsSolid& b) {
  if (a.patches.size() != b.patches.size() || a.flip != b.flip || a.caps.size() != b.caps.size()) return false;
  for (size_t i = 0; i < a.patches.size(); ++i) {
    const BezierPatch& p = a.patches[i]; const BezierPatch& q = b.patches[i];
    if (p.du != q.du || p.dv != q.dv || p.h.size() != q.h.size()) return false;
    for (size_t k = 0; k < p.h.size(); ++k) for (int c = 0; c < 4; ++c) if (p.h[k][c] != q.h[k][c]) return false;
  }
  for (size_t i = 0; i < a.caps.size(); ++i) { if (a.caps[i].d != b.caps[i].d || a.caps[i].edges != b.caps[i].edges) return false; for (int c = 0; c < 3; ++c) if (a.caps[i].n[c] != b.caps[i].n[c]) return false; }
  return true;
}
// The Boolean of two expressions. A solid that both are made of is taken once: (A - B) * B is a formula in A and B,
// not in A, B and a second B whose boundary lies on the first's everywhere - which no arrangement could take.
inline NurbsExpr combine(const NurbsExpr& A, const NurbsExpr& B, Op op) {
  NurbsExpr R; R.solids = A.solids; const int nA = (int)A.solids.size(); std::vector<int> at(B.solids.size());
  for (size_t j = 0; j < B.solids.size(); ++j) {
    int found = -1; for (size_t k = 0; k < R.solids.size() && found < 0; ++k) if (sameSolid(R.solids[k], B.solids[j])) found = (int)k;
    if (found < 0) { found = (int)R.solids.size(); R.solids.push_back(B.solids[j]); }
    at[j] = found;
  }
  const std::function<bool(unsigned)> fa = A.formula, fb = B.formula;
  R.formula = [nA, fa, fb, op, at](unsigned b) {
    unsigned bb = 0; for (size_t j = 0; j < at.size(); ++j) if ((b >> at[j]) & 1u) bb |= 1u << j;
    const bool x = fa(b & ((1u << nA) - 1)), y = fb(bb); return op == Op::Union ? (x || y) : op == Op::Intersection ? (x && y) : (x && !y); };
  // (trimmed solids: B's with the numbers its carriers have here. The very same trimmed solid in both - (T - X) * (T - Y) -
  // is one. A solid that is whole in the one and a carrier in the other, or a carrier of two different trimmed solids,
  // would need its bit to mean two things: refused.)
  if (!A.groups.empty() || !B.groups.empty()) {
    R.groups = A.groups;
    std::vector<int> ofA(R.solids.size(), -1); for (size_t g = 0; g < A.groups.size(); ++g) for (int s : A.groups[g].solids) ofA[(size_t)s] = (int)g;
    std::vector<int> ofB(B.solids.size(), -1); for (size_t g = 0; g < B.groups.size(); ++g) for (int s : B.groups[g].solids) ofB[(size_t)s] = (int)g;
    std::vector<int> gAt(B.groups.size(), -1);
    for (size_t g = 0; g < B.groups.size(); ++g) {
      CsgGroup gb = B.groups[g]; for (int& s : gb.solids) s = at[(size_t)s];
      for (size_t k = 0; k < A.groups.size() && gAt[g] < 0; ++k) if (A.groups[k].solids == gb.solids && A.groups[k].keep == gb.keep) gAt[g] = (int)k;
      if (gAt[g] < 0) { gAt[g] = (int)R.groups.size(); R.groups.push_back(std::move(gb)); }
    }
    for (size_t j = 0; j < B.solids.size(); ++j) {
      if (at[j] >= nA) continue;  // (a solid of B only)
      const int ga = ofA[(size_t)at[j]], gb = ofB[j] < 0 ? -1 : gAt[(size_t)ofB[j]];
      if (ga != gb) throw BoolError("unsupported", "a whole solid that is a carrier of a trimmed solid in one operand and something else in the other");
    }
  }
  return R;
}
inline NurbsCsg evaluate(const NurbsExpr& e, const SsiOptions& opt = SsiOptions()) {
  if (e.groups.empty()) return booleanMany(e.solids, e.formula, opt);
  const int nS = (int)e.solids.size();
  return booleanManyPicked(e.solids, [&e, nS](const NurbsCsg& cells) { return pickWithGroups(cells, nS, e.formula, e.groups); }, opt);
}

}  // namespace geonel::exact
