// nurbs_cut3.hpp — a NURBS solid cut by up to three planes through one point (the eight octants of a corner), and,
// from eight such corners, the volume of the solid inside an axis-parallel box.
//
// Sixth piece of M5 (docs/M5_NURBS.md). As in nurbs_cut2.hpp every patch gets one arrangement with all cut curves and
// every cell is classified exactly by the signs of the plane equations in a rational point of the cell. The volumes
// (doubles, for checking) come from the flux of X - X0 with X0 the common point of the planes: no section adds to it.
// Caps are handled in general here: the rim is split where a plane crosses it, and each plane's chords across the cap
// (its crossings in exact order along the line, joined in pairs) are added to the boundaries of the pieces.
#pragma once
#include "nurbs_cut2.hpp"

namespace geonel::exact {

struct CornerSplit {
  int planes = 0;
  // part k: bit j set = above plane j (n_j.X > d_j); 2^planes parts
  std::vector<double> volume;
  std::vector<int> cells;
};

// The planes must pass through one common point x0 (checked), and no two may be parallel.
// Throws BoolError("input") otherwise; ncut_detail::Unsupported where an edge of a cap lies in a plane that also
// crosses that cap; PatchArrangeError where an arrangement cannot be built.
inline CornerSplit splitByPlanesThrough(const NurbsSolid& A, const std::vector<std::pair<V3, Q>>& pl, const V3& x0) {
  using namespace ncut_detail;
  const int K = (int)pl.size();
  if (K < 1 || K > 3) throw BoolError("input", "splitByPlanesThrough: one to three planes");
  for (int j = 0; j < K; ++j) {
    if (isZero(pl[j].first) || dot(pl[j].first, x0) != pl[j].second) throw BoolError("input", "splitByPlanesThrough: a plane does not pass through the common point");
    for (int i = 0; i < j; ++i) if (isZero(cross(pl[i].first, pl[j].first))) throw BoolError("input", "splitByPlanesThrough: two planes are parallel");
  }
  CornerSplit R; R.planes = K; R.volume.assign(1u << K, 0.0); R.cells.assign(1u << K, 0);
  const D3 X0 = toD(x0); std::vector<double> flux(1u << K, 0.0);
  std::vector<SurfaceEq> eqs; std::vector<D3> nD; std::vector<double> dD;
  for (const auto& [n, d] : pl) { eqs.push_back(equationOf(n, d)); nD.push_back(toD(n)); dD.push_back(d.toDouble()); }
  // ---- patches
  for (size_t pi = 0; pi < A.patches.size(); ++pi) {
    const BezierPatch& p = A.patches[pi]; const PatchChart ch = chartOf(p);
    std::vector<PatchCut> cuts; bool inPlane = false;
    for (const SurfaceEq& e : eqs) { cuts.push_back(cutOnPatch(ch, e)); inPlane = inPlane || cuts.back().onSurface; }
    if (inPlane) continue;  // a patch in a plane through X0 adds nothing to any volume
    const Cad cad = arrangeOnPatch(cuts);
    const PatchD pd(p); const double sign = pi < A.flip.size() && A.flip[pi] ? -1 : 1;
    const int W = (int)cad.walls.size();
    for (int s = 0; s + 1 < W; ++s) {
      const CadSlab& sl = cad.slabs[s]; std::vector<int> part;
      for (size_t g = 0; g + 1 < sl.order.size(); ++g) {
        const H4 h = p.evalH(sl.xs, sl.gapY(g)); int bits = 0;
        for (int j = 0; j < K; ++j) {
          const V3& n = pl[j].first; const int sg = (n[0] * h[0] + n[1] * h[1] + n[2] * h[2] - pl[j].second * h[3]).sign();
          if (sg == 0) throw PatchArrangeError("a cell's sample point lies in a plane (internal error)");
          if (sg > 0) bits |= 1 << j;
        }
        part.push_back(bits); ++R.cells[bits];
      }
      const double a = cad.walls[s].toDouble(), b = cad.walls[s + 1].toDouble();
      const Q wallA = nquad_detail::wallRational(cad.walls[s]), wallB = nquad_detail::wallRational(cad.walls[s + 1]); double left = 0;
      const std::vector<double> got = nquad_detail::wallIntegrate(8, [&](double gu, double gc, std::vector<double>& out) {
        const Q xq = nquad_detail::slabNode(wallA, wallB, gu, gc);
        if (cad.walls[s].cmp(xq) >= 0 || cad.walls[s + 1].cmp(xq) <= 0) return;
        const std::vector<double> ys = arcHeights(cad, sl, xq);
        for (size_t g = 0; g + 1 < ys.size(); ++g) {
          const double y0 = ys[g], y1 = ys[g + 1]; double f = 0;
          for (int cj = 0; cj < 3; ++cj) for (auto [gt, wt] : gauss()) { D3 X, Xs, Xt; pd.at(xq.toDouble(), y0 + (y1 - y0) * (cj + gt) / 3, X, Xs, Xt); f += dotD(X - X0, crossD(Xs, Xt)) * wt / 3; }
          out[part[g]] += sign * f * (y1 - y0) * (b - a);
        }
      }, &left);
      if (left > 1e-6) throw Unsupported("the volume of a part did not converge on a patch (a cut that turns too sharply)");
      for (int pt = 0; pt < (1 << K); ++pt) flux[pt] += got[pt];
    }
  }
  // ---- caps
  const std::vector<nsolid_detail::Edge> es = nsolid_detail::edgesOf(A);
  for (const NurbsSolid::Cap& c : A.caps) {
    const Q cc = dot(c.n, c.n); const D3 P0 = toD(c.n * (c.d / cc)), cn = toD(c.n);
    // the rim in the cap's direction, split where any plane crosses it; per stretch the signs of the planes
    struct Stretch { std::vector<H4> cv; AlgReal ta, tb; double a, b; int sg[3]; };
    std::vector<Stretch> rim; bool seen[3][2] = {{false, false}, {false, false}, {false, false}};
    for (auto [pi, k] : c.edges) {
      const std::vector<H4> cv = nsolid_detail::reversed(es[4 * pi + k].c);
      std::vector<Poly> g; std::vector<AlgReal> cuts{AlgReal(Q(0))};
      for (int j = 0; j < K; ++j) { g.push_back(planeAlong(cv, pl[j].first, pl[j].second)); if (g[j].deg() >= 1) for (const AlgReal& r : AlgReal::roots(g[j])) if (r.cmp(Q(0)) > 0 && r.cmp(Q(1)) < 0) cuts.push_back(r); }
      cuts.push_back(AlgReal(Q(1)));
      std::sort(cuts.begin(), cuts.end(), [](const AlgReal& x, const AlgReal& y) { return AlgReal::cmp(x, y) < 0; });
      for (size_t i = 0; i + 1 < cuts.size(); ++i) {
        if (AlgReal::cmp(cuts[i], cuts[i + 1]) == 0) continue;
        const Q mid = AlgReal::between(cuts[i], cuts[i + 1]); Stretch st{cv, cuts[i], cuts[i + 1], cuts[i].toDouble(), cuts[i + 1].toDouble(), {0, 0, 0}};
        for (int j = 0; j < K; ++j) { st.sg[j] = g[j].deg() < 0 ? 0 : g[j].signAt(mid); if (st.sg[j]) seen[j][st.sg[j] > 0] = true; }
        rim.push_back(std::move(st));
      }
    }
    bool inPlane = false; int whole[3] = {0, 0, 0};
    for (int j = 0; j < K; ++j) { if (!seen[j][0] && !seen[j][1]) inPlane = true; whole[j] = seen[j][0] && seen[j][1] ? 0 : (seen[j][1] ? 1 : -1); }
    if (inPlane) continue;  // the cap lies in a plane through X0
    std::vector<D3> area(1u << K, D3{0, 0, 0});
    // the rim: each stretch bounds the piece with its signs
    for (const Stretch& st : rim) {
      int bits = 0;
      for (int j = 0; j < K; ++j) { const int sgn = st.sg[j] ? st.sg[j] : whole[j]; if (sgn == 0) throw Unsupported("an edge of a cap lies in a plane that also crosses that cap"); if (sgn > 0) bits |= 1 << j; }
      for (int ci = 0; ci < 4; ++ci) for (auto [gs, ws] : gauss()) { D3 X, dX; nsolid_detail::curveAt(st.cv, st.a + (st.b - st.a) * (ci + gs) / 4, X, dX); area[bits] = area[bits] + crossD(X - P0, dX) * (0.5 * ws * (st.b - st.a) / 4); }
    }
    // the chords of every plane that crosses the cap: where the rim changes side, in exact order along the line
    const int N = (int)rim.size();
    for (int j = 0; j < K; ++j) {
      if (whole[j] != 0) continue;
      const V3 dir = cross(c.n, pl[j].first);
      struct Ev { AlgReal lam; D3 pos; };
      std::vector<Ev> evs;
      for (int i = 0; i < N; ++i) {
        const Stretch &st = rim[i], &nx = rim[(i + 1) % N];
        if (st.sg[j] == 0 || nx.sg[j] == 0) throw Unsupported("an edge of a cap lies in a plane that also crosses that cap");
        if (st.sg[j] == nx.sg[j]) continue;
        // the point at the end of the stretch: on its curve at tb
        std::vector<Q> lb, wb; for (const H4& h : st.cv) { lb.push_back(dir[0] * h[0] + dir[1] * h[1] + dir[2] * h[2]); wb.push_back(h[3]); }
        Ev e; D3 dX; nsolid_detail::curveAt(st.cv, st.b, e.pos, dX);
        e.lam = st.tb.quotient(bernToPower(lb), bernToPower(wb));  // dir.X at the point: one algebraic number (a rational at the end of an edge)
        evs.push_back(std::move(e));
      }
      if (evs.size() % 2) throw PatchArrangeError("an odd number of crossings round a cap (internal error)");
      std::sort(evs.begin(), evs.end(), [](const Ev& x, const Ev& y) { return AlgReal::cmp(x.lam, y.lam) < 0; });
      for (size_t i = 0; i + 1 < evs.size(); i += 2) {
        // a chord of plane j; the other planes may cross it: divide it there (in doubles: these are numbers for checking)
        const D3 Xa = evs[i].pos, Xb = evs[i + 1].pos; std::vector<double> ts{0, 1};
        for (int k2 = 0; k2 < K; ++k2) if (k2 != j) { const double fa = dotD(nD[k2], Xa) - dD[k2], fb = dotD(nD[k2], Xb) - dD[k2]; if ((fa > 0 && fb < 0) || (fa < 0 && fb > 0)) ts.push_back(fa / (fa - fb)); }
        std::sort(ts.begin(), ts.end());
        // with the piece below plane j on the left of the direction of travel (seen along the cap's normal): (cn x t).n_j < 0
        const double orient = dotD(crossD(cn, Xb - Xa), nD[j]) < 0 ? 1 : -1;
        for (size_t q2 = 0; q2 + 1 < ts.size(); ++q2) {
          const D3 U = Xa + (Xb - Xa) * ts[q2], V = Xa + (Xb - Xa) * ts[q2 + 1], M = (U + V) * 0.5; int others = 0;
          for (int k2 = 0; k2 < K; ++k2) if (k2 != j && dotD(nD[k2], M) > dD[k2]) others |= 1 << k2;
          const D3 contrib = crossD(U - P0, V - U) * (0.5 * orient);
          area[others] = area[others] + contrib;                       // the piece below plane j
          area[others | (1 << j)] = area[others | (1 << j)] - contrib;  // the piece above: the same chord, the other way
        }
      }
    }
    for (size_t k2 = 0; k2 < area.size(); ++k2) flux[k2] += dotD(P0 - X0, area[k2]);
  }
  for (size_t k2 = 0; k2 < flux.size(); ++k2) R.volume[k2] = flux[k2] / 3;
  return R;
}

// The volume of the part of the solid inside the box [lo, hi] (axis-parallel), by inclusion and exclusion over its
// eight corners: each corner gives the volume of the solid in the octant below the corner.
inline double volumeInBox(const NurbsSolid& A, const V3& lo, const V3& hi) {
  for (int c = 0; c < 3; ++c) if (!(lo[c] < hi[c])) throw BoolError("input", "volumeInBox: empty box");
  const V3 e[3] = {V3(Q(1), Q(0), Q(0)), V3(Q(0), Q(1), Q(0)), V3(Q(0), Q(0), Q(1))};
  double v = 0;
  for (int k = 0; k < 8; ++k) {
    const V3 corner(k & 1 ? hi[0] : lo[0], k & 2 ? hi[1] : lo[1], k & 4 ? hi[2] : lo[2]);
    const CornerSplit s = splitByPlanesThrough(A, {{e[0], corner[0]}, {e[1], corner[1]}, {e[2], corner[2]}}, corner);
    const int lows = !(k & 1) + !(k & 2) + !(k & 4);
    v += (lows % 2 ? -1 : 1) * s.volume[0];  // the octant x < c0, y < c1, z < c2
  }
  return v;
}

}  // namespace geonel::exact
