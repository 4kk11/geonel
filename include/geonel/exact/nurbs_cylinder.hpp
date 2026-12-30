// nurbs_cylinder.hpp - a NURBS solid and an infinite solid cylinder: which part of the boundary is inside, and the two
// volumes (M5). The companion of nurbs_sphere.hpp.
//
// Exact: every cell of every patch's arrangement with the cylinder's cut curve is inside or outside the cylinder (the
// sign of the cylinder's equation in a rational point of the cell); which caps are wholly inside or outside.
// The volumes are doubles: the flux of the field (X - c)_perp / 2 (the part of X - c across the axis; its divergence
// is 1) through the cells and caps, plus the part of the cylinder inside the solid, whose flux is r / 2 times its area.
// That area is a line integral round its boundary - the cut curves on the patches: with z along the axis and phi
// round it, area = integral of -r z dphi. (The form is smooth all over the cylinder: no pole to correct for, and no
// point to classify. The radius need not be rational.)
//
// Refused (ncut_detail::Unsupported): a cap parallel to the axis that the cylinder crosses; a cylinder through a
// corner of a cap; a patch that lies on the cylinder or has a side (a curve) on it.
#pragma once
#include "nurbs_point.hpp"
#include "nurbs_faces.hpp"

namespace geonel::exact {

using CylinderCapRim = CapRim;  // (nurbs_point.hpp)
struct CylinderSplit {
  double volumeInside = 0, volumeOutside = 0;  // of the solid inside / outside the cylinder
  int cellsInside = 0, cellsOutside = 0;       // cells of the patches' arrangements
  int capsInside = 0, capsOutside = 0, capsCrossed = 0;  // caps wholly inside the cylinder, wholly outside, cut by it
  bool cuts = false;                           // the cylinder separates the boundary of the solid
  double cylinderArea = 0;                     // the area of the part of the cylinder inside the solid
  int rimLoops = -1;                           // the closed curves in which the cylinder enters and leaves the solid, counted exactly
                                               // (-1: not counted - the cylinder is cut short)
  bool rimSimple = true;                       // they do not cross or touch each other
  std::vector<Cad> cads;                       // the arrangement on each patch (not kept for a cylinder cut short)
  std::vector<std::vector<std::vector<int>>> side;  // per patch, per slab, per gap: -1 inside the cylinder, +1 outside
  std::vector<CylinderCapRim> capRims;         // the caps that the cylinder crosses (not for a cylinder cut short)
  int namedLoops = 0;                          // the loops of the rim that pass through vertices (the others: whole ellipses inside caps)
  std::vector<int> linkCap;                    // per piece of rim across a cap (rim.loopOfLink, rim.linkNodes): the cap
  std::vector<RimLink> links;                  // those pieces themselves
  RimLoops rim;                                // the rim itself: its loops, the nodes and pieces on the patches (not for a cylinder cut short)
};

namespace ncyl_detail {
// hb: null, or the height (as in CylinderSolid: the point c + h a) below which the cylinder counts - the solid is then
// split by the half-infinite cylinder { inside, (X - c).a < h a.a }.
inline CylinderSplit split(const NurbsSolid& A, const Cylinder& S, const Q* hb) {
  using namespace ncut_detail; using nsolid_detail::gauss;
  if (S.r2.sign() <= 0 || isZero(S.a)) throw BoolError("input", "splitByCylinder: the radius must be positive and the axis non-zero");
  CylinderSplit R; const SurfaceEq eq = equationOf(S); const D3 C = toD(S.c); const double r = std::sqrt(S.r2.toDouble()), PI = std::acos(-1.0);
  const Q aa = dot(S.a, S.a); const D3 ax = toD(S.a) * (1 / std::sqrt(aa.toDouble()));
  // |a|^2 w^2 (dist^2 - r^2) at a homogeneous point, exactly
  auto G = [&](const H4& h) { const V3 v(h[0] - S.c[0] * h[3], h[1] - S.c[1] * h[3], h[2] - S.c[2] * h[3]); const Q va = dot(v, S.a); return dot(v, v) * aa - va * va - S.r2 * aa * h[3] * h[3]; };
  auto perp = [&](const D3& X) { const D3 V = X - C; return V - ax * dotD(V, ax); };
  const bool bounded = hb != nullptr; const Q dB = bounded ? *hb * aa + dot(S.a, S.c) : Q(0);  // the bounding plane a.X = dB
  const double hD = bounded ? hb->toDouble() * std::sqrt(aa.toDouble()) : 0;                 // its height along the unit axis
  const SurfaceEq eqB = equationOf(S.a, dB);
  double flux[2] = {0, 0};  // [inside, outside]: the integral of (X - c)_perp . dA / 2 over that part of the solid's boundary
  double rimSum = 0;        // the integral of -r (z - h) dphi round the cylinder's part (h = 0 without a bound)
  // clip: leave out what is above the bound, by doubles (only where the integrand vanishes at the bound anyway)
  auto rimStep = [&](const D3& X, D3 T, const D3& NA, bool clip = false) {  // travelled along NS x NA: the cylinder's part lies on the inner side of the patch
    const D3 Vp = perp(X); if (dotD(T, crossD(Vp, NA)) < 0) T = T * -1.0;
    const double rho2 = dotD(Vp, Vp); if (rho2 < 1e-300) return;
    const double z = dotD(X - C, ax) - hD; if (clip && bounded && z > 0) return;
    rimSum += -r * z * dotD(crossD(Vp, T), ax) / rho2;
  };
  // ---- patches
  for (size_t pi = 0; pi < A.patches.size(); ++pi) {
    const BezierPatch& p = A.patches[pi]; const PatchChart ch = chartOf(p); const PatchCut cut = cutOnPatch(ch, eq);
    if (cut.onSurface) throw Unsupported("splitByCylinder: a patch lies on the cylinder");
    { static const int native[4] = {3, 1, 0, 2};  // PatchCut numbers the sides s = 0, s = 1, t = 0, t = 1
      for (int k = 0; k < 4; ++k) if (cut.side[k] && !nsolid_detail::isPoint(nativeSide(p, native[k]))) throw Unsupported("splitByCylinder: a side of a patch lies on the cylinder"); }
    std::vector<PatchCut> cuts{cut}; BiPoly rawB;
    if (bounded) {
      PatchCut cb = cutOnPatch(ch, eqB);
      if (cb.onSurface) continue;  // a flat patch in the bounding plane: square to the axis, no flux through it
      rawB = cb.raw; cuts.push_back(std::move(cb));
    }
    const int cylIdx = isConstant(cut.curve) ? -1 : 0;  // the cylinder's curve among the arrangement's
    Cad cad = arrangeOnPatch(cuts);
    const PatchD pd(p); const double sign = pi < A.flip.size() && A.flip[pi] ? -1 : 1;
    const int W = (int)cad.walls.size(); std::vector<std::vector<int>> gsAll;
    for (int s = 0; s + 1 < W; ++s) {
      const CadSlab& sl = cad.slabs[s]; std::vector<int> sides, gs;  // sides: -1 inside (the cylinder, below the bound), +1 not; gs: the side of the cylinder alone
      for (size_t g = 0; g + 1 < sl.order.size(); ++g) {
        const H4 h = p.evalH(sl.xs, sl.gapY(g)); const int sg = G(h).sign();
        if (sg == 0) throw PatchArrangeError("a cell's sample point lies on the cylinder (internal error)");
        int sb = -1; if (bounded) { sb = (S.a[0] * h[0] + S.a[1] * h[1] + S.a[2] * h[2] - dB * h[3]).sign(); if (sb == 0) throw PatchArrangeError("a cell's sample point lies in the bounding plane (internal error)"); }
        const int in = sg < 0 && sb < 0 ? -1 : 1;
        gs.push_back(sg); sides.push_back(in); (in < 0 ? R.cellsInside : R.cellsOutside)++;
      }
      // the arcs that are rim: arcs of the cylinder's curve across which the side of the cylinder changes, below the bound
      // (an arc does not cross the bounding plane inside a slab: exact, by the sign of the plane at its point on the sample line)
      std::vector<char> rimArc(sl.order.size(), 0); bool changes = false;
      for (size_t k = 1; k + 1 < sl.order.size(); ++k) {
        if (gs[k - 1] == gs[k] || (bounded && sl.curve[k] != cylIdx)) continue;
        if (bounded) { const int sb = signAt(rawB, AlgReal(sl.xs), sl.ys[k]); if (sb == 0) throw PatchArrangeError("an arc of the cylinder's cut lies in the bounding plane (internal error)"); if (sb > 0) continue; }
        rimArc[k] = 1; changes = true;
      }
      gsAll.push_back(gs);
      const double a = cad.walls[s].toDouble(), b = cad.walls[s + 1].toDouble();
      // the flux through the cells and the rim (the arcs across which the side changes), together, adaptively in x
      double left = 0; const Q wallA = npoint_detail::wallRational(cad.walls[s]), wallB = npoint_detail::wallRational(cad.walls[s + 1]);
      const std::vector<double> got = npoint_detail::wallIntegrate(3, [&](double gu, double gc, std::vector<double>& out) {
        const Q xq = npoint_detail::slabNode(wallA, wallB, gu, gc);  // (its distance from the nearer wall to many digits: see wallIntegrate)
        if (cad.walls[s].cmp(xq) >= 0 || cad.walls[s + 1].cmp(xq) <= 0) return;
        const std::vector<double> ys = arcHeights(cad, sl, xq);
        for (size_t g = 0; g + 1 < ys.size(); ++g) {
          const double y0 = ys[g], y1 = ys[g + 1]; double f = 0;
          for (int cj = 0; cj < 3; ++cj) for (auto [gt, wt] : gauss()) { D3 X, Xs, Xt; pd.at(xq.toDouble(), y0 + (y1 - y0) * (cj + gt) / 3, X, Xs, Xt); f += dotD(perp(X), crossD(Xs, Xt)) * wt / 3; }
          out[sides[g] > 0] += 0.5 * sign * f * (y1 - y0) * (b - a);
        }
        if (changes) for (size_t k = 1; k + 1 < ys.size(); ++k) {
          if (!rimArc[k]) continue;
          D3 X, Xs, Xt; pd.at(xq.toDouble(), ys[k], X, Xs, Xt);
          // the slope of the arc, from the cylinder's gradient at the point (along perp(X)) and the patch's tangents: the same
          // ratio as that of the derivatives of the equation on the patch, without the cancellation of that polynomial
          const double fx = dotD(perp(X), Xs), fy = dotD(perp(X), Xt); if (std::fabs(fy) < 1e-300) continue;
          const double before = rimSum; rimStep(X, (Xs + Xt * (-fx / fy)) * (b - a), crossD(Xs, Xt) * sign); out[2] += rimSum - before; rimSum = before;
        }
      }, &left);
      if (left > 1e-6) throw Unsupported("splitByCylinder: the volume did not converge on a patch (a cut that turns too sharply)");
      flux[0] += got[0]; flux[1] += got[1]; rimSum += got[2];
    }
    // lines s = const of the cut: rim when the equation changes sign across them (odd multiplicity), as in splitBySphere
    if (cut.sLines.deg() >= 1) {
      const Poly g = contentX(cut.raw);
      for (const AlgReal& a : AlgReal::roots(cut.sLines)) {
        if (a.cmp(Q(0)) <= 0 || a.cmp(Q(1)) >= 0) continue;
        int m = 0; for (Poly h = g; h.deg() >= 1 && a.signOf(h) == 0; h = derivative(h)) ++m;
        if (m == 0) throw PatchArrangeError("a line of the cut is not a root of the factor in s (internal error)");
        if (m % 2 == 0) continue;
        const double x = a.toDouble(); const int parts = 24;
        for (int ci = 0; ci < parts; ++ci) for (auto [gt, wt] : gauss()) { D3 X, Xs, Xt; pd.at(x, (ci + gt) / parts, X, Xs, Xt); rimStep(X, Xt * (wt / parts), crossD(Xs, Xt) * sign, true); }
      }
    }
    if (!bounded) { R.cads.push_back(std::move(cad)); R.side.push_back(std::move(gsAll)); }
  }
  // ---- caps. On a cap the integrand (X - c)_perp . n is linear.
  // A cap whose plane the axis pierces (at the rational point cp) is cut by an ellipse about cp: the part of the cap
  // inside the cylinder is bounded by the pieces of its edges inside the cylinder and by the arcs of the ellipse inside
  // the cap, and those arcs are rim. Decided exactly as for a sphere's circle (splitBySphere): where the edges cross the
  // cylinder; whether a rational direction from cp points at a part of the ellipse inside the cap (the parity of the
  // edges' crossings of that ray beyond the ellipse); that between two neighbouring directions there is at most one
  // crossing. The integrand vanishes at cp, so it is homogeneous of degree 1 about cp, and its integral over a region
  // is 1/3 of the integral of f (X - cp) x dX . n round the region.
  // A cap parallel to the axis is cut by two lines: only wholly inside or wholly outside is treated.
  const std::vector<nsolid_detail::Edge> es = nsolid_detail::edgesOf(A);
  std::vector<RimLink> capLinks; int capLoops = 0;  // the rim across the caps
  std::vector<CylinderCapRim> capRimsTmp;
  auto kc = [](const Q& v) { return Poly({v}); };
  for (const NurbsSolid::Cap& c : A.caps) {
    const Q na = dot(c.n, S.a);
    // with a bound: a cap wholly above it does not count; one that the bounding plane crosses must be clear of the cylinder
    int gate = 1;  // 1: counts, 0: above the bound, 2: crossed by the bounding plane
    if (bounded) {
      bool below = false, above = false;
      for (auto [pi, k] : c.edges) {
        const Poly hp = planeAlong(es[4 * pi + k].c, S.a, dB); std::vector<AlgReal> br{AlgReal(Q(0))};
        if (hp.deg() < 1) { const int sg = hp.eval(Q(0)).sign(); if (sg < 0) below = true; if (sg > 0) above = true; continue; }
        for (const AlgReal& u : AlgReal::roots(hp)) if (u.cmp(Q(0)) > 0 && u.cmp(Q(1)) < 0) br.push_back(u);
        br.push_back(AlgReal(Q(1)));
        for (size_t i = 0; i + 1 < br.size(); ++i) { const int sg = hp.eval(AlgReal::between(br[i], br[i + 1])).sign(); if (sg < 0) below = true; if (sg > 0) above = true; }
      }
      gate = below && above ? 2 : above ? 0 : 1;
    }
    const char* crossedMsg = "splitByCylinder: the bounding plane crosses a cap inside the cylinder";
    if (na.sign() == 0) {
      int in = 0, out = 0;
      for (auto [pi, k] : c.edges) {
        const std::vector<H4>& cv = es[4 * pi + k].c; std::vector<Q> hb[4]; for (const H4& h : cv) for (int j = 0; j < 4; ++j) hb[j].push_back(h[j]);
        const Poly w = bernToPower(hb[3]); Poly v[3]; for (int j = 0; j < 3; ++j) v[j] = bernToPower(hb[j]) + w * kc(-S.c[j]);
        const Poly va = v[0] * kc(S.a[0]) + v[1] * kc(S.a[1]) + v[2] * kc(S.a[2]);
        const Poly g = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]) * kc(aa) + va * va * kc(Q(-1)) + w * w * kc(-(S.r2 * aa));
        if (g.deg() >= 1) for (const AlgReal& t : AlgReal::roots(g)) if (t.cmp(Q(0)) >= 0 && t.cmp(Q(1)) <= 0) throw Unsupported("splitByCylinder: the cylinder crosses or touches an edge of a cap");
        const int sg = g.eval(Q(1, 2)).sign(); if (sg == 0) throw Unsupported("splitByCylinder: an edge of a cap lies on the cylinder");
        (sg < 0 ? in : out)++;
      }
      if (in && out) throw PatchArrangeError("the edges of a cap are on both sides of the cylinder without crossing it (internal error)");
      if (in > 0 && gate == 2) throw Unsupported(crossedMsg);
      const bool inside = in > 0 && gate == 1;  // (all outside: the strip between the two lines cannot lie inside a bounded cap without crossing its edges)
      const D3 nd = toD(c.n), nhat = nd * (1 / std::sqrt(dotD(nd, nd))), x0 = nd * (c.d.toDouble() / dotD(nd, nd));
      const D3 gradf = nhat - ax * dotD(ax, nhat);  // the gradient of f(X) = (X - c)_perp . nhat
      double f0 = 0, f1 = 0;
      for (auto [pi, k] : c.edges) { const std::vector<H4> cv = nsolid_detail::reversed(es[4 * pi + k].c);
        for (int ci = 0; ci < 4; ++ci) for (auto [gq, wq] : gauss()) { D3 X, dX; nsolid_detail::curveAt(cv, (ci + gq) / 4, X, dX); const double ar = dotD(crossD(X - x0, dX), nhat) * wq / 4; f0 += ar / 2; f1 += dotD(gradf, X - x0) * ar / 3; } }
      flux[inside ? 0 : 1] += 0.5 * (dotD(perp(x0), nhat) * f0 + f1); (inside ? R.capsInside : R.capsOutside)++;
      continue;
    }
    const V3 cp = S.c + S.a * ((c.d - dot(c.n, S.c)) / na); const D3 CP = toD(cp);
    const D3 nd = toD(c.n), nhat = nd * (1 / std::sqrt(dotD(nd, nd))), gradf = nhat - ax * dotD(ax, nhat);
    V3 e1; for (int j = 0; j < 3; ++j) { V3 ex(Q(0), Q(0), Q(0)); ex[j] = Q(1); e1 = cross(c.n, ex); if (!isZero(e1)) break; }
    const V3 e2 = cross(c.n, e1);  // e1, e2: a rational orthogonal frame of the plane, e1 x e2 along n
    const double l1 = std::sqrt(dot(e1, e1).toDouble()), l2 = std::sqrt(dot(e2, e2).toDouble());
    const D3 ea = toD(e1) * (1 / l1), eb = toD(e2) * (1 / l2);
    struct EdgeP { Poly p[3], w, g; const std::vector<H4>* cv; };  // p: the homogeneous point minus cp w
    struct Cross { int e; AlgReal u; double th; int patch = -1, side = -1, idx = -1, count = 0; };
    std::vector<EdgeP> eps; std::vector<Cross> xs; double inInt = 0, allInt = 0; bool allIn = true, anyIn = false;
    auto edgeInt = [&](const std::vector<H4>& cv, double ua, double ub) {  // in the cap's direction: against the edge's own
      double sum = 0;
      for (int ci = 0; ci < 4; ++ci) for (auto [gq, wq] : gauss()) { D3 X, dX; nsolid_detail::curveAt(cv, ua + (ub - ua) * (ci + gq) / 4, X, dX); sum -= dotD(gradf, X - CP) * dotD(crossD(X - CP, dX), nhat) * wq * (ub - ua) / 4; }
      return sum / 3;
    };
    if (gate == 0) { for (auto [pi, k] : c.edges) allInt += edgeInt(es[4 * pi + k].c, 0, 1); flux[1] += 0.5 * allInt; ++R.capsOutside; continue; }
    for (auto [pi, k] : c.edges) {
      EdgeP ep; ep.cv = &es[4 * pi + k].c; std::vector<Q> hb[4]; for (const H4& h : *ep.cv) for (int j = 0; j < 4; ++j) hb[j].push_back(h[j]);
      ep.w = bernToPower(hb[3]); Poly v[3]; for (int j = 0; j < 3; ++j) { const Poly x = bernToPower(hb[j]); v[j] = x + ep.w * kc(-S.c[j]); ep.p[j] = x + ep.w * kc(-cp[j]); }
      const Poly va = v[0] * kc(S.a[0]) + v[1] * kc(S.a[1]) + v[2] * kc(S.a[2]);
      ep.g = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]) * kc(aa) + va * va * kc(Q(-1)) + ep.w * ep.w * kc(-(S.r2 * aa));
      std::vector<AlgReal> br{AlgReal(Q(0))}; const size_t x0e = xs.size();
      if (ep.g.deg() < 1) { if (ep.g.eval(Q(0)).sign() == 0) throw Unsupported("splitByCylinder: an edge of a cap lies on the cylinder"); }
      else for (const AlgReal& u : AlgReal::roots(ep.g)) {
        const int c0 = u.cmp(Q(0)), c1 = u.cmp(Q(1)); if (c0 < 0 || c1 > 0) continue;
        if (c0 == 0 || c1 == 0) throw Unsupported("splitByCylinder: the cylinder passes through a corner of a cap");
        D3 X, dX; nsolid_detail::curveAt(*ep.cv, u.toDouble(), X, dX);
        xs.push_back({(int)eps.size(), u, std::atan2(dotD(X - CP, eb), dotD(X - CP, ea))}); br.push_back(u);
      }
      br.push_back(AlgReal(Q(1)));
      { // the place of each crossing among the cut points of the patch's side, counted upward along the side
        const bool up = nsolid_detail::sameCurve(*ep.cv, nativeSide(A.patches[pi], k)); const int cnt = (int)(xs.size() - x0e);
        for (size_t i = x0e; i < xs.size(); ++i) { int rank = 0; for (size_t j = x0e; j < xs.size(); ++j) if (j != i && AlgReal::cmp(xs[j].u, xs[i].u) < 0) ++rank;
          xs[i].patch = pi; xs[i].side = k; xs[i].count = cnt; xs[i].idx = up ? rank : cnt - 1 - rank; } }
      allInt += edgeInt(*ep.cv, 0, 1);
      for (size_t i = 0; i + 1 < br.size(); ++i) {
        if (ep.g.eval(AlgReal::between(br[i], br[i + 1])).sign() > 0) { allIn = false; continue; }
        if (gate == 2) throw Unsupported(crossedMsg);
        anyIn = true; inInt += edgeInt(*ep.cv, br[i].toDouble(), br[i + 1].toDouble());
      }
      eps.push_back(std::move(ep));
    }
    // the directions: inside every gap between two crossings (by their angles in doubles), at most a quarter turn apart
    std::sort(xs.begin(), xs.end(), [](const Cross& a, const Cross& b) { return a.th < b.th; });
    // (a direction may run into a corner of the cap or along an edge: then others are tried, placed differently in the gaps)
    std::vector<double> phis; std::vector<V3> dirs; std::vector<int> status, wedgeOf, gapFirst; int nD = 0;
    auto place = [&](double frac) {
      phis.clear(); dirs.clear(); status.clear(); wedgeOf.assign(xs.size(), -1); gapFirst.assign(xs.size(), 0);
      if (xs.empty()) phis = {frac, frac + 2 * PI / 3, frac + 4 * PI / 3};
      else for (size_t i = 0; i < xs.size(); ++i) {
        const double t0 = xs[i].th, gap = (i + 1 < xs.size() ? xs[i + 1].th : xs[0].th + 2 * PI) - t0;
        if (gap < 1e-7) throw Unsupported("splitByCylinder: two crossings of the cylinder with the edges of a cap are too close");
        gapFirst[i] = (int)phis.size();
        const int m = std::max(1, (int)std::ceil(gap / (PI / 2))); for (int j = 0; j < m; ++j) phis.push_back(t0 + gap * (j + frac) / m);
      }
      nD = (int)phis.size(); status.assign(nD, 0);
      for (int j = 0; j < nD; ++j) {
        const V3 d = e1 * nearQ(std::cos(phis[j]) / l1) + e2 * nearQ(std::sin(phis[j]) / l2), mq = cross(d, c.n); int count = 0;
        for (const EdgeP& ep : eps) {
          const Poly L = ep.p[0] * kc(mq[0]) + ep.p[1] * kc(mq[1]) + ep.p[2] * kc(mq[2]), F = ep.p[0] * kc(d[0]) + ep.p[1] * kc(d[1]) + ep.p[2] * kc(d[2]);
          if (L.deg() < 1) { if (L.eval(Q(0)).sign() == 0) throw Unsupported("splitByCylinder: an edge of a cap runs along a ray from the ellipse's centre"); continue; }
          for (const AlgReal& t : AlgReal::roots(L)) {
            const int c0 = t.cmp(Q(0)), c1 = t.cmp(Q(1)); if (c0 < 0 || c1 > 0) continue;
            const int sg = t.signOf(ep.g); if (sg < 0) continue;  // inside the ellipse (the centre itself may lie on an edge)
            if (sg == 0) throw Unsupported("splitByCylinder: a ray in a cap's plane passes through a crossing of the cylinder with an edge");
            if (t.signOf(F) < 0) continue;  // behind the centre
            if (c0 == 0 || c1 == 0 || t.signOf(derivative(L)) == 0) throw Unsupported("splitByCylinder: a ray in a cap's plane passes through a corner of the cap or touches an edge");
            ++count;  // beyond the ellipse
          }
        }
        status[j] = count % 2; dirs.push_back(d);
      }
      // between neighbouring directions: at most one crossing, and none where the two agree... or a touching one
      for (int j = 0; j < nD; ++j) {
        const V3 m0 = cross(c.n, dirs[j]), m1 = cross(dirs[(j + 1) % nD], c.n); int k = 0;
        for (size_t i = 0; i < xs.size(); ++i) {
          const EdgeP& ep = eps[xs[i].e];
          const int s0 = xs[i].u.signOf(ep.p[0] * kc(m0[0]) + ep.p[1] * kc(m0[1]) + ep.p[2] * kc(m0[2])), s1 = xs[i].u.signOf(ep.p[0] * kc(m1[0]) + ep.p[1] * kc(m1[1]) + ep.p[2] * kc(m1[2]));
          if (s0 > 0 && s1 > 0) { ++k; if (wedgeOf[i] >= 0) throw PatchArrangeError("a crossing lies between two pairs of directions (internal error)"); wedgeOf[i] = j; }
        }
        if (k > 1) throw Unsupported("splitByCylinder: crossings of the cylinder with a cap's edges could not be separated");
        if (k == 0 && status[j] != status[(j + 1) % nD]) throw PatchArrangeError("the ellipse changes side of a cap without crossing its boundary (internal error)");
      }
      for (int w : wedgeOf) if (w < 0) throw Unsupported("splitByCylinder: a crossing of the cylinder with a cap's edge lies on a ray");
    };
    { static const double fracs[4] = {0.5, 0.37, 0.61, 0.29};
      for (int a = 0;; ++a) { try { place(fracs[a]); break; } catch (const Unsupported&) { if (a == 3) throw; } } }
    // the arcs inside the cap: the point of the ellipse in the direction u(th) is cp + rho u with rho = r / |u_perp|
    auto arc = [&](double t0, double t1) {
      while (t1 < t0) t1 += 2 * PI;
      while (t1 - t0 > 2 * PI) t1 -= 2 * PI;
      if (gate == 2) throw Unsupported(crossedMsg);
      anyIn = true; const int parts = std::max(2, (int)std::ceil((t1 - t0) / 0.2));
      for (int ci = 0; ci < parts; ++ci) for (auto [gq, wq] : gauss()) {
        const double th = t0 + (t1 - t0) * (ci + gq) / parts, w = wq * (t1 - t0) / parts; const D3 u = ea * std::cos(th) + eb * std::sin(th), du = eb * std::cos(th) - ea * std::sin(th);
        const double ua = dotD(u, ax), q2 = 1 - ua * ua, rho = r / std::sqrt(q2), drho = r * ua * dotD(du, ax) / (q2 * std::sqrt(q2));
        inInt += dotD(gradf, u) * rho * rho * rho * w / 3;  // (X - cp) x dX = rho^2 n dth
        rimStep(CP + u * rho, (u * drho + du * rho) * w, nhat);
      }
    };
    for (int j = 0; j < nD; ++j) {
      const int j1 = (j + 1) % nD; int at = -1; for (size_t i = 0; i < xs.size(); ++i) if (wedgeOf[i] == j) at = (int)i;
      if (at < 0) { if (status[j]) arc(phis[j], phis[j1]); }
      else { if (status[j]) arc(phis[j], xs[at].th); if (status[j1]) arc(xs[at].th, phis[j1]); }
    }
    // the same arcs as pieces of rim: between two neighbouring crossings the directions agree, so the arc between them is
    // inside the cap or not as a whole; without crossings the whole curve is one loop
    CylinderCapRim cr; cr.cap = (int)(&c - &A.caps[0]); cr.cp = cp; cr.dirs = dirs; cr.dirAngles = phis; cr.status = status; cr.wedgeOf = wedgeOf; cr.gapFirst = gapFirst;
    for (const Cross& x : xs) cr.crossings.push_back({x.e, x.u, x.th});
    cr.loopOfGap.assign(xs.size(), -1);  // (for now: the number of the link, or of the free loop; turned into loops below)
    if (xs.empty()) { if (status[0]) cr.freeLoop = capLoops++; }
    else for (size_t i = 0; i < xs.size(); ++i) if (status[gapFirst[i]]) { const Cross& a = xs[i]; const Cross& b = xs[(i + 1) % xs.size()];
      cr.loopOfGap[i] = (int)capLinks.size();
      capLinks.push_back(RimLink{{a.patch, b.patch}, {a.side, b.side}, {a.idx, b.idx}, {a.count, b.count}}); R.linkCap.push_back(cr.cap); }
    capRimsTmp.push_back(std::move(cr));
    bool ellipseIn = false; for (int j = 0; j < nD; ++j) ellipseIn = ellipseIn || status[j];
    flux[0] += 0.5 * inInt; flux[1] += 0.5 * (allInt - inInt);
    if (!anyIn) ++R.capsOutside; else if (allIn && !ellipseIn) ++R.capsInside; else ++R.capsCrossed;
  }
  R.cuts = R.capsCrossed || ((R.cellsInside || R.capsInside) && (R.cellsOutside || R.capsOutside));
  R.cylinderArea = rimSum;
  if (!bounded) {
    RimLoops rl = rimLoops(A, R.cads, R.side, capLinks, capLoops); R.rimLoops = rl.loops; R.rimSimple = rl.simple; R.namedLoops = rl.namedLoops;
    for (CylinderCapRim& cr : capRimsTmp) { for (int& l : cr.loopOfGap) if (l >= 0) l = rl.loopOfLink[l]; if (cr.freeLoop >= 0) cr.freeLoop += rl.namedLoops; }
    R.capRims = std::move(capRimsTmp); R.rim = std::move(rl); R.links = capLinks;
  }
  if (R.cylinderArea < -1e-6 * r * r) throw PatchArrangeError("the area of the cylinder's part is negative (internal error)");
  R.volumeInside = flux[0] + 0.5 * r * R.cylinderArea; R.volumeOutside = flux[1] - 0.5 * r * R.cylinderArea;
  return R;
}
}  // namespace ncyl_detail

// The solid split by the infinite cylinder.
inline CylinderSplit splitByCylinder(const NurbsSolid& A, const Cylinder& S) { return ncyl_detail::split(A, S, nullptr); }

// The part of the (infinite) cylinder inside the solid as faces: how many pieces, the Euler characteristic, and which
// loops of the rim bound which face (nurbs_faces.hpp). The cylinder is a sphere less its two ends at infinity, and
// those lie outside the solid: the root is the end in the direction of the axis (outside - nothing to classify), and
// the meridians are the two rulings in which a rational plane through the axis meets the cylinder (the plane is
// rational whatever the radius).
// Where the cylinder crosses a cap (a hole through a plate), the rim runs along arcs of an ellipse in the cap, and a
// ruling may cross such an arc. The axis pierces the cap's plane in the rational point cp, so the point Z where a
// ruling of the plane m meets the cap's plane lies on the ray from cp in the rational direction dir = +-(n_cap x m).
// Which arc of the ellipse that ray points at - hence whether Z is in the cap, and on which loop - is read off the
// rational directions that splitByCylinder verified (rational cross products), and where a crossing of the ellipse
// with an edge of the cap lies in the same wedge, off the sign of one polynomial at that crossing's root. The height
// of Z along the axis is alpha + beta sqrt(kappa) with rational alpha, beta, kappa.
// Refused (ncut_detail::Unsupported): a rim that is not made of simple loops; loops that none of the planes tried
// meets cleanly.
using CylinderFaces = SurfaceFaces;
namespace ncyl_detail {
// the loop of the rim on which the ellipse's point in the direction dir (from cp, in the cap's plane) lies; -1: not in the cap
inline int capArcLoop(const NurbsSolid& A, const std::vector<nsolid_detail::Edge>& es, const CylinderCapRim& cr, const V3& dir) {
  using namespace ncut_detail;
  if (cr.crossings.empty()) return cr.freeLoop;
  const NurbsSolid::Cap& c = A.caps[cr.cap]; const int nD = (int)cr.dirs.size(), nX = (int)cr.crossings.size();
  auto gapOfDir = [&](int j) { int g = 0; for (int i = 0; i < nX; ++i) if (cr.gapFirst[i] <= j) g = i; return g; };
  int wedge = -1;
  for (int j = 0; j < nD; ++j) {
    const V3& d0 = cr.dirs[j]; const V3& d1 = cr.dirs[(j + 1) % nD];
    const int s0 = dot(c.n, cross(d0, dir)).sign(), s1 = dot(c.n, cross(dir, d1)).sign();
    if (s0 == 0 && dot(d0, dir).sign() > 0) return cr.loopOfGap[gapOfDir(j)];  // the very direction that was verified
    if (s0 > 0 && s1 > 0) { if (wedge >= 0) throw PatchArrangeError("a direction lies in two wedges (internal error)"); wedge = j; }
  }
  if (wedge < 0) throw Unsupported("a ray in a cap's plane could not be placed among the verified directions");
  int at = -1; for (int i = 0; i < nX; ++i) if (cr.wedgeOf[i] == wedge) at = i;
  if (at < 0) return cr.loopOfGap[gapOfDir(wedge)];
  // the crossing in this wedge: is it ahead of dir (counter-clockwise about n) or behind?
  const auto [pi, k] = c.edges[cr.crossings[at].edge]; const std::vector<H4>& cv = es[4 * pi + k].c;
  std::vector<Q> hb[4]; for (const H4& h : cv) for (int j = 0; j < 4; ++j) hb[j].push_back(h[j]);
  const Poly w = bernToPower(hb[3]); const V3 qv = cross(c.n, dir); Poly P;
  for (int j = 0; j < 3; ++j) P = P + (bernToPower(hb[j]) + w * Poly({Q(0) - cr.cp[j]})) * Poly({qv[j]});  // w (X - cp) . (n x dir)
  const int sgn = cr.crossings[at].u.signOf(P);
  if (sgn == 0) throw Unsupported("a ray in a cap's plane passes through a crossing of the cylinder with an edge");
  return cr.loopOfGap[sgn > 0 ? (at + nX - 1) % nX : at];  // ahead: dir is still in the gap before the crossing
}
// The point of the cap's ellipse in the direction dir (from cp, in the cap's plane), cp + sqrt(kappa) dir, as a crossing
// of a ruling: its loop (-1: not in the cap), its side of the axis by the direction h, and its height along the axis
// from S.c, alpha + beta sqrt(kappa).
inline ExtraCrossing crossingOnCap(const NurbsSolid& A, const std::vector<nsolid_detail::Edge>& es, const Cylinder& S, const CylinderCapRim& cr, const V3& dir, const V3& h) {
  const int loop = capArcLoop(A, es, cr, dir);
  const Q da = dot(dir, S.a), perp2 = dot(dir, dir) - da * da / dot(S.a, S.a);
  if (perp2.sign() <= 0) throw ncut_detail::Unsupported("a ray in a cap's plane runs along the axis");
  return {dot(h, dir).sign(), dot(S.a, cr.cp - S.c), da, S.r2 / perp2, loop};
}
}  // namespace ncyl_detail
inline CylinderFaces cylinderFaces(const NurbsSolid& A, const Cylinder& S) {
  using namespace ncut_detail;
  const CylinderSplit base = splitByCylinder(A, S);
  if (!base.rimSimple) throw Unsupported("cylinderFaces: the rim is not made of simple loops");
  const Q aa = dot(S.a, S.a);
  auto G = [&](const H4& h) { const V3 v(h[0] - S.c[0] * h[3], h[1] - S.c[1] * h[3], h[2] - S.c[2] * h[3]); const Q va = dot(v, S.a); return dot(v, v) * aa - va * va - S.r2 * aa * h[3] * h[3]; };
  V3 e1; for (int j = 0; j < 3; ++j) { V3 ex(Q(0), Q(0), Q(0)); ex[j] = Q(1); e1 = cross(S.a, ex); if (!isZero(e1)) break; }
  const V3 e2 = cross(S.a, e1);  // e1, e2: rational, at right angles to the axis
  static const int M[][2] = {{1, 0}, {0, 1}, {1, 1}, {1, -1}, {2, 1}, {1, 2}, {2, -1}, {1, -2}, {3, 1}, {1, 3}, {3, -1}, {1, -3}, {3, 2}, {2, 3}, {3, -2}, {2, -3}};
  std::vector<V3> normals; for (const auto& mm : M) normals.push_back(e1 * Q(BigInt((long long)mm[0]), BigInt(1LL)) + e2 * Q(BigInt((long long)mm[1]), BigInt(1LL)));
  ExtraCrossings extra;
  const std::vector<nsolid_detail::Edge> es = nsolid_detail::edgesOf(A);
  if (base.capsCrossed) extra = [&](const V3& m, const V3& h) {
    std::vector<ExtraCrossing> out;
    for (const CylinderCapRim& cr : base.capRims) {
      bool any = cr.freeLoop >= 0; for (int l : cr.loopOfGap) any = any || l >= 0;
      if (!any) continue;
      const V3 d0 = cross(A.caps[cr.cap].n, m); if (isZero(d0)) throw Unsupported("a meridian's plane is parallel to a cap");
      for (int sg = -1; sg <= 1; sg += 2) {
        const ExtraCrossing e = ncyl_detail::crossingOnCap(A, es, S, cr, d0 * Q(BigInt((long long)sg), BigInt(1LL)), h);
        if (e.loop < 0) continue;
        if (e.half == 0) throw Unsupported("a ray in a cap's plane runs along the axis");
        out.push_back(e);
      }
    }
    return out;
  };
  return nfaces_detail::facesOnSurface(A, base.cads, base.rim, equationOf(S), G, S.a, S.c, normals, -1, false, extra);
}

// The solid split by the half-infinite cylinder below the height h: the points inside the cylinder with
// (X - c).a < h a.a (h as in CylinderSolid). The flat end adds nothing to the flux (the field is across the axis), and
// with the form -r (z - h) dphi the end's circle adds nothing to the area of the cylinder's part: only the rim below h
// counts. Refused in addition: a cap of the solid that the plane of the end crosses inside the cylinder.
// (cylinderArea is the area of the cylinder's part below h; volumeOutside is the rest of the solid.)
inline CylinderSplit splitByCylinderBelow(const NurbsSolid& A, const Cylinder& S, const Q& h) { return ncyl_detail::split(A, S, &h); }

// The solid and a finite cylinder (a blind hole, a boss): the part between the two ends is the difference of two
// half-infinite ones.
struct CylinderSolidSplit { double volumeInside = 0, volumeOutside = 0; };
inline CylinderSolidSplit splitByCylinderSolid(const NurbsSolid& A, const CylinderSolid& B) {
  if (!(B.h0 < B.h1)) throw BoolError("input", "splitByCylinderSolid: the heights are not in order");
  const CylinderSplit lo = splitByCylinderBelow(A, B.cyl, B.h0), hi = splitByCylinderBelow(A, B.cyl, B.h1);
  CylinderSolidSplit R; R.volumeInside = hi.volumeInside - lo.volumeInside; R.volumeOutside = hi.volumeOutside + lo.volumeInside;
  return R;
}

}  // namespace geonel::exact
