// nurbs_sphere.hpp - a NURBS solid and a ball: which part of the boundary is inside, and the two volumes (M5).
//
// The first Boolean-like result with a curved partner. What is decided is exact:
//   - every cell of every patch's arrangement with the sphere's cut curve is inside or outside the ball (the sign of
//     the sphere's equation in a rational point of the cell),
//   - whether one point of the sphere (a "pole") is inside the solid (classifyPoint).
// The volumes are doubles (for checking and display), as everywhere: the flux of (X - c) through the cells, plus the
// part of the sphere inside the solid, whose flux is r times its area. That area is a line integral round its
// boundary - the cut curves on the patches: with z the height over the centre along an axis and phi the angle about
// it, area = integral of r (r - z) dphi, plus the whole sphere's 4 pi r^2 when the pole at z = -r is inside the solid.
//
// Refused (ncut_detail::Unsupported): a radius that is not rational; a patch that lies on the sphere, or has a side on
// it; a sphere through a corner of a cap, or touching special positions of a cap's boundary.
#pragma once
#include "nurbs_point.hpp"
#include "nurbs_faces.hpp"

namespace geonel::exact {

struct SphereSplit {
  double volumeInside = 0, volumeOutside = 0;  // of the solid inside / outside the ball
  int cellsInside = 0, cellsOutside = 0;       // cells of the patches' arrangements
  int capsInside = 0, capsOutside = 0, capsCrossed = 0;  // caps wholly inside the ball, wholly outside, cut by the sphere
  bool cuts = false;                           // the sphere separates the boundary of the solid
  double sphereArea = 0;                       // the area of the part of the sphere inside the solid
  int poleInside = 0;                          // the pole used: +1 inside the solid, -1 outside
  int poleAxis = 2, poleSign = -1;             // which: the point c + poleSign r e_poleAxis
  int rimLoops = -1;                           // the closed curves in which the sphere enters and leaves the solid, counted exactly
                                               // (-1: not counted)
  bool rimSimple = true;                       // they do not cross or touch each other
  std::vector<Cad> cads;                       // the arrangement on each patch
  std::vector<std::vector<std::vector<int>>> side;  // per patch, per slab, per gap: -1 inside the ball, +1 outside
  std::vector<CapRim> capRims;                 // per cap that the sphere crosses: the circle and its arcs
  std::vector<int> linkCap;                    // per piece of rim across a cap (rim.loopOfLink, rim.linkNodes): the cap
  RimLoops rim;                                // the rim itself: its loops, the nodes and pieces on the patches
};

inline SphereSplit splitBySphere(const NurbsSolid& A, const Sphere& S) {
  using namespace ncut_detail; using nsolid_detail::gauss;
  Q rq; if (S.r2.sign() <= 0 || !nurbs_detail::rationalSqrt(S.r2, rq)) throw Unsupported("splitBySphere: the radius is not a positive rational");
  SphereSplit R; const SurfaceEq eq = equationOf(S); const D3 C = toD(S.c); const double r = rq.toDouble(), PI = std::acos(-1.0);
  const Q cc = dot(S.c, S.c) - S.r2;
  auto G = [&](const H4& h) { return h[0] * h[0] + h[1] * h[1] + h[2] * h[2] - Q(2) * (S.c[0] * h[0] + S.c[1] * h[1] + S.c[2] * h[2]) * h[3] + cc * h[3] * h[3]; };  // w^2 (|X - c|^2 - r^2)
  double flux[2] = {0, 0};  // [inside, outside]: the integral of (X - c).dA over that part of the solid's boundary
  struct Sample { D3 X, T; };  // a point of the boundary of the sphere's part, and its tangent times the weight
  std::vector<Sample> rim;
  // ---- patches
  for (size_t pi = 0; pi < A.patches.size(); ++pi) {
    const BezierPatch& p = A.patches[pi]; const PatchChart ch = chartOf(p); const PatchCut cut = cutOnPatch(ch, eq);
    if (cut.onSurface) throw Unsupported("splitBySphere: a patch lies on the sphere");
    // (a side that is a single point - a pole of a solid of revolution - may lie on the sphere: it is no curve)
    { static const int native[4] = {3, 1, 0, 2};  // PatchCut numbers the sides s = 0, s = 1, t = 0, t = 1
      for (int k = 0; k < 4; ++k) if (cut.side[k] && !nsolid_detail::isPoint(nativeSide(p, native[k]))) throw Unsupported("splitBySphere: a side of a patch lies on the sphere"); }
    Cad cad = arrangeOnPatch({cut});
    const PatchD pd(p); const double sign = pi < A.flip.size() && A.flip[pi] ? -1 : 1;
    std::vector<std::vector<int>> sidesAll; const int W = (int)cad.walls.size();
    for (int s = 0; s + 1 < W; ++s) {
      const CadSlab& sl = cad.slabs[s]; std::vector<int> sides;
      for (size_t g = 0; g + 1 < sl.order.size(); ++g) {
        const int sg = G(p.evalH(sl.xs, sl.gapY(g))).sign();
        if (sg == 0) throw PatchArrangeError("a cell's sample point lies on the sphere (internal error)");
        sides.push_back(sg); (sg < 0 ? R.cellsInside : R.cellsOutside)++;
      }
      const double a = cad.walls[s].toDouble(), b = cad.walls[s + 1].toDouble();
      // the flux through the cells, and the rim: the arcs across which the side changes bound the part of the sphere
      // inside the solid; it lies on the inner side of the patch, so with the sphere's normal NS and the patch's outward
      // normal NA it is travelled along NS x NA. Adaptively in x; the rim's form depends on the pole, which is chosen
      // later, so the rule is steered by the tangent and by (X - C) x tangent, and the samples are kept with their weights.
      bool changes = false; for (size_t k = 1; k < sides.size(); ++k) changes = changes || sides[k - 1] != sides[k];
      std::vector<std::vector<Sample>> at; std::vector<std::pair<int, double>> used; double left = 0;
      const Q wallA = npoint_detail::wallRational(cad.walls[s]), wallB = npoint_detail::wallRational(cad.walls[s + 1]);
      const std::vector<double> got = npoint_detail::wallIntegrate(8, [&](double gu, double gc, std::vector<double>& out) {
        at.emplace_back();
        const Q xq = npoint_detail::slabNode(wallA, wallB, gu, gc);  // (its distance from the nearer wall to many digits: see wallIntegrate)
        if (cad.walls[s].cmp(xq) >= 0 || cad.walls[s + 1].cmp(xq) <= 0) return;
        const std::vector<double> ys = arcHeights(cad, sl, xq);
        for (size_t g = 0; g + 1 < ys.size(); ++g) {
          const double y0 = ys[g], y1 = ys[g + 1]; double f = 0;
          for (int cj = 0; cj < 3; ++cj) for (auto [gt, wt] : gauss()) { D3 X, Xs, Xt; pd.at(xq.toDouble(), y0 + (y1 - y0) * (cj + gt) / 3, X, Xs, Xt); f += dotD(X - C, crossD(Xs, Xt)) * wt / 3; }
          out[sides[g] > 0] += sign * f * (y1 - y0) * (b - a);
        }
        if (changes) for (size_t k = 1; k + 1 < ys.size(); ++k) {
          if (sides[k - 1] == sides[k]) continue;
          D3 X, Xs, Xt; pd.at(xq.toDouble(), ys[k], X, Xs, Xt);
          // the slope of the arc, from the sphere's gradient at the point (along X - C) and the patch's tangents: the same
          // ratio as that of the derivatives of the equation on the patch, without the cancellation of that polynomial
          const double fx = dotD(X - C, Xs), fy = dotD(X - C, Xt); if (std::fabs(fy) < 1e-300) continue;
          D3 T = (Xs + Xt * (-fx / fy)) * (b - a); const D3 NA = crossD(Xs, Xt) * sign;
          if (dotD(T, crossD(X - C, NA)) < 0) T = T * -1.0;
          at.back().push_back({X, T}); const D3 M = crossD(X - C, T);
          out[2] += T.x; out[3] += T.y; out[4] += T.z; out[5] += M.x; out[6] += M.y; out[7] += M.z;
        }
      }, &left, &used);
      if (left > 1e-6 * (1 + r * r)) throw Unsupported("splitBySphere: the volume did not converge on a patch (a cut that turns too sharply)");
      flux[0] += got[0]; flux[1] += got[1];
      for (const auto& [call, wgt] : used) for (const Sample& sm : at[call]) rim.push_back({sm.X, sm.T * wgt});
      sidesAll.push_back(std::move(sides));
    }
    // Lines s = const of the cut (a ball on the axis of a solid of revolution cuts circles of latitude). The sphere's
    // equation on the patch is (s - a)^m H(s, t): it changes sign across the line exactly when m is odd, and then the
    // whole line is rim (exact: the multiplicity of a in the factor in s alone). A line of even multiplicity is a
    // line of contact and bounds nothing.
    if (cut.sLines.deg() >= 1) {
      const Poly g = contentX(cut.raw);
      for (const AlgReal& a : AlgReal::roots(cut.sLines)) {
        if (a.cmp(Q(0)) <= 0 || a.cmp(Q(1)) >= 0) continue;
        int m = 0; for (Poly h = g; h.deg() >= 1 && a.signOf(h) == 0; h = derivative(h)) ++m;
        if (m == 0) throw PatchArrangeError("a line of the cut is not a root of the factor in s (internal error)");
        if (m % 2 == 0) continue;
        const double x = a.toDouble(); const int parts = 24;
        for (int ci = 0; ci < parts; ++ci) for (auto [gt, wt] : gauss()) {
          D3 X, Xs, Xt; pd.at(x, (ci + gt) / parts, X, Xs, Xt);
          D3 T = Xt * (wt / parts); const D3 NA = crossD(Xs, Xt) * sign;
          if (dotD(T, crossD(X - C, NA)) < 0) T = T * -1.0;
          rim.push_back({X, T});
        }
      }
    }
    R.cads.push_back(std::move(cad)); R.side.push_back(std::move(sidesAll));
  }
  // ---- caps. A cap whose plane the sphere crosses is cut by a circle: the part of the cap inside the ball is bounded
  // by the pieces of its edges inside the ball and by the arcs of the circle inside the cap, and those arcs are rim.
  // Exact: where the edges cross the sphere (roots along each edge); whether a rational direction from the circle's
  // centre points at a part of the circle inside the cap (the parity of the edges' crossings of that ray beyond the
  // circle); and that between two neighbouring directions the circle crosses the edges at most once.
  const std::vector<nsolid_detail::Edge> es = nsolid_detail::edgesOf(A);
  std::vector<RimLink> capLinks; int capLoops = 0;  // the rim across the caps
  for (const NurbsSolid::Cap& c : A.caps) {
    const Q nn = dot(c.n, c.n), dist = dot(c.n, S.c) - c.d;
    D3 area{0, 0, 0}; for (auto [pi, k] : c.edges) area = area + nsolid_detail::curveArea(nsolid_detail::reversed(es[4 * pi + k].c));
    const D3 nd = toD(c.n); const D3 x0 = nd * (c.d.toDouble() / dotD(nd, nd));  // a point of the cap's plane
    // integral of X x dX / 2 is the vector area; (X - c).n is the same all over the cap
    if (cmp(dist * dist, S.r2 * nn) >= 0) { flux[1] += dotD(x0 - C, area); ++R.capsOutside; continue; }
    const V3 cp = S.c - c.n * (dist / nn); const D3 CP = toD(cp); const double rho = std::sqrt((S.r2 - dist * dist / nn).toDouble());  // the circle
    V3 e1; for (int j = 0; j < 3; ++j) { V3 ax(Q(0), Q(0), Q(0)); ax[j] = Q(1); e1 = cross(c.n, ax); if (!isZero(e1)) break; }
    const V3 e2 = cross(c.n, e1);  // e1, e2: a rational orthogonal frame of the plane, e1 x e2 along n
    const double l1 = std::sqrt(dot(e1, e1).toDouble()), l2 = std::sqrt(dot(e2, e2).toDouble());
    const D3 ea = toD(e1) * (1 / l1), eb = toD(e2) * (1 / l2), nhat = nd * (1 / std::sqrt(dotD(nd, nd)));
    struct EdgeP { Poly p[3], w, g; const std::vector<H4>* cv; };  // p: the homogeneous point minus cp w
    struct Cross { int e; AlgReal u; double th; int patch = -1, side = -1, idx = -1, count = 0; };
    std::vector<EdgeP> eps; std::vector<Cross> xs; D3 inArea{0, 0, 0}; bool allIn = true, anyIn = false;
    auto kc = [](const Q& v) { return Poly({v}); };
    for (auto [pi, k] : c.edges) {
      EdgeP ep; ep.cv = &es[4 * pi + k].c; std::vector<Q> hb[4]; for (const H4& h : *ep.cv) for (int j = 0; j < 4; ++j) hb[j].push_back(h[j]);
      const Poly x = bernToPower(hb[0]), y = bernToPower(hb[1]), z = bernToPower(hb[2]); ep.w = bernToPower(hb[3]);
      ep.g = x * x + y * y + z * z + (x * kc(S.c[0]) + y * kc(S.c[1]) + z * kc(S.c[2])) * ep.w * kc(Q(-2)) + ep.w * ep.w * kc(cc);
      ep.p[0] = x + ep.w * kc(-cp[0]); ep.p[1] = y + ep.w * kc(-cp[1]); ep.p[2] = z + ep.w * kc(-cp[2]);
      std::vector<AlgReal> br{AlgReal(Q(0))}; const size_t x0e = xs.size();
      if (ep.g.deg() < 1) { if (ep.g.eval(Q(0)).sign() == 0) throw Unsupported("splitBySphere: an edge of a cap lies on the sphere"); }
      else for (const AlgReal& u : AlgReal::roots(ep.g)) {
        const int c0 = u.cmp(Q(0)), c1 = u.cmp(Q(1)); if (c0 < 0 || c1 > 0) continue;
        if (c0 == 0 || c1 == 0) throw Unsupported("splitBySphere: the sphere passes through a corner of a cap");
        D3 X, dX; nsolid_detail::curveAt(*ep.cv, u.toDouble(), X, dX);
        xs.push_back({(int)eps.size(), u, std::atan2(dotD(X - CP, eb), dotD(X - CP, ea))}); br.push_back(u);
      }
      br.push_back(AlgReal(Q(1)));
      { // the place of each crossing among the cut points of the patch's side, counted upward along the side
        const bool up = nsolid_detail::sameCurve(*ep.cv, nativeSide(A.patches[pi], k)); const int cnt = (int)(xs.size() - x0e);
        for (size_t i = x0e; i < xs.size(); ++i) { int rank = 0; for (size_t j = x0e; j < xs.size(); ++j) if (j != i && AlgReal::cmp(xs[j].u, xs[i].u) < 0) ++rank;
          xs[i].patch = pi; xs[i].side = k; xs[i].count = cnt; xs[i].idx = up ? rank : cnt - 1 - rank; } }
      for (size_t i = 0; i + 1 < br.size(); ++i) {  // the pieces of the edge inside the ball (in the cap's direction: against the edge's own)
        if (ep.g.eval(AlgReal::between(br[i], br[i + 1])).sign() > 0) { allIn = false; continue; }
        anyIn = true; const double ua = br[i].toDouble(), ub = br[i + 1].toDouble();
        for (int ci = 0; ci < 4; ++ci) for (auto [gq, wq] : gauss()) { D3 X, dX; nsolid_detail::curveAt(*ep.cv, ua + (ub - ua) * (ci + gq) / 4, X, dX); inArea = inArea + crossD(X - CP, dX) * (-0.5 * wq * (ub - ua) / 4); }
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
        if (gap < 1e-7) throw Unsupported("splitBySphere: two crossings of the sphere with the edges of a cap are too close");
        gapFirst[i] = (int)phis.size();
        const int m = std::max(1, (int)std::ceil(gap / (PI / 2))); for (int j = 0; j < m; ++j) phis.push_back(t0 + gap * (j + frac) / m);
      }
      nD = (int)phis.size(); status.assign(nD, 0);
      for (int j = 0; j < nD; ++j) {
        const V3 d = e1 * nearQ(std::cos(phis[j]) / l1) + e2 * nearQ(std::sin(phis[j]) / l2), mq = cross(d, c.n); int count = 0;
        for (const EdgeP& ep : eps) {
          const Poly L = ep.p[0] * kc(mq[0]) + ep.p[1] * kc(mq[1]) + ep.p[2] * kc(mq[2]), F = ep.p[0] * kc(d[0]) + ep.p[1] * kc(d[1]) + ep.p[2] * kc(d[2]);
          if (L.deg() < 1) { if (L.eval(Q(0)).sign() == 0) throw Unsupported("splitBySphere: an edge of a cap runs along a ray from the circle's centre"); continue; }
          for (const AlgReal& t : AlgReal::roots(L)) {
            const int c0 = t.cmp(Q(0)), c1 = t.cmp(Q(1)); if (c0 < 0 || c1 > 0) continue;
            const int sg = t.signOf(ep.g); if (sg < 0) continue;  // inside the circle (the centre itself may lie on an edge)
            if (sg == 0) throw Unsupported("splitBySphere: a ray in a cap's plane passes through a crossing of the sphere with an edge");
            if (t.signOf(F) < 0) continue;  // behind the centre
            if (c0 == 0 || c1 == 0 || t.signOf(derivative(L)) == 0) throw Unsupported("splitBySphere: a ray in a cap's plane passes through a corner of the cap or touches an edge");
            ++count;  // beyond the circle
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
        if (k > 1) throw Unsupported("splitBySphere: crossings of the sphere with a cap's edges could not be separated");
        if (k == 0 && status[j] != status[(j + 1) % nD]) throw PatchArrangeError("the circle changes side of a cap without crossing its boundary (internal error)");
      }
      for (int w : wedgeOf) if (w < 0) throw Unsupported("splitBySphere: a crossing of the sphere with a cap's edge lies on a ray");
    };
    { static const double fracs[4] = {0.5, 0.37, 0.61, 0.29};
      for (int a = 0;; ++a) { try { place(fracs[a]); break; } catch (const Unsupported&) { if (a == 3) throw; } } }
    // the arcs inside the cap: area, and rim (the sphere's part lies behind the cap: along NS x n)
    auto arc = [&](double t0, double t1) {
      while (t1 < t0) t1 += 2 * PI;
      while (t1 - t0 > 2 * PI) t1 -= 2 * PI;
      anyIn = true; inArea = inArea + nhat * (0.5 * rho * rho * (t1 - t0));
      const int parts = std::max(2, (int)std::ceil((t1 - t0) / 0.2));
      for (int ci = 0; ci < parts; ++ci) for (auto [gq, wq] : gauss()) {
        const double th = t0 + (t1 - t0) * (ci + gq) / parts; const D3 X = CP + (ea * std::cos(th) + eb * std::sin(th)) * rho;
        D3 T = (eb * std::cos(th) - ea * std::sin(th)) * (rho * wq * (t1 - t0) / parts);
        if (dotD(T, crossD(X - C, nhat)) < 0) T = T * -1.0;
        rim.push_back({X, T});
      }
    };
    for (int j = 0; j < nD; ++j) {
      const int j1 = (j + 1) % nD; int at = -1; for (size_t i = 0; i < xs.size(); ++i) if (wedgeOf[i] == j) at = (int)i;
      if (at < 0) { if (status[j]) arc(phis[j], phis[j1]); }
      else { if (status[j]) arc(phis[j], xs[at].th); if (status[j1]) arc(xs[at].th, phis[j1]); }
    }
    // the same arcs as pieces of rim: between two neighbouring crossings the directions agree, so the arc between them is
    // inside the cap or not as a whole; without crossings the whole curve is one loop
    CapRim cr; cr.cap = (int)(&c - &A.caps[0]); cr.cp = cp; cr.dirs = dirs; cr.dirAngles = phis; cr.status = status; cr.wedgeOf = wedgeOf; cr.gapFirst = gapFirst;
    for (const Cross& x : xs) cr.crossings.push_back({x.e, x.u, x.th});
    cr.loopOfGap.assign(xs.size(), -1);  // (for now: the number of the link, or of the free loop; turned into loops below)
    if (xs.empty()) { if (status[0]) cr.freeLoop = capLoops++; }
    else for (size_t i = 0; i < xs.size(); ++i) if (status[gapFirst[i]]) { const Cross& a = xs[i]; const Cross& b = xs[(i + 1) % xs.size()];
      cr.loopOfGap[i] = (int)capLinks.size();
      capLinks.push_back(RimLink{{a.patch, b.patch}, {a.side, b.side}, {a.idx, b.idx}, {a.count, b.count}}); R.linkCap.push_back(cr.cap); }
    R.capRims.push_back(std::move(cr));
    bool circleIn = false; for (int j = 0; j < nD; ++j) circleIn = circleIn || status[j];
    flux[0] += dotD(x0 - C, inArea); flux[1] += dotD(x0 - C, area - inArea);
    if (!anyIn) ++R.capsOutside; else if (allIn && !circleIn) ++R.capsInside; else ++R.capsCrossed;
  }
  R.cuts = R.capsCrossed || ((R.cellsInside || R.capsInside) && (R.cellsOutside || R.capsOutside));
  // ---- the part of the sphere inside the solid
  // the pole: of the six points c +- r e_k, the one farthest from the rim (the form r (r - z) dphi is singular there)
  struct Pole { double far; int k, sg; }; std::vector<Pole> poles;
  for (int k = 0; k < 3; ++k) for (int sg = -1; sg <= 1; sg += 2) {
    D3 P = C; (k == 0 ? P.x : k == 1 ? P.y : P.z) += sg * r; double far = 4 * r * r;
    for (const Sample& sm : rim) far = std::min(far, dotD(sm.X - P, sm.X - P));
    poles.push_back({far, k, sg});
  }
  std::sort(poles.begin(), poles.end(), [](const Pole& a, const Pole& b) { return a.far > b.far; });
  bool found = false;
  for (const Pole& po : poles) {
    V3 P = S.c; P[po.k] = P[po.k] + (po.sg > 0 ? rq : -rq);
    int w; try { w = classifyPoint(A, P).where; } catch (const Unsupported&) { continue; }
    if (w == 0) continue;  // the pole is on the boundary of the solid: the rim passes through it
    // the axis points away from the pole: z = -r at the pole
    D3 e{0, 0, 0}; (po.k == 0 ? e.x : po.k == 1 ? e.y : e.z) = -po.sg;
    double sum = 0;
    for (const Sample& sm : rim) { const D3 V = sm.X - C; const double z = dotD(V, e); const D3 Vp = V - e * z; const double rho2 = dotD(Vp, Vp); if (rho2 < 1e-300) continue; sum += r * (r - z) * dotD(crossD(Vp, sm.T), e) / rho2; }
    R.sphereArea = sum + (w > 0 ? 4 * PI * r * r : 0); R.poleInside = w; R.poleAxis = po.k; R.poleSign = po.sg; found = true; break;
  }
  if (!found) throw Unsupported("splitBySphere: no pole of the sphere could be classified");
  if (R.sphereArea < -1e-6 * r * r || R.sphereArea > 4 * PI * r * r * (1 + 1e-6)) throw PatchArrangeError("the area of the sphere's part is out of range (internal error)");
  { RimLoops rl = rimLoops(A, R.cads, R.side, capLinks, capLoops); R.rimLoops = rl.loops; R.rimSimple = rl.simple;
    for (CapRim& cr : R.capRims) { for (int& l : cr.loopOfGap) if (l >= 0) l = rl.loopOfLink[l]; if (cr.freeLoop >= 0) cr.freeLoop += rl.namedLoops; }
    R.rim = std::move(rl); }
  R.volumeInside = (flux[0] + r * R.sphereArea) / 3; R.volumeOutside = (flux[1] - r * R.sphereArea) / 3;
  return R;
}

namespace nsph_detail {
// A point in which a plane through the sphere's centre meets the circle that the sphere cuts on a cap: p0 + sg sqrt(kappa) d
// with rational p0, d, kappa; loop: the loop of the rim that its arc belongs to (-1: that arc is outside the cap).
struct CirclePoint { V3 p0, d; Q kappa; int sg, loop; };
// the (none or two) points of the plane with the normal m through the centre on the circle of the cap rim cr
inline std::vector<CirclePoint> planeOnCapCircle(const NurbsSolid& A, const std::vector<nsolid_detail::Edge>& es, const Sphere& S, const CapRim& cr, const V3& m) {
  using namespace ncut_detail; using nfaces_detail::signAgainst;
  std::vector<CirclePoint> out;
  const NurbsSolid::Cap& c = A.caps[cr.cap]; const V3 d = cross(c.n, m), w = cross(d, c.n); const Q mw = dot(m, w);
  if (mw.sign() == 0) { if (dot(m, S.c - cr.cp).sign() == 0) throw Unsupported("a meridian's plane is a cap's plane"); return out; }
  const V3 off = cr.cp - S.c; const Q rho2 = S.r2 - dot(off, off), tau = dot(m, S.c - cr.cp) / mw, dd = dot(d, d);
  const V3 p0 = cr.cp + w * tau; const Q kappa = (rho2 - tau * tau * dot(w, w)) / dd;
  // the circle's known points, counter-clockwise about n: the verified directions, and after direction j the crossing in its wedge
  struct Mark { int side, crossing, dir, wedge; }; std::vector<Mark> marks; const int nD = (int)cr.dirs.size(), nX = (int)cr.crossings.size();
  for (int j = 0; j < nD; ++j) {
    const V3& dj = cr.dirs[j]; const int sd = signAgainst(dot(m, cr.cp - S.c), dot(m, dj), rho2 / dot(dj, dj), Q(0));
    if (sd == 0) throw Unsupported("a meridian passes through a verified point of a cap's circle");
    marks.push_back({sd, -1, j, j});
    for (int i = 0; i < nX; ++i) if (cr.wedgeOf[i] == j) {
      const auto [pi, k] = c.edges[cr.crossings[i].edge]; const std::vector<H4>& cv = es[4 * pi + k].c;
      std::vector<Q> hb[4]; for (const H4& hh : cv) for (int a = 0; a < 4; ++a) hb[a].push_back(hh[a]);
      const Poly wp = bernToPower(hb[3]); Poly P; for (int a = 0; a < 3; ++a) P = P + (bernToPower(hb[a]) + wp * Poly({Q(0) - S.c[a]})) * Poly({m[a]});
      const int sx = cr.crossings[i].u.signOf(P);
      if (sx == 0) throw Unsupported("a meridian passes through a crossing of the sphere with a cap's edge");
      marks.push_back({sx, i, -1, j});
    }
  }
  int changes = 0; for (size_t a = 0; a < marks.size(); ++a) changes += marks[a].side != marks[(a + 1) % marks.size()].side;
  if (kappa.sign() == 0) throw Unsupported("a meridian touches a cap's circle");
  if (kappa.sign() < 0) { if (changes) throw PatchArrangeError("a plane that misses a circle separates its points (internal error)"); return out; }
  if (changes != 2) throw Unsupported("the two points of a meridian on a cap's circle could not be told apart");
  auto gapOfDir = [&](int j) { int g = 0; for (int i = 0; i < nX; ++i) if (cr.gapFirst[i] <= j) g = i; return g; };
  for (size_t a = 0; a < marks.size(); ++a) {
    const Mark& A0 = marks[a]; const Mark& B0 = marks[(a + 1) % marks.size()]; if (A0.side == B0.side) continue;
    const int loop = nX == 0 ? cr.freeLoop : cr.loopOfGap[A0.crossing >= 0 ? A0.crossing : B0.crossing >= 0 ? (B0.crossing + nX - 1) % nX : gapOfDir(A0.dir)];
    const int sgi = B0.side < 0 ? 1 : -1; const Q sg(BigInt((long long)sgi), BigInt(1LL));  // the point p0 + sg sqrt(kappa) d
    { // checked independently: that point lies between the two verified directions of this stretch of the circle
      const V3& da = cr.dirs[A0.wedge]; const V3& db = cr.dirs[(A0.wedge + 1) % nD];
      if (signAgainst(dot(c.n, cross(da, w)) * tau, sg * dot(c.n, cross(da, d)), kappa, Q(0)) <= 0 || signAgainst(dot(c.n, cross(w, db)) * tau, sg * dot(c.n, cross(d, db)), kappa, Q(0)) <= 0)
        throw PatchArrangeError("a meridian's point on a cap's circle is not where the sides of the plane put it (internal error)"); }
    out.push_back({p0, d, kappa, sgi, loop});
  }
  return out;
}
// the same point as a crossing of the meridian (half: the side of the axis ed on which it lies, by the direction h; its
// height along ed from the centre is alpha + beta sqrt(kappa))
inline ExtraCrossing crossingOf(const CirclePoint& x, const Sphere& S, const V3& ed, const V3& h) {
  const Q sg(BigInt((long long)x.sg), BigInt(1LL));
  return {nfaces_detail::signAgainst(dot(h, x.p0 - S.c), sg * dot(h, x.d), x.kappa, Q(0)), dot(ed, x.p0 - S.c), sg * dot(ed, x.d), x.kappa, x.loop};
}
}  // namespace nsph_detail

// The part of the sphere inside the solid as faces: how many pieces it falls into, its Euler characteristic, and which
// loops of the rim bound which face (nurbs_faces.hpp). The root is the pole that splitBySphere classified; the
// meridians are half great circles in planes through the axis of that pole.
// Where the sphere crosses a cap, the rim runs along arcs of a circle in the cap. A meridian's plane (normal m, through
// the centre) meets the cap's plane in a line, and that line meets the circle in two points p0 +- sqrt(kappa) d with
// rational p0, d = n_cap x m and kappa. On which arc each of them lies is read off the sides of the plane on which the
// circle's known points lie, in their order round the circle: the points in the rational directions that
// splitBySphere verified (the sign of a + b sqrt(k), rational a, b, k) and the crossings with the cap's edges (the sign
// of one polynomial at that crossing's root). Round the circle the side changes exactly at the two points; going
// counter-clockwise about n_cap, p0 + sqrt(kappa) d is the one where the side turns negative (and that the point so
// chosen lies between the two verified directions around it is checked by itself).
// Refused (ncut_detail::Unsupported): a rim that is not made of simple loops; loops that none of the meridians tried
// meets cleanly.
using SphereFaces = SurfaceFaces;
inline SphereFaces sphereFaces(const NurbsSolid& A, const Sphere& S) {
  using namespace ncut_detail;
  const SphereSplit base = splitBySphere(A, S);
  if (!base.rimSimple) throw Unsupported("sphereFaces: the rim is not made of simple loops");
  const Q cc = dot(S.c, S.c) - S.r2;
  auto G = [&](const H4& h) { return h[0] * h[0] + h[1] * h[1] + h[2] * h[2] - Q(2) * (S.c[0] * h[0] + S.c[1] * h[1] + S.c[2] * h[2]) * h[3] + cc * h[3] * h[3]; };
  const std::vector<nsolid_detail::Edge> es = nsolid_detail::edgesOf(A);
  auto withPole = [&](int axis, int sign, int inside) {
    V3 ed(Q(0), Q(0), Q(0)); ed[axis] = Q(BigInt((long long)sign), BigInt(1LL));  // from the centre towards the pole
    static const int M[][2] = {{1, 0}, {0, 1}, {1, 1}, {1, -1}, {2, 1}, {1, 2}, {2, -1}, {1, -2}, {3, 1}, {1, 3}, {3, -1}, {1, -3}, {3, 2}, {2, 3}, {3, -2}, {2, -3}};
    std::vector<V3> normals;
    for (const auto& mm : M) { V3 m(Q(0), Q(0), Q(0)); m[(axis + 1) % 3] = Q(BigInt((long long)mm[0]), BigInt(1LL)); m[(axis + 2) % 3] = Q(BigInt((long long)mm[1]), BigInt(1LL)); normals.push_back(m); }
    ExtraCrossings extra;
    if (base.capsCrossed) extra = [&](const V3& m, const V3& h) {
      std::vector<ExtraCrossing> out;
      for (const CapRim& cr : base.capRims) {
        bool any = cr.freeLoop >= 0; for (int l : cr.loopOfGap) any = any || l >= 0;
        if (!any) continue;
        for (const nsph_detail::CirclePoint& x : nsph_detail::planeOnCapCircle(A, es, S, cr, m)) {
          if (x.loop < 0) continue;  // that arc is outside the cap
          const ExtraCrossing e = nsph_detail::crossingOf(x, S, ed, h);
          if (e.half == 0) throw Unsupported("a point of a cap's circle lies on the axis of the meridians");
          out.push_back(e);
        }
      }
      return out;
    };
  return nfaces_detail::facesOnSurface(A, base.cads, base.rim, equationOf(S), G, ed, S.c, normals, inside, true, extra);
  };
  // the pole that splitBySphere classified first; where the rim passes through it or through the point opposite, or the
  // meridians about it meet the rim badly, the other five (each classified by itself: classifyPoint)
  try { return withPole(base.poleAxis, base.poleSign, base.poleInside); } catch (const Unsupported&) {}
  Q rq; if (!nurbs_detail::rationalSqrt(S.r2, rq)) throw Unsupported("sphereFaces: the radius is not rational");
  for (int k = 0; k < 3; ++k) for (int sg = -1; sg <= 1; sg += 2) {
    if (k == base.poleAxis && sg == base.poleSign) continue;
    V3 P = S.c; P[k] = P[k] + (sg > 0 ? rq : Q(0) - rq);
    int w; try { w = classifyPoint(A, P).where; } catch (const Unsupported&) { continue; }
    if (w == 0) continue;
    try { return withPole(k, sg, w); } catch (const Unsupported&) {}
  }
  throw Unsupported("sphereFaces: with none of the six poles could the meridians be read (the rim passes through the poles, or loops too small for the planes tried)");
}

}  // namespace geonel::exact
