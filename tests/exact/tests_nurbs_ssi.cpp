// tests_nurbs_ssi.cpp — the intersection curve of two rational Bezier patches with a proof of its topology
// (nurbs_ssi.hpp), judged by the kernel's exact arrangements (cad.hpp through nurbs_chart.hpp), which share nothing
// with it: where one of the two patches has a closed form (a plane, a cylinder, or both are graphs z = f(x, y)), the
// curve is an algebraic curve in a square and its components, closed curves and points on the sides are known exactly.
#include "geonel/exact/nurbs_ssi.hpp"
#include "geonel/exact/nurbs_chart.hpp"
#include "geonel/exact/nurbs_section.hpp"
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <random>
using namespace geonel::exact;

static int g_fail = 0, g_checks = 0;
#define CHECK(cond) do { ++g_checks; if (!(cond)) { ++g_fail; std::printf("  FAIL %s:%d  %s\n", __FILE__, __LINE__, #cond); } } while (0)
static Q q(long long a, long long b = 1) { return Q(BigInt(a), BigInt(b)); }
static V3 v3(Q x, Q y, Q z) { return V3(x, y, z); }

static BezierPatch patch(int du, int dv, const std::vector<V3>& p, const std::vector<Q>& w = {}) {
  BezierPatch B; B.du = du; B.dv = dv; B.u0 = q(0); B.u1 = q(1); B.v0 = q(0); B.v1 = q(1);
  for (size_t i = 0; i < p.size(); ++i) B.h.push_back(toH(p[i], w.empty() ? q(1) : w[i]));
  return B;
}
// the graph z = (heights) over the rectangle [x0, x1] x [y0, y1], bicubic: x and y are linear in the parameters
static BezierPatch graph(const Q& x0, const Q& x1, const Q& y0, const Q& y1, const std::vector<Q>& z) {
  std::vector<V3> p; for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) p.push_back(v3(x0 + (x1 - x0) * q(i, 3), y0 + (y1 - y0) * q(j, 3), z[(size_t)i * 4 + j]));
  return patch(3, 3, p);
}

// ---- what is compared: the open curves as pairs of ends, the number of closed curves
struct End { int coord, side; double x[4]; };
struct Shape { std::vector<std::array<End, 2>> open; int closed = 0, turning = 0; };
static Shape shapeOf(const PatchIntersection& R, bool swapped = false) {
  Shape s;
  auto end = [&](int n) { const SsiNode& nd = R.nodes[n]; End e; e.coord = swapped ? (nd.coord + 2) % 4 : nd.coord; e.side = nd.side; for (int a = 0; a < 4; ++a) e.x[swapped ? (a + 2) % 4 : a] = 0.5 * (nd.x[a].lo + nd.x[a].hi); return e; };
  for (const SsiNode& n : R.nodes) s.turning += n.kind;
  for (const SsiCurve& c : R.curves) { if (c.closed) { ++s.closed; continue; } s.open.push_back({end(c.nodes.front()), end(c.nodes.back())}); }
  auto less = [](const End& a, const End& b) { for (int k = 0; k < 4; ++k) if (std::fabs(a.x[k] - b.x[k]) > 1e-7) return a.x[k] < b.x[k]; return false; };
  for (auto& o : s.open) if (less(o[1], o[0])) std::swap(o[0], o[1]);
  std::sort(s.open.begin(), s.open.end(), [&](const std::array<End, 2>& a, const std::array<End, 2>& b) { return less(a[0], b[0]) || (!less(b[0], a[0]) && less(a[1], b[1])); });
  return s;
}
static bool sameEnd(const End& a, const End& b) { if (a.coord != b.coord || a.side != b.side) return false; for (int k = 0; k < 4; ++k) if (std::fabs(a.x[k] - b.x[k]) > 1e-7) return false; return true; }
static bool same(const Shape& a, const Shape& b) {
  if (a.closed != b.closed || a.open.size() != b.open.size()) return false;
  for (size_t i = 0; i < a.open.size(); ++i) if (!sameEnd(a.open[i][0], b.open[i][0]) || !sameEnd(a.open[i][1], b.open[i][1])) return false;
  return true;
}
// the samples of the curves lie on both patches (doubles; a sanity check of the display data, nothing more)
static double worstSample(const BezierPatch& P, const BezierPatch& Q_, const PatchIntersection& R) {
  double worst = 0;
  for (const SsiCurve& c : R.curves) for (const auto& s : c.samples) {
    const V3 a = P.eval(Q::fromDouble(s[0]), Q::fromDouble(s[1])), b = Q_.eval(Q::fromDouble(s[2]), Q::fromDouble(s[3]));
    for (int k = 0; k < 3; ++k) worst = std::max(worst, std::fabs((a[k] - b[k]).toDouble()));
  }
  return worst;
}
// The curve of one pair, computed eight ways: the turning points of each of the four coordinates, each arc followed
// from both ends, and the two patches in the other order. All must give the same curves. Returns false when refused.
static int g_refused = 0;
static bool allWays(const BezierPatch& P, const BezierPatch& Q_, Shape& out, int* tubes = nullptr, std::string* why = nullptr) {
  try {
    const PatchIntersection R0 = intersectPatches(P, Q_);
    out = shapeOf(R0); if (tubes) *tubes = R0.tubes;
    CHECK(worstSample(P, Q_, R0) < 1e-9);
    for (const SsiCurve& c : R0.curves) { CHECK(c.nodes.size() >= 2); if (c.closed) for (int n : c.nodes) CHECK(R0.nodes[n].kind == 1); else CHECK(R0.nodes[c.nodes.front()].kind == 0 && R0.nodes[c.nodes.back()].kind == 0); }
    for (int k = 0; k < 4; ++k) {
      SsiOptions o; o.turnCoord = k; o.bothWays = true;
      CHECK(same(out, shapeOf(intersectPatches(P, Q_, o)))); CHECK(same(out, shapeOf(intersectPatches(Q_, P, o), true)));
    }
    return true;
  } catch (const ncut_detail::Unsupported& e) { ++g_refused; if (why) *why = e.what(); return false; }
}

// ---- the referee: an algebraic curve F(xi, eta) = 0 in the unit square, arranged exactly
struct RefCurve { bool closed = false; std::vector<std::array<double, 2>> ends; };
static std::vector<RefCurve> refCurves(const Cad& cad) {
  const int nV = (int)cad.verts.size(); std::vector<int> uf(nV), deg(nV, 0); for (int i = 0; i < nV; ++i) uf[i] = i;
  auto find = [&](int x) { while (uf[x] != x) x = uf[x] = uf[uf[x]]; return x; };
  for (const CadPiece& p : cad.pieces) if (p.curve == 0) { uf[find(p.vS)] = find(p.vE); ++deg[p.vS]; ++deg[p.vE]; }
  std::vector<RefCurve> out; std::vector<int> id(nV, -1);
  for (int v = 0; v < nV; ++v) {
    if (!deg[v]) continue;
    const int r = find(v); if (id[r] < 0) { id[r] = (int)out.size(); out.push_back(RefCurve{true, {}}); }
    const CadVertex& w = cad.verts[v];
    const bool onSide = w.x.cmp(q(0)) == 0 || w.x.cmp(q(1)) == 0 || w.y.cmp(q(0)) == 0 || w.y.cmp(q(1)) == 0;
    if (onSide) { out[id[r]].closed = false; out[id[r]].ends.push_back({w.x.toDouble(), w.y.toDouble()}); }
  }
  return out;
}
static Cad arrange(const BiPoly& F) {
  PatchCut c; c.raw = F; c.curve = squareFree(F); c.sLines = Poly({q(1)});
  return arrangeOnPatch({c});
}
// compare with the referee: xiEta maps an end of an open curve to the referee's square
template <class Map> static bool agrees(const Shape& s, const std::vector<RefCurve>& ref, Map xiEta) {
  int closed = 0; std::vector<std::array<std::array<double, 2>, 2>> a, b;
  // (coordinates are snapped to 1e-8 before anything is ordered: two ends on the same side of the window agree in one
  // coordinate up to rounding, and an order decided by that rounding differs from machine to machine - seen on macOS)
  auto norm = [](std::array<std::array<double, 2>, 2>& e) { for (auto& pt : e) for (double& v : pt) v = std::round(v * 1e8) / 1e8 + 0.0; if (e[1] < e[0]) std::swap(e[0], e[1]); };
  for (const RefCurve& c : ref) { if (c.closed) { ++closed; continue; } if (c.ends.size() != 2) return false; a.push_back({c.ends[0], c.ends[1]}); norm(a.back()); }
  for (const auto& o : s.open) { b.push_back({xiEta(o[0]), xiEta(o[1])}); norm(b.back()); }
  if (closed != s.closed || a.size() != b.size()) return false;
  std::sort(a.begin(), a.end()); std::sort(b.begin(), b.end());
  for (size_t i = 0; i < a.size(); ++i) for (int e = 0; e < 2; ++e) for (int k = 0; k < 2; ++k) if (std::fabs(a[i][e][k] - b[i][e][k]) > 1e-6) return false;
  return true;
}

// ---------------------------------------------------------------- the building blocks, each against something simpler
static void testBlocks() {
  std::printf("[the building blocks: enclosures against exact values, the test of existence and uniqueness on small systems]\n");
  using namespace nssi_detail;
  std::mt19937 rng(20261203); std::uniform_int_distribution<int> C(-40, 40), W(1, 5), T(0, 64);
  // 1. the range of every coordinate and derivative of a rational patch over a box holds the exact values at points of the box
  int inside = 0, total = 0; double widestThin = 0;
  for (int it = 0; it < 12; ++it) {
    const int du = 1 + it % 3, dv = 1 + (it / 3) % 3; std::vector<V3> p; std::vector<Q> w;
    for (int k = 0; k < (du + 1) * (dv + 1); ++k) { const int a = C(rng); const int b = C(rng); const int c = C(rng); const int ww = W(rng); p.push_back(v3(q(a, 16), q(b, 16), q(c, 16))); w.push_back(q(ww)); }
    const BezierPatch B = patch(du, dv, p, w); const IPatch I = prepare(B); const auto pw = B.power();
    // exact value of d^(i+j) / du^i dv^j of homogeneous coordinate c at (s, t), from the power form
    auto exact = [&](int c, int i, int j, const Q& s, const Q& t) {
      Q sum;
      for (int a = i; a <= du; ++a) for (int b = j; b <= dv; ++b) {
        Q term = pw[c][a][b]; for (int m = 0; m < i; ++m) term = term * q(a - m); for (int m = 0; m < j; ++m) term = term * q(b - m);
        for (int m = 0; m < a - i; ++m) term = term * s; for (int m = 0; m < b - j; ++m) term = term * t;
        sum = sum + term;
      }
      return sum;
    };
    for (int rep = 0; rep < 6; ++rep) {
      int a0 = T(rng), a1 = T(rng), b0 = T(rng), b1 = T(rng); if (a0 > a1) std::swap(a0, a1); if (b0 > b1) std::swap(b0, b1);
      if (rep == 0) { a1 = a0; b1 = b0; }             // a point
      if (rep == 1) { a0 = -8; a1 = 72; }             // beyond the square (the searches test boxes a little larger)
      const Z U{a0 / 64.0, a1 / 64.0}, V{b0 / 64.0, b1 / 64.0}; const Jet J = jet(I, U, V, 2);
      for (int pt = 0; pt < 4; ++pt) {
        const Q s = q(a0 + (a1 - a0) * (pt % 2), 64) + (pt >= 2 && a1 > a0 ? q(a1 - a0, 192) * q(pt == 2 ? 1 : -1) * q(pt % 2 ? 1 : 1) * q(pt % 2 ? -1 : 1) * q(pt == 3 ? -1 : 1) : q(0));
        const Q t = q(b0 + (b1 - b0) * (pt / 2 % 2), 64) + (pt >= 2 && b1 > b0 ? q(b0 - b1, 320) : q(0));
        for (int c = 0; c < 4; ++c) {
          const Z* z[6] = {&J.f[c], &J.u[c], &J.v[c], &J.uu[c], &J.uv[c], &J.vv[c]}; const int di[6] = {0, 1, 0, 2, 1, 0}, dj[6] = {0, 0, 1, 0, 1, 2};
          for (int k = 0; k < 6; ++k) { const Q e = exact(c, di[k], dj[k], s, t); ++total; if (!(e < Q::fromDouble(z[k]->lo)) && !(Q::fromDouble(z[k]->hi) < e)) ++inside; if (rep == 0) widestThin = std::max(widestThin, z[k]->hi - z[k]->lo); }
        }
      }
    }
  }
  std::printf("  ranges of rational patches and their derivatives: %d of %d exact values inside; a point gives a range of width at most %.1e\n", inside, total, widestThin);
  CHECK(inside == total); CHECK(widestThin < 1e-10);
  // 2. F, its Jacobian and its second derivatives at points, against differences
  {
    std::vector<V3> p, r; std::vector<Q> w;
    for (int k = 0; k < 16; ++k) { const int a = C(rng); const int b = C(rng); const int c = C(rng); const int d = C(rng); const int e = C(rng); const int f = C(rng); const int ww = W(rng);
      p.push_back(v3(q(a, 16), q(b, 16), q(c, 16))); r.push_back(v3(q(d, 16), q(e, 16), q(f, 16))); w.push_back(q(ww)); }
    const BezierPatch A = patch(3, 3, p, w), B = patch(3, 3, r); const IPatch IA = prepare(A), IB = prepare(B);
    auto at = [&](const double* x, int order) { Z X[4]; for (int a = 0; a < 4; ++a) X[a] = thin(x[a]); return evalF(IA, IB, X, order); };
    double worstJ = 0, worstH = 0; const double h = 1.0 / 4096;
    for (int rep = 0; rep < 10; ++rep) {
      double x[4]; for (double& v : x) v = (8 + T(rng) * 3 / 4) / 64.0;
      const FJ f0 = at(x, 2);
      for (int a = 0; a < 4; ++a) {
        double xp[4], xm[4]; for (int b = 0; b < 4; ++b) xp[b] = xm[b] = x[b];
        xp[a] += h; xm[a] -= h; const FJ fp = at(xp, 1), fm = at(xm, 1);
        for (int i = 0; i < 3; ++i) {
          worstJ = std::max(worstJ, std::fabs((mid(fp.F[i]) - mid(fm.F[i])) / (2 * h) - mid(f0.J[i][a])) / (1 + std::fabs(mid(f0.J[i][a]))));
          for (int b = 0; b < 4; ++b) worstH = std::max(worstH, std::fabs((mid(fp.J[i][b]) - mid(fm.J[i][b])) / (2 * h) - mid(f0.H[i][b][a])) / (1 + std::fabs(mid(f0.H[i][b][a]))));
        }
      }
    }
    std::printf("  derivatives of F against central differences: first %.1e, second %.1e (relative)\n", worstJ, worstH);
    CHECK(worstJ < 1e-4 && worstH < 1e-4);
  }
  // 3. the test itself on systems with known answers
  {
    Z K[6]; double c[6] = {0.125, 0, 0, 0};
    // y^2 = 1/100 on [0.05, 0.2]: one simple zero, 0.1
    { const Z Y[6] = {{0.05, 0.2}}; const Z Gc[6] = {thin(0.125) * thin(0.125) - thin(0.01)}; const Z D[6][6] = {{{0.1, 0.4}}}; const bool ok = krawczyk(1, c, Y, Gc, D, K); CHECK(ok && K[0].lo <= 0.1 && 0.1 <= K[0].hi && K[0].lo > 0.05 && K[0].hi < 0.2); }
    // the same on [-0.2, 0.2]: two zeros - no proof
    { c[0] = 0.01; const Z Y[6] = {{-0.2, 0.2}}; const Z Gc[6] = {thin(0.01) * thin(0.01) - thin(0.01)}; const Z D[6][6] = {{{-0.4, 0.4}}}; CHECK(!krawczyk(1, c, Y, Gc, D, K)); }
    // on [0.3, 0.5]: no zero - no proof
    { c[0] = 0.4; const Z Y[6] = {{0.3, 0.5}}; const Z Gc[6] = {thin(0.4) * thin(0.4) - thin(0.01)}; const Z D[6][6] = {{{0.6, 1.0}}}; CHECK(!krawczyk(1, c, Y, Gc, D, K)); }
    // with a parameter: y = l - l0 for l - l0 in [-1/20, 1/20] stays inside [-0.1, 0.1]; for [-1/2, 1/2] it leaves - no proof
    { c[0] = 0; const Z Y[6] = {{-0.1, 0.1}}; const Z Gc[6] = {thin(0.0)}, Gl[6] = {thin(-1.0)}; const Z D[6][6] = {{thin(1.0)}};
      CHECK(krawczyk(1, c, Y, Gc, D, K, Gl, Z{-0.05, 0.05}) && K[0].lo <= -0.05 && K[0].hi >= 0.05); CHECK(!krawczyk(1, c, Y, Gc, D, K, Gl, Z{-0.5, 0.5})); }
    std::printf("  the test on four small systems: one zero proved; two zeros, no zero, and a zero that leaves the box are not\n");
  }
  // 4. the crossings of two edge curves in space, exactly
  {
    auto seg = [](const V3& a, const V3& b) { return std::vector<H4>{toH(a, q(1)), toH(b, q(1))}; };
    // two segments through (1/3, 1/2, 1/4): parameters 1/3 on the first and 1/4 on the second
    const std::vector<EdgeCross> x1 = edgeCrossings(seg(v3(q(0), q(1, 2), q(1, 4)), v3(q(1), q(1, 2), q(1, 4))), seg(v3(q(1, 3), q(0), q(0)), v3(q(1, 3), q(2), q(1))));
    CHECK(x1.size() == 1 && x1[0].tauP.lo <= 1.0 / 3 && 1.0 / 3 <= x1[0].tauP.hi && x1[0].tauQ.lo <= 0.25 && 0.25 <= x1[0].tauQ.hi && x1[0].tauP.hi - x1[0].tauP.lo < 1e-12);
    // the second one lifted by 1/1000: they pass each other (two of the three equations still have the common root)
    CHECK(edgeCrossings(seg(v3(q(0), q(1, 2), q(1, 4)), v3(q(1), q(1, 2), q(1, 4))), seg(v3(q(1, 3), q(0), q(1, 1000)), v3(q(1, 3), q(2), q(1001, 1000)))).empty());
    // a quarter circle (rational) and a line through it at the point (3/5, 4/5): the circle's parameter is 1/2 there (x = (1 - t^2) / (1 + t^2))
    const std::vector<H4> arc{toH(v3(q(1), q(0), q(0)), q(1)), toH(v3(q(1), q(1), q(0)), q(1)), toH(v3(q(0), q(1), q(0)), q(2))};
    const std::vector<EdgeCross> x2 = edgeCrossings(arc, seg(v3(q(3, 5), q(4, 5), q(-1)), v3(q(3, 5), q(4, 5), q(3))));
    CHECK(x2.size() == 1 && x2[0].tauP.lo <= 0.5 && 0.5 <= x2[0].tauP.hi && x2[0].tauQ.lo <= 0.25 && 0.25 <= x2[0].tauQ.hi);
    // the same line moved off the circle: nothing; a curve against itself: refused
    CHECK(edgeCrossings(arc, seg(v3(q(3, 5), q(3, 4), q(-1)), v3(q(3, 5), q(3, 4), q(3)))).empty());
    bool thrown = false; try { edgeCrossings(arc, arc); } catch (const ncut_detail::Unsupported&) { thrown = true; } CHECK(thrown);
    // (2026-12-20) Two meridians of two balls of radius 1/2, one a radius above the other, in the plane x = 0: they cross
    // in (0, sqrt(3)/4, 1/4), at parameters that are no rational numbers. Asked again and again - as the question of a
    // point asks it of a lens of the two balls - the answer is the same answer: until this date every call halved the
    // kept interval of the root 200 times more, was slower than the last (0.015 s the first, 1.8 s the 120th) and gave
    // other enclosures. GEONEL_SSI_OLDREFINE=1: the `same` below fails.
    { const std::vector<H4> m1{toH(v3(q(0), q(0), q(1, 2)), q(8)), toH(v3(q(0), q(1, 2), q(1, 2)), q(4)), toH(v3(q(0), q(1, 2), q(0)), q(4))};
      const std::vector<H4> m2{toH(v3(q(0), q(0), q(0)), q(16)), toH(v3(q(0), q(1, 2), q(0)), q(16)), toH(v3(q(0), q(1, 2), q(1, 2)), q(32))};
      std::vector<EdgeCross> first, third; bool one = true, overlap = true, same = true;
      for (int i = 0; i < 40; ++i) { const std::vector<EdgeCross> x = edgeCrossings(m1, m2); if (x.size() != 1) { one = false; break; }
        if (i == 0) first = x; if (i == 2) third = x;
        if (x[0].tauP.hi < first[0].tauP.lo || first[0].tauP.hi < x[0].tauP.lo || x[0].tauQ.hi < first[0].tauQ.lo || first[0].tauQ.hi < x[0].tauQ.lo) overlap = false;
        if (i > 2 && (x[0].tauP.lo != third[0].tauP.lo || x[0].tauP.hi != third[0].tauP.hi || x[0].tauQ.lo != third[0].tauQ.lo || x[0].tauQ.hi != third[0].tauQ.hi)) same = false; }
      CHECK(one); CHECK(overlap); CHECK(same);
      // (the point of the first curve at the parameter found: (0, sqrt(3)/4, 1/4))
      if (one) { const double t = 0.5 * (first[0].tauP.lo + first[0].tauP.hi), w = 8 * (1 - t) * (1 - t) + 8 * t * (1 - t) + 4 * t * t, z = (4 * (1 - t) * (1 - t) + 4 * t * (1 - t)) / w, y = (4 * t * (1 - t) + 2 * t * t) / w;
        CHECK(std::fabs(z - 0.25) < 1e-9 && std::fabs(y - std::sqrt(3.0) / 4) < 1e-9 && first[0].tauP.hi - first[0].tauP.lo < 1e-12); } }
    // a rational point on a patch: the quarter cylinder x^2 + y^2 = 1 through (3/5, 4/5, 1/3) at a = 1/2 (x = (1 - a^2) / (1 + a^2)), height 1/3; not through (3/5, 3/4, 1/3)
    { const std::vector<Q> w{q(1), q(1), q(1), q(1), q(2), q(2)};
      const BezierPatch cz = patch(2, 1, {v3(q(1), q(0), q(0)), v3(q(1), q(0), q(1)), v3(q(1), q(1), q(0)), v3(q(1), q(1), q(1)), v3(q(0), q(1), q(0)), v3(q(0), q(1), q(1))}, w);
      const std::vector<EdgeCross> on = pointOnPatch(cz, toH(v3(q(3, 5), q(4, 5), q(1, 3)), q(1)));
      CHECK(on.size() == 1 && on[0].tauP.lo <= 0.5 && 0.5 <= on[0].tauP.hi && on[0].tauQ.lo <= 1.0 / 3 && 1.0 / 3 <= on[0].tauQ.hi);
      CHECK(pointOnPatch(cz, toH(v3(q(3, 5), q(3, 4), q(1, 3)), q(1))).empty()); }
    // the third equation matters: on the saddle z = x y the point (1/2, 1/2, 1/4) lies on the patch, the point above it (1/2, 1/2, 1/3) does not
    // (the first two equations alone are satisfied by both; found by a mutation that dropped the third)
    { const BezierPatch sd = patch(1, 1, {v3(q(0), q(0), q(0)), v3(q(0), q(1), q(0)), v3(q(1), q(0), q(0)), v3(q(1), q(1), q(1))});
      const std::vector<EdgeCross> on = pointOnPatch(sd, toH(v3(q(1, 2), q(1, 2), q(1, 4)), q(1)));
      CHECK(on.size() == 1 && on[0].tauP.lo <= 0.5 && 0.5 <= on[0].tauP.hi && on[0].tauQ.lo <= 0.5 && 0.5 <= on[0].tauQ.hi);
      CHECK(pointOnPatch(sd, toH(v3(q(1, 2), q(1, 2), q(1, 3)), q(1))).empty());
      CHECK(pointOnPatch(sd, toH(v3(q(1, 2), q(1, 3), q(1, 4)), q(1))).empty()); CHECK(pointOnPatch(sd, toH(v3(q(1, 3), q(1, 2), q(1, 4)), q(1))).empty()); }
    std::printf("  crossings of two edges in space: two segments, a rational arc and a line, near misses (none), a curve and itself (refused)\n");
  }
}

// ---------------------------------------------------------------- known curves
static void testKnown() {
  std::printf("[known curves]\n");
  // a bump z = 12 u (1 - u) v (1 - v) and the plane z = 1/2: one closed curve; u turns where 3 u (1 - u) = 1/2 at v = 1/2
  const BezierPatch bump = patch(2, 2, {v3(q(0), q(0), q(0)), v3(q(0), q(1, 2), q(0)), v3(q(0), q(1), q(0)), v3(q(1, 2), q(0), q(0)), v3(q(1, 2), q(1, 2), q(3)), v3(q(1, 2), q(1), q(0)),
                                        v3(q(1), q(0), q(0)), v3(q(1), q(1, 2), q(0)), v3(q(1), q(1), q(0))});
  auto flatAt = [&](const Q& z) { return patch(1, 1, {v3(q(-1), q(-1), z), v3(q(-1), q(2), z), v3(q(2), q(-1), z), v3(q(2), q(2), z)}); };
  {
    SsiOptions byU; byU.turnCoord = 0; const PatchIntersection R = intersectPatches(bump, flatAt(q(1, 2)), byU);
    CHECK(R.curves.size() == 1 && R.curves[0].closed && R.nodes.size() == 2);
    const double lo = 0.5 - 0.5 / std::sqrt(3.0), hi = 0.5 + 0.5 / std::sqrt(3.0); int seen = 0;
    for (const SsiNode& n : R.nodes) {
      CHECK(n.kind == 1 && n.x[1].lo <= 0.5 && 0.5 <= n.x[1].hi && n.x[0].hi - n.x[0].lo < 1e-9);
      if (n.x[0].lo <= lo && lo <= n.x[0].hi) seen |= 1;
      if (n.x[0].lo <= hi && hi <= n.x[0].hi) seen |= 2;
    }
    CHECK(seen == 3);
    Shape s; CHECK(allWays(bump, flatAt(q(1, 2)), s)); CHECK(s.closed == 1 && s.open.empty());
    std::printf("  bump and a plane below its top: 1 closed curve, turning points at u = 1/2 -+ 1/(2 sqrt 3), tubes %d, boxes %d\n", R.tubes, R.boxes);
  }
  // the same bump and the plane x = 3/10: one arc on which u is constant (the turning points of u are useless: another coordinate closes the search)
  {
    const BezierPatch wall = patch(1, 1, {v3(q(3, 10), q(-1), q(-1)), v3(q(3, 10), q(-1), q(2)), v3(q(3, 10), q(2), q(-1)), v3(q(3, 10), q(2), q(2))});
    Shape s; CHECK(allWays(bump, wall, s)); CHECK(s.closed == 0 && s.open.size() == 1);
    if (s.open.size() == 1) { CHECK(s.open[0][0].coord == 1 && s.open[0][1].coord == 1 && s.open[0][0].side != s.open[0][1].side); CHECK(std::fabs(s.open[0][0].x[0] - 0.3) < 1e-12); }
    std::printf("  bump and a plane across it: 1 arc from the side v = 0 to the side v = 1\n");
  }
  // two turning points close together on one arc: the flat square z = 0 and the sheet x = 1/2 + 8 ((y - 1/2)^3 - 3 e^2 (y - 1/2)),
  // e = 1/50, whose x turns at y = 1/2 -+ e. One tube of the tracing holds both turning points: the nearer one must end it.
  {
    const Q e2 = q(1, 2500), a0 = q(-1, 2) + q(12) * e2, a1 = q(6) - q(24) * e2, a2 = q(-12), a3 = q(8);  // (the curve runs from the side u = 0 to the side u = 1)
    // in s, with y = -1/4 + 3 s / 2: x(y) = a0 + a1 y + a2 y^2 + a3 y^3; the control points of x as a cubic in s by the blossom of y -> x at the ends -1/4 and 5/4
    auto blossom = [&](const Q& p, const Q& r, const Q& t) { return a0 + a1 * (p + r + t) / q(3) + a2 * (p * r + r * t + t * p) / q(3) + a3 * p * r * t; };
    const Q lo = q(-1, 4), hi = q(5, 4); const Q bx[4] = {blossom(lo, lo, lo), blossom(lo, lo, hi), blossom(lo, hi, hi), blossom(hi, hi, hi)};
    std::vector<V3> sp; for (int i = 0; i < 4; ++i) for (int j = 0; j < 2; ++j) sp.push_back(v3(bx[i], lo + (hi - lo) * q(i, 3), q(j) - q(1, 2)));
    const BezierPatch sheet = patch(3, 1, sp), square = patch(1, 1, {v3(q(0), q(0), q(0)), v3(q(0), q(1), q(0)), v3(q(1), q(0), q(0)), v3(q(1), q(1), q(0))});
    for (int both = 0; both < 2; ++both) {
      SsiOptions o; o.bothWays = both != 0; o.turnCoord = 0; const PatchIntersection R = intersectPatches(square, sheet, o);
      CHECK(R.curves.size() == 1 && !R.curves[0].closed && R.curves[0].nodes.size() == 4);
      if (R.curves.size() == 1 && R.curves[0].nodes.size() == 4) {
        const auto& nd = R.curves[0].nodes; bool up = true, down = true; int turning = 0;
        for (int i = 0; i + 1 < 4; ++i) { if (!(R.nodes[nd[i]].x[1].hi < R.nodes[nd[i + 1]].x[1].lo)) up = false; if (!(R.nodes[nd[i]].x[1].lo > R.nodes[nd[i + 1]].x[1].hi)) down = false; }
        for (int i = 1; i < 3; ++i) { const SsiNode& n = R.nodes[nd[i]]; turning += n.kind; CHECK(std::fabs(std::fabs(0.5 * (n.x[1].lo + n.x[1].hi) - 0.5) - 0.02) < 1e-9); }
        CHECK(up != down); CHECK(turning == 2);
      }
    }
    Shape s; CHECK(allWays(square, sheet, s)); CHECK(s.closed == 0 && s.open.size() == 1);
    std::printf("  a wiggle: 1 arc through two turning points 1/25 apart, in order\n");
  }
  // above the bump: nothing, and that is an answer, not a refusal
  { Shape s; CHECK(allWays(bump, flatAt(q(4, 5)), s)); CHECK(s.closed == 0 && s.open.empty()); std::printf("  bump and a plane above it: no curve\n"); }
  // rational patches: a quarter of the cylinder x^2 + y^2 = 1 (y = 2 a / (1 + a^2) in its parameter a) and a quarter of the
  // cylinder (y - 1/4)^2 + (z - 1/2)^2 = 1/4 around a line parallel to x: one arc, from the side of the second where
  // y = 3/4 (a = (4 - sqrt 7) / 3) to its side where y = 1/4 (a = 4 - sqrt 15)
  {
    const std::vector<Q> w{q(1), q(1), q(1), q(1), q(2), q(2)};
    const BezierPatch cz = patch(2, 1, {v3(q(1), q(0), q(-1)), v3(q(1), q(0), q(2)), v3(q(1), q(1), q(-1)), v3(q(1), q(1), q(2)), v3(q(0), q(1), q(-1)), v3(q(0), q(1), q(2))}, w);
    const BezierPatch cx = patch(2, 1, {v3(q(-1), q(3, 4), q(1, 2)), v3(q(2), q(3, 4), q(1, 2)), v3(q(-1), q(3, 4), q(1)), v3(q(2), q(3, 4), q(1)), v3(q(-1), q(1, 4), q(1)), v3(q(2), q(1, 4), q(1))}, w);
    Shape s; CHECK(allWays(cz, cx, s)); CHECK(s.closed == 0 && s.open.size() == 1);
    if (s.open.size() == 1) {
      const End& e0 = s.open[0][0].side == 0 ? s.open[0][0] : s.open[0][1]; const End& e1 = s.open[0][0].side == 0 ? s.open[0][1] : s.open[0][0];
      CHECK(e0.coord == 2 && e0.side == 0 && e1.coord == 2 && e1.side == 1);
      CHECK(std::fabs(e0.x[0] - (4 - std::sqrt(7.0)) / 3) < 1e-12 && std::fabs(e1.x[0] - (4 - std::sqrt(15.0))) < 1e-12);
      CHECK(std::fabs(e0.x[1] - 0.5) < 1e-12 && std::fabs(e1.x[1] - 2.0 / 3) < 1e-12);  // z = 1/2 and z = 1, in the parameter of the height -1 .. 2
    }
    std::printf("  two quarter cylinders (rational patches): %zu arc between two sides of the second, at a = (4 - sqrt 7) / 3 and a = 4 - sqrt 15\n", s.open.size());
  }
}

// ---------------------------------------------------------------- configurations that must be refused
static void testRefused() {
  std::printf("[refused: no proof exists, and none is claimed]\n");
  const BezierPatch bump = patch(2, 2, {v3(q(0), q(0), q(0)), v3(q(0), q(1, 2), q(0)), v3(q(0), q(1), q(0)), v3(q(1, 2), q(0), q(0)), v3(q(1, 2), q(1, 2), q(3)), v3(q(1, 2), q(1), q(0)),
                                        v3(q(1), q(0), q(0)), v3(q(1), q(1, 2), q(0)), v3(q(1), q(1), q(0))});
  auto refused = [&](const char* name, const BezierPatch& A, const BezierPatch& B) {
    bool thrown = false; std::string why; const auto t0 = std::chrono::steady_clock::now();
    try { intersectPatches(A, B); } catch (const ncut_detail::Unsupported& e) { thrown = true; why = e.what(); }
    std::printf("  %-44s %s  [%.2f s]\n", name, thrown ? why.c_str() + (why.find("patches:") == std::string::npos ? 0 : why.find("patches:") + 9) : "NOT REFUSED", std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
    CHECK(thrown);
  };
  // the plane through the top of the bump: the two touch in one point
  refused("a plane that touches the bump at its top", bump, patch(1, 1, {v3(q(-1), q(-1), q(3, 4)), v3(q(-1), q(2), q(3, 4)), v3(q(2), q(-1), q(3, 4)), v3(q(2), q(2), q(3, 4))}));
  // the plane z = 0 holds the four sides of the bump
  refused("a plane through the sides of the bump", bump, patch(1, 1, {v3(q(-1), q(-1), q(0)), v3(q(-1), q(2), q(0)), v3(q(2), q(-1), q(0)), v3(q(2), q(2), q(0))}));
  // a patch against itself
  refused("a patch and itself", bump, bump);
  // the curve leaves through a corner of the flat patch: the plane z = 1/2 cut to the square [1/2, 2]^2 has its corner (1/2, 1/2) inside the loop... and its sides cross the loop where the loop crosses v = 1/2 and u = 1/2
  {
    const double c = 0.5 - 0.5 / std::sqrt(3.0); (void)c;
    // the corner of this flat patch is the point (1/2, 1/2 - 1/(2 sqrt 3))... not rational; instead a corner ON the curve of a rational pair: the plane z = 3/4 (u + v) meets the corner (1, 1, 3/2)? use two planes
    const BezierPatch A = patch(1, 1, {v3(q(0), q(0), q(0)), v3(q(0), q(1), q(0)), v3(q(1), q(0), q(0)), v3(q(1), q(1), q(0))});
    const BezierPatch B = patch(1, 1, {v3(q(1, 2), q(1, 2), q(-1)), v3(q(1, 2), q(1, 2), q(1)), v3(q(2), q(1), q(-1)), v3(q(2), q(1), q(1))});  // its side s = 0 is the line through (1/2, 1/2, .): the curve starts inside A, fine
    Shape s; CHECK(allWays(A, B, s)); CHECK(s.open.size() == 1);
    const BezierPatch C = patch(1, 1, {v3(q(0), q(0), q(-1)), v3(q(0), q(0), q(1)), v3(q(2), q(1), q(-1)), v3(q(2), q(1), q(1))});  // its side s = 0 passes through the corner (0, 0, 0) of A
    refused("a curve that starts in a corner of a patch", A, C);
  }
}

// ---------------------------------------------------------------- two graphs z = f(x, y), z = g(x, y): the curve is f - g = 0
static void testGraphs() {
  std::printf("[two bicubic graphs over overlapping rectangles: the curve is the algebraic curve f - g = 0, arranged exactly]\n");
  std::mt19937 rng(20261201); std::uniform_int_distribution<int> H(-32, 32);
  struct Rect { Q x0, x1, y0, y1; };
  const Rect big{q(-1, 4), q(5, 4), q(-1, 4), q(5, 4)}, shifted{q(1, 3), q(4, 3), q(-1, 3), q(2, 3)}, unit{q(0), q(1), q(0), q(1)};
  int done = 0, bad = 0, refusedHere = 0, curves = 0, closed = 0, tubesAll = 0; double slowest = 0;
  for (int it = 0; it < 36; ++it) {
    const Rect rp = it % 3 == 2 ? big : unit, rq = it % 3 == 0 ? big : it % 3 == 1 ? shifted : unit;
    std::vector<Q> zp, zq;
    for (int k = 0; k < 16; ++k) { const int a = H(rng); zp.push_back(q(a, 64)); }
    for (int k = 0; k < 16; ++k) { const int a = H(rng); zq.push_back(q(a, 64)); }
    // every sixth pair: a hill in the middle of the smaller patch and its rim pushed down, so that the curve is closed
    if (it % 3 == 0 && it % 2 == 1) for (int k = 0; k < 16; ++k) zp[k] = zp[k] + ((k == 5 || k == 6 || k == 9 || k == 10) ? q(3) : q(-2));
    const BezierPatch P = graph(rp.x0, rp.x1, rp.y0, rp.y1, zp), Q_ = graph(rq.x0, rq.x1, rq.y0, rq.y1, zq);
    // the window: the overlap of the two rectangles; F in the window's own coordinates (xi, eta) in [0, 1]^2
    const Q wx0 = std::max(rp.x0, rq.x0), wx1 = std::min(rp.x1, rq.x1), wy0 = std::max(rp.y0, rq.y0), wy1 = std::min(rp.y1, rq.y1);
    const BiPoly X = BiPoly::constant(wx0) + scaled(BiPoly::X(), wx1 - wx0), Y = BiPoly::constant(wy0) + scaled(BiPoly::Y(), wy1 - wy0);
    auto height = [&](const BezierPatch& B, const Rect& r) {
      const auto pw = B.power(); const BiPoly s = scaled(X - BiPoly::constant(r.x0), q(1) / (r.x1 - r.x0)), t = scaled(Y - BiPoly::constant(r.y0), q(1) / (r.y1 - r.y0));
      BiPoly f; for (int a = 0; a <= 3; ++a) for (int b = 0; b <= 3; ++b) f = f + scaled(power(s, a) * power(t, b), pw[2][a][b]);
      return f;
    };
    const BiPoly F = height(P, rp) - height(Q_, rq);
    const auto t0 = std::chrono::steady_clock::now();
    Shape s; int tubes = 0; std::string why;
    if (!allWays(P, Q_, s, &tubes, &why)) { ++refusedHere; std::printf("    %2d refused: %s\n", it, why.c_str() + why.find("patches:") + 9); continue; }
    const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); slowest = std::max(slowest, sec);
    const std::vector<RefCurve> ref = refCurves(arrange(F));
    const double X0 = wx0.toDouble(), X1 = wx1.toDouble(), Y0 = wy0.toDouble(), Y1 = wy1.toDouble(), px0 = rp.x0.toDouble(), px1 = rp.x1.toDouble(), py0 = rp.y0.toDouble(), py1 = rp.y1.toDouble();
    bool ok = agrees(s, ref, [&](const End& e) { return std::array<double, 2>{(px0 + e.x[0] * (px1 - px0) - X0) / (X1 - X0), (py0 + e.x[1] * (py1 - py0) - Y0) / (Y1 - Y0)}; });
    // every end lies on the side of the window that its patch and edge say
    for (const auto& o : s.open) for (const End& e : o) {
      const Rect& r = e.coord < 2 ? rp : rq; const Q val = e.coord % 2 == 0 ? (e.side ? r.x1 : r.x0) : (e.side ? r.y1 : r.y0);
      if (!(e.coord % 2 == 0 ? (val == wx0 || val == wx1) : (val == wy0 || val == wy1))) ok = false;
    }
    ++done; curves += (int)s.open.size() + s.closed; closed += s.closed; tubesAll += tubes;
    if (!ok) { ++bad; std::printf("    %2d DIFFERS: %zu open and %d closed, the exact arrangement has %zu curves\n", it, s.open.size(), s.closed, ref.size()); }
  }
  std::printf("  %d pairs compared (%d curves, %d of them closed, %d tubes), %d refused, %d differ; slowest pair %.1f s for all eight ways\n", done, curves, closed, tubesAll, refusedHere, bad, slowest);
  CHECK(bad == 0); CHECK(done >= 30); CHECK(curves >= 30); CHECK(closed >= 3);
}

// ---------------------------------------------------------------- three graphs: the points on all three, against f - g = f - h = 0
static void testTriple() {
  std::printf("[three bicubic graphs: the points on all three, against the exact common zeros of f - g and f - h]\n");
  std::mt19937 rng(20261205); std::uniform_int_distribution<int> H(-32, 32);
  const Q b0 = q(-1, 4), b1 = q(5, 4), c0 = q(-1, 3), c1 = q(4, 3);
  int done = 0, bad = 0, refusedHere = 0, points = 0; double slowest = 0;
  for (int it = 0; it < 16; ++it) {
    std::vector<Q> zp, zq, zx;
    for (int k = 0; k < 16; ++k) { const int a = H(rng); zp.push_back(q(a, 64)); }
    for (int k = 0; k < 16; ++k) { const int a = H(rng); zq.push_back(q(a, 64)); }
    for (int k = 0; k < 16; ++k) { const int a = H(rng); zx.push_back(q(a, 64)); }
    const BezierPatch P = graph(q(0), q(1), q(0), q(1), zp), Q_ = graph(b0, b1, b0, b1, zq), X = graph(c0, c1, c0, c1, zx);
    auto height = [&](const BezierPatch& B, const Q& lo, const Q& hi) {
      const auto pw = B.power(); const BiPoly s = scaled(BiPoly::X() - BiPoly::constant(lo), q(1) / (hi - lo)), t = scaled(BiPoly::Y() - BiPoly::constant(lo), q(1) / (hi - lo));
      BiPoly f; for (int a = 0; a <= 3; ++a) for (int b = 0; b <= 3; ++b) f = f + scaled(power(s, a) * power(t, b), pw[2][a][b]);
      return f;
    };
    const BiPoly fp = height(P, q(0), q(1)), F1 = fp - height(Q_, b0, b1), F2 = fp - height(X, c0, c1);
    const auto t0 = std::chrono::steady_clock::now();
    std::vector<TriplePoint> mine; int boxes = 0;
    try { mine = triplePoints(P, Q_, X, SsiOptions(), &boxes); } catch (const ncut_detail::Unsupported& e) { ++refusedHere; const std::string why = e.what(); std::printf("    %2d refused: %s\n", it, why.c_str() + why.rfind(": ") + 2); continue; }
    slowest = std::max(slowest, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
    std::vector<std::array<double, 2>> want, got;
    try { for (Pt2& p : solveSystem(F1, F2)) if (p.x.cmp(q(0)) > 0 && p.x.cmp(q(1)) < 0 && p.y.cmp(q(0)) > 0 && p.y.cmp(q(1)) < 0) want.push_back({p.x.toDouble(), p.y.toDouble()}); } catch (const std::exception& e) { std::printf("    %2d the referee refuses: %s\n", it, e.what()); continue; }
    for (const TriplePoint& r : mine) got.push_back({0.5 * (r.x[0].lo + r.x[0].hi), 0.5 * (r.x[1].lo + r.x[1].hi)});
    std::sort(want.begin(), want.end()); std::sort(got.begin(), got.end());
    bool ok = want.size() == got.size(); for (size_t i = 0; ok && i < want.size(); ++i) ok = std::fabs(want[i][0] - got[i][0]) < 1e-7 && std::fabs(want[i][1] - got[i][1]) < 1e-7;
    for (const TriplePoint& r : mine) for (int a = 0; a < 6; ++a) CHECK(r.x[a].hi - r.x[a].lo < 1e-9);
    ++done; points += (int)want.size(); if (!ok) { ++bad; std::printf("    %2d DIFFERS: %zu points, the exact system has %zu\n", it, got.size(), want.size()); }
  }
  std::printf("  %d triples compared (%d common points), %d refused, %d differ; slowest %.1f s\n", done, points, refusedHere, bad, slowest);
  CHECK(bad == 0); CHECK(done >= 12); CHECK(points >= 8);
}

// ---------------------------------------------------------------- a biquadratic patch and a quarter cylinder (rational)
static void testCylinder() {
  std::printf("[a biquadratic patch and a quarter of a cylinder (a rational patch): the exact cut of the cylinder on the patch]\n");
  const std::vector<Q> w{q(1), q(1), q(1), q(1), q(2), q(2)};
  const BezierPatch cz = patch(2, 1, {v3(q(1), q(0), q(-1)), v3(q(1), q(0), q(2)), v3(q(1), q(1), q(-1)), v3(q(1), q(1), q(2)), v3(q(0), q(1), q(-1)), v3(q(0), q(1), q(2))}, w);
  std::mt19937 rng(20261202); std::uniform_int_distribution<int> J(-12, 12);
  int done = 0, bad = 0, refusedHere = 0, curves = 0, closed = 0;
  for (int it = 0; it < 24; ++it) {
    // a wavy sheet near the point (0.7, 0.7, 0.5) of the cylinder, well inside the quarter and its height. Biquadratic:
    // the exact cut of a quadric on it has degree (4, 4), which the referee arranges in seconds (a bicubic sheet gives
    // degree (6, 6), and the referee does not finish)
    std::vector<V3> p;
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) { const int a = J(rng); const int b = J(rng); const int c = J(rng);
      const Q r = q(7, 10) + q(a, 48), along = q(-1, 5) + q(i, 5) + q(b, 256), up = q(1, 5) + q(3 * j, 10) + q(c, 256);
      p.push_back(v3(r * q(7, 10) - along * q(7, 10) + q(21, 100), r * q(7, 10) + along * q(7, 10) + q(21, 100), up)); }
    const BezierPatch P = patch(2, 2, p);
    Shape s; std::string why;
    if (!allWays(P, cz, s, nullptr, &why)) { ++refusedHere; std::printf("    %2d refused: %s\n", it, why.c_str() + why.find("patches:") + 9); continue; }
    std::vector<RefCurve> ref;
    try { ref = refCurves(arrangeOnPatch({cutOnPatch(chartOf(P), equationOf(Cylinder{v3(q(0), q(0), q(0)), v3(q(0), q(0), q(1)), q(1)}))})); } catch (const std::exception& e) { std::printf("    %2d the referee refuses: %s\n", it, e.what()); continue; }
    const bool ok = agrees(s, ref, [](const End& e) { return std::array<double, 2>{e.x[0], e.x[1]}; });
    for (const auto& o : s.open) for (const End& e : o) CHECK(e.coord < 2);  // (the sheet stays inside the quarter: every end is on a side of the sheet)
    ++done; curves += (int)s.open.size() + s.closed; closed += s.closed;
    if (!ok) { ++bad; std::printf("    %2d DIFFERS: %zu open and %d closed, the exact arrangement has %zu curves\n", it, s.open.size(), s.closed, ref.size()); }
  }
  std::printf("  %d sheets compared (%d curves, %d of them closed), %d refused, %d differ\n", done, curves, closed, refusedHere, bad);
  CHECK(bad == 0); CHECK(done >= 18); CHECK(curves >= 12);
}

// ---------------------------------------------------------------- whole surfaces: curves across the seams of the patches
static NurbsCurve polyline(const std::vector<V3>& p) { std::vector<Q> k{q(0)}; for (size_t i = 0; i < p.size(); ++i) k.push_back(q((long long)i)); k.push_back(q((long long)p.size() - 1)); return NurbsCurve::make(1, k, p); }
static NurbsCurve circleXZ(const Q& cx, const Q& cz, const Q& r) {
  const long long X[9] = {1, 1, 0, -1, -1, -1, 0, 1, 1}, Y[9] = {0, 1, 1, 1, 0, -1, -1, -1, 0}, W[9] = {1, 1, 2, 2, 4, 4, 8, 8, 16};
  std::vector<V3> p; std::vector<Q> w; for (int i = 0; i < 9; ++i) { p.push_back(v3(cx + r * q(X[i]), q(0), cz + r * q(Y[i]))); w.push_back(q(W[i])); }
  std::vector<Q> k; for (int x : {0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4}) k.push_back(q(x));
  return NurbsCurve::make(2, k, p, w);
}
// a large flat patch in the plane n.X = d, around the point of the plane nearest to c
static std::vector<BezierPatch> flatPatch(const V3& n, const Q& d, const V3& c) {
  V3 u; for (int j = 0; j < 3; ++j) { V3 e(q(0), q(0), q(0)); e[j] = q(1); u = cross(n, e); if (!isZero(u)) break; }
  const V3 v = cross(n, u), o = c + n * ((d - dot(n, c)) / dot(n, n));
  // (u and v are not unit vectors: |u| >= 1 / sqrt 2 |n| ... with integer normals of length >= 1 the factor 12 is plenty for solids of size 3)
  const V3 U = u * q(12), V = v * (q(12) / dot(n, n)) * q(3);
  return {patch(1, 1, {o - U - V, o - U + V, o + U - V, o + U + V})};
}
static void testSurfaces() {
  std::printf("[whole surfaces: the pieces of the curves joined across the seams, against the exact section of the solid and a count of seam crossings]\n");
  const V3 O = v3(q(0), q(0), q(0)), EZ = v3(q(0), q(0), q(1));
  // known: the wall of a cylinder (four patches) and a slanted plane - one closed curve through four seams
  {
    const std::vector<BezierPatch> wall = revolve(polyline({v3(q(1), q(0), q(0)), v3(q(1), q(0), q(2))}), O, EZ).patches();
    const SurfaceIntersection R = intersectSurfaces(wall, flatPatch(v3(q(1), q(1), q(5)), q(5), O));
    CHECK(R.curves.size() == 1 && R.curves[0].closed && R.curves[0].pieces.size() == 4 && R.seamPoints == 4);
    // a thinner cylinder across it, sticking out through the wall twice and out of the open ends: two arcs that end on the rims
    const std::vector<BezierPatch> thin = revolve(polyline({v3(q(1, 2), q(0), q(-3)), v3(q(1, 2), q(0), q(3))}), v3(q(1, 5), q(1, 7), q(1)), v3(q(2), q(1), q(2))).patches();
    const SurfaceIntersection T = intersectSurfaces(wall, thin); int open = 0; for (const SurfaceCurve& c : T.curves) open += !c.closed;
    CHECK(T.curves.size() == 2 && open == 2);
    std::printf("  a cylinder's wall and a plane: 1 closed curve in 4 pieces; and a thinner slanted cylinder: %zu arcs, %d seam points\n", T.curves.size(), T.seamPoints);
    // a closed curve that stays inside one patch of each surface is a curve of the surfaces too
    const BezierPatch bump = patch(2, 2, {v3(q(0), q(0), q(0)), v3(q(0), q(1, 2), q(0)), v3(q(0), q(1), q(0)), v3(q(1, 2), q(0), q(0)), v3(q(1, 2), q(1, 2), q(3)), v3(q(1, 2), q(1), q(0)), v3(q(1), q(0), q(0)), v3(q(1), q(1, 2), q(0)), v3(q(1), q(1), q(0))});
    const SurfaceIntersection L = intersectSurfaces({bump}, flatPatch(EZ, q(1, 2), O));
    CHECK(L.curves.size() == 1 && L.curves[0].closed && L.curves[0].pieces.size() == 1 && L.seamPoints == 0);
  }
  // the referee: the number of loops of the exact section. (Its rings list more points than the crossings of patch edges
  // in some sections - found on macOS, where the random planes differ - so the number of pieces is checked another way:
  // for the torus, against a count of the sign changes of the plane's equation along the eight seam circles.)
  struct Shape2 { std::vector<int> closed; int open = 0; };
  auto torusSeamPoints = [&](const V3& n, const Q& d) {
    const double nn[3] = {n[0].toDouble(), n[1].toDouble(), n[2].toDouble()}, dd = d.toDouble(); int count = 0;
    auto circle = [&](const double c[3], const double e1[3], const double e2[3], double r) {
      const int N = 20000; double prev = 0;
      for (int i = 0; i <= N; ++i) { const double t = 2 * std::acos(-1.0) * i / N; double v = -dd; for (int k = 0; k < 3; ++k) v += nn[k] * (c[k] + r * (std::cos(t) * e1[k] + std::sin(t) * e2[k])); if (i > 0 && (v > 0) != (prev > 0)) ++count; prev = v; }
    };
    const double ex[3] = {1, 0, 0}, ey[3] = {0, 1, 0}, ez[3] = {0, 0, 1};
    const double par[4][2] = {{2.5, 0}, {1.5, 0}, {2, 0.5}, {2, -0.5}}; for (const auto& pz : par) { const double c[3] = {0, 0, pz[1]}; circle(c, ex, ey, pz[0]); }
    for (int a = 0; a < 4; ++a) { const double er[3] = {a == 0 ? 1.0 : a == 2 ? -1.0 : 0.0, a == 1 ? 1.0 : a == 3 ? -1.0 : 0.0, 0}, c[3] = {2 * er[0], 2 * er[1], 0}; circle(c, er, ez, 0.5); }
    return count;
  };
  auto mine = [&](const std::vector<BezierPatch>& A, const std::vector<BezierPatch>& B) { Shape2 r; const SurfaceIntersection R = intersectSurfaces(A, B); for (const SurfaceCurve& c : R.curves) { if (c.closed) r.closed.push_back((int)c.pieces.size()); else ++r.open; } std::sort(r.closed.begin(), r.closed.end()); return r; };
  const NurbsSolid tor = solidOfRevolution(circleXZ(q(2), q(0), q(1, 2)), O, EZ);
  // a free-form ring: a closed quadratic B-spline profile (six control points, not a circle) turned around the z axis
  std::vector<V3> prof; { const long long px[6] = {9, 13, 12, 8, 5, 6}, pz[6] = {-3, -1, 3, 4, 1, -2}; for (int i = 0; i < 8; ++i) prof.push_back(v3(q(px[i % 6], 4), q(0), q(pz[i % 6], 4))); }
  std::vector<Q> pk; for (int i = 0; i <= 10; ++i) pk.push_back(q(i));
  NurbsSolid ring; bool haveRing = true;
  try { ring = solidOfRevolution(NurbsCurve::make(2, pk, prof), O, EZ); } catch (const std::exception& e) { haveRing = false; std::printf("    (the free-form ring could not be built: %s)\n", e.what()); }
  CHECK(haveRing);
  std::mt19937 rng(20261204); std::uniform_int_distribution<int> Nn(-3, 3), D(-12, 12);
  int done = 0, bad = 0, refusedHere = 0, loops = 0, empty = 0; double slowest = 0;
  for (int it = 0; it < 28; ++it) {
    const NurbsSolid& N = (it % 2 == 0 || !haveRing) ? tor : ring;
    int a = Nn(rng), b = Nn(rng), c = Nn(rng); const int dd = D(rng); if (a == 0 && b == 0 && c == 0) c = 1;
    const V3 n = v3(q(a), q(b), q(c)); const Q d = q(dd, 5) + q(1, 97);
    const auto t0 = std::chrono::steady_clock::now();
    Shape2 m; try { m = mine(N.patches, flatPatch(n, d, O)); } catch (const ncut_detail::Unsupported& e) { ++refusedHere; const std::string why = e.what(); std::printf("    %2d refused: %s\n", it, why.c_str() + why.rfind(": ") + 2); continue; }
    slowest = std::max(slowest, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
    std::vector<int> want;
    try { const SectionRings sr = sectionRings(N, n, d); for (const auto& r : sr.rings) want.push_back((int)r.size()); } catch (const std::exception& e) { std::printf("    %2d the referee refuses: %s\n", it, e.what()); continue; }
    ++done; loops += (int)want.size(); if (want.empty()) ++empty;
    int pieces = 0; for (int c : m.closed) pieces += c;
    const bool seamsOk = &N != &tor || pieces == torusSeamPoints(n, d);
    if (m.open != 0 || m.closed.size() != want.size() || !seamsOk) { ++bad; std::printf("    %2d DIFFERS: %zu closed and %d open, the exact section has %zu loops\n", it, m.closed.size(), m.open, want.size()); }
  }
  // two sections reported from macOS (the exact rings have two points more than there are crossings of seams)
  { const Shape2 a = mine(tor.patches, flatPatch(v3(q(-1), q(-1), q(-2)), q(-9, 5) + q(1, 97), O)); CHECK(a.open == 0 && a.closed.size() == 1 && a.closed[0] == 12 && torusSeamPoints(v3(q(-1), q(-1), q(-2)), q(-9, 5) + q(1, 97)) == 12);
    if (haveRing) { const Shape2 b = mine(ring.patches, flatPatch(v3(q(-2), q(1), q(-3)), q(-11, 5) + q(1, 97), O)); CHECK(b.open == 0 && b.closed.size() == 1 && b.closed[0] == 16); } }
  std::printf("  %d sections of a torus and of a free-form ring compared (%d loops, %d planes that miss), %d refused, %d differ; slowest %.1f s\n", done, loops, empty, refusedHere, bad, slowest);
  CHECK(bad == 0); CHECK(done >= 22); CHECK(loops >= 20);
}

// ---------------------------------------------------------------- an edge of one patch that lies on the other patch
static V3 blossom3(const V3* b, const Q& t0, const Q& t1, const Q& t2) {
  V3 c[4] = {b[0], b[1], b[2], b[3]}; const Q t[3] = {t0, t1, t2};
  for (int r = 0; r < 3; ++r) for (int i = 0; i < 3 - r; ++i) c[i] = c[i] * (q(1) - t[r]) + c[i + 1] * t[r];
  return c[0];
}
static void testSeams() {
  std::printf("[an edge of one patch on the other patch: the curve runs along the edge]\n");
  struct Got { bool ok = false; std::string why; PatchIntersection I; double sec = 0; };
  auto run = [](const BezierPatch& A, const BezierPatch& B) { Got g; const auto t0 = std::chrono::steady_clock::now();
    try { g.I = intersectPatches(A, B); g.ok = true; } catch (const ncut_detail::Unsupported& e) { g.why = e.what(); }
    g.sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); return g; };
  // one curve, along the side `seam`, between the two given values of the edge's own coordinate tc; every sample on the side
  auto oneSeam = [&](const char* name, const Got& g, int seam, int tc, double from, double to) {
    bool good = g.ok && g.I.curves.size() == 1 && g.I.nodes.size() == 2;
    if (good) { const SsiCurve& c = g.I.curves[0]; const SsiNode& a = g.I.nodes[c.nodes.front()]; const SsiNode& b = g.I.nodes[c.nodes.back()];
      good = c.seam == seam && !c.closed && a.seamEnd && b.seamEnd && a.x[tc].lo <= from && from <= a.x[tc].hi && b.x[tc].lo <= to && to <= b.x[tc].hi;
      for (const auto& s : c.samples) if (s[seam / 2] != (double)(seam % 2)) good = false;
      for (size_t i = 0; i + 1 < c.samples.size(); ++i) if (!(c.samples[i][tc] < c.samples[i + 1][tc])) good = false; }
    std::printf("  %-52s %s  [%.2f s]\n", name, good ? "one curve along the edge" : g.ok ? "WRONG" : g.why.c_str(), g.sec); CHECK(good);
  };
  const std::vector<Q> w{q(1), q(1), q(1), q(1), q(2), q(2)};
  // the quarter cylinder x^2 + y^2 = 1, 0 <= z <= 1 (u: the arc from (1, 0) to (0, 1); v: the height)
  const BezierPatch cz = patch(2, 1, {v3(q(1), q(0), q(0)), v3(q(1), q(0), q(1)), v3(q(1), q(1), q(0)), v3(q(1), q(1), q(1)), v3(q(0), q(1), q(0)), v3(q(0), q(1), q(1))}, w);
  auto planeY0 = [&](const Q& x0, const Q& x1, const Q& z0, const Q& z1) { return patch(1, 1, {v3(x0, q(0), z0), v3(x0, q(0), z1), v3(x1, q(0), z0), v3(x1, q(0), z1)}); };
  // its ruling x = 1, y = 0 on the plane y = 0: the whole edge (ends: the two corners of the cylinder's patch, inside the plane's)
  oneSeam("a ruling of a cylinder on a plane", run(cz, planeY0(q(0), q(2), q(-1), q(2))), 0, 1, 0.0, 1.0);
  oneSeam("the same, the plane first", run(planeY0(q(0), q(2), q(-1), q(2)), cz), 4, 3, 0.0, 1.0);
  // a smaller plane: the run ends where the plane's edges z = 1/4 and z = 3/4 cross the ruling (two edges crossing, found exactly)
  oneSeam("a ruling on a plane that ends on it", run(cz, planeY0(q(0), q(2), q(1, 4), q(3, 4))), 0, 1, 0.25, 0.75);
  oneSeam("the same, the plane first", run(planeY0(q(0), q(2), q(1, 4), q(3, 4)), cz), 4, 3, 0.25, 0.75);
  // one end at a corner, the other at a crossing
  oneSeam("a ruling on a plane, one end inside", run(cz, planeY0(q(0), q(2), q(-1), q(1, 2))), 0, 1, 0.0, 0.5);
  // the rim (a quarter circle, degree 2) on the plane z = 0
  const BezierPatch fl = patch(1, 1, {v3(q(-1), q(-1), q(0)), v3(q(-1), q(3), q(0)), v3(q(3), q(-1), q(0)), v3(q(3), q(3), q(0))});
  oneSeam("the rim of a cylinder on a plane", run(cz, fl), 2, 0, 0.0, 1.0);
  oneSeam("the same, the plane first", run(fl, cz), 6, 2, 0.0, 1.0);
  // the pieces of the proof alone
  { SeamRun r; CHECK(edgeOnPatch(cz, planeY0(q(0), q(2), q(-1), q(2)), 0, 0, q(1, 2), r) && r.lo == 0 && r.hi == 1 && r.points == 7 && r.tubes.size() <= r.zones.size());
    CHECK(edgeOnPatch(fl, cz, 3, 0, q(1, 4), r) && r.points == 13);
    // the edge of a plane that lies on the cylinder between z = 0 and z = 1 only: from a point of the piece, and from a point off it
    const BezierPatch pl2 = patch(1, 1, {v3(q(1), q(0), q(-1)), v3(q(1), q(0), q(2)), v3(q(3), q(0), q(-1)), v3(q(3), q(0), q(2))});
    CHECK(edgeOnPatch(pl2, cz, 0, 0, q(1, 2), r) && r.lo < 1.0 / 3 && r.hi > 2.0 / 3 && r.points == 13); CHECK(!edgeOnPatch(pl2, cz, 0, 0, q(1, 8), r));
    // an edge that only passes through the cylinder at the point (3/5, 4/5, 1/3): on the patch there, but not along it
    const BezierPatch pl3 = patch(1, 1, {v3(q(0), q(4, 5), q(1, 3)), v3(q(2), q(4, 5), q(1, 3)), v3(q(0), q(4, 5), q(3)), v3(q(2), q(4, 5), q(3))});
    CHECK(!pointOnPatch(cz, pl3.evalH(q(0), q(3, 10))).empty()); CHECK(!edgeOnPatch(pl3, cz, 0, 0, q(3, 10), r));
    // the ruling on the plane x = 1, which touches the cylinder along it: the edge is on the plane, but the surfaces do not cross. Refused.
    const BezierPatch tg = patch(1, 1, {v3(q(1), q(-1), q(-1)), v3(q(1), q(-1), q(2)), v3(q(1), q(2), q(-1)), v3(q(1), q(2), q(2))});
    bool thrown = false; try { edgeOnPatch(cz, tg, 0, 0, q(1, 2), r); } catch (const ncut_detail::Unsupported&) { thrown = true; } CHECK(thrown);
    const Got g = run(cz, tg); CHECK(!g.ok); std::printf("  %-52s %s\n", "a plane that touches the cylinder along a ruling", g.ok ? "NOT REFUSED" : "refused");
    // a curve that only touches an edge, at the point where an edge of the other patch crosses it: the graph z = 1 - y^2 - x
    // over [0, 2] x [0, 1] meets the plane z = 0 in x = 1 - y^2, which leaves the point (1, 0) along the plane's edge x = 1
    // and bends away. The edge is not on the graph (no run is proved), so the point is not the end of a run. Refused.
    { const BezierPatch flat = patch(1, 1, {v3(q(-1), q(-1), q(0)), v3(q(-1), q(1), q(0)), v3(q(1), q(-1), q(0)), v3(q(1), q(1), q(0))});
      const BezierPatch bend = patch(1, 2, {v3(q(0), q(0), q(1)), v3(q(0), q(1, 2), q(1)), v3(q(0), q(1), q(0)), v3(q(2), q(0), q(-1)), v3(q(2), q(1, 2), q(-1)), v3(q(2), q(1), q(-2))});
      const Got t = run(flat, bend); CHECK(!t.ok); std::printf("  %-52s %s\n", "a curve that touches an edge where two edges cross", t.ok ? "NOT REFUSED" : "refused");
      const Got t2 = run(bend, flat); CHECK(!t2.ok); }
    // (2026-12-20) A side that only TOUCHES the other patch, in a point of that patch's own side: a tube of radius 1/2
    // round the z axis and the upper half of the ball of radius 1/2 in it. A ruling of the tube touches the ball in a
    // point of its equator - a corner of the ball's patch; a meridian of the ball touches the tube there, on a ruling
    // that is a side of the tube's patch; the equator lies on the tube, which touches the ball along it. No run is
    // proved for any of them (false, or refused) - and the question comes back: until this date the proof tried up to
    // 2^20 exact points of the side, each a miss that decided nothing, where the box round the arc reached beyond the
    // other patch's square (181,315 exact tests and 70 s for one call, measured; GEONEL_SSI_OLDSEAMMISS=1 gives that again).
    { const std::vector<BezierPatch> tube = revolve(polyline({v3(q(1, 2), q(0), q(-1)), v3(q(1, 2), q(0), q(1))}), v3(q(0), q(0), q(0)), v3(q(0), q(0), q(1))).patches();
      const std::vector<BezierPatch> cap = revolve(NurbsCurve::make(2, {q(0), q(0), q(0), q(1), q(1), q(1)}, {v3(q(1, 2), q(0), q(0)), v3(q(1, 2), q(0), q(1, 2)), v3(q(0), q(0), q(1, 2))}, {q(1), q(1), q(2)}), v3(q(0), q(0), q(0)), v3(q(0), q(0), q(1))).patches();
      int asked = 0, runs = 0, no = 0, refusedN = 0; const auto t0 = std::chrono::steady_clock::now();
      for (size_t i = 0; i < tube.size() && i < 2; ++i) for (size_t j = 0; j < cap.size() && j < 2; ++j) for (int coord = 0; coord < 4; ++coord) for (int side = 0; side < 2; ++side) for (const Q& tau : {q(0), q(1, 2), q(1)}) {
        SeamRun r2; ++asked; try { ++(edgeOnPatch(tube[i], cap[j], coord, side, tau, r2) ? runs : no); } catch (const ncut_detail::Unsupported&) { ++refusedN; } catch (const std::runtime_error&) { ++refusedN; } }
      std::printf("  %-52s %d asked: %d runs, %d none, %d refused  [%.2f s]\n", "sides of a tube and of the ball that touches it", asked, runs, no, refusedN, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
      CHECK(asked == 96 && runs == 0 && no > 0); }
    // the plane's own edge is the ruling: an edge along an edge. Refused.
    const Got h = run(pl2, cz); CHECK(!h.ok); std::printf("  %-52s %s\n", "an edge of the plane along the ruling", h.ok ? "NOT REFUSED" : "refused"); }
  // an edge on the other patch, and an ordinary curve of the same two patches: the graph z = y g(x, y) (its edge y = 0 on
  // the plane z = 0) is positive near that edge and negative further on - the plane cuts it once more across the patch
  { std::vector<Q> z; for (int i = 0; i < 4; ++i) { z.push_back(q(0)); z.push_back(q(1)); z.push_back(q(-2) + q(i, 4)); z.push_back(q(-3)); }
    const BezierPatch gr = graph(q(0), q(1), q(0), q(1), z);
    const Got g = run(gr, patch(1, 1, {v3(q(-1), q(-1), q(0)), v3(q(-1), q(2), q(0)), v3(q(2), q(-1), q(0)), v3(q(2), q(2), q(0))}));
    int seams = 0, open = 0; if (g.ok) for (const SsiCurve& c : g.I.curves) { if (c.seam == 2) ++seams; else if (!c.closed && c.seam < 0) ++open; }
    std::printf("  %-52s %s  [%.2f s]\n", "an edge on a plane and one more curve across", g.ok ? (seams == 1 && open == 1 && g.I.curves.size() == 2 ? "the edge and one open curve" : "WRONG") : g.why.c_str(), g.sec);
    CHECK(g.ok && seams == 1 && open == 1 && g.I.curves.size() == 2); }
  // random bicubic graphs. (a) a wall through the graph's edge x = 1: the edge curve itself (continued a quarter beyond
  // both ends), swept along a direction in the plane x = 1 - the graph meets the wall in exactly its edge, by construction
  // (heights and tilts small enough that the edge is never parallel to the sweep: there the wall would be singular).
  // (b) a wall that hangs from the curve x = 1/2 of the graph (its middle half): the wall's edge lies inside the graph.
  // (the same numbers on every platform: std::uniform_int_distribution differs between standard libraries - with libc++'s
  // numbers the hanging wall of graphs 0 and 1 is refused, "touch along it, no proof that they cross". This is the
  // method of libstdc++ 11 and later for a 32-bit engine, so that the examples are the ones the test was written with.)
  struct Pick { int lo, hi; int operator()(std::mt19937& g) const { const uint32_t range = (uint32_t)(hi - lo) + 1; uint64_t prod = (uint64_t)g() * range; uint32_t low = (uint32_t)prod;
    if (low < range) { const uint32_t thr = (0u - range) % range; while (low < thr) { prod = (uint64_t)g() * range; low = (uint32_t)prod; } } return lo + (int)(prod >> 32); } };
  std::mt19937 rng(11); const Pick H{-8, 8}, T{-2, 2};
  int doneA = 0, doneB = 0; double secA = 0, secB = 0;
  for (int it = 0; it < 4; ++it) {
    std::vector<Q> z; for (int i = 0; i < 16; ++i) z.push_back(q(H(rng), 16));
    const BezierPatch gr = graph(q(0), q(1), q(0), q(1), z);
    V3 e[4], c[4]; for (int j = 0; j < 4; ++j) e[j] = fromH(gr.at(3, j));
    const Q lo = q(-1, 4), hi = q(5, 4); c[0] = blossom3(e, lo, lo, lo); c[1] = blossom3(e, lo, lo, hi); c[2] = blossom3(e, lo, hi, hi); c[3] = blossom3(e, hi, hi, hi);
    const V3 d = v3(q(0), q(T(rng), 8), q(1));
    std::vector<V3> wp; for (int i = 0; i < 4; ++i) { wp.push_back(c[i] - d); wp.push_back(c[i] + d); }
    const BezierPatch wall = patch(3, 1, wp);
    { const Got g = run(gr, wall); secA += g.sec; char nm[64]; std::snprintf(nm, 64, "random graph %d: its edge on a wall", it); oneSeam(nm, g, 1, 1, 0.0, 1.0); ++doneA; }
    { const Got g = run(wall, gr); secA += g.sec; char nm[64]; std::snprintf(nm, 64, "random graph %d: the wall first", it); oneSeam(nm, g, 5, 3, 0.0, 1.0); ++doneA; }
    if (it >= 2) continue;
    V3 m[4]; for (int j = 0; j < 4; ++j) { V3 col[4]; for (int i = 0; i < 4; ++i) col[i] = fromH(gr.at(i, j)); m[j] = blossom3(col, q(1, 2), q(1, 2), q(1, 2)); }
    const Q a = q(1, 4), b = q(3, 4); V3 k[4] = {blossom3(m, a, a, a), blossom3(m, a, a, b), blossom3(m, a, b, b), blossom3(m, b, b, b)};
    const V3 d2 = v3(q(T(rng), 8), q(T(rng), 8), q(1));
    std::vector<V3> hp; for (int i = 0; i < 4; ++i) { hp.push_back(k[i] - d2); hp.push_back(k[i]); }
    const Got g = run(patch(3, 1, hp), gr); secB += g.sec; char nm[64]; std::snprintf(nm, 64, "random graph %d: a wall hanging from its middle", it); oneSeam(nm, g, 3, 0, 0.0, 1.0); ++doneB;
  }
  std::printf("  random bicubic graphs: %d with their edge on a wall (%.1f s), %d with a wall's edge on them (%.1f s)\n", doneA, secA, doneB, secB);
  // Two hanging walls that were refused ("touch along it, no proof that they cross") although they cross the graph
  // squarely - the wall's direction against the graph's normal stays between 0.98 and 1.10 along the edge. (They are
  // the two cases libc++'s random numbers gave for the loop above.) The edge is exactly the line s = 1/2 of the graph:
  // the proof's box around it was drawn narrower than the rounding of its own test (nurbs_ssi.hpp, seamRun).
  { struct Hang { long long z[16]; long long tx, ty; };
    int n = 0;
    for (const Hang& h : {Hang{{8, 5, 4, -7, -1, 5, 8, -8, 5, 4, -4, -6, 4, -7, 2, -3}, -1, 1}, Hang{{-5, -2, 3, -8, 7, -8, -2, 3, 2, 4, 6, -1, 7, -8, 0, 8}, -2, 0}}) {
      std::vector<Q> z; for (int i = 0; i < 16; ++i) z.push_back(q(h.z[i], 16));
      const BezierPatch gr = graph(q(0), q(1), q(0), q(1), z);
      V3 m[4]; for (int j = 0; j < 4; ++j) { V3 col[4]; for (int i = 0; i < 4; ++i) col[i] = fromH(gr.at(i, j)); m[j] = blossom3(col, q(1, 2), q(1, 2), q(1, 2)); }
      const Q a = q(1, 4), b = q(3, 4); V3 k[4] = {blossom3(m, a, a, a), blossom3(m, a, a, b), blossom3(m, a, b, b), blossom3(m, b, b, b)};
      const V3 d2 = v3(q(h.tx, 8), q(h.ty, 8), q(1));
      std::vector<V3> hp; for (int i = 0; i < 4; ++i) { hp.push_back(k[i] - d2); hp.push_back(k[i]); }
      char nm[64]; std::snprintf(nm, 64, "a hanging wall, tilt (%lld, %lld) / 8 (was refused)", h.tx, h.ty); oneSeam(nm, run(patch(3, 1, hp), gr), 3, 0, 0.0, 1.0); ++n;
    }
    CHECK(n == 2); }

  // whole surfaces: a cylinder in two storeys of four patches each (seams: four rulings, and the rim z = 1 between the
  // storeys). A curve along a seam is found with both patches at the seam; one of the two is kept, and the pieces join
  // at the corners of the patches and where they cross a seam of the other surface.
  auto quarter = [&](int k, const Q& z0, const Q& z1) {
    const long long X[5] = {1, 0, -1, 0, 1}, Y[5] = {0, 1, 0, -1, 0};
    const V3 a = v3(q(X[k]), q(Y[k]), q(0)), b = v3(q(X[k + 1]), q(Y[k + 1]), q(0)), m = a + b;
    auto up = [](const V3& p, const Q& z) { return v3(p[0], p[1], z); };
    return patch(2, 1, {up(a, z0), up(a, z1), up(m, z0), up(m, z1), up(b, z0), up(b, z1)}, w);
  };
  std::vector<BezierPatch> cyl; for (int lev = 0; lev < 2; ++lev) for (int k = 0; k < 4; ++k) cyl.push_back(quarter(k, q(lev), q(lev + 1)));
  // expected: the number of curves, of them closed, the pieces of each, the pieces dropped as doubles, the joints
  auto whole = [&](const char* name, const std::vector<BezierPatch>& A, const std::vector<BezierPatch>& B, int curves, int closed, int piecesEach, int shadows, int joints) {
    bool ok = false; std::string why; const auto t0 = std::chrono::steady_clock::now(); int gotClosed = 0, sh = 0; bool shape = true; SurfaceIntersection I;
    try { I = intersectSurfaces(A, B); ok = true; } catch (const ncut_detail::Unsupported& e) { why = e.what(); }
    if (ok) { for (const SurfaceCurve& c : I.curves) { gotClosed += c.closed; if ((int)c.pieces.size() != piecesEach) shape = false; for (const SurfacePiece& pc : c.pieces) if (I.pairs[pc.a][pc.b].curves[pc.curve].seam < 0 || I.shadow[pc.a][pc.b][pc.curve]) shape = false; }
      for (const auto& r : I.shadow) for (const auto& x : r) for (char c : x) sh += c; }
    const bool good = ok && shape && (int)I.curves.size() == curves && gotClosed == closed && sh == shadows && I.seamPoints == joints;
    std::printf("  %-52s %s  [%.2f s]\n", name, good ? "as expected" : ok ? "WRONG" : why.c_str(), std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count()); CHECK(good);
  };
  whole("cylinder in 8 patches, a plane through two rulings", cyl, {planeY0(q(-2), q(2), q(1, 4), q(7, 4))}, 2, 0, 2, 4, 2);
  whole("the same, the plane first", {planeY0(q(-2), q(2), q(1, 4), q(7, 4))}, cyl, 2, 0, 2, 4, 2);
  whole("the plane of the rim between the storeys", cyl, {patch(1, 1, {v3(q(-2), q(-2), q(1)), v3(q(-2), q(2), q(1)), v3(q(2), q(-2), q(1)), v3(q(2), q(2), q(1))})}, 1, 1, 4, 4, 4);
  whole("the plane in two patches (its seam crosses the rulings)", cyl, {planeY0(q(-2), q(2), q(1, 4), q(1, 2)), planeY0(q(-2), q(2), q(1, 2), q(7, 4))}, 2, 0, 3, 6, 4);
  whole("half a plane: one ruling", cyl, {planeY0(q(1, 2), q(2), q(1, 4), q(7, 4))}, 1, 0, 2, 2, 1);
}

// ---------------------------------------------------------------- the same pair, moved, scaled and turned
// x -> t + 2^k R x with a rational rotation R takes the two patches to two patches in the same position to each
// other: the curves are the same curves of the same parameters. (The equations are written in a frame of the pair -
// nurbs_ssi.hpp: PairFrame. Without it these pairs give the same curves too, the slowest placement in 13.6 s instead
// of 4.2 s; the cuts of whole solids that were refused or took a hundred times as long: tests_patch, "the same cut
// wherever the solid lies".)
static BezierPatch placedPatch(const BezierPatch& B, int rot, int k, const V3& t) {
  static const long long R[3][3][3] = {{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}, {{2, -1, 2}, {2, 2, -1}, {-1, 2, 2}}, {{3, 0, 4}, {0, 5, 0}, {-4, 0, 3}}}; static const long long den[3] = {1, 3, 5};
  const Q sc = k >= 0 ? q(1LL << k) : q(1, 1LL << -k);
  BezierPatch out = B;
  for (H4& h : out.h) { const H4 a = h; for (int r = 0; r < 3; ++r) h[r] = (q(R[rot][r][0]) * a[0] + q(R[rot][r][1]) * a[1] + q(R[rot][r][2]) * a[2]) * sc / q(den[rot]) + t[r] * a[3]; }
  return out;
}
static void testPlaced() {
  std::printf("[the same pair of patches moved, scaled by a power of two and turned: the same curves]\n");
  std::mt19937 rng(20261207); std::uniform_int_distribution<int> H(-32, 32), T(-4096, 4096); int pairs = 0, placements = 0, refusedHere = 0, differ = 0; double slowest = 0;
  std::vector<std::pair<BezierPatch, BezierPatch>> all;
  // a bump and a flat patch through it (a closed curve), a weighted quarter of a cylinder and a flat patch askew to it
  // (the shape of every cut of a turned part), and pairs of bicubic graphs
  all.push_back({patch(2, 2, {v3(q(0), q(0), q(0)), v3(q(0), q(1, 2), q(0)), v3(q(0), q(1), q(0)), v3(q(1, 2), q(0), q(0)), v3(q(1, 2), q(1, 2), q(3)), v3(q(1, 2), q(1), q(0)), v3(q(1), q(0), q(0)), v3(q(1), q(1, 2), q(0)), v3(q(1), q(1), q(0))}),
                 patch(1, 1, {v3(q(-1), q(-1), q(1, 2)), v3(q(-1), q(2), q(1, 2)), v3(q(2), q(-1), q(1, 2)), v3(q(2), q(2), q(1, 2))})});
  all.push_back({patch(2, 1, {v3(q(1), q(0), q(0)), v3(q(1), q(0), q(2)), v3(q(1), q(1), q(0)), v3(q(1), q(1), q(2)), v3(q(0), q(1), q(0)), v3(q(0), q(1), q(2))}, {q(2), q(2), q(1), q(1), q(1), q(1)}),
                 patch(1, 1, {v3(q(-1), q(-1), q(1, 3)), v3(q(-1), q(3), q(5, 3)), v3(q(3), q(-1), q(2, 3)), v3(q(3), q(3), q(2))})});
  for (int it = 0; it < 4; ++it) { std::vector<Q> zp, zq; for (int k = 0; k < 16; ++k) zp.push_back(q(H(rng), 64)); for (int k = 0; k < 16; ++k) zq.push_back(q(H(rng), 64)); all.push_back({graph(q(0), q(1), q(0), q(1), zp), graph(q(-1, 4), q(5, 4), q(-1, 4), q(5, 4), zq)}); }
  for (const auto& pr : all) {
    Shape ref; std::string why; if (!allWays(pr.first, pr.second, ref, nullptr, &why)) continue;  // (a pair refused where it stands: not of this test)
    ++pairs;
    for (int v = 0; v < 4; ++v) {
      // the size from 1 / 1024 to 128, the distance up to 4096 times the size
      const int rot = (int)(rng() % 3), k = (int)(rng() % 18) - 10; const Q sc = k >= 0 ? q(1LL << k) : q(1, 1LL << -k);
      const V3 t = v3(q(T(rng)) * sc, q(T(rng)) * sc, q(T(rng)) * sc);
      const auto t0 = std::chrono::steady_clock::now(); Shape s;
      if (!allWays(placedPatch(pr.first, rot, k, t), placedPatch(pr.second, rot, k, t), s, nullptr, &why)) { ++refusedHere; std::printf("    refused (turned %d, scale 2^%d): %s\n", rot, k, why.c_str()); continue; }
      slowest = std::max(slowest, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count()); ++placements;
      if (!same(s, ref) || s.turning != ref.turning) { ++differ; std::printf("    DIFFERS (turned %d, scale 2^%d): %zu open and %d closed against %zu and %d\n", rot, k, s.open.size(), s.closed, ref.open.size(), ref.closed); }
    }
  }
  std::printf("  %d pairs at %d placements, %d refused, %d differ; slowest placement %.1f s for all eight ways\n", pairs, placements, refusedHere, differ, slowest);
  CHECK(pairs >= 5); CHECK(refusedHere == 0); CHECK(differ == 0);
}

#include "tests_nurbs_ssi_same.inc"
#include "tests_nurbs_ssi_turn.inc"

// ---------------------------------------------------------------- signAtPoint (2026-12-21)
// The sign of a polynomial at a point with algebraic coordinates, as pointOnPatchExact and edgeCrossings ask it: the
// same as signAt (bipoly.hpp) and as the exact value, where the value is zero (known), where it is +-2^-200 (known: no
// double interval tells) and at random polynomials; and asked again and again, the isolating interval of the root -
// shared, kept with the polynomial - stays as it is (with GEONEL_SSI_OLDSIGN in the environment it narrows at every call:
// the check `still` fails).
static void testSignAtPoint() {
  std::printf("[signAtPoint: the sign at a point with algebraic coordinates, against signAt and the exact value; the root is not narrowed call after call]%c", 10);
  std::mt19937 rng(20261221); auto ri = [&](int a, int b) { return a + (int)(rng() % (unsigned)(b - a + 1)); };
  int points = 0, zeros = 0, tiny = 0, randoms = 0, still = 0;
  for (int it = 0; it < 80; ++it) {
    const Poly p({Q(ri(-9, 9)), Q(ri(-9, 9)), Q(ri(-9, 9)), Q(ri(1, 5))});
    const std::vector<AlgReal> rs = AlgReal::roots(p); if (rs.empty()) continue;
    const AlgReal x = rs[rng() % rs.size()]; if (x.isRational()) continue;
    const Poly g({Q(ri(-5, 5)), Q(ri(-5, 5)), Q(ri(-3, 3))}); const AlgReal y = x.apply(g);  // (a number in the field of x)
    const BiPoly G({Poly({Q(ri(-7, 7)), Q(ri(-7, 7))}), Poly({Q(ri(-7, 7)), Q(ri(1, 7))}), Poly({Q(ri(1, 4))})});
    const BiPoly F0 = (BiPoly::Y() - BiPoly::ofX(g)) * G, eps = BiPoly::constant(Q(BigInt(1), BigInt::pow2(200)));
    ++points;
    // zero at the point; a little above; a little below (known)
    { const bool ok = signAtPoint(F0, x, y) == 0; CHECK(ok); zeros += ok; }
    { const bool ok = signAtPoint(F0 + eps, x, y) == 1 && signAtPoint(F0 - eps, x, y) == -1; CHECK(ok); tiny += ok; }
    // any polynomial: the exact value, and signAt
    { const int exact = valueAt(G, x, y).sign(); const bool ok = signAtPoint(G, x, y) == exact; CHECK(ok); randoms += ok; }
    // asked again and again: once the interval of the root is as narrow as doubles can use (2^-80 of the root: 30 calls
    // at most get there, each narrows it by 3 bits or more), it stays as it is
    for (int k = 0; k < 30 && !doublesSeeNoFurther(x); ++k) CHECK(signAtPoint(F0, x, y) == 0);
    CHECK(doublesSeeNoFurther(x));
    const Q w1 = x.baseRoot().hi() - x.baseRoot().lo();
    for (int k = 0; k < 40; ++k) CHECK(signAtPoint(F0, x, y) == 0);
    { const bool ok = x.baseRoot().hi() - x.baseRoot().lo() == w1; CHECK(ok); still += ok; }  // (a root found to be rational on the way: its interval is a point, and stays one)
    // (signAt last: it narrows the root)
    CHECK(signAt(F0, x, y) == 0 && signAt(F0 + eps, x, y) == 1 && signAt(F0 - eps, x, y) == -1 && signAt(G, x, y) == valueAt(G, x, y).sign());
  }
  CHECK(points >= 40);
  std::printf("  %d points (a root of a cubic and a number in its field): zero where the value is zero %d, the sign of +-2^-200 %d, the exact sign of a random polynomial %d, the root's interval the same after 40 more calls %d%c", points, zeros, tiny, randoms, still, 10);
}

int main(int argc, char** argv) {
  // (an argument: only the sections whose letters it holds - b k r g t c s e p f o n)
  const std::string only = argc > 1 ? argv[1] : "bkrgtcsepfon";
  auto on = [&](char c) { return only.find(c) != std::string::npos; };
  if (on('b')) testBlocks(); if (on('k')) testKnown(); if (on('r')) testRefused(); if (on('g')) testGraphs(); if (on('t')) testTriple(); if (on('c')) testCylinder(); if (on('s')) testSurfaces(); if (on('e')) testSeams();
  if (on('p')) testPlaced(); if (on('f')) testSameAnswers(); if (on('o')) testTurnOrder(); if (on('n')) testSignAtPoint();
  std::printf("\n%d checks, %d failed (refused in the random tests: %d)\n", g_checks, g_fail, g_refused);
  return g_fail ? 1 : 0;
}
