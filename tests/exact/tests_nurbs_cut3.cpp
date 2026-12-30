// tests_nurbs_cut3.cpp — NURBS solids cut by three planes through a point, and their volume inside a box
// (nurbs_cut3.hpp). Referees: the cuts by one and two planes, closed formulas, a clipped fine triangulation, and the
// kernel's own Boolean of the same shapes given as analytic solids (sphere, cylinder, torus) with a box.
#include "geonel/exact/nurbs_cut3.hpp"
#include <cstdio>
#include <functional>
#include <random>
using namespace geonel::exact;

static int g_fail = 0, g_checks = 0;
#define CHECK(cond) do { ++g_checks; if (!(cond)) { ++g_fail; std::printf("  FAIL %s:%d  %s\n", __FILE__, __LINE__, #cond); } } while (0)
static Q q(long long a, long long b = 1) { return Q(BigInt(a), BigInt(b)); }
static std::vector<Q> qs(std::initializer_list<long long> v) { std::vector<Q> r; for (long long x : v) r.push_back(q(x)); return r; }
static V3 v3(Q x, Q y, Q z) { return V3(x, y, z); }
static bool near(double a, double b, double eps = 1e-7) { return std::fabs(a - b) <= eps * std::max(1.0, std::fabs(b)); }
static const double PI = std::acos(-1.0);
static const V3 O = v3(q(0), q(0), q(0)), EX = v3(q(1), q(0), q(0)), EY = v3(q(0), q(1), q(0)), EZ = v3(q(0), q(0), q(1));

static NurbsCurve circleXZ(const Q& cx, const Q& cz, const Q& r) {
  const long long X[9] = {1, 1, 0, -1, -1, -1, 0, 1, 1}, Y[9] = {0, 1, 1, 1, 0, -1, -1, -1, 0}, W[9] = {1, 1, 2, 2, 4, 4, 8, 8, 16};
  std::vector<V3> p; std::vector<Q> w;
  for (int i = 0; i < 9; ++i) { p.push_back(v3(cx + r * q(X[i]), q(0), cz + r * q(Y[i]))); w.push_back(q(W[i])); }
  return NurbsCurve::make(2, qs({0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4}), p, w);
}
static NurbsCurve halfCircleXZ(const Q& r) {
  const long long X[5] = {0, 1, 1, 1, 0}, Z[5] = {-1, -1, 0, 1, 1}, W[5] = {1, 1, 2, 2, 4};
  std::vector<V3> p; std::vector<Q> w;
  for (int i = 0; i < 5; ++i) { p.push_back(v3(r * q(X[i]), q(0), r * q(Z[i]))); w.push_back(q(W[i])); }
  return NurbsCurve::make(2, qs({0, 0, 0, 1, 1, 2, 2, 2}), p, w);
}
static NurbsCurve polyline(const std::vector<V3>& p) {
  std::vector<Q> k{q(0)}; for (size_t i = 0; i < p.size(); ++i) k.push_back(q((long long)i)); k.push_back(q((long long)p.size() - 1));
  return NurbsCurve::make(1, k, p);
}

// ---- the referee: a fine triangulation clipped by the planes (flux about the common point)
struct D { double x, y, z; };
static D operator-(D a, D b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
static D operator+(D a, D b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
static D operator*(D a, double s) { return {a.x * s, a.y * s, a.z * s}; }
static double dotd(D a, D b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
static D crossd(D a, D b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
static std::vector<D> clipPoly(const std::vector<D>& in, D n, double d, double sg) {
  std::vector<D> out;
  for (size_t i = 0; i < in.size(); ++i) { const D p = in[i], r = in[(i + 1) % in.size()]; const double fp = sg * (dotd(n, p) - d), fr = sg * (dotd(n, r) - d);
    if (fp >= 0) out.push_back(p);
    if ((fp > 0 && fr < 0) || (fp < 0 && fr > 0)) out.push_back(p + (r - p) * (fp / (fp - fr))); }
  return out;
}
static std::vector<double> refereeVolumes(const NurbsSolid& A, const std::vector<std::pair<V3, Q>>& pl, const V3& x0q, int N = 96) {
  const int K = (int)pl.size(); std::vector<D> n; std::vector<double> d;
  for (auto& [a, b] : pl) { n.push_back({a[0].toDouble(), a[1].toDouble(), a[2].toDouble()}); d.push_back(b.toDouble()); }
  const D X0{x0q[0].toDouble(), x0q[1].toDouble(), x0q[2].toDouble()}; std::vector<double> out(1u << K, 0.0);
  auto tri = [&](D a, D b, D c) {
    for (unsigned k = 0; k < out.size(); ++k) {
      std::vector<D> poly{a, b, c};
      for (int j = 0; j < K && !poly.empty(); ++j) poly = clipPoly(poly, n[j], d[j], k & (1u << j) ? 1 : -1);
      for (size_t i = 1; i + 1 < poly.size(); ++i) out[k] += dotd(poly[0] - X0, crossd(poly[i] - poly[0], poly[i + 1] - poly[0])) / 6;
    }
  };
  for (size_t pi = 0; pi < A.patches.size(); ++pi) {
    const ncut_detail::PatchD pd(A.patches[pi]); std::vector<D> g((N + 1) * (N + 1));
    for (int i = 0; i <= N; ++i) for (int j = 0; j <= N; ++j) { nsolid_detail::D3 X, Xs, Xt; pd.at((double)i / N, (double)j / N, X, Xs, Xt); g[i * (N + 1) + j] = {X.x, X.y, X.z}; }
    const bool fl = A.flip[pi];
    for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) {
      const D a = g[i * (N + 1) + j], b = g[(i + 1) * (N + 1) + j], c = g[(i + 1) * (N + 1) + j + 1], e = g[i * (N + 1) + j + 1];
      if (!fl) { tri(a, b, c); tri(a, c, e); } else { tri(a, c, b); tri(a, e, c); }
    }
  }
  const auto es = nsolid_detail::edgesOf(A);
  for (const auto& c : A.caps) {  // a fan (the caps of these tests are star-shaped about their centroid)
    std::vector<D> loop;
    for (auto [pi, k] : c.edges) { const std::vector<H4> cv = nsolid_detail::reversed(es[4 * pi + k].c); for (int i = 0; i < N; ++i) { nsolid_detail::D3 X, dX; nsolid_detail::curveAt(cv, (double)i / N, X, dX); loop.push_back({X.x, X.y, X.z}); } }
    D m{0, 0, 0}; for (const D& x : loop) m = m + x * (1.0 / loop.size());
    for (size_t i = 0; i < loop.size(); ++i) tri(m, loop[i], loop[(i + 1) % loop.size()]);
  }
  return out;
}

// one corner cut, with the checks every cut must pass
static CornerSplit corner(const char* name, const NurbsSolid& A, const std::vector<std::pair<V3, Q>>& pl, const V3& x0, bool referee = true) {
  const CornerSplit c = splitByPlanesThrough(A, pl, x0); const double total = volume(A), tol = 1e-7 * std::max(1.0, total);
  double sum = 0; for (double v : c.volume) sum += v;
  std::printf("  %-50s", name); for (double v : c.volume) std::printf(" %.6f", v); std::printf("  (sum - total %+.1e)\n", sum - total);
  CHECK(std::fabs(sum - total) < tol);
  for (double v : c.volume) CHECK(v > -tol);
  // leaving a plane out: the parts add up in pairs to the cut by the other planes
  if (pl.size() == 3) for (int j = 0; j < 3; ++j) {
    std::vector<std::pair<V3, Q>> two; for (int i = 0; i < 3; ++i) if (i != j) two.push_back(pl[i]);
    WedgeSplit w; try { w = splitByTwoPlanes(A, two[0].first, two[0].second, two[1].first, two[1].second); } catch (const ncut_detail::Unsupported&) { continue; }
    for (int k = 0; k < 4; ++k) {
      const int b0 = k & 1, b1 = (k >> 1) & 1; int lo = 0, idx = 0; for (int i = 0; i < 3; ++i) if (i != j) { if (idx == 0 ? b0 : b1) lo |= 1 << i; ++idx; }
      CHECK(std::fabs(c.volume[lo] + c.volume[lo | (1 << j)] - w.volume[k]) < tol);
    }
  }
  if (pl.size() == 2) { try { const WedgeSplit w = splitByTwoPlanes(A, pl[0].first, pl[0].second, pl[1].first, pl[1].second); for (int k = 0; k < 4; ++k) CHECK(std::fabs(c.volume[k] - w.volume[k]) < tol); } catch (const ncut_detail::Unsupported&) {} }
  if (pl.size() == 1) { const PlaneSplit s = splitByPlane(A, pl[0].first, pl[0].second); CHECK(std::fabs(c.volume[0] - s.volumeBelow) < tol && std::fabs(c.volume[1] - s.volumeAbove) < tol); }
  if (referee) { const std::vector<double> r = refereeVolumes(A, pl, x0); for (size_t k = 0; k < r.size(); ++k) CHECK(std::fabs(c.volume[k] - r[k]) < 1e-3 * total); }
  return c;
}

static void testCorners() {
  std::printf("[three planes through a point]\n");
  const NurbsSolid sph = solidOfRevolution(halfCircleXZ(q(3, 2)), O, EZ), tor = solidOfRevolution(circleXZ(q(2), q(0), q(1, 2)), O, EZ);
  const NurbsSolid cyl = solidOfRevolution(polyline({v3(q(1), q(0), q(0)), v3(q(1), q(0), q(2))}), O, EZ);
  const NurbsSolid box = extrusionSolid(polyline({v3(q(0), q(0), q(0)), v3(q(2), q(0), q(0)), v3(q(2), q(3), q(0)), v3(q(0), q(3), q(0)), v3(q(0), q(0), q(0))}), v3(q(0), q(0), q(5)));
  const NurbsSolid lbar = extrusionSolid(polyline({v3(q(0), q(0), q(0)), v3(q(3), q(0), q(0)), v3(q(3), q(1), q(0)), v3(q(1), q(1), q(0)), v3(q(1), q(2), q(0)), v3(q(0), q(2), q(0)), v3(q(0), q(0), q(0))}), v3(q(0), q(0), q(1)));
  const double VS = 4.0 / 3 * PI * 3.375, VT = 2 * PI * PI * 2 * 0.25;
  CornerSplit c = corner("sphere, the coordinate planes (octants)", sph, {{EX, q(0)}, {EY, q(0)}, {EZ, q(0)}}, O);
  for (double v : c.volume) CHECK(near(v, VS / 8));
  c = corner("sphere, a corner off the centre", sph, {{EX, q(1, 2)}, {EY, q(1, 4)}, {EZ, q(-1, 2)}}, v3(q(1, 2), q(1, 4), q(-1, 2)));
  c = corner("sphere, three slanted planes", sph, {{v3(q(1), q(2), q(2)), q(1)}, {v3(q(2), q(-2), q(1)), q(1)}, {v3(q(2), q(1), q(-2)), q(1)}}, v3(q(5, 9), q(1, 9), q(1, 9)));
  c = corner("sphere, a corner outside the sphere", sph, {{EX, q(2)}, {EY, q(2)}, {EZ, q(2)}}, v3(q(2), q(2), q(2)));
  CHECK(near(c.volume[0], VS));
  c = corner("torus, the coordinate planes", tor, {{EX, q(0)}, {EY, q(0)}, {EZ, q(0)}}, O);
  for (double v : c.volume) CHECK(near(v, VT / 8));
  c = corner("torus, a corner in the tube", tor, {{EX, q(2)}, {EY, q(1, 4)}, {EZ, q(1, 8)}}, v3(q(2), q(1, 4), q(1, 8)));
  c = corner("cylinder, a corner on the axis (through both caps)", cyl, {{EX, q(0)}, {EY, q(0)}, {EZ, q(1)}}, v3(q(0), q(0), q(1)));
  for (double v : c.volume) CHECK(near(v, PI / 4));
  c = corner("cylinder, three slanted planes (all cross a cap)", cyl, {{v3(q(1), q(0), q(1)), q(1, 2)}, {v3(q(0), q(1), q(1)), q(1, 2)}, {v3(q(1), q(1), q(-1)), q(-1, 2)}}, v3(q(0), q(0), q(1, 2)));
  c = corner("cylinder, two planes with parallel chords in a cap", cyl, {{v3(q(1), q(0), q(1)), q(1, 2)}, {v3(q(1), q(0), q(-1)), q(0)}}, v3(q(1, 4), q(0), q(1, 4)));  // refused by splitByTwoPlanes; here the chords are taken as they are
  c = corner("box, a corner inside", box, {{EX, q(1)}, {EY, q(1)}, {EZ, q(2)}}, v3(q(1), q(1), q(2)));
  { const double want[8] = {2, 2, 4, 4, 3, 3, 6, 6}; for (int k = 0; k < 8; ++k) CHECK(near(c.volume[k], want[k])); }
  c = corner("box, three slanted planes through an inner point", box, {{v3(q(1), q(1), q(1)), q(4)}, {v3(q(1), q(-1), q(0)), q(0)}, {v3(q(1), q(1), q(-2)), q(-2)}}, v3(q(1), q(1), q(2)));
  c = corner("L bar, a corner in the bend", lbar, {{EX, q(1, 2)}, {EY, q(1, 2)}, {EZ, q(1, 2)}}, v3(q(1, 2), q(1, 2), q(1, 2)), false);
  { const double want[4] = {0.125, 0.625, 0.375, 0.875};  // the four quarters of the L about (1/2, 1/2), half the height each
    for (int k = 0; k < 8; ++k) CHECK(near(c.volume[k], want[k % 4])); }
  c = corner("one plane", sph, {{EZ, q(1, 2)}}, v3(q(0), q(0), q(1, 2)));
  c = corner("two planes", tor, {{EX, q(0)}, {v3(q(3), q(-4), q(0)), q(0)}}, O);
  auto stage = [&](const std::function<void()>& f) { try { f(); } catch (const BoolError& e) { return e.stage; } return std::string("ok"); };
  CHECK(stage([&] { splitByPlanesThrough(sph, {{EX, q(0)}, {EY, q(0)}, {EZ, q(1)}}, O); }) == "input");            // the third plane misses the common point
  CHECK(stage([&] { splitByPlanesThrough(sph, {{EX, q(0)}, {v3(q(2), q(0), q(0)), q(0)}}, O); }) == "input");      // parallel
  CHECK(stage([&] { splitByPlanesThrough(sph, {}, O); }) == "input");
}

// The volume inside a box, against the kernel's Boolean of the same shape as an analytic solid with the box.
static void testBox() {
  std::printf("[the volume inside a box]\n");
  const NurbsSolid sph = solidOfRevolution(halfCircleXZ(q(3, 2)), O, EZ), tor = solidOfRevolution(circleXZ(q(2), q(0), q(1, 2)), O, EZ);
  const NurbsSolid cyl = solidOfRevolution(polyline({v3(q(1), q(0), q(0)), v3(q(1), q(0), q(2))}), O, EZ);
  const MixedSolid aSph = toMixed(BallSolid{Sphere{O, q(9, 4)}}), aTor = toMixed(TorusSolid{Torus{O, EZ, q(2), q(1, 2)}}), aCyl = toMixed(CylinderSolid{Cylinder{O, EZ, q(1)}, q(0), q(2)});
  struct Case { const char* name; const NurbsSolid* n; const MixedSolid* a; V3 lo, hi; };
  const std::vector<Case> cases = {
    {"sphere, a box across it", &sph, &aSph, v3(q(-1, 2), q(-1), q(-2)), v3(q(1), q(1, 2), q(1, 2))},
    {"sphere, a box round a piece of its surface", &sph, &aSph, v3(q(1, 2), q(1, 4), q(1, 4)), v3(q(2), q(2), q(2))},
    {"sphere, a box inside", &sph, &aSph, v3(q(-1, 2), q(-1, 2), q(-1, 2)), v3(q(1, 2), q(1, 2), q(1, 2))},
    {"sphere, a box round all of it", &sph, &aSph, v3(q(-2), q(-2), q(-2)), v3(q(2), q(2), q(2))},
    {"torus, a block across the tube", &tor, &aTor, v3(q(1), q(-1), q(-1)), v3(q(3), q(1), q(1))},
    {"torus, a box over a quarter", &tor, &aTor, v3(q(1, 4), q(1, 8), q(-1, 4)), v3(q(3), q(3), q(1, 4))},
    {"cylinder, a box cutting side and both caps", &cyl, &aCyl, v3(q(-1, 2), q(-2), q(-1)), v3(q(2), q(1, 2), q(3))},
    {"cylinder, a box cutting side and one cap", &cyl, &aCyl, v3(q(-1, 4), q(-1, 2), q(1, 2)), v3(q(2), q(2), q(3))},
  };
  for (const Case& c : cases) {
    const double v = volumeInBox(*c.n, c.lo, c.hi);
    const double want = volume(boolean(*c.a, toMixed(makeBox(c.lo[0], c.lo[1], c.lo[2], c.hi[0], c.hi[1], c.hi[2])), Op::Intersection));
    std::printf("  %-46s %.9f   the analytic kernel: %.9f   (%+.1e)\n", c.name, v, want, v - want);
    // The analytic kernel integrates the volume under torus faces less accurately (about 1e-5 of the volume; planes,
    // cylinders and spheres agree to 13 digits), so the torus cases are compared loosely here and exactly below.
    CHECK(near(v, want, c.a == &aTor ? 2e-5 : 1e-9));
  }
  // torus and block once more, against an integral in polar coordinates (2 sqrt(r^2 - (rho - R)^2) over the part of the
  // ring inside the box): 1.650107715649 (computed separately with 400 Gauss points)
  CHECK(near(volumeInBox(tor, v3(q(1), q(-1), q(-1)), v3(q(3), q(1), q(1))), 1.650107715649, 1e-9));
  // a quarter of the torus is known exactly
  CHECK(near(volumeInBox(tor, v3(q(0), q(0), q(-1)), v3(q(3), q(3), q(1))), 2 * PI * PI * 2 * 0.25 / 4, 1e-10));
  CHECK(near(volumeInBox(sph, v3(q(-1, 2), q(-1, 2), q(-1, 2)), v3(q(1, 2), q(1, 2), q(1, 2))), 1.0));  // the box itself
  bool thrown = false; try { volumeInBox(sph, O, v3(q(1), q(0), q(1))); } catch (const BoolError& e) { thrown = e.stage == "input"; }
  CHECK(thrown);
}

static void testRandom() {
  std::printf("[random solids, corners and boxes]\n");
  std::mt19937 rng(31415);
  auto rq = [&](int lo, int hi, int den) { return q((long long)(rng() % (unsigned)((hi - lo) * den + 1)) + (long long)lo * den, den); };
  int cuts = 0, bad = 0, refused = 0, many = 0; double worst = 0;
  for (int it = 0; it < 16; ++it) {
    const int n = 5 + it % 3; std::vector<V3> p; std::vector<Q> w;
    for (int i = 0; i < n; ++i) { const double a = 2 * PI * i / n; const Q r = q(1) + rq(-1, 1, 8) * q(1, 4);
      p.push_back(v3(q(3) + r * Q::fromDouble(std::round(std::cos(a) * 64) / 64), q(0), r * Q::fromDouble(std::round(std::sin(a) * 64) / 64))); w.push_back(it % 2 ? rq(0, 1, 2) + q(1, 2) : q(1)); }
    p.push_back(p[0]); w.push_back(w[0]);
    std::vector<Q> k = {q(0), q(0), q(0)}; for (int i = 1; i <= n - 2; ++i) k.push_back(q(i)); for (int i = 0; i < 3; ++i) k.push_back(q(n - 1));
    NurbsCurve c = NurbsCurve::make(2, k, p, w);
    const bool rev = it % 4 < 2;
    NurbsSolid s = rev ? solidOfRevolution(c, O, EZ) : extrusionSolid(c, v3(rq(-1, 1, 2), rq(1, 3, 2), rq(-1, 1, 2)));
    const V3 x0 = rev ? v3(q(3) + rq(-1, 1, 4), rq(-1, 1, 4), rq(-1, 1, 4)) : v3(q(3) + rq(-1, 1, 4), q(1) + rq(-1, 1, 4), rq(-1, 1, 4));
    std::vector<std::pair<V3, Q>> pl;
    for (int j = 0; j < 3; ++j) { V3 nr = v3(rq(-2, 2, 2), rq(-2, 2, 2), rq(-2, 2, 2)); nr[j] = q(2) + rq(0, 1, 2); pl.push_back({nr, dot(nr, x0)}); }
    CornerSplit cs; try { cs = splitByPlanesThrough(s, pl, x0); } catch (const ncut_detail::Unsupported&) { ++refused; continue; } catch (const std::exception& e) { ++bad; std::printf("    %d: %s\n", it, e.what()); continue; }
    const std::vector<double> ref = refereeVolumes(s, pl, x0); const double total = volume(s); double sum = 0, e = 0; int parts = 0;
    for (int kk = 0; kk < 8; ++kk) { sum += cs.volume[kk]; e = std::max(e, std::fabs(cs.volume[kk] - ref[kk]) / total); parts += ref[kk] > 0.01 * total; }
    ++cuts; many += parts >= 5; worst = std::max(worst, e);
    if (e > 1e-3 || std::fabs(sum - total) > 1e-7 * total) { ++bad; std::printf("    %d (%s): sum %.6f total %.6f, largest difference %.1e\n", it, rev ? "revolution" : "extrusion", sum, total, e); }
  }
  std::printf("  %d corner cuts (%d with five or more parts above 1%% of the solid), %d refused, %d wrong, largest difference from the triangulation %.1e of the volume\n", cuts, many, refused, bad, worst);
  CHECK(bad == 0 && cuts >= 12 && many >= 5);
}

int main() {
  try { testCorners(); testBox(); testRandom(); }
  catch (const std::exception& e) { std::printf("EXCEPTION: %s\n", e.what()); return 2; }
  std::printf("\n%d checks, %d failed\n", g_checks, g_fail);
  return g_fail ? 1 : 0;
}
