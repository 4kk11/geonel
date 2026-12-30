// tests_nurbs_solid.cpp — solids bounded by whole rational Bezier patches and planar caps (nurbs_solid.hpp):
// closedness and orientation (exact), topology, volume (doubles, against closed formulas and independent integrals).
#include "geonel/exact/nurbs_solid.hpp"
#include <cstdio>
#include <functional>
#include <random>
using namespace geonel::exact;

static int g_fail = 0, g_checks = 0;
#define CHECK(cond) do { ++g_checks; if (!(cond)) { ++g_fail; std::printf("  FAIL %s:%d  %s\n", __FILE__, __LINE__, #cond); } } while (0)
static Q q(long long a, long long b = 1) { return Q(BigInt(a), BigInt(b)); }
static std::vector<Q> qs(std::initializer_list<long long> v) { std::vector<Q> r; for (long long x : v) r.push_back(q(x)); return r; }
static V3 v3(Q x, Q y, Q z) { return V3(x, y, z); }
static bool near(double a, double b, double eps = 1e-9) { return std::fabs(a - b) <= eps * std::max(1.0, std::fabs(b)); }
static const double PI = std::acos(-1.0);
static const V3 O = v3(q(0), q(0), q(0)), EZ = v3(q(0), q(0), q(1));

// a full circle of radius r about (cx, 0, cz) in the plane y = 0 (rational weights 1,1,2,2,4,4,8,8,16)
static NurbsCurve circleXZ(const Q& cx, const Q& cz, const Q& r) {
  const long long X[9] = {1, 1, 0, -1, -1, -1, 0, 1, 1}, Y[9] = {0, 1, 1, 1, 0, -1, -1, -1, 0}, W[9] = {1, 1, 2, 2, 4, 4, 8, 8, 16};
  std::vector<V3> p; std::vector<Q> w;
  for (int i = 0; i < 9; ++i) { p.push_back(v3(cx + r * q(X[i]), q(0), cz + r * q(Y[i]))); w.push_back(q(W[i])); }
  return NurbsCurve::make(2, qs({0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4}), p, w);
}
// the right half of a circle about the origin in the plane y = 0, from the south pole to the north pole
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
static std::string refusal(const std::function<void()>& f) { try { f(); } catch (const BoolError& e) { return e.stage; } return "ok"; }

static void show(const char* name, const NurbsSolid& s) {
  NTopo t = analyze(s);
  std::printf("  %-46s V=%zu E=%zu F=%zu (caps %zu) S=%zu closed=%d oriented=%d genus=%lld vol=%.10f\n", name, t.V, t.E, t.F, s.caps.size(), t.S, t.closed, t.oriented, t.genus, volume(s));
}

static void testKnown() {
  std::printf("[known solids]\n");
  {  // torus R = 2, r = 1/2: 16 patches, no caps, genus 1, volume 2 pi^2 R r^2
    NurbsSolid s = solidOfRevolution(circleXZ(q(2), q(0), q(1, 2)), O, EZ); show("torus", s);
    NTopo t = analyze(s);
    CHECK(t.closed && t.oriented && t.genus == 1 && t.S == 1 && t.F == 16 && t.E == 32 && t.V == 16 && s.caps.empty());
    CHECK(near(volume(s), 2 * PI * PI * 2 * 0.25));
  }
  {  // sphere r = 3/2: 8 patches with poles, genus 0, volume 4/3 pi r^3
    NurbsSolid s = solidOfRevolution(halfCircleXZ(q(3, 2)), O, EZ); show("sphere", s);
    NTopo t = analyze(s);
    CHECK(t.closed && t.oriented && t.genus == 0 && t.F == 8 && t.E == 12 && t.V == 6 && s.caps.empty());
    CHECK(near(volume(s), 4.0 / 3 * PI * 3.375));
  }
  {  // cylinder r = 3/2, height 3, as a segment turned round the axis: 4 patches and two disks
    NurbsSolid s = solidOfRevolution(polyline({v3(q(3, 2), q(0), q(-1)), v3(q(3, 2), q(0), q(2))}), O, EZ); show("cylinder (revolved segment)", s);
    NTopo t = analyze(s);
    CHECK(t.closed && t.oriented && t.genus == 0 && t.F == 6 && s.caps.size() == 2 && t.E == 12 && t.V == 8);
    CHECK(near(volume(s), PI * 2.25 * 3));
    bool up = false, down = false; for (auto& c : s.caps) { CHECK(c.n[0].sign() == 0 && c.n[1].sign() == 0); (c.n[2].sign() > 0 ? up : down) = true; CHECK(c.d / c.n[2] == (c.n[2].sign() > 0 ? q(2) : q(-1))); }
    CHECK(up && down);  // the caps look outward: up at z = 2, down at z = -1
  }
  {  // the same cylinder as an extruded circle: same volume, other patches
    const long long X[9] = {1, 1, 0, -1, -1, -1, 0, 1, 1}, Y[9] = {0, 1, 1, 1, 0, -1, -1, -1, 0}, W[9] = {1, 1, 2, 2, 4, 4, 8, 8, 16};
    std::vector<V3> p; std::vector<Q> w; for (int i = 0; i < 9; ++i) { p.push_back(v3(q(3, 2) * q(X[i]), q(3, 2) * q(Y[i]), q(-1))); w.push_back(q(W[i])); }
    NurbsSolid s = extrusionSolid(NurbsCurve::make(2, qs({0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4}), p, w), v3(q(0), q(0), q(3))); show("cylinder (extruded circle)", s);
    NTopo t = analyze(s);
    CHECK(t.closed && t.oriented && t.genus == 0 && t.F == 6 && s.caps.size() == 2);
    CHECK(near(volume(s), PI * 2.25 * 3));
  }
  {  // cone: a segment from the axis outward; a pole at the apex, one disk. Volume pi r^2 h / 3
    NurbsSolid s = solidOfRevolution(polyline({v3(q(0), q(0), q(1)), v3(q(2), q(0), q(4))}), O, EZ); show("cone", s);
    NTopo t = analyze(s);
    CHECK(t.closed && t.oriented && t.genus == 0 && t.F == 5 && s.caps.size() == 1);
    CHECK(near(volume(s), PI * 4 * 3 / 3));
  }
  {  // a box as an extruded square (degree 1): exact corners, volume 2 * 3 * 5
    NurbsSolid s = extrusionSolid(polyline({v3(q(0), q(0), q(0)), v3(q(2), q(0), q(0)), v3(q(2), q(3), q(0)), v3(q(0), q(3), q(0)), v3(q(0), q(0), q(0))}), v3(q(0), q(0), q(5))); show("box (extruded square)", s);
    NTopo t = analyze(s);
    CHECK(t.closed && t.oriented && t.genus == 0 && t.F == 6 && t.E == 12 && t.V == 8);
    CHECK(near(volume(s), 30));
  }
  {  // a slanted extrusion (a prism): volume = base area * height along the normal; a washer: a rectangle turned round the axis
    NurbsSolid s = extrusionSolid(polyline({v3(q(0), q(0), q(0)), v3(q(2), q(0), q(0)), v3(q(0), q(3), q(0)), v3(q(0), q(0), q(0))}), v3(q(1), q(1), q(4))); show("slanted prism", s);
    CHECK(near(volume(s), 3.0 * 4));
    NurbsSolid w = solidOfRevolution(polyline({v3(q(1), q(0), q(0)), v3(q(2), q(0), q(0)), v3(q(2), q(0), q(1)), v3(q(1), q(0), q(1)), v3(q(1), q(0), q(0))}), O, EZ); show("washer (revolved rectangle)", w);
    NTopo t = analyze(w);
    CHECK(t.closed && t.oriented && t.genus == 1 && t.F == 16 && w.caps.empty());  // flat faces are patches here, not caps
    CHECK(near(volume(w), PI * (4 - 1) * 1));
  }
}

static void testDegenerate() {
  std::printf("[open, inconsistent and invalid input]\n");
  NurbsSurface torus = revolve(circleXZ(q(2), q(0), q(1, 2)), O, EZ);
  {  // a torus with one patch missing: the hole is not planar, so it cannot be capped
    NurbsSolid s; s.patches = torus.patches(); s.flip.assign(16, 0);
    CHECK(analyze(s).closed);
    s.patches.pop_back(); s.flip.pop_back();
    NTopo t = analyze(s);
    CHECK(!t.closed && t.openEdges == 4 && t.genus == -1);
  }
  {  // one patch turned inside out: closed, but not oriented
    NurbsSolid s; s.patches = torus.patches(); s.flip.assign(16, 0); s.flip[5] = 1;
    NTopo t = analyze(s);
    CHECK(t.closed && !t.oriented && t.genus == -1);
  }
  {  // a single open patch: the loop of its four edges is not planar
    std::vector<V3> p = {v3(q(0), q(0), q(0)), v3(q(0), q(1), q(1)), v3(q(1), q(0), q(2)), v3(q(1), q(1), q(5))};
    NurbsSurface s = NurbsSurface::make(1, 1, qs({0, 0, 1, 1}), qs({0, 0, 1, 1}), p);
    CHECK(refusal([&] { solidFrom({s}); }) == "input");
  }
  // an extruded curve that is not closed; one that is not planar; a curve turned round an axis it does not reach at one end only
  CHECK(refusal([&] { extrusionSolid(polyline({v3(q(0), q(0), q(0)), v3(q(2), q(0), q(0)), v3(q(2), q(3), q(0))}), v3(q(0), q(0), q(1))); }) == "input");
  CHECK(refusal([&] { extrusionSolid(polyline({v3(q(0), q(0), q(0)), v3(q(2), q(0), q(0)), v3(q(2), q(3), q(1)), v3(q(0), q(3), q(0)), v3(q(0), q(0), q(0))}), v3(q(0), q(0), q(5))); }) == "input");
  CHECK(refusal([&] { solidFrom({}); }) == "input");
  {  // an open profile whose two end circles lie in one plane (a bowl shape: both ends at z = 0): a cap with a hole
    CHECK(refusal([&] { solidOfRevolution(polyline({v3(q(1), q(0), q(0)), v3(q(1), q(0), q(1)), v3(q(2), q(0), q(1)), v3(q(2), q(0), q(0))}), O, EZ); }) == "unsupported");
  }
  {  // two solids given together: two shells
    NurbsSolid s = solidFrom({torus, revolve(halfCircleXZ(q(1, 2)), v3(q(0), q(0), q(5)), EZ)});
    NTopo t = analyze(s);
    CHECK(t.closed && t.oriented && t.S == 2 && t.genus == 1 && near(volume(s), 2 * PI * PI * 2 * 0.25 + 4.0 / 3 * PI * 0.125));
  }
  {  // orientation does not depend on the direction of the profile: the reversed circle gives the same volume, positive
    NurbsCurve c = circleXZ(q(2), q(0), q(1, 2)); std::vector<V3> p; std::vector<Q> w;
    for (size_t i = c.h.size(); i-- > 0;) { p.push_back(fromH(c.h[i])); w.push_back(c.h[i][3]); }
    NurbsSolid s = solidOfRevolution(NurbsCurve::make(2, c.k, p, w), O, EZ);
    CHECK(analyze(s).oriented && near(volume(s), 2 * PI * PI * 2 * 0.25));
  }
}

// Random profiles. Independent referees: Pappus's theorem for solids of revolution (volume = 2 pi * area * distance of
// the centroid from the axis) and base area * height for extrusions, with area and centroid of the profile from
// one-dimensional integrals of the curve itself (not from the surface).
static void profileMoments(const NurbsCurve& c, double& area, double& mx) {  // in the plane y = 0: signed area and the integral of x over it
  area = 0; mx = 0; const int N = 4000;
  auto pt = [&](int i) { const Q u = c.uMin() + (c.uMax() - c.uMin()) * q(i, N); const V3 p = c.eval(u); return std::make_pair(p[0].toDouble(), p[2].toDouble()); };
  auto prev = pt(0);
  for (int i = 1; i <= N; ++i) { auto cur = pt(i); const double cr = prev.first * cur.second - cur.first * prev.second; area += cr / 2; mx += (prev.first + cur.first) * cr / 6; prev = cur; }
}
static void testRandom() {
  std::printf("[random profiles]\n");
  std::mt19937 rng(20261129);
  auto rq = [&](int lo, int hi, int den) { return q((long long)(rng() % (unsigned)((hi - lo) * den + 1)) + (long long)lo * den, den); };
  int solids = 0, bad = 0; double worst = 0;
  for (int it = 0; it < 24; ++it) {
    // a closed curve of degree 2 round (3, 0, 0) in the plane y = 0: control points on a wobbly circle, to the right of the z axis
    const int n = 5 + it % 4; std::vector<V3> p; std::vector<Q> w;
    for (int i = 0; i < n; ++i) { const double a = 2 * PI * i / n; const Q r = q(1) + rq(-1, 1, 8) * q(1, 3);
      p.push_back(v3(q(3) + r * Q::fromDouble(std::round(std::cos(a) * 64) / 64), q(0), r * Q::fromDouble(std::round(std::sin(a) * 64) / 64))); w.push_back(it % 2 ? rq(0, 1, 2) + q(1, 2) : q(1)); }
    p.push_back(p[0]); w.push_back(w[0]);
    std::vector<Q> k = {q(0), q(0), q(0)}; for (int i = 1; i <= n - 2; ++i) k.push_back(q(i)); for (int i = 0; i < 3; ++i) k.push_back(q(n - 1));
    NurbsCurve c = NurbsCurve::make(2, k, p, w);
    double area, mx; profileMoments(c, area, mx);
    // revolution: Pappus
    NurbsSolid r = solidOfRevolution(c, O, EZ); NTopo tr = analyze(r); ++solids;
    const double vr = volume(r), want = 2 * PI * std::fabs(mx);
    if (!(tr.closed && tr.oriented && tr.genus == 1 && r.caps.empty()) || !near(vr, want, 1e-6)) { ++bad; std::printf("    revolution %d: closed=%d genus=%lld vol=%.9f want %.9f\n", it, tr.closed, tr.genus, vr, want); }
    worst = std::max(worst, std::fabs(vr - want) / want);
    // extrusion along a slanted direction: base area * the y part of the direction
    const V3 d = v3(rq(-1, 1, 2), rq(1, 3, 2), rq(-1, 1, 2));
    NurbsSolid e = extrusionSolid(c, d); NTopo te = analyze(e); ++solids;
    const double ve = volume(e), wantE = std::fabs(area) * d[1].toDouble();
    if (!(te.closed && te.oriented && te.genus == 0 && e.caps.size() == 2) || !near(ve, wantE, 1e-6)) { ++bad; std::printf("    extrusion %d: closed=%d genus=%lld caps=%zu vol=%.9f want %.9f\n", it, te.closed, te.genus, e.caps.size(), ve, wantE); }
    worst = std::max(worst, std::fabs(ve - wantE) / wantE);
  }
  std::printf("  %d solids (24 of revolution against Pappus, 24 extrusions against area x height), %d wrong, largest relative difference %.1e\n", solids, bad, worst);
  CHECK(bad == 0 && solids == 48);
}

int main() {
  try { testKnown(); testDegenerate(); testRandom(); }
  catch (const std::exception& e) { std::printf("EXCEPTION: %s\n", e.what()); return 2; }
  std::printf("\n%d checks, %d failed\n", g_checks, g_fail);
  return g_fail ? 1 : 0;
}
