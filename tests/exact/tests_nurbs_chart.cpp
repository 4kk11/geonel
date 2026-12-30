// tests_nurbs_chart.cpp — rational Bezier patches as charts of the generic engine (nurbs_chart.hpp): the curves that
// planes, quadrics and tori cut on a patch, and their exact arrangement in the parameter square.
#include "geonel/exact/nurbs_chart.hpp"
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <random>
using namespace geonel::exact;

static int g_fail = 0, g_checks = 0;
#define CHECK(cond) do { ++g_checks; if (!(cond)) { ++g_fail; std::printf("  FAIL %s:%d  %s\n", __FILE__, __LINE__, #cond); } } while (0)
static Q q(long long a, long long b = 1) { return Q(BigInt(a), BigInt(b)); }
static std::vector<Q> qs(std::initializer_list<long long> v) { std::vector<Q> r; for (long long x : v) r.push_back(q(x)); return r; }
static V3 v3(Q x, Q y, Q z) { return V3(x, y, z); }

// ---- the arrangement with its counts; Euler's formula V - E + F = 1 + C checks the vertices against the faces
struct Arr { int V = 0, E = 0, F = 0, C = 0; bool euler = false; };
static Arr count(const Cad& c) {
  Arr a; const int nV = (int)c.verts.size();
  std::vector<int> uf(nV); for (int i = 0; i < nV; ++i) uf[i] = i;
  auto find = [&](int x) { while (uf[x] != x) x = uf[x] = uf[uf[x]]; return x; };
  for (const CadPiece& p : c.pieces) uf[find(p.vS)] = find(p.vE);
  for (int v = 0; v < nV; ++v) if (!c.rot[v].empty()) { ++a.V; if (find(v) == v) ++a.C; }
  a.E = (int)c.pieces.size(); a.F = c.countFaces();
  a.euler = a.V - a.E + (a.F + 1) == 1 + a.C;
  return a;
}
static Arr faces(const BezierPatch& p, const std::vector<SurfaceEq>& gs) {
  PatchChart ch = chartOf(p); std::vector<PatchCut> cuts;
  for (const SurfaceEq& g : gs) cuts.push_back(cutOnPatch(ch, g));
  return count(arrangeOnPatch(cuts));
}
#define FACES(expect, patch, ...) do { Arr a_ = faces(patch, {__VA_ARGS__}); CHECK(a_.euler); CHECK(a_.F == (expect)); if (!a_.euler || a_.F != (expect)) std::printf("    V=%d E=%d F=%d C=%d\n", a_.V, a_.E, a_.F, a_.C); } while (0)

// ---- patches
static BezierPatch quarterCylinder() {  // x^2 + y^2 = 1, first quadrant, 0 <= z <= 1; s runs round, t runs up
  const long long X[3] = {1, 1, 0}, Y[3] = {0, 1, 1}, W[3] = {1, 1, 2};
  std::vector<V3> pts; std::vector<Q> w;
  for (int i = 0; i < 3; ++i) for (int j = 0; j < 2; ++j) { pts.push_back(v3(q(X[i]), q(Y[i]), q(j))); w.push_back(q(W[i])); }
  return NurbsSurface::make(2, 1, qs({0, 0, 0, 1, 1, 1}), qs({0, 0, 1, 1}), pts, w).patches()[0];
}
static BezierPatch bump() {  // the graph z = 16 s (1 - s) t (1 - t) over the unit square: a hill of height 1
  std::vector<V3> pts;
  for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) pts.push_back(v3(q(i, 2), q(j, 2), q(i == 1 && j == 1 ? 4 : 0)));
  return NurbsSurface::make(2, 2, qs({0, 0, 0, 1, 1, 1}), qs({0, 0, 0, 1, 1, 1}), pts).patches()[0];
}
static BezierPatch saddle() {  // the graph z = (2 s - 1)(2 t - 1)
  std::vector<V3> pts = {v3(q(0), q(0), q(1)), v3(q(0), q(1), q(-1)), v3(q(1), q(0), q(-1)), v3(q(1), q(1), q(1))};
  return NurbsSurface::make(1, 1, qs({0, 0, 1, 1}), qs({0, 0, 1, 1}), pts).patches()[0];
}
static std::vector<BezierPatch> torusPatches(const Q& R, const Q& r) {  // axis z, centre 0: 16 patches (see tests_nurbs.cpp)
  const long long X[9] = {1, 1, 0, -1, -1, -1, 0, 1, 1}, Y[9] = {0, 1, 1, 1, 0, -1, -1, -1, 0}, W[9] = {1, 1, 2, 2, 4, 4, 8, 8, 16};
  std::vector<V3> pts; std::vector<Q> w;
  for (int i = 0; i < 9; ++i) for (int j = 0; j < 9; ++j) { const Q rho = R + r * q(X[i]); pts.push_back(v3(rho * q(X[j]), rho * q(Y[j]), r * q(Y[i]))); w.push_back(q(W[i] * W[j])); }
  const std::vector<Q> k = qs({0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4});
  return NurbsSurface::make(2, 2, k, k, pts, w).patches();
}
static SurfaceEq plane(long long a, long long b, long long c, Q d) { return equationOf(v3(q(a), q(b), q(c)), d); }

static void testKnown() {
  std::printf("[known cuts]\n");
  const V3 O = v3(q(0), q(0), q(0)), EZ = v3(q(0), q(0), q(1));
  {
    BezierPatch c = quarterCylinder();
    FACES(1, c);                                         // nothing cuts
    FACES(2, c, plane(0, 0, 1, q(1, 2)));                // z = 1/2: a circle of the cylinder, a line t = 1/2
    FACES(2, c, plane(1, 0, 0, q(3, 5)));                // x = 3/5: a ruling, at s = 1/2
    FACES(2, c, plane(1, -1, 0, q(0)));                  // x = y: a ruling at s = sqrt(2) - 1 (irrational)
    FACES(1, c, plane(1, 0, 0, q(2)));                   // x = 2: misses
    FACES(2, c, plane(1, 0, -1, q(0)));                  // z = x: from one corner to the opposite one
    FACES(4, c, plane(0, 0, 1, q(1, 2)), plane(1, 0, 0, q(3, 5)));  // a circle and a ruling
    FACES(4, c, plane(1, -1, 0, q(0)), plane(1, 0, -1, q(0)));      // the irrational ruling crosses the slanted cut
    FACES(3, c, equationOf(Sphere{v3(q(0), q(0), q(1, 2)), q(17, 16)}));  // a sphere about the axis: the circles z = 1/4 and z = 3/4
    FACES(2, c, equationOf(Cone{v3(q(0), q(0), q(-1, 2)), EZ, q(1)}));    // a cone on the axis (radius = height above the apex at z = -1/2): the circle z = 1/2
    PatchChart ch = chartOf(c);
    PatchCut t = cutOnPatch(ch, plane(1, 0, 0, q(1)));   // x = 1 touches along the ruling s = 0, a side of the square
    CHECK(!t.onSurface && t.side[0] && !t.side[1] && isConstant(t.curve) && t.sLines.deg() == 0);
    PatchCut b = cutOnPatch(ch, plane(0, 0, 1, q(0)));   // z = 0 contains the bottom side
    CHECK(b.side[2] && !b.side[3] && isConstant(b.curve));
    CHECK(cutOnPatch(ch, equationOf(Cylinder{O, EZ, q(1)})).onSurface);  // the cylinder itself
    bool thrown = false; try { arrangeOnPatch({cutOnPatch(ch, equationOf(Cylinder{O, EZ, q(1)}))}); } catch (const PatchArrangeError&) { thrown = true; }
    CHECK(thrown);
    thrown = false; try { arrangeOnPatch({cutOnPatch(ch, plane(1, 0, -1, q(0))), cutOnPatch(ch, plane(2, 0, -2, q(0)))}); } catch (const PatchArrangeError&) { thrown = true; }
    CHECK(thrown);  // the same plane twice: the cuts share a curve
  }
  {
    BezierPatch b = bump();
    FACES(2, b, plane(0, 0, 1, q(1, 2)));                // a contour line round the hill
    FACES(1, b, plane(0, 0, 1, q(1)));                   // the tangent plane at the top: one point
    FACES(1, b, plane(0, 0, 1, q(2)));                   // above the hill
    FACES(3, b, plane(0, 0, 1, q(1, 2)), plane(0, 0, 1, q(3, 4)));  // two contour lines, one inside the other
    FACES(4, b, plane(0, 0, 1, q(1, 2)), plane(1, 0, 0, q(1, 2)));  // a contour line and the line s = 1/2 through it
    FACES(2, b, equationOf(Sphere{v3(q(1, 2), q(1, 2), q(1)), q(1, 16)}));  // a small ball on the top
    PatchCut z0 = cutOnPatch(chartOf(b), plane(0, 0, 1, q(0)));  // z = 0: the four sides, nothing else
    CHECK(z0.side[0] && z0.side[1] && z0.side[2] && z0.side[3] && isConstant(z0.curve) && z0.sLines.deg() == 0);
    FACES(1, b, plane(0, 0, 1, q(0)));
  }
  {
    BezierPatch s = saddle();
    FACES(4, s, plane(0, 0, 1, q(0)));                   // z = 0: the lines s = 1/2 and t = 1/2
    FACES(3, s, plane(0, 0, 1, q(1, 4)));                // a hyperbola: two branches
    FACES(6, s, plane(0, 0, 1, q(1, 4)), plane(0, 0, 1, q(0)));  // the hyperbola and its two asymptotes (which it does not meet): 4 quadrants, 2 of them split
  }
  {  // torus R = 2, r = 1/2 as NURBS: the plane y = 0 cuts it in two circles, which are patch borders or lines s/t = const
    auto ps = torusPatches(q(2), q(1, 2));
    CHECK(ps.size() == 16);
    int sides = 0, euler = 0, total = 0;
    for (auto& p : ps) {
      PatchChart ch = chartOf(p);
      PatchCut c = cutOnPatch(ch, plane(0, 1, 0, q(0)));
      sides += c.side[0] + c.side[1] + c.side[2] + c.side[3];
      Arr a = count(arrangeOnPatch({cutOnPatch(ch, plane(1, 1, 1, q(1))), cutOnPatch(ch, equationOf(Sphere{v3(q(2), q(0), q(0)), q(1, 2)}))}));
      euler += a.euler; total += a.F;
      CHECK(cutOnPatch(ch, equationOf(Torus{v3(q(0), q(0), q(0)), v3(q(0), q(0), q(1)), q(2), q(1, 2)})).onSurface);  // the torus itself
    }
    std::printf("  torus: %d patch sides in the plane y = 0; a plane and a sphere: %d faces on 16 patches\n", sides, total);
    CHECK(sides == 16 && euler == 16 && total > 16);
  }
}

// ---- surfaces made from curves (N1): the degrees of the cuts are the ones computed by tools/m5_degrees.py, and the
// arrangements of simple cuts are known
static void testMade() {
  std::printf("[extrusions and surfaces of revolution]\n");
  const V3 O = v3(q(0), q(0), q(0)), EZ = v3(q(0), q(0), q(1));
  // a cubic profile in the plane y = 0, to the right of the z axis
  std::vector<V3> cp = {v3(q(1), q(0), q(-3, 4)), v3(q(7, 4), q(0), q(-1, 4)), v3(q(3, 4), q(0), q(1, 2)), v3(q(3, 2), q(0), q(1))};
  NurbsCurve c = NurbsCurve::make(3, qs({0, 0, 0, 0, 1, 1, 1, 1}), cp);
  const SurfaceEq pl = equationOf(v3(q(1, 3), q(-1, 2), q(1)), q(1, 5)), sp = equationOf(Sphere{v3(q(5, 4), q(1, 2), q(1, 4)), q(1, 2)});
  const SurfaceEq to = equationOf(Torus{v3(q(1), q(1, 2), q(1, 3)), v3(q(3), q(0), q(4)), q(1, 2), q(1, 4)});  // not on the axis of revolution
  auto bideg = [](const PatchChart& ch, const SurfaceEq& g) { BiPoly f = equationOnPatch(ch, g); return std::make_pair(f.degX(), f.degY()); };
  {
    NurbsSurface e = extrude(c, v3(q(0), q(2), q(0)));
    auto ps = e.patches(); CHECK(ps.size() == 1);
    PatchChart ch = chartOf(ps[0]);
    CHECK(bideg(ch, pl) == std::make_pair(3, 1) && bideg(ch, sp) == std::make_pair(6, 2) && bideg(ch, to) == std::make_pair(12, 4));
    FACES(2, ps[0], plane(0, 1, 0, q(1)));                 // across the direction of the extrusion: the line t = 1/2
    FACES(3, ps[0], plane(0, 1, 0, q(1)), plane(0, 1, 0, q(3, 2)));
    FACES(2, ps[0], plane(0, 0, 1, q(0)));                 // along it: one ruling (the profile crosses z = 0 once)
    FACES(4, ps[0], plane(0, 1, 0, q(1)), plane(0, 0, 1, q(0)));
    FACES(2, ps[0], pl);
    FACES(2, ps[0], sp);
  }
  {
    NurbsSurface r = revolve(c, O, EZ);
    auto ps = r.patches(); CHECK(ps.size() == 4);
    PatchChart ch = chartOf(ps[0]);
    // the weights of the circle make the patch of degree 2 in t; the equations lose their common factor (1 + t^2)^k only
    // after division, so the degrees here are those of the raw polynomials
    CHECK(bideg(ch, pl) == std::make_pair(3, 2) && bideg(ch, sp) == std::make_pair(6, 4) && bideg(ch, to) == std::make_pair(12, 8));
    FACES(2, ps[0], plane(0, 0, 1, q(0)));                 // a circle of latitude: one line s = const
    FACES(2, ps[0], plane(1, -1, 0, q(0)));                // a plane through the axis: the meridian at 45 degrees (t = sqrt(2) - 1)
    FACES(4, ps[0], plane(0, 0, 1, q(0)), plane(1, -1, 0, q(0)));
    FACES(2, ps[0], plane(3, -4, 0, q(0)));                // the meridian through (4, 3)/5: t = 1/3
    FACES(2, ps[0], pl);
    int total = 0, euler = 0;                              // a sphere that cuts through two of the four patches
    for (auto& p : ps) { Arr a = faces(p, {sp}); total += a.F; euler += a.euler; }
    CHECK(euler == 4 && total >= 6);
    std::printf("  a sphere on the surface of revolution of a cubic: %d faces on 4 patches\n", total);
  }
}

// ---- random patches. Two referees that do not use the arrangement:
// (1) the pulled-back polynomial against the equation evaluated at the point of the patch (plain rational arithmetic),
// (2) the number of faces against the regions of constant sign on a grid (doubles; counted only where two grid sizes agree).
static int signRegions(const std::vector<BiPoly>& F, int n) {
  std::vector<std::vector<std::vector<double>>> cf;
  for (const BiPoly& f : F) { std::vector<std::vector<double>> c; for (const Poly& p : f.c) { std::vector<double> r; for (const Q& x : p.c) r.push_back(x.toDouble()); c.push_back(r); } cf.push_back(c); }
  std::vector<int> pat((size_t)n * n);
  for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) {
    const double x = (i + 0.5) / n, y = (j + 0.5) / n; int m = 0;
    for (size_t k = 0; k < cf.size(); ++k) { double v = 0; for (size_t b = cf[k].size(); b-- > 0;) { double r = 0; for (size_t a = cf[k][b].size(); a-- > 0;) r = r * x + cf[k][b][a]; v = v * y + r; } m |= (v > 0) << k; }
    pat[(size_t)i * n + j] = m;
  }
  std::vector<int> uf((size_t)n * n); for (size_t i = 0; i < uf.size(); ++i) uf[i] = (int)i;
  auto find = [&](int x) { while (uf[x] != x) x = uf[x] = uf[uf[x]]; return x; };
  for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) {
    const int a = i * n + j;
    if (i + 1 < n && pat[a] == pat[a + n]) uf[find(a)] = find(a + n);
    if (j + 1 < n && pat[a] == pat[a + 1]) uf[find(a)] = find(a + 1);
    // also across the diagonals: where two curves cross at a sharp angle, the tip of a wedge is a staircase of cells
    // that touch only at their corners. (Faces with the same signs never meet in a crossing of two different curves.)
    if (i + 1 < n && j + 1 < n && pat[a] == pat[a + n + 1]) uf[find(a)] = find(a + n + 1);
    if (i + 1 < n && j > 0 && pat[a] == pat[a + n - 1]) uf[find(a)] = find(a + n - 1);
  }
  // ... and a tip can be sharper than a diagonal staircase: single cells get cut off. Regions of fewer than 4 cells
  // are not counted. (A real face that small makes the two grid sizes disagree; the case is then not compared.)
  std::vector<int> size(uf.size(), 0); for (size_t i = 0; i < uf.size(); ++i) ++size[find((int)i)];
  int r = 0; for (size_t i = 0; i < uf.size(); ++i) r += find((int)i) == (int)i && size[i] >= 4;
  return r;
}
static void testRandom() {
  std::printf("[random patches: cut curves and their arrangement]\n");
  std::mt19937 rng(20261129);
  auto rq = [&](int lo, int hi, int den) { return q((long long)(rng() % (unsigned)((hi - lo) * den + 1)) + (long long)lo * den, den); };
  int patches = 0, pointsOk = 0, pointsBad = 0, eulerBad = 0, compared = 0, agree = 0, unstable = 0, refused = 0, multi = 0, refined = 0;
  for (int it = 0; it < 36; ++it) {
    const int du = 1 + it % 3, dv = 1 + (it / 3) % 3; const bool weighted = it % 2;
    std::vector<V3> pts; std::vector<Q> w;
    for (int i = 0; i <= du; ++i) for (int j = 0; j <= dv; ++j) { pts.push_back(v3(q(i, du) + rq(-1, 1, 8) * q(1, 4), q(j, dv) + rq(-1, 1, 8) * q(1, 4), rq(-1, 1, 4))); w.push_back(weighted ? rq(0, 2, 2) + q(1, 2) : q(1)); }
    std::vector<Q> ku, kv; for (int i = 0; i <= du; ++i) ku.push_back(q(0)); for (int i = 0; i <= du; ++i) ku.push_back(q(1)); for (int i = 0; i <= dv; ++i) kv.push_back(q(0)); for (int i = 0; i <= dv; ++i) kv.push_back(q(1));
    BezierPatch p = NurbsSurface::make(du, dv, ku, kv, pts, w).patches()[0]; ++patches;
    PatchChart ch = chartOf(p);
    const V3 n = v3(rq(-1, 1, 3), rq(-1, 1, 3), q(1)); const Q d = rq(-1, 1, 6) * q(1, 2);
    const Sphere sp{v3(rq(0, 1, 4), rq(0, 1, 4), rq(-1, 1, 4)), rq(0, 1, 8) + q(1, 16)};
    const Torus to{v3(q(1, 2), q(1, 2), q(0)), v3(q(0), q(0), q(1)), q(1, 2), q(1, 4)};
    PatchCut cp = cutOnPatch(ch, equationOf(n, d));
    const BiPoly rs = equationOnPatch(ch, equationOf(sp)), rt = equationOnPatch(ch, equationOf(to));
    // (1) the polynomials are the equations on the patch
    for (int k = 0; k < 5; ++k) {
      const Q s = rq(0, 1, 12), t = rq(0, 1, 12); const H4 h = p.evalH(s, t); const V3 X = fromH(h); const Q D = h[3];
      const V3 e = X - sp.c, f = X - to.c;
      const Q ff = dot(f, f), fa = dot(f, to.a), tor = (ff + to.R * to.R - to.r * to.r) * (ff + to.R * to.R - to.r * to.r) - q(4) * to.R * to.R * (ff - fa * fa);
      const bool ok = cp.raw.at(s, t) == (dot(n, X) - d) * D && rs.at(s, t) == (dot(e, e) - sp.r2) * D * D && rt.at(s, t) == tor * D * D * D * D;
      ok ? ++pointsOk : ++pointsBad;
    }
    // (2) the arrangement of the plane's cut, and of the plane's and the sphere's cuts together
    // The second curve: the sphere's cut on patches of low degree, the cut of a second plane on the others. (A quadric
    // doubles the degree of the curve: on a patch of degree (2, 2) the pair takes seconds, on (3, 2) with weights it
    // did not finish in four minutes. docs/M5_NURBS.md records the times.)
    const bool useSphere = du * dv <= 2;
    const V3 n2 = v3(rq(-1, 1, 3), q(1), rq(-1, 1, 3)); const Q d2 = rq(0, 1, 6);
    const PatchCut c2 = cutOnPatch(ch, useSphere ? equationOf(sp) : equationOf(n2, d2));
    for (int both = 0; both <= 1; ++both) {
      std::vector<PatchCut> cuts = {cp}; if (both) cuts.push_back(c2);
      Arr a; const auto t0 = std::chrono::steady_clock::now();
      struct T { std::chrono::steady_clock::time_point t0; int it, both, du, dv; bool w; ~T() { if (std::getenv("NC_TIMES")) std::fprintf(stderr, "it=%d curves=%d deg=(%d,%d) weighted=%d %.1f s\n", it, both + 1, du, dv, (int)w, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count()); } } timer{t0, it, both, du, dv, weighted};
      try { a = count(arrangeOnPatch(cuts)); } catch (const std::exception& e) { ++refused; std::printf("    refused: %s\n", e.what()); continue; }
      if (!a.euler) ++eulerBad;
      std::vector<BiPoly> raw = {cp.raw}; if (both) raw.push_back(c2.raw);
      int g1 = signRegions(raw, 300), g2 = signRegions(raw, 600);
      // (two coarse grids can agree and both miss a face: on one patch a face 0.0003 wide next to a side. Where the grid
      // and the arrangement differ, the grid is refined before it is believed.)
      if (g1 == g2 && a.F != g1) { g1 = signRegions(raw, 2400); g2 = signRegions(raw, 4800); ++refined; }
      if (g1 != g2) { ++unstable; continue; }
      ++compared; multi += a.F > 2;
      if (a.F == g1) ++agree; else std::printf("    patch %d (%d curves): %d faces, the grid sees %d regions\n", it, both + 1, a.F, g1);
    }
  }
  std::printf("  %d patches; %d points on 3 equations (%d wrong); %d arrangements compared with the grid, %d agree (%d with more than 2 faces); %d unstable on the grid, %d refused, %d fail Euler; the grid refined for %d\n",
              patches, pointsOk + pointsBad, pointsBad, compared, agree, multi, unstable, refused, eulerBad, refined);
  CHECK(pointsBad == 0 && pointsOk == 180);
  CHECK(eulerBad == 0 && refused == 0);
  CHECK(compared >= 50 && agree == compared && multi >= 10);
}

int main() {
  try { testKnown(); testMade(); testRandom(); }
  catch (const std::exception& e) { std::printf("EXCEPTION: %s\n", e.what()); return 2; }
  std::printf("\n%d checks, %d failed\n", g_checks, g_fail);
  return g_fail ? 1 : 0;
}
