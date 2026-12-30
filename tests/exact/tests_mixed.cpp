// tests_mixed.cpp — verification of Booleans on solids with planar and cylindrical faces
// (planar solid x cylinder, results fed back in as operands, several parallel cylinders, spheres).
#include "geonel/exact/display.hpp"
#include <chrono>
#include <cstdio>
#include <random>
#include <set>
using namespace geonel::exact;
#ifndef FLUSH_N
#define FLUSH_N 40
#endif
#ifndef RANDOM_N
#define RANDOM_N 40
#endif
#ifndef CHAIN_N
#define CHAIN_N 12
#endif
#ifndef MULTI_N
#define MULTI_N 24
#endif
#ifndef MULTI_SEED
#define MULTI_SEED 9001
#endif
#ifndef CROSS_N
#define CROSS_N 12
#endif
#ifndef EQUAL_N
#define EQUAL_N 12
#endif
#ifndef EQUAL_SEED
#define EQUAL_SEED 2718
#endif
#ifndef SPHCYL_N
#define SPHCYL_N 10
#endif
#ifndef SPHCYL_SEED
#define SPHCYL_SEED 31415
#endif
#ifndef TRIPLE_N
#define TRIPLE_N 4
#endif
#ifndef TRIPLE_SEED
#define TRIPLE_SEED 16180
#endif
#ifndef CROSS_SEED
#define CROSS_SEED 1618
#endif
#ifndef AXES_N
#define AXES_N 12
#endif
#ifndef AXES_SEED
#define AXES_SEED 2718
#endif
#ifndef SPHERE_N
#define SPHERE_N 16
#endif
#ifndef SPHERE_SEED
#define SPHERE_SEED 5150
#endif

static int g_fail = 0, g_checks = 0;
#define CHECK(cond) do { ++g_checks; if (!(cond)) { ++g_fail; std::printf("  FAIL %s:%d  %s\n", __FILE__, __LINE__, #cond); } } while (0)
static Q q(long long a, long long b = 1) { return Q(BigInt(a), BigInt(b)); }
static const double PI = std::acos(-1.0);
static bool near(double a, double b, double eps = 1e-9) { return std::fabs(a - b) <= eps * std::max(1.0, std::fabs(b)); }
static Solid box(long long x0, long long y0, long long z0, long long x1, long long y1, long long z1) { return makeBox(q(x0), q(y0), q(z0), q(x1), q(y1), q(z1)); }
static CylinderSolid zcyl(Q cx, Q cy, Q r2, Q h0, Q h1) { return CylinderSolid{Cylinder{V3(cx, cy, q(0)), V3(q(0), q(0), q(1)), r2}, h0, h1}; }
static double cylVol(const CylinderSolid& c) {
  double al = 0; for (int k = 0; k < 3; ++k) al += std::pow(c.cyl.a[k].toDouble(), 2);
  return PI * c.cyl.r2.toDouble() * (c.h1 - c.h0).toDouble() * std::sqrt(al);
}
static void show(const char* name, const MixedSolid& m) {
  MTopo t = analyze(m); size_t cylFaces = 0;
  for (auto& f : m.faces) cylFaces += !f.planar;
  std::printf("  %-34s V=%zu E=%zu circles=%zu F=%zu (cyl %zu) R=%zu S=%zu closed=%d genus=%lld vol=%.10f\n", name, t.V, t.E, t.closedCurves, t.F,
              cylFaces, t.R, t.S, t.closed, t.genus, volume(m));
}
struct Three { MixedSolid I, D, U; };
static Three all3(const Solid& A, const CylinderSolid& B) { return {boolean(A, B, Op::Intersection), boolean(A, B, Op::Difference), boolean(A, B, Op::Union)}; }
static void identities(const Solid& A, const CylinderSolid& B, const Three& r) {
  double va = volume(A).toDouble(), vb = cylVol(B), vi = volume(r.I), vd = volume(r.D), vu = volume(r.U);
  CHECK(near(vi + vd, va)); CHECK(near(vu, va + vb - vi));
  CHECK(analyze(r.I).closed && analyze(r.D).closed && analyze(r.U).closed);
  // the display mesh must enclose the same volume (independent of the loop-integral volume above)
  for (const MixedSolid* s : {&r.I, &r.D, &r.U}) { double v = volume(*s); CHECK(std::fabs(meshVolume(tessellate(*s, 256)) - v) <= 2e-3 * std::max(1.0, std::fabs(v))); }
}

static void testKnown() {
  std::printf("[known configurations]\n");
  Solid A = box(-2, -2, -2, 2, 2, 2);
  {  // through hole
    CylinderSolid B = zcyl(q(0), q(0), q(1), q(-3), q(3));
    Three r = all3(A, B); identities(A, B, r);
    show("through hole: A - B", r.D); show("through hole: A n B", r.I); show("through hole: A u B", r.U);
    MTopo td = analyze(r.D), ti = analyze(r.I), tu = analyze(r.U);
    CHECK(td.genus == 1 && td.S == 1 && td.F == 7 && td.closedCurves == 2 && near(volume(r.D), 64 - 4 * PI));
    CHECK(ti.genus == 0 && ti.F == 3 && ti.V == 0 && near(volume(r.I), 4 * PI));
    CHECK(tu.genus == 0 && tu.S == 1 && tu.F == 6 + 2 + 2 && near(volume(r.U), 64 + 2 * PI));
  }
  {  // blind pocket
    CylinderSolid B = zcyl(q(0), q(0), q(1), q(0), q(3));
    Three r = all3(A, B); identities(A, B, r);
    show("blind pocket: A - B", r.D);
    MTopo td = analyze(r.D);
    CHECK(td.genus == 0 && td.S == 1 && td.F == 8 && near(volume(r.D), 64 - 2 * PI));
    CHECK(near(volume(r.I), 2 * PI) && near(volume(r.U), 64 + PI));
  }
  {  // cylinder entirely inside: cavity
    CylinderSolid B = zcyl(q(0), q(0), q(1), q(-1), q(1));
    Three r = all3(A, B); identities(A, B, r);
    show("cavity: A - B", r.D);
    MTopo td = analyze(r.D);
    CHECK(td.S == 2 && td.genus == 0 && td.F == 9 && near(volume(r.D), 64 - 2 * PI));
    CHECK(analyze(r.U).F == 6 && near(volume(r.U), 64) && analyze(r.I).F == 3);
  }
  {  // cylinder entirely outside
    CylinderSolid B = zcyl(q(10), q(0), q(1), q(-1), q(1));
    Three r = all3(A, B); identities(A, B, r);
    CHECK(r.I.faces.empty() && analyze(r.D).F == 6 && analyze(r.U).S == 2 && analyze(r.U).F == 9);
  }
  {  // box entirely inside the cylinder
    CylinderSolid B = zcyl(q(0), q(0), q(100), q(-5), q(5));
    Three r = all3(A, B); identities(A, B, r);
    CHECK(r.D.faces.empty() && analyze(r.I).F == 6 && near(volume(r.I), 64) && analyze(r.U).F == 3);
  }
  {  // axis on a side face: the face plane contains the axis (two rulings), half-cylinder notch
    CylinderSolid B = zcyl(q(2), q(0), q(1), q(-3), q(3));
    Three r = all3(A, B); identities(A, B, r);
    show("side notch: A - B", r.D);
    MTopo td = analyze(r.D);
    CHECK(td.genus == 0 && td.S == 1 && near(volume(r.D), 64 - 2 * PI) && near(volume(r.I), 2 * PI));
  }
  {  // notch that also ends inside the box (rulings + caps + chords)
    CylinderSolid B = zcyl(q(2), q(1, 3), q(1), q(-1), q(3));
    Three r = all3(A, B); identities(A, B, r);
    show("side notch with a floor: A - B", r.D);
    CHECK(analyze(r.D).genus == 0 && near(volume(r.I), 1.5 * PI));
  }
  {  // cylinder over a vertical edge of the box: quarter cylinder
    CylinderSolid B = zcyl(q(2), q(2), q(1), q(-3), q(3));
    Three r = all3(A, B); identities(A, B, r);
    CHECK(near(volume(r.I), PI) && analyze(r.D).genus == 0);
  }
  {  // slanted axis through the box: ellipses on all pierced faces
    CylinderSolid B{Cylinder{V3(q(0), q(0), q(0)), V3(q(1), q(2), q(3)), q(1, 4)}, q(-3), q(3)};
    Three r = all3(A, B); identities(A, B, r);
    show("slanted through hole: A - B", r.D);
    CHECK(analyze(r.D).genus == 1 && analyze(r.I).genus == 0);
  }
  {  // a cylinder much wider than the box cuts all four vertical edges
    CylinderSolid B = zcyl(q(0), q(0), q(6), q(-1), q(1));
    Three r = all3(A, B); identities(A, B, r);
    show("wide cylinder: A n B", r.I); show("wide cylinder: A u B", r.U);
    CHECK(analyze(r.I).genus == 0 && analyze(r.U).genus == 0);
  }
  {  // solid with a hole and a cavity-making cut
    std::vector<std::pair<Q, Q>> outer = {{q(-3), q(-3)}, {q(3), q(-3)}, {q(3), q(3)}, {q(-3), q(3)}};
    std::vector<std::pair<Q, Q>> hole = {{q(-1, 2), q(-1, 2)}, {q(-1, 2), q(1, 2)}, {q(1, 2), q(1, 2)}, {q(1, 2), q(-1, 2)}};
    Solid P = makePrism({outer, hole}, q(-1), q(1));
    CylinderSolid B = zcyl(q(0), q(0), q(4), q(-2), q(2));  // ring-shaped intersection
    Three r = all3(P, B); identities(P, B, r);
    show("holed prism n wide cylinder", r.I);
    CHECK(analyze(r.I).genus == 1 && near(volume(r.I), 2 * (4 * PI - 1)));
    CylinderSolid B2 = zcyl(q(1, 2), q(0), q(1, 16), q(-2), q(2));  // straddles the wall of the hole
    Three r2 = all3(P, B2); identities(P, B2, r2);
    show("holed prism - thin cylinder", r2.D);
    CHECK(analyze(r2.D).genus == 1);
  }
}

static void testDegenerate() {
  std::printf("[degenerate contacts: flush, tangent, edges and vertices on the cylinder]\n");
  Solid A = box(-2, -2, -2, 2, 2, 2);
  Q eps(BigInt(1), BigInt(1000000000000000LL) * BigInt(1000000000000000LL));
  auto xcyl = [](Q cy, Q cz, Q r2, Q h0, Q h1) { return CylinderSolid{Cylinder{V3(q(0), cy, cz), V3(q(1), q(0), q(0)), r2}, h0, h1}; };
  {  // bottom cap flush with the bottom face
    CylinderSolid B = zcyl(q(0), q(0), q(1), q(-2), q(3));
    Three r = all3(A, B); identities(A, B, r);
    show("cap flush with a face: A - B", r.D); show("cap flush with a face: A u B", r.U);
    CHECK(analyze(r.D).genus == 1 && analyze(r.D).F == 7 && near(volume(r.D), 64 - 4 * PI));
    CHECK(analyze(r.I).F == 3 && analyze(r.I).V == 0 && near(volume(r.I), 4 * PI));
    CHECK(analyze(r.U).genus == 0 && analyze(r.U).F == 8 && near(volume(r.U), 64 + PI));
  }
  {  // both caps flush: the union is exactly the box again, with no trace of the cylinder
    CylinderSolid B = zcyl(q(0), q(0), q(1), q(-2), q(2));
    Three r = all3(A, B); identities(A, B, r);
    show("both caps flush: A u B", r.U);
    MTopo tu = analyze(r.U);
    CHECK(tu.F == 6 && tu.V == 8 && tu.E == 12 && tu.closedCurves == 0 && near(volume(r.U), 64));
    CHECK(analyze(r.D).genus == 1 && analyze(r.D).F == 7 && analyze(r.I).F == 3);
  }
  {  // pocket whose mouth is flush with the bottom face
    CylinderSolid B = zcyl(q(0), q(0), q(1), q(-2), q(0));
    Three r = all3(A, B); identities(A, B, r);
    CHECK(analyze(r.D).genus == 0 && analyze(r.D).F == 8 && near(volume(r.D), 64 - 2 * PI) && analyze(r.U).F == 6);
  }
  {  // cylinder standing on the top face from outside: only the cap touches
    CylinderSolid B = zcyl(q(0), q(0), q(1), q(2), q(4));
    Three r = all3(A, B); identities(A, B, r);
    show("standing on a face: A u B", r.U);
    CHECK(r.I.faces.empty() && analyze(r.D).F == 6 && analyze(r.U).S == 1 && analyze(r.U).F == 8 && near(volume(r.U), 64 + 2 * PI));
  }
  {  // hole tangent to the face x = 2 from inside
    CylinderSolid B = zcyl(q(1), q(0), q(1), q(-3), q(3));
    Three r = all3(A, B); identities(A, B, r);
    show("hole tangent to a face: A - B", r.D);
    CHECK(analyze(r.D).genus == 1 && analyze(r.D).F == 7 && near(volume(r.D), 64 - 4 * PI));
  }
  {  // cylinder tangent to a face from outside
    for (CylinderSolid B : {zcyl(q(3), q(0), q(1), q(-1), q(1)), xcyl(q(0), q(3), q(1), q(-3), q(3))}) {
      Three r = all3(A, B); identities(A, B, r);
      CHECK(r.I.faces.empty() && analyze(r.D).F == 6 && analyze(r.U).S == 2 && analyze(r.U).F == 9);
    }
  }
  {  // the four vertical edges of the box lie exactly on the cylinder
    CylinderSolid B = zcyl(q(0), q(0), q(8), q(-3), q(3));
    Three r = all3(A, B); identities(A, B, r);
    CHECK(r.D.faces.empty() && analyze(r.I).F == 6 && near(volume(r.I), 64) && analyze(r.U).F == 3 && near(volume(r.U), 48 * PI));
  }
  {  // the same with flush caps: box inscribed in the cylinder
    CylinderSolid B = zcyl(q(0), q(0), q(8), q(-2), q(2));
    Three r = all3(A, B); identities(A, B, r);
    show("box inscribed, caps flush: A u B", r.U);
    CHECK(r.D.faces.empty() && analyze(r.I).F == 6 && near(volume(r.U), 32 * PI));
  }
  {  // cylinder surface through box edges and vertices in various ways
    for (CylinderSolid B : {zcyl(q(2), q(2), q(16), q(-3), q(3)), zcyl(q(3), q(3), q(2), q(-3), q(3)), zcyl(q(3), q(2), q(1), q(-3), q(3)),
                            zcyl(q(1), q(1), q(2), q(-3), q(3)), zcyl(q(1), q(1), q(2), q(-2), q(2)), zcyl(q(4), q(2), q(4), q(-2), q(1)),
                            zcyl(q(0), q(0), q(4), q(-2), q(2)), zcyl(q(0), q(0), q(4), q(-3), q(0)), xcyl(q(0), q(2), q(1), q(-2), q(2)),
                            xcyl(q(2), q(2), q(4), q(-2), q(3)), xcyl(q(0), q(0), q(4), q(0), q(2))}) {
      Three r = all3(A, B); identities(A, B, r);
    }
    Three r = all3(A, zcyl(q(3), q(3), q(2), q(-3), q(3)));  // touches the box only along one vertical edge
    CHECK(r.I.faces.empty() && analyze(r.D).F == 6);
    Three r4 = all3(A, zcyl(q(0), q(0), q(4), q(-2), q(2)));  // inscribed: tangent to all four side faces, caps flush
    show("inscribed cylinder: A - B", r4.D);
    CHECK(near(volume(r4.I), 16 * PI) && analyze(r4.U).F == 6 && near(volume(r4.D), 64 - 16 * PI));
  }
  // one part in 10^30 away from a contact the topology differs, and is found correctly
  MixedSolid a = boolean(A, zcyl(q(1) - eps, q(0), q(1), q(-3), q(3)), Op::Difference);
  MixedSolid b = boolean(A, zcyl(q(1) + eps, q(0), q(1), q(-3), q(3)), Op::Difference);
  CHECK(analyze(a).genus == 1 && analyze(a).F == 7);
  CHECK(analyze(b).genus == 0 && analyze(b).F == 8);  // breaks through x = 2 as a slit
  MixedSolid c = boolean(A, zcyl(q(0), q(0), q(1), q(-2) + eps, q(3)), Op::Difference);
  MixedSolid d = boolean(A, zcyl(q(0), q(0), q(1), q(-2) - eps, q(3)), Op::Difference);
  CHECK(analyze(c).genus == 0 && analyze(d).genus == 1);  // a 1e-30 thick floor vs a through hole
}

static void testFlushRandom() {
  std::printf("[random flush / tangent configurations in rotated frames, checked against the polygonal kernel]\n");
  std::mt19937 rng(77);
  std::uniform_int_distribution<int> num(-7, 7), den(1, 8), pc(-2, 3), ph(0, 6), pr(0, 4), ax(0, 2);
  const int r2s[5] = {1, 2, 4, 5, 8}; int done = 0;
  auto t0 = std::chrono::steady_clock::now();
  for (int it = 0; it < FLUSH_N; ++it) {
    Mat M = rotation(0, q(num(rng), den(rng))) * rotation(1, q(num(rng), den(rng))) * rotation(2, q(num(rng), den(rng)));
    Mat perm = identity(); int sh = ax(rng);
    for (int x = 0; x < 3; ++x) for (int y = 0; y < 3; ++y) perm[x][y] = Q(((x + sh) % 3) == y ? 1 : 0);
    Mat T = M * perm;
    Solid A0;
    if (it % 2) {
      std::vector<std::pair<Q, Q>> L = {{q(-2), q(-2)}, {q(2), q(-2)}, {q(2), q(0)}, {q(0), q(0)}, {q(0), q(2)}, {q(-2), q(2)}};
      A0 = makePrism({L}, q(-2), q(2));
    } else A0 = box(-2, -2, -2, 2, 2, 2);
    Solid A = transformed(A0, M);
    Q cx = q(pc(rng)), cy = q(pc(rng)), r2 = q(r2s[pr(rng)]); int a0 = ph(rng) - 3, a1 = ph(rng) - 3;
    if (a0 == a1) a1 = a0 + 1;
    Q h0 = q(std::min(a0, a1)), h1 = q(std::max(a0, a1));
    V3 c0(cx, cy, q(0)), c, a;
    for (int k = 0; k < 3; ++k) { c[k] = T[k][0] * c0[0] + T[k][1] * c0[1]; a[k] = T[k][2]; }
    CylinderSolid B{Cylinder{c, a, r2}, h0, h1};
    Three r = all3(A, B); ++done; identities(A, B, r);
    const int N = 48; double rad = std::sqrt(r2.toDouble());
    Mat TT = T * translation(cx, cy, q(0));
    Solid Pin = transformed(makeNgonPrism(N, rad, h0, h1, 0.123), TT), Pout = transformed(makeNgonPrism(N, rad / std::cos(PI / N), h0, h1, 0.123), TT);
    double lo = volume(boolean(A, Pin, Op::Intersection)).toDouble(), hi = volume(boolean(A, Pout, Op::Intersection)).toDouble(), vi = volume(r.I);
    CHECK(vi >= lo - 1e-9 && vi <= hi + 1e-9);
  }
  double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
  std::printf("  %d configurations on a coarse integer grid (most of them degenerate) verified  (%.0f ms)\n", done, ms);
}

static void testRandom() {
  std::printf("[random rotated solids and cylinders, checked against the exact polygonal kernel]\n");
  std::mt19937 rng(2026);
  std::uniform_int_distribution<int> num(-7, 7), den(1, 8), co(-8, 8), rr(1, 40), hh(1, 12);
  int done = 0, refusedN = 0, topoMismatch = 0; double worstGap = 0;
  auto t0 = std::chrono::steady_clock::now();
  for (int it = 0; it < RANDOM_N; ++it) {
    Mat MA = rotation(0, q(num(rng), den(rng))) * rotation(1, q(num(rng), den(rng))) * rotation(2, q(num(rng), den(rng)));
    Mat MB = rotation(0, q(num(rng), den(rng))) * rotation(1, q(num(rng), den(rng)));
    Solid A;
    if (it % 3 == 0) {
      std::vector<std::pair<Q, Q>> outer = {{q(-3), q(-2)}, {q(1), q(-3)}, {q(3), q(0)}, {q(1), q(1)}, {q(2), q(3)}, {q(-2), q(2)}};
      std::vector<std::pair<Q, Q>> hole = {{q(-1), q(-1)}, {q(-1), q(1)}, {q(0), q(1)}, {q(0), q(-1)}};
      A = transformed(makePrism({outer, hole}, q(-1), q(1)), MA);
    } else A = transformed(box(-2, -1, -2, 1, 2, 2), MA);
    Q cx = q(co(rng), 4), cy = q(co(rng), 4), r2 = q(rr(rng), 8), h0 = q(-hh(rng), 4), h1 = q(hh(rng), 4);
    V3 c0(cx, cy, q(0)), c, a;
    for (int k = 0; k < 3; ++k) { c[k] = MB[k][0] * c0[0] + MB[k][1] * c0[1]; a[k] = MB[k][2]; }
    CylinderSolid B{Cylinder{c, a, r2}, h0, h1};
    Three r;
    try { r = all3(A, B); } catch (const BoolError& e) { if (e.stage == "degenerate") { ++refusedN; continue; } throw; }
    ++done; identities(A, B, r);
    // exact reference: inscribed and circumscribed 96-gon prisms through the planar kernel
    const int N = 96; double rad = std::sqrt(r2.toDouble());
    Mat T = MB * translation(cx, cy, q(0));
    Solid Pin = transformed(makeNgonPrism(N, rad, h0, h1, 0.123), T), Pout = transformed(makeNgonPrism(N, rad / std::cos(PI / N), h0, h1, 0.123), T);
    Solid Iin = boolean(A, Pin, Op::Intersection), Iout = boolean(A, Pout, Op::Intersection);
    double lo = volume(Iin).toDouble(), hi = volume(Iout).toDouble(), vi = volume(r.I);
    CHECK(vi >= lo - 1e-9 && vi <= hi + 1e-9);
    worstGap = std::max(worstGap, hi - lo);
    // topology of the difference should agree with the polygonal approximation
    Topo tp = analyze(boolean(A, Pin, Op::Difference)); MTopo tm = analyze(r.D);
    if (!(tp.manifold && tp.genus == tm.genus && tp.S == tm.S)) ++topoMismatch;
  }
  double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
  std::printf("  %d configurations verified, %d refused as degenerate, %d topology mismatches vs polygonal reference, widest volume bracket %.4f  (%.0f ms)\n",
              done, refusedN, topoMismatch, worstGap, ms);
  CHECK(topoMismatch == 0);
}

// ---- results as operands: chained Booleans on solids with cylindrical faces
static bool sameTopo(const MixedSolid& x, const MixedSolid& y) {
  MTopo a = analyze(x), b = analyze(y);
  return a.V == b.V && a.E == b.E && a.F == b.F && a.R == b.R && a.S == b.S && a.closedCurves == b.closedCurves && a.genus == b.genus;
}
static void testReentryKnown() {
  std::printf("[results as operands: known chains]\n");
  Solid A = box(-2, -2, -2, 2, 2, 2);
  CylinderSolid B = zcyl(q(0), q(0), q(1), q(-3), q(3));
  MixedSolid D = boolean(A, B, Op::Difference), I = boolean(A, B, Op::Intersection), U = boolean(A, B, Op::Union);
  {  // putting the plug back restores the box exactly, with no trace of the cylinder
    MixedSolid R = boolean(D, I, Op::Union);
    show("(A - B) u (A n B)", R);
    MTopo t = analyze(R);
    CHECK(t.F == 6 && t.V == 8 && t.E == 12 && t.closedCurves == 0 && t.genus == 0 && near(volume(R), 64));
  }
  CHECK(boolean(D, B, Op::Intersection).faces.empty());          // (A - B) n B = empty
  CHECK(boolean(D, I, Op::Intersection).faces.empty());
  CHECK(sameTopo(boolean(D, B, Op::Difference), D));              // subtracting again changes nothing
  CHECK(sameTopo(boolean(U, B, Op::Difference), D) && near(volume(boolean(U, B, Op::Difference)), 64 - 4 * PI));
  CHECK(sameTopo(boolean(I, B, Op::Intersection), I) && sameTopo(boolean(I, A, Op::Intersection), I));
  CHECK(sameTopo(boolean(U, A, Op::Intersection), boolean(D, I, Op::Union)));
  {  // cut the holed block with a planar solid: the hole becomes a half-open channel
    MixedSolid R = boolean(D, box(0, -3, -3, 3, 3, 3), Op::Intersection);
    show("(A - B) n half space", R);
    CHECK(analyze(R).genus == 0 && near(volume(R), 32 - 2 * PI));
  }
  {  // fill the lower half of the hole again: a blind pocket remains
    MixedSolid R = boolean(D, zcyl(q(0), q(0), q(1), q(-2), q(0)), Op::Union);
    show("(A - B) u lower plug", R);
    MTopo t = analyze(R);
    CHECK(t.genus == 0 && t.F == 8 && near(volume(R), 64 - 2 * PI));
    CHECK(sameTopo(R, boolean(A, zcyl(q(0), q(0), q(1), q(0), q(3)), Op::Difference)));
  }
  {  // a plug that sticks out below and stops inside
    MixedSolid R = boolean(D, zcyl(q(0), q(0), q(1), q(-4), q(1)), Op::Union);
    show("(A - B) u long long plug", R);
    CHECK(analyze(R).genus == 0 && near(volume(R), 64 - 4 * PI + 3 * PI + 2 * PI));
  }
  {  // cylinders against cylinders on the same axis
    MixedSolid S1 = boolean(zcyl(q(0), q(0), q(1), q(0), q(1)), zcyl(q(0), q(0), q(1), q(1), q(2)), Op::Union);  // stacked: one cylinder, no seam
    MTopo t = analyze(S1);
    CHECK(t.F == 3 && t.closedCurves == 2 && near(volume(S1), 2 * PI));
    MixedSolid S2 = boolean(zcyl(q(0), q(0), q(1), q(0), q(2)), zcyl(q(0), q(0), q(1), q(1), q(3)), Op::Intersection);
    CHECK(analyze(S2).F == 3 && near(volume(S2), PI));
    MixedSolid S3 = boolean(zcyl(q(0), q(0), q(1), q(0), q(3)), zcyl(q(0), q(0), q(1), q(1), q(2)), Op::Difference);  // two separate discs of cylinder
    CHECK(analyze(S3).S == 2 && analyze(S3).F == 6 && near(volume(S3), 2 * PI));
    MixedSolid S4 = boolean(S3, zcyl(q(0), q(0), q(1), q(1), q(2)), Op::Union);
    CHECK(analyze(S4).F == 3 && near(volume(S4), 3 * PI));
  }
  {  // a slot milled into a cylinder, then drilled through the box it sits in
    MixedSolid rod = toMixed(zcyl(q(0), q(0), q(1), q(-3), q(3)));
    MixedSolid slotted = boolean(rod, box(-3, -1, -1, 3, 3, 1), Op::Difference);
    show("rod - slot", slotted);
    MixedSolid R = boolean(A, slotted, Op::Difference);
    show("A - (rod - slot)", R);
    CHECK(near(volume(boolean(A, slotted, Op::Difference)) + volume(boolean(A, slotted, Op::Intersection)), 64));
  }
}

static void testReentryRandom() {
  std::printf("[results as operands: random chains, checked by exact identities and the polygonal kernel]\n");
  std::mt19937 rng(4242);
  std::uniform_int_distribution<int> num(-7, 7), den(1, 8), co(-8, 8), rr(1, 40), hh(1, 12), pc(-2, 3), ph(0, 6), pr(0, 4);
  const int r2s[5] = {1, 2, 4, 5, 8}; int done = 0; double worst = 0;
  auto t0 = std::chrono::steady_clock::now();
  for (int it = 0; it < CHAIN_N; ++it) {
    bool grid = it % 2 == 1;  // every other configuration sits on a coarse integer grid (flush / tangent contacts everywhere)
    Mat M = rotation(0, q(num(rng), den(rng))) * rotation(1, q(num(rng), den(rng))) * rotation(2, q(num(rng), den(rng)));
    Mat MA = grid ? M : rotation(0, q(num(rng), den(rng))) * rotation(2, q(num(rng), den(rng)));
    Mat MC = grid ? M : rotation(1, q(num(rng), den(rng))) * rotation(2, q(num(rng), den(rng)));
    Solid A = transformed(box(-2, -2, -2, 2, 2, 2), MA);
    // (The two ends of the box used to be drawn inside one call: the order is the compiler's choice - g++ draws the right
    // one first, clang the left one - and nothing kept the box from having no width: clang's stream hit "degenerate face".
    // Drawn in g++'s order here, and a box without width takes the same draw for both ends.)
    int cx1 = 0, cx0 = 0; if (grid) { cx1 = pc(rng); cx0 = pc(rng); if (cx0 - 3 >= cx1 + 1) cx0 = cx1; }
    Solid C = transformed(grid ? box(cx0 - 3, -3, -1, cx1 + 1, 1, 3) : box(-1, -3, -1, 3, 1, 2), MC);
    Q cx, cy, r2, h0, h1;
    if (grid) { cx = q(pc(rng)); cy = q(pc(rng)); r2 = q(r2s[pr(rng)]); int a0 = ph(rng) - 3, a1 = ph(rng) - 3; if (a0 == a1) a1 = a0 + 1; h0 = q(std::min(a0, a1)); h1 = q(std::max(a0, a1)); }
    else { cx = q(co(rng), 4); cy = q(co(rng), 4); r2 = q(rr(rng), 8); h0 = q(-hh(rng), 4); h1 = q(hh(rng), 4); }
    V3 c0(cx, cy, q(0)), c, a;
    for (int k = 0; k < 3; ++k) { c[k] = M[k][0] * c0[0] + M[k][1] * c0[1]; a[k] = M[k][2]; }
    CylinderSolid B{Cylinder{c, a, r2}, h0, h1};
    MixedSolid D = boolean(A, B, Op::Difference), I = boolean(A, B, Op::Intersection), U = boolean(A, B, Op::Union);
    ++done;
    // exact identities with results as operands
    MixedSolid back = boolean(D, I, Op::Union), plain = toMixed(A, B.cyl);
    MTopo tb = analyze(back), ta = analyze(boolean(plain, plain, Op::Union));
    CHECK(tb.V == ta.V && tb.E == ta.E && tb.F == ta.F && tb.closedCurves == 0 && near(volume(back), volume(A).toDouble()));
    CHECK(boolean(D, B, Op::Intersection).faces.empty());
    CHECK(boolean(D, I, Op::Intersection).faces.empty());
    CHECK(sameTopo(boolean(U, B, Op::Difference), D));
    CHECK(sameTopo(boolean(U, A, Op::Intersection), back));
    CHECK(sameTopo(boolean(I, B, Op::Intersection), I));
    // cut the results with a third, planar solid; volumes obey inclusion-exclusion and are bracketed by polygonal references
    MixedSolid E1 = boolean(D, C, Op::Intersection), E1d = boolean(D, C, Op::Difference), E2 = boolean(I, C, Op::Difference), E2i = boolean(I, C, Op::Intersection),
               E3 = boolean(U, C, Op::Intersection);
    CHECK(analyze(E1).closed && analyze(E2).closed && analyze(E3).closed);
    for (const MixedSolid* s : {&E1, &E2, &E3}) { double v = volume(*s); CHECK(std::fabs(meshVolume(tessellate(*s, 256)) - v) <= 2e-3 * std::max(1.0, std::fabs(v))); }
    CHECK(near(volume(E1) + volume(E1d), volume(D)) && near(volume(E2) + volume(E2i), volume(I)));
    CHECK(near(volume(E1) + volume(E2i), volume(boolean(A, C, Op::Intersection)).toDouble()));  // (A-B)nC and (AnB)nC tile AnC
    const int N = 48; double rad = std::sqrt(r2.toDouble());
    Mat TT = M * translation(cx, cy, q(0));
    Solid Pin = transformed(makeNgonPrism(N, rad, h0, h1, 0.123), TT), Pout = transformed(makeNgonPrism(N, rad / std::cos(PI / N), h0, h1, 0.123), TT);
    auto vq = [](const Solid& s) { return volume(s).toDouble(); };
    double e1lo = vq(boolean(boolean(A, Pout, Op::Difference), C, Op::Intersection)), e1hi = vq(boolean(boolean(A, Pin, Op::Difference), C, Op::Intersection));
    double e2lo = vq(boolean(boolean(A, Pin, Op::Intersection), C, Op::Difference)), e2hi = vq(boolean(boolean(A, Pout, Op::Intersection), C, Op::Difference));
    double e3lo = vq(boolean(boolean(A, Pin, Op::Union), C, Op::Intersection)), e3hi = vq(boolean(boolean(A, Pout, Op::Union), C, Op::Intersection));
    CHECK(volume(E1) >= e1lo - 1e-9 && volume(E1) <= e1hi + 1e-9);
    CHECK(volume(E2) >= e2lo - 1e-9 && volume(E2) <= e2hi + 1e-9);
    CHECK(volume(E3) >= e3lo - 1e-9 && volume(E3) <= e3hi + 1e-9);
    worst = std::max({worst, e1hi - e1lo, e2hi - e2lo, e3hi - e3lo});
    // order of operations: (A - B) - C equals (A - C) - B
    MixedSolid X = E1d, Y = boolean(boolean(A, C, Op::Difference), B, Op::Difference);
    CHECK(near(volume(X), volume(Y)) && sameTopo(X, Y));
  }
  double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
  std::printf("  %d configurations (half of them flush / tangent), widest volume bracket %.4f  (%.0f ms)\n", done, worst, ms);
}

// ---- several cylinders with parallel axes (M4, first step)
static double lensArea(double r1, double r2, double d) {  // area common to two discs whose boundary circles cross
  double a1 = r1 * r1 * std::acos((d * d + r1 * r1 - r2 * r2) / (2 * d * r1)), a2 = r2 * r2 * std::acos((d * d + r2 * r2 - r1 * r1) / (2 * d * r2));
  return a1 + a2 - 0.5 * std::sqrt((-d + r1 + r2) * (d + r1 - r2) * (d - r1 + r2) * (d + r1 + r2));
}
static size_t cylFaces(const MixedSolid& m) { size_t n = 0; for (auto& f : m.faces) n += !f.planar; return n; }
// the display mesh encloses the same volume, and has no gaps (also at a coarse resolution, where gaps would show most)
static bool meshOk(const MixedSolid& s, double tol = 2e-3) {
  double v = volume(s);
  return std::fabs(meshVolume(tessellate(s, 256)) - v) <= tol * std::max(1.0, std::fabs(v)) && meshGaps(tessellate(s, 24)) == 0;
}
static MixedSolid drill(const MixedSolid& a, const CylinderSolid& b) { return boolean(a, b, Op::Difference); }

static void testMultiKnown() {
  std::printf("[several parallel cylinders: known configurations]\n");
  Solid A = box(-4, -2, -2, 4, 2, 2); MixedSolid MA = toMixed(A);
  {  // the radical plane contains the common rulings of two cylinders
    Cylinder x{V3(q(0), q(0), q(0)), V3(q(1), q(2), q(3)), q(4)}, y{V3(q(2), q(-1), q(1)), V3(q(1), q(2), q(3)), q(3)};
    Plane rp = radicalPlane(x, y); Conic kx = planeCylinder(rp, x), ky = planeCylinder(rp, y);
    CHECK(dot(rp.n, x.a).sign() == 0 && kx.type == ConicType::TwoLines && ky.type == ConicType::TwoLines);
    auto rx = lineCylinder(x, kx.base, kx.offsetDir), ry = lineCylinder(y, kx.base, kx.offsetDir);  // a line of that plane across the axis
    CHECK(rx.size() == 2 && ry.size() == 2 && AlgReal::cmp(rx[0], ry[0]) == 0 && AlgReal::cmp(rx[1], ry[1]) == 0);
    Cylinder y2{y.c, y.a * q(-2), y.r2};
    CHECK(sameCylinder(y, y2) && !sameCylinder(x, y));  // the radius does not depend on the length of the axis vector
  }
  {  // two separate through holes
    MixedSolid D = drill(drill(MA, zcyl(q(-2), q(0), q(1), q(-3), q(3))), zcyl(q(2), q(0), q(1), q(-3), q(3)));
    show("two holes", D); MTopo t = analyze(D);
    CHECK(t.manifold && t.genus == 2 && t.F == 8 && cylFaces(D) == 2 && D.cyls.size() == 2 && near(volume(D), 128 - 8 * PI) && meshOk(D));
  }
  {  // overlapping holes: the two cylinders meet in two rulings with irrational coordinates
    CylinderSolid b1 = zcyl(q(0), q(0), q(1), q(-3), q(3)), b2 = zcyl(q(1), q(0), q(1), q(-3), q(3));
    MixedSolid D = drill(drill(MA, b1), b2);
    show("overlapping holes", D); MTopo t = analyze(D);
    CHECK(t.manifold && t.genus == 1 && t.V == 12 && t.E == 18 && t.F == 8 && cylFaces(D) == 2 && near(volume(D), 128 - 4 * (2 * PI - lensArea(1, 1, 1))) && meshOk(D));
    CHECK(sameTopo(D, drill(drill(MA, b2), b1)) && sameTopo(D, boolean(MA, boolean(b1, b2, Op::Union), Op::Difference)));
    CHECK(boolean(D, b1, Op::Intersection).faces.empty() && boolean(D, b2, Op::Intersection).faces.empty());
    MixedSolid back = boolean(boolean(D, boolean(A, b1, Op::Intersection), Op::Union), boolean(A, b2, Op::Intersection), Op::Union);  // put both plugs back
    MTopo tb = analyze(back);
    CHECK(tb.V == 8 && tb.E == 12 && tb.F == 6 && tb.closedCurves == 0 && back.cyls.empty() && near(volume(back), 128));
  }
  {  // counterbore: coaxial cylinders of different radii never meet
    MixedSolid D = drill(drill(MA, zcyl(q(0), q(0), q(1), q(-3), q(3))), zcyl(q(0), q(0), q(4), q(0), q(3)));
    show("counterbore", D); MTopo t = analyze(D);
    CHECK(t.manifold && t.genus == 1 && cylFaces(D) == 2 && t.F == 10 && near(volume(D), 128 - 4 * PI - 6 * PI) && meshOk(D));
  }
  {  // a small blind hole that breaks into a larger through hole
    MixedSolid D = drill(drill(MA, zcyl(q(0), q(0), q(2), q(-3), q(3))), zcyl(q(2), q(0), q(1), q(-1), q(3)));
    show("blind hole into a hole", D); MTopo t = analyze(D);
    CHECK(t.manifold && t.genus == 1 && cylFaces(D) == 2 && near(volume(D), 128 - 8 * PI - 3 * (PI - lensArea(std::sqrt(2.0), 1, 2))) && meshOk(D));
  }
  {  // two finite cylinders at different heights: all three operations
    CylinderSolid c1 = zcyl(q(0), q(0), q(1), q(0), q(2)), c2 = zcyl(q(1), q(0), q(1), q(1), q(3)); double l = lensArea(1, 1, 1);
    MixedSolid U = boolean(c1, c2, Op::Union), I = boolean(c1, c2, Op::Intersection), D = boolean(c1, c2, Op::Difference);
    show("cylinder + cylinder", U); show("cylinder & cylinder", I); show("cylinder - cylinder", D);
    CHECK(near(volume(U), 4 * PI - l) && near(volume(I), l) && near(volume(D), 2 * PI - l) && meshOk(U) && meshOk(I) && meshOk(D));
    MTopo ti = analyze(I);
    CHECK(ti.manifold && ti.genus == 0 && ti.V == 4 && ti.E == 6 && ti.F == 4 && cylFaces(I) == 2);  // a lens-shaped prism
    CHECK(sameTopo(boolean(D, I, Op::Union), toMixed(c1)) && boolean(D, c2, Op::Intersection).faces.empty());
  }
  {  // a slanted common axis, axis vectors of different length and sense, order independence, inclusion-exclusion
    V3 a(q(1), q(2), q(3)); Solid B8 = box(-4, -4, -4, 4, 4, 4);
    CylinderSolid c1{Cylinder{V3(q(0), q(0), q(0)), a, q(1)}, q(-3), q(3)}, c2{Cylinder{V3(q(1), q(0), q(0)), a * q(-2), q(1, 2)}, q(-3), q(3)};
    MixedSolid X = drill(drill(toMixed(B8), c1), c2), Y = drill(drill(toMixed(B8), c2), c1);
    show("slanted pair of holes", X);
    CHECK(sameTopo(X, Y) && near(volume(X), volume(Y)) && analyze(X).manifold && meshOk(X));
    MixedSolid I1 = boolean(B8, c1, Op::Intersection), I2 = boolean(B8, c2, Op::Intersection), I12 = boolean(I1, I2, Op::Intersection), U12 = boolean(I1, I2, Op::Union);
    CHECK(near(volume(U12), volume(I1) + volume(I2) - volume(I12)) && near(volume(X) + volume(U12), 512));
    CHECK(sameTopo(boolean(B8, U12, Op::Difference), X));
  }
  {  // cylinders that are not parallel and touch from outside in one point
    CylinderSolid c1 = zcyl(q(0), q(0), q(1), q(-3), q(3)), c2{Cylinder{V3(q(0), q(2), q(0)), V3(q(1), q(0), q(0)), q(1)}, q(-5), q(5)};
    MixedSolid T1 = drill(drill(MA, c1), c2), T2 = drill(drill(MA, c2), c1);  // (they touch in one point: no curve, no edge)
    CHECK(analyze(T1).closed && T1.quartics.empty() && sameTopo(T1, T2) && meshOk(T1));
  }
}

static void testMultiDegenerate() {
  std::printf("[several parallel cylinders: degenerate contacts]\n");
  Solid A = box(-4, -2, -2, 4, 2, 2); MixedSolid MA = toMixed(A);
  auto hole = [](long long x, long long y, long long r2) { return zcyl(q(x), q(y), q(r2), q(-3), q(3)); };
  {  // holes that touch each other along a line
    MixedSolid D = drill(drill(MA, hole(-1, 0, 1)), hole(1, 0, 1));
    show("holes touching from outside", D);
    CHECK(analyze(D).closed && cylFaces(D) == 2 && near(volume(D), 128 - 8 * PI) && meshOk(D));
    CHECK(sameTopo(D, drill(drill(MA, hole(1, 0, 1)), hole(-1, 0, 1))));
  }
  {  // a small cylinder touching a larger one from inside
    MixedSolid D1 = drill(MA, hole(0, 0, 4)), D = drill(D1, hole(1, 0, 1));
    show("hole inside a hole, touching", D);
    CHECK(sameTopo(D, D1) && near(volume(D), 128 - 16 * PI) && D.cyls.size() == 1);
    MixedSolid U = boolean(D1, zcyl(q(1), q(0), q(1), q(-1), q(1)), Op::Union);  // a pin standing in the hole, touching its wall along a line
    show("pin touching the wall of a hole", U);
    CHECK(analyze(U).closed && near(volume(U), 128 - 16 * PI + 2 * PI) && meshOk(U));
    CHECK(sameTopo(boolean(U, zcyl(q(1), q(0), q(1), q(-1), q(1)), Op::Difference), D1));
  }
  {  // three cylinders through one common line
    MixedSolid D = drill(drill(drill(MA, hole(1, 0, 1)), hole(0, 1, 1)), hole(-1, 0, 1));
    show("three holes through one line", D);
    CHECK(analyze(D).closed && cylFaces(D) == 3 && near(volume(D), 128 - 4 * (3 * PI - 2 * lensArea(1, 1, std::sqrt(2.0)))) && meshOk(D));
    CHECK(sameTopo(D, drill(drill(drill(MA, hole(-1, 0, 1)), hole(1, 0, 1)), hole(0, 1, 1))));
  }
  {  // a face of the solid lies in the radical plane of the two holes, and another face passes through one common ruling only
    {
      MixedSolid M2 = toMixed(makeBox(q(-4), q(-2), q(-2), q(1, 2), q(2), q(2))); CylinderSolid b1 = hole(0, 0, 1), b2 = hole(1, 0, 1);
      MixedSolid D = drill(drill(M2, b1), b2), E = drill(drill(M2, b2), b1);
      show("box face in the radical plane", D);
      CHECK(analyze(D).closed && sameTopo(D, E) && near(volume(D), 72 - 4 * (PI - lensArea(1, 1, 1) / 2)) && near(volume(E), volume(D)) && meshOk(D));
    }
    {  // circles of radius 5 around (0,0) and (6,0) cross at the rational points (3, +-4); the face y = 4 contains one of the two common rulings
      Solid A2 = box(-8, -6, -2, 14, 4, 2); MixedSolid M2 = toMixed(A2); CylinderSolid b1 = hole(0, 0, 25), b2 = hole(6, 0, 25);
      MixedSolid D = drill(drill(M2, b1), b2), E = drill(drill(M2, b2), b1), I = boolean(M2, boolean(b1, b2, Op::Union), Op::Intersection);
      show("face through one common ruling", D);
      CHECK(analyze(D).closed && sameTopo(D, E) && near(volume(D), volume(E)) && near(volume(D) + volume(I), 880) && meshOk(D) && meshOk(I));
    }
    Solid W = makePrism({{{q(-4), q(-2)}, {q(4), q(-2)}, {q(4), q(2)}, {q(1, 2), q(2)}, {q(1, 2), q(0)}, {q(-4), q(0)}}}, q(-2), q(2));  // re-entrant edge x = 1/2, y in [0,2]
    MixedSolid D = drill(drill(toMixed(W), hole(0, 0, 1)), hole(1, 0, 1)), E = drill(drill(toMixed(W), hole(1, 0, 1)), hole(0, 0, 1));
    show("step through the common rulings", D);
    CHECK(analyze(D).closed && sameTopo(D, E) && near(volume(D), volume(E)) && meshOk(D));
    CHECK(near(volume(D) + volume(boolean(W, boolean(hole(0, 0, 1), hole(1, 0, 1), Op::Union), Op::Intersection)), volume(W).toDouble()));
  }
  {  // caps flush with each other and with the faces of the solid, at the height where the cylinders cross
    CylinderSolid b1 = zcyl(q(0), q(0), q(1), q(0), q(2)), b2 = zcyl(q(1), q(0), q(1), q(0), q(3)), b3 = zcyl(q(1), q(0), q(1), q(-2), q(0));
    MixedSolid D = drill(drill(MA, b1), b2);
    show("pockets with a common floor", D);
    CHECK(analyze(D).manifold && near(volume(D), 128 - 2 * (2 * PI - lensArea(1, 1, 1))) && meshOk(D));
    MixedSolid D3 = drill(D, b3);  // third pocket from below, meeting the floor of the first two exactly
    show("pockets meeting at a floor", D3);
    CHECK(analyze(D3).closed && near(volume(D3), volume(D) - 2 * PI) && meshOk(D3));
    CHECK(sameTopo(D3, drill(drill(drill(MA, b3), b2), b1)));
  }
  {  // equal cylinders named twice, and the same hole drilled twice
    MixedSolid D = drill(drill(MA, hole(0, 0, 1)), hole(1, 0, 1));
    CHECK(sameTopo(drill(D, hole(0, 0, 1)), D) && sameTopo(drill(D, hole(1, 0, 1)), D) && sameTopo(boolean(D, D, Op::Union), D) && boolean(D, D, Op::Difference).faces.empty());
  }
  {  // decisions that depend on 1e-30: holes that just overlap, just touch, just miss
    Q eps = q(1); for (int i = 0; i < 30; ++i) eps = eps * q(1, 10);
    MixedSolid over = drill(drill(MA, hole(-1, 0, 1)), zcyl(q(1) - eps, q(0), q(1), q(-3), q(3)));
    MixedSolid miss = drill(drill(MA, hole(-1, 0, 1)), zcyl(q(1) + eps, q(0), q(1), q(-3), q(3)));
    CHECK(analyze(over).genus == 1 && analyze(miss).genus == 2 && analyze(miss).manifold && analyze(over).V == 12 && analyze(miss).V == 8);
  }
}

static void testMultiRandom() {
  std::printf("[several parallel cylinders: random configurations in rotated frames, checked against the polygonal kernel]\n");
  std::mt19937 rng(MULTI_SEED);
  std::uniform_int_distribution<int> num(-7, 7), den(1, 8), pc(-2, 2), ph(0, 6), pr(0, 4), co(-8, 8), rr(2, 24), hh(1, 12);
  const int r2s[5] = {1, 2, 4, 5, 8}; int done = 0, three = 0; double worst = 0;
  auto t0 = std::chrono::steady_clock::now();
  for (int it = 0; it < MULTI_N; ++it) {
    bool grid = it % 2 == 0;  // every other configuration sits on a coarse integer grid (tangent, flush, coaxial, common rulings)
    Mat M = rotation(0, q(num(rng), den(rng))) * rotation(1, q(num(rng), den(rng))) * rotation(2, q(num(rng), den(rng)));
    Solid A0;
    if (it % 4 >= 2) {
      std::vector<std::pair<Q, Q>> L = {{q(-3), q(-2)}, {q(3), q(-2)}, {q(3), q(0)}, {q(0), q(0)}, {q(0), q(2)}, {q(-3), q(2)}};
      A0 = makePrism({L}, q(-2), q(2));
    } else A0 = box(-3, -2, -2, 3, 2, 2);
    Solid A = transformed(A0, grid ? M : M * rotation(2, q(num(rng), den(rng))) * rotation(0, q(num(rng), 16)));
    const int n = it % 3 == 2 ? 3 : 2; three += n == 3;
    std::vector<CylinderSolid> B; std::vector<Solid> Pin, Pout;
    for (int i = 0; i < n; ++i) {
      Q cx, cy, r2, h0, h1;
      if (grid) { cx = q(pc(rng)); cy = q(pc(rng)); r2 = q(r2s[pr(rng)]); int a0 = ph(rng) - 3, a1 = ph(rng) - 3; if (a0 == a1) a1 = a0 + 1; h0 = q(std::min(a0, a1)); h1 = q(std::max(a0, a1)); }
      else { cx = q(co(rng), 4); cy = q(co(rng), 4); r2 = q(rr(rng), 8); h0 = q(-hh(rng), 4); h1 = q(hh(rng), 4); }
      V3 c0(cx, cy, q(0)), c, a;
      for (int k = 0; k < 3; ++k) { c[k] = M[k][0] * c0[0] + M[k][1] * c0[1]; a[k] = M[k][2] * q(i % 2 ? -3 : 2); }  // axis vectors differ in length and sense
      Q sc = q(i % 2 ? -3 : 2);
      B.push_back(CylinderSolid{Cylinder{c, a, r2}, i % 2 ? h1 / sc : h0 / sc, i % 2 ? h0 / sc : h1 / sc});
      const int N = 32; double rad = std::sqrt(r2.toDouble()); Mat TT = M * translation(cx, cy, q(0));
      Pin.push_back(transformed(makeNgonPrism(N, rad, h0, h1, 0.123 + 0.071 * i), TT)); Pout.push_back(transformed(makeNgonPrism(N, rad / std::cos(PI / N), h0, h1, 0.123 + 0.071 * i), TT));
    }
    ++done;
    MixedSolid MA = toMixed(A), R = MA, Rrev = MA, UB = toMixed(B[0]);
    for (int i = 0; i < n; ++i) R = drill(R, B[i]);
    for (int i = n; i-- > 0;) Rrev = drill(Rrev, B[i]);
    for (int i = 1; i < n; ++i) UB = boolean(UB, B[i], Op::Union);
    MixedSolid I = boolean(MA, UB, Op::Intersection), R2 = boolean(MA, UB, Op::Difference);
    const double va = volume(A).toDouble();
    CHECK(analyze(R).closed && analyze(I).closed && analyze(UB).closed);
    CHECK(meshOk(R) && meshOk(I) && meshOk(UB));
    CHECK(sameTopo(R, Rrev) && near(volume(R), volume(Rrev)));     // order of the holes
    CHECK(sameTopo(R, R2) && near(volume(R), volume(R2)));         // one after the other = all at once
    CHECK(near(volume(R) + volume(I), va));
    for (int i = 0; i < n; ++i) CHECK(boolean(R, B[i], Op::Intersection).faces.empty());
    {  // put the material back: exactly the original solid again
      MixedSolid back = boolean(R, I, Op::Union); MTopo tb = analyze(back), ta = analyze(boolean(MA, MA, Op::Union));
      CHECK(tb.V == ta.V && tb.E == ta.E && tb.F == ta.F && tb.closedCurves == 0 && back.cyls.empty() && near(volume(back), va));
    }
    {  // inclusion-exclusion over the cylinders
      std::vector<MixedSolid> P; for (int i = 0; i < n; ++i) P.push_back(boolean(A, B[i], Op::Intersection));
      double sum = 0;
      for (int mask = 1; mask < (1 << n); ++mask) {
        MixedSolid X; bool first = true; int bits = 0;
        for (int i = 0; i < n; ++i) if (mask >> i & 1) { X = first ? P[i] : boolean(X, P[i], Op::Intersection); first = false; ++bits; }
        sum += (bits % 2 ? 1 : -1) * volume(X);
      }
      CHECK(near(sum, volume(I), 1e-8));
    }
    // independent judge: inscribed and circumscribed polygonal prisms through the exact planar kernel
    Solid lo = A, hi = A;
    for (int i = 0; i < n; ++i) { lo = boolean(lo, Pout[i], Op::Difference); hi = boolean(hi, Pin[i], Op::Difference); }
    double vlo = volume(lo).toDouble(), vhi = volume(hi).toDouble();
    CHECK(volume(R) >= vlo - 1e-9 && volume(R) <= vhi + 1e-9);
    worst = std::max(worst, vhi - vlo);
  }
  double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
  std::printf("  %d configurations (%d with three cylinders, half of them on a degenerate grid), widest volume bracket %.4f  (%.0f ms)\n", done, three, worst, ms);
}

// ---- spheres (M4, second step)
static BallSolid ball(Q x, Q y, Q z, Q r2) { return BallSolid{Sphere{V3(x, y, z), r2}}; }
static double capVol(double R, double h) { return PI * h * h * (3 * R - h) / 3; }
// A polyhedron with exactly planar faces whose vertices lie (up to rounding, just inside) on the sphere of the given radius about the origin.
static Solid latLong(int nLat, int nLon, double radius) {
  Solid s; const double shrink = 1 - 1e-12;
  std::vector<std::pair<Q, Q>> dirs;
  for (int i = 0; i < nLon; ++i) dirs.push_back({Q::fromDouble(std::cos(2 * PI * i / nLon + 0.31)), Q::fromDouble(std::sin(2 * PI * i / nLon + 0.31))});
  std::vector<std::vector<int>> ring(nLat + 1);
  s.verts.push_back(V3(q(0), q(0), Q::fromDouble(radius * shrink))); ring[0] = {0};
  for (int k = 1; k < nLat; ++k) {
    Q rho = Q::fromDouble(radius * shrink * std::sin(PI * k / nLat)), z = Q::fromDouble(radius * shrink * std::cos(PI * k / nLat));
    for (int i = 0; i < nLon; ++i) { ring[k].push_back((int)s.verts.size()); s.verts.push_back(V3(rho * dirs[i].first, rho * dirs[i].second, z)); }
  }
  ring[nLat] = {(int)s.verts.size()}; s.verts.push_back(V3(q(0), q(0), Q::fromDouble(-radius * shrink)));
  for (int i = 0; i < nLon; ++i) {
    int i1 = (i + 1) % nLon;
    addFace(s, {{ring[0][0], ring[1][i], ring[1][i1]}});
    for (int k = 1; k + 1 < nLat; ++k) addFace(s, {{ring[k][i], ring[k + 1][i], ring[k + 1][i1], ring[k][i1]}});
    addFace(s, {{ring[nLat][0], ring[nLat - 1][i1], ring[nLat - 1][i]}});
  }
  return s;
}
// polyhedra inside and around the ball of radius r about (x, y, z), moved by M
static std::pair<Solid, Solid> ballBracket(const Mat& M, const Q& x, const Q& y, const Q& z, double r, int nLat = 12, int nLon = 16) {
  Solid in = latLong(nLat, nLon, r); double dmin = 1e300;
  for (const auto& f : in.faces) { double n2 = 0; for (int k = 0; k < 3; ++k) n2 += std::pow(f.pl.n[k].toDouble(), 2); dmin = std::min(dmin, f.pl.d.toDouble() / std::sqrt(n2)); }
  Solid out = latLong(nLat, nLon, r * r / dmin * (1 + 1e-9));
  Mat T = M * translation(x, y, z);
  return {transformed(in, T), transformed(out, T)};
}

static void testSphereKnown() {
  std::printf("[spheres: known configurations]\n");
  Solid A = box(-2, -2, -2, 2, 2, 2); MixedSolid MA = toMixed(A);
  auto vol3 = [&](const Solid& X, const BallSolid& b, double vi, double vb) {  // intersection volume known: check all three operations
    MixedSolid I = boolean(X, b, Op::Intersection), D = boolean(X, b, Op::Difference), U = boolean(X, b, Op::Union); double vx = volume(X).toDouble();
    CHECK(near(volume(I), vi, 1e-8) && near(volume(D), vx - vi, 1e-8) && near(volume(U), vx + vb - vi, 1e-8));
    CHECK(analyze(I).closed && analyze(D).closed && analyze(U).closed && meshOk(I) && meshOk(D) && meshOk(U));
    return D;
  };
  {  // the latitude-longitude polyhedra used as judges really are inside / around the ball
    Solid in = latLong(8, 12, 1.5); Topo t = analyze(in);
    CHECK(t.manifold && t.genus == 0 && volume(in).toDouble() < 4 * PI * 1.5 * 1.5 * 1.5 / 3 && volume(in).toDouble() > 0.85 * 4 * PI * 1.5 * 1.5 * 1.5 / 3);
    auto br = ballBracket(identity(), q(0), q(0), q(0), 1.5);
    CHECK(volume(br.second).toDouble() > 4 * PI * 1.5 * 1.5 * 1.5 / 3 && volume(br.second).toDouble() < 1.25 * 4 * PI * 1.5 * 1.5 * 1.5 / 3);
  }
  {  // a ball: one face, no edge, no vertex
    MixedSolid B = toMixed(ball(q(3), q(1), q(-2), q(4))); MTopo t = analyze(B);
    show("ball", B);
    CHECK(t.closed && t.F == 1 && t.V == 0 && t.E == 0 && t.genus == 0 && near(volume(B), 32 * PI / 3) && meshOk(B));
  }
  {  // a ball strictly inside the box: a cavity (two shells), nothing to intersect
    BallSolid b = ball(q(0), q(0), q(0), q(1)); MixedSolid D = vol3(A, b, 4 * PI / 3, 4 * PI / 3);
    show("cavity", D); MTopo t = analyze(D);
    CHECK(t.S == 2 && t.F == 7 && t.V == 8 && D.sphs.size() == 1 && !D.faces.back().outward);
    CHECK(sameTopo(boolean(D, b, Op::Union), MA) && boolean(D, b, Op::Intersection).faces.empty());
  }
  {  // a spherical dimple, a dome, a cap
    BallSolid b = ball(q(0), q(0), q(3), q(4)); MixedSolid D = vol3(A, b, capVol(2, 1), 32 * PI / 3);
    show("dimple", D); MTopo t = analyze(D);
    CHECK(t.manifold && t.genus == 0 && t.F == 7 && t.closedCurves == 1 && t.R == 1);
    MixedSolid I = boolean(A, b, Op::Intersection); MTopo ti = analyze(I);
    CHECK(ti.F == 2 && ti.closedCurves == 1 && ti.V == 0);
    CHECK(sameTopo(boolean(D, I, Op::Union), MA));
  }
  {  // centre on a face, on an edge, at a vertex: half, quarter, eighth of a ball
    vol3(A, ball(q(0), q(0), q(2), q(1)), 2 * PI / 3, 4 * PI / 3);
    vol3(A, ball(q(2), q(0), q(2), q(1)), PI / 3, 4 * PI / 3);
    MixedSolid D = vol3(A, ball(q(2), q(2), q(2), q(1)), PI / 6, 4 * PI / 3);
    show("bite out of a corner", D); MTopo t = analyze(D);
    CHECK(t.manifold && t.V == 10 && t.E == 15 && t.F == 7);
  }
  {  // a ball larger than the box: six caps stick out
    BallSolid b = ball(q(0), q(0), q(0), q(6)); double R = std::sqrt(6.0), vb = 4 * PI * R * R * R / 3;
    vol3(A, b, vb - 6 * capVol(R, R - 2), vb);
    MixedSolid X = boolean(b, A, Op::Difference); MTopo t = analyze(X);
    show("ball - box", X);
    CHECK(t.S == 6 && t.F == 12 && near(volume(X), 6 * capVol(R, R - 2)));
  }
  {  // two balls: the circle where they meet lies in a rational plane
    BallSolid a = ball(q(0), q(0), q(0), q(1)), b = ball(q(1), q(0), q(0), q(1)); double l = 2 * capVol(1, 0.5);
    MixedSolid I = boolean(a, b, Op::Intersection), U = boolean(a, b, Op::Union), D = boolean(a, b, Op::Difference);
    show("ball & ball", I); show("ball + ball", U); show("ball - ball", D);
    CHECK(near(volume(I), l) && near(volume(U), 8 * PI / 3 - l) && near(volume(D), 4 * PI / 3 - l) && meshOk(I) && meshOk(U) && meshOk(D));
    MTopo ti = analyze(I);
    CHECK(ti.manifold && ti.F == 2 && ti.closedCurves == 1 && ti.V == 0 && I.sphs.size() == 2 && I.conics.size() == 1);
    CHECK(sameTopo(boolean(D, I, Op::Union), toMixed(a)) && boolean(D, b, Op::Intersection).faces.empty());
    Plane rp = radicalPlane(a.s, b.s);
    CHECK((rp.d / rp.n[0]) == q(1, 2) && rp.n[1].sign() == 0 && rp.n[2].sign() == 0);
  }
  {  // two overlapping dimples; order of the operations; putting the material back
    BallSolid b1 = ball(q(-1, 2), q(0), q(2), q(1)), b2 = ball(q(1, 2), q(0), q(2), q(1));
    MixedSolid D = boolean(boolean(MA, b1, Op::Difference), b2, Op::Difference), E = boolean(boolean(MA, b2, Op::Difference), b1, Op::Difference);
    show("overlapping dimples", D);
    CHECK(sameTopo(D, E) && near(volume(D), 64 - (8 * PI / 3 - 2 * capVol(1, 0.5)) / 2) && near(volume(E), volume(D)) && meshOk(D) && analyze(D).manifold);
    CHECK(sameTopo(D, boolean(MA, boolean(b1, b2, Op::Union), Op::Difference)));
    MixedSolid back = boolean(boolean(D, boolean(A, b1, Op::Intersection), Op::Union), boolean(A, b2, Op::Intersection), Op::Union);
    CHECK(sameTopo(back, MA) && back.sphs.empty() && near(volume(back), 64));
  }
  {  // a hollow ball, cut in half
    MixedSolid Sh = boolean(ball(q(0), q(0), q(0), q(4)), ball(q(0), q(0), q(0), q(1)), Op::Difference);
    MixedSolid H = boolean(Sh, box(-3, -3, 0, 3, 3, 3), Op::Intersection);
    show("half of a hollow ball", H); MTopo t = analyze(H);
    CHECK(analyze(Sh).S == 2 && near(volume(Sh), 28 * PI / 3) && t.manifold && t.S == 1 && t.F == 3 && near(volume(H), 14 * PI / 3) && meshOk(H));
  }
  {  // spheres and parallel cylinders in one solid, as long as the surfaces do not meet
    MixedSolid P = boolean(toMixed(box(-4, -2, -1, 4, 2, 1)), zcyl(q(-2), q(0), q(1), q(-2), q(2)), Op::Difference);
    MixedSolid D = boolean(P, ball(q(2), q(0), q(1), q(1)), Op::Difference);
    show("hole and dimple", D);
    CHECK(analyze(D).manifold && D.cyls.size() == 1 && D.sphs.size() == 1 && near(volume(D), 64 - 2 * PI - 2 * PI / 3) && meshOk(D));
    MixedSolid D2 = boolean(P, ball(q(-1), q(0), q(1), q(1)), Op::Difference);  // this dimple cuts into the hole: a curve between sphere and cylinder
    CHECK(analyze(D2).closed && D2.quartics.size() == 1 && meshOk(D2) && near(volume(D2) + volume(boolean(P, ball(q(-1), q(0), q(1), q(1)), Op::Intersection)), volume(P), 1e-8));
  }
}

static void testSphereDegenerate() {
  std::printf("[spheres: degenerate contacts]\n");
  Solid A = box(-2, -2, -2, 2, 2, 2); MixedSolid MA = toMixed(A);
  auto same3 = [&](const BallSolid& b, double vi) {
    MixedSolid I = boolean(A, b, Op::Intersection), D = boolean(A, b, Op::Difference), U = boolean(A, b, Op::Union);
    double vb = 4 * PI * std::pow(b.s.r2.toDouble(), 1.5) / 3;
    CHECK(analyze(I).closed && analyze(D).closed && analyze(U).closed);
    CHECK(near(volume(I), vi, 1e-8) && near(volume(D), 64 - vi, 1e-8) && near(volume(U), 64 + vb - vi, 1e-8));
    if (!I.faces.empty()) CHECK(meshOk(I, 5e-3));
    if (!D.faces.empty()) CHECK(meshOk(D, 5e-3));  // thin leftovers between a sphere and the box: the facets of the mesh matter more
    CHECK(meshOk(U, 5e-3));
    return D;
  };
  {  // inscribed ball: touches all six faces in a point
    MixedSolid D = same3(ball(q(0), q(0), q(0), q(4)), 32 * PI / 3);
    show("inscribed ball removed", D);
    CHECK(analyze(D).S == 2);
  }
  same3(ball(q(0), q(0), q(1), q(1)), 4 * PI / 3);    // touches one face from inside
  same3(ball(q(0), q(0), q(3), q(1)), 0);              // touches one face from outside
  same3(ball(q(3), q(3), q(0), q(2)), 0);              // touches one edge from outside
  {  // the sphere passes through all eight vertices, or touches all twelve edges
    MixedSolid D = same3(ball(q(0), q(0), q(0), q(12)), 64);
    CHECK(D.faces.empty());
    double R = std::sqrt(8.0);
    MixedSolid E = same3(ball(q(0), q(0), q(0), q(8)), 4 * PI * R * R * R / 3 - 6 * capVol(R, R - 2));
    show("sphere touching all edges", E);
    CHECK(analyze(E).S == 8);  // eight separate corners remain
  }
  {  // balls touching each other from outside and from inside; equal and concentric balls
    BallSolid a = ball(q(0), q(0), q(0), q(1)), b = ball(q(2), q(0), q(0), q(1)), c = ball(q(1, 2), q(0), q(0), q(1, 4));
    CHECK(boolean(a, b, Op::Intersection).faces.empty() && analyze(boolean(a, b, Op::Union)).S == 2 && near(volume(boolean(a, b, Op::Union)), 8 * PI / 3));
    CHECK(near(volume(boolean(a, c, Op::Intersection)), PI / 6) && near(volume(boolean(a, c, Op::Difference)), 4 * PI / 3 - PI / 6) && sameTopo(boolean(a, c, Op::Union), toMixed(a)));
    CHECK(boolean(a, a, Op::Difference).faces.empty() && sameTopo(boolean(a, a, Op::Union), toMixed(a)) && sameTopo(boolean(a, a, Op::Intersection), toMixed(a)));
    BallSolid big = ball(q(0), q(0), q(0), q(9));
    CHECK(sameTopo(boolean(big, a, Op::Union), toMixed(big)) && analyze(boolean(big, a, Op::Difference)).S == 2);
  }
  {  // three spheres through one common circle
    BallSolid a = ball(q(-1), q(0), q(0), q(2)), b = ball(q(1), q(0), q(0), q(2)), c = ball(q(0), q(0), q(0), q(1));
    MixedSolid I = boolean(boolean(a, b, Op::Intersection), c, Op::Intersection), I2 = boolean(boolean(a, c, Op::Intersection), b, Op::Intersection);
    show("three spheres, one circle", I);
    double l = 2 * capVol(std::sqrt(2.0), std::sqrt(2.0) - 1);
    CHECK(analyze(I).closed && sameTopo(I, I2) && near(volume(I), l) && near(volume(I2), l) && meshOk(I));
    MixedSolid U = boolean(boolean(a, b, Op::Union), c, Op::Union);
    CHECK(analyze(U).closed && near(volume(U), 2 * 4 * PI * std::pow(2.0, 1.5) / 3 - l) && meshOk(U));
  }
  {  // a box face in the radical plane of two balls, and the cap of a dimple flush with a face cut later
    BallSolid b1 = ball(q(-1, 2), q(0), q(2), q(1)), b2 = ball(q(1, 2), q(0), q(2), q(1));
    MixedSolid H = toMixed(box(-2, -2, -2, 0, 2, 2));  // its face x = 0 is the radical plane
    MixedSolid D = boolean(boolean(H, b1, Op::Difference), b2, Op::Difference), E = boolean(boolean(H, b2, Op::Difference), b1, Op::Difference);
    show("face in the radical plane", D);
    CHECK(analyze(D).closed && sameTopo(D, E) && near(volume(D), 32 - (8 * PI / 3 - 2 * capVol(1, 0.5)) / 4) && near(volume(D), volume(E)) && meshOk(D));
    MixedSolid X = boolean(boolean(MA, b1, Op::Difference), box(-3, -3, 1, 3, 3, 3), Op::Difference);  // cut away everything above z = 1
    CHECK(sameTopo(X, toMixed(box(-2, -2, -2, 2, 2, 1))) && X.sphs.empty());
  }
  {  // decisions that depend on 1e-30
    Q eps = q(1); for (int i = 0; i < 30; ++i) eps = eps * q(1, 10);
    BallSolid a = ball(q(0), q(0), q(0), q(1));
    CHECK(boolean(a, ball(q(2) + eps, q(0), q(0), q(1)), Op::Intersection).faces.empty());
    MixedSolid I = boolean(a, ball(q(2) - eps, q(0), q(0), q(1)), Op::Intersection);
    CHECK(analyze(I).F == 2 && analyze(I).closedCurves == 1);
    CHECK(analyze(boolean(A, ball(q(0), q(0), q(1) + eps, q(1)), Op::Difference)).S == 1 && analyze(boolean(A, ball(q(0), q(0), q(1) - eps, q(1)), Op::Difference)).S == 2);
  }
}

static void testSphereRandom() {
  std::printf("[spheres: random configurations in rotated frames, checked against the polygonal kernel]\n");
  std::mt19937 rng(SPHERE_SEED);
  std::uniform_int_distribution<int> num(-7, 7), den(1, 8), pc(-2, 2), pr(0, 4), co(-10, 10), rr(3, 40);
  const int r2s[5] = {1, 2, 4, 5, 9}; int done = 0; double worst = 0;
  auto t0 = std::chrono::steady_clock::now();
  for (int it = 0; it < SPHERE_N; ++it) {
    bool grid = it % 2 == 0;  // every other configuration sits on a coarse integer grid (centres on faces, edges, vertices; tangent and concentric spheres)
    Mat M = rotation(0, q(num(rng), den(rng))) * rotation(1, q(num(rng), den(rng))) * rotation(2, q(num(rng), den(rng)));
    Solid A0;
    if (it % 4 >= 2) {
      std::vector<std::pair<Q, Q>> L = {{q(-3), q(-2)}, {q(3), q(-2)}, {q(3), q(0)}, {q(0), q(0)}, {q(0), q(2)}, {q(-3), q(2)}};
      A0 = makePrism({L}, q(-2), q(2));
    } else A0 = box(-3, -2, -2, 3, 2, 2);
    Solid A = transformed(A0, grid ? M : M * rotation(2, q(num(rng), den(rng))) * rotation(0, q(num(rng), 16)));
    const int n = it % 3 == 2 ? 3 : 2;
    std::vector<BallSolid> B; std::vector<Solid> Pin, Pout;
    for (int i = 0; i < n; ++i) {
      Q x, y, z, r2;
      if (grid) { x = q(pc(rng)); y = q(pc(rng)); z = q(pc(rng)); r2 = q(r2s[pr(rng)]); }
      else { x = q(co(rng), 4); y = q(co(rng), 4); z = q(co(rng), 4); r2 = q(rr(rng), 8); }
      V3 c;
      for (int k = 0; k < 3; ++k) c[k] = M[k][0] * x + M[k][1] * y + M[k][2] * z;
      B.push_back(BallSolid{Sphere{c, r2}});
      auto br = ballBracket(M, x, y, z, std::sqrt(r2.toDouble()));
      Pin.push_back(br.first); Pout.push_back(br.second);
    }
    ++done;
    MixedSolid MA = toMixed(A), R = MA, Rrev = MA, UB = toMixed(B[0]);
    for (int i = 0; i < n; ++i) R = boolean(R, B[i], Op::Difference);
    for (int i = n; i-- > 0;) Rrev = boolean(Rrev, B[i], Op::Difference);
    for (int i = 1; i < n; ++i) UB = boolean(UB, B[i], Op::Union);
    MixedSolid I = boolean(MA, UB, Op::Intersection), R2 = boolean(MA, UB, Op::Difference);
    const double va = volume(A).toDouble();
    CHECK(analyze(R).closed && analyze(I).closed && analyze(UB).closed);
    CHECK(meshOk(R) && (I.faces.empty() || meshOk(I)) && meshOk(UB));
    CHECK(sameTopo(R, Rrev) && near(volume(R), volume(Rrev), 1e-8));
    CHECK(sameTopo(R, R2) && near(volume(R), volume(R2), 1e-8));
    CHECK(near(volume(R) + volume(I), va, 1e-8));
    for (int i = 0; i < n; ++i) CHECK(boolean(R, B[i], Op::Intersection).faces.empty());
    {  // put the material back: exactly the original solid again
      MixedSolid back = boolean(R, I, Op::Union); MTopo tb = analyze(back), ta = analyze(boolean(MA, MA, Op::Union));
      CHECK(tb.V == ta.V && tb.E == ta.E && tb.F == ta.F && tb.closedCurves == 0 && back.sphs.empty() && near(volume(back), va));
    }
    {  // inclusion-exclusion over the balls
      std::vector<MixedSolid> P; for (int i = 0; i < n; ++i) P.push_back(boolean(A, B[i], Op::Intersection));
      double sum = 0;
      for (int mask = 1; mask < (1 << n); ++mask) {
        MixedSolid X; bool first = true; int bits = 0;
        for (int i = 0; i < n; ++i) if (mask >> i & 1) { X = first ? P[i] : boolean(X, P[i], Op::Intersection); first = false; ++bits; }
        sum += (bits % 2 ? 1 : -1) * volume(X);
      }
      CHECK(near(sum, volume(I), 1e-7));
    }
    // independent judge: polyhedra inside and around every ball, through the exact planar kernel
    Solid lo = A, hi = A;
    for (int i = 0; i < n; ++i) { lo = boolean(lo, Pout[i], Op::Difference); hi = boolean(hi, Pin[i], Op::Difference); }
    double vlo = volume(lo).toDouble(), vhi = volume(hi).toDouble();
    CHECK(volume(R) >= vlo - 1e-9 && volume(R) <= vhi + 1e-9);
    worst = std::max(worst, vhi - vlo);
  }
  double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
  std::printf("  %d configurations (half of them on a degenerate grid), widest volume bracket %.4f  (%.0f ms)\n", done, worst, ms);
}

// ---- cylinders in several directions that do not meet each other (M4, third step)
static CylinderSolid cylAt(const V3& c, const V3& a, Q r2, Q h0, Q h1) { return CylinderSolid{Cylinder{c, a, r2}, h0, h1}; }

static void testAxesKnown() {
  std::printf("[cylinders in several directions: known and degenerate configurations]\n");
  V3 X(q(1), q(0), q(0)), Y(q(0), q(1), q(0)), Z(q(0), q(0), q(1));
  MixedSolid P = toMixed(box(-4, -2, -1, 4, 2, 1));
  CylinderSolid top = cylAt(V3(q(-2), q(-1), q(0)), Z, q(1, 4), q(-2), q(2)), side = cylAt(V3(q(0), q(1), q(0)), X, q(1, 4), q(-5), q(5));
  {  // a hole from the top and a hole through the side
    MixedSolid D = drill(drill(P, top), side), E = drill(drill(P, side), top);
    show("top hole and side hole", D); MTopo t = analyze(D);
    CHECK(t.manifold && t.genus == 2 && t.F == 8 && D.cyls.size() == 2 && near(volume(D), 64 - PI / 2 - 2 * PI) && meshOk(D) && sameTopo(D, E));
    MixedSolid back = boolean(boolean(D, boolean(P, top, Op::Intersection), Op::Union), boolean(P, side, Op::Intersection), Op::Union);
    CHECK(sameTopo(back, P) && back.cyls.empty() && near(volume(back), 64));
    MixedSolid U = boolean(top, side, Op::Union);  // two separate cylinders in one solid
    CHECK(analyze(U).S == 2 && near(volume(U), PI + 10 * PI / 4) && meshOk(U) && boolean(top, side, Op::Intersection).faces.empty());
  }
  {  // three directions
    CylinderSolid ys = cylAt(V3(q(3), q(0), q(-3, 4)), Y, q(1, 64), q(-3), q(0));
    MixedSolid D = drill(drill(drill(P, top), side), ys);
    show("holes in three directions", D);
    CHECK(analyze(D).manifold && D.cyls.size() == 3 && near(volume(D), 64 - PI / 2 - 2 * PI - 2 * PI / 64) && meshOk(D));
    CHECK(sameTopo(D, drill(drill(drill(P, ys), side), top)));
  }
  {  // skew axes that are not along the coordinate axes; several parallel ones in each direction
    MixedSolid B8 = toMixed(box(-4, -4, -4, 4, 4, 4)); V3 d1(q(0), q(1), q(2)), d2(q(0), q(-2), q(1));
    CylinderSolid c1 = cylAt(V3(q(-2), q(0), q(0)), d1, q(1), q(-5), q(5)), c2 = cylAt(V3(q(2), q(0), q(0)), d2, q(1, 2), q(-5), q(5));
    CylinderSolid c3 = cylAt(V3(q(-2), q(1), q(0)), d1 * q(-3), q(1, 2), q(-1), q(1)), c4 = cylAt(V3(q(2), q(0), q(1)), d2, q(1, 2), q(-1, 2), q(1, 2));  // overlap c1 and c2
    MixedSolid D = drill(drill(drill(drill(B8, c1), c2), c3), c4), E = drill(drill(drill(drill(B8, c4), c3), c2), c1);
    show("skew holes, two of each", D);
    CHECK(analyze(D).closed && sameTopo(D, E) && near(volume(D), volume(E)) && meshOk(D) && D.cyls.size() == 4);
    MixedSolid U = boolean(boolean(boolean(c1, c3, Op::Union), c2, Op::Union), c4, Op::Union);
    CHECK(sameTopo(D, boolean(B8, U, Op::Difference)) && near(volume(D) + volume(boolean(B8, U, Op::Intersection)), 512));
  }
  {  // flush and tangent contacts across directions: a side hole touching the top face along a line, next to a top hole
    CylinderSolid lowSide = cylAt(V3(q(0), q(1), q(1, 2)), X, q(1, 4), q(-5), q(5));  // its top ruling lies in the face z = 1
    MixedSolid D = drill(drill(P, top), lowSide), E = drill(drill(P, lowSide), top);
    show("side hole touching the top face", D);
    CHECK(analyze(D).closed && sameTopo(D, E) && near(volume(D), 64 - PI / 2 - 2 * PI) && meshOk(D));
    CylinderSolid stub = cylAt(V3(q(0), q(1), q(0)), X, q(1, 4), q(-4), q(0));  // a blind side hole whose floor is the plane x = 0
    MixedSolid F = drill(drill(P, cylAt(V3(q(1), q(-1), q(0)), Z, q(1), q(-2), q(2))), stub);  // that plane touches the top hole
    CHECK(analyze(F).closed && near(volume(F), 64 - 2 * PI - PI) && meshOk(F));
  }
  {  // special positions of cylinders that are not parallel are refused, never answered wrongly
    Q eps = q(1); for (int i = 0; i < 30; ++i) eps = eps * q(1, 10);
    auto refused = [&](const Q& y) {
      try { drill(drill(P, cylAt(V3(q(0), q(0), q(0)), Z, q(1, 4), q(-2), q(2))), cylAt(V3(q(0), y, q(0)), X, q(1, 4), q(-5), q(5))); }
      catch (const BoolError& e) { return e.stage == "unsupported"; }
      return false;
    };
    CHECK(!refused(q(0)) && !refused(q(1)) && !refused(q(1, 2)) && !refused(q(1) - eps) && !refused(q(1) + eps) && !refused(q(-3, 2)) && !refused(eps));  // touching and crossing are both fine, also with equal radii and axes that meet or nearly meet
  }
}

static void testAxesRandom() {
  std::printf("[cylinders in several directions: random configurations in rotated frames, checked against the polygonal kernel]\n");
  std::mt19937 rng(AXES_SEED);
  std::uniform_int_distribution<int> num(-7, 7), den(1, 8), pc(-5, 5), pr(0, 3), hh(1, 7), ax(0, 2);
  const Q r2s[4] = {q(1, 16), q(1, 4), q(9, 16), q(1)}; int done = 0, refused = 0, dirs3 = 0; double worst = 0;
  auto t0 = std::chrono::steady_clock::now();
  for (int it = 0; done < AXES_N && it < 40 * AXES_N; ++it) {
    Mat M = rotation(0, q(num(rng), den(rng))) * rotation(1, q(num(rng), den(rng))) * rotation(2, q(num(rng), den(rng)));
    Solid A = transformed(box(-3, -2, -2, 3, 2, 2), it % 2 ? M * rotation(2, q(num(rng), den(rng))) : M);
    const Mat turn[3] = {rotation(1, q(1)), rotation(0, q(1)), identity()};  // local z -> some other axis, some other axis, z
    const int n = 2 + it % 2; std::vector<CylinderSolid> B; std::vector<Solid> Pin, Pout; std::set<int> used;
    for (int i = 0; i < n; ++i) {
      int k = ax(rng); used.insert(k);
      Q cx = q(pc(rng), 2), cy = q(pc(rng), 2), cz = q(pc(rng), 2), r2 = r2s[pr(rng)], h0 = q(-hh(rng), 2), h1 = q(hh(rng), 2);
      Mat T = M * translation(cx, cy, cz) * turn[k];
      V3 c, a;
      for (int r = 0; r < 3; ++r) { c[r] = T[r][3]; a[r] = T[r][2] * q(i % 2 ? -2 : 1); }
      Q sc = q(i % 2 ? -2 : 1);
      B.push_back(CylinderSolid{Cylinder{c, a, r2}, i % 2 ? h1 / sc : h0 / sc, i % 2 ? h0 / sc : h1 / sc});
      const int N = 32; double rad = std::sqrt(r2.toDouble());
      Pin.push_back(transformed(makeNgonPrism(N, rad, h0, h1, 0.123 + 0.071 * i), T)); Pout.push_back(transformed(makeNgonPrism(N, rad / std::cos(PI / N), h0, h1, 0.123 + 0.071 * i), T));
    }
    if (used.size() < 2) continue;  // parallel cylinders only: covered elsewhere
    MixedSolid MA = toMixed(A), R = MA, Rrev = MA, UB = toMixed(B[0]);
    try { for (int i = 1; i < n; ++i) UB = boolean(UB, B[i], Op::Union); }
    catch (const BoolError& e) { CHECK(e.stage == "unsupported"); ++refused; continue; }  // some pair meets
    ++done; dirs3 += used.size() == 3;
    for (int i = 0; i < n; ++i) R = drill(R, B[i]);
    for (int i = n; i-- > 0;) Rrev = drill(Rrev, B[i]);
    MixedSolid I = boolean(MA, UB, Op::Intersection), R2 = boolean(MA, UB, Op::Difference);
    const double va = volume(A).toDouble();
    CHECK(analyze(R).closed && analyze(I).closed && analyze(UB).closed);
    CHECK(meshOk(R) && (I.faces.empty() || meshOk(I)) && meshOk(UB));
    CHECK(sameTopo(R, Rrev) && near(volume(R), volume(Rrev)));
    CHECK(sameTopo(R, R2) && near(volume(R), volume(R2)));
    CHECK(near(volume(R) + volume(I), va));
    for (int i = 0; i < n; ++i) CHECK(boolean(R, B[i], Op::Intersection).faces.empty());
    { MixedSolid back = boolean(R, I, Op::Union); MTopo tb = analyze(back), ta = analyze(boolean(MA, MA, Op::Union));
      CHECK(tb.V == ta.V && tb.E == ta.E && tb.F == ta.F && tb.closedCurves == 0 && back.cyls.empty() && near(volume(back), va)); }
    Solid lo = A, hi = A;
    for (int i = 0; i < n; ++i) { lo = boolean(lo, Pout[i], Op::Difference); hi = boolean(hi, Pin[i], Op::Difference); }
    double vlo = volume(lo).toDouble(), vhi = volume(hi).toDouble();
    CHECK(volume(R) >= vlo - 1e-9 && volume(R) <= vhi + 1e-9);
    worst = std::max(worst, vhi - vlo);
  }
  CHECK(done == AXES_N);
  double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
  std::printf("  %d configurations (%d with three directions; %d more were refused: crossing in three directions, or touching), widest volume bracket %.4f  (%.0f ms)\n", done, dirs3, refused, worst, ms);
}

// ---- cylinders that cross each other (M4, fourth step): their curve is a quartic in space
// volume common to two cylinders whose axes meet at a right angle (radii r <= R), by numerical integration
static double crossVol(double r, double R) {
  const int N = 200000; double s = 0;
  for (int i = 0; i < N; ++i) { double t = (i + 0.5) / N * PI, y = -r * std::cos(t); s += 4 * std::sqrt(R * R - y * y) * std::sqrt(r * r - y * y) * r * std::sin(t) * PI / N; }
  return s;
}
static size_t quarticEdges(const MixedSolid& m) { size_t n = 0; for (auto& f : m.faces) for (auto& l : f.loops) for (auto& e : l) n += e.kind == EKind::Quartic; return n / 2; }

static void testCrossKnown() {
  std::printf("[crossing cylinders: known and degenerate configurations]\n");
  V3 X(q(1), q(0), q(0)), Y(q(0), q(1), q(0)), Z(q(0), q(0), q(1)), O(q(0), q(0), q(0));
  Solid Bs = box(-3, -3, -3, 3, 3, 3); MixedSolid B = toMixed(Bs);
  CylinderSolid big = cylAt(O, Z, q(1), q(-4), q(4)), small = cylAt(O, X, q(1, 4), q(-4), q(4));
  const double cv = crossVol(0.5, 1), vb = 8 * PI, vs = 2 * PI;
  {  // two cylinders crossing at a right angle: all operations against the integral
    MixedSolid I = boolean(big, small, Op::Intersection), U = boolean(big, small, Op::Union), D = boolean(big, small, Op::Difference), E = boolean(small, big, Op::Difference);
    show("cylinder & crossing cylinder", I); show("cylinder + crossing cylinder", U); show("thick - thin", D); show("thin - thick", E);
    CHECK(near(volume(I), cv, 1e-7) && near(volume(U), vb + vs - cv, 1e-7) && near(volume(D), vb - cv, 1e-7) && near(volume(E), vs - cv, 1e-7));
    CHECK(meshOk(I) && meshOk(U) && meshOk(D) && meshOk(E));
    MTopo ti = analyze(I), td = analyze(D), te = analyze(E);
    CHECK(ti.manifold && ti.genus == 0 && ti.F == 3 && ti.V == 4 && quarticEdges(I) == 4);  // two patches of the thick cylinder and a tube of the thin one; the vertices are the folds
    CHECK(td.manifold && td.genus == 1 && te.S == 2);
    CHECK(sameTopo(boolean(D, I, Op::Union), toMixed(big)) && boolean(D, small, Op::Intersection).faces.empty() && near(volume(boolean(E, I, Op::Union)), vs, 1e-7));
  }
  {  // a cross hole in a block, in both orders; putting the material back
    MixedSolid D = drill(drill(B, big), small), E = drill(drill(B, small), big);
    show("cross hole", D); MTopo t = analyze(D);
    CHECK(t.manifold && t.genus == 3 && D.cyls.size() == 2 && D.quartics.size() == 1 && near(volume(D), 216 - 6 * PI - 6 * PI / 4 + cv, 1e-7) && meshOk(D));
    CHECK(sameTopo(D, E) && near(volume(D), volume(E), 1e-8));
    MixedSolid back = boolean(boolean(D, boolean(Bs, big, Op::Intersection), Op::Union), boolean(Bs, small, Op::Intersection), Op::Union);
    CHECK(sameTopo(back, B) && back.cyls.empty() && back.quartics.empty() && near(volume(back), 216, 1e-7));
    CHECK(sameTopo(D, boolean(B, boolean(big, small, Op::Union), Op::Difference)));
    CHECK(boolean(D, big, Op::Intersection).faces.empty() && boolean(D, small, Op::Intersection).faces.empty());
  }
  {  // a side hole that ends inside the bore; one that only grazes it; an oblique one
    MixedSolid D = drill(drill(B, big), cylAt(O, X, q(1, 4), q(0), q(4)));
    show("side hole into a bore", D);
    CHECK(analyze(D).manifold && analyze(D).genus == 2 && near(volume(D), 216 - 6 * PI - 3 * PI / 4 + cv / 2, 1e-7) && meshOk(D));
    for (int variant = 0; variant < 3; ++variant) {
      CylinderSolid s2 = variant == 0 ? cylAt(V3(q(0), q(3, 4), q(1)), X, q(1, 4), q(-4), q(4))                // reaches beyond the bore on one side
                       : variant == 1 ? cylAt(V3(q(0), q(1, 4), q(0)), V3(q(2), q(0), q(1)), q(1, 4), q(-4), q(4))  // oblique
                                      : cylAt(V3(q(1, 3), q(0), q(-1)), Y * q(-2), q(1, 9), q(-1), q(1));           // short, along y, axis vector of another length
      MixedSolid F = drill(drill(B, big), s2), G = drill(drill(B, s2), big), I2 = boolean(B, boolean(big, s2, Op::Union), Op::Intersection);
      if (variant == 0) show("side hole grazing a bore", F);
      CHECK(analyze(F).closed && sameTopo(F, G) && near(volume(F), volume(G), 1e-8) && near(volume(F) + volume(I2), 216, 1e-7) && meshOk(F) && meshOk(I2));
    }
  }
  {  // several cylinders in each of the two directions: curves between cylinders meet each other on radical planes
    CylinderSolid big2 = cylAt(V3(q(1), q(0), q(0)), Z, q(1), q(-4), q(4)), small2 = cylAt(V3(q(0), q(0), q(1, 2)), X * q(3), q(1, 4), q(-4), q(4));
    MixedSolid D = drill(drill(drill(drill(B, big), big2), small), small2), E = drill(drill(drill(drill(B, small2), small), big2), big);
    show("two bores, two side holes", D);
    CHECK(analyze(D).closed && sameTopo(D, E) && near(volume(D), volume(E), 1e-8) && meshOk(D) && D.quartics.size() == 4);
    MixedSolid U = boolean(boolean(boolean(big, big2, Op::Union), small, Op::Union), small2, Op::Union);
    CHECK(sameTopo(D, boolean(B, U, Op::Difference)) && near(volume(D) + volume(boolean(B, U, Op::Intersection)), 216, 1e-7));
  }
  {  // flush and tangent planes: a side hole whose axis lies in a face of the block, a floor plane touching the bore
    MixedSolid H = toMixed(box(-3, -3, -3, 3, 3, 0));  // its top face z = 0 contains the axis of the side hole
    MixedSolid D = drill(drill(H, big), small), E = drill(drill(H, small), big);
    show("half side hole across a bore", D);
    CHECK(analyze(D).closed && sameTopo(D, E) && near(volume(D), 108 - 3 * PI - 3 * PI / 4 + cv / 2, 1e-7) && meshOk(D));
    CylinderSolid stub = cylAt(O, X, q(1, 4), q(-4), q(1));  // ends in the plane x = 1, which touches the bore
    MixedSolid F = drill(drill(B, big), stub), G = drill(drill(B, stub), big);
    CHECK(analyze(F).closed && sameTopo(F, G) && near(volume(F), 216 - 6 * PI - PI + cv, 1e-7) && meshOk(F));
  }
  {  // equal radii and meeting axes: the curve splits into two ellipses in rational planes (Steinmetz)
    CylinderSolid cx = cylAt(O, X, q(1), q(-4), q(4)), cy = cylAt(O, Y * q(-3), q(1), q(-2), q(2));
    MixedSolid I = boolean(big, cx, Op::Intersection), U = boolean(big, cx, Op::Union), D = boolean(big, cx, Op::Difference);
    show("two equal cylinders: common part", I); show("two equal cylinders: union", U);
    MTopo ti = analyze(I);
    CHECK(ti.manifold && ti.genus == 0 && ti.F == 4 && ti.V == 2 && ti.E == 4 && I.quartics.empty() && near(volume(I), 16.0 / 3, 1e-9) && meshOk(I));  // four lunes between two points
    CHECK(analyze(U).closed && near(volume(U), 16 * PI - 16.0 / 3, 1e-9) && meshOk(U) && analyze(D).closed && near(volume(D), 8 * PI - 16.0 / 3, 1e-9) && meshOk(D));
    CHECK(sameTopo(boolean(D, I, Op::Union), toMixed(big)) && boolean(D, cx, Op::Intersection).faces.empty());
    MixedSolid H = drill(drill(B, big), cx), H2 = drill(drill(B, cx), big), H3 = boolean(B, U, Op::Difference);
    show("cross hole of equal diameters", H);
    CHECK(analyze(H).manifold && analyze(H).genus == 3 && near(volume(H), 216 - 12 * PI + 16.0 / 3, 1e-9) && meshOk(H) && sameTopo(H, H2) && sameTopo(H, H3));
    MixedSolid back = boolean(boolean(H, boolean(Bs, big, Op::Intersection), Op::Union), boolean(Bs, cx, Op::Intersection), Op::Union);
    CHECK(sameTopo(back, B) && back.cyls.empty() && near(volume(back), 216, 1e-9));
    // three of them through one point: every pair splits, so three directions are fine here
    MixedSolid T = boolean(I, cy, Op::Intersection), T2 = boolean(boolean(big, cy, Op::Intersection), cx, Op::Intersection);
    show("three equal cylinders: common part", T);
    CHECK(analyze(T).manifold && analyze(T).genus == 0 && analyze(T).F == 12 && near(volume(T), 8 * (2 - std::sqrt(2.0)), 1e-9) && meshOk(T) && sameTopo(T, T2));
    MixedSolid H5 = drill(H, cy), H6 = drill(drill(drill(B, cy), cx), big);
    show("three holes of equal diameter", H5);
    CHECK(analyze(H5).manifold && analyze(H5).genus == 5 && near(volume(H5), 216 - 18 * PI + 16 - 8 * (2 - std::sqrt(2.0)), 1e-9) && meshOk(H5) && sameTopo(H5, H6));
    // together with a real quartic: a thin hole parallel to one of the two, crossing the other
    CylinderSolid thin = cylAt(V3(q(0), q(1, 4), q(5, 4)), X * q(2), q(1, 9), q(-2), q(2));  // overlaps the hole it is parallel to
    MixedSolid K = drill(H, thin), K2 = drill(drill(drill(B, thin), cx), big);
    CHECK(analyze(K).closed && K.quartics.size() == 1 && sameTopo(K, K2) && near(volume(K), volume(K2), 1e-8) && meshOk(K) && boolean(K, thin, Op::Intersection).faces.empty());
    CHECK(near(volume(K) + volume(boolean(B, boolean(boolean(big, cx, Op::Union), thin, Op::Union), Op::Intersection)), 216, 1e-7));
    // oblique axes, axis vectors of different lengths (ratio 5 : 10), in a rotated frame; the angle is not a right angle
    for (int variant = 0; variant < 2; ++variant) {
      Mat M = variant ? rotation(0, q(1, 3)) * rotation(2, q(-2, 5)) : identity();
      auto mv = [&](const V3& v, bool point) { V3 o; for (int r = 0; r < 3; ++r) o[r] = M[r][0] * v[0] + M[r][1] * v[1] + M[r][2] * v[2] + (point ? M[r][3] : q(0)); return o; };
      V3 c0(q(1, 2), q(0), q(-1, 3)), a1(q(3), q(4), q(0)), a2(q(0), q(-6), q(8));
      CylinderSolid p1 = cylAt(mv(c0 + a1 * q(1, 2), true), mv(a1, false), q(9, 16), q(-1), q(1)), p2 = cylAt(mv(c0 - a2 * q(1, 4), true), mv(a2, false), q(9, 16), q(-1, 2), q(1, 2));
      MixedSolid I2 = boolean(p1, p2, Op::Intersection), U2 = boolean(p1, p2, Op::Union);
      // common part of two equal cylinders at angle t: 16 r^3 / (3 sin t); here cos t = -24/50
      const double sint = std::sqrt(1 - 0.48 * 0.48), r = 0.75;
      CHECK(analyze(I2).manifold && near(volume(I2), 16 * r * r * r / (3 * sint), 1e-9) && meshOk(I2) && analyze(U2).closed && near(volume(U2) + volume(I2), 2 * PI * r * r * 10, 1e-8) && meshOk(U2));
    }
  }
  {  // equal radii and meeting axes again, but the planes of the two ellipses are not rational (|a| : |b| is not): the pair is
     // then treated as one quartic curve with two double points, where the ellipses cross
    struct Dir { V3 a; double sint; } dirs[2] = {{V3(q(1), q(1), q(1)), std::sqrt(2.0 / 3)}, {V3(q(1), q(1), q(0)), 1.0}};
    for (const Dir& dd : dirs) {
      CylinderSolid c = cylAt(V3(q(0), q(0), q(0)) - dd.a, dd.a, q(1), q(-3), q(5));  // (base point away from the common point)
      MixedSolid I = boolean(big, c, Op::Intersection), U = boolean(big, c, Op::Union), D = boolean(big, c, Op::Difference);
      MTopo ti = analyze(I);
      CHECK(ti.manifold && ti.genus == 0 && ti.F == 4 && ti.V == 2 && ti.E == 4 && I.quartics.size() == 1 && near(volume(I), 16.0 / 3 / dd.sint, 1e-8) && meshOk(I));
      CHECK(analyze(U).closed && analyze(D).closed && meshOk(U) && meshOk(D) && near(volume(D) + volume(I), 8 * PI, 1e-8) && sameTopo(boolean(D, I, Op::Union), toMixed(big)));
      MixedSolid H = drill(drill(B, big), c), H2 = drill(drill(B, c), big), H3 = boolean(B, U, Op::Difference);
      if (dd.sint == 1.0) show("cross hole of equal diameters along a diagonal", H);
      CHECK(analyze(H).manifold && analyze(H).genus == 3 && meshOk(H) && sameTopo(H, H2) && sameTopo(H, H3) && near(volume(H) + volume(boolean(B, U, Op::Intersection)), 216, 1e-8));
      MixedSolid back = boolean(boolean(H, boolean(Bs, big, Op::Intersection), Op::Union), boolean(Bs, c, Op::Intersection), Op::Union);
      CHECK(sameTopo(back, B) && back.cyls.empty() && near(volume(back), 216, 1e-8));
    }
  }
  {  // cylinders that touch: from outside in one point (no curve at all), from inside (the curve has a double point, four arcs meet there)
    CylinderSolid ext = cylAt(V3(q(0), q(3, 2), q(0)), X, q(1, 4), q(-4), q(4)), inn = cylAt(V3(q(0), q(1, 2), q(0)), X, q(1, 4), q(-4), q(4));
    const double vb = 8 * PI, vt = 2 * PI;
    MixedSolid Ue = boolean(big, ext, Op::Union);
    CHECK(analyze(Ue).closed && Ue.quartics.empty() && near(volume(Ue), vb + vt, 1e-9) && meshOk(Ue) && boolean(big, ext, Op::Intersection).faces.empty() && sameTopo(boolean(big, ext, Op::Difference), toMixed(big)));
    MixedSolid D = boolean(big, inn, Op::Difference), I = boolean(big, inn, Op::Intersection), U = boolean(big, inn, Op::Union);
    show("thick - thin, touching from inside", D); show("thick & thin, touching from inside", I);
    CHECK(analyze(D).closed && analyze(I).manifold && analyze(U).closed && D.quartics.size() == 1 && analyze(I).V == 3 && analyze(I).E == 4 && meshOk(D) && meshOk(I) && meshOk(U));
    CHECK(near(volume(D) + volume(I), vb, 1e-8) && near(volume(U) + volume(I), vb + vt, 1e-8));
    CHECK(sameTopo(boolean(D, I, Op::Union), toMixed(big)) && boolean(D, inn, Op::Intersection).faces.empty() && sameTopo(boolean(U, inn, Op::Difference), D));
    for (const CylinderSolid& t : {ext, inn}) {  // in a block, in both orders, put back; with a face of the block through the point of contact
      MixedSolid H = drill(drill(B, big), t), H2 = drill(drill(B, t), big), H3 = boolean(B, boolean(big, t, Op::Union), Op::Difference);
      CHECK(analyze(H).closed && meshOk(H) && sameTopo(H, H2) && sameTopo(H, H3) && near(volume(H), volume(H2), 1e-8));
      MixedSolid back = boolean(boolean(H, boolean(Bs, big, Op::Intersection), Op::Union), boolean(Bs, t, Op::Intersection), Op::Union);
      CHECK(sameTopo(back, B) && back.cyls.empty() && near(volume(back), 216, 1e-8));
      MixedSolid Bx = toMixed(box(0, -3, -3, 3, 3, 3)), Hx = drill(drill(Bx, big), t), Hx2 = drill(drill(Bx, t), big);  // the face x = 0 contains the point of contact
      CHECK(analyze(Hx).closed && meshOk(Hx) && sameTopo(Hx, Hx2) && near(volume(Hx) + volume(boolean(Bx, boolean(big, t, Op::Union), Op::Intersection)), 108, 1e-8));
    }
    MixedSolid three = drill(drill(drill(B, big), small), cylAt(O, Y, q(1, 9), q(-4), q(4)));  // a third direction (more of this in testTripleKnown)
    CHECK(analyze(three).closed && analyze(three).genus == 5 && meshOk(three));
  }
  {  // decisions that depend on 1e-30: a side hole that just reaches the bore or just misses it
    Q eps = q(1); for (int i = 0; i < 30; ++i) eps = eps * q(1, 10);
    MixedSolid in = drill(drill(B, big), cylAt(V3(q(0), q(3, 2) - eps, q(0)), X, q(1, 4), q(-4), q(4)));
    MixedSolid out = drill(drill(B, big), cylAt(V3(q(0), q(3, 2) + eps, q(0)), X, q(1, 4), q(-4), q(4)));
    CHECK(analyze(in).closed && in.quartics.size() == 1 && out.quartics.empty() && analyze(out).genus == 2 && analyze(in).genus == 3);
  }
}

// Equal radii with axes through one point, in two or three directions: the curves are ellipses in bisecting planes.
static void testEqualRandom() {
  std::printf("[cylinders of equal radius through one point: random configurations in rotated frames, checked against the polygonal kernel]\n");
  std::mt19937 rng(EQUAL_SEED);
  std::uniform_int_distribution<int> num(-7, 7), den(1, 8), pc(-2, 2), pr(0, 2), hh(3, 8), sh(-3, 3);
  const Q r2s[3] = {q(1, 4), q(9, 16), q(1)}; int done = 0, three = 0; double worst = 0;
  auto t0 = std::chrono::steady_clock::now();
  for (int it = 0; it < EQUAL_N; ++it) {
    bool grid = it % 2 == 0;
    Mat M = grid ? identity() : rotation(0, q(num(rng), den(rng))) * rotation(1, q(num(rng), den(rng))) * rotation(2, q(num(rng), den(rng)));
    Solid A = transformed(box(-3, -2, -2, 3, 2, 2), M);
    const Mat turn[3] = {identity(), rotation(1, q(1)), rotation(0, q(1))};  // axes along z, x, y of the frame
    const int n = 2 + (it / 2) % 2; three += n == 3;
    Q px = q(pc(rng), 2), py = q(pc(rng), 2), pz = q(pc(rng), 2), r2 = r2s[pr(rng)];
    std::vector<CylinderSolid> Bc; std::vector<Solid> Pin, Pout;
    for (int i = 0; i < n; ++i) {
      Q h0 = q(-hh(rng), 2), h1 = q(hh(rng), 2), sc = q(i == 1 ? -2 : 1), slide = q(sh(rng), 2);  // base point anywhere on the axis, axis vectors of lengths 1 and 2
      if (i == 0 && it % 4 == 0) h1 = q(0);  // a cylinder that ends at the common point
      Mat T = M * translation(px, py, pz) * turn[i];
      V3 c, a;
      for (int r = 0; r < 3; ++r) { a[r] = T[r][2] * sc; c[r] = T[r][3] + T[r][2] * slide; }
      Bc.push_back(CylinderSolid{Cylinder{c, a, r2}, sc.sign() > 0 ? (h0 - slide) / sc : (h1 - slide) / sc, sc.sign() > 0 ? (h1 - slide) / sc : (h0 - slide) / sc});
      const int N = 32; double rad = std::sqrt(r2.toDouble());
      Pin.push_back(transformed(makeNgonPrism(N, rad, h0, h1, 0.123 + 0.071 * i), T)); Pout.push_back(transformed(makeNgonPrism(N, rad / std::cos(PI / N), h0, h1, 0.123 + 0.071 * i), T));
    }
    MixedSolid MA = toMixed(A), R = MA, Rrev = MA, UB = toMixed(Bc[0]), IB = toMixed(Bc[0]);
    for (int i = 1; i < n; ++i) { UB = boolean(UB, Bc[i], Op::Union); IB = boolean(IB, Bc[i], Op::Intersection); }
    ++done;
    for (int i = 0; i < n; ++i) R = drill(R, Bc[i]);
    for (int i = n; i-- > 0;) Rrev = drill(Rrev, Bc[i]);
    MixedSolid I = boolean(MA, UB, Op::Intersection), R2 = boolean(MA, UB, Op::Difference);
    const double va = volume(A).toDouble();
    CHECK(analyze(R).closed && analyze(I).closed && analyze(UB).closed && UB.quartics.empty());
    CHECK(meshOk(R) && (I.faces.empty() || meshOk(I)) && meshOk(UB) && (IB.faces.empty() || meshOk(IB)));
    CHECK(sameTopo(R, Rrev) && near(volume(R), volume(Rrev), 1e-7) && sameTopo(R, R2));
    CHECK(near(volume(R) + volume(I), va, 1e-7));
    for (int i = 0; i < n; ++i) CHECK(boolean(R, Bc[i], Op::Intersection).faces.empty());
    { MixedSolid back = boolean(R, I, Op::Union); MTopo tb = analyze(back), ta = analyze(boolean(MA, MA, Op::Union));
      CHECK(tb.V == ta.V && tb.E == ta.E && tb.F == ta.F && tb.closedCurves == 0 && back.cyls.empty() && near(volume(back), va, 1e-7)); }
    Solid lo = A, hi = A, ulo = Pin[0], uhi = Pout[0], ilo = Pin[0], ihi = Pout[0];
    for (int i = 0; i < n; ++i) { lo = boolean(lo, Pout[i], Op::Difference); hi = boolean(hi, Pin[i], Op::Difference); }
    for (int i = 1; i < n; ++i) { ulo = boolean(ulo, Pin[i], Op::Union); uhi = boolean(uhi, Pout[i], Op::Union); ilo = boolean(ilo, Pin[i], Op::Intersection); ihi = boolean(ihi, Pout[i], Op::Intersection); }
    double vlo = volume(lo).toDouble(), vhi = volume(hi).toDouble();
    CHECK(volume(R) >= vlo - 1e-9 && volume(R) <= vhi + 1e-9);
    CHECK(volume(UB) >= volume(ulo).toDouble() - 1e-9 && volume(UB) <= volume(uhi).toDouble() + 1e-9);
    CHECK(volume(IB) >= volume(ilo).toDouble() - 1e-9 && volume(IB) <= volume(ihi).toDouble() + 1e-9);
    worst = std::max(worst, vhi - vlo);
  }
  double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
  std::printf("  %d configurations (%d with three directions), widest volume bracket %.4f  (%.0f ms)\n", done, three, worst, ms);
}

// ---- a sphere and a cylinder that cross (M4, sixth step): the same kind of curve, now also on the sphere
static void testSphCylKnown() {
  std::printf("[sphere x cylinder: known and degenerate configurations]\n");
  V3 X(q(1), q(0), q(0)), Y(q(0), q(1), q(0)), Z(q(0), q(0), q(1)), O(q(0), q(0), q(0));
  const double vball = 4 * PI / 3;
  {  // a hole through the centre of a ball (napkin ring): the volume depends on the height only, 4/3 pi h^3
    BallSolid b = ball(q(0), q(0), q(0), q(25, 16)); CylinderSolid c = cylAt(O, Z, q(9, 16), q(-3), q(3));  // half height 1
    MixedSolid D = boolean(b, c, Op::Difference), I = boolean(b, c, Op::Intersection), U = boolean(b, c, Op::Union), E = boolean(c, b, Op::Difference);
    show("ball - hole through the centre", D); show("ball & cylinder", I); show("ball + cylinder", U);
    MTopo td = analyze(D);
    CHECK(td.manifold && td.genus == 1 && td.F == 2 && D.quartics.empty() && near(volume(D), vball, 1e-8) && meshOk(D));  // the rims lie in rational planes: plain circles
    CHECK(analyze(I).manifold && analyze(I).F == 3 && near(volume(I), vball * 125 / 64 - vball, 1e-8) && meshOk(I));
    CHECK(analyze(U).manifold && near(volume(U), PI * 9 / 16 * 6 + vball, 1e-8) && meshOk(U) && analyze(E).S == 2 && near(volume(E) + volume(I), PI * 9 / 16 * 6, 1e-8) && meshOk(E));
    CHECK(sameTopo(boolean(D, I, Op::Union), toMixed(b)) && boolean(D, c, Op::Intersection).faces.empty());
    BallSolid b1 = ball(q(1, 3), q(0), q(-1, 2), q(1)); CylinderSolid c1 = cylAt(V3(q(1, 3), q(0), q(5)), Z * q(-2), q(1, 4), q(-4), q(4));  // half height sqrt(3)/2, an irrational number
    MixedSolid D1 = boolean(b1, c1, Op::Difference);
    CHECK(analyze(D1).manifold && analyze(D1).genus == 1 && D1.quartics.size() == 1 && near(volume(D1), vball * std::pow(0.75, 1.5), 1e-8) && meshOk(D1));  // here the rims are at an irrational height
    // faces of other solids exactly in the planes of the rims
    MixedSolid S = toMixed(box(-2, -2, -1, 2, 2, 1)), Es = boolean(D, S, Op::Intersection), F = boolean(S, D, Op::Difference);
    CHECK(sameTopo(Es, D) && analyze(F).manifold && analyze(F).genus == 1 && near(volume(F), 32 - vball, 1e-8) && meshOk(F));
    MixedSolid G = boolean(boolean(S, b, Op::Union), c, Op::Difference), G2 = boolean(boolean(S, c, Op::Difference), boolean(b, c, Op::Difference), Op::Union);
    show("slab + ball - hole, slab faces at the rims", G);
    CHECK(analyze(G).manifold && analyze(G).genus == 1 && meshOk(G) && sameTopo(G, G2) && near(volume(G), 32 - PI * 9 / 16 * 2, 1e-8));
    MixedSolid H = boolean(toMixed(box(-2, -2, -3, 2, 2, 1)), U, Op::Difference);
    CHECK(analyze(H).manifold && analyze(H).genus == 1 && meshOk(H) && near(volume(H) + volume(boolean(toMixed(box(-2, -2, -3, 2, 2, 1)), U, Op::Intersection)), 64, 1e-8));
  }
  {  // off the centre: the curve has folds on the cylinder; a hole that leaves the ball through its side
    BallSolid b = ball(q(0), q(0), q(0), q(1));
    for (int variant = 0; variant < 3; ++variant) {
      CylinderSolid c = variant == 0 ? cylAt(V3(q(3, 4), q(1, 5), q(0)), Z, q(1, 4), q(-3), q(3))                 // cuts a notch out of the side
                      : variant == 1 ? cylAt(V3(q(1, 4), q(0), q(0)), Z, q(1, 4), q(-3), q(3))                    // inside the ball, off centre
                                     : cylAt(V3(q(1, 5), q(1, 3), q(1, 4)), V3(q(2), q(-1), q(2)), q(1, 9), q(0), q(3));  // oblique, ends inside the ball
      MixedSolid D = boolean(b, c, Op::Difference), I = boolean(b, c, Op::Intersection), U = boolean(b, c, Op::Union);
      if (variant == 0) show("ball - cylinder at its side", D);
      CHECK(analyze(D).manifold && analyze(I).manifold && analyze(U).manifold && meshOk(D) && meshOk(I) && meshOk(U));
      CHECK(near(volume(D) + volume(I), vball, 1e-8) && near(volume(U) + volume(I), vball + volume(toMixed(c)), 1e-8));
      CHECK(sameTopo(boolean(D, I, Op::Union), toMixed(b)) && boolean(D, c, Op::Intersection).faces.empty() && sameTopo(boolean(U, c, Op::Difference), D));
    }
  }
  {  // a ball on a block, drilled: the top plane of the block passes through the centre (a circle through the poles of the sweep)
    MixedSolid B = toMixed(box(-2, -2, -2, 2, 2, 0)); BallSolid b = ball(q(0), q(0), q(0), q(25, 16)); CylinderSolid c = cylAt(V3(q(1, 4), q(0), q(0)), Z, q(1, 4), q(-3), q(3));
    MixedSolid K = boolean(B, b, Op::Union), H = boolean(K, c, Op::Difference);
    MixedSolid H2 = boolean(boolean(B, c, Op::Difference), boolean(b, c, Op::Difference), Op::Union), H3 = boolean(boolean(boolean(B, c, Op::Difference), b, Op::Union), c, Op::Difference);
    show("dome on a block, drilled", H);
    CHECK(analyze(H).manifold && analyze(H).genus == 1 && meshOk(H) && sameTopo(H, H2) && sameTopo(H, H3) && near(volume(H), volume(H2), 1e-8));
    MixedSolid back = boolean(H, boolean(K, c, Op::Intersection), Op::Union);
    CHECK(sameTopo(back, K) && back.cyls.empty() && back.quartics.empty() && near(volume(back), volume(K), 1e-8));
  }
  {  // two parallel holes that overlap, through one ball; two balls that meet, with one hole through both
    BallSolid b = ball(q(0), q(0), q(0), q(4)); CylinderSolid c1 = cylAt(V3(q(1, 2), q(0), q(0)), Z, q(1, 4), q(-3), q(3)), c2 = cylAt(V3(q(-1, 4), q(1, 3), q(0)), Z * q(2), q(1, 4), q(-3), q(3));
    MixedSolid D = boolean(boolean(b, c1, Op::Difference), c2, Op::Difference), D2 = boolean(boolean(b, c2, Op::Difference), c1, Op::Difference), D3 = boolean(b, boolean(c1, c2, Op::Union), Op::Difference);
    show("ball - two overlapping holes", D);
    CHECK(analyze(D).manifold && meshOk(D) && sameTopo(D, D2) && sameTopo(D, D3) && near(volume(D) + volume(boolean(b, boolean(c1, c2, Op::Union), Op::Intersection)), 8 * vball, 1e-7));
    BallSolid b1 = ball(q(0), q(0), q(0), q(1)), b2 = ball(q(1), q(0), q(0), q(1)); CylinderSolid c = cylAt(V3(q(0), q(1, 4), q(1, 5)), X, q(1, 9), q(-3), q(3));
    MixedSolid K = boolean(b1, b2, Op::Union), H = boolean(K, c, Op::Difference), H2 = boolean(boolean(b1, c, Op::Difference), boolean(b2, c, Op::Difference), Op::Union);
    show("two balls - one hole", H);
    CHECK(analyze(H).manifold && analyze(H).genus == 1 && meshOk(H) && sameTopo(H, H2) && near(volume(H) + volume(boolean(K, c, Op::Intersection)), volume(K), 1e-8));
  }
  {  // inside a block: planes cut the curve; an oblique hole
    MixedSolid B = toMixed(box(-2, -2, -2, 2, 2, 2)); BallSolid b = ball(q(0), q(0), q(0), q(5)); CylinderSolid c = cylAt(V3(q(1, 2), q(1, 3), q(0)), V3(q(1), q(2), q(2)), q(1, 4), q(-3), q(3));
    MixedSolid K = boolean(B, b, Op::Intersection), H = boolean(K, c, Op::Difference), H2 = boolean(boolean(B, c, Op::Difference), boolean(b, c, Op::Difference), Op::Intersection);
    show("rounded block - oblique hole", H);
    CHECK(analyze(H).manifold && meshOk(H) && sameTopo(H, H2) && near(volume(H) + volume(boolean(K, c, Op::Intersection)), volume(K), 1e-8));
    MixedSolid P = drill(drill(B, cylAt(O, Z, q(1), q(-3), q(3))), cylAt(O, X, q(1), q(-3), q(3)));  // a cross hole of equal diameters ...
    MixedSolid Pb = boolean(P, ball(q(0), q(0), q(5, 2), q(1, 4)), Op::Difference);                  // ... and a dimple that meets one of the two holes only
    CHECK(analyze(Pb).closed && meshOk(Pb) && near(volume(Pb) + volume(boolean(P, ball(q(0), q(0), q(5, 2), q(1, 4)), Op::Intersection)), volume(P), 1e-8));
  }
  {  // rounded ends: a ball with its centre on the axis of a cylinder of the same radius touches it along a circle
    BallSolid b = ball(q(0), q(0), q(0), q(1)), b3 = ball(q(0), q(0), q(3), q(1)); CylinderSolid c = cylAt(O, Z, q(1), q(0), q(3)), c2 = cylAt(O, Z, q(1), q(-1), q(3));
    MixedSolid U = boolean(c, b, Op::Union), U2 = boolean(c2, b, Op::Union), I = boolean(c, b, Op::Intersection), D = boolean(c2, b, Op::Difference);
    show("rod with a round end", U);
    CHECK(analyze(U).manifold && analyze(U).F == 3 && U.quartics.empty() && near(volume(U), 3 * PI + 2 * PI / 3, 1e-9) && meshOk(U));
    CHECK(sameTopo(U2, toMixed(c2)) && near(volume(I), 2 * PI / 3, 1e-9) && meshOk(I) && analyze(D).manifold && near(volume(D), 4 * PI - vball, 1e-9) && meshOk(D));
    MixedSolid cap = boolean(U, b3, Op::Union);
    show("capsule", cap);
    CHECK(analyze(cap).manifold && analyze(cap).F == 3 && near(volume(cap), 3 * PI + vball, 1e-9) && meshOk(cap) && sameTopo(cap, boolean(boolean(b3, c, Op::Union), b, Op::Union)));
    MixedSolid B = toMixed(box(-3, -3, -1, 3, 3, 4)), H = boolean(B, cap, Op::Difference), H2 = boolean(boolean(boolean(B, c, Op::Difference), b, Op::Difference), b3, Op::Difference);
    show("capsule-shaped cavity in a block", H);
    CHECK(analyze(H).manifold && near(volume(H), 180 - 3 * PI - vball, 1e-8) && meshOk(H) && sameTopo(H, H2) && sameTopo(boolean(H, boolean(B, cap, Op::Intersection), Op::Union), B));
    MixedSolid blind = boolean(toMixed(box(-3, -3, -3, 3, 3, 3)), boolean(cylAt(O, Z, q(1), q(0), q(4)), b, Op::Union), Op::Difference);
    show("blind hole with a round bottom", blind);
    CHECK(analyze(blind).manifold && analyze(blind).genus == 0 && near(volume(blind), 216 - 3 * PI - 2 * PI / 3, 1e-8) && meshOk(blind));
    // a side hole into the round bottom: a real curve between the hole and the sphere, next to the touching circle
    MixedSolid side = drill(blind, cylAt(V3(q(0), q(0), q(-1, 2)), Z * q(1), q(1, 16), q(-4), q(0)));
    CHECK(analyze(side).closed && side.quartics.size() == 1 && meshOk(side) && near(volume(side), volume(blind) - PI / 16 * 2.5 + 0, 2e-2));
  }
  {  // decisions that depend on 1e-30: a hole that just cuts the ball or just misses it
    Q eps = q(1); for (int i = 0; i < 30; ++i) eps = eps * q(1, 10);
    BallSolid b = ball(q(0), q(0), q(0), q(1));
    MixedSolid in = boolean(b, cylAt(V3(q(3, 2) - eps, q(0), q(0)), Z, q(1, 4), q(-3), q(3)), Op::Difference), out = boolean(b, cylAt(V3(q(3, 2) + eps, q(0), q(0)), Z, q(1, 4), q(-3), q(3)), Op::Difference);
    CHECK(analyze(in).closed && in.quartics.size() == 1 && out.quartics.empty() && out.cyls.empty() && near(volume(out), vball, 1e-9) && near(volume(in), vball, 1e-9));
  }
  {  // touching in one point: from inside (Viviani's curve, with a double point), from outside, a ball inside a hole
    BallSolid b = ball(q(0), q(0), q(0), q(1));
    for (int variant = 0; variant < 2; ++variant) {
      CylinderSolid c = variant ? cylAt(V3(q(3, 10), q(2, 5), q(1)), Z * q(-1), q(1, 4), q(-3), q(3)) : cylAt(V3(q(1, 2), q(0), q(0)), Z, q(1, 4), q(-3), q(3));
      MixedSolid D = boolean(b, c, Op::Difference), I = boolean(b, c, Op::Intersection), U = boolean(b, c, Op::Union);
      if (!variant) { show("ball - cylinder through its centre line and its skin (Viviani)", D); show("the common part (Viviani)", I); }
      // the common part of a ball of radius 2a and a cylinder of radius a through its centre: 16/9 (3 pi - 4) a^3
      CHECK(analyze(D).closed && analyze(I).manifold && analyze(U).closed && near(volume(I), 16.0 / 9 * (3 * PI - 4) / 8, 1e-8) && near(volume(D) + volume(I), vball, 1e-8) && near(volume(U) + volume(I), vball + 1.5 * PI, 1e-8));
      CHECK(meshOk(D) && meshOk(I) && meshOk(U) && sameTopo(boolean(D, I, Op::Union), toMixed(b)) && boolean(D, c, Op::Intersection).faces.empty());
      MixedSolid Bk = toMixed(box(-2, -2, -2, 2, 2, 0)), K = boolean(Bk, b, Op::Union), H = boolean(K, c, Op::Difference), H2 = boolean(boolean(Bk, c, Op::Difference), boolean(b, c, Op::Difference), Op::Union);
      CHECK(analyze(H).closed && meshOk(H) && sameTopo(H, H2) && near(volume(H) + volume(boolean(K, c, Op::Intersection)), volume(K), 1e-8));  // (the top of the block passes through the double point)
    }
    CylinderSolid ce = cylAt(V3(q(3, 2), q(0), q(0)), Z, q(1, 4), q(-3), q(3)), ch = cylAt(V3(q(1, 2), q(0), q(0)), Z, q(9, 4), q(-3), q(3));
    MixedSolid Ue = boolean(b, ce, Op::Union), Dh = boolean(ch, b, Op::Difference);
    CHECK(analyze(Ue).closed && Ue.quartics.empty() && near(volume(Ue), vball + 1.5 * PI, 1e-9) && meshOk(Ue) && boolean(b, ce, Op::Intersection).faces.empty());
    CHECK(analyze(Dh).closed && Dh.quartics.empty() && near(volume(Dh), 6 * PI * 9 / 4 - vball, 1e-9) && meshOk(Dh) && sameTopo(boolean(ch, b, Op::Union), toMixed(ch)));  // a ball inside a rod, touching its skin
  }
}

// ---- three surfaces that cross each other pairwise: their common points have degree up to eight
static void testTripleKnown() {
  std::printf("[three crossing surfaces: known and degenerate configurations]\n");
  V3 X(q(1), q(0), q(0)), Y(q(0), q(1), q(0)), Z(q(0), q(0), q(1)), O(q(0), q(0), q(0));
  MixedSolid B = toMixed(box(-2, -2, -2, 2, 2, 2));
  auto all3 = [&](const std::vector<MixedSolid>& T, const char* name) {  // every order gives the same; put back; inclusion - exclusion
    MixedSolid U = T[0], I = T[0], H = B, Hr = B;
    for (size_t i = 1; i < T.size(); ++i) { U = boolean(U, T[i], Op::Union); I = boolean(I, T[i], Op::Intersection); }
    for (size_t i = 0; i < T.size(); ++i) H = boolean(H, T[i], Op::Difference);
    for (size_t i = T.size(); i-- > 0;) Hr = boolean(Hr, T[i], Op::Difference);
    MixedSolid H2 = boolean(B, U, Op::Difference), In = boolean(B, U, Op::Intersection);
    if (name) show(name, H);
    CHECK(analyze(U).closed && analyze(H).closed && (I.faces.empty() || analyze(I).closed) && meshOk(U) && meshOk(H) && (I.faces.empty() || meshOk(I)));
    CHECK(sameTopo(H, Hr) && sameTopo(H, H2) && near(volume(H), volume(Hr), 1e-7) && near(volume(H) + volume(In), 64, 1e-7));
    MixedSolid back = boolean(H, In, Op::Union);
    CHECK(sameTopo(back, B) && back.cyls.empty() && back.sphs.empty() && near(volume(back), 64, 1e-7));
    if (T.size() == 3) {  // |A u B u C| = sum - pairwise + triple
      double sum = 0, pairs = 0;
      for (size_t i = 0; i < 3; ++i) { sum += volume(T[i]); pairs += volume(boolean(T[i], T[(i + 1) % 3], Op::Intersection)); }
      CHECK(near(volume(U), sum - pairs + volume(I), 1e-6));
    }
    for (const MixedSolid& t : T) CHECK(boolean(H, t, Op::Intersection).faces.empty());
    return H;
  };
  auto cyl = [&](V3 c, V3 a, Q r2) { return toMixed(cylAt(c, a, r2, q(-3), q(3))); };
  {  // three holes of different diameters through one point (the symmetric case: the common points come in mirror pairs)
    MixedSolid H = all3({cyl(O, Z, q(1)), cyl(O, X, q(9, 16)), cyl(O, Y, q(1, 2))}, "three holes of different diameters through one point");
    CHECK(analyze(H).genus == 5);
    all3({cyl(O, Z, q(1)), cyl(O, X, q(9, 16)), cyl(O, Y, q(1, 16))}, nullptr);  // the thin one passes inside the crossing of the other two
    all3({cyl(O, Z, q(1)), cyl(O, X * q(2), q(1)), cyl(O, Y, q(1, 4))}, nullptr);  // two of equal diameter (two ellipses) and a thinner third
  }
  {  // general position; two axes that meet and a third that passes by; a third that touches one of the others
    all3({cyl(O, Z, q(1)), cyl(V3(q(0), q(1, 5), q(1, 7)), X, q(9, 16)), cyl(V3(q(1, 3), q(0), q(-1, 4)), Y, q(1, 2))}, "three holes in general position");
    all3({cyl(O, Z, q(1)), cyl(O, X, q(1, 4)), cyl(V3(q(1, 2), q(0), q(1, 4)), Y, q(1, 4))}, nullptr);
    all3({cyl(O, Z, q(1)), cyl(V3(q(0), q(1, 2), q(0)), X, q(1, 4)), cyl(V3(q(0), q(0), q(1, 3)), Y, q(1, 4))}, nullptr);  // the first two touch from inside
    all3({cyl(O, Z, q(1)), cyl(O, V3(q(1), q(1), q(0)), q(1, 4)), cyl(O, V3(q(1), q(0), q(2)), q(9, 16))}, nullptr);        // oblique directions
  }
  {  // a ball with holes in two and in three directions; a hole that crosses the ball and another hole
    MixedSolid b = toMixed(ball(q(0), q(0), q(0), q(4)));
    MixedSolid D = boolean(boolean(b, cyl(O, Z, q(1)), Op::Difference), cyl(O, X, q(9, 16)), Op::Difference), D2 = boolean(boolean(b, cyl(O, X, q(9, 16)), Op::Difference), cyl(O, Z, q(1)), Op::Difference);
    show("ball with a cross hole", D);
    CHECK(analyze(D).manifold && analyze(D).genus == 3 && meshOk(D) && sameTopo(D, D2) && near(volume(D) + volume(boolean(b, boolean(cyl(O, Z, q(1)), cyl(O, X, q(9, 16)), Op::Union), Op::Intersection)), 32 * PI / 3, 1e-7));
    all3({toMixed(ball(q(0), q(0), q(0), q(9, 4))), cyl(O, Z, q(1)), cyl(O, X, q(9, 16))}, "block - ball - cross hole");
    all3({toMixed(ball(q(1, 4), q(0), q(1, 5), q(9, 4))), cyl(V3(q(0), q(1, 3), q(0)), Z, q(1, 4)), cyl(V3(q(0), q(0), q(1, 2)), X, q(9, 16)), cyl(V3(q(1, 2), q(0), q(0)), Y, q(1, 4))}, nullptr);
    all3({toMixed(ball(q(0), q(0), q(3, 2), q(1))), cyl(O, Z, q(1, 4)), cyl(O, X, q(9, 16))}, nullptr);  // the ball crosses one hole; that hole crosses the other
  }
}

static void testTripleRandom() {
  std::printf("[three crossing surfaces: random configurations in rotated frames, checked against the polygonal kernel]\n");
  std::mt19937 rng(TRIPLE_SEED);
  std::uniform_int_distribution<int> num(-7, 7), den(1, 8), pc(-2, 2), pr(0, 3), hh(4, 8);
  const Q r2s[4] = {q(1, 4), q(9, 16), q(1), q(1, 2)}; int done = 0, withBall = 0, refused = 0; double worst = 0;
  auto t0 = std::chrono::steady_clock::now();
  for (int it = 0; done < TRIPLE_N && it < 20 * TRIPLE_N; ++it) {
    bool grid = it % 2 == 0;
    Mat M = grid ? identity() : rotation(0, q(num(rng), den(rng))) * rotation(1, q(num(rng), den(rng))) * rotation(2, q(num(rng), den(rng)));
    Solid A = transformed(box(-3, -2, -2, 3, 2, 2), M);
    const Mat turn[3] = {identity(), rotation(1, q(1)), rotation(0, q(1))};  // axes along z, x, y of the frame
    const bool hasBall = it % 3 == 1; const int nc = hasBall ? 2 : 3;
    std::vector<MixedSolid> T; std::vector<Solid> Pin, Pout;
    for (int i = 0; i < nc; ++i) {
      Q cx = q(pc(rng), 4), cy = q(pc(rng), 4), cz = q(pc(rng), 4), r2 = r2s[pr(rng)], h0 = q(-hh(rng), 2), h1 = q(hh(rng), 2);
      if (it % 4 == 0) { cx = q(0); cy = q(0); cz = q(0); }  // all axes through one point
      Mat TT = M * translation(cx, cy, cz) * turn[i]; V3 c, a;
      for (int r = 0; r < 3; ++r) { c[r] = TT[r][3]; a[r] = TT[r][2]; }
      T.push_back(toMixed(CylinderSolid{Cylinder{c, a, r2}, h0, h1}));
      const int N = 32; double rad = std::sqrt(r2.toDouble());
      Pin.push_back(transformed(makeNgonPrism(N, rad, h0, h1, 0.123 + 0.071 * i), TT)); Pout.push_back(transformed(makeNgonPrism(N, rad / std::cos(PI / N), h0, h1, 0.123 + 0.071 * i), TT));
    }
    if (hasBall) {
      Q x = q(pc(rng), 4), y = q(pc(rng), 4), z = q(pc(rng), 4), r2 = q(9, 4); V3 c;
      for (int k = 0; k < 3; ++k) c[k] = M[k][0] * x + M[k][1] * y + M[k][2] * z;
      T.push_back(toMixed(BallSolid{Sphere{c, r2}}));
      auto bb = ballBracket(M, x, y, z, 1.5); Pin.push_back(bb.first); Pout.push_back(bb.second);
    }
    const int n = (int)T.size();
    MixedSolid MA = toMixed(A), R = MA, Rrev = MA, UB = T[0];
    try { for (int i = 1; i < n; ++i) UB = boolean(UB, T[i], Op::Union); }
    catch (const BoolError& e) { CHECK(e.stage == "unsupported"); ++refused; continue; }
    ++done; withBall += hasBall;
    for (int i = 0; i < n; ++i) R = boolean(R, T[i], Op::Difference);
    for (int i = n; i-- > 0;) Rrev = boolean(Rrev, T[i], Op::Difference);
    MixedSolid I = boolean(MA, UB, Op::Intersection), R2 = boolean(MA, UB, Op::Difference);
    const double va = volume(A).toDouble();
    CHECK(analyze(R).closed && analyze(I).closed && analyze(UB).closed);
    CHECK((R.faces.empty() || meshOk(R)) && (I.faces.empty() || meshOk(I)) && meshOk(UB));
    CHECK(sameTopo(R, Rrev) && near(volume(R), volume(Rrev), 1e-7) && sameTopo(R, R2) && near(volume(R) + volume(I), va, 1e-7));
    for (int i = 0; i < n; ++i) CHECK(boolean(R, T[i], Op::Intersection).faces.empty());
    { MixedSolid back = boolean(R, I, Op::Union); MTopo tb = analyze(back), ta = analyze(boolean(MA, MA, Op::Union));
      CHECK(tb.V == ta.V && tb.E == ta.E && tb.F == ta.F && tb.closedCurves == 0 && back.cyls.empty() && back.sphs.empty() && near(volume(back), va, 1e-7)); }
    Solid lo = A, hi = A, ulo = Pin[0], uhi = Pout[0];
    for (int i = 0; i < n; ++i) { lo = boolean(lo, Pout[i], Op::Difference); hi = boolean(hi, Pin[i], Op::Difference); }
    for (int i = 1; i < n; ++i) { ulo = boolean(ulo, Pin[i], Op::Union); uhi = boolean(uhi, Pout[i], Op::Union); }
    double vlo = volume(lo).toDouble(), vhi = volume(hi).toDouble();
    CHECK(volume(R) >= vlo - 1e-9 && volume(R) <= vhi + 1e-9);
    CHECK(volume(UB) >= volume(ulo).toDouble() - 1e-9 && volume(UB) <= volume(uhi).toDouble() + 1e-9);
    worst = std::max(worst, vhi - vlo);
  }
  CHECK(done == TRIPLE_N);
  double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
  std::printf("  %d configurations (%d with a ball and two cylinders; %d more were refused), widest volume bracket %.4f  (%.0f ms)\n", done, withBall, refused, worst, ms);
}

static void testSphCylRandom() {
  std::printf("[sphere x cylinder: random configurations in rotated frames, checked against the polygonal kernel]\n");
  std::mt19937 rng(SPHCYL_SEED);
  std::uniform_int_distribution<int> num(-7, 7), den(1, 8), pc(-4, 4), pr(0, 3), hh(2, 8), br(0, 3);
  const Q r2s[4] = {q(1, 4), q(9, 16), q(1), q(25, 16)}, R2s[4] = {q(1), q(25, 16), q(4), q(2)}; int done = 0, refused = 0, crossing = 0, rounds = 0; double worst = 0;
  auto t0 = std::chrono::steady_clock::now();
  for (int it = 0; done < SPHCYL_N && it < 40 * SPHCYL_N; ++it) {
    bool grid = it % 2 == 0;
    Mat M = grid ? identity() : rotation(0, q(num(rng), den(rng))) * rotation(1, q(num(rng), den(rng))) * rotation(2, q(num(rng), den(rng)));
    Solid A = transformed(box(-3, -2, -2, 3, 2, 2), M);
    const int nb = 1 + (it / 2) % 2, nc = 1 + (it / 4) % 2;  // balls, parallel cylinders
    std::vector<MixedSolid> T; std::vector<Solid> Pin, Pout;
    const Mat turn = it % 3 == 0 ? identity() : rotation(1, q(1));
    struct CP { Q cx, cy, cz, r2, h0, h1; }; std::vector<CP> cps;
    for (int i = 0; i < nc; ++i) cps.push_back(CP{q(pc(rng), 2), q(pc(rng), 2), q(pc(rng), 2), r2s[pr(rng)], q(-hh(rng), 2), q(hh(rng), 2)});
    const bool round = it % 5 == 4; rounds += round;  // the first ball is a rounded end of the first cylinder: same radius, centre at the end of the axis
    for (int i = 0; i < nb; ++i) {
      Q x = q(pc(rng), 2), y = q(pc(rng), 2), z = q(pc(rng), 2), r2 = R2s[br(rng)]; V3 c;
      if (round && i == 0) { const CP& cp = cps[0]; x = cp.cx + turn[0][2] * cp.h1; y = cp.cy + turn[1][2] * cp.h1; z = cp.cz + turn[2][2] * cp.h1; r2 = cp.r2; }
      for (int k = 0; k < 3; ++k) c[k] = M[k][0] * x + M[k][1] * y + M[k][2] * z;
      T.push_back(toMixed(BallSolid{Sphere{c, r2}}));
      auto bb = ballBracket(M, x, y, z, std::sqrt(r2.toDouble())); Pin.push_back(bb.first); Pout.push_back(bb.second);
    }
    for (int i = 0; i < nc; ++i) {
      const Q cx = cps[i].cx, cy = cps[i].cy, cz = cps[i].cz, r2 = cps[i].r2, h0 = cps[i].h0, h1 = cps[i].h1;
      Mat TT = M * translation(cx, cy, cz) * turn; V3 c, a; Q sc = q(i % 2 ? -2 : 1);
      for (int r = 0; r < 3; ++r) { c[r] = TT[r][3]; a[r] = TT[r][2] * sc; }
      T.push_back(toMixed(CylinderSolid{Cylinder{c, a, r2}, i % 2 ? h1 / sc : h0 / sc, i % 2 ? h0 / sc : h1 / sc}));
      const int N = 32; double rad = std::sqrt(r2.toDouble());
      Pin.push_back(transformed(makeNgonPrism(N, rad, h0, h1, 0.123 + 0.071 * i), TT)); Pout.push_back(transformed(makeNgonPrism(N, rad / std::cos(PI / N), h0, h1, 0.123 + 0.071 * i), TT));
    }
    const int n = (int)T.size();
    MixedSolid MA = toMixed(A), R = MA, Rrev = MA, UB = T[0];
    try { for (int i = 1; i < n; ++i) UB = boolean(UB, T[i], Op::Union); }
    catch (const BoolError& e) { CHECK(e.stage == "unsupported"); ++refused; continue; }  // a sphere and a cylinder that touch
    ++done; crossing += !UB.quartics.empty();
    for (int i = 0; i < n; ++i) R = boolean(R, T[i], Op::Difference);
    for (int i = n; i-- > 0;) Rrev = boolean(Rrev, T[i], Op::Difference);
    MixedSolid I = boolean(MA, UB, Op::Intersection), R2 = boolean(MA, UB, Op::Difference);
    const double va = volume(A).toDouble();
    CHECK(analyze(R).closed && analyze(I).closed && analyze(UB).closed);
    CHECK((R.faces.empty() || meshOk(R)) && (I.faces.empty() || meshOk(I)) && meshOk(UB));
    CHECK(sameTopo(R, Rrev) && near(volume(R), volume(Rrev), 1e-7));
    CHECK(sameTopo(R, R2) && near(volume(R), volume(R2), 1e-7));
    CHECK(near(volume(R) + volume(I), va, 1e-7));
    for (int i = 0; i < n; ++i) CHECK(boolean(R, T[i], Op::Intersection).faces.empty());
    { MixedSolid back = boolean(R, I, Op::Union); MTopo tb = analyze(back), ta = analyze(boolean(MA, MA, Op::Union));
      CHECK(tb.V == ta.V && tb.E == ta.E && tb.F == ta.F && tb.closedCurves == 0 && back.cyls.empty() && back.sphs.empty() && near(volume(back), va, 1e-7)); }
    Solid lo = A, hi = A, ulo = Pin[0], uhi = Pout[0];
    for (int i = 0; i < n; ++i) { lo = boolean(lo, Pout[i], Op::Difference); hi = boolean(hi, Pin[i], Op::Difference); }
    for (int i = 1; i < n; ++i) { ulo = boolean(ulo, Pin[i], Op::Union); uhi = boolean(uhi, Pout[i], Op::Union); }
    double vlo = volume(lo).toDouble(), vhi = volume(hi).toDouble();
    CHECK(volume(R) >= vlo - 1e-9 && volume(R) <= vhi + 1e-9);
    CHECK(volume(UB) >= volume(ulo).toDouble() - 1e-9 && volume(UB) <= volume(uhi).toDouble() + 1e-9);
    worst = std::max(worst, vhi - vlo);
  }
  CHECK(done == SPHCYL_N && (SPHCYL_N < 8 || crossing * 4 >= SPHCYL_N));
  double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
  std::printf("  %d configurations (%d with a sphere and a cylinder that really cross, %d tried with a rounded end; %d more were refused), widest volume bracket %.4f  (%.0f ms)\n", done, crossing, rounds, refused, worst, ms);
}

// Two cylinders of equal radius through one point in random integer directions: mostly the planes of their two
// ellipses are not rational (a quartic with two double points), sometimes they are. Judge: the common part of two
// equal cylinders at angle t has the volume 16 r^3 / (3 sin t).
static void testEqualAngles() {
  std::printf("[cylinders of equal radius through one point, random directions: against the closed formula]\n");
  std::mt19937 rng(EQUAL_SEED + 1); std::uniform_int_distribution<int> dv(-3, 3), pc(-2, 2), pr(0, 2);
  const Q r2s[3] = {q(1, 4), q(9, 16), q(1)}; int done = 0, rational = 0;
  auto t0 = std::chrono::steady_clock::now();
  for (int it = 0; done < EQUAL_N && it < 100 * EQUAL_N; ++it) {
    V3 d1(q(dv(rng)), q(dv(rng)), q(dv(rng))), d2(q(dv(rng)), q(dv(rng)), q(dv(rng))), P(q(pc(rng), 2), q(pc(rng), 2), q(pc(rng), 2));
    Q l1 = dot(d1, d1), l2 = dot(d2, d2), cc = dot(d1, d2);
    if (l1.sign() == 0 || l2.sign() == 0) continue;
    const double sin2 = 1 - (cc * cc / (l1 * l2)).toDouble();
    if (sin2 < 0.2) continue;  // (nearly parallel: the common part gets long)
    Q r2 = r2s[pr(rng)]; const double r = std::sqrt(r2.toDouble());
    // long enough on both sides of the common point, which is not the base point of either
    CylinderSolid c1 = cylAt(P + d1, d1, r2, q(-1) - q(30) / l1, q(-1) + q(30) / l1), c2 = cylAt(P - d2 * q(2), d2, r2, q(2) - q(30) / l2, q(2) + q(30) / l2);
    MixedSolid I = boolean(c1, c2, Op::Intersection), U = boolean(c1, c2, Op::Union), D = boolean(c1, c2, Op::Difference);
    ++done; rational += I.quartics.empty();
    MTopo ti = analyze(I);
    CHECK(ti.manifold && ti.genus == 0 && ti.F == 4 && ti.V == 2 && ti.E == 4 && near(volume(I), 16 * r * r * r / (3 * std::sqrt(sin2)), 1e-8) && meshOk(I));
    CHECK(analyze(U).closed && analyze(D).closed && meshOk(U) && meshOk(D) && near(volume(U) + volume(I), volume(toMixed(c1)) + volume(toMixed(c2)), 1e-7) && near(volume(D) + volume(I), volume(toMixed(c1)), 1e-7));
    CHECK(sameTopo(boolean(D, I, Op::Union), toMixed(c1)) && boolean(D, c2, Op::Intersection).faces.empty() && sameTopo(boolean(U, c2, Op::Difference), D));
  }
  double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
  std::printf("  %d configurations (%d with rational planes for the two ellipses)  (%.0f ms)\n", done, rational, ms);
  CHECK(done == EQUAL_N);
}

static void testCrossRandom() {
  std::printf("[crossing cylinders: random configurations in rotated frames, checked against the polygonal kernel]\n");
  std::mt19937 rng(CROSS_SEED);
  std::uniform_int_distribution<int> num(-7, 7), den(1, 8), pc(-4, 4), pr(0, 3), hh(2, 8), ax(0, 1);
  const Q r2s[4] = {q(1, 4), q(9, 16), q(1), q(25, 16)}; int done = 0, refused = 0, crossing = 0; double worst = 0;
  auto t0 = std::chrono::steady_clock::now();
  for (int it = 0; done < CROSS_N && it < 40 * CROSS_N; ++it) {
    bool grid = it % 2 == 0;
    Mat M = grid ? identity() : rotation(0, q(num(rng), den(rng))) * rotation(1, q(num(rng), den(rng))) * rotation(2, q(num(rng), den(rng)));
    Solid A = transformed(box(-3, -2, -2, 3, 2, 2), M);
    const Mat turn[2] = {rotation(1, q(1)), identity()};  // two directions
    const int n = 2 + (it / 2) % 2; std::vector<CylinderSolid> Bc; std::vector<Solid> Pin, Pout; std::set<int> used;
    for (int i = 0; i < n; ++i) {
      int k = i < 2 ? i : ax(rng); used.insert(k);
      Q cx = q(pc(rng), 2), cy = q(pc(rng), 2), cz = q(pc(rng), 2), r2 = r2s[pr(rng)], h0 = q(-hh(rng), 2), h1 = q(hh(rng), 2);
      Mat T = M * translation(cx, cy, cz) * turn[k];
      V3 c, a;
      for (int r = 0; r < 3; ++r) { c[r] = T[r][3]; a[r] = T[r][2] * q(i % 2 ? -2 : 1); }
      Q sc = q(i % 2 ? -2 : 1);
      Bc.push_back(CylinderSolid{Cylinder{c, a, r2}, i % 2 ? h1 / sc : h0 / sc, i % 2 ? h0 / sc : h1 / sc});
      const int N = 32; double rad = std::sqrt(r2.toDouble());
      Pin.push_back(transformed(makeNgonPrism(N, rad, h0, h1, 0.123 + 0.071 * i), T)); Pout.push_back(transformed(makeNgonPrism(N, rad / std::cos(PI / N), h0, h1, 0.123 + 0.071 * i), T));
    }
    MixedSolid MA = toMixed(A), R = MA, Rrev = MA, UB = toMixed(Bc[0]);
    try { for (int i = 1; i < n; ++i) UB = boolean(UB, Bc[i], Op::Union); }
    catch (const BoolError& e) { CHECK(e.stage == "unsupported"); ++refused; continue; }  // touching cylinders
    ++done;
    for (int i = 0; i < n; ++i) R = drill(R, Bc[i]);
    for (int i = n; i-- > 0;) Rrev = drill(Rrev, Bc[i]);
    crossing += !UB.quartics.empty();
    MixedSolid I = boolean(MA, UB, Op::Intersection), R2 = boolean(MA, UB, Op::Difference);
    const double va = volume(A).toDouble();
    CHECK(analyze(R).closed && analyze(I).closed && analyze(UB).closed);
    CHECK(meshOk(R) && (I.faces.empty() || meshOk(I)) && meshOk(UB));
    CHECK(sameTopo(R, Rrev) && near(volume(R), volume(Rrev), 1e-7));
    CHECK(sameTopo(R, R2) && near(volume(R), volume(R2), 1e-7));
    CHECK(near(volume(R) + volume(I), va, 1e-7));
    for (int i = 0; i < n; ++i) CHECK(boolean(R, Bc[i], Op::Intersection).faces.empty());
    { MixedSolid back = boolean(R, I, Op::Union); MTopo tb = analyze(back), ta = analyze(boolean(MA, MA, Op::Union));
      CHECK(tb.V == ta.V && tb.E == ta.E && tb.F == ta.F && tb.closedCurves == 0 && back.cyls.empty() && near(volume(back), va, 1e-7)); }
    Solid lo = A, hi = A;
    for (int i = 0; i < n; ++i) { lo = boolean(lo, Pout[i], Op::Difference); hi = boolean(hi, Pin[i], Op::Difference); }
    double vlo = volume(lo).toDouble(), vhi = volume(hi).toDouble();
    CHECK(volume(R) >= vlo - 1e-9 && volume(R) <= vhi + 1e-9);
    // the union of the cylinders alone, bracketed too
    Solid ulo = Pin[0], uhi = Pout[0];
    for (int i = 1; i < n; ++i) { ulo = boolean(ulo, Pin[i], Op::Union); uhi = boolean(uhi, Pout[i], Op::Union); }
    CHECK(volume(UB) >= volume(ulo).toDouble() - 1e-9 && volume(UB) <= volume(uhi).toDouble() + 1e-9);
    worst = std::max(worst, vhi - vlo);
  }
  CHECK(done == CROSS_N && (CROSS_N < 6 || crossing * 3 >= CROSS_N));  // enough of them really cross (the rest have cylinders that miss each other; the reduced runs of `make sanitize` have 2 configurations, and neither crosses)
  double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
  std::printf("  %d configurations (%d with cylinders that really cross; %d more were refused), widest volume bracket %.4f  (%.0f ms)\n", done, crossing, refused, worst, ms);
}

int main() {
  try { testKnown(); testDegenerate(); testReentryKnown(); testMultiKnown(); testMultiDegenerate(); testMultiRandom(); testSphereKnown(); testSphereDegenerate(); testSphereRandom(); testAxesKnown(); testAxesRandom(); testCrossKnown(); testCrossRandom(); testEqualRandom(); testEqualAngles(); testSphCylKnown(); testSphCylRandom(); testTripleKnown(); testTripleRandom(); testReentryRandom(); testFlushRandom(); testRandom(); }
  catch (const std::exception& e) { std::printf("EXCEPTION: %s\n", e.what()); return 2; }
  std::printf("\ngeneric engine: needed for %llu of %llu Booleans, solved %llu of them (%.0f s)\n", g_engine.fallbacks, g_engine.calls, g_engine.solved, g_engine.fallbackMs / 1000);
  std::printf("\n%d checks, %d failed\n", g_checks, g_fail);
  return g_fail ? 1 : 0;
}
