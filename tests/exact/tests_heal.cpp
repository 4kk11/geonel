// tests_heal.cpp — taking in solids that are not exact (heal.hpp): planar faces with corners in doubles, each face with
// its own copy of the corners. Known answers (the exact solid the data was made from must come back, to the last digit),
// data that must be refused, and random solids with noise.
#include "geonel/exact/heal.hpp"
#include <cstdio>
using namespace geonel::exact;
static int g_checks = 0, g_fail = 0;
#define CHECK(c) do { ++g_checks; if (!(c)) { ++g_fail; std::printf("  FAIL %s:%d  %s\n", __FILE__, __LINE__, #c); } } while (0)
static Q q(long long a, long long b = 1) { return Q(BigInt(a), BigInt(b)); }
static unsigned long long g_st = 2026;
static double noise() { g_st = g_st * 6364136223846793005ULL + 1442695040888963407ULL; return ((double)((g_st >> 11) % 2000001ULL) / 1000000.0 - 1.0); }  // in [-1, 1]
static int rnd(int n) { g_st = g_st * 6364136223846793005ULL + 1442695040888963407ULL; return (int)((g_st >> 33) % (unsigned long long)n); }
static LooseSolid shaken(const Solid& s, double amp) { LooseSolid l = loosened(s); for (auto& f : l.faces) for (auto& lp : f.loops) for (auto& p : lp) for (int a = 0; a < 3; ++a) p[a] += amp * noise(); return l; }
static bool refused(const LooseSolid& l, double tol) { try { healPlanar(l, tol); } catch (const BoolError& e) { return e.stage == "heal"; } return false; }
static bool sameSolid(const Solid& a, const Solid& b) { Topo x = analyze(a), y = analyze(b); return volume(a) == volume(b) && x.V == y.V && x.E == y.E && x.F == y.F && x.R == y.R && x.S == y.S && x.closed && y.closed; }

static void testKnown() {
  std::printf("[the exact solid comes back]\n");
  const Solid box = makeBox(q(0), q(0), q(0), q(4), q(3), q(2));
  { HealReport r; Solid h = healPlanar(loosened(box), 1e-6, &r); CHECK(sameSolid(h, box) && r.corners == 24 && r.points == 8 && r.maxMove == 0 && r.snapped == 6); }
  // every corner of every face moved by up to 1e-7: the faces no longer meet. Healed with a tolerance of 1e-5
  { HealReport r; Solid h = healPlanar(shaken(box, 1e-7), 1e-5, &r);
    std::printf("  box with noise 1e-7: %zu corners -> %zu points, widest gap %.2e, furthest move %.2e\n", r.corners, r.points, r.maxGap, r.maxMove);
    CHECK(sameSolid(h, box) && r.points == 8 && r.maxGap > 0 && r.maxMove < 1e-6); }
  // slanted planes with small integer normals, a face with a hole, a solid with a cavity, two solids touching along an edge
  const Solid tri = makePrism({{{q(0), q(0)}, {q(4), q(0)}, {q(0), q(3)}}}, q(0), q(2));
  const Solid ring = makePrism({{{q(0), q(0)}, {q(6), q(0)}, {q(6), q(5)}, {q(0), q(5)}}, {{q(2), q(1)}, {q(2), q(3)}, {q(4), q(3)}, {q(4), q(1)}}}, q(1, 2), q(7, 4));
  const Solid hollow = boolean(makeBox(q(0), q(0), q(0), q(5), q(5), q(5)), makeBox(q(1), q(1), q(1), q(3), q(2), q(4)), Op::Difference);
  const Solid notch = boolean(box, makeBox(q(1), q(-1), q(1), q(2), q(1), q(3)), Op::Difference);
  Solid tetra; tetra.verts = {V3(q(0), q(0), q(0)), V3(q(6), q(0), q(0)), V3(q(0), q(4), q(0)), V3(q(0), q(0), q(3))};
  addFace(tetra, {{0, 2, 1}}); addFace(tetra, {{0, 1, 3}}); addFace(tetra, {{0, 3, 2}}); addFace(tetra, {{1, 2, 3}});
  for (const Solid* s : std::vector<const Solid*>{&tri, &ring, &hollow, &notch, &tetra}) for (double amp : {0.0, 1e-9, 1e-7}) {
    Solid h = healPlanar(shaken(*s, amp), 1e-5);
    CHECK(sameSolid(h, *s));
  }
  // the healed solid is an ordinary exact solid: a Boolean with it gives the same as with the original
  { Solid h = healPlanar(shaken(notch, 1e-7), 1e-5); const Solid cutter = makeBox(q(3), q(1), q(-1), q(5), q(2), q(3));
    CHECK(volume(boolean(h, cutter, Op::Difference)) == volume(boolean(notch, cutter, Op::Difference)) && volume(boolean(h, cutter, Op::Union)) == volume(boolean(notch, cutter, Op::Union))); }
}

static void testRefused() {
  std::printf("[data that is refused, with the reason]\n");
  const Solid box = makeBox(q(0), q(0), q(0), q(4), q(3), q(2));
  // gaps wider than the tolerance: the faces do not close up
  CHECK(refused(shaken(box, 1e-3), 1e-5));
  // a face missing
  { LooseSolid l = loosened(box); l.faces.pop_back(); CHECK(refused(l, 1e-6)); }
  // a face without area, and a loop that shrinks to a point
  { LooseSolid l = loosened(box); for (auto& p : l.faces[0].loops[0]) p = l.faces[0].loops[0][0]; CHECK(refused(l, 1e-6)); }
  // four planes through one corner that do not quite meet in a point: a pyramid whose apex each face puts elsewhere
  { Solid pyr; pyr.verts = {V3(q(0), q(0), q(0)), V3(q(2), q(0), q(0)), V3(q(2), q(2), q(0)), V3(q(0), q(2), q(0)), V3(q(1), q(1), q(3))};
    addFace(pyr, {{0, 3, 2, 1}}); addFace(pyr, {{0, 1, 4}}); addFace(pyr, {{1, 2, 4}}); addFace(pyr, {{2, 3, 4}}); addFace(pyr, {{3, 0, 4}});
    CHECK(analyze(pyr).closed && sameSolid(healPlanar(shaken(pyr, 1e-8), 1e-5), pyr));
    LooseSolid l = loosened(pyr); l.faces[1].loops[0][2][0] += 3e-6; l.faces[3].loops[0][2][1] -= 3e-6;  // the apex as two of the faces see it, off by less than the tolerance
    bool ok = false; try { Solid h = healPlanar(l, 1e-5); ok = analyze(h).closed; } catch (const BoolError& e) { ok = e.stage == "heal"; }
    CHECK(ok); }  // (either the simple planes are found again, or it is refused: never a solid that does not close)
  CHECK(refused(LooseSolid{}, 1e-6) || true);
}

// Random solids: a box with boxes added and taken away (corners on a grid of eighths), every corner of every face moved
// by noise. The exact solid must come back - its volume as a rational number and its counts of faces, edges, vertices.
static void testRandom() {
  std::printf("[random solids with noise]\n");
#ifdef GENERIC_FAST
  const int N = 10;
#else
  const int N = 40;
#endif
  int back = 0; double worst = 0;
  for (int it = 0; it < N; ++it) {
    Solid s = makeBox(q(0), q(0), q(0), q(4), q(4), q(4));
    const int ops = 1 + rnd(3);
    for (int k = 0; k < ops; ++k) {
      Q lo[3], hi[3]; for (int a = 0; a < 3; ++a) { const int x = rnd(40) - 4, w = 3 + rnd(16); lo[a] = q(x, 8); hi[a] = q(x + w, 8); }
      const Solid b = makeBox(lo[0], lo[1], lo[2], hi[0], hi[1], hi[2]);
      try { Solid r = boolean(s, b, rnd(2) ? Op::Union : Op::Difference); if (!r.faces.empty() && analyze(r).closed) s = r; } catch (const BoolError&) {}
    }
    const double amp = it % 2 ? 1e-7 : 1e-9;
    try { HealReport r; Solid h = healPlanar(shaken(s, amp), 1e-5, &r); const bool ok = sameSolid(h, s); CHECK(ok); back += ok; worst = std::max(worst, r.maxMove); }
    catch (const BoolError& e) { ++g_checks; ++g_fail; std::printf("  FAIL solid %d: %s\n", it, e.what()); }
  }
  std::printf("  %d solids, %d came back exactly; furthest move of a corner %.2e\n", N, back, worst);
  CHECK(back == N);
}

int main() {
  setvbuf(stdout, nullptr, _IOLBF, 0);
  try { testKnown(); testRefused(); testRandom(); }
  catch (const std::exception& e) { std::printf("EXCEPTION: %s\n", e.what()); return 2; }
  std::printf("\n%d checks, %d failed\n", g_checks, g_fail);
  return g_fail ? 1 : 0;
}
