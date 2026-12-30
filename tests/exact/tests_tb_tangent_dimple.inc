// ---------------------------------------------------------------- a sphere through vertices of planes, in a solid with tangent edges (2026-12-12)
// The socket of tests_tb_dimple.inc with one edge of the plate rounded: tbSolidOfBrep refuses it for the tangent
// edges, ttSolidOfBrep reads it - the sphere is given the radius with which it passes through rational points of its
// circle in the top plane, and the planes of the hole are put through them (step_tb_tangent.hpp, "vertices of ONE
// sphere and three or more planes"; the points: step_tb.hpp, sphereCornersInPlane). Asked here:
//   (1) known solids: the volume is the plate's less the prism's less the lunes' (an integral over z), and the solid
//       has one corner (TbCorner: an exact point that every surface there is proved to pass through) per corner of the hole;
//   (2) files off by a rounding are the same solid, files off by more are refused; a lune that looks into the solid is refused;
//   (3) two readers: the socket without the rounded edge is read by tbSolidOfBrep and by ttSolidOfBrep - one volume;
//       random sizes against the integral.
#include "tests_tb_dimple.inc"
static void testDimple() {
  std::printf("[a sphere through vertices of planes, in a solid with tangent edges: a socket with a spherical dimple]\n");
  const double t0 = now(); int readN = 0;
  auto good = [&](const char* name, const Dimple& d, double V, size_t corners) { const Read r = readText(dimpleFile(d)); CHECK(r.ok);
    if (!r.ok) { std::printf("    %s: not read: %s%c", name, r.why.substr(0, 300).c_str(), 10); return; }
    const TbVolume v = tbVolume(r.T); CHECK(near(v.mean(), V, 1e-8) && v.spread() <= 1e-8 * V); CHECK(r.T.corners.size() == corners); CHECK(tbCounts(r.T).faces == (size_t)(6 + 2 * d.n + (d.fillet > 0 ? 1 : 0)));
    if (!near(v.mean(), V, 1e-8)) std::printf("    %s: volume %.15g, wanted %.15g%c", name, v.mean(), V, 10); else ++readN; };
  auto bad = [&](const char* name, const Dimple& d, const char* mustSay) { const Read r = readText(dimpleFile(d)); CHECK(!r.ok); CHECK(r.why.find("THROWN") == std::string::npos); if (mustSay) CHECK(r.why.find(mustSay) != std::string::npos);
    std::printf("  %-52s %s%s%c", name, r.ok ? "READ (it must not be)" : "refused: ", r.ok ? "" : r.why.substr(0, 150).c_str(), 10); };
  // (1)
  { Dimple d; d.fillet = 0.5; good("a hexagon socket, one edge of the plate rounded", d, dimpleVolume(d), 6);
    { const std::vector<LooseBrep> bs = readStep(dimpleFile(d)); double lo[3], hi[3]; tbBoxOfBrep(bs[0], lo, hi); TbSolid T; std::string why; CHECK(!tbSolidOfBrep(bs[0], 1e-5 * 9, T, why) && why.find("tangent edge") != std::string::npos); }  // (the way of the real parts: refused there for the tangent edges)
    d.n = 5; d.rho = 1.2; d.zc = 2.9; d.phi0 = 1.1; good("a socket of 5 sides, one edge of the plate rounded", d, dimpleVolume(d), 5);
    d.n = 4; d.zc = d.H; d.phi0 = 0.2; bad("the centre of the ball in the top plane (edges touch the sphere)", d, nullptr); }
  // (2)
  { Dimple d; d.fillet = 0.5; const double V = dimpleVolume(d), diag = std::sqrt(8 * d.L * d.L + d.H * d.H);
    { Dimple x = d; x.dR = 2e-10 * diag; good("the sphere's radius off by a rounding", x, V, 6); x = d; x.dTop = -2e-10 * diag; good("the top plane off by a rounding", x, V, 6); }
    { Dimple x = d; x.dR = 1e-7 * diag; bad("the sphere's radius off by 1e-7 of the size", x, "do not pass through one point"); }
    { Dimple x = d; x.dTop = 1e-7 * diag; bad("the top plane off by 1e-7 of the size", x, nullptr); }
    { Dimple x = d; x.flipLune = true; bad("a lune of the sphere that looks into the solid", x, "opens over another edge"); x.flipLune = false; x.turnLune = true; bad("a lune, its face and its bounds the other way round", x, nullptr); } }
  // (3)
  { Dimple d; d.n = 6; d.rho = 1.1; d.zc = 2.7; const std::string text = dimpleFile(d); const Read r = readText(text); const std::vector<LooseBrep> bs = readStep(text); TbSolid T; std::string why;
    const bool ok1 = tbSolidOfBrep(bs[0], 1e-5 * 9, T, why); CHECK(r.ok && ok1);
    if (r.ok && ok1) { const double a = tbVolume(r.T).mean(), b = tbVolume(T).mean(); CHECK(near(a, b, 1e-10) && near(a, dimpleVolume(d), 1e-8)); std::printf("  the socket without tangent edges, read both ways: %.15g and %.15g (the integral: %.15g)%c", b, a, dimpleVolume(d), 10); } }
  { std::mt19937 rng(20261213); auto uni = [&](double a, double b) { return a + (b - a) * (double)(rng() % 100000) / 100000.0; }; const int N = std::max(2, RANDOM_N / 3); const int before = readN;
    for (int it = 0; it < N; ++it) { Dimple d; d.n = 3 + (int)(rng() % 6); d.rho = uni(0.6, 1.4); d.H = uni(1.5, 3); d.zc = d.H + uni(0.05, 1) * d.rho; d.phi0 = uni(0, 6.28); d.L = d.rho + dimpleR(d) + uni(0.8, 1.5); d.fillet = uni(0.2, 0.6);
      const double a = d.rho * std::cos(PI / d.n), zlo = d.zc - std::sqrt(dimpleR(d) * dimpleR(d) - a * a); if (zlo < 0.2) { d.H += 0.5 - zlo; d.zc += 0.5 - zlo; }
      good("a random socket", d, dimpleVolume(d), (size_t)d.n); }
    std::printf("  %d random sockets with a rounded edge: %d read with the right volume%c", N, readN - before, 10); CHECK(readN - before == N); }
  std::printf("  (%.1f s)%c", now() - t0, 10);
}
