// ---------------------------------------------------------------- a cone through vertices of planes, in a solid with tangent edges (2026-12-16)
// The socket of tests_tb_sink.inc with tangent edges: tbSolidOfBrep refuses it for them, ttSolidOfBrep reads it - at
// its second reading, with a rational point of the cone given to every corner of the hole and the planes put through
// the points (step_tb_tangent.hpp, "vertices of ONE cone and three or more planes"). Asked here:
//   (1) known solids: one edge of the plate rounded (no plane at the corners touches anything); an oblong hole whose
//       flat sides lie in the planes of two sides of a rectangular socket (those planes TOUCH cylinders: they are not
//       moved again, the points of the cone are put into them by the equations) - abc 00000253;
//   (2) files off by a rounding are the same solid, off by more than 1e-9 of the size they are refused; a lune that
//       looks into the solid is refused; without the second reading the solid is refused as until 2026-12-16;
//   (3) two readers: the socket without tangent edges is read by tbSolidOfBrep and by ttSolidOfBrep - one volume;
//       random sizes against the integral.
#include "tests_tb_sink.inc"
static void testSink() {
  std::printf("[a cone through vertices of planes, in a solid with tangent edges: a socket with a countersink through its corners]\n");
  const double t0 = now(); int readN = 0;
  auto good = [&](const char* name, const Sink& d, size_t corners, double eps = 1e-8) { const double V = sinkVolume(d); const Read r = readText(sinkFile(d)); CHECK(r.ok);
    if (!r.ok) { std::printf("    %s: not read: %s%c", name, r.why.substr(0, 300).c_str(), 10); return; }
    const TbVolume v = tbVolume(r.T); CHECK(near(v.mean(), V, eps) && v.spread() <= eps * V); CHECK(r.T.corners.size() == corners); CHECK(tbCounts(r.T).faces == sinkFaces(d));
    if (!near(v.mean(), V, eps)) std::printf("    %s: volume %.15g, wanted %.15g%c", name, v.mean(), V, 10); else ++readN; };
  auto bad = [&](const char* name, const Sink& d, const char* mustSay) { const Read r = readText(sinkFile(d)); CHECK(!r.ok); CHECK(r.why.find("THROWN") == std::string::npos); if (mustSay) CHECK(r.why.find(mustSay) != std::string::npos);
    std::printf("  %-52s %s%s%c", name, r.ok ? "READ (it must not be)" : "refused: ", r.ok ? "" : r.why.substr(0, 150).c_str(), 10); };
  // (1)
  { Sink d = sinkRegular(6); d.fillet = 0.5; good("a hexagon socket, one edge of the plate rounded", d, 6);
    { const std::vector<LooseBrep> bs = readStep(sinkFile(d)); TbSolid T; std::string why; CHECK(!tbSolidOfBrep(bs[0], 1e-5 * 9, T, why) && why.find("tangent edge") != std::string::npos); }  // (the way of the real parts: refused there for the tangent edges)
    { steptb_detail::tbNoConeCorners() = true; bad("the same, the vertices of a cone left as the file has them", d, "do not pass through one point"); steptb_detail::tbNoConeCorners() = false; }
    Sink e = sinkRegular(5, 1.1); e.fillet = 0.5; e.R = 1.2; e.t = 0.6; good("a socket of 5 sides, one edge of the plate rounded", e, 5);
    e = sinkRegular(6, 0.2); e.fillet = 0.4; e.t2 = 1.5; good("a hexagon socket countersunk at both ends, one edge rounded", e, 12); }
  { Sink d = sinkRectangle(0.5); d.R = 1.2; d.t = 0.7; d.L = 4; d.slot = true; good("a rectangular socket, two of its sides touch the round ends of an oblong hole", d, 4);
    Sink e = d; e.t2 = 0.9; good("the same, countersunk at both ends", e, 8);
    e = sinkRectangle(1.0); e.R = 0.9; e.t = 0.5; e.L = 4; e.slot = true; e.fillet = 0.3; good("a narrow rectangular socket, an oblong hole, one edge rounded", e, 4);
    // written as a STEP file and read again
    { const Read r = readText(sinkFile(d)); if (r.ok) { try { const std::string text2 = tbWriteStep(r.T, "sink"); const Read r2 = readText(text2); CHECK(r2.ok); if (r2.ok) { CHECK(near(vol(r2.T), vol(r.T), 1e-9) && r2.T.corners.size() == 4); std::printf("  written as a STEP file and read again: volume %.15g (before: %.15g)%c", vol(r2.T), vol(r.T), 10); } else std::printf("    written and NOT read again: %s%c", r2.why.substr(0, 300).c_str(), 10); }
        catch (const BoolError& ex) { CHECK(false); std::printf("    not written: %s%c", ex.what(), 10); } } } }
  // (2)
  { Sink d = sinkRegular(6); d.fillet = 0.5; const double diag = std::sqrt(8 * d.L * d.L + d.H * d.H);
    { Sink x = d; x.dR = 2e-10 * diag; good("the cone's radius off by a rounding", x, 6); x = d; x.dTop = -2e-10 * diag; good("the top plane off by a rounding", x, 6); x = d; x.dR = 0.9e-9 * diag; good("the cone's radius off by 0.9e-9 of the size", x, 6); x.dR = -0.9e-9 * diag; good("the cone's radius off by -0.9e-9 of the size", x, 6); }
    { Sink x = d; x.dR = 1.1e-9 * diag; bad("the cone's radius off by 1.1e-9 of the size", x, "do not pass through one point"); x.dR = -1.1e-9 * diag; bad("the cone's radius off by -1.1e-9 of the size", x, "do not pass through one point"); x.dR = 1e-7 * diag; bad("the cone's radius off by 1e-7 of the size", x, "do not pass through one point"); }
    { Sink x = d; x.dTop = 1e-7 * diag; bad("the top plane off by 1e-7 of the size", x, nullptr); }
    { Sink x = d; x.flipLune = true; bad("a lune of the cone that looks into the solid", x, nullptr); x.flipLune = false; x.flipLunes = true; bad("every lune of the cone looks into the solid", x, nullptr); x = d; x.turnLune = true; bad("a lune, its face and its bounds the other way round", x, nullptr); x = d; x.flipAll = true; bad("every face looks the wrong way", x, nullptr); } }
  { Sink d = sinkRectangle(0.5); d.R = 1.2; d.t = 0.7; d.L = 4; d.slot = true; const double diag = std::sqrt(8 * d.L * d.L + d.H * d.H);
    { Sink x = d; x.dR = 3e-10 * diag; good("the oblong hole: the cone's radius off by a rounding", x, 4); x.dR = 1e-7 * diag; bad("the oblong hole: the cone's radius off by 1e-7 of the size", x, "do not pass through one point"); x = d; x.flipLune = true; bad("the oblong hole: a lune of the cone that looks into the solid", x, nullptr); } }
  // (3)
  { Sink d = sinkRegular(6, 0.9); d.R = 1.1; d.t = 0.8; const std::string text = sinkFile(d); const Read r = readText(text); const std::vector<LooseBrep> bs = readStep(text); TbSolid T; std::string why;
    const bool ok1 = tbSolidOfBrep(bs[0], 1e-5 * 9, T, why); CHECK(r.ok && ok1);
    if (r.ok && ok1) { const double a = tbVolume(r.T).mean(), b = tbVolume(T).mean(); CHECK(near(a, b, 1e-10) && near(a, sinkVolume(d), 1e-8)); std::printf("  the socket without tangent edges, read both ways: %.15g and %.15g (the integral: %.15g)%c", b, a, sinkVolume(d), 10); } }
  { std::mt19937 rng(20261217); auto uni = [&](double a, double b) { return a + (b - a) * (double)(rng() % 100000) / 100000.0; }; const int N = std::max(2, RANDOM_N / 3); const int before = readN;
    for (int it = 0; it < N; ++it) { Sink d; const bool slot = it % 2 == 1;
      if (slot) { d = sinkRectangle(uni(0.35, 1.1)); d.R = uni(0.7, 1.2); d.slot = true; d.L = sinkSlotA(d) + 2 * d.R * std::sin(d.ang[0]) + 0.5 + uni(0.5, 1); }
      else { d = sinkRegular(3 + (int)(rng() % 6), uni(0, 6.28)); d.R = uni(0.6, 1.4); d.L = d.R + uni(0.8, 1.5); d.fillet = uni(0.2, 0.6); }
      d.H = uni(1.5, 3); double amin = d.R; for (size_t i = 0; i < d.ang.size(); ++i) amin = std::min(amin, sinkSide(d, i)); d.t = (d.R - amin) / (uni(0.15, 0.4) * d.H); if (it % 4 >= 2) d.t2 = (d.R - amin) / (uni(0.15, 0.4) * d.H);
      good(slot ? "a random rectangular socket with an oblong hole" : "a random socket with a rounded edge", d, d.ang.size() * (d.t2 > 0 ? 2 : 1)); }
    std::printf("  %d random sockets (a rounded edge, or an oblong hole in the planes of two sides; half of them countersunk at both ends): %d read with the right volume%c", N, readN - before, 10); CHECK(readN - before == N); }
  std::printf("  (%.1f s)%c", now() - t0, 10);
}
