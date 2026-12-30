// fuzz_parallel.cpp — searches for failures of the mixed kernel on solids with several parallel cylinders.
//
// Random plates (box, L-shape, plate with a square hole) get 2 to 4 cylinders on a half-integer grid, with
// heights chosen so that caps are often flush with faces and with each other. Most configurations are
// degenerate in some way (tangent, coaxial, common rulings). Every configuration is judged by
//   * exact identities (order of the operations, one-by-one = all at once, material put back = original),
//   * the display mesh enclosing the same volume,
//   * inscribed / circumscribed polygonal prisms through the exact planar kernel (an independent judge).
// A failure prints the configuration, so it can be turned into a regression test.
//
//   usage: fuzz_parallel [configurations = 100] [seed = 1]
#include "geonel/exact/display.hpp"
#include <cstdio>
#include <random>
#include <chrono>
using namespace geonel::exact;
static Q q(long long a, long long b = 1) { return Q(BigInt(a), BigInt(b)); }
static const double PI = std::acos(-1.0);
int main(int argc, char** argv) {
  int N = argc > 1 ? atoi(argv[1]) : 100, seed = argc > 2 ? atoi(argv[2]) : 1, fail = 0, checks = 0;
  std::mt19937 rng(seed);
  std::uniform_int_distribution<int> cx(-6, 6), cy(-3, 3), ri(0, 6), hi(0, 5), nn(2, 4), shape(0, 2);
  const Q r2s[7] = {q(1, 4), q(1, 2), q(1), q(5, 4), q(2), q(4), q(5)}; const int hs[6] = {-3, -1, 0, 1, 2, 3};
  auto t0 = std::chrono::steady_clock::now();
  auto same = [](const MixedSolid& x, const MixedSolid& y) { MTopo a = analyze(x), b = analyze(y); return a.V == b.V && a.E == b.E && a.F == b.F && a.R == b.R && a.S == b.S && a.closedCurves == b.closedCurves && a.genus == b.genus; };
  for (int it = 0; it < N; ++it) {
    Solid A; int sh = shape(rng);
    if (sh == 0) A = makeBox(q(-3), q(-2), q(-1), q(3), q(2), q(1));
    else if (sh == 1) A = makePrism({{{q(-3), q(-2)}, {q(3), q(-2)}, {q(3), q(0)}, {q(0), q(0)}, {q(0), q(2)}, {q(-3), q(2)}}}, q(-1), q(1));
    else A = makePrism({{{q(-3), q(-2)}, {q(3), q(-2)}, {q(3), q(2)}, {q(-3), q(2)}}, {{q(-1), q(-1)}, {q(-1), q(1)}, {q(1), q(1)}, {q(1), q(-1)}}}, q(-1), q(1));
    int n = nn(rng); std::vector<CylinderSolid> B; std::vector<Solid> Pin, Pout; std::string desc;
    for (int i = 0; i < n; ++i) {
      Q x = q(cx(rng), 2), y = q(cy(rng), 2), r2 = r2s[ri(rng)]; int a0 = hi(rng), a1 = hi(rng); if (a0 == a1) a1 = (a0 + 1) % 6;
      Q h0 = q(std::min(hs[a0], hs[a1])), h1 = q(std::max(hs[a0], hs[a1]));
      B.push_back(CylinderSolid{Cylinder{V3(x, y, q(0)), V3(q(0), q(0), q(1)), r2}, h0, h1});
      desc += " (" + x.str() + "," + y.str() + ";r2=" + r2.str() + ";" + h0.str() + ".." + h1.str() + ")";
      const int NG = 24; double rad = std::sqrt(r2.toDouble()); Mat T = translation(x, y, q(0));
      Pin.push_back(transformed(makeNgonPrism(NG, rad, h0, h1, 0.123 + 0.071 * i), T)); Pout.push_back(transformed(makeNgonPrism(NG, rad / std::cos(PI / NG), h0, h1, 0.123 + 0.071 * i), T));
    }
    auto bad = [&](const char* w) { ++fail; std::printf("FAIL it=%d shape=%d %s:%s\n", it, sh, w, desc.c_str()); };
    try {
      MixedSolid MA = toMixed(A), R = MA, Rr = MA, U = toMixed(B[0]);
      for (int i = 0; i < n; ++i) R = boolean(R, B[i], Op::Difference);
      for (int i = n; i-- > 0;) Rr = boolean(Rr, B[i], Op::Difference);
      for (int i = 1; i < n; ++i) U = boolean(U, B[i], Op::Union);
      MixedSolid I = boolean(MA, U, Op::Intersection), R2 = boolean(MA, U, Op::Difference), back = boolean(R, I, Op::Union);
      double va = volume(A).toDouble(), vr = volume(R);
      ++checks; if (!analyze(R).closed || !analyze(I).closed) bad("closed");
      ++checks; if (!same(R, Rr) || !same(R, R2)) bad("order");
      ++checks; if (std::fabs(vr - volume(Rr)) > 1e-8 || std::fabs(vr - volume(R2)) > 1e-8 || std::fabs(vr + volume(I) - va) > 1e-8) bad("volume identity");
      ++checks; { MTopo tb = analyze(back), ta = analyze(boolean(MA, MA, Op::Union)); if (!(tb.V == ta.V && tb.E == ta.E && tb.F == ta.F && back.cyls.empty() && std::fabs(volume(back) - va) < 1e-8)) bad("back"); }
      ++checks; { double mv = meshVolume(tessellate(R, 256)); if (std::fabs(mv - vr) > 2e-3 * std::max(1.0, vr)) bad("mesh"); }
      Solid lo = A, hi2 = A;
      for (int i = 0; i < n; ++i) { lo = boolean(lo, Pout[i], Op::Difference); hi2 = boolean(hi2, Pin[i], Op::Difference); }
      ++checks; if (!(vr >= volume(lo).toDouble() - 1e-9 && vr <= volume(hi2).toDouble() + 1e-9)) bad("bracket");
      // the union of the cylinders alone, bracketed too
      Solid ulo = Pin[0], uhi = Pout[0];
      for (int i = 1; i < n; ++i) { ulo = boolean(ulo, Pin[i], Op::Union); uhi = boolean(uhi, Pout[i], Op::Union); }
      ++checks; { double vu = volume(U); if (!(vu >= volume(ulo).toDouble() - 1e-9 && vu <= volume(uhi).toDouble() + 1e-9)) bad("union bracket"); }
    } catch (const std::exception& e) { ++fail; std::printf("EXC it=%d shape=%d %s:%s\n", it, sh, e.what(), desc.c_str()); }
  }
  std::printf("%d configurations, %d checks, %d failed (%.0f s)\n", N, checks, fail, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
  std::printf("engines: %llu Booleans, generic engine first %llu, refused there %llu, done again without passing faces through %llu, special-purpose code refused %llu\n", g_engine.calls, g_engine.genericFirst + g_engine.genericRefused, g_engine.genericRefused, g_engine.passRetries, g_engine.fallbacks);
  return fail != 0;
}
