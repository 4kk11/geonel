// fuzz_spheres.cpp — searches for failures of the mixed kernel on solids with several spheres.
//
// Random plates (box, L-shape, plate with a square hole) get 2 to 4 balls with centres on a half-integer grid, so
// that centres often lie on faces, edges and vertices, and spheres often touch each other or the faces. Every
// configuration is judged by exact identities, by the display mesh, and by polyhedra inside and around every ball
// through the exact planar kernel (an independent judge). A failure prints the configuration.
//
//   usage: fuzz_spheres [configurations = 100] [seed = 1]
#include "geonel/exact/display.hpp"
#include <chrono>
#include <cstdio>
#include <random>
using namespace geonel::exact;
static Q q(long long a, long long b = 1) { return Q(BigInt(a), BigInt(b)); }
static const double PI = std::acos(-1.0);
static Solid latLong(int nLat, int nLon, double radius) {  // exactly planar faces, vertices just inside the sphere of that radius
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
int main(int argc, char** argv) {
  int N = argc > 1 ? atoi(argv[1]) : 100, seed = argc > 2 ? atoi(argv[2]) : 1, fail = 0, checks = 0;
  std::mt19937 rng(seed);
  std::uniform_int_distribution<int> cx(-6, 6), cy(-4, 4), cz(-3, 3), ri(0, 6), nn(2, 4), shape(0, 2);
  const Q r2s[7] = {q(1, 4), q(1, 2), q(1), q(5, 4), q(2), q(4), q(5)};
  auto t0 = std::chrono::steady_clock::now();
  auto same = [](const MixedSolid& x, const MixedSolid& y) { MTopo a = analyze(x), b = analyze(y); return a.V == b.V && a.E == b.E && a.F == b.F && a.R == b.R && a.S == b.S && a.closedCurves == b.closedCurves && a.genus == b.genus; };
  for (int it = 0; it < N; ++it) {
    Solid A; int sh = shape(rng);
    if (sh == 0) A = makeBox(q(-3), q(-2), q(-1), q(3), q(2), q(1));
    else if (sh == 1) A = makePrism({{{q(-3), q(-2)}, {q(3), q(-2)}, {q(3), q(0)}, {q(0), q(0)}, {q(0), q(2)}, {q(-3), q(2)}}}, q(-1), q(1));
    else A = makePrism({{{q(-3), q(-2)}, {q(3), q(-2)}, {q(3), q(2)}, {q(-3), q(2)}}, {{q(-1), q(-1)}, {q(-1), q(1)}, {q(1), q(1)}, {q(1), q(-1)}}}, q(-1), q(1));
    int n = nn(rng); std::vector<BallSolid> B; std::vector<Solid> Pin, Pout; std::string desc;
    for (int i = 0; i < n; ++i) {
      Q x = q(cx(rng), 2), y = q(cy(rng), 2), z = q(cz(rng), 2), r2 = r2s[ri(rng)];
      B.push_back(BallSolid{Sphere{V3(x, y, z), r2}});
      desc += " (" + x.str() + "," + y.str() + "," + z.str() + ";r2=" + r2.str() + ")";
      double rad = std::sqrt(r2.toDouble()); Solid in = latLong(10, 14, rad); double dmin = 1e300;
      for (const auto& f : in.faces) { double n2 = 0; for (int k = 0; k < 3; ++k) n2 += std::pow(f.pl.n[k].toDouble(), 2); dmin = std::min(dmin, f.pl.d.toDouble() / std::sqrt(n2)); }
      Mat T = translation(x, y, z);
      Pin.push_back(transformed(in, T)); Pout.push_back(transformed(latLong(10, 14, rad * rad / dmin * (1 + 1e-9)), T));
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
      ++checks; if (std::fabs(vr - volume(Rr)) > 1e-7 || std::fabs(vr - volume(R2)) > 1e-7 || std::fabs(vr + volume(I) - va) > 1e-7) bad("volume identity");
      ++checks; { MTopo tb = analyze(back), ta = analyze(boolean(MA, MA, Op::Union)); if (!(tb.V == ta.V && tb.E == ta.E && tb.F == ta.F && back.sphs.empty() && std::fabs(volume(back) - va) < 1e-7)) bad("back"); }
      ++checks; { double mv = meshVolume(tessellate(R, 256)); if (std::fabs(mv - vr) > 5e-3 * std::max(1.0, vr)) bad("mesh"); }
      Solid lo = A, hi2 = A;
      for (int i = 0; i < n; ++i) { lo = boolean(lo, Pout[i], Op::Difference); hi2 = boolean(hi2, Pin[i], Op::Difference); }
      ++checks; if (!(vr >= volume(lo).toDouble() - 1e-9 && vr <= volume(hi2).toDouble() + 1e-9)) bad("bracket");
      Solid ulo = Pin[0], uhi = Pout[0];
      for (int i = 1; i < n; ++i) { ulo = boolean(ulo, Pin[i], Op::Union); uhi = boolean(uhi, Pout[i], Op::Union); }
      ++checks; { double vu = volume(U); if (!(vu >= volume(ulo).toDouble() - 1e-9 && vu <= volume(uhi).toDouble() + 1e-9)) bad("union bracket"); }
    } catch (const std::exception& e) { ++fail; std::printf("EXC it=%d shape=%d %s:%s\n", it, sh, e.what(), desc.c_str()); }
  }
  std::printf("%d configurations, %d checks, %d failed (%.0f s)\n", N, checks, fail, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
  std::printf("engines: %llu Booleans, generic engine first %llu, refused there %llu, done again without passing faces through %llu, special-purpose code refused %llu\n", g_engine.calls, g_engine.genericFirst + g_engine.genericRefused, g_engine.genericRefused, g_engine.passRetries, g_engine.fallbacks);
  return fail != 0;
}
