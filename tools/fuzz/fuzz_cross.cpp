// fuzz_cross.cpp — searches for failures of the mixed kernel on surfaces that cross each other.
//
// Random plates (box, L-shape, plate with a square hole) get 2 to 4 tools: cylinders along x, y or z and balls, with
// positions on a half-integer grid and radii from a short list. So axes often meet, radii are often equal, centres
// often lie on axes, and surfaces often touch: the special positions of crossing surfaces. Every configuration is
// judged by exact identities, by the display mesh, and by polyhedra inside and around every tool through the exact
// planar kernel (an independent judge). A failure prints the configuration. Configurations the kernel refuses as
// "unsupported" are counted by reason: that is the list of what is still missing.
//
//   usage: fuzz_cross [configurations = 100] [seed = 1] [only this one]
#include "geonel/exact/display.hpp"
#include <chrono>
#include <cstdio>
#include <map>
#include <random>
#include <string>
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
  int N = argc > 1 ? atoi(argv[1]) : 100, seed = argc > 2 ? atoi(argv[2]) : 1, fail = 0, checks = 0, done = 0, crossing = 0;
  const int only = argc > 3 ? atoi(argv[3]) : -1;  // run just this configuration of the sequence (to reproduce a failure)
  std::mt19937 rng(seed);
  std::uniform_int_distribution<int> cx(-6, 6), cy(-4, 4), cz(-3, 3), ri(0, 3), nn(2, 4), shape(0, 2), kind(0, 4), hh(1, 8);
  const Q r2s[4] = {q(1, 4), q(9, 16), q(1), q(25, 16)};
  std::map<std::string, int> refused;
  auto t0 = std::chrono::steady_clock::now();
  auto same = [](const MixedSolid& x, const MixedSolid& y) { MTopo a = analyze(x), b = analyze(y); return a.V == b.V && a.E == b.E && a.F == b.F && a.R == b.R && a.S == b.S && a.closedCurves == b.closedCurves && a.genus == b.genus; };
  for (int it = 0; it < N; ++it) {
    Solid A; int sh = shape(rng);
    if (sh == 0) A = makeBox(q(-3), q(-2), q(-1), q(3), q(2), q(1));
    else if (sh == 1) A = makePrism({{{q(-3), q(-2)}, {q(3), q(-2)}, {q(3), q(0)}, {q(0), q(0)}, {q(0), q(2)}, {q(-3), q(2)}}}, q(-1), q(1));
    else A = makePrism({{{q(-3), q(-2)}, {q(3), q(-2)}, {q(3), q(2)}, {q(-3), q(2)}}, {{q(-1), q(-1)}, {q(-1), q(1)}, {q(1), q(1)}, {q(1), q(-1)}}}, q(-1), q(1));
    int n = nn(rng); std::vector<MixedSolid> B; std::vector<Solid> Pin, Pout; std::string desc;
    for (int i = 0; i < n; ++i) {
      Q x = q(cx(rng), 2), y = q(cy(rng), 2), z = q(cz(rng), 2), r2 = r2s[ri(rng)]; int kd = kind(rng); double rad = std::sqrt(r2.toDouble());
      if (kd == 4) {  // a ball
        B.push_back(toMixed(BallSolid{Sphere{V3(x, y, z), r2}}));
        desc += " ball(" + x.str() + "," + y.str() + "," + z.str() + ";r2=" + r2.str() + ")";
        Solid in = latLong(10, 14, rad); double dmin = 1e300;
        for (const auto& f : in.faces) { double n2 = 0; for (int k = 0; k < 3; ++k) n2 += std::pow(f.pl.n[k].toDouble(), 2); dmin = std::min(dmin, f.pl.d.toDouble() / std::sqrt(n2)); }
        Mat T = translation(x, y, z);
        Pin.push_back(transformed(in, T)); Pout.push_back(transformed(latLong(10, 14, rad * rad / dmin * (1 + 1e-9)), T));
      } else {  // a cylinder along x, y or z (z twice as often), from h0 to h1 along its axis
        int ax = kd == 3 ? 2 : kd; Q h0 = q(-hh(rng), 2), h1 = q(hh(rng), 2);
        Mat turn = ax == 2 ? identity() : ax == 0 ? rotation(1, q(1)) : rotation(0, q(1));
        Mat T = translation(x, y, z) * turn; V3 c, a;
        for (int r = 0; r < 3; ++r) { c[r] = T[r][3]; a[r] = T[r][2]; }
        B.push_back(toMixed(CylinderSolid{Cylinder{c, a, r2}, h0, h1}));
        desc += " cyl(" + x.str() + "," + y.str() + "," + z.str() + ";axis=" + a[0].str() + "," + a[1].str() + "," + a[2].str() + ";r2=" + r2.str() + ";h=" + h0.str() + ".." + h1.str() + ")";
        const int NG = 24;
        Pin.push_back(transformed(makeNgonPrism(NG, rad, h0, h1, 0.123 + 0.071 * i), T)); Pout.push_back(transformed(makeNgonPrism(NG, rad / std::cos(PI / NG), h0, h1, 0.123 + 0.071 * i), T));
      }
    }
    if (only >= 0 && it != only) continue;
    auto bad = [&](const char* w) { ++fail; std::printf("FAIL it=%d shape=%d %s:%s\n", it, sh, w, desc.c_str()); std::fflush(stdout); };
    try {
      MixedSolid MA = toMixed(A), R = MA, Rr = MA, U = B[0];
      for (int i = 1; i < n; ++i) U = boolean(U, B[i], Op::Union);
      for (int i = 0; i < n; ++i) R = boolean(R, B[i], Op::Difference);
      for (int i = n; i-- > 0;) Rr = boolean(Rr, B[i], Op::Difference);
      MixedSolid I = boolean(MA, U, Op::Intersection), R2 = boolean(MA, U, Op::Difference), back = boolean(R, I, Op::Union);
      ++done; crossing += !U.quartics.empty();
      double va = volume(A).toDouble(), vr = volume(R);
      ++checks; if (!analyze(R).closed || !analyze(I).closed || !analyze(U).closed) bad("closed");
      ++checks; if (!same(R, Rr) || !same(R, R2)) bad("order");
      ++checks; if (std::fabs(vr - volume(Rr)) > 1e-7 || std::fabs(vr - volume(R2)) > 1e-7 || std::fabs(vr + volume(I) - va) > 1e-7) bad("volume identity");
      ++checks; { MTopo tb = analyze(back), ta = analyze(boolean(MA, MA, Op::Union)); if (!(tb.V == ta.V && tb.E == ta.E && tb.F == ta.F && back.sphs.empty() && back.cyls.empty() && std::fabs(volume(back) - va) < 1e-7)) bad("back"); }
      ++checks; { double mv = meshVolume(tessellate(R, 256)); if (!R.faces.empty() && std::fabs(mv - vr) > 5e-3 * std::max(1.0, vr)) bad("mesh"); }
      ++checks; if (!R.faces.empty() && meshGaps(tessellate(R, 24)) != 0) bad("mesh gaps");
      ++checks; if (meshGaps(tessellate(U, 24)) != 0) bad("mesh gaps (tools)");
      Solid lo = A, hi2 = A;
      for (int i = 0; i < n; ++i) { lo = boolean(lo, Pout[i], Op::Difference); hi2 = boolean(hi2, Pin[i], Op::Difference); }
      ++checks; if (!(vr >= volume(lo).toDouble() - 1e-9 && vr <= volume(hi2).toDouble() + 1e-9)) bad("bracket");
      Solid ulo = Pin[0], uhi = Pout[0];
      for (int i = 1; i < n; ++i) { ulo = boolean(ulo, Pin[i], Op::Union); uhi = boolean(uhi, Pout[i], Op::Union); }
      ++checks; { double vu = volume(U); if (!(vu >= volume(ulo).toDouble() - 1e-9 && vu <= volume(uhi).toDouble() + 1e-9)) bad("union bracket"); }
    } catch (const BoolError& e) {
      if (e.stage == "unsupported") ++refused[e.what()];
      else { ++fail; std::printf("EXC it=%d shape=%d [%s] %s:%s\n", it, sh, e.stage.c_str(), e.what(), desc.c_str()); std::fflush(stdout); }
    } catch (const std::exception& e) { ++fail; std::printf("EXC it=%d shape=%d %s:%s\n", it, sh, e.what(), desc.c_str()); std::fflush(stdout); }
  }
  int nref = 0; for (auto& r : refused) nref += r.second;
  std::printf("%d configurations: %d solved (%d with a quartic curve), %d refused as unsupported; %d checks, %d failed (%.0f s)\n", N, done, crossing, nref, checks, fail, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
  for (auto& r : refused) std::printf("  refused %4d x  %s\n", r.second, r.first.c_str());
  std::printf("engines: %llu Booleans, generic engine first %llu, refused there %llu, done again without passing faces through %llu, special-purpose code refused %llu\n", g_engine.calls, g_engine.genericFirst + g_engine.genericRefused, g_engine.genericRefused, g_engine.passRetries, g_engine.fallbacks);
  return fail != 0;
}
