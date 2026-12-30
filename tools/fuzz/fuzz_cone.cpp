// fuzz_cone.cpp — searches for failures of the mixed kernel on cones.
//
// Random plates (box, L-shape, plate with a square hole) get 1 to 3 tools: cones (pointed or truncated) with the apex on a
// half-integer grid, the axis along a coordinate axis or a diagonal, and the opening from a short list. So apexes
// often lie on faces and edges, bases are often flush with faces, faces often pass through an apex, touch the cone
// along a ruling or run parallel to one. With more than one tool, the others may be cylinders along x, y or z and
// balls on the same grid (the first tool is always a cone), so cones cross cylinders, balls and each other, often in
// special positions. Every configuration is judged by exact identities, by the display mesh, and by polyhedra inside
// and around every tool through the exact planar kernel (an independent judge). A failure prints the configuration.
// Configurations the kernel refuses as "unsupported" are counted by reason.
//
//   usage: fuzz_cone [configurations = 100] [seed = 1] [only this one] [most tools per configuration = 1] [tight = 0]
//   tight = 1: all tools close to the origin (positions in {-1, -1/2, 0, 1/2, 1}): apexes on other surfaces, common
//   axes, common rulings and tangent positions come up all the time
#include "geonel/exact/display.hpp"
#include <chrono>
#include <cstdio>
#include <map>
#include <random>
#include <string>
using namespace geonel::exact;
static Q q(long long a, long long b = 1) { return Q(BigInt(a), BigInt(b)); }
static const double PI = std::acos(-1.0);
// A pyramid (r0 = 0) or a truncated pyramid over a regular-looking n-gon: exactly planar faces; the rings at z0 and z1
// are the same polygon in two sizes.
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
static Solid ngonFrustum(int n, double r0, double r1, const Q& z0, const Q& z1, double phase) {
  Solid s; std::vector<std::pair<Q, Q>> dirs;
  for (int i = 0; i < n; ++i) dirs.push_back({Q::fromDouble(std::cos(2 * PI * i / n + phase)), Q::fromDouble(std::sin(2 * PI * i / n + phase))});
  const Q R0 = Q::fromDouble(r0), R1 = Q::fromDouble(r1); std::vector<int> bot, top;
  if (r0 == 0) { bot.push_back(0); s.verts.push_back(V3(q(0), q(0), z0)); }
  else for (int i = 0; i < n; ++i) { bot.push_back((int)s.verts.size()); s.verts.push_back(V3(R0 * dirs[i].first, R0 * dirs[i].second, z0)); }
  for (int i = 0; i < n; ++i) { top.push_back((int)s.verts.size()); s.verts.push_back(V3(R1 * dirs[i].first, R1 * dirs[i].second, z1)); }
  for (int i = 0; i < n; ++i) {
    int j = (i + 1) % n;
    if (r0 == 0) addFace(s, {{bot[0], top[j], top[i]}}); else addFace(s, {{bot[i], bot[j], top[j], top[i]}});
  }
  addFace(s, {top});
  if (r0 != 0) addFace(s, {std::vector<int>(bot.rbegin(), bot.rend())});
  return s;
}
int main(int argc, char** argv) {
  int N = argc > 1 ? atoi(argv[1]) : 100, seed = argc > 2 ? atoi(argv[2]) : 1, fail = 0, checks = 0, done = 0;
  const int only = argc > 3 ? atoi(argv[3]) : -1, most = argc > 4 ? atoi(argv[4]) : 1; const bool tight = argc > 5 && atoi(argv[5]) != 0;
  std::mt19937 rng(seed);
  std::uniform_int_distribution<int> cx(-6, 6), cy(-4, 4), cz(-4, 4), ki(0, 4), shape(0, 2), dir(0, 8), t0i(0, 2), t1i(0, 3), flip(0, 1);
  const Q ks[5] = {q(1, 4), q(1), q(16, 9), q(1, 3), q(3)}, t0s[3] = {q(0), q(1, 2), q(1)}, t1s[4] = {q(3, 2), q(2), q(3), q(4)};
  std::map<std::string, int> refused;
  auto t0c = std::chrono::steady_clock::now();
  auto same = [](const MixedSolid& x, const MixedSolid& y) { MTopo a = analyze(x), b = analyze(y); return a.V == b.V && a.E == b.E && a.F == b.F && a.R == b.R && a.S == b.S && a.closedCurves == b.closedCurves && a.genus == b.genus; };
  for (int it = 0; it < N; ++it) {
    Solid A; int sh = shape(rng);
    if (sh == 0) A = makeBox(q(-3), q(-2), q(-1), q(3), q(2), q(1));
    else if (sh == 1) A = makePrism({{{q(-3), q(-2)}, {q(3), q(-2)}, {q(3), q(0)}, {q(0), q(0)}, {q(0), q(2)}, {q(-3), q(2)}}}, q(-1), q(1));
    else A = makePrism({{{q(-3), q(-2)}, {q(3), q(-2)}, {q(3), q(2)}, {q(-3), q(2)}}, {{q(-1), q(-1)}, {q(-1), q(1)}, {q(1), q(1)}, {q(1), q(-1)}}}, q(-1), q(1));
    int n = 1 + (int)(rng() % most); std::vector<MixedSolid> B; std::vector<Solid> Pin, Pout; std::string desc;
    for (int i = 0; i < n; ++i) {
      Q x = q(cx(rng), 2), y = q(cy(rng), 2), z = q(cz(rng), 2), k = ks[ki(rng)], t0 = t0s[t0i(rng)], t1 = t1s[t1i(rng)]; int d = dir(rng);
      if (tight) { x = q((int)(rng() % 5) - 2, 2); y = q((int)(rng() % 5) - 2, 2); z = q((int)(rng() % 5) - 2, 2); }
      const int what = i == 0 ? 0 : (int)(rng() % 6);  // 0-2: a cone, 3-4: a cylinder, 5: a ball
      if (what == 5) {
        const Q r2s[4] = {q(1, 4), q(9, 16), q(1), q(25, 16)}; const Q r2 = r2s[rng() % 4]; const double rad = std::sqrt(r2.toDouble());
        B.push_back(toMixed(BallSolid{Sphere{V3(x, y, z), r2}}));
        desc += " ball(" + x.str() + "," + y.str() + "," + z.str() + ";r2=" + r2.str() + ")";
        Solid in = latLong(10, 14, rad); double dmin = 1e300;
        for (const auto& f : in.faces) { double n2 = 0; for (int kk = 0; kk < 3; ++kk) n2 += std::pow(f.pl.n[kk].toDouble(), 2); dmin = std::min(dmin, f.pl.d.toDouble() / std::sqrt(n2)); }
        Mat T = translation(x, y, z);
        Pin.push_back(transformed(in, T)); Pout.push_back(transformed(latLong(10, 14, rad * rad / dmin * (1 + 1e-9)), T));
        continue;
      }
      if (what >= 3) {
        const Q r2s[4] = {q(1, 4), q(9, 16), q(1), q(25, 16)}; const Q r2 = r2s[rng() % 4]; const double rad = std::sqrt(r2.toDouble());
        const int ax = (int)(rng() % 4) == 3 ? 2 : (int)(rng() % 3); Q h0 = q(-1 - (int)(rng() % 8), 2), h1 = q(1 + (int)(rng() % 8), 2);
        Mat turn = ax == 2 ? identity() : ax == 0 ? rotation(1, q(1)) : rotation(0, q(1));
        Mat T = translation(x, y, z) * turn; V3 c, a;
        for (int r = 0; r < 3; ++r) { c[r] = T[r][3]; a[r] = T[r][2]; }
        B.push_back(toMixed(CylinderSolid{Cylinder{c, a, r2}, h0, h1}));
        desc += " cyl(" + x.str() + "," + y.str() + "," + z.str() + ";axis=" + a[0].str() + "," + a[1].str() + "," + a[2].str() + ";r2=" + r2.str() + ";h=" + h0.str() + ".." + h1.str() + ")";
        const int NG = 24;
        Pin.push_back(transformed(makeNgonPrism(NG, rad, h0, h1, 0.123 + 0.071 * i), T)); Pout.push_back(transformed(makeNgonPrism(NG, rad / std::cos(PI / NG), h0, h1, 0.123 + 0.071 * i), T));
        continue;
      }
      // local z -> the axis: +-z, +-x, +-y, or a direction between two of them (a rotation by an angle with rational sine and cosine)
      Mat turn = d == 0 ? identity() : d == 1 ? rotation(0, q(1)) * rotation(0, q(1)) : d == 2 ? rotation(1, q(1)) : d == 3 ? rotation(1, q(-1)) : d == 4 ? rotation(0, q(1)) : d == 5 ? rotation(0, q(-1))
               : d == 6 ? rotation(1, q(1, 2)) : d == 7 ? rotation(0, q(1, 3)) : rotation(1, q(1, 2)) * rotation(0, q(1, 2));
      Mat T = translation(x, y, z) * turn; V3 v, a;
      Q sc = flip(rng) ? q(2) : q(1);  // the axis vector need not have length one
      for (int r = 0; r < 3; ++r) { v[r] = T[r][3]; a[r] = T[r][2] * sc; }
      B.push_back(toMixed(ConeSolid{Cone{v, a, k}, t0 / sc, t1 / sc}));
      desc += " cone(apex=" + x.str() + "," + y.str() + "," + z.str() + ";dir=" + std::to_string(d) + ";k=" + k.str() + ";t=" + t0.str() + ".." + t1.str() + ";scale=" + sc.str() + ")";
      const int NG = 24; const double sk = std::sqrt(k.toDouble()), a0 = t0.toDouble() * sk, a1 = t1.toDouble() * sk, in = 1 - 1e-9, out = (1 + 1e-9) / std::cos(PI / NG);
      Pin.push_back(transformed(ngonFrustum(NG, a0 * in, a1 * in, t0, t1, 0.123 + 0.071 * i), T)); Pout.push_back(transformed(ngonFrustum(NG, a0 * out, a1 * out, t0, t1, 0.123 + 0.071 * i), T));
    }
    if (only >= 0 && it != only) continue;
    auto bad = [&](const char* w) { ++fail; std::printf("FAIL it=%d shape=%d %s:%s\n", it, sh, w, desc.c_str()); std::fflush(stdout); };
    try {
      MixedSolid MA = toMixed(A), R = MA, Rr = MA, U = B[0];
      for (int i = 1; i < n; ++i) U = boolean(U, B[i], Op::Union);
      for (int i = 0; i < n; ++i) R = boolean(R, B[i], Op::Difference);
      for (int i = n; i-- > 0;) Rr = boolean(Rr, B[i], Op::Difference);
      MixedSolid I = boolean(MA, U, Op::Intersection), R2 = boolean(MA, U, Op::Difference), W = boolean(MA, U, Op::Union), UmA = boolean(U, MA, Op::Difference);
      MixedSolid back = R.faces.empty() ? I : I.faces.empty() ? R : boolean(R, I, Op::Union);
      ++done;
      auto vol = [](const MixedSolid& m) { return m.faces.empty() ? 0.0 : volume(m); };
      double va = volume(A).toDouble(), vr = vol(R), vu = volume(U), vi = vol(I);
      ++checks; if (!analyze(R).closed || !analyze(I).closed || !analyze(U).closed || !analyze(W).closed || !analyze(UmA).closed) bad("closed");
      ++checks; if (!same(R, Rr) || !same(R, R2)) bad("order");
      ++checks; if (std::fabs(vr - vol(Rr)) > 1e-7 || std::fabs(vr - vol(R2)) > 1e-7 || std::fabs(vr + vi - va) > 1e-7) bad("volume identity");
      ++checks; if (std::fabs(volume(W) - (va + vu - vi)) > 1e-7 || std::fabs(vol(UmA) + vi - vu) > 1e-7) bad("volume identity (union)");
      ++checks; { MTopo tb = analyze(back), ta = analyze(boolean(MA, MA, Op::Union)); if (!(tb.V == ta.V && tb.E == ta.E && tb.F == ta.F && back.cones.empty() && back.cyls.empty() && back.sphs.empty() && std::fabs(volume(back) - va) < 1e-7)) bad("back"); }
      for (const MixedSolid* m : {&R, &I, &W, &UmA}) {
        if (m->faces.empty()) continue;
        ++checks; { double mv = meshVolume(tessellate(*m, 256)), v = volume(*m); if (std::fabs(mv - v) > 5e-3 * std::max(1.0, v)) bad("mesh"); }
        ++checks; if (meshGaps(tessellate(*m, 24)) != 0) bad("mesh gaps");
      }
      Solid lo = A, hi2 = A;
      for (int i = 0; i < n; ++i) { lo = boolean(lo, Pout[i], Op::Difference); hi2 = boolean(hi2, Pin[i], Op::Difference); }
      ++checks; if (!(vr >= volume(lo).toDouble() - 1e-9 && vr <= volume(hi2).toDouble() + 1e-9)) bad("bracket");
      Solid ulo = Pin[0], uhi = Pout[0];
      for (int i = 1; i < n; ++i) { ulo = boolean(ulo, Pin[i], Op::Union); uhi = boolean(uhi, Pout[i], Op::Union); }
      ++checks; if (!(vu >= volume(ulo).toDouble() - 1e-9 && vu <= volume(uhi).toDouble() + 1e-9)) bad("union bracket");
    } catch (const BoolError& e) {
      if (e.stage == "unsupported") ++refused[e.what()];
      else { ++fail; std::printf("EXC it=%d shape=%d [%s] %s:%s\n", it, sh, e.stage.c_str(), e.what(), desc.c_str()); std::fflush(stdout); }
    } catch (const std::exception& e) { ++fail; std::printf("EXC it=%d shape=%d %s:%s\n", it, sh, e.what(), desc.c_str()); std::fflush(stdout); }
  }
  int nref = 0; for (auto& r : refused) nref += r.second;
  std::printf("%d configurations: %d solved, %d refused as unsupported; %d checks, %d failed (%.0f s)\n", N, done, nref, checks, fail, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0c).count());
  for (auto& r : refused) std::printf("  refused %4d x  %s\n", r.second, r.first.c_str());
  std::printf("engines: %llu Booleans, generic engine first %llu, refused there %llu, done again without passing faces through %llu, special-purpose code refused %llu\n", g_engine.calls, g_engine.genericFirst + g_engine.genericRefused, g_engine.genericRefused, g_engine.passRetries, g_engine.fallbacks);
  return fail != 0;
}
