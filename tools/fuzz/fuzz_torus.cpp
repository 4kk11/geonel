// fuzz_torus.cpp — searches for failures of the generic engine on tori.
//
// A block gets a torus (centre on a half-integer grid, axis along x, y or z or a diagonal of a coordinate plane, radii
// from short lists) and often a second tool (a cylinder along a coordinate axis, a ball, a cone or a second torus) on the same
// grid. So seams, tubes, axes and faces of the block often meet in special positions. Every configuration is judged by
// identities between the results (which also feeds results with faces on tori back in as operands), by the display mesh
// and by a volume counted on a grid in doubles (an independent judge). A failure prints the configuration.
// Configurations refused as "unsupported" are counted by reason.
//
//   usage: fuzz_torus [configurations = 50] [seed = 1] [only this one = -1] [two tori = 0]
#include "geonel/exact/display.hpp"
#include <chrono>
#include <cstdio>
#include <functional>
#include <map>
#include <random>
#include <string>
using namespace geonel::exact;
static Q q(long long a, long long b = 1) { return Q(BigInt(a), BigInt(b)); }
static double vol(const MixedSolid& m) { return m.faces.empty() ? 0.0 : volume(m); }
using In = std::function<bool(double, double, double)>;
static double grid(const In& in, const double lo[3], const double hi[3], int n) {
  long long cnt = 0; const double h[3] = {(hi[0] - lo[0]) / n, (hi[1] - lo[1]) / n, (hi[2] - lo[2]) / n};
  for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) for (int k = 0; k < n; ++k) cnt += in(lo[0] + (i + 0.5) * h[0], lo[1] + (j + 0.5) * h[1], lo[2] + (k + 0.5) * h[2]);
  return cnt * h[0] * h[1] * h[2];
}
int main(int argc, char** argv) {
  int N = argc > 1 ? atoi(argv[1]) : 50, seed = argc > 2 ? atoi(argv[2]) : 1, fail = 0, checks = 0, done = 0;
  const int only = argc > 3 ? atoi(argv[3]) : -1;
  const bool twoTori = argc > 4 && atoi(argv[4]) != 0;  // a second torus as the second tool: two tori that cross take minutes per Boolean
  std::mt19937 rng(seed);
  std::uniform_int_distribution<int> c4(-4, 4), c2(-2, 2), ax(0, 5), rR(0, 2), rr(0, 2), tool(0, 5), ri(0, 2), hh(1, 6);
  const Q Rs[3] = {q(1), q(3, 2), q(2)}, rs[3] = {q(1, 4), q(1, 2), q(3, 4)}, r2s[3] = {q(1, 4), q(9, 16), q(1)};
  const Q ks[3] = {q(1), q(1, 3), q(1, 4)};  // (radius / height)^2
  const V3 axes[6] = {V3(q(0), q(0), q(1)), V3(q(1), q(0), q(0)), V3(q(0), q(1), q(0)), V3(q(0), q(0), q(1)), V3(q(1), q(1), q(0)), V3(q(0), q(1), q(-1))};
  std::map<std::string, int> refused;
  auto t0 = std::chrono::steady_clock::now();
  for (int it = 0; it < N; ++it) {
    const MixedSolid A = toMixed(makeBox(q(-3), q(-3), q(-1), q(3), q(3), q(1)));
    const double lo[3] = {-3, -3, -1}, hi[3] = {3, 3, 1};
    std::string desc; std::vector<MixedSolid> B; std::vector<In> ins;
    auto addTorus = [&]() {
      const V3 c(q(c4(rng), 2), q(c4(rng), 2), q(c2(rng), 2)), a = axes[ax(rng)]; Q R = Rs[rR(rng)], r = rs[rr(rng)];
      if (!(r < R)) r = q(1, 4);
      B.push_back(toMixed(TorusSolid{Torus{c, a, R, r}}));
      desc += " torus(" + c[0].str() + "," + c[1].str() + "," + c[2].str() + ";axis=" + a[0].str() + "," + a[1].str() + "," + a[2].str() + ";R=" + R.str() + ";r=" + r.str() + ")";
      const double cd[3] = {c[0].toDouble(), c[1].toDouble(), c[2].toDouble()}, ad[3] = {a[0].toDouble(), a[1].toDouble(), a[2].toDouble()}, Rd = R.toDouble(), rd = r.toDouble();
      const double al = std::sqrt(ad[0] * ad[0] + ad[1] * ad[1] + ad[2] * ad[2]);
      ins.push_back([=](double x, double y, double z) { const double w[3] = {x - cd[0], y - cd[1], z - cd[2]}; const double h = (w[0] * ad[0] + w[1] * ad[1] + w[2] * ad[2]) / al, rho = std::sqrt(std::max(0.0, w[0] * w[0] + w[1] * w[1] + w[2] * w[2] - h * h)) - Rd; return rho * rho + h * h <= rd * rd; });
    };
    addTorus();
    const int tk = tool(rng);
    if (tk == 0 || tk == 1) {  // a cylinder along z, x or y
      const int a = tk == 0 ? 0 : 1 + (int)(rng() % 2); const V3 c(q(c4(rng), 2), q(c4(rng), 2), q(c2(rng), 2)); const Q r2 = r2s[ri(rng)], h0 = q(-hh(rng), 1), h1 = q(hh(rng), 1);
      B.push_back(toMixed(CylinderSolid{Cylinder{c, axes[a], r2}, h0, h1}));
      desc += " cyl(" + c[0].str() + "," + c[1].str() + "," + c[2].str() + ";axis=" + std::to_string(a) + ";r2=" + r2.str() + ";h=" + h0.str() + ".." + h1.str() + ")";
      const double cd[3] = {c[0].toDouble(), c[1].toDouble(), c[2].toDouble()}, r2d = r2.toDouble(), h0d = h0.toDouble(), h1d = h1.toDouble(); const int k = a == 0 ? 2 : a == 1 ? 0 : 1;
      ins.push_back([=](double x, double y, double z) { const double w[3] = {x - cd[0], y - cd[1], z - cd[2]}; const double h = w[k], d2 = w[0] * w[0] + w[1] * w[1] + w[2] * w[2] - h * h; return d2 <= r2d && h >= h0d && h <= h1d; });
    } else if (tk == 2) {  // a ball
      const V3 c(q(c4(rng), 2), q(c4(rng), 2), q(c2(rng), 2)); const Q r2 = r2s[ri(rng)];
      B.push_back(toMixed(BallSolid{Sphere{c, r2}}));
      desc += " ball(" + c[0].str() + "," + c[1].str() + "," + c[2].str() + ";r2=" + r2.str() + ")";
      const double cd[3] = {c[0].toDouble(), c[1].toDouble(), c[2].toDouble()}, r2d = r2.toDouble();
      ins.push_back([=](double x, double y, double z) { return (x - cd[0]) * (x - cd[0]) + (y - cd[1]) * (y - cd[1]) + (z - cd[2]) * (z - cd[2]) <= r2d; });
    } else if (tk == 3 && twoTori) addTorus();
#ifndef FUZZ_NO_CONE
    else if (tk == 4) {  // a cone along z: apex on the grid, opening 90, 60 or 53 degrees, pointing up or down
      const V3 c(q(c4(rng), 2), q(c4(rng), 2), q(c2(rng), 2)); const Q k = ks[ri(rng)], t1 = q(hh(rng), 1); const bool down = rng() % 2;
      B.push_back(toMixed(ConeSolid{Cone{c, V3(q(0), q(0), q(down ? -1 : 1)), k}, q(0), t1}));
      desc += " cone(" + c[0].str() + "," + c[1].str() + "," + c[2].str() + ";" + (down ? "down" : "up") + ";k=" + k.str() + ";t=0.." + t1.str() + ")";
      const double cd[3] = {c[0].toDouble(), c[1].toDouble(), c[2].toDouble()}, kd = k.toDouble(), td = t1.toDouble(), sg = down ? -1 : 1;
      ins.push_back([=](double x, double y, double z) { const double h = sg * (z - cd[2]); return h >= 0 && h <= td && (x - cd[0]) * (x - cd[0]) + (y - cd[1]) * (y - cd[1]) <= kd * h * h; });
    }
#endif
    if (only >= 0 && it != only) continue;
    if (only >= 0) { std::printf("it=%d:%s\n", it, desc.c_str()); std::fflush(stdout); }
    auto bad = [&](const char* w) { ++fail; std::printf("FAIL it=%d %s:%s\n", it, w, desc.c_str()); std::fflush(stdout); };
    std::string step;  // the Boolean that is running (named in the report of an exception)
    auto run = [&](const char* name, const MixedSolid& x, const MixedSolid& y, Op op) { step = name; return boolean(x, y, op); };
    try {
      const int n = (int)B.size();
      MixedSolid R = A, Rr = A;
      for (int i = 0; i < n; ++i) R = run(i ? "(A-B0)-B1" : "A-B0", R, B[i], Op::Difference);
      for (int i = n; i-- > 0;) Rr = run(i ? "A-B1" : "(A-B1)-B0", Rr, B[i], Op::Difference);
      MixedSolid U = B[0]; for (int i = 1; i < n; ++i) U = run("B0+B1", U, B[i], Op::Union);
      MixedSolid I = run("A&(B0+B1)", A, U, Op::Intersection), back = run("R+I", R, I, Op::Union);
      ++done;
      const double va = 72, vr = vol(R);
      ++checks; if ((!R.faces.empty() && !analyze(R).closed) || (!I.faces.empty() && !analyze(I).closed) || !analyze(U).closed) bad("closed");
      ++checks; if (std::fabs(vr - vol(Rr)) > 2e-4 || std::fabs(vr + vol(I) - va) > 2e-4) { bad("volume identity"); std::printf("   %.6f %.6f %.6f\n", vr, vol(Rr), vol(I)); }
      ++checks; if (std::fabs(vol(back) - va) > 2e-4 || !back.tori.empty()) bad("back");
      ++checks; { const double mv = R.faces.empty() ? 0 : meshVolume(tessellate(R, 192)); if (std::fabs(mv - vr) > 6e-3 * std::max(1.0, vr)) bad("mesh"); }
      ++checks; if (!R.faces.empty() && (meshGaps(tessellate(R, 24)) != 0 || meshGaps(tessellate(R, 96)) != 0)) bad("mesh gaps");
      ++checks; { const double g = grid([&](double x, double y, double z) { for (const In& f : ins) if (f(x, y, z)) return false; return true; }, lo, hi, 150); if (std::fabs(g - vr) > 0.06) { bad("grid"); std::printf("   volume %.5f, grid %.5f\n", vr, g); } }
    } catch (const BoolError& e) {
      if (e.stage == "unsupported") ++refused[e.what()];
      else { ++fail; std::printf("EXC it=%d in %s [%s] %s:%s\n", it, step.c_str(), e.stage.c_str(), e.what(), desc.c_str()); std::fflush(stdout); }
    } catch (const std::exception& e) { ++fail; std::printf("EXC it=%d in %s [std] %s:%s\n", it, step.c_str(), e.what(), desc.c_str()); std::fflush(stdout); }
    if ((it + 1) % 10 == 0) { std::printf("  ... %d configurations, %d failed, %.0f s\n", it + 1, fail, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count()); std::fflush(stdout); }
  }
  int nref = 0; for (auto& [w, c] : refused) nref += c;
  std::printf("%d configurations: %d solved, %d refused as unsupported; %d checks, %d failed (%.0f s)\n", N, done, nref, checks, fail, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
  for (auto& [w, c] : refused) std::printf("  %4d  %s\n", c, w.c_str());
  std::printf("engines: %llu Booleans, generic engine first %llu, refused there %llu, done again without passing faces through %llu, special-purpose code refused %llu\n", g_engine.calls, g_engine.genericFirst + g_engine.genericRefused, g_engine.genericRefused, g_engine.passRetries, g_engine.fallbacks);
  return fail ? 1 : 0;
}
