// fuzz_patch.cpp - random Booleans of solids with faces on NURBS patches (M5), on a half-integer grid where special
// positions are frequent: planes through the sides the patches share, tools touching, flush faces. Every result is
// compared with the same Boolean on the kernel's own surfaces (the twin), and the parts must add up.
//   build/fuzz_patch [N = 40] [seed = 1] [nn | hi]
//     nn: the tool is a NURBS solid too.
//     hi: patches of higher degree (a revolved cubic, 3 x 2) against NURBS tools - boolean() takes the way through
//         proved boxes (patch_boolean.hpp). The twin is the same solid with the tool on the kernel's own surface, solved
//         by the generic engine (exact, slow: minutes per configuration).
// Prints the configurations that fail (a wrong result), those that are refused (also those where the twin on the
// kernel's own surfaces is refused: nothing to compare with) and those that take more than 20 s;
// the exit status is the number of failures.
#include "geonel/exact/display.hpp"
#include "geonel/exact/generic.hpp"
#include "geonel/exact/ops.hpp"
#include "geonel/exact/patch_boolean.hpp"
#include <chrono>
#include <cstdio>
#include <random>
#include <string>
using namespace geonel::exact;
static Q q(long long a, long long b = 1) { return Q(BigInt(a), BigInt(b)); }
static std::vector<Q> qs(std::initializer_list<long long> v) { std::vector<Q> r; for (long long x : v) r.push_back(q(x)); return r; }
static V3 v3(Q x, Q y, Q z) { return V3(x, y, z); }
static NurbsCurve circle3(const V3& c, const V3& e1, const V3& e2, const Q& r) {
  const long long X[9] = {1, 1, 0, -1, -1, -1, 0, 1, 1}, Y[9] = {0, 1, 1, 1, 0, -1, -1, -1, 0}, W[9] = {1, 1, 2, 2, 4, 4, 8, 8, 16};
  std::vector<V3> p; std::vector<Q> w;
  for (int i = 0; i < 9; ++i) { p.push_back(c + e1 * (r * q(X[i])) + e2 * (r * q(Y[i]))); w.push_back(q(W[i])); }
  return NurbsCurve::make(2, qs({0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4}), p, w);
}
static NurbsCurve halfCircleXZ(const Q& r) {
  const long long X[5] = {0, 1, 1, 1, 0}, Z[5] = {-1, -1, 0, 1, 1}, W[5] = {1, 1, 2, 2, 4};
  std::vector<V3> p; std::vector<Q> w;
  for (int i = 0; i < 5; ++i) { p.push_back(v3(r * q(X[i]), q(0), r * q(Z[i]))); w.push_back(q(W[i])); }
  return NurbsCurve::make(2, qs({0, 0, 0, 1, 1, 2, 2, 2}), p, w);
}
static NurbsCurve polyline(const std::vector<V3>& p) {
  std::vector<Q> k{q(0)}; for (size_t i = 0; i < p.size(); ++i) k.push_back(q((long long)i)); k.push_back(q((long long)p.size() - 1));
  return NurbsCurve::make(1, k, p);
}
static double vol(const MixedSolid& m) { return m.faces.empty() ? 0.0 : volume(m); }

int main(int argc, char** argv) {
  const int N = argc > 1 ? std::atoi(argv[1]) : 40; const unsigned seed = argc > 2 ? (unsigned)std::atoi(argv[2]) : 1;
  const bool hi = argc > 3 && std::string(argv[3]) == "hi";
  const bool nn = hi || (argc > 3 && std::string(argv[3]) == "nn");  // the tool as NURBS patches too
  const V3 O = v3(q(0), q(0), q(0)), EX = v3(q(1), q(0), q(0)), EY = v3(q(0), q(1), q(0)), EZ = v3(q(0), q(0), q(1));
  struct S { const char* name; MixedSolid n, t; };
  const MixedSolid vase = toMixed(solidOfRevolution(NurbsCurve::make(3, qs({0, 0, 0, 0, 1, 2, 2, 2, 2}), {v3(q(1), q(0), q(0)), v3(q(3), q(0), q(1)), v3(q(1, 2), q(0), q(2)), v3(q(2), q(0), q(3)), v3(q(1), q(0), q(4))}), O, EZ));
  const std::vector<S> solids = hi ? std::vector<S>{{"vase", vase, vase}} : std::vector<S>{
    {"cylinder", toMixed(extrusionSolid(circle3(O, EX, EY, q(2)), v3(q(0), q(0), q(3)))), toMixed(CylinderSolid{Cylinder{O, EZ, q(4)}, q(0), q(3)})},
    {"sphere", toMixed(solidOfRevolution(halfCircleXZ(q(2)), O, EZ)), toMixed(BallSolid{Sphere{O, q(4)}})},
    {"torus", toMixed(solidOfRevolution(circle3(v3(q(2), q(0), q(0)), EX, EZ, q(1)), O, EZ)), toMixed(TorusSolid{Torus{O, EZ, q(2), q(1)}})},
    {"box of flat patches", toMixed(extrusionSolid(polyline({v3(q(-2), q(-2), q(0)), v3(q(2), q(-2), q(0)), v3(q(2), q(2), q(0)), v3(q(-2), q(2), q(0)), v3(q(-2), q(-2), q(0))}), v3(q(0), q(0), q(3)))), toMixed(makeBox(q(-2), q(-2), q(0), q(2), q(2), q(3)))},
  };
  std::mt19937 rng(seed);
  auto ri = [&](int lo, int hi) { return (long long)(lo + (int)(rng() % (unsigned)(hi - lo + 1))); };
  int solved = 0, refused = 0, failed = 0, twinRefused = 0; double worst = 0, secs = 0;
  for (int it = 0; it < N; ++it) {
    const S& s = solids[(size_t)ri(0, (int)solids.size() - 1)];
    // the tool: a box, a ball, or a cylinder along a coordinate axis - on the half-integer grid
    MixedSolid B, Bt; char desc[160]; const int kind = (int)ri(0, 3);
    if (kind <= 1) { const long long x0 = ri(-6, 4), y0 = ri(-6, 4), z0 = ri(-4, 5), dx = ri(1, 8), dy = ri(1, 8), dz = ri(1, 8); B = toMixed(makeBox(q(x0, 2), q(y0, 2), q(z0, 2), q(x0 + dx, 2), q(y0 + dy, 2), q(z0 + dz, 2))); std::snprintf(desc, sizeof desc, "box [%lld,%lld]x[%lld,%lld]x[%lld,%lld]/2", x0, x0 + dx, y0, y0 + dy, z0, z0 + dz); }
    else if (kind == 2) { const long long cx = ri(-5, 5), cy = ri(-5, 5), cz = ri(-3, 6), r = ri(1, 5); B = toMixed(BallSolid{Sphere{v3(q(cx, 2), q(cy, 2), q(cz, 2)), q(r * r, 4)}}); std::snprintf(desc, sizeof desc, "ball c=(%lld,%lld,%lld)/2 r=%lld/2", cx, cy, cz, r); }
    else { const int ax = (int)ri(0, 2); const long long a = ri(-5, 5), b = ri(-5, 5), r = ri(1, 4); const V3 c = ax == 0 ? v3(q(0), q(a, 2), q(b, 2)) : ax == 1 ? v3(q(a, 2), q(0), q(b, 2)) : v3(q(a, 2), q(b, 2), q(0)); B = toMixed(CylinderSolid{Cylinder{c, ax == 0 ? EX : ax == 1 ? EY : EZ, q(r * r, 4)}, q(-5), q(6)}); std::snprintf(desc, sizeof desc, "cylinder along %c through (%lld,%lld)/2 r=%lld/2", "xyz"[ax], a, b, r); }
    if (nn) {  // the tool as patches too (NURBS x NURBS): a ball or a cylinder along a coordinate axis, with its twin on the kernel's own surface
      const int k2 = (int)ri(0, 2);
      if (k2 == 0) { const long long cx = ri(-5, 5), cy = ri(-5, 5), cz = ri(-3, 6), r = ri(1, 5); const V3 c = v3(q(cx, 2), q(cy, 2), q(cz, 2));
        std::vector<V3> hp; std::vector<Q> hw; const long long HX[5] = {0, 1, 1, 1, 0}, HZ[5] = {-1, -1, 0, 1, 1}, HW[5] = {1, 1, 2, 2, 4};
        for (int i = 0; i < 5; ++i) { hp.push_back(c + v3(q(r, 2) * q(HX[i]), q(0), q(r, 2) * q(HZ[i]))); hw.push_back(q(HW[i])); }
        B = toMixed(solidOfRevolution(NurbsCurve::make(2, qs({0, 0, 0, 1, 1, 2, 2, 2}), hp, hw), c, EZ)); Bt = toMixed(BallSolid{Sphere{c, q(r * r, 4)}}); std::snprintf(desc, sizeof desc, "NURBS ball c=(%lld,%lld,%lld)/2 r=%lld/2", cx, cy, cz, r); }
      else { const int ax = (int)ri(0, 2); const long long a = ri(-5, 5), b = ri(-5, 5), r = ri(1, 4);
        const V3 c = ax == 0 ? v3(q(-5), q(a, 2), q(b, 2)) : ax == 1 ? v3(q(a, 2), q(-5), q(b, 2)) : v3(q(a, 2), q(b, 2), q(-5)), d = ax == 0 ? EX : ax == 1 ? EY : EZ, e1 = ax == 0 ? EY : ax == 1 ? EZ : EX, e2 = ax == 0 ? EZ : ax == 1 ? EX : EY;
        B = toMixed(extrusionSolid(circle3(c, e1, e2, q(r, 2)), d * q(11))); Bt = toMixed(CylinderSolid{Cylinder{c, d, q(r * r, 4)}, q(0), q(11)}); std::snprintf(desc, sizeof desc, "NURBS cylinder along %c through (%lld,%lld)/2 r=%lld/2", "xyz"[ax], a, b, r); }
    } else Bt = B;
    const Op op = (Op)ri(0, 2); const char* on = op == Op::Union ? "+" : op == Op::Intersection ? "*" : "-";
    if (hi) { try { boolean(s.n, B, op); } catch (const std::exception& e) { ++refused; std::printf("refused %d: %s %s %s: %s\n", it, s.name, on, desc, e.what()); std::fflush(stdout); continue; } }
    // (hi: the referee is the generic engine itself - boolean() would send this pair through the boxes too)
    MixedSolid T; try { T = hi ? booleanGeneric(s.t, Bt, op) : boolean(s.t, Bt, op); } catch (const std::exception& e) { ++twinRefused; std::printf("twin refused %d: %s %s %s: %s\n", it, s.name, on, desc, e.what()); continue; }
    const auto t0 = std::chrono::steady_clock::now();
    try {
      const MixedSolid R = boolean(s.n, B, op); const double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); secs += dt;
      if (dt > 20) std::printf("slow %d: %s %s %s: %.0f s\n", it, s.name, on, desc, dt);
      const double v = vol(R), vt = vol(T); const MTopo t = analyze(R), tt = analyze(T);
      if (hi && !R.faces.empty() && !hasBoxedVertices(R)) std::printf("note %d: %s %s %s: solved by the generic engine, not through boxes\n", it, s.name, on, desc);
      const bool ok = t.closed && std::fabs(v - vt) <= 1e-6 * std::max(1.0, std::fabs(vt)) && (R.faces.empty() || meshGaps(tessellate(R, 32)) == 0) && (tt.bare > 0 || t.bare > 0 || t.genus == tt.genus);
      worst = std::max(worst, std::fabs(v - vt) / std::max(1.0, std::fabs(vt)));
      if (ok) ++solved; else { ++failed; std::printf("FAILED %d: %s %s %s: closed=%d volume %.9f (twin %.9f) genus %lld (twin %lld)\n", it, s.name, on, desc, (int)t.closed, v, vt, t.genus, tt.genus); }
    } catch (const std::exception& e) { ++refused; std::printf("refused %d: %s %s %s: %s\n", it, s.name, on, desc, e.what()); }
    std::fflush(stdout);
  }
  std::printf("fuzz_patch seed %u: %d configurations: %d solved, %d refused, %d FAILED (%d more where the twin itself was refused); worst volume difference %.1e; %.1f s\n", seed, N, solved, refused, failed, twinRefused, worst, secs);
  return failed;
}
