// fuzz_nurbs.cpp — random pairs of a ball, a torus, a cylinder and a box (as NURBS solids, placed on a grid of rationals), their three
// Booleans by booleanClosed (nurbs_boolean.hpp) against the kernel's Booleans of the same shapes as analytic solids:
// volume, shells, genus. Usage: fuzz_nurbs <seed> <count> [only this one, or -1] [half]. Exit code 1 when a pair differs.
#include "geonel/exact/nurbs_boolean.hpp"
#include "geonel/exact/patch_solid.hpp"
#include <chrono>
#include <cstdio>
#include <random>
using namespace geonel::exact;
static Q q(long long a, long long b = 1) { return Q(BigInt(a), BigInt(b)); }
static V3 v3(Q x, Q y, Q z) { return V3(x, y, z); }
static const V3 EX = v3(q(1), q(0), q(0)), EZ = v3(q(0), q(0), q(1));
static NurbsCurve polyline(const std::vector<V3>& p) { std::vector<Q> k{q(0)}; for (size_t i = 0; i < p.size(); ++i) k.push_back(q((long long)i)); k.push_back(q((long long)p.size() - 1)); return NurbsCurve::make(1, k, p); }
static NurbsCurve circleAt(const V3& c, const V3& e1, const V3& e2, const Q& r) {
  const long long X[9] = {1, 1, 0, -1, -1, -1, 0, 1, 1}, Y[9] = {0, 1, 1, 1, 0, -1, -1, -1, 0}, W[9] = {1, 1, 2, 2, 4, 4, 8, 8, 16};
  std::vector<V3> p; std::vector<Q> w; for (int i = 0; i < 9; ++i) { p.push_back(c + e1 * (r * q(X[i])) + e2 * (r * q(Y[i]))); w.push_back(q(W[i])); }
  std::vector<Q> k; for (int x : {0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4}) k.push_back(q(x));
  return NurbsCurve::make(2, k, p, w);
}
static NurbsSolid ball(const V3& c, const Q& r) {
  const long long X[5] = {0, 1, 1, 1, 0}, Z[5] = {-1, -1, 0, 1, 1}, W[5] = {1, 1, 2, 2, 4};
  std::vector<V3> p; std::vector<Q> w; for (int i = 0; i < 5; ++i) { p.push_back(c + v3(r * q(X[i]), q(0), r * q(Z[i]))); w.push_back(q(W[i])); }
  std::vector<Q> k; for (int x : {0, 0, 0, 1, 1, 2, 2, 2}) k.push_back(q(x));
  return solidOfRevolution(NurbsCurve::make(2, k, p, w), c, EZ);
}
static std::string g_desc;
struct Shape { NurbsSolid n; MixedSolid m; const char* name; };
int main(int argc, char** argv) {
  const int seed = argc > 1 ? std::atoi(argv[1]) : 1, count = argc > 2 ? std::atoi(argv[2]) : 20, only = argc > 3 ? std::atoi(argv[3]) : -1; const bool half = argc > 4;  // a fifth argument: place the shapes on the half-integer grid (aligned shapes: seams, corners and faces meet)
  std::mt19937 rng(seed); std::uniform_int_distribution<int> C(half ? -5 : -22, half ? 5 : 22), K(0, 3), Rr(half ? 2 : 8, half ? 4 : 24); const int dc = half ? 2 : 23, dr = half ? 2 : 19;
  auto make = [&](int kind) {
    const int a = C(rng); const int b = C(rng); const int c = C(rng); const int rr = Rr(rng); g_desc += " kind " + std::to_string(kind) + " o (" + std::to_string(a) + "," + std::to_string(b) + "," + std::to_string(c) + ")/23 r " + std::to_string(rr) + "/19;";
    const V3 o = v3(q(a, dc), q(b, dc), q(c, dc)); const Q r = q(rr, dr);
    if (kind == 0) return Shape{ball(o, r), toMixed(BallSolid{Sphere{o, r * r}}), "ball"};
    if (kind == 1) return Shape{solidOfRevolution(circleAt(o + EX * (r * q(2)), EX, EZ, r * q(1, 2)), o, EZ), toMixed(TorusSolid{Torus{o, EZ, r * q(2), r * q(1, 2)}}), "torus"};
    if (kind == 2) return Shape{solidOfRevolution(polyline({o + EX * r, o + EX * r + EZ * (r * q(2))}), o, EZ), toMixed(CylinderSolid{Cylinder{o, EZ, r * r}, q(0), r * q(2)}), "cylinder"};
    return Shape{extrusionSolid(polyline({o, o + v3(r, q(0), q(0)), o + v3(r, r * q(3, 2), q(0)), o + v3(q(0), r * q(3, 2), q(0)), o}), v3(q(0), q(0), r * q(2))), toMixed(makeBox(o[0], o[1], o[2], o[0] + r, o[1] + r * q(3, 2), o[2] + r * q(2))), "box"};
  };
  int done = 0, refused = 0, bad = 0, kernelRefused = 0, trivial = 0; const std::vector<Op> ops{Op::Intersection, Op::Union, Op::Difference};
  for (int it = 0; it < count; ++it) {
    g_desc.clear(); const int ka = K(rng); const int kb = K(rng); const Shape A = make(ka); const Shape B = make(kb);
    if (only >= 0 && it != only) continue; if (only >= 0) std::printf("%s\n", g_desc.c_str());
    const auto t0 = std::chrono::steady_clock::now(); std::vector<NurbsBoolean> v; std::string why;
    try { v = booleanClosed(A.n, B.n, ops); } catch (const ncut_detail::Unsupported& e) { why = e.what(); } catch (const std::exception& e) { why = std::string("EXCEPTION ") + e.what(); }
    const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    if (!why.empty()) { ++refused; std::printf("%3d %s x %s: refused: %s  [%.1f s]\n", it, A.name, B.name, why.c_str() + (why.rfind(": ") == std::string::npos ? 0 : why.rfind(": ") + 2), sec); std::fflush(stdout); if (why.rfind("EXCEPTION", 0) == 0) ++bad; continue; }
    bool ok = true, kr = false; double worst = 0;
    for (int k = 0; k < 3 && !kr; ++k) {
      try { const MixedSolid M = boolean(A.m, B.m, ops[k]); const MTopo t = analyze(M); const double vol = M.faces.empty() ? 0 : volume(M); worst = std::max(worst, std::fabs(vol - v[k].volume));
        if (!v[k].closed || t.S != v[k].S || (t.bare == 0 && t.genus != v[k].genus) || std::fabs(vol - v[k].volume) > 2e-5 * (1 + vol)) { ok = false; std::printf("    %s: volume %.8f / %.8f shells %zu / %zu genus %lld / %lld closed %d\n", k == 0 ? "and" : k == 1 ? "or" : "minus", v[k].volume, vol, v[k].S, t.S, v[k].genus, t.genus, (int)v[k].closed); }
      } catch (const std::exception& e) { kr = true; }
    }
    if (kr) { ++kernelRefused; continue; }
    ++done; if (v[0].curves == 0) ++trivial; if (!ok) ++bad;
    std::printf("%3d %s x %s: curves %d, worst %.1e %s  [%.1f s]\n", it, A.name, B.name, v[0].curves, worst, ok ? "" : "<-- DIFFER", sec); std::fflush(stdout);
  }
  std::printf("seed %d: %d compared (%d without any curve), %d refused, %d where the kernel refused, %d BAD\n", seed, done, trivial, refused, kernelRefused, bad);
  return bad ? 1 : 0;
}
