// fuzz_flat.cpp - random Booleans of solids with planar faces only (boxes and prisms over triangles and convex
// quadrilaterals) on a small integer grid, where special positions are the rule: flush faces, edges that overlap,
// vertices on edges, edges resting in faces, solids that only touch. Every pair is solved by the NURBS side's way
// through proved boxes (booleanFreeform) and by the exact Boolean of planar solids (boolean()), and the two are
// compared: volume, closed, shells, genus. "Manifold or not" is compared too, but a difference there alone is counted
// apart and is not a wrong result: where two solids touch along an edge and two of the four faces there lie in one
// plane, boolean() merges those two into one face (the edge then has two faces: manifold by its count), and the way
// through boxes keeps the faces of the patches (four faces along the edge: not manifold). The solid is the same.
//   build/fuzz_flat [N = 200] [seed = 1] [grid = 4] [chain | slant]
// slant: the prisms lean - their direction is (dx, dy, height) with dx, dy in -1 .. 1 - so that walls are not upright
// and other positions come up (a vertex in a vertex with the walls through each other, an edge through a corner of a wall).
// chain: three solids, (A op1 B) op2 C with the nine pairs of operations - the first result is an operand of the
// second, so the way through boxes solves the three solids at once (points on three surfaces); the judge is
// boolean(boolean(A, B, op1), C, op2) on the planar solids.
// Prints every WRONG result, and at the end: solved / refused / wrong, and the reasons of the refusals ranked.
// The exit status is the number of wrong results.
#include "geonel/exact/display.hpp"
#include "geonel/exact/generic.hpp"
#include "geonel/exact/ops.hpp"
#include "geonel/exact/patch_boolean.hpp"
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <random>
#include <string>
using namespace geonel::exact;
static Q q(long long a, long long b = 1) { return Q(BigInt(a), BigInt(b)); }
static V3 v3(Q x, Q y, Q z) { return V3(x, y, z); }
static NurbsCurve polyline(const std::vector<V3>& p) {
  std::vector<Q> k{q(0), q(0)}; for (size_t i = 1; i + 1 < p.size(); ++i) k.push_back(q((long long)i)); k.push_back(q((long long)p.size() - 1)); k.push_back(q((long long)p.size() - 1));
  return NurbsCurve::make(1, k, p, std::vector<Q>(p.size(), q(1)));
}
static double vol0(const MixedSolid& m) { return m.faces.empty() ? 0.0 : volume(m); }
struct Shape { std::string what; MixedSolid m; };
int main(int argc, char** argv) {
  const int N = argc > 1 ? std::atoi(argv[1]) : 200; const unsigned seed = argc > 2 ? (unsigned)std::atoi(argv[2]) : 1u; const int G = argc > 3 ? std::atoi(argv[3]) : 4;
  const bool chain = argc > 4 && std::string(argv[4]) == "chain", slant = argc > 4 && std::string(argv[4]) == "slant";
  const int only = std::getenv("FUZZ_FLAT_ONLY") ? std::atoi(std::getenv("FUZZ_FLAT_ONLY")) : -1;  // (only this one of the N pairs - the same shapes as in the whole run)
  const bool list = std::getenv("FUZZ_FLAT_LIST") != nullptr;  // (one line per Boolean on stderr: which were answered - to compare two versions case by case)
  std::mt19937 rng(seed); auto rnd = [&](int lo, int hi) { return lo + (int)(rng() % (unsigned)(hi - lo + 1)); };
  auto span = [&](int& a, int& b) { do { a = rnd(0, G); b = rnd(0, G); } while (a == b); if (a > b) std::swap(a, b); };
  auto shape = [&]() {
    Shape s; char buf[200]; int z0, z1; span(z0, z1);
    const int kind = rnd(0, 3);
    if (kind == 0) { int x0, x1, y0, y1; span(x0, x1); span(y0, y1); std::snprintf(buf, sizeof buf, "box [%d,%d]x[%d,%d]x[%d,%d]", x0, x1, y0, y1, z0, z1); s.m = toMixed(makeBox(q(x0), q(y0), q(z0), q(x1), q(y1), q(z1))); s.what = buf; return s; }
    for (;;) {  // a prism over a triangle or a strictly convex quadrilateral, counter-clockwise
      const int n = kind == 3 ? 4 : 3; long long X[4], Y[4]; for (int i = 0; i < n; ++i) { X[i] = rnd(0, G); Y[i] = rnd(0, G); }
      bool ok = true; for (int i = 0; i < n && ok; ++i) { const int j = (i + 1) % n, k = (i + 2) % n; if ((X[j] - X[i]) * (Y[k] - Y[j]) - (Y[j] - Y[i]) * (X[k] - X[j]) <= 0) ok = false; }
      if (!ok) continue;
      std::vector<V3> p; std::string w = "prism"; for (int i = 0; i < n; ++i) { p.push_back(v3(q(X[i]), q(Y[i]), q(z0))); std::snprintf(buf, sizeof buf, " (%lld,%lld)", X[i], Y[i]); w += buf; } p.push_back(p.front());
      const int dx = slant ? rnd(-1, 1) : 0, dy = slant ? rnd(-1, 1) : 0;
      std::snprintf(buf, sizeof buf, " z [%d,%d]", z0, z1); s.what = w + buf; if (slant) { std::snprintf(buf, sizeof buf, " leaning (%d,%d)", dx, dy); s.what += buf; }
      s.m = toMixed(extrusionSolid(polyline(p), v3(q(dx), q(dy), q(z1 - z0)))); return s;
    }
  };
  int solved = 0, refused = 0, wrong = 0, counted = 0, judgeRefused = 0, internal = 0, total = 0; std::map<std::string, int> why; std::map<std::string, std::string> example; double worst = 0;
  const auto t0 = std::chrono::steady_clock::now();
  for (int it = 0; it < N; ++it) {
    Shape A = shape(); const Shape B = shape(); Shape C; if (chain) C = shape();
    const std::string Awhat = A.what; const MixedSolid Am = A.m;
    if (only >= 0 && it != only) continue;
    for (const Op op1 : {Op::Union, Op::Intersection, Op::Difference}) for (const Op op : {Op::Union, Op::Intersection, Op::Difference}) {
      if (!chain && op1 != Op::Union) continue;
      MixedSolid G; std::string r; MixedSolid F;
      if (chain) {
        // (the first operation by the way through boxes too: its result carries what it is made of. Refused or empty: not a case.)
        MixedSolid F1, G1; try { G1 = boolean(Am, B.m, op1); if (!booleanFreeform(Am, B.m, op1, F1)) continue; } catch (const std::exception&) { continue; }
        if (F1.faces.empty() || G1.faces.empty()) continue;
        A.m = F1; char b[40]; std::snprintf(b, sizeof b, " (op %d) ", (int)op1); A.what = Awhat + b + B.what;
        try { G = boolean(G1, C.m, op); } catch (const std::exception&) { ++judgeRefused; continue; }
        try { if (!booleanFreeform(A.m, C.m, op, F)) r = "not an operand"; }
        catch (const BoolError& e) { r = e.stage + ": " + e.what(); if (e.stage != "unsupported") ++internal; }
        catch (const std::exception& e) { r = std::string("exception: ") + e.what(); ++internal; }
      } else {
      try { G = boolean(A.m, B.m, op); } catch (const std::exception&) { ++judgeRefused; continue; }
      try { if (!booleanFreeform(A.m, B.m, op, F)) r = "not an operand"; }
      catch (const BoolError& e) { r = e.stage + ": " + e.what(); if (e.stage != "unsupported") ++internal; }
      catch (const std::exception& e) { r = std::string("exception: ") + e.what(); ++internal; }
      }
      const Shape& B2 = chain ? C : B; ++total;
      if (list) std::fprintf(stderr, "%d %d %d %s\n", it, (int)op1, (int)op, r.empty() ? "answered" : r.c_str());
      if (!r.empty()) {
        ++refused;
        // (the reason without what differs from case to case: numbers)
        std::string k; for (char c : r) k += (c >= '0' && c <= '9') ? '#' : c; if (k.size() > 230) k.resize(230);
        if (!why.count(k)) { char b[40]; std::snprintf(b, sizeof b, ", op %d", (int)op); example[k] = A.what + "  /  " + B2.what + b; }
        ++why[k]; continue;
      }
      const double vf = vol0(F), vg = vol0(G), d = std::fabs(vf - vg) / std::max(1.0, vg); bool same = d < 1e-6;  // (the volume of a result through boxes is integrated over vertices known as boxes: about 1e-8 of the solid's size)
      bool edgeOnly = false;  // the same solid, an edge of contact counted differently (see the head of this file)
      if (same) { if (F.faces.empty() || G.faces.empty()) same = F.faces.empty() && G.faces.empty(); else { const MTopo a = analyze(F), b = analyze(G); same = a.closed && b.closed && a.S == b.S && a.genus == b.genus; edgeOnly = same && a.manifold != b.manifold; } }
      if (same) { ++solved; worst = std::max(worst, d); if (edgeOnly) { ++counted; std::printf("(manifold or not differs) %d: %s  /  %s, op %d\n", it, A.what.c_str(), B2.what.c_str(), (int)op); } }
      else { ++wrong; std::printf("WRONG %d: %s  /  %s, op %d: volume %.9f against %.9f", it, A.what.c_str(), B2.what.c_str(), (int)op, vf, vg);
        if (!F.faces.empty() && !G.faces.empty()) { const MTopo a = analyze(F), b = analyze(G); std::printf("; closed %d / %d, shells %zu / %zu, genus %lld / %lld, manifold %d / %d", (int)a.closed, (int)b.closed, a.S, b.S, a.genus, b.genus, (int)a.manifold, (int)b.manifold); }
        std::printf("\n"); std::fflush(stdout); }
    }
  }
  std::vector<std::pair<int, std::string>> rank; for (const auto& kv : why) rank.push_back({kv.second, kv.first}); std::sort(rank.rbegin(), rank.rend());
  std::printf("fuzz_flat seed %u, grid %d: %d pairs, %d Booleans: %d solved (%d of them with an edge of contact counted differently), %d refused (%d of them not as unsupported), %d WRONG (%d more where the planar Boolean itself refused); worst volume difference %.1e; %.1f s\n",
              seed, G, N, total, solved, counted, refused, internal, wrong, judgeRefused, worst, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
  for (const auto& r : rank) std::printf("  %4d  %s\n        e.g. %s\n", r.first, r.second.c_str(), example[r.second].c_str());
  return wrong;
}
