// e7_shell_out.cpp — (exit 1 only for missing points away from the concave edges, where a sharp offset may rightly leave out what is
// deeper than d: e7_shell_94.step 263 such points, a real error; e7_shell_369.step 0, withdrawn)
// offsetSolid(S, -d) of a scaled union of two tori (3 NURBS faces) leaves out part of what lies deeper than d,
// and shellSolid(S, d) (= S without that) gets a hollow that is too small: the wall is thicker than d in places. Volumes agree
// with each other (V(shell) = V(S) - V(offset)), fastCheck passes: only a distance that is not the engine's shows it.
// The judge: the distance to a fine triangle mesh of S (turn 0.05), brute force; points on a 30^3 grid.
//   g++ -std=c++17 -O2 -Iinclude/ek -o e7 tests/chain_cases/e7_shell_out.cpp -lpthread && ./e7 tests/chain_cases/e7_shell_94.step
// Found by tools/fb/fb_chain 94 0 0 1 (the input of step 3, written by CHAIN_DUMP). Exit 1 while points are missing.
#include "../tests_fast_chain.hpp"
#include <fstream>
#include <sstream>
using namespace fb;
static double segd(P3 p, P3 a, P3 b) { P3 ab = b - a; double t = std::max(0.0, std::min(1.0, dot(p - a, ab) / dot(ab, ab))); P3 c = a + ab * t; return std::sqrt(dot(p - c, p - c)); }
static double trid(P3 p, const chain::Tri& t) { P3 n = cross(t.b - t.a, t.c - t.a); double L = std::sqrt(dot(n, n)); n = n * (1 / L); double h = dot(p - t.a, n); P3 q = p - n * h;
  auto side = [&](P3 a, P3 b) { return dot(cross(b - a, q - a), n) >= 0; }; if (side(t.a, t.b) && side(t.b, t.c) && side(t.c, t.a)) return std::fabs(h);
  return std::min({segd(p, t.a, t.b), segd(p, t.b, t.c), segd(p, t.c, t.a)}); }
int main(int argc, char** argv) { std::ifstream in(argv[1]); std::stringstream ss; ss << in.rdbuf(); Solid S = readStepFast(ss.str()).at(0).s; const double d = argc > 2 ? std::atof(argv[2]) : 0.079412504380877824;  // (e7_shell_369.step: 0.038608992956442843)
  Solid R = shellSolid(S, d); const P3 q{0.182318, 0.375084, 1.75787};
  std::vector<chain::Tri> TS, TR; chain::meshOf(S, TS); chain::meshOf(R, TR);
  double ds = 1e9, dr = 1e9; for (auto& t : TS) ds = std::min(ds, trid(q, t)); for (auto& t : TR) dr = std::min(dr, trid(q, t));
  std::printf("q: distance to S %.6g (winding %.3g), to the shell's faces %.6g (winding %.3g), wall %.6g\n", ds, chain::winding(TS, q), dr, chain::winding(TR, q), d);
  try { Solid O = offsetSolid(S, -d); std::printf("V(S) %.9g V(shell) %.9g V(S)-V(offset -d) %.9g\n", fastVolume(S), fastVolume(R), fastVolume(S) - fastVolume(O)); } catch (const FastError& e) { std::printf("offset refused: %s\n", e.what()); }
  { Solid O = offsetSolid(S, -d); FastInside inS(S), inO(O); Box b; for (const Vertex& v : S.v) b.add(v.p); for (auto& t : TS) { b.add(t.a); } const int k = 30; int deep = 0, miss = 0, extra = 0, plain = 0; P3 f1{}, f2{}; double most = 0, most2 = 0; const auto zone = chain::sharpZone(S, -d, -1, 0);
    for (int i = 0; i < k; ++i) for (int j = 0; j < k; ++j) for (int l = 0; l < k; ++l) { const P3 p{b.lo.x + (b.hi.x - b.lo.x) * (i + 0.5) / k, b.lo.y + (b.hi.y - b.lo.y) * (j + 0.5) / k, b.lo.z + (b.hi.z - b.lo.z) * (l + 0.5) / k};
      if (!inS(p)) continue; double dd = 1e9; for (auto& t : TS) dd = std::min(dd, trid(p, t)); const bool o = inO(p);
      if (dd > d * 1.05) { ++deep; if (!o) { if (!miss) f1 = p; ++miss; most = std::max(most, dd); if (!zone->in(p)) { if (!plain) f2 = p; ++plain; most2 = std::max(most2, dd); } } } if (dd < d * 0.95 && o) ++extra; }
    std::printf("grid %d^3: %d points deeper than the wall, %d of them not in offset(S,-d), first (%.5g %.5g %.5g), the deepest of them %.4g; %d shallower points in it\n", k, deep, miss, f1.x, f1.y, f1.z, most, extra);
    std::printf("of the missing points, %d lie away from the concave edges (where a sharp offset may leave out what is deeper than d: chain::sharpZone), first (%.5g %.5g %.5g), the deepest %.4g\n", plain, f2.x, f2.y, f2.z, most2); if (plain) return 1; }
  return 0; }
