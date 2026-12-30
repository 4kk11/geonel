// e10_offset_out.cpp — WITHDRAWN (not an error): offsetSolid(S, d) outwards reaches farther than d, but only round convex edges, where
// sharp corners (OffsetOptions::round false, the default) carry the moved faces on to where they meet. Kept as the judge of that: it
// exits 1 only for points away from those edges (chain::sharpZone); both files give 0. First thought: a point whose distance to S is more than d is inside
// the result. The judge is not the engine: the distance to a fine triangle mesh of S, brute force, at the point the chain found
// and on a 40^3 grid.  Found by tools/fb/fb_chain 267 0 0 2 (step 10; the input written by CHAIN_DUMP).
//   g++ -std=c++17 -O2 -Iinclude/ek -o e10 tests/chain_cases/e10_offset_out.cpp -lpthread && ./e10 tests/chain_cases/e10_offset_267.step
//   ./e10 tests/chain_cases/e10_offset_374.step 0.11683412088693582   (tools/fb/fb_chain 374 0 0 2, step 25; both inputs are two lumps)
#include "../tests_fast_chain.hpp"
#include <fstream>
#include <sstream>
using namespace fb;
static double segd(P3 p, P3 a, P3 b) { P3 ab = b - a; double t = std::max(0.0, std::min(1.0, dot(p - a, ab) / dot(ab, ab))); P3 c = a + ab * t; return std::sqrt(dot(p - c, p - c)); }
static double trid(P3 p, const chain::Tri& t) { P3 n = cross(t.b - t.a, t.c - t.a); double L = std::sqrt(dot(n, n)); n = n * (1 / L); double h = dot(p - t.a, n); P3 q = p - n * h;
  auto side = [&](P3 a, P3 b) { return dot(cross(b - a, q - a), n) >= 0; }; if (side(t.a, t.b) && side(t.b, t.c) && side(t.c, t.a)) return std::fabs(h);
  return std::min({segd(p, t.a, t.b), segd(p, t.b, t.c), segd(p, t.c, t.a)}); }
int main(int argc, char** argv) {
  std::ifstream in(argv[1]); std::stringstream ss; ss << in.rdbuf(); std::vector<Solid> L; for (auto& s : readStepFast(ss.str())) L.push_back(s.s); const Solid S = L.size() == 1 ? L[0] : chain::joinAll(L);
  const double d = argc > 2 ? std::atof(argv[2]) : 0.014757025784371403; OffsetOptions oo; oo.round = argc > 3 && std::string(argv[3]) == "round"; const Solid R = offsetSolid(S, d, oo); std::string why;
  std::printf("in: v %.9g f %zu lumps %zu; offset %.6g: v %.9g f %zu check %d\n", fastVolume(S), S.f.size(), L.size(), d, fastVolume(R), R.f.size(), (int)fastCheck(R, &why));
  std::vector<chain::Tri> TS, TR; chain::meshOf(S, TS); chain::meshOf(R, TR); FastInside inR(R);
  auto dist = [&](const P3& p) { double m = 1e300; for (const chain::Tri& t : TS) m = std::min(m, trid(p, t)); return m; };
  const P3 q{0.040733239207019628, 0.66071566858322506, 1.3645170417276222};
  std::printf("the chain's point: distance to S %.6g (in S: winding %.3g), in the offset: engine %d, winding %.3g\n", dist(q), chain::winding(TS, q), (int)inR(q), chain::winding(TR, q));
  Box b; for (const chain::Tri& t : TR) { b.add(t.a); b.add(t.b); b.add(t.c); } int far = 0, n = 0, plain = 0; double most = 0, most2 = 0; P3 f1{}, f2{}; const auto zone = chain::sharpZone(S, d, 1, 0); const int k = 40;
  for (int i = 0; i < k; ++i) for (int j = 0; j < k; ++j) for (int l = 0; l < k; ++l) { const P3 p{b.lo.x + (b.hi.x - b.lo.x) * (i + 0.5) / k, b.lo.y + (b.hi.y - b.lo.y) * (j + 0.5) / k, b.lo.z + (b.hi.z - b.lo.z) * (l + 0.5) / k};
    if (!inR(p) || std::fabs(chain::winding(TS, p)) > 0.5) continue; ++n; const double e = dist(p); if (e > 1.05 * d) { if (!far) f1 = p; ++far; most = std::max(most, e); if (!zone->in(p)) { if (!plain) f2 = p; ++plain; most2 = std::max(most2, e); } } }
  std::printf("grid %d^3: %d points of the offset outside S, %d of them farther than 1.05 d, first (%.5g %.5g %.5g), the farthest %.4g (d %.4g)\n", k, n, far, f1.x, f1.y, f1.z, most, d);
  std::printf("of them, %d lie away from the convex edges (where sharp corners reach farther than d: chain::sharpZone), first (%.5g %.5g %.5g), the farthest %.4g\n", plain, f2.x, f2.y, f2.z, most2);
  return plain ? 1 : 0; }
