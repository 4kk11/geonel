// e11_offset_lump.cpp — offsetSolid(S, d) outwards of a solid of two lumps (a big one, and a small one of volume 6.9e-6 with 4 faces)
// gives the offset of the big lump only: the small one is gone, though an outward offset holds the solid it was made from.
// The judge: a 40^3 grid, the winding numbers of fine meshes of S and of the result (and the engine's own inside test, which agrees).
// Found by tools/fb/fb_chain 374 0 0 2 (step 25), by the distance judge of offsets (Run::offsetJudge).
//   g++ -std=c++17 -O2 -Iinclude/ek -o e11 tests/chain_cases/e11_offset_lump.cpp -lpthread && ./e11 tests/chain_cases/e11_offset_lump.step
#include "../tests_fast_chain.hpp"
#include <fstream>
#include <sstream>
using namespace fb;
int main(int argc, char** argv) { std::ifstream in(argc > 1 ? argv[1] : "tests/chain_cases/e11_offset_lump.step"); std::stringstream ss; ss << in.rdbuf(); std::vector<Solid> L; for (auto& s : readStepFast(ss.str())) L.push_back(s.s); const Solid S = chain::joinAll(L);
  const Solid R = offsetSolid(S, 0.11683412088693582); std::vector<chain::Tri> TS, TR; chain::meshOf(S, TS); chain::meshOf(R, TR); FastInside iS(S), iR(R);
  for (size_t i = 0; i < L.size(); ++i) std::printf("lump %zu: v %.6g f %zu\n", i, fastVolume(L[i]), L[i].f.size());
  std::printf("offset by 0.1168: v %.6g f %zu\n", fastVolume(R), R.f.size());
  Box b; for (auto& t : TS) { b.add(t.a); b.add(t.b); b.add(t.c); } int n = 0, out = 0; P3 f{}; const int k = 40;
  for (int i = 0; i < k; ++i) for (int j = 0; j < k; ++j) for (int l = 0; l < k; ++l) { const P3 p{b.lo.x + (b.hi.x - b.lo.x) * (i + 0.5) / k, b.lo.y + (b.hi.y - b.lo.y) * (j + 0.5) / k, b.lo.z + (b.hi.z - b.lo.z) * (l + 0.5) / k};
    if (std::fabs(chain::winding(TS, p)) < 0.5) continue; ++n; if (std::fabs(chain::winding(TR, p)) < 0.5) { if (!out) f = p; ++out; } }
  std::printf("grid: %d points in S, %d of them not in the offset (mesh), first (%.5g %.5g %.5g) engine: in S %d in R %d\n", n, out, f.x, f.y, f.z, (int)iS(f), (int)iR(f)); return out ? 1 : 0; }
