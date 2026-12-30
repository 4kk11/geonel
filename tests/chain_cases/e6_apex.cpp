// E6 (LOG.md of lane/cloud-chain-log): a rounded frustum (plane, plane, cone, torus, torus) on which most Booleans are refused
// with "near: the apex is in no region".  g++ -std=c++17 -O1 -ffp-contract=off -Iinclude/ek -o e6 tests/chain_cases/e6_apex.cpp -lpthread
//   ./e6 tests/chain_cases/e6_apex_167.step  (12 of 18 refused);  ./e6 tests/chain_cases/e6_apex_122.step  (15 of 18)
#include "fast/fb_boolean.hpp"
#include "fast/fb_make.hpp"
#include "fast/fb_step_in.hpp"
#include "fast/fb_volume.hpp"
#include <cstdio>
#include <fstream>
#include <sstream>
using namespace fb;
int main(int, char** argv) {
  std::ifstream in(argv[1]); std::stringstream b; b << in.rdbuf(); const Solid S = readStepFast(b.str())[0].s; const Box bb = fvol::edgeBox(S);
  std::printf("faces %zu volume %.9g box %.4g %.4g %.4g - %.4g %.4g %.4g; kinds", S.f.size(), fastVolume(S), bb.lo.x, bb.lo.y, bb.lo.z, bb.hi.x, bb.hi.y, bb.hi.z); for (auto& f : S.f) std::printf(" %d", (int)f.s.kind); std::printf("\n");
  const P3 c = (bb.lo + bb.hi) * 0.5; int no = 0, n = 0;
  for (int k = 0; k < 6; ++k) { Frame f; f.o = c + P3{0.1 * k, 0.05 * k, 0.07 * k}; const Solid T = makeBox(f, 0.5, 0.5, 0.5); for (Op op : {Op::Union, Op::Difference, Op::Intersection}) { ++n; try { fastBoolean(S, T, op); } catch (const FastError& e) { ++no; if (no < 3) std::printf("refused: %s: %s\n", e.kind.c_str(), e.what()); } } }
  std::printf("%d of %d Booleans with boxes refused\n", no, n); }
