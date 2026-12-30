// e13_sliver_step.cpp — a solid written to STEP (this file: what tools/fb/fb_chain 466 0 0 2 wrote before its step 19) reads back with a
// face of no area (face 44: area 4.7e-22, two line edges 1.8e-5 long that lie on each other). fastCheck lets it through; mirrored()
// then gives "face 44: the border runs the wrong way round" (fb_chain 466 step 22, 473 step 8 as well).
// The solid in memory before writing has no such face (fb_chain 466 passes the same check up to step 18).
//   g++ -std=c++17 -O2 -Iinclude/ek -o e13 tests/chain_cases/e13_sliver_step.cpp -lpthread && ./e13 tests/chain_cases/e13_sliver_466.step
#include "fast/fb_affine.hpp"
#include "fast/fb_check.hpp"
#include "fast/fb_step_in.hpp"
#include "fast/fb_volume.hpp"
#include <cstdio>
#include <fstream>
#include <sstream>
using namespace fb;
int main(int, char** argv) {
  std::ifstream in(argv[1]); std::stringstream ss; ss << in.rdbuf(); const Solid S = readStepFast(ss.str()).at(0).s; std::string a, b;
  const SolidMeasure M = measureSolid(S); int none = -1; for (size_t i = 0; i < M.faces.size(); ++i) if (M.faces[i].area < 1e-12) none = (int)i;
  const bool okS = fastCheck(S, &a); const bool okR = fastCheck(mirrored(S, P3{1.631, 1.844, -1.873}, P3{0, 0, -1}), &b);
  std::printf("read: f %zu v %.9g check %d %s; a face without area: %d", S.f.size(), fastVolume(S), (int)okS, a.c_str(), none);
  if (none >= 0) { const Face& F = S.f[(size_t)none]; std::printf(" (area %.3g, kind %d, edges", M.faces[(size_t)none].area, (int)F.s.kind); for (const Half& h : F.rings[0].h) std::printf(" %d", h.e); std::printf(")"); }
  std::printf("\nmirrored in z = -1.873: check %d %s\n", (int)okR, b.c_str()); return none >= 0 ? 1 : 0; }
