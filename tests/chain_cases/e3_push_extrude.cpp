// E3 (LOG.md of lane/cloud-chain-log): e3_push_extrude <this folder>/e3_push_extrude.step 12 -0.2569  -> the pushed solid has Curve::Chain edges, STEP out refuses it
// g++ -std=c++17 -O1 -ffp-contract=off -Iinclude/ek -o e3 tests/chain_cases/e3_push_extrude.cpp -lpthread
#include "fast/fb_push.hpp"
#include "fast/fb_check.hpp"
#include "fast/fb_step_in.hpp"
#include "fast/fb_step_out.hpp"
#include "fast/fb_volume.hpp"
#include <cstdio>
#include <fstream>
#include <sstream>
using namespace fb;
int main(int argc, char** argv) {
  std::ifstream in(argv[1]); std::stringstream b; b << in.rdbuf(); const Solid S = readStepFast(b.str())[0].s;
  const Solid R = pushFace(S, atoi(argv[2]), atof(argv[3]), Push::Extrude); std::string why;
  std::printf("in %.9g faces %zu -> %.9g faces %zu check %d\n", fastVolume(S), S.f.size(), fastVolume(R), R.f.size(), (int)fastCheck(R, &why));
  try { const std::string t = writeStepFast(R); std::printf("written\n"); } catch (const FastError& e) { std::printf("STEP out: %s: %s\n", e.kind.c_str(), e.what()); }
  for (size_t i = 0; i < R.e.size(); ++i) if (R.e[i].c.kind == Curve::Chain) std::printf("edge %zu is a Chain of %zu points, length %.3g\n", i, R.e[i].c.pts.size(), dist(R.v[R.e[i].v0].p, R.v[R.e[i].v1].p));
}
