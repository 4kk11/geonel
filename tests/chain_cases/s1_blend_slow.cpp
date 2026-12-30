// S1 (LOG.md of lane/cloud-chain-log): blendEdges that got slow with main 77043f6 (seconds to minutes; 76851e3 refused in ms)
//   g++ -std=c++17 -O2 -ffp-contract=off -Iinclude/ek -o s1 tests/chain_cases/s1_blend_slow.cpp -lpthread
//   ./s1 tests/chain_cases/s1_blend_82.step 0.07878 3 7 2 1 ;  ./s1 tests/chain_cases/s1_blend_177.step 0.0645 5 3
#include "fast/fb_blendedge.hpp"
#include "fast/fb_step_in.hpp"
#include "fast/fb_volume.hpp"
#include <chrono>
#include <cstdio>
#include <fstream>
#include <sstream>
using namespace fb;
int main(int argc, char** argv) {
  std::ifstream in(argv[1]); std::stringstream b; b << in.rdbuf(); Solid S; for (auto& q : readStepFast(b.str())) { const Solid& x = q.s; const int v0 = (int)S.v.size(), e0 = (int)S.e.size(); for (auto v : x.v) S.v.push_back(v); for (Edge e : x.e) { e.v0 += v0; e.v1 += v0; S.e.push_back(e); } for (Face f : x.f) { for (Ring& r : f.rings) { for (Half& h : r.h) h.e += e0; if (r.pole >= 0) r.pole += v0; } S.f.push_back(f); } S.tol = std::max(S.tol, x.tol); } const double r = std::atof(argv[2]); std::vector<FilletPick> P; for (int i = 3; i < argc; ++i) P.push_back({std::atoi(argv[i]), r});
  const auto t = std::chrono::steady_clock::now(); std::printf("solid: %zu faces, %zu edges, volume %.9g\n", S.f.size(), S.e.size(), fastVolume(S)); std::fflush(stdout);
  try { const Solid R = blendEdges(S, P); std::printf("blend: volume %.9g, faces %zu", fastVolume(R), R.f.size()); } catch (const FastError& e) { std::printf("blend refused: %s: %s", e.kind.c_str(), e.what()); }
  std::printf(" after %.2f s\n", std::chrono::duration<double>(std::chrono::steady_clock::now() - t).count()); }
