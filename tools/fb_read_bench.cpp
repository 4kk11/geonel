// fb_read_bench.cpp - how long the fast reader (fast/fb_step_in.hpp) takes for every STEP file of a folder, and what it reads: the volume to
// 12 digits, the faces, the largest tolerance and the edges tightened of each solid (so that two versions can be compared line by line).
//   fb_read_bench <dir> [rounds=5] > what.txt      the times go to stderr: each file's median of the rounds, and the sum of the medians
// Two versions: build each with -O2 (as CMakePresets.json) and run them in turn on the same machine, several times; compare the medians.
#include "fast/fb_step_in.hpp"
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <sstream>
using namespace fb;
int main(int argc, char** argv) {
  if (argc < 2) { std::fprintf(stderr, "fb_read_bench <dir> [rounds]\n"); return 2; } const int rounds = argc > 2 ? std::max(1, std::atoi(argv[2])) : 5;
  std::vector<std::string> f; for (auto& e : std::filesystem::recursive_directory_iterator(argv[1])) { const std::string x = e.path().extension().string(); if (x == ".step" || x == ".stp") f.push_back(e.path().string()); } std::sort(f.begin(), f.end());
  double all = 0;
  for (const auto& p : f) { std::ifstream in(p, std::ios::binary); std::stringstream b; b << in.rdbuf(); const std::string t = b.str(); std::vector<double> ms; std::string what;
    for (int r = 0; r < rounds; ++r) { const auto t0 = std::chrono::steady_clock::now(); std::string w; try { for (const StepSolid& s : readStepFast(t)) { char q[200]; if (s.ok) std::snprintf(q, sizeof q, " [v %.12g f %zu gap %.3g t %d]", s.volume, s.s.f.size(), s.gap, s.tightened); else std::snprintf(q, sizeof q, " [no: %.80s]", s.why.c_str()); w += q; } } catch (const FastError& e) { w = std::string(" refused ") + e.what(); }
      ms.push_back(std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count()); if (!r) what = w; }
    std::sort(ms.begin(), ms.end()); const double m = ms[ms.size() / 2]; all += m; std::printf("%s%s\n", p.c_str(), what.c_str()); std::fprintf(stderr, "%9.3f ms %s\n", m, p.c_str()); }
  std::fprintf(stderr, "sum of medians %.1f ms, %zu files\n", all, f.size()); }
