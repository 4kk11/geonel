// fb_samples.cpp - do the answers stay the same, on a machine without the corpus of real parts? Every STEP file of samples/ (162 on 2026-12-24): what is
// read of it, and the three Booleans with a box, a rod and a ball placed by its size: volumes to 10 digits, faces, refusals. The time goes to stderr.
//   for v in <old> <new>: clang++ -std=c++17 -O2 -ffp-contract=off -I<v>/include/ek -o <v>.out tools/fb/fb_samples.cpp && <v>.out samples > <v>.txt;  then diff the two
#include "fast/fb_entry.hpp"
#include <chrono>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <sstream>
using namespace fb;
int main(int, char** argv) { std::vector<std::string> f; for (auto& e : std::filesystem::recursive_directory_iterator(argv[1])) if ((e.path().extension() == ".step" || e.path().extension() == ".stp")) f.push_back(e.path().string()); std::sort(f.begin(), f.end()); double all = 0; int n = 0;
  for (auto& p : f) { std::ifstream in(p); std::stringstream b; b << in.rdbuf(); int k = 0; std::vector<StepSolid> l; try { l = readStepFast(b.str()); } catch (const FastError& e) { std::printf("%s read %s\n", p.c_str(), e.kind.c_str()); continue; }
    for (auto& s : l) { ++k; if (!s.ok) { std::printf("%s %d bad\n", p.c_str(), k); continue; } const Box B = fvol::edgeBox(s.s); const double z = B.size(); const P3 c = (B.lo + B.hi) * 0.5; std::printf("%s %d v %.12g f %zu\n", p.c_str(), k, fastVolume(s.s), s.s.f.size()); if (!(z > 0) || z > 1e200) continue;
      const Solid T[] = {makeBox(c + P3{0.01 * z, 0.013 * z, 0.017 * z}, c + P3{z, z, z}), makeCylinder(frameZ(c + P3{0.03 * z, 0.02 * z, -z}, {0.1, 0.05, 1}), 0.11 * z, 2 * z), makeSphere(frameZ(c + P3{0.12 * z, -0.07 * z, 0.09 * z}, {0, 0, 1}), 0.23 * z)};
      for (int t = 0; t < 3; ++t) for (Op o : {Op::Union, Op::Intersection, Op::Difference}) { ++n; const auto t0 = std::chrono::steady_clock::now(); try { Options q; q.merge = 1; const Solid R = fastBoolean(s.s, T[t], o, q); const double v = R.f.empty() ? 0 : fastVolume(R); all += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count(); std::printf("%s %d %d%d %.10g %zu\n", p.c_str(), k, t, (int)o, v, R.f.size()); } catch (const FastError& e) { std::printf("%s %d %d%d refused %s\n", p.c_str(), k, t, (int)o, e.kind.c_str()); } } } }
  std::fprintf(stderr, "%d operations, %.0f ms\n", n, all); }
