// fb_write_bench.cpp — the time of writing STEP (fb_step_out.hpp) alone, on the results of tools/fb/fb_samples.cpp: every solid of samples/ with
// the box, the rod and the ball, united, intersected and taken away (the Booleans are made once and not timed). Each result is written `rounds`
// times; the least time of each is summed. Also a hash of all the texts written: two versions that write the same give the same hash.
//   g++ -std=c++17 -O2 -ffp-contract=off -Iinclude/ek -o wbench tools/fb/fb_write_bench.cpp -lpthread && ./wbench samples [threads] [rounds]
// (with 1 thread and 1 round about 13 s of writing and 10 s of Booleans on the cloud machine, 2026-12-25)
#include "fast/fb_boolean.hpp"
#include "fast/fb_make.hpp"
#include "fast/fb_step_in.hpp"
#include "fast/fb_step_out.hpp"
#include <chrono>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <sstream>
using namespace fb;
int main(int argc, char** argv) {
  if (argc < 2) { std::fprintf(stderr, "usage: wbench <folder> [threads] [rounds]\n"); return 2; }
  const int th = argc > 2 ? std::atoi(argv[2]) : 1, rounds = argc > 3 ? std::max(1, std::atoi(argv[3])) : 1; if (th > 0) par::most(th);
  std::vector<std::string> f; for (auto& e : std::filesystem::recursive_directory_iterator(argv[1])) if (e.path().extension() == ".step" || e.path().extension() == ".stp") f.push_back(e.path().string()); std::sort(f.begin(), f.end());
  std::vector<Solid> made; for (auto& p : f) { std::ifstream in(p); std::stringstream b; b << in.rdbuf(); std::vector<StepSolid> l; try { l = readStepFast(b.str()); } catch (const FastError&) { continue; }
    for (auto& s : l) { if (!s.ok) continue; const Box B = fvol::edgeBox(s.s); const double z = B.size(); const P3 c = (B.lo + B.hi) * 0.5; if (!(z > 0) || z > 1e200) continue;
      const Solid T[] = {makeBox(c + P3{0.01 * z, 0.013 * z, 0.017 * z}, c + P3{z, z, z}), makeCylinder(frameZ(c + P3{0.03 * z, 0.02 * z, -z}, {0.1, 0.05, 1}), 0.11 * z, 2 * z), makeSphere(frameZ(c + P3{0.12 * z, -0.07 * z, 0.09 * z}, {0, 0, 1}), 0.23 * z)};
      for (int t = 0; t < 3; ++t) for (Op o : {Op::Union, Op::Intersection, Op::Difference}) { try { Options q; q.merge = 1; Solid R = fastBoolean(s.s, T[t], o, q); if (!R.f.empty()) made.push_back(std::move(R)); } catch (const FastError&) {} } } }
  double all = 0; size_t hash = 0, bytes = 0; int refused = 0;
  for (const Solid& R : made) { double best = 1e300; std::string text, why;
    for (int r = 0; r < rounds; ++r) { const auto t0 = std::chrono::steady_clock::now(); try { text = writeStepFast(R); } catch (const FastError& e) { why = e.what(); text.clear(); } best = std::min(best, std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count()); }
    if (text.empty()) ++refused; all += best; bytes += text.size(); hash = hash * 1000003u ^ std::hash<std::string>()(text.empty() ? why : text); }
  std::printf("%zu solids written (%d refused), %zu bytes, hash %016zx; write ms %.1f (least of %d, %d thread%s)\n", made.size(), refused, bytes, hash, all, rounds, th, th == 1 ? "" : "s"); }
