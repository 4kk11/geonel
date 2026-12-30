// fb_entry_bench.cpp — where the time of the entrance goes (fb_entry.hpp: read, Boolean, check, write), on every solid of samples/ with the
// box, the rod and the ball of tools/fb/fb_samples.cpp, and whether the answers are the same with 1, 2 and 4 threads.
//   g++ -std=c++17 -O2 -ffp-contract=off -Iinclude/ek -o bench tools/fb/fb_entry_bench.cpp -lpthread && ./bench samples [threads] [repeat] [filter]
// Prints the sums of the four parts (ms) and of all; with FBB_EACH=1 one line per operation (with a hash of the text it gives, or of why not); with FBB_SAME=1 every answer again with
// 1, 2 and 4 threads, which must give the same text, volume and words (the count of those that differ is printed).
#include "fast/fb_entry.hpp"
#include <chrono>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <sstream>
using namespace fb;
int main(int argc, char** argv) {
  const int th = argc > 2 ? std::atoi(argv[2]) : 0, rep = argc > 3 ? std::max(1, std::atoi(argv[3])) : 1; const std::string filter = argc > 4 ? argv[4] : ""; if (th > 0) par::most(th);
  const bool each = std::getenv("FBB_EACH") != nullptr, same = std::getenv("FBB_SAME") != nullptr;
  std::vector<std::string> f; for (auto& e : std::filesystem::recursive_directory_iterator(argv[1])) if (e.path().extension() == ".step" || e.path().extension() == ".stp") f.push_back(e.path().string()); std::sort(f.begin(), f.end());
  double tr = 0, tb = 0, tw = 0, tc = 0, all = 0; int n = 0, ok = 0, differ = 0;
  for (auto& p : f) { if (!filter.empty() && p.find(filter) == std::string::npos) continue; std::ifstream in(p); std::stringstream b; b << in.rdbuf(); const std::string text = b.str(); std::vector<StepSolid> l; try { l = readStepFast(text); } catch (const FastError&) { continue; }
    for (size_t k = 0; k < l.size(); ++k) { const StepSolid& s = l[k]; if (!s.ok) continue; const Box B = fvol::edgeBox(s.s); const double z = B.size(); const P3 c = (B.lo + B.hi) * 0.5; if (!(z > 0) || z > 1e200) continue;
      Solid T[] = {makeBox(c + P3{0.01 * z, 0.013 * z, 0.017 * z}, c + P3{z, z, z}), makeCylinder(frameZ(c + P3{0.03 * z, 0.02 * z, -z}, {0.1, 0.05, 1}), 0.11 * z, 2 * z), makeSphere(frameZ(c + P3{0.12 * z, -0.07 * z, 0.09 * z}, {0, 0, 1}), 0.23 * z)};
      for (int t = 0; t < 3; ++t) { T[t].unit = s.s.unit; T[t].unitInMetres = s.s.unitInMetres; const std::string tt = writeStepFast(T[t]);
        for (Op o : {Op::Union, Op::Intersection, Op::Difference}) { ++n; FastAnswer A; double best = 1e300;
          for (int r = 0; r < rep; ++r) { const auto t0 = std::chrono::steady_clock::now(); A = fastAnswer(text, tt, k, 0, o); best = std::min(best, std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count()); }
          all += best; tr += 1e3 * A.tRead; tb += 1e3 * A.tBool; tw += 1e3 * A.tWrite; tc += 1e3 * A.tCheck; if (A.ok) ++ok;
          if (each) std::printf("%s %zu %d%d %s %016zx %.3f ms (read %.3f bool %.3f write %.3f check %.3f) %s\n", p.c_str(), k, t, (int)o, A.ok ? "ok" : "no", std::hash<std::string>()(A.text + A.why), best, 1e3 * A.tRead, 1e3 * A.tBool, 1e3 * A.tWrite, 1e3 * A.tCheck, A.ok ? "" : (A.kind + " " + A.why).c_str());
          if (same) { const int was = par::threads(); for (int q : {1, 2, 4}) { par::most(q); const FastAnswer X = fastAnswer(text, tt, k, 0, o); if (X.ok != A.ok || X.text != A.text || X.why != A.why || !(X.volume == A.volume || (std::isnan(X.volume) && std::isnan(A.volume))) || X.faces != A.faces) { ++differ; std::printf("DIFFER %s %zu %d%d with %d threads\n", p.c_str(), k, t, (int)o, q); } } par::most(was); } } } } }
  std::printf("%d answers, %d ok; ms: all %.1f = read %.1f + bool %.1f + write %.1f + check %.1f (+ rest %.1f)%s\n", n, ok, all, tr, tb, tw, tc, all - tr - tb - tw - tc, same ? (", " + std::to_string(differ) + " differ with 1, 2, 4 threads").c_str() : ""); }
