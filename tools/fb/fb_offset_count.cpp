// fb_offset_count.cpp - offset and shell on every solid of a STEP file, one line an operation: what came out, why it was refused, how long it took; and which of the ways of the second try solved it.
//   fb_offset_count <file.step> [first operation, 0] [limit in seconds, 120]        (tools/fb/fb_offset_count.py builds it, runs it over folders and counts)
// Four operations a solid: offset0 +0.002 and offset1 -0.002 of the size of its box, shell0 with a wall of 0.004 of it, shell1 the same with the first flat face left out.
// solved: faces, volume to the last digit, a hash of the STEP text (two builds give the same answer where these are the same); then e edges, v vertices, area, tol: the greatest of the solid, its edges and its
// vertices, top: a hash of what hangs together, check: 1 where fastCheck passes. cpu: seconds of the thread.
// An operation that is over the limit (of the processor time of the program; by the clock, six times as much) is told as `timeout` and ends the program with 77: go on with the next number.
// Built with the header that `fb_offset_count.py build` marks, a line `  way ...` for each way tried stands before the line of its operation.
#include "fast/fb_offset.hpp"
#include "fast/fb_step_in.hpp"
#include "fast/fb_step_out.hpp"
#include <atomic>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <fstream>
#include <sstream>
#include <thread>
#include "fb_offset_count_cpu.hpp"
using namespace fb;
static std::atomic<int> g_op{-1}; static std::atomic<long long> g_from{0}; static std::string g_name;
// what hangs together: the ends of every edge, the rings of every face, the kinds of both
static std::string more(const Solid& R) { unsigned long long h = 1469598103934665603ull; auto num = [&](long long x) { for (int i = 0; i < 8; ++i) { h ^= (unsigned long long)x >> (8 * i) & 255; h *= 1099511628211ull; } }; num((long long)R.v.size()); double te = 0, tv = 0;
  for (const Edge& e : R.e) { num(e.v0); num(e.v1); num((int)e.c.kind); te = std::max(te, e.tol); } for (const Vertex& x : R.v) tv = std::max(tv, x.tol); for (const Face& f : R.f) { num((int)f.s.kind); num(f.flip); for (const Ring& r : f.rings) { num(-7); num(r.pole); for (const Half& q : r.h) { num(q.e); num(q.rev); } } }
  std::string why; const bool ok = fastCheck(R, &why); char b[260]; std::snprintf(b, sizeof b, " e %zu v %zu area %.17g tol %.6g %.6g %.6g top %016llx check %d", R.e.size(), R.v.size(), fastArea(R), R.tol, te, tv, h, (int)ok); return b; }
static double processor() {  // seconds of all the threads of the program: a busy machine does not make them longer
#if defined(_WIN32)
  return -1;
#else
  timespec t; clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &t); return (double)t.tv_sec + 1e-9 * (double)t.tv_nsec;
#endif
}
static std::atomic<double> g_cpu{0};
static long long ms() { return std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
static unsigned long long hashOf(const std::string& s) { unsigned long long h = 1469598103934665603ull; for (unsigned char c : s) { h ^= c; h *= 1099511628211ull; } return h; }
int main(int c, char** v) {
  if (c < 2) { std::printf("fb_offset_count <file.step> [first operation] [limit in seconds]\n"); return 2; }
  const std::string f = v[1]; const int first = c > 2 ? std::atoi(v[2]) : 0; const double limit = c > 3 ? std::atof(v[3]) : 120; g_name = f.substr(f.find_last_of("/\\") + 1).substr(0, 12); for (char& x : g_name) if (x == ' ') x = '_';
  std::ifstream in(f, std::ios::binary); std::stringstream ss; ss << in.rdbuf(); std::vector<StepSolid> all; try { all = readStepFast(ss.str()); } catch (const std::exception&) { return 0; }
  std::thread([&] { for (;;) { std::this_thread::sleep_for(std::chrono::milliseconds(200)); const long long t = g_from; if (t && (processor() < 0 ? ms() - t > limit * 1000 : processor() - g_cpu > limit || ms() - t > 6000 * limit)) { std::printf("%s op %d timeout\n", g_name.c_str(), (int)g_op); std::fflush(stdout); std::_Exit(77); } } }).detach();
  int op = 0; for (size_t k = 0; k < all.size(); ++k) { if (!all[k].ok) continue; const Solid& S = all[k].s; const double size = boxOf(S).size(); int flat = -1; for (size_t i = 0; i < S.f.size() && flat < 0; ++i) if (S.f[i].s.kind == Surf::Plane) flat = (int)i;
    for (int w = 0; w < 4; ++w, ++op) { if (op < first || (w == 3 && flat < 0)) continue; g_op = op; g_cpu = processor(); g_from = ms(); const double t = foffcount::cpu(); std::string m; Solid R; bool good = false;
      try { R = w < 2 ? offsetSolid(S, (w ? -1 : 1) * 0.002 * size) : shellSolid(S, 0.004 * size, w == 3 ? std::vector<int>{flat} : std::vector<int>{}); good = true; } catch (const FastError& e) { m = "refused " + e.kind + " | " + e.what(); } catch (const std::exception& e) { m = std::string("other | ") + e.what(); }
      const double s = foffcount::cpu() - t; g_from = 0; if (good) { char b[120]; std::string x; try { x = writeStepFast(R); } catch (const std::exception&) {} std::snprintf(b, sizeof b, "solved %zu %.17g %016llx", R.f.size(), fastVolume(R), hashOf(x)); m = b + more(R); }
      std::printf("%s op %d k%zu %s%d n %zu cpu %.3f %s\n", g_name.c_str(), op, k, w < 2 ? "offset" : "shell", w % 2, S.f.size(), s, m.c_str()); std::fflush(stdout); } }
  std::fflush(stdout); std::_Exit(0); }
