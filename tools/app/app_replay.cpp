// with the sanitizers: clang++ -std=c++17 -O1 -g -fsanitize=address,undefined ... ; node tools/app/app_chain.mjs build/wasm/geonel_app.js --steps steps.txt --n 300; build/app_replay_san steps.txt | grep -E "^#|ERROR|runtime error"
// WRITE=folder: every thing as STEP, too
// app_replay.cpp - a chain that tools/app/app_chain.mjs wrote down, without the browser's machine: for a debugger, a profiler, the sanitizers.
//   node -e '...' or build/chain/steps.sh file.json > steps.txt (one question a line: op, the first number of its step, how many numbers, the numbers)
//   clang++ -std=c++17 -O2 -g -Iinclude -Iapp -Ibuild/stub -o build/app_replay tools/app/app_replay.cpp && build/app_replay steps.txt
#include "../../bindings/cad/geonel_app.cpp"
#include <algorithm>
#include <chrono>
#include <fstream>
#include <map>
#include <thread>
#include <sstream>
#if defined(__APPLE__) || defined(__linux__)  // PROF=1: where the time goes, looked at every 5 ms (the functions with their shares, in them or in what they call)
#include <csignal>
#include <cstdlib>
#include <cxxabi.h>
#include <dlfcn.h>
#include <execinfo.h>
#include <sys/time.h>
#include <unistd.h>
static void* g_at[20000][64]; static int g_deep[20000]; static volatile int g_looks = 0;
static void look(int) { if (g_looks < 20000) { g_deep[g_looks] = backtrace(g_at[g_looks], 64); g_looks = g_looks + 1; } }
static void shares() { std::map<std::string, int> all, top; for (int i = 0; i < g_looks; ++i) { std::map<std::string, int> had; for (int k = 2; k < g_deep[i]; ++k) { Dl_info d; if (!dladdr(g_at[i][k], &d) || !d.dli_sname) continue; int ok = 0; char* n = abi::__cxa_demangle(d.dli_sname, nullptr, nullptr, &ok); std::string s = ok == 0 ? n : d.dli_sname; std::free(n); s = s.substr(0, s.find('(')); if (k == 2) ++top[s]; if (!had[s]++) ++all[s]; } }
  for (auto* m : {&top, &all}) { std::vector<std::pair<int, std::string>> l; for (auto& q : *m) l.push_back({q.second, q.first}); std::sort(l.rbegin(), l.rend()); std::printf(m == &top ? "in it:\n" : "in it or below:\n"); for (size_t i = 0; i < l.size() && i < (m == &top ? 8u : 30u); ++i) std::printf("  %5.1f %% %s\n", 100.0 * l[i].first / std::max(1, (int)g_looks), l[i].second.substr(0, 110).c_str()); } }
static void prof() { if (!std::getenv("PROF")) return; signal(SIGPROF, look); itimerval t{{0, 5000}, {0, 5000}}; setitimer(ITIMER_PROF, &t, nullptr); std::atexit([] { signal(SIGPROF, SIG_IGN); shares(); }); std::thread([] { std::this_thread::sleep_for(std::chrono::seconds(20)); signal(SIGPROF, SIG_IGN); shares(); std::fflush(stdout); _exit(9); }).detach(); }  // (one that hangs is told of after 20 s)
#else
static void prof() {}
#endif
int main(int c, char** v) { prof();
  std::ifstream f(c > 1 ? v[1] : "steps.txt"); std::string l; int base = -1, next = 0; while (std::getline(f, l)) { if (!l.empty() && l[0] == '#') { g_items.clear(); base = -1; std::printf("%s\n", l.c_str()); std::fflush(stdout); continue; } std::istringstream s(l); int op, out, n; s >> op >> out >> n; std::vector<double> d((size_t)n); for (double& x : d) s >> x; auto now = [] { return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now().time_since_epoch()).count(); }; if (out >= 1000) { if (out != base) base = next = out; out = next; } double t = now(); const int r = geonel_run(op, out, d.data(), n); std::printf("op %d: %s in %.0f ms: %s\n", op, r ? "done" : "refused", now() - t, std::string(geonel_json(), geonel_json_size()).substr(0, 300).c_str()); std::fflush(stdout); if (!r) continue; const std::vector<int> made = g_made; if (out >= 1000) next += (int)made.size(); for (int id : made) { t = now(); geonel_mesh(id); const double a = now() - t; t = now(); geonel_audit(id); std::printf("   %d: mesh %.0f ms, audit %.0f ms %s\n", id, a, now() - t, g_json.substr(0, 160).c_str()); if (std::getenv("TRI") && g_items.at(id).w.empty() && !g_items.at(id).dot && !g_items.at(id).poly) { const Solid& A = g_items.at(id).s; const SolidMesh M = meshSolid(A); for (size_t f = 0; f < A.f.size(); ++f) { double a = 0; const FaceMesh& m = M.f[f]; for (size_t i = 0; i + 2 < m.tri.size(); i += 3) a += 0.5 * norm(cross(m.p[(size_t)m.tri[i + 1]] - m.p[(size_t)m.tri[i]], m.p[(size_t)m.tri[i + 2]] - m.p[(size_t)m.tri[i]])); size_t h = 0; for (const Ring& r : A.f[f].rings) h += r.h.size(); std::printf("      face %zu kind %d flip %d: %zu rings, %zu edges, area %.8g, triangles %zu area %.8g crossed %d %s\n", f, (int)A.f[f].s.kind, A.f[f].flip, A.f[f].rings.size(), h, fvol::measureAnew(A, A.f[f], P3{}, boxOf(A).size(), true).area, m.tri.size() / 3, a, m.crossed, m.why.c_str()); } }
    if (std::getenv("WRITE") && !g_items.at(id).poly) { const double q = id; geonel_write(&q, 1); std::printf("      STEP %s\n", g_json.substr(0, 200).c_str()); if (std::getenv("FACES") && g_items.at(id).w.empty() && !g_items.at(id).dot) { const Solid& A = g_items.at(id).s; ReadOptions O; O.recognise = false; for (const bool sh : {false, true}) for (StepSolid& r : fin::readAll(g_text, O, sh)) if (r.ok) { toUnit(r.s, 0.001, "millimetre"); std::printf("      %zu faces, back %zu\n", A.f.size(), r.s.f.size()); const P3 c = A.v.empty() ? P3{} : A.v[0].p; for (size_t f = 0; f < A.f.size() && f < r.s.f.size(); ++f) { double q[2]; int k = 0; for (const Solid* S : {&A, (const Solid*)&r.s}) q[k++] = fvol::measureAnew(*S, S->f[f], c, boxOf(A).size(), true).area; if (std::fabs(q[0] - q[1]) > 1e-7 * std::fabs(q[0])) std::printf("      face %zu kind %d: area %.10g, back %.10g\n", f, (int)A.f[f].s.kind, q[0], q[1]); } } }
    if (*std::getenv("WRITE")) { std::ofstream(std::string(std::getenv("WRITE")) + "/" + std::to_string(id) + ".step") << g_text; } } std::fflush(stdout); } } }
