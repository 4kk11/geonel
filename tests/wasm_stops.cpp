// wasm_stops.cpp - a stand-in for bindings/js/geonel_wasm.cpp, with the same C functions and the threads of geonel/par.hpp, but
// what it does is what goes wrong: bindings/js/test_threads.mjs holds the JavaScript entrance against it. geonel_boolean's solidA says what:
//   0 a good answer   1 a worker traps   2 a worker throws   3 a worker calls itself without end   4 a worker traps, the caller catches all
//   5 a worker makes the memory grow and writes the answer there   6 the workers ask for memory until there is none
//   7 an answer that a worker writes beyond 2 GB (its address is a negative number for JavaScript)
#include "geonel/par.hpp"
#include <chrono>
#include <cstdint>
#include <new>
#include <stdexcept>
#include <string>
#include <vector>
#include <emscripten/emscripten.h>
#include <emscripten/threading.h>

static std::string g_json, g_step;
static volatile int g_deep = 0;
#pragma clang diagnostic ignored "-Winfinite-recursion"  // (that is what it is for)
static int __attribute__((noinline)) down(int n) { volatile char a[64]; a[0] = (char)n; g_deep = g_deep + 1; return down(n + 1) + a[0]; }
// f() on a worker, never on the caller: it holds the first parts back until one of them has a worker
template <class F> static void onWorker(F f) {
  std::atomic<bool> begun{false}; geonel::par::each(8, [&](size_t) { if (!emscripten_is_main_runtime_thread()) { if (!begun.exchange(true)) f(); return; }
    const auto t0 = std::chrono::steady_clock::now(); while (!begun.load() && std::chrono::steady_clock::now() - t0 < std::chrono::seconds(10)) {} });
  if (!begun.load()) throw std::runtime_error("no worker came"); }

extern "C" {
EMSCRIPTEN_KEEPALIVE int geonel_threads(int n) { geonel::par::most(n); return geonel::par::threads(); }
EMSCRIPTEN_KEEPALIVE void geonel_begin() { g_json.clear(); g_step.clear(); g_step.shrink_to_fit(); }
EMSCRIPTEN_KEEPALIVE int geonel_text(int, const char*, size_t) { return 1; }
EMSCRIPTEN_KEEPALIVE void geonel_boolean(int, int what, int, int, int) {
  g_step = "good";
  try {
    if (what == 1) onWorker([] { __builtin_trap(); });
    if (what == 2) onWorker([] { throw std::runtime_error("thrown on a worker"); });
    if (what == 3) onWorker([] { down(0); });
    if (what == 4) try { onWorker([] { __builtin_trap(); }); } catch (...) {}
    if (what == 5) onWorker([] { g_step.assign((size_t)300 << 20, 'x'); g_step += "end"; });
    if (what == 6) { std::vector<std::vector<char*>> got(64); std::exception_ptr e; try { geonel::par::each(64, [&](size_t i) { for (;;) got[i].push_back(new char[(size_t)32 << 20]); }); } catch (const std::bad_alloc&) { e = std::current_exception(); } for (auto& v : got) for (char* p : v) delete[] p; if (e) std::rethrow_exception(e); }
    if (what == 7) { std::vector<char*> hold; onWorker([&] { do hold.push_back(new char[(size_t)64 << 20]); while ((uintptr_t)hold.back() < ((uintptr_t)5 << 29)); g_step.assign(100 << 20, 'y'); g_step += "end"; }); for (char* p : hold) delete[] p; if ((uintptr_t)g_step.data() < ((uintptr_t)1 << 31)) throw std::runtime_error("not beyond 2 GB"); }
    g_json = "{\"ok\": true, \"empty\": false}";
  } catch (const std::exception& e) { g_json = std::string("{\"ok\": false, \"empty\": false, \"kind\": \"internal\", \"why\": \"") + e.what() + "\"}"; }
  uint32_t x = 0; emscripten_futex_wait(&x, 1, 0);  // (as in geonel_wasm.cpp)
}
EMSCRIPTEN_KEEPALIVE const char* geonel_json() { return g_json.data(); }
EMSCRIPTEN_KEEPALIVE size_t geonel_json_size() { return g_json.size(); }
EMSCRIPTEN_KEEPALIVE const char* geonel_step() { return g_step.data(); }
EMSCRIPTEN_KEEPALIVE size_t geonel_step_size() { return g_step.size(); }
}
