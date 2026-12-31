// geonel/par.hpp — work that falls into independent parts, done by several threads at once.
//
//   par::each(n, f)    f(0) ... f(n - 1), each once, in any order and on any thread; back when all are done
//   par::Task t(f)     f() beside what the caller does next; t.wait() (or the end of t): until it is done
//   par::Once o; o(f)  f() by the first that comes, the others wait for it: a thing made when it is first asked for
//   par::threads()     how many threads at most (this one counted). par::most(n) sets it, GEONEL_THREADS=n in the environment
//                      too (EK_FB_THREADS=n, the name until 2026-12-30, is still read); else the cores there are, not more than 8. 1: everything on the caller's thread, in order
//
// The answers do not depend on the number of threads: what runs here are parts that do not know of each other, and whoever
// adds them up does it in the old order (fvol::Ahead). What f throws comes out of each() / wait(): of several the one of the
// lowest number, which is the one that a plain loop would have met.
// The caller works too, and waits only for parts that a thread has already begun: each() within each() cannot lock up.
// The threads stay (asleep) until the process ends. A worker takes over the floating-point state of the caller: on Windows
// a new thread has the x87 at 53 bits, and `long double` (numbers read from STEP) would round in another way.
// WebAssembly without threads, or GEONEL_NO_THREADS defined: plain loops.
#pragma once
#include <cstddef>
#include <exception>
#include <functional>
#if defined(__EMSCRIPTEN__) && !defined(__EMSCRIPTEN_PTHREADS__) && !defined(GEONEL_NO_THREADS)
#define GEONEL_NO_THREADS
#endif
#ifndef GEONEL_NO_THREADS
#include <algorithm>
#include <atomic>
#include <cfenv>
#include <condition_variable>
#include <cstdlib>
#include <deque>
#include <memory>
#include <mutex>
#include <thread>
#if defined(_WIN32)
#include <cstdint>
#include <process.h>
extern "C" __declspec(dllimport) int __stdcall CloseHandle(void*);  // (as <windows.h> has it, which is not taken in)
#else
#include <pthread.h>
#endif
#endif

namespace geonel {
namespace par {

#ifdef GEONEL_NO_THREADS
inline int threads() { return 1; }
struct Once { bool done = false; template <class F> void operator()(F&& f) { if (!done) { f(); done = true; } } };
inline void most(int) {}
template <class F> void each(size_t n, F&& f) { for (size_t i = 0; i < n; ++i) f(i); }
class Task { std::exception_ptr e; public: explicit Task(const std::function<void()>& f) { try { f(); } catch (...) { e = std::current_exception(); } } void wait() { if (e) { auto x = e; e = nullptr; std::rethrow_exception(x); } } };
#else

struct Job { std::function<void(size_t)> f; size_t n = 0; std::atomic<size_t> next{0}, done{0}; std::fenv_t env; std::mutex mu; std::condition_variable cv; std::exception_ptr e; std::atomic<size_t> at{~size_t(0)};  // at: the lowest part that threw
  bool open() const { return next.load() < n; }
  // takes one part; false: none is left
  bool one() { const size_t i = next.fetch_add(1); if (i >= n) return false;
    if (i < at.load()) try { f(i); } catch (...) { const std::lock_guard<std::mutex> l(mu); if (i < at.load()) { at = i; e = std::current_exception(); } }  // (a part before the one that threw is done all the same: it may throw too, and then it is the one that counts)
    if (done.fetch_add(1) + 1 == n) { const std::lock_guard<std::mutex> l(mu); cv.notify_all(); }
    return true; }
  // all parts are done after this; what was thrown is thrown. (What the job holds ends here, not on the worker that lets go of it last.)
  void finish() { while (one()) {} std::exception_ptr x; { std::unique_lock<std::mutex> l(mu); cv.wait(l, [&] { return done.load() == n; }); x = std::move(e); e = nullptr; f = nullptr; } if (x) std::rethrow_exception(x); } };

struct Pool { std::mutex mu; std::condition_variable cv; std::deque<std::shared_ptr<Job>> q; int have = 0, limit = 1;
  Pool() { const char* s = std::getenv("GEONEL_THREADS"); if (!s) s = std::getenv("EK_FB_THREADS");  /* (the name until 2026-12-30) */ const int k = s ? std::atoi(s) : 0, c = (int)std::thread::hardware_concurrency(); limit = k > 0 ? std::min(k, 64) : std::max(1, std::min(8, c)); }
  // (never destroyed: its threads may still wait on it while the process ends)
  static Pool& it() { static Pool* p = new Pool; return *p; }
  void work() { for (;;) { std::shared_ptr<Job> j; { std::unique_lock<std::mutex> l(mu); for (;;) { while (!q.empty() && !q.front()->open()) q.pop_front(); if (!q.empty()) break; cv.wait(l); } j = q.front(); } std::fesetenv(&j->env); while (j->one()) {} } }
  bool start() {
#if defined(_WIN32)
    // (not std::thread: its stack is that of the program that started, which in a DLL is another's - python.exe)
    const std::uintptr_t t = _beginthreadex(nullptr, 8388608, [](void* p) -> unsigned { ((Pool*)p)->work(); return 0; }, this, 0x10000 /* the size is what is reserved */, nullptr);
    if (!t) return false;
    CloseHandle(reinterpret_cast<void*>(t)); return true;
#else
    pthread_attr_t a; if (pthread_attr_init(&a)) return false; pthread_attr_setstacksize(&a, 8388608); pthread_attr_setdetachstate(&a, PTHREAD_CREATE_DETACHED); pthread_t t;  // (macOS gives a thread 512 kB)
    const bool ok = pthread_create(&t, &a, [](void* p) -> void* { ((Pool*)p)->work(); return nullptr; }, this) == 0; pthread_attr_destroy(&a); return ok;
#endif
  }
  void put(const std::shared_ptr<Job>& j, size_t helpers) { std::fegetenv(&j->env); { const std::lock_guard<std::mutex> l(mu); while (have < limit - 1 && start()) ++have; q.push_back(j); } if (helpers > 1) cv.notify_all(); else cv.notify_one(); } };

// (moved: only while nobody else looks at it)
struct Once { std::atomic<bool> done{false}; std::mutex mu; Once() = default; Once(Once&& o) noexcept : done(o.done.load()) {} Once& operator=(Once&& o) noexcept { done = o.done.load(); return *this; }
  template <class F> void operator()(F&& f) { if (done.load(std::memory_order_acquire)) return; const std::lock_guard<std::mutex> l(mu); if (!done.load(std::memory_order_relaxed)) { f(); done.store(true, std::memory_order_release); } } };

inline int threads() { Pool& p = Pool::it(); const std::lock_guard<std::mutex> l(p.mu); return p.limit; }
// (threads that are there already stay; with 1 none of them is given work)
inline void most(int n) { Pool& p = Pool::it(); const std::lock_guard<std::mutex> l(p.mu); p.limit = std::max(1, std::min(n, 64)); }

template <class F> void each(size_t n, F&& f) {
  if (n < 2 || threads() < 2) { for (size_t i = 0; i < n; ++i) f(i); return; }
  auto j = std::make_shared<Job>(); j->n = n; j->f = [&f](size_t i) { f(i); }; Pool::it().put(j, n - 1); j->finish(); }

class Task { std::shared_ptr<Job> j; public:
  explicit Task(std::function<void()> f) : j(std::make_shared<Job>()) { j->n = 1; j->f = [f = std::move(f)](size_t) { f(); }; if (threads() > 1) Pool::it().put(j, 1); else j->one(); }
  void wait() { if (!j) return; const std::shared_ptr<Job> k = std::move(j); j = nullptr; k->finish(); }  // (not begun yet: done here)
  ~Task() { try { wait(); } catch (...) {} }
  Task(const Task&) = delete; Task& operator=(const Task&) = delete; };
#endif

}  // namespace par
}  // namespace geonel
