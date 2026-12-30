// mimalloc_new.cpp - `new` for the WebAssembly programs with threads (CMakeLists.txt, geonel_threads). mimalloc brings its own, which
// is built as C and ends the program where there is no memory left; the engine expects std::bad_alloc and answers with a refusal.
// (`delete` stays mimalloc's: it is its free(). So does the `new` that answers null instead of throwing.)
#include <cstdlib>
#include <new>

static void* take(std::size_t n) { if (void* p = std::malloc(n ? n : 1)) return p; throw std::bad_alloc(); }
static void* take(std::size_t n, std::align_val_t a) { const std::size_t k = (std::size_t)a; if (n <= (std::size_t)-1 - k) if (void* p = std::aligned_alloc(k, n ? (n + k - 1) / k * k : k)) return p; throw std::bad_alloc(); }
void* operator new(std::size_t n) { return take(n); }
void* operator new[](std::size_t n) { return take(n); }
void* operator new(std::size_t n, std::align_val_t a) { return take(n, a); }
void* operator new[](std::size_t n, std::align_val_t a) { return take(n, a); }
