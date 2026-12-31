// export.hpp - EMSCRIPTEN_KEEPALIVE: what marks a function of the C window (extern "C") as one that is called from outside:
// from JavaScript in WebAssembly, from Python where the units are built as a shared library (GEONEL_SHARED, bindings/python),
// nothing in a program.
#pragma once
#if defined(__EMSCRIPTEN__)
#include <emscripten/emscripten.h>
#elif defined(GEONEL_SHARED) && defined(_WIN32)
#define EMSCRIPTEN_KEEPALIVE __declspec(dllexport)
#elif defined(GEONEL_SHARED)
#define EMSCRIPTEN_KEEPALIVE __attribute__((visibility("default")))
#else
#define EMSCRIPTEN_KEEPALIVE
#endif
