// the seconds this thread has used (tools/fb/fb_offset_count.cpp, and the marked header)
#pragma once
#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#undef near
#undef far
namespace foffcount { inline double cpu() { FILETIME a, b, c, d; GetThreadTimes(GetCurrentThread(), &a, &b, &c, &d); return ((((unsigned long long)c.dwHighDateTime << 32) | c.dwLowDateTime) + (((unsigned long long)d.dwHighDateTime << 32) | d.dwLowDateTime)) * 1e-7; } }
#else
#include <time.h>
namespace foffcount { inline double cpu() { timespec t; clock_gettime(CLOCK_THREAD_CPUTIME_ID, &t); return (double)t.tv_sec + 1e-9 * (double)t.tv_nsec; } }
#endif
