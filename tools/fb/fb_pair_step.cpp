// fb_pair_step <file> [--limit s] — pairs of solids of one STEP file through the fast engine. stdin: lines "i j"; for
// each, one JSON line with the three operations (status, volume, faces, milliseconds). (tools/fb/fb_pair_corpus.py)
#include "fast/fb_boolean.hpp"
#include "fast/fb_step_in.hpp"
#include "fast/fb_volume.hpp"
#include <atomic>
#include <fstream>
#include <iostream>
#include <sstream>
#include <thread>
using namespace fb;
static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
static std::atomic<double> since{-1}; static double limitS = 10;
static std::string esc(std::string s) { for (char& c : s) if (c == '"' || c == '\\' || (unsigned char)c < 32) c = ' '; return s; }
int main(int n, char** v) {
  if (n < 2) return 2; if (n > 3) limitS = std::atof(v[3]);
  std::ifstream f(v[1], std::ios::binary); std::stringstream ss; ss << f.rdbuf(); std::vector<StepSolid> S;
  try { S = readStepFast(ss.str()); } catch (const std::exception&) { return 1; }
  std::thread([] { for (;;) { std::this_thread::sleep_for(std::chrono::milliseconds(20)); const double s = since; if (s >= 0 && now() - s > limitS) { std::printf("\"timeout\": 1}\n"); std::fflush(stdout); std::_Exit(3); } } }).detach();
  int i, j; while (std::cin >> i >> j) { std::printf("{\"i\": %d, \"j\": %d", i, j); if (i < 0 || j < 0 || i >= (int)S.size() || j >= (int)S.size() || !S[(size_t)i].ok || !S[(size_t)j].ok) { std::printf(", \"unread\": 1}\n"); continue; }
    const Solid &A = S[(size_t)i].s, &B = S[(size_t)j].s; std::printf(", \"va\": %.17g, \"vb\": %.17g", fastVolume(A), fastVolume(B)); static const char* N[3] = {"union", "intersection", "difference"};
    for (int k = 0; k < 3; ++k) { const double t = now(); since = t; std::printf(", \"%s\": ", N[k]); std::fflush(stdout);
      try { const Solid R = fastBoolean(A, B, k == 0 ? Op::Union : k == 1 ? Op::Intersection : Op::Difference); const double d = now() - t; std::printf("{\"status\": \"solved\", \"volume\": %.17g, \"faces\": %d, \"ms\": %.4f}", R.f.empty() ? 0 : fastVolume(R), (int)R.f.size(), d * 1e3); }
      catch (const FastError& e) { std::printf("{\"status\": \"refused\", \"kind\": \"%s\", \"why\": \"%s\", \"ms\": %.4f}", e.kind.c_str(), esc(e.what()).c_str(), (now() - t) * 1e3); }
      catch (const std::exception& e) { std::printf("{\"status\": \"error\", \"kind\": \"error\", \"why\": \"%s\", \"ms\": %.4f}", esc(e.what()).c_str(), (now() - t) * 1e3); }
      since = -1; }
    std::printf("}\n"); std::fflush(stdout); } }
