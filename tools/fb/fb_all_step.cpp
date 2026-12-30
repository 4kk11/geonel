// fb_all_step <file> — every solid of a STEP file against four tools placed by its box, three operations each, with the
// fast engine: one JSON line a tool. c: a turned cylinder through the middle; b: a turned box at a vertex; s: a ball at
// the middle of an edge; m: a turned and moved copy. (tools/fb/fb_all_corpus.py; the records of the exact engine cover only
// the solids that it reads, these cover all of them)
#include "fast/fb_boolean.hpp"
#include "fast/fb_make.hpp"
#include "fast/fb_step_in.hpp"
#include "fast/fb_step_out.hpp"
#include "fast/fb_volume.hpp"
#include <atomic>
#include <fstream>
#include <sstream>
#include <thread>
using namespace fb;
static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
static std::atomic<double> since{-1};
static std::string esc(std::string s) { for (char& c : s) if (c == '"' || c == '\\' || (unsigned char)c < 32) c = ' '; return s; }
int main(int n, char** v) {
  if (n < 2) return 2; const int from = n > 2 ? std::atoi(v[2]) : 0; const std::string keep = n > 3 ? v[3] : "";  // from: the first line to do (after a time limit)
  std::ifstream f(v[1], std::ios::binary); std::stringstream ss; ss << f.rdbuf(); std::vector<StepSolid> S;
  try { S = readStepFast(ss.str()); } catch (const std::exception&) { return 0; }
#ifndef __EMSCRIPTEN__  // (no threads there: tools/fb/fb_port_compare.py has a limit of its own)
  std::thread([] { for (;;) { std::this_thread::sleep_for(std::chrono::milliseconds(20)); const double s = since; if (s >= 0 && now() - s > 10) { std::printf("\"timeout\": 1}\n"); std::fflush(stdout); std::_Exit(3); } } }).detach();
#endif
  const double c1 = 3.0 / 5, s1 = 4.0 / 5, c2 = 5.0 / 13, s2 = 12.0 / 13; const P3 R[3] = {{c1, s1, 0}, {-s1 * c2, c1 * c2, s2}, {s1 * s2, -c1 * s2, c2}};
  for (int k = 0; k < (int)S.size(); ++k) for (int t = 0; t < 4; ++t) { if (4 * k + t < from || !S[(size_t)k].ok) continue; const Solid& A = S[(size_t)k].s; const Box b = fvol::edgeBox(A); const double L = b.size(); const P3 c = (b.lo + b.hi) * 0.5;
    Frame m; m.x = R[0]; m.y = R[1]; m.z = R[2]; Solid B; const P3 p0 = A.v.empty() ? b.lo : A.v[0].p; const Edge* e = A.e.empty() ? nullptr : &A.e[A.e.size() / 2]; const P3 q = e ? e->c.eval(e->t0 + 0.437 * (e->t1 - e->t0)) : b.hi;
    if (t == 0) { m.o = c + P3{L * 0.0131, L * 0.0077, L * 0.0053} - m.z * L; B = makeCylinder(m, L * 0.0871, 2 * L); }
    else if (t == 1) { const double h = L * 0.1093; m.o = p0 - m.x * h * 0.91 - m.y * h * 1.07 - m.z * h * 0.97; B = makeBox(m, 2 * h, 2 * h, 2 * h); }
    else if (t == 2) { m.o = q; B = makeSphere(m, L * 0.0917); }
    else { m.o = c + P3{L * 0.071, L * 0.083, L * 0.059} - (m.x * c.x + m.y * c.y + m.z * c.z); B = moved(A, m); }
    int free = 0; for (const Face& F : A.f) free += F.s.kind == Surf::BSpline; const double va = fastVolume(A), vb = fastVolume(B);
    if (!keep.empty()) { if (!free && n < 5) continue; std::string id = v[1]; id = id.substr(id.find_last_of("/\\") + 1); id = keep + "/" + id.substr(0, id.find_last_of('.')) + "_k" + std::to_string(k); B.unit = A.unit; B.unitInMetres = A.unitInMetres;
      try { if (t == 0) std::ofstream(id + ".step", std::ios::binary) << writeStepFast(A, {}); std::ofstream(id + "_" + "cbsm"[t] + ".step", std::ios::binary) << writeStepFast(B, {}); } catch (const std::exception&) {} continue; }
    std::printf("{\"k\": %d, \"t\": \"%c\", \"faces\": %d, \"free\": %d, \"va\": %.17g, \"vb\": %.17g", k, "cbsm"[t], (int)A.f.size(), free, va, vb); static const char* N[3] = {"union", "intersection", "difference"};
    for (int o = 0; o < 3; ++o) { const double t0 = now(); since = t0; std::printf(", \"%s\": ", N[o]); std::fflush(stdout);
      try { const Solid X = fastBoolean(A, B, o == 0 ? Op::Union : o == 1 ? Op::Intersection : Op::Difference); const double d = now() - t0, vx = X.f.empty() ? 0 : fastVolume(X); std::printf("{\"status\": \"solved\", \"volume\": %.17g, \"faces\": %d, \"ms\": %.4f}", std::isfinite(vx) ? vx : -1, (int)X.f.size(), d * 1e3); }
      catch (const std::exception& x) { const FastError* w = dynamic_cast<const FastError*>(&x); std::printf("{\"status\": \"refused\", \"kind\": \"%s\", \"why\": \"%s\", \"ms\": %.4f}", w ? w->kind.c_str() : "error", esc(x.what()).c_str(), (now() - t0) * 1e3); }
      since = -1; }
    std::printf("}\n"); std::fflush(stdout); }
}
