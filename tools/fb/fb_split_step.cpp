// fb_split_step <file> [from] [folder] — every solid of a STEP file cut by five sheets placed by its box, with fastSplit: one JSON
// line a sheet. p: a turned plane by the middle; a: the plane across the third axis through the middle, along the faces of most parts;
// c: the side of a turned cylinder; f: a turned free-form face (degree 3 x 3); x: two turned planes that cross in the solid.
// All but x are the border of a solid B as far as they come near: the parts behind the sheet must have the volume and the lumps
// of A n B, those before it of A - B, by fastBoolean. folder: the parts are written there as STEP files. (tools/fb/fb_split_corpus.py)
#include "fast/fb_make.hpp"
#include "fast/fb_split.hpp"
#include "fast/fb_step_in.hpp"
#include "fast/fb_step_out.hpp"
#include <atomic>
#include <fstream>
#include <sstream>
#include <thread>
using namespace fb;
static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
static std::atomic<double> since{-1};
static std::string esc(std::string s) { for (char& c : s) if (c == '"' || c == '\\' || (unsigned char)c < 32) c = ' '; return s; }
static Solid only(Solid S, int f) { S.f = {S.f[(size_t)f]}; ftidy::compact(S); return S; }
static int lumps(const Solid& S) { if (S.f.empty()) return 0; const SolidMeasure M = measureSolid(S, false); std::vector<int> g(S.f.size()); std::iota(g.begin(), g.end(), 0); for (const auto& e : ftidy::facesOf(S)) g[(size_t)ftidy::rootOf(g, e[0])] = ftidy::rootOf(g, e[1]); std::map<int, double> v; for (size_t f = 0; f < g.size(); ++f) v[ftidy::rootOf(g, (int)f)] += M.faces[f].vol3; int n = 0; for (const auto& x : v) n += x.second > 0; return n; }
int main(int n, char** v) {
  if (n < 2) return 2; const int from = n > 2 ? std::atoi(v[2]) : 0; const std::string keep = n > 3 ? v[3] : ""; std::string stem = v[1]; stem = stem.substr(stem.find_last_of("/\\") + 1); stem = stem.substr(0, stem.find_last_of('.'));
  std::ifstream f(v[1], std::ios::binary); std::stringstream ss; ss << f.rdbuf(); std::vector<StepSolid> S; try { S = readStepFast(ss.str()); } catch (const std::exception&) { return 0; }
#ifndef __EMSCRIPTEN__  // (no threads there: tools/fb/fb_port_compare.py has a limit of its own)
  std::thread([] { for (;;) { std::this_thread::sleep_for(std::chrono::milliseconds(20)); const double s = since; if (s >= 0 && now() - s > 10) { std::printf("\"timeout\": 1}\n"); std::fflush(stdout); std::_Exit(3); } } }).detach();
#endif
  const double c1 = 3.0 / 5, s1 = 4.0 / 5, c2 = 5.0 / 13, s2 = 12.0 / 13; const P3 R[3] = {{c1, s1, 0}, {-s1 * c2, c1 * c2, s2}, {s1 * s2, -c1 * s2, c2}};
  for (int k = 0; k < (int)S.size(); ++k) for (int t = 0; t < 5; ++t) { if (5 * k + t < from || !S[(size_t)k].ok) continue; const Solid& A = S[(size_t)k].s; const Box b = fvol::edgeBox(A); const double L = b.size(); const P3 c = (b.lo + b.hi) * 0.5, m = c + P3{L * 0.0131, L * 0.0077, L * 0.0053};
    Frame g; g.x = R[0]; g.y = R[1]; g.z = R[2]; auto shift = [&](const Frame& q, const P3& o, double x, double y, double z) { Frame r = q; r.o = o + q.x * x + q.y * y + q.z * z; return r; }; Solid B, sheet;  // (B lies behind the sheet)
    if (t == 0) { B = makeBox(shift(g, m, -1.5 * L, -1.5 * L, -2 * L), 3 * L, 3 * L, 2 * L); sheet = only(B, 1); }
    else if (t == 1) { B = makeBox(shift(Frame(), c, -1.5 * L, -1.5 * L, -2 * L), 3 * L, 3 * L, 2 * L); sheet = only(B, 1); }
    else if (t == 2) { B = makeCylinder(shift(g, m, 0, 0, -2 * L), 0.1371 * L, 4 * L); sheet = only(B, 2); }
    else if (t == 3) { std::array<double, 16> h; static const double w[16] = {.1, -.2, .1, .3, -.3, .6, -.4, .1, .2, -.5, .7, -.2, 0, .3, -.1, .2}; for (int i = 0; i < 16; ++i) h[(size_t)i] = 2 * L + 0.6 * L * w[i]; B = makeBumpy(shift(g, m, -1.5 * L, -1.5 * L, -2 * L), 3 * L, 3 * L, h); sheet = only(B, 1); }
    else { Frame z = g; z.x = R[2]; z.y = R[0]; z.z = R[1]; sheet = fsplit::both({only(makeBox(shift(g, m, -1.5 * L, -1.5 * L, -L), 3 * L, 3 * L, L), 1), only(makeBox(shift(z, m, -1.5 * L, -1.5 * L, -L), 3 * L, 3 * L, L), 1)}); }
    int free = 0; for (const Face& F : A.f) free += F.s.kind == Surf::BSpline; const double va = fastVolume(A); std::printf("{\"k\": %d, \"t\": \"%c\", \"faces\": %d, \"free\": %d, \"va\": %.17g, ", k, "pacfx"[t], (int)A.f.size(), free, va); std::fflush(stdout); const double t0 = now(); since = t0;
    try { const std::vector<SplitPart> P = fastSplit(A, sheet); const double d = now() - t0; since = -1; double x[3] = {0, 0, 0}; int q[3] = {0, 0, 0}; bool good = true; for (const SplitPart& p : P) { const double w = fastVolume(p.s); good = good && w > 0; x[p.side + 1] += w; ++q[p.side + 1]; } std::printf("\"status\": \"solved\", \"ms\": %.4f, \"parts\": [%d, %d, %d], \"volumes\": [%.17g, %.17g, %.17g]%s", d * 1e3, q[0], q[1], q[2], x[0], x[1], x[2], good ? "" : ", \"negative\": 1"); std::fflush(stdout);
      if (!keep.empty()) for (size_t i = 0; i < P.size(); ++i) { const std::string p = keep + "/" + stem + "_k" + std::to_string(k) + "_" + "pacfx"[t] + "_" + std::to_string(i) + ".step"; WriteReport W; std::ofstream(p, std::ios::binary) << writeStepFast(P[i].s, {}, &W); std::fprintf(stderr, "{\"path\": \"%s\", \"volume\": %.17g, \"faces\": %d, \"metres\": %.17g, \"solids\": %d, \"voids\": %d}\n", esc(p).c_str(), fastVolume(P[i].s), (int)W.faces, A.unitInMetres, (int)W.solids, (int)W.voids); } }
    catch (const std::exception& x) { since = -1; const FastError* w = dynamic_cast<const FastError*>(&x); std::printf("\"status\": \"refused\", \"kind\": \"%s\", \"why\": \"%s\", \"ms\": %.4f", w ? w->kind.c_str() : "error", esc(x.what()).c_str(), (now() - t0) * 1e3); }
    if (t < 4) { const double t1 = now(); std::printf(", \"boolean\": "); std::fflush(stdout); since = t1; try { const Solid I = fastBoolean(A, B, Op::Intersection), D = fastBoolean(A, B, Op::Difference); const double d = now() - t1; std::printf("{\"ms\": %.4f, \"lumps\": [%d, %d], \"volumes\": [%.17g, %.17g]}", d * 1e3, lumps(I), lumps(D), I.f.empty() ? 0 : fastVolume(I), D.f.empty() ? 0 : fastVolume(D)); } catch (const std::exception& x) { std::printf("{\"why\": \"%s\"}", esc(x.what()).c_str()); } since = -1; }
    std::printf("}\n"); std::fflush(stdout); }
}
