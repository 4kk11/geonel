// fb_ssi_bench.cpp - the time of each operation on samples/ (about 30 s on one thread): the 9 Booleans of tools/fb/fb_samples.cpp and the
// 5 cuts of tools/fb/fb_split_step.cpp (a turned plane, a plane along the axes, a cylinder, a free-form sheet, two crossing planes).
// The cuts are where most of the time goes: a free-form face meets the edges of the other (fb_ssi.hpp curveSurf) and the faces are traced (fb_face.hpp).
//   g++ -std=c++17 -O2 -ffp-contract=off -pthread -I include/ek -o build/fb_ssi_bench tools/fb/fb_ssi_bench.cpp
//   EK_FB_THREADS=1 build/fb_ssi_bench samples [part of a path] [repeats] > out.txt     one line an operation: file solid op free-faces ms answer
//   NO_SPLIT=1 or NO_BOOL=1 leaves the one or the other out. The answers of two versions are the same when the lines are, but for the ms
//   (python: [l.split()[:4] + l.split()[5:] for l in open(f)]). On stderr: the sums of the Booleans and of the cuts.
#include "fast/fb_entry.hpp"
#include "fast/fb_make.hpp"
#include "fast/fb_split.hpp"
#include <chrono>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <sstream>
using namespace fb;
static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
static Solid only(Solid S, int f) { S.f = {S.f[(size_t)f]}; ftidy::compact(S); return S; }
int main(int argc, char** argv) {
  std::vector<std::string> f; for (auto& e : std::filesystem::recursive_directory_iterator(argv[1])) if ((e.path().extension() == ".step" || e.path().extension() == ".stp")) f.push_back(e.path().string()); std::sort(f.begin(), f.end());
  const std::string filt = argc > 2 ? argv[2] : ""; const int reps = argc > 3 ? std::atoi(argv[3]) : 1; const bool doSplit = !std::getenv("NO_SPLIT"), doBool = !std::getenv("NO_BOOL");
  double tb = 0, ts = 0;
  for (auto& p : f) { if (!filt.empty() && p.find(filt) == std::string::npos) continue; std::ifstream in(p); std::stringstream b; b << in.rdbuf(); std::vector<StepSolid> l; try { l = readStepFast(b.str()); } catch (const FastError& e) { continue; }
    std::string name = p.substr(p.find("samples/") + 8); int k = 0;
    for (auto& s : l) { ++k; if (!s.ok) continue; const Solid& A = s.s; const Box B = fvol::edgeBox(A); const double z = B.size(); const P3 c = (B.lo + B.hi) * 0.5; if (!(z > 0) || z > 1e200) continue; int free = 0; for (const Face& F : A.f) free += F.s.kind == Surf::BSpline;
      if (doBool) { const Solid T[] = {makeBox(c + P3{0.01 * z, 0.013 * z, 0.017 * z}, c + P3{z, z, z}), makeCylinder(frameZ(c + P3{0.03 * z, 0.02 * z, -z}, {0.1, 0.05, 1}), 0.11 * z, 2 * z), makeSphere(frameZ(c + P3{0.12 * z, -0.07 * z, 0.09 * z}, {0, 0, 1}), 0.23 * z)};
        for (int t = 0; t < 3; ++t) for (Op o : {Op::Union, Op::Intersection, Op::Difference}) { double best = 1e300; std::string ans;
          for (int r = 0; r < reps; ++r) { const double t0 = now(); char buf[200]; try { Options q; q.merge = 1; const Solid R = fastBoolean(A, T[t], o, q); const double d = now() - t0; best = std::min(best, d); std::snprintf(buf, sizeof buf, "%.10g %zu", R.f.empty() ? 0 : fastVolume(R), R.f.size()); } catch (const FastError& e) { best = std::min(best, now() - t0); std::snprintf(buf, sizeof buf, "refused %s", e.kind.c_str()); } ans = buf; }
          tb += best; std::printf("%s %d b%d%d %d %.3f %s\n", name.c_str(), k, t, (int)o, free, best * 1e3, ans.c_str()); std::fflush(stdout); } }
      if (doSplit) { const double c1 = 3.0 / 5, s1 = 4.0 / 5, c2 = 5.0 / 13, s2 = 12.0 / 13; const P3 R[3] = {{c1, s1, 0}, {-s1 * c2, c1 * c2, s2}, {s1 * s2, -c1 * s2, c2}}; const double L = z; const P3 m = c + P3{L * 0.0131, L * 0.0077, L * 0.0053};
        Frame g; g.x = R[0]; g.y = R[1]; g.z = R[2]; auto shift = [&](const Frame& q, const P3& o, double x, double y, double zz) { Frame r = q; r.o = o + q.x * x + q.y * y + q.z * zz; return r; };
        for (int t = 0; t < 5; ++t) { Solid Bs, sheet;
          if (t == 0) { Bs = makeBox(shift(g, m, -1.5 * L, -1.5 * L, -2 * L), 3 * L, 3 * L, 2 * L); sheet = only(Bs, 1); }
          else if (t == 1) { Bs = makeBox(shift(Frame(), c, -1.5 * L, -1.5 * L, -2 * L), 3 * L, 3 * L, 2 * L); sheet = only(Bs, 1); }
          else if (t == 2) { Bs = makeCylinder(shift(g, m, 0, 0, -2 * L), 0.1371 * L, 4 * L); sheet = only(Bs, 2); }
          else if (t == 3) { std::array<double, 16> h; static const double w[16] = {.1, -.2, .1, .3, -.3, .6, -.4, .1, .2, -.5, .7, -.2, 0, .3, -.1, .2}; for (int i = 0; i < 16; ++i) h[(size_t)i] = 2 * L + 0.6 * L * w[i]; Bs = makeBumpy(shift(g, m, -1.5 * L, -1.5 * L, -2 * L), 3 * L, 3 * L, h); sheet = only(Bs, 1); }
          else { Frame zz = g; zz.x = R[2]; zz.y = R[0]; zz.z = R[1]; sheet = fsplit::both({only(makeBox(shift(g, m, -1.5 * L, -1.5 * L, -L), 3 * L, 3 * L, L), 1), only(makeBox(shift(zz, m, -1.5 * L, -1.5 * L, -L), 3 * L, 3 * L, L), 1)}); }
          double best = 1e300; std::string ans;
          for (int r = 0; r < reps; ++r) { const double t0 = now(); char buf[300]; try { const std::vector<SplitPart> P = fastSplit(A, sheet); const double d = now() - t0; best = std::min(best, d); double x[3] = {0, 0, 0}; int q[3] = {0, 0, 0}; for (const SplitPart& pp : P) { x[pp.side + 1] += fastVolume(pp.s); ++q[pp.side + 1]; } std::snprintf(buf, sizeof buf, "%d,%d,%d %.10g %.10g %.10g", q[0], q[1], q[2], x[0], x[1], x[2]); } catch (const FastError& e) { best = std::min(best, now() - t0); std::snprintf(buf, sizeof buf, "refused %s", e.kind.c_str()); } ans = buf; }
          ts += best; std::printf("%s %d s%c %d %.3f %s\n", name.c_str(), k, "pacfx"[t], free, best * 1e3, ans.c_str()); std::fflush(stdout); } } } }
  std::fprintf(stderr, "bool %.0f ms, split %.0f ms\n", tb * 1e3, ts * 1e3); }
