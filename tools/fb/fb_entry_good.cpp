// tools/fb/fb_entry_good.cpp — the entrance (fastAnswer, fb_entry.hpp) on operands of several shells, made from every solid of samples/ that reads
// and checks: the solid with a copy far apart, with a copy moved by a third of its size (they overlap), and with a void inside (the solid small
// and turned inside out, in a cube the Boolean finds all within it). Each is written to a file as one operand (solid 0 of the file, and solid 1
// where the writer made two), and united, intersected and taken away with a box, a rod and a ball as tools/fb/fb_samples.cpp does.
// Prints per list how many answers were ok, refused (by kind), and said not one solid; with FBE_EACH=1 one line and a hash per answer, so that
// two versions can be compared answer by answer.
//   g++ -std=c++17 -O2 -Iinclude/ek -o egood tools/fb/fb_entry_good.cpp -lpthread && ./egood samples [how many solids, default all]
#include "fast/fb_entry.hpp"
#include "fast/fb_make.hpp"
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <map>
#include <sstream>
using namespace fb;
// what the answer says of one solid (FastAnswer::notOne), where the version has it
template <class T> static auto noteOf(const T& r, int) -> decltype(r.notOne) { return r.notOne; }
template <class T> static std::string noteOf(const T&, long) { return {}; }
static void append(Solid& S, const Solid& T) { const int nv = (int)S.v.size(), ne = (int)S.e.size(); for (const Vertex& v : T.v) S.v.push_back(v); for (Edge e : T.e) { e.v0 += nv; e.v1 += nv; S.e.push_back(std::move(e)); }
  for (Face f : T.f) { for (Ring& r : f.rings) { for (Half& h : r.h) h.e += ne; if (r.pole >= 0) r.pole += nv; } S.f.push_back(std::move(f)); } }
static Solid inverted(Solid T) { for (Face& f : T.f) { f.flip = !f.flip; for (Ring& r : f.rings) { std::reverse(r.h.begin(), r.h.end()); for (Half& h : r.h) h.rev = !h.rev; } } return T; }
int main(int argc, char** argv) {
  if (argc < 2) { std::fprintf(stderr, "usage: egood <folder> [most]\n"); return 2; } const int most = argc > 2 ? std::atoi(argv[2]) : 1 << 30; const bool each = std::getenv("FBE_EACH") != nullptr;
  std::vector<std::string> f; for (auto& e : std::filesystem::recursive_directory_iterator(argv[1])) if (e.path().extension() == ".step" || e.path().extension() == ".stp") f.push_back(e.path().string()); std::sort(f.begin(), f.end());
  const char* names[3] = {"apart", "overlap", "void"}; int ok[3] = {}, all[3] = {}, notOne[3] = {}; std::map<std::string, int> why[3]; int n = 0;
  for (const auto& p : f) { if (n >= most) break; std::ifstream in(p); std::stringstream b; b << in.rdbuf(); std::vector<StepSolid> l; try { l = readStepFast(b.str()); } catch (const FastError&) { continue; }
    for (size_t si = 0; si < l.size() && n < most; ++si) { const StepSolid& s = l[si]; if (!s.ok || s.s.f.empty() || !fastCheck(s.s)) continue; ++n; const Solid& S = s.s; const Box bx = fvol::edgeBox(S); const P3 c = (bx.lo + bx.hi) * 0.5; const double z = bx.size();
      const Solid T[] = {makeBox(c + P3{0.01 * z, 0.013 * z, 0.017 * z}, c + P3{z, z, z}), makeCylinder(frameZ(c + P3{0.03 * z, 0.02 * z, -z}, {0.1, 0.05, 1}), 0.11 * z, 2 * z), makeSphere(frameZ(c + P3{0.12 * z, -0.07 * z, 0.09 * z}, {0, 0, 1}), 0.23 * z)};
      std::string tt[3]; for (int t = 0; t < 3; ++t) { Solid q = T[t]; q.unit = S.unit; q.unitInMetres = S.unitInMetres; tt[t] = writeStepFast(q); }
      for (int k = 0; k < 3; ++k) { Solid M = S; bool made = true;
        if (k == 0) { Frame fr; fr.o = P3{3 * z, 0, 0}; append(M, moved(S, fr)); } else if (k == 1) { Frame fr; fr.o = P3{z / 3, z / 5, z / 7}; append(M, moved(S, fr)); }
        else { made = false; const double h = 0.02 * z; for (size_t i = 0; i < S.f.size() && i < 12 && !made; ++i) { const Domain D = faceDomain(S, (int)i); UV q; P3 pt; if (!D.inside(q, pt)) continue; P3 nn = S.f[i].s.normal(q.u, q.v); if (S.f[i].flip) nn = nn * -1.0; const P3 m = pt - nn * (0.06 * z);
            const Solid cube = makeBox(m - P3{h, h, h}, m + P3{h, h, h}); double v = -1; try { v = fastVolume(fastBoolean(S, cube, Op::Intersection)); } catch (const FastError&) { continue; } if (!(std::fabs(v - 8 * h * h * h) <= 1e-9 * 8 * h * h * h)) continue;
            const double sc = 1.6 * h / z; Frame fr; fr.o = m - c * sc; append(M, inverted(moved(S, fr, sc))); made = true; } }
        if (!made) continue; std::string ta; try { ta = writeStepFast(M); } catch (const FastError& e) { ++all[k]; ++why[k][std::string("write: ") + e.what()]; continue; } size_t solids = 0; for (size_t i = 0; (i = ta.find("MANIFOLD_SOLID_BREP", i)) != std::string::npos; ++i) ++solids;
        for (size_t ka = 0; ka < std::min<size_t>(2, std::max<size_t>(1, solids)); ++ka) for (int t = 0; t < 3; ++t) for (int o = 0; o < 3; ++o) { const FastAnswer r = fastAnswer(ta, tt[t], ka, 0, (Op)o); ++all[k]; if (r.ok) ++ok[k]; else ++why[k][r.kind + ": " + r.why.substr(0, std::min<size_t>(r.why.size(), 50))]; const std::string note = noteOf(r, 0); if (!note.empty()) ++notOne[k];
          if (each) std::printf("%s %zu %s %zu %d %d %s %016zx %s\n", p.c_str(), si, names[k], ka, t, o, r.ok ? "ok" : r.kind.c_str(), std::hash<std::string>()(r.text + r.why), note.c_str()); } } } }
  std::printf("%d solids\n", n); for (int k = 0; k < 3; ++k) { std::printf("%-8s answers %5d, ok %5d, refused %5d, said not one solid %d\n", names[k], all[k], ok[k], all[k] - ok[k], notOne[k]); for (const auto& x : why[k]) std::printf("      %5d %s\n", x.second, x.first.c_str()); }
  return 0; }
