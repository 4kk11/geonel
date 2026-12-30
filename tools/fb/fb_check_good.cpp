// tools/fb/fb_check_good.cpp — good solids that fastCheck (fb_check.hpp) must not refuse, made from every solid of samples/ that reads and checks:
// with a void inside (the solid small and turned inside out, in a cube the Boolean finds all within the material), with a copy far apart
// (two solids), and hollowed (shellSolid, walls of 1% and 3% of the size; where it refuses, its reason is counted: it checks what it makes).
// Prints for each list how many were made, how many fastCheck passed as one solid (CheckOptions::one), and the reasons of the rest; two versions give the same lists.
//   g++ -std=c++17 -O2 -Iinclude/ek -o good tools/fb/fb_check_good.cpp -lpthread && ./good samples   (about 3 minutes on the cloud machine)
#include "fast/fb_entry.hpp"
#include "fast/fb_offset.hpp"
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <map>
#include <sstream>
using namespace fb;
static void append(Solid& S, const Solid& T) { const int nv = (int)S.v.size(), ne = (int)S.e.size(); for (const Vertex& v : T.v) S.v.push_back(v); for (Edge e : T.e) { e.v0 += nv; e.v1 += nv; S.e.push_back(std::move(e)); }
  for (Face f : T.f) { for (Ring& r : f.rings) { for (Half& h : r.h) h.e += ne; if (r.pole >= 0) r.pole += nv; } S.f.push_back(std::move(f)); } }
static Solid inverted(Solid T) { for (Face& f : T.f) { f.flip = !f.flip; for (Ring& r : f.rings) { std::reverse(r.h.begin(), r.h.end()); for (Half& h : r.h) h.rev = !h.rev; } } return T; }
int main(int argc, char** argv) {
  if (argc < 2) { std::fprintf(stderr, "usage: good <folder>\n"); return 2; }
  std::vector<std::string> f; for (auto& e : std::filesystem::recursive_directory_iterator(argv[1])) if (e.path().extension() == ".step" || e.path().extension() == ".stp") f.push_back(e.path().string()); std::sort(f.begin(), f.end());
  const char* names[4] = {"void", "apart", "hollow 1%", "hollow 3%"}; int made[4] = {}, passed[4] = {}, notMade[4] = {}; std::map<std::string, int> why[4], whyNot[4]; size_t n = 0; const bool show = std::getenv("FBG_SHOW") != nullptr;
  for (const auto& p : f) { std::ifstream in(p); std::stringstream b; b << in.rdbuf(); std::vector<StepSolid> l; try { l = readStepFast(b.str()); } catch (const FastError&) { continue; }
    for (StepSolid& s : l) { if (!s.ok || s.s.f.empty() || !fastCheck(s.s)) continue; ++n; const Solid& S = s.s; const Box bx = fvol::edgeBox(S); const P3 c = (bx.lo + bx.hi) * 0.5; const double z = bx.size();
      for (int k = 0; k < 4; ++k) { Solid M; bool ok = false; std::string no;
        if (k == 0) { const double h = 0.02 * z; for (size_t i = 0; i < S.f.size() && i < 12 && !ok; ++i) { const Domain D = faceDomain(S, (int)i); UV q; P3 pt; if (!D.inside(q, pt)) continue; P3 nn = S.f[i].s.normal(q.u, q.v); if (S.f[i].flip) nn = nn * -1.0; const P3 m = pt - nn * (0.06 * z);
            const Solid cube = makeBox(m - P3{h, h, h}, m + P3{h, h, h}); double v = -1; try { v = fastVolume(fastBoolean(S, cube, Op::Intersection)); } catch (const FastError&) { continue; } if (!(std::fabs(v - 8 * h * h * h) <= 1e-9 * 8 * h * h * h)) continue;
            const double sc = 1.6 * h / z; Frame fr; fr.o = m - c * sc; M = S; append(M, inverted(moved(S, fr, sc))); ok = true; } if (!ok) no = "no room for it"; }
        else if (k == 1) { Frame fr; fr.o = P3{3 * z, 0, 0}; M = S; append(M, moved(S, fr)); ok = true; }
        else { try { M = shellSolid(S, (k == 2 ? 0.01 : 0.03) * z); ok = !M.f.empty(); if (!ok) no = "nothing"; } catch (const FastError& e) { no = std::string(e.kind) + ": " + e.what(); } }
        if (!ok) { ++notMade[k]; ++whyNot[k][no.substr(0, std::min<size_t>(no.size(), 60))]; continue; } ++made[k]; std::string w; CheckOptions one; one.one = true; if (fastCheck(M, &w, one)) ++passed[k]; else { ++why[k][w.substr(0, std::min<size_t>(w.size(), 60))]; if (show) std::printf("  refused %s: %s: %s\n", names[k], p.c_str(), w.c_str()); } } } }
  std::printf("%zu good solids read\n", n);
  for (int k = 0; k < 4; ++k) { std::printf("%-10s made %4d, fastCheck passed %4d, refused %4d; not made %4d\n", names[k], made[k], passed[k], made[k] - passed[k], notMade[k]); for (const auto& x : why[k]) std::printf("      refused %4d %s\n", x.second, x.first.c_str()); for (const auto& x : whyNot[k]) std::printf("      not made %4d %s\n", x.second, x.first.c_str()); }
  return 0; }
