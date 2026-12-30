// fb_offset_parts.cpp - parts made from a seed (tools/fb/fb_parts.hpp) for measuring offsetSolid and shellSolid (include/ek/fast/fb_offset.hpp) as real parts are measured.
//   fb_offset_parts dump <folder> <first seed> <last seed>     each part as part<seed>.step: then tools/fb/fb_real_ops.py run <folder> --only offset (or shell), as on the Mac
//   fb_offset_parts say <seed>                                   what the part is: its faces by kind, its steps
//   fb_offset_parts why <seed> <d>                               where moving the faces of it by d (all of them) is refused: which faces bend too much, which vertices and edges fail
#include "fb_parts.hpp"
#include "fast/fb_step_out.hpp"
#include "fast/fb_offset.hpp"
#include <fstream>
#include <map>
using namespace fb;

static const char* kindOf(const Surf& s) { switch (s.kind) { case Surf::Plane: return "plane"; case Surf::Cylinder: return "cyl"; case Surf::Cone: return "cone"; case Surf::Sphere: return "ball"; case Surf::Torus: return "torus"; default: return "free"; } }
static std::string face(const fparts::Part& p, const Solid& S, int f, int from) { const Surf& s = S.f[(size_t)f].s; char b[200]; const int st = from >= 0 && from < (int)p.made.size() ? p.made[(size_t)from] : -2; std::snprintf(b, sizeof b, "f%d(%s r %.3g, %s, %zu rings, %zu edges)", from, kindOf(s), s.kind == Surf::Torus ? s.r2 : s.r, st >= 0 ? p.steps[(size_t)st].kind.c_str() : st == -1 ? "block" : "?", S.f[(size_t)f].rings.size(), S.f[(size_t)f].rings.empty() ? (size_t)0 : S.f[(size_t)f].rings[0].h.size()); return b; }
static void why(const fparts::Part& p, double d) {
  const Solid& S0 = p.s; const double size = boxOf(S0).size(), eps = 1e-6 * size; Solid S = S0; std::vector<int> from(S0.f.size()); std::iota(from.begin(), from.end(), 0); std::vector<double> by(S0.f.size(), d);
  for (int round = 0; round < 5; ++round) { std::vector<int> bad; std::vector<Surf> to(S.f.size()); for (size_t f = 0; f < S.f.size(); ++f) { to[f] = S.f[f].s; if (!foff::surfaceAt(S, (int)f, by[f], eps, to[f])) bad.push_back((int)f); } if (bad.empty()) break;
    std::printf("round %d: %zu faces bend more than d:", round, bad.size()); for (int f : bad) std::printf(" %s", face(p, S, f, from[(size_t)f]).c_str()); std::puts("");
    std::vector<int> id; try { S = withoutFaces(S, bad, &id); } catch (const FastError& e) { std::printf("  left out: refused: %s\n", e.what()); return; } std::vector<double> b2; for (int& k : id) { b2.push_back(by[(size_t)k]); k = from[(size_t)k]; } from = id; by = b2; }
  std::vector<Surf> to(S.f.size()); std::vector<char> moved(S.f.size(), 1); for (size_t f = 0; f < S.f.size(); ++f) foff::surfaceAt(S, (int)f, by[f], eps, to[f]); RefaceOptions o; o.by = &by; o.fit = eps; freface::Maker M(S, to, moved, o);
  M.R = S; for (size_t f = 0; f < S.f.size(); ++f) M.R.f[f].s = to[f]; for (size_t e = 0; e < S.e.size(); ++e) M.smooth[e] = !M.twice[e] && M.ef[e][0] >= 0 && M.ef[e][1] >= 0 && M.tangent((int)e);
  int nv = 0, ne = 0; for (size_t v = 0; v < S.v.size(); ++v) { if (M.vf[v].empty()) continue; try { M.R.v[v].p = M.vertex((int)v); } catch (const FastError& e) { if (++nv <= 12) { std::printf("vertex %zu: %s; faces", v, e.what()); for (int f : M.vf[v]) std::printf(" %s", face(p, S, f, from[(size_t)f]).c_str()); std::puts(""); } } }
  for (size_t e = 0; e < S.e.size(); ++e) { try { M.edge((int)e); } catch (const FastError& x) { if (++ne <= 12) { const Edge& E = S.e[e]; std::printf("edge %zu (len %.3g): %s; faces", e, dist(E.c.eval(E.t0), E.c.eval(E.t1)) + (E.v0 == E.v1 ? 1e9 : 0), x.what()); for (int f : M.ef[e]) if (f >= 0) std::printf(" %s", face(p, S, f, from[(size_t)f]).c_str()); std::puts(""); } } }
  std::printf("%d vertices and %d edges fail\n", nv, ne);
  try { const Solid R = offsetSolid(S0, d); std::printf("offsetSolid: solved, %zu faces\n", R.f.size()); } catch (const FastError& e) { std::printf("offsetSolid: %s, %s\n", e.kind.c_str(), e.what()); } }

int main(int argc, char** argv) {
  if (argc >= 5 && std::string(argv[1]) == "dump") {
    const std::string dir = argv[2]; const int a = std::atoi(argv[3]), b = std::atoi(argv[4]);
    for (int s = a; s <= b; ++s) { const fparts::Part p = fparts::makePart((unsigned)s); Solid T = p.s; T.unit = "millimetre"; T.unitInMetres = 0.001; std::ofstream(dir + "/part" + (s < 10 ? "0" : "") + std::to_string(s) + ".step", std::ios::binary) << writeStepFast(T); std::printf("part %d: %s, %zu faces\n", s, p.base.c_str(), p.s.f.size()); }
    return 0; }
  if (argc >= 3 && std::string(argv[1]) == "say") {
    const fparts::Part p = fparts::makePart((unsigned)std::atoi(argv[2])); std::map<int, int> k; for (const Face& f : p.s.f) ++k[(int)f.s.kind]; std::printf("%s, %zu faces:", p.base.c_str(), p.s.f.size()); for (const auto& x : k) std::printf(" kind %d: %d", x.first, x.second); std::puts("");
    for (size_t i = 0; i < p.steps.size(); ++i) { const fparts::Step& s = p.steps[i]; std::printf("  %zu %s%s r %.3g %.3g h %.3g w %.3g faces %zu\n", i, s.kind.c_str(), s.done ? "" : " (not done)", s.r, s.r2, s.h, s.w, s.faces.size()); } return 0; }
  if (argc >= 4 && std::string(argv[1]) == "why") { why(fparts::makePart((unsigned)std::atoi(argv[2])), std::atof(argv[3])); return 0; }
  std::fprintf(stderr, "fb_offset_parts dump <folder> <first seed> <last seed> | say <seed>\n"); return 2; }
