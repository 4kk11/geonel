// tools/fb/fb_chamfer_ways.cpp - one chamfer turned many ways, or gone every way there is: the volume has to stay what it is, or the answer has to be a refusal.   <exe> turned|ways [turns = 24]
//   a job a line on stdin: name TAB A.step TAB d in mm TAB x y z x y z ... (points on the edges, in mm); a line of JSON for each
// turned: the solid turned, written as STEP and read again, chamfered. The turns are the same for every job; the first is none. With OUT=folder every result is written there as name_turn.step.
// ways: fastChamfer goes several ways one after the other and gives back the first that comes out sound. Here each is gone by itself, and with each size of the tools: `w` tells the volume of all that come out.
#include "fast/fb_entry.hpp"
#include "fast/fb_chamfer.hpp"
#include <fstream>
#include <functional>
#include <iostream>
#include <random>
#include <sstream>
using namespace fb;
static std::string esc(std::string s) { for (char& c : s) if (c == '"' || c == '\\' || (unsigned char)c < 32) c = ' '; return s; }
static std::string said(const std::exception& x) { const FastError* z = dynamic_cast<const FastError*>(&x); return (z ? z->kind : std::string("error")) + ": " + esc(x.what()); }
// the edges that the points lie on
static std::vector<ChamferPick> picked(const Solid& A, const std::vector<P3>& at, double d) {
  const double size = boxOf(A).size(); std::vector<ChamferPick> P;
  for (const P3& q : at) { int best = -1; double far = 1e300; for (size_t e = 0; e < A.e.size(); ++e) { const Edge& E = A.e[e]; const double h = (E.t1 - E.t0) / 256; const auto off = [&](double t) { return dist(E.c.eval(std::min(E.t1, std::max(E.t0, t))), q); };
      double t = E.t0, m = 1e300; for (int k = 0; k <= 256; ++k) if (off(E.t0 + k * h) < m) m = off(t = E.t0 + k * h); for (double g = h; g > 1e-9 * h; g /= 2) for (double x : {t - g, t + g}) if (off(x) < m) m = off(t = x); if (m < far) far = m, best = (int)e; }
    if (!(far < 1e-5 * size)) throw FastError("pick", "no edge there"); bool had = false; for (const ChamferPick& p : P) had = had || p.edge == best; if (!had) P.push_back({best, d}); }
  return P; }
static Solid only(const std::string& text) { const auto Q = readStepFast(text); if (Q.size() != 1 || !Q[0].ok) throw FastError("read", Q.empty() ? "no solid" : Q[0].why); return Q[0].s; }

static void turned(const std::string& name, const Solid& A0, const std::vector<P3>& at, double d, int turns) {  // at, d: in the unit of A0
  const char* out = std::getenv("OUT"); std::mt19937 g(9); const auto U = [&] { return std::uniform_real_distribution<double>(-1, 1)(g); }; std::printf("\"turns\": [");
  for (int i = 0; i < turns; ++i) { Frame m; if (i) { P3 z{U(), U(), U()}, q{U(), U(), U()}; z = unit(z); m.z = z; m.x = unit(cross(z, q)); m.y = cross(z, m.x); } std::printf("%s", i ? ", " : "");
    try { Solid A = A0; if (i) { Solid M = moved(A0, m); M.unit = A0.unit; M.unitInMetres = A0.unitInMetres; A = only(writeStepFast(M)); } const double c = A0.unitInMetres / A.unitInMetres, mm = 1e3 * A.unitInMetres; std::vector<P3> q; for (const P3& u : at) q.push_back((m.x * u.x + m.y * u.y + m.z * u.z) * c);
      ChamferReport r; Solid R = fastChamfer(A, picked(A, q, d * c), {}, &r); std::string why; if (!fastCheck(R, &why)) throw FastError("check", why);
      if (out) { if (!(R.unitInMetres > 0)) { R.unit = A.unit; R.unitInMetres = A.unitInMetres; } std::ofstream(std::string(out) + "/" + name + "_" + std::to_string(i) + ".step", std::ios::binary) << writeStepFast(R); }
      std::printf("{\"v\": %.17g, \"va\": %.17g, \"f\": %zu}", fastVolume(R) * mm * mm * mm, fastVolume(A) * mm * mm * mm, R.f.size());
    } catch (const std::exception& x) { std::printf("{\"no\": \"%s\"}", said(x).c_str()); } }
  std::printf("]"); }

static void ways(const Solid& A, const std::vector<P3>& at, double d) {
  const std::vector<ChamferPick> P = picked(A, at, d); const double mm = 1e3 * A.unitInMetres; const char* c = ""; std::printf("\"va\": %.17g, \"w\": {", fastVolume(A) * mm * mm * mm);
  const auto put = [&](const std::string& n, const std::function<Solid()>& f) { try { const Solid R = f(); std::string why; if (!fastCheck(R, &why)) return; std::printf("%s\"%s\": %.17g", c, n.c_str(), fastVolume(R) * mm * mm * mm); c = ", "; } catch (const FastError&) {} };
  put("answer", [&] { return fastChamfer(A, P); }); ChamferOptions O[2]; O[1].flush = true;
  for (const ChamferOptions& o : O) { const std::string p = o.flush ? "flush " : ""; ChamferReport r; const auto one = [&](bool beyond) { Solid R; if (!fcham::merged(A, P, o, &r, R, beyond)) throw FastError("merge", "nothing to make one"); return R; };
    put(p + "plain", [&] { return fcham::asItIs(A, P, o, &r); }); put(p + "many", [&] { return fcham::asItIs(A, P, o, &r, true, nullptr, true); }); put(p + "beyond", [&] { return fcham::asItIs(A, P, o, &r, false, nullptr, false, true); }); put(p + "merged", [&] { return one(false); }); put(p + "merged beyond", [&] { return one(true); });
    fcham::Maker M(A, o, r); std::vector<fcham::Chain> C; try { C = M.chains(P); } catch (const FastError&) { continue; } bool both = false; for (const fcham::Chain& x : C) both = both || x.convex != C[0].convex; if (both) continue;  // (convex and concave ones go one after the other there: not all at once)
    for (const bool b : {false, true}) { M.beyond = b; M.strict = !b; for (double m : {0.1, 0.03, 0.3, 0.01, 0.8, 0.002}) { std::ostringstream n; n << p << (b ? "beyond " : "") << "m " << m; put(n.str(), [&] { std::vector<char> s; return M.once(C, m, s); }); } } }
  std::printf("}"); }

int main(int argc, char** argv) {
  const bool turn = argc > 1 && std::string(argv[1]) == "turned"; if (!turn && !(argc > 1 && std::string(argv[1]) == "ways")) { std::fprintf(stderr, "usage: turned|ways [turns] < jobs\n"); return 2; }
  const int turns = argc > 2 ? std::max(1, std::atoi(argv[2])) : 24; std::string l;
  while (std::getline(std::cin, l)) { std::vector<std::string> w; { std::stringstream s(l); std::string x; while (std::getline(s, x, '\t')) w.push_back(x); } if (w.size() < 4) continue; 
    std::printf("{\"name\": \"%s\", ", esc(w[0]).c_str());
    try { std::ifstream f(w[1], std::ios::binary); std::stringstream t; t << f.rdbuf(); const Solid A = only(t.str()); const double mm = 1e3 * A.unitInMetres; std::vector<P3> at; { std::stringstream s(w[3]); P3 p; while (s >> p.x >> p.y >> p.z) at.push_back(p * (1 / mm)); }
      if (turn) turned(w[0], A, at, std::atof(w[2].c_str()) / mm, turns); else ways(A, at, std::atof(w[2].c_str()) / mm);
    } catch (const std::exception& x) { std::printf("\"no\": \"%s\"", said(x).c_str()); }
    std::printf("}\n"); std::fflush(stdout); }
}
