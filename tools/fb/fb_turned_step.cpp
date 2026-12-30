// tools/fb/fb_turned_step.cpp - the same solids turned together, many ways: the volume has to stay what it is, or the answer has to be a refusal.   <exe> [turns = 100]
//   a job a line on stdin, tabs between; a line of JSON for each operation: how often which volume came, and which refusal, and in which turn first
//     name  a.step  b.step;b.step;...                                       union, intersection, difference (more than one b: fastManyAnswer)
//     name  a.step  -  offset|shell|chamfer|fillet  d  x y z x y z ...      one solid: d and the points in mm. shell: a point on the flat face that is left out, and its normal; chamfer, fillet: a point on every edge
//   Of one solid the change of the volume is told, not the volume: a blend is a small part of the whole. va: the volume before; all in m3.
// The entrance of the app, as it is and (two solids) with contacts asked for; TURN_ASKED=0: only as it is. Offsets, shells and chamfers: the function and fastCheck. The turns are the same for every job; the first is none.
#include "fast/fb_entry.hpp"
#include "fast/fb_chamfer.hpp"
#include "fast/fb_offset.hpp"
#include <fstream>
#include <iostream>
#include <map>
#include <random>
#include <sstream>
using namespace fb;
static std::string esc(std::string s) { for (char& c : s) if (c == '"' || c == '\\' || (unsigned char)c < 32) c = ' '; return s; }
static std::string load(const std::string& p) { std::ifstream f(p, std::ios::binary); std::stringstream s; s << f.rdbuf(); return s.str(); }
static std::vector<std::string> cutAt(const std::string& l, char c) { std::vector<std::string> w; std::stringstream s(l); std::string x; while (std::getline(s, x, c)) w.push_back(x); return w; }
struct Seen { int n = 0, first = -1; }; using Tally = std::map<std::string, Seen>;
static void note(Tally& T, bool ok, double v, const std::string& why, int turn) { char x[64]; std::snprintf(x, sizeof x, "%.9g", v); Seen& s = T[ok ? x : "refused: " + why.substr(0, 90)]; if (!s.n++) s.first = turn; }
static void tell(const std::string& name, const std::string& op, int asked, int turns, double va, const Tally& T) { std::printf("{\"name\": \"%s\", \"op\": \"%s\", \"asked\": %d, \"turns\": %d, \"va\": %.9g, \"seen\": {", esc(name).c_str(), op.c_str(), asked, turns, va); const char* c = ""; for (const auto& s : T) { std::printf("%s\"%s\": [%d, %d]", c, esc(s.first).c_str(), s.second.n, s.second.first); c = ", "; } std::printf("}}\n"); std::fflush(stdout); }
static int edgeAt(const Solid& A, const P3& q) { int b = -1; double far = 1e300; for (size_t e = 0; e < A.e.size(); ++e) { double d; closestOnCurve(A.e[e].c, A.e[e].t0, A.e[e].t1, q, &d); if (d < far) far = d, b = (int)e; } if (!(far < 1e-5 * boxOf(A).size())) throw FastError("pick", "no edge there"); return b; }
// one solid: the change of its volume, m3. d and the points in mm (the file need not be in the unit the solid came in)
static double changed(const std::string& text, const std::string& op, double d, std::vector<P3> at) {
  auto S = readStepFast(text); if (S.size() != 1 || !S[0].ok) throw FastError("read", "not one sound solid"); const Solid& A = S[0].s; const double va = fastVolume(A), k3 = std::pow(A.unitInMetres, 3), mm = 1e3 * A.unitInMetres; d /= mm; for (size_t j = 0; j < at.size(); ++j) if (op != "shell" || j != 1) at[j] = at[j] * (1 / mm);
  if (op == "fillet") { FilletWant w; w.radius = d; for (const P3& p : at) { const int e = edgeAt(A, p); bool had = false; for (const FilletPick& q : w.edges) had = had || q.edge == e; if (!had) { FilletPick q; q.edge = e; w.edges.push_back(q); } } const FastManyAnswer r = fastFilletAnswer(text, 0, w); if (!r.ok) throw FastError(r.kind, r.why); return (r.volume - va) * k3; }
  Solid R; if (op == "chamfer") { std::vector<ChamferPick> P; for (const P3& p : at) { const int e = edgeAt(A, p); bool had = false; for (const ChamferPick& q : P) had = had || q.edge == e; if (!had) P.push_back({e, d}); } R = fastChamfer(A, P); }
  else if (op == "offset") R = offsetSolid(A, d);
  else { std::vector<int> open; if (at.size() == 2) { for (size_t i = 0; i < A.f.size(); ++i) { const Face& F = A.f[i]; if (F.s.kind == Surf::Plane && dot(F.s.f.z, at[1]) * (F.flip ? -1 : 1) > 1 - 1e-6 && std::fabs(dot(F.s.f.o - at[0], at[1])) < 1e-4 * boxOf(A).size()) open.push_back((int)i); } if (open.size() != 1) throw FastError("open", "not one face on that plane"); } R = shellSolid(A, d, open); }
  std::string why; if (!fastCheck(R, &why)) throw FastError("check", why); return (fastVolume(R) - va) * k3; }
int main(int argc, char** argv) {
  const int turns = argc > 1 ? std::max(1, std::atoi(argv[1])) : 100; const char* z0 = std::getenv("TURN_ASKED"); const int asks = z0 && *z0 == '0' ? 1 : 2; std::string l;
  while (std::getline(std::cin, l)) { const std::vector<std::string> w = cutAt(l, '\t'); if (w.size() < 3) continue; std::mt19937 g(9); auto U = [&](double x, double y) { return std::uniform_real_distribution<double>(x, y)(g); };
    std::vector<Frame> M(1); while ((int)M.size() < turns) { Frame m; const P3 z{U(-1, 1), U(-1, 1), U(-1, 1)}, q{U(-1, 1), U(-1, 1), U(-1, 1)}; m.z = unit(z); m.x = unit(cross(m.z, q)); m.y = cross(m.z, m.x); M.push_back(m); }
    const auto one = [&](const std::string& p) { auto v = readStepFast(load(p)); if (v.size() != 1 || !v[0].ok) throw FastError("read", p.substr(p.find_last_of('/') + 1) + " is not one sound solid"); return v[0].s; };
    try { const Solid A = one(w[1]); const double k = std::pow(A.unitInMetres, 3), va = fastVolume(A) * k;
      if (w.size() > 4) { const double mm = 1e3 * A.unitInMetres, d = std::atof(w[4].c_str()); std::vector<P3> at; if (w.size() > 5) { std::stringstream s(w[5]); P3 p; while (s >> p.x >> p.y >> p.z) at.push_back(p); } const bool face = w[3] == "shell"; Tally T;
        for (int i = 0; i < (int)M.size(); ++i) { std::vector<P3> q; for (size_t j = 0; j < at.size(); ++j) { const P3 p = face && j == 1 ? at[j] : at[j] * (1 / mm), t = M[(size_t)i].at(p.x, p.y, p.z); q.push_back(face && j == 1 ? t : t * mm); } const std::string t = writeStepFast(i ? moved(A, M[(size_t)i]) : A); try { note(T, true, changed(t, w[3], d, q), "", i); } catch (const std::exception& e) { note(T, false, 0, e.what(), i); } }
        tell(w[0], w[3], 0, turns, va, T); continue; }
      std::vector<Solid> B; for (const std::string& p : cutAt(w[2], ';')) B.push_back(one(p)); const Op ops[3] = {Op::Union, Op::Intersection, Op::Difference}; const char* names[3] = {"union", "intersection", "difference"}; Tally T[3][2]; const int n = B.size() > 1 ? 1 : asks;
      for (int i = 0; i < (int)M.size(); ++i) { const Frame& m = M[(size_t)i]; const std::string ta = writeStepFast(i ? moved(A, m) : A); std::vector<std::string> tb; for (const Solid& b : B) tb.push_back(writeStepFast(i ? moved(b, m) : b));
        for (int o = 0; o < 3; ++o) for (int ask = 0; ask < n; ++ask) { if (B.size() > 1) { const FastManyAnswer r = fastManyAnswer({ta}, tb, ops[o]); note(T[o][0], r.ok, r.volume * std::pow(r.unitInMetres, 3), r.why, i); continue; } FastLimits L; L.contacts = ask != 0; const FastAnswer r = fastAnswer(ta, tb[0], 0, 0, ops[o], false, L); note(T[o][ask], r.ok, r.volume * std::pow(r.unitInMetres, 3), r.why, i); } }
      for (int o = 0; o < 3; ++o) for (int ask = 0; ask < n; ++ask) tell(w[0], names[o], ask, turns, va, T[o][ask]);
    } catch (const std::exception& e) { std::printf("{\"name\": \"%s\", \"error\": \"%s\"}\n", esc(w[0]).c_str(), esc(e.what()).c_str()); std::fflush(stdout); } }
}
