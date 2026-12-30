// fb_check_mutants.cpp — does the check of the fast engine (fb_check.hpp) see a solid that is broken on purpose? Good solids (every solid
// of samples/ that is read and passes, and results of Booleans of made shapes) are broken in one way each, many times, and looked at by
//   check   fastCheck alone
//   after   what the entrance does with a result after the Boolean (fb_entry.hpp) but the sums: fastCheck, a volume more than 0, the
//           text written and read back as as many faces and the same volume
// Also counted: solids that are moved or turned only (good ones), and what the two say of them (a good solid that is refused is a fault too).
//   g++ -std=c++17 -O2 -Iinclude/ek -o mut tools/fb/fb_check_mutants.cpp -lpthread && ./mut samples [seed] [made]
// One line per kind: how many, how many each saw, and what was missed with a volume within 1e-5 (the sums of the entrance would miss it too).
// FBM_SHOW=kind prints the solids missed of that kind.
#include "fast/fb_entry.hpp"
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <map>
#include <random>
#include <sstream>
using namespace fb;

static std::mt19937_64 g_r;
static double rnd(double a, double b) { return a + (b - a) * std::uniform_real_distribution<double>(0, 1)(g_r); }
static size_t pick(size_t n) { return (size_t)(g_r() % n); }
static P3 dir() { for (;;) { const P3 p{rnd(-1, 1), rnd(-1, 1), rnd(-1, 1)}; if (norm(p) > 0.2 && norm(p) <= 1) return unit(p); } }
static Box eboxOf(const Solid& S) { return fvol::edgeBox(S); }
static double tolOf(const Solid& S) { return S.tol > 0 ? S.tol : 1e-7 * eboxOf(S).size(); }

static void shiftCurve(Curve& c, const P3& d) { c.f.o = c.f.o + d; for (P3& p : c.cp) p = p + d; for (P3& p : c.pts) p = p + d; }
static void shiftSurf(Surf& s, const P3& d) { s.f.o = s.f.o + d; for (P3& p : s.cp) p = p + d; }
// the outer normal of face f near a point of its first edge
static P3 normalOf(const Solid& S, int f, P3* at = nullptr) { const Face& F = S.f[(size_t)f]; P3 p = F.s.f.o; for (const Ring& r : F.rings) if (!r.h.empty()) { const Edge& e = S.e[(size_t)r.h[0].e]; p = e.c.eval(0.5 * (e.t0 + e.t1)); break; } const UV q = F.s.nearest(p); if (at) *at = F.s.eval(q.u, q.v); const P3 n = F.s.normal(q.u, q.v); return F.flip ? n * -1.0 : n; }

// a copy of the shells of T added to S as shells of their own
static void append(Solid& S, const Solid& T) { const int nv = (int)S.v.size(), ne = (int)S.e.size(); for (const Vertex& v : T.v) S.v.push_back(v); for (Edge e : T.e) { e.v0 += nv; e.v1 += nv; S.e.push_back(std::move(e)); } for (Face f : T.f) { for (Ring& r : f.rings) { for (Half& h : r.h) h.e += ne; if (r.pole >= 0) r.pole += nv; } S.f.push_back(std::move(f)); } }
static Solid inverted(Solid T) { for (Face& f : T.f) { f.flip = !f.flip; for (Ring& r : f.rings) { std::reverse(r.h.begin(), r.h.end()); for (Half& h : r.h) h.rev = !h.rev; } } return T; }

struct Kind { const char* name; bool bad; };
static const Kind kinds[] = {
  {"flip", true},      // one face turned inside out (its flag), its rings as they were
  {"flipround", true}, // the same on a face of a sphere, a torus or a closed free form
  {"vertex", true},    // a vertex moved 50 tol
  {"edge", true},      // an edge moved 50 tol, its vertices left
  {"face", true},      // a face moved 50 tol along its normal, its edges left
  {"drop", true},      // a face left out
  {"sheet", true},     // a shell of no volume: a flat face and its back, on a plane face of the solid
  {"overlap", true},   // the solid once more as a second shell, moved by a third of its size: they cross
  {"inside", true},    // the solid once more, half as large, inside it, the same way round: material twice
  {"apart", false},    // the solid once more, far away: two solids, good
  {"void", false},     // the solid once more, small, turned inside out, in a cube that the Boolean finds all inside it: a void, good
  {"moved", false},    // turned and moved: good
  {"scaled", false},   // a thousand times larger: good
  {"overlap0", false}, // an "overlap" whose two shells the Boolean finds share no volume: two solids, good (made only through "overlap")
  {"inside0", false},  // the same of "inside", as of a torus in its own hole (made only through "inside")
};
constexpr int NK = sizeof kinds / sizeof kinds[0];

static Solid g_second;  // the shell that "overlap" or "inside" added
static bool mutate(const Solid& S, int k, Solid& M) {
  M = S; const double tol = tolOf(S), d = 50 * tol; const Box b = eboxOf(S); const P3 c = (b.lo + b.hi) * 0.5; const double z = b.size();
  switch (k) {
    case 0: { if (S.f.empty()) return false; Face& f = M.f[pick(M.f.size())]; f.flip = !f.flip; return true; }
    case 1: { std::vector<size_t> r; for (size_t i = 0; i < S.f.size(); ++i) { const Surf& s = S.f[i].s; if (s.kind == Surf::Sphere || s.kind == Surf::Torus || (s.kind == Surf::BSpline && (s.closedU || s.closedV))) r.push_back(i); } if (r.empty()) return false; Face& f = M.f[r[pick(r.size())]]; f.flip = !f.flip; return true; }
    case 2: { if (S.v.empty()) return false; Vertex& v = M.v[pick(M.v.size())]; v.p = v.p + dir() * (50 * std::max(tol, v.tol)); return true; }
    case 3: { if (S.e.empty()) return false; Edge& e = M.e[pick(M.e.size())]; shiftCurve(e.c, dir() * (50 * std::max(tol, e.tol))); return true; }
    case 4: { if (S.f.empty()) return false; const int f = (int)pick(M.f.size()); shiftSurf(M.f[(size_t)f].s, normalOf(S, f) * d); return true; }
    case 5: { if (S.f.size() < 2) return false; M.f.erase(M.f.begin() + (long long)pick(M.f.size())); return true; }
    case 6: { std::vector<size_t> pl; for (size_t i = 0; i < S.f.size(); ++i) if (S.f[i].s.kind == Surf::Plane && !S.f[i].rings.empty() && !S.f[i].rings[0].h.empty()) pl.push_back(i); if (pl.empty()) return false; const Face& F = S.f[pl[pick(pl.size())]];
      Solid T; std::map<int, int> vm, em; for (const Half& h : F.rings[0].h) { const Edge& e = S.e[(size_t)h.e]; for (int v : {e.v0, e.v1}) if (!vm.count(v)) { vm[v] = (int)T.v.size(); T.v.push_back(S.v[(size_t)v]); } if (!em.count(h.e)) { em[h.e] = (int)T.e.size(); Edge x = e; x.v0 = vm[e.v0]; x.v1 = vm[e.v1]; T.e.push_back(x); } }
      Face a; a.s = F.s; a.flip = F.flip; Ring r; for (const Half& h : F.rings[0].h) r.h.push_back({em[h.e], h.rev}); a.rings.push_back(r); Face back = a; back.flip = !a.flip; std::reverse(back.rings[0].h.begin(), back.rings[0].h.end()); for (Half& h : back.rings[0].h) h.rev = !h.rev; T.f.push_back(a); T.f.push_back(back); append(M, T); return true; }
    case 7: { g_second = moved(S, Frame{c * 0 + dir() * (z / 3), {1, 0, 0}, {0, 1, 0}, {0, 0, 1}}); append(M, g_second); return true; }
    case 8: { const double s = 0.5; Frame f; f.o = c * (1 - s); g_second = moved(S, f, s); append(M, g_second); return true; }
    case 10: {  // a small cube well inside the material (the Boolean says so: all of it is in the solid), and the solid, small, turned inside out within it
      const double h = 0.02 * z; for (size_t i = 0; i < S.f.size() && i < 12; ++i) { const Domain D = faceDomain(S, (int)i); UV q; P3 p; if (!D.inside(q, p)) continue; P3 n = S.f[i].s.normal(q.u, q.v); if (S.f[i].flip) n = n * -1.0; const P3 m = p - n * (0.06 * z);
        const Solid cube = makeBox(m - P3{h, h, h}, m + P3{h, h, h}); double in = -1; try { in = fastVolume(fastBoolean(S, cube, Op::Intersection)); } catch (const FastError&) { continue; } if (!(std::fabs(in - 8 * h * h * h) <= 1e-9 * 8 * h * h * h)) continue;
        const double sc = 1.6 * h / z; Frame f; f.o = m - c * sc; append(M, inverted(moved(S, f, sc))); return true; }
      return false; }
    case 9: { Frame f; f.o = P3{3 * z, 0, 0}; append(M, moved(S, f)); return true; }
    case 11: { Frame f; f.o = P3{rnd(-z, z), rnd(-z, z), rnd(-z, z)}; f.z = dir(); f.x = unit(cross(f.z, dir())); f.y = cross(f.z, f.x); M = moved(S, f); return true; }
    case 12: { M = moved(S, Frame(), 1000); return true; }
  }
  return false; }

// what the entrance does with a result after the Boolean, but the sums
static std::string after(const Solid& R) {
  std::string why; if (!fastCheck(R, &why)) return "check: " + why; why = fcheck::oneSolidFault(R); if (!why.empty()) return "one solid: " + why;
  const fvol::Memo memo; const double v = fastVolume(R); if (!(v > 0) || !std::isfinite(v)) return "volume";
  try { WriteReport rep; const std::string t = writeStepFast(R, {}, &rep); size_t nf = 0; double w = 0; const Middle m = middle({&R}); const double want = volumeFrom(R, m.c, m.size); const double metres = R.unitInMetres > 0 ? R.unitInMetres : 0.001; const fvol::Twins twins({&R}, fentry::inMillimetres(metres), m.size); const fentry::Like like(twins);  // (as the entrance: what is the same in every number is not measured twice)
    for (StepSolid& s : readStepFast(t)) { if (!s.ok) return "back: " + s.why; nf += s.s.f.size(); w += fentry::volumeIn(s.s, metres, m.c, m.size); }
    if (nf != rep.faces || !(std::fabs(w - want) <= 1e-5 * std::fabs(v))) return "back: another solid"; } catch (const FastError& e) { return std::string("back: ") + e.what(); }
  return {}; }

int main(int argc, char** argv) {
  g_r.seed(argc > 2 ? std::strtoull(argv[2], nullptr, 10) : 1); const int made = argc > 3 ? std::atoi(argv[3]) : 40; const char* show = std::getenv("FBM_SHOW");
  std::vector<std::pair<std::string, Solid>> good;
  if (argc > 1 && std::string(argv[1]) != "-") { std::vector<std::string> f; for (auto& e : std::filesystem::recursive_directory_iterator(argv[1])) if (e.path().extension() == ".step" || e.path().extension() == ".stp") f.push_back(e.path().string()); std::sort(f.begin(), f.end());
    for (const auto& p : f) { std::ifstream in(p); std::stringstream b; b << in.rdbuf(); std::vector<StepSolid> l; try { l = readStepFast(b.str()); } catch (const FastError&) { continue; } int k = 0; for (StepSolid& s : l) { ++k; if (!s.ok || s.s.f.empty() || !fastCheck(s.s)) continue; good.push_back({p.substr(p.find_last_of('/') + 1) + ":" + std::to_string(k), std::move(s.s)}); } } }
  { auto frame = [](const P3& o) { Frame f; const P3 z = unit(P3{rnd(-1, 1), rnd(-1, 1), rnd(0.2, 1)}), x = unit(cross(z, P3{0.3, 1, 0.1})); f.o = o; f.z = z; f.x = x; f.y = cross(z, x); return f; };
    auto shape = [&](int k) { const P3 o{rnd(-4, 4), rnd(-4, 4), rnd(-1, 1)}; return k == 0 ? makeSphere(frame(o), rnd(1, 3)) : k == 1 ? makeTorus(frame(o), rnd(2, 4), rnd(0.4, 1.2)) : k == 2 ? makeCylinder(frame(o), rnd(0.5, 2), rnd(4, 9)) : makeBox(o - P3{2, 2, 2}, o + P3{rnd(1, 3), rnd(1, 3), rnd(1, 3)}); };
    for (int i = 0; i < made; ++i) { Solid A = makeBox({-6, -6, -1}, {6, 6, 1}); if (i % 2) { Frame f; f.o = {-6, -6, -1}; std::array<double, 16> h; for (double& x : h) x = rnd(1.2, 3); A = makeBumpy(f, 12, 12, h); }
      for (int k = 0; k < 4; ++k) { try { A = fastBoolean(A, shape((int)pick(4)), k % 2 ? Op::Union : Op::Difference); } catch (const FastError&) {} } if (!A.f.empty() && fastCheck(A)) good.push_back({"made " + std::to_string(i), A}); } }
  std::printf("%zu good solids\n", good.size());
  int n[NK] = {}, seenC[NK] = {}, seenA[NK] = {}, quiet[NK] = {};  // quiet: missed by both, the volume within 1e-5
  std::map<std::string, int> why[NK];
  for (const auto& g : good) { const double v0 = fastVolume(g.second);
    for (int k0 = 0; k0 < NK; ++k0) for (int rep = 0; rep < (kinds[k0].bad ? 3 : 1); ++rep) { Solid M; if (!mutate(g.second, k0, M)) continue; int k = k0;
      // (the judge of "overlap" and "inside": the volume the Boolean finds the two shells share; none: two solids, good)
      if (k0 == 7 || k0 == 8) { double iv = 1; try { const Solid I = fastBoolean(g.second, g_second, Op::Intersection); iv = I.f.empty() ? 0 : fastVolume(I); } catch (const FastError&) {} if (iv <= 1e-6 * std::fabs(v0)) k = k0 == 7 ? NK - 2 : NK - 1; }
      ++n[k];
      std::string w; bool c = false; try { CheckOptions one; one.one = true; c = !fastCheck(M, &w, one); } catch (const std::exception& e) { c = true; w = std::string("thrown: ") + e.what(); }
      std::string a; try { a = after(M); } catch (const std::exception& e) { a = std::string("thrown: ") + e.what(); }
      if (c) ++seenC[k]; if (!a.empty()) ++seenA[k]; if (!a.empty()) ++why[k][a.substr(0, std::min<size_t>(a.size(), 48))];
      if (a.empty() && kinds[k].bad) { const double v = fastVolume(M); const bool q = std::fabs(v - (k >= 7 && k <= 10 ? v : v0)) <= 1e-5 * std::fabs(v0); if (q || (k >= 7 && k <= 10)) ++quiet[k]; if (show && !std::strcmp(show, kinds[k].name)) std::printf("  missed %s: %s (volume %.9g, was %.9g)\n", kinds[k].name, g.first.c_str(), v, v0); }
      if (!a.empty() && !kinds[k].bad && show && !std::strcmp(show, kinds[k].name)) std::printf("  refused %s: %s: %s\n", kinds[k].name, g.first.c_str(), a.c_str()); } }
  std::printf("%-10s %5s %6s %6s %6s %6s  %s\n", "kind", "good?", "n", "check", "after", "quiet", "(missed by after with the volume the same, or of a shell added)");
  for (int k = 0; k < NK; ++k) { std::printf("%-10s %5s %6d %6d %6d %6d\n", kinds[k].name, kinds[k].bad ? "bad" : "good", n[k], seenC[k], seenA[k], quiet[k]); if (std::getenv("FBM_WHY")) for (const auto& x : why[k]) std::printf("      %5d %s\n", x.second, x.first.c_str()); }
  return 0; }
