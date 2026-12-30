// tests_fast_offset_parts — offsets and hollowed solids of part-like solids: a milled plate with holes (through, blind with a drill point, countersunk, counterbored), bosses, ribs,
// slots, pockets, small shallow steps, roundings and chamfers of several sizes (include/ek/fast/fb_offset.hpp, fb_offset_parts.hpp).
//   FBP_N=n     parts (from seed 1; without FBP_N, FBP_OWN, FBP_ONLY, FBP_FROM: plates made here with two features, seeds 1-12, and parts 11 and 14 of tools/fb/fb_parts.hpp)   FBP_FROM=s: the first seed   FBP_SAY=1: every case, its time and why it is refused   FBP_OWN=1: the plates made here, not tools/fb/fb_parts.hpp
// The distances as tools/fb/fb_real_ops.cpp has them: offset d = 0.002 L (+1 or -1) U(0.5, 1.5), and d / 2 (both have to be solved); hollowed t = 0.004 L U(0.5, 1.5), and t / 2, without
// any face or without one of the three largest flat faces. Where both ways solve, the solids are the same (volume, faces once those that go on in one another are one, places inside); what only this way solves is held against
// referees of its own: how the volume grows against the area (4 b - a = A d within 5%), places at the distance, the checks, and the solid read back from its file.
// Random numbers: the raw values of std::mt19937, one draw in a statement (no distribution: they differ between the libraries).
#include "fast/fb_entry.hpp"
#include "fast/fb_gap.hpp"
#include "fast/fb_chamfer.hpp"
#include "fast/fb_hole.hpp"
#include "fast/fb_mesh.hpp"
#include "fast/fb_offset.hpp"
#include "fast/fb_offset_parts.hpp"
#include "../tools/fb/fb_parts.hpp"
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <new>
#include <random>
using namespace fb;

static int g_n = 0, g_bad = 0;
static bool ok(bool c, const std::string& w) { ++g_n; if (!c && ++g_bad < 60) std::printf("FAILED %s\n", w.c_str()); return c; }
static std::mt19937 rnd(1);
static double R(double a, double b) { const double k = rnd() / 4294967296.0; return a + (b - a) * k; }
static int I(int n) { const unsigned k = rnd(); return (int)(k % (unsigned)n); }
static double secs(std::chrono::steady_clock::time_point t) { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t).count(); }

static int faceAt(const Solid& S, const P3& p, const P3& n) { int k = -1; double b = 1e300; for (size_t f = 0; f < S.f.size(); ++f) { const Surf& s = S.f[f].s; const UV q = s.nearest(p); const double d = dist(s.eval(q.u, q.v), p) - 1e-3 * dot(s.normal(q.u, q.v) * (S.f[f].flip ? -1 : 1), n); if (d < b) { b = d; k = (int)f; } } return k; }

// a part: a plate W x D x H, its corners rounded, and features on its top
struct Part { Solid s; std::string name; double size = 0; };
static int g_maxf = 0;  // FBP_MAXF: at most so many features
static unsigned g_kinds = ~0u;  // FBP_KINDS: which features (bits 0-8), and the finish: 9 rounded corners, 10 top, 11 chamfered rims, 12 rounded feet
static Part part(unsigned seed) {
  rnd.seed(seed); Part P; const double W = R(60, 120), D = R(40, 80), H = R(8, 20); Solid S = makeBox({0, 0, 0}, {W, D, H}); std::string name = "plate";
  auto tryIt = [&](const std::string& what, const std::function<Solid()>& f) { const int bit = what == "rounded corners" ? 9 : what == "rounded top" || what == "chamfered top" ? 10 : what == "chamfered rims" ? 11 : what == "rounded feet" ? 12 : what == "hole" ? 0 : what == "blind hole" ? 1 : what == "countersunk hole" ? 2 : what == "counterbored hole" ? 3 : what == "boss" ? 4 : what == "rib" ? 5 : what == "slot" ? 6 : what == "small steps" ? 7 : 8; if (!(g_kinds >> bit & 1u)) return; try { Solid T = f(); std::string why; if (fastCheck(T, &why) && asSolids(T).size() == 1) { S = T; name += " " + what; } } catch (const FastError&) {} };
  auto edges = [&](const std::function<bool(const EdgeInfo&)>& which) { std::vector<int> l; const std::vector<EdgeInfo> E = filletEdges(S); for (size_t e = 0; e < E.size(); ++e) if (which(E[e])) l.push_back((int)e); return l; };
  { const double r = R(2, 8); tryIt("rounded corners", [&] { std::vector<FilletPick> p; for (int e : edges([&](const EdgeInfo& x) { return x.kind == 1 && std::fabs(x.a.z - x.b.z) > 0.9 * H; })) p.push_back({e, r}); return fastFillet(S, p); }); }
  const int top = I(3); { const double r = R(0.5, 1.5); if (top == 1) tryIt("rounded top", [&] { std::vector<FilletPick> p; for (int e : edges([&](const EdgeInfo& x) { return x.kind == 1 && x.m.z > H - 1e-6 && x.a.z > H - 1e-6; })) p.push_back({e, r}); return fastFillet(S, p); });
    if (top == 2) tryIt("chamfered top", [&] { std::vector<ChamferPick> p; for (int e : edges([&](const EdgeInfo& x) { return x.kind == 1 && x.m.z > H - 1e-6 && x.a.z > H - 1e-6; })) p.push_back({e, r}); return fastChamfer(S, p); }); }
  int n = 5 + I(8); if (g_maxf > 0) n = std::min(n, g_maxf); auto spot = [&](double m) { const double x = R(m + 3, W - m - 3), y = R(m + 3, D - m - 3); return P3{x, y, H}; };
  for (int i = 0; i < n; ++i) { const int k = I(9); const int t = faceAt(S, {W / 2, D / 2, H}, {0, 0, 1});
    if (k == 0) { const double r = R(1.5, 5); const P3 p = spot(r); tryIt("hole", [&] { return cutHoles(S, {roundTool(S, t, p, r)})[0]; }); }
    if (k == 1) { const double r = R(1.5, 4), d = R(0.3, 0.7) * H; const P3 p = spot(r); HoleWant w; w.depth = d; w.tip = 118 * PI / 180; tryIt("blind hole", [&] { return cutHoles(S, {roundTool(S, t, p, r, w)})[0]; }); }
    if (k == 2) { const double r = R(1.5, 3.5), c = R(0.8, 2); const P3 p = spot(r + c); tryIt("countersunk hole", [&] { const Solid cone = makeCone(frameZ({p.x, p.y, H - c}, {0, 0, 1}), r, r + c + 1, c + 1); return cutHoles(S, {fastBoolean(roundTool(S, t, p, r), cone, Op::Union)})[0]; }); }
    if (k == 3) { const double r = R(1.5, 3.5), b = R(1.5, 2) * r, e = R(1.5, 4); const P3 p = spot(b); tryIt("counterbored hole", [&] { HoleWant w; w.depth = e; return cutHoles(S, {roundTool(S, t, p, b, w), roundTool(S, t, p, r)})[0]; }); }
    if (k == 4) { const double r = R(3, 6), h = R(3, 8); const P3 p = spot(r); tryIt("boss", [&] { return fastBoolean(S, makeCylinder(frameZ({p.x, p.y, H - 1}, {0, 0, 1}), r, h + 1), Op::Union); }); }
    if (k == 5) { const double w = R(1.5, 3), l = R(15, 30), h = R(4, 8); const P3 p = spot(l / 2); const bool along = I(2); tryIt("rib", [&] { return fastBoolean(S, along ? makeBox({p.x - l / 2, p.y - w / 2, H - 1}, {p.x + l / 2, p.y + w / 2, H + h}) : makeBox({p.x - w / 2, p.y - l / 2, H - 1}, {p.x + w / 2, p.y + l / 2, H + h}), Op::Union); }); }
    if (k == 6) { const double w = R(3, 8), l = R(10, 25), d = R(1, 4); const P3 p = spot(l / 2 + w); tryIt("slot", [&] { return fastBoolean(S, makePrism(frameZ({p.x - l / 2, p.y - w / 2, H - d}, {0, 0, 1}), {{0, 0}, {l, 0}, {l, w}, {0, w}}, {0, 1, 0, 1}, 0, d + 1), Op::Difference); }); }
    if (k == 7) { const int m = 2 + I(3); const P3 p = spot(8); tryIt("small steps", [&] { Solid T = S; for (int j = 0; j < m; ++j) { const double a = R(1, 3), b = R(0.5, 1.5), d = R(0.2, 0.6); const P3 q{p.x + 3.5 * j - 5, p.y, H}; T = fastBoolean(T, makeBox({q.x, q.y, H - d}, {q.x + a, q.y + b, H + 1}), Op::Difference); } return T; }); }
    if (k == 8) { const double a = R(10, 25), b = R(8, 18), d = R(2, 6), c = R(1, 3); const P3 p = spot(a / 2); const double q = std::tan(PI / 8); tryIt("pocket", [&] { return fastBoolean(S, makePrism(frameZ({p.x - a / 2, p.y - b / 2, H - d}, {0, 0, 1}), {{c, 0}, {a - c, 0}, {a, c}, {a, b - c}, {a - c, b}, {c, b}, {0, b - c}, {0, c}}, {0, q, 0, q, 0, q, 0, q}, 0, d + 1), Op::Difference); }); } }
  { const double r = R(0.3, 0.8); if (I(2)) tryIt("chamfered rims", [&] { std::vector<ChamferPick> p; for (int e : edges([&](const EdgeInfo& x) { return x.kind == 1 && std::fabs(x.m.z - H) < 1e-6 && std::fabs(x.a.z - H) < 1e-6 && dist(x.a, x.b) < 1e-6 && x.m.x > 2 && x.m.x < W - 2 && x.m.y > 2 && x.m.y < D - 2; })) p.push_back({e, r}); return fastChamfer(S, p); }); }
  { const double r = R(0.4, 1.2); if (I(2)) tryIt("rounded feet", [&] { std::vector<FilletPick> p; for (int e : edges([&](const EdgeInfo& x) { return x.kind == -1 && std::fabs(x.m.z - H) < 1e-6; })) p.push_back({e, r}); return fastFillet(S, p); }); }
  P.s = S; P.name = name; P.size = boxOf(S).size(); return P; }

struct Tally { int asked = 0, solved = 0; double most = 0, all = 0; std::map<std::string, int> why; };
static void count(Tally& t, double s, const std::string* why) { ++t.asked; t.all += s; t.most = std::max(t.most, s); if (why) ++t.why[*why]; else ++t.solved; }
static void show(const char* w, const Tally& t) { std::printf("  %s: %d of %d solved, longest %.2f s, all %.1f s;", w, t.solved, t.asked, t.most, t.all); std::vector<std::pair<int, std::string>> l; for (const auto& k : t.why) l.push_back({-k.second, k.first}); std::sort(l.begin(), l.end()); for (const auto& k : l) std::printf(" [%s] %d", k.second.c_str(), -k.first); std::puts(""); }
static Solid back(const Solid& S) { Solid T = S; T.unitInMetres = 0.001; T.unit = "millimetre"; const std::vector<Solid> r = solidsOfStepFast(writeStepFast(T)); if (r.size() != 1) throw FastError("back", std::to_string(r.size()) + " solids are read back"); return r[0]; }

// what only one way solved: referees that are not the engine
// the distance of the new faces from the old skin: no place nearer than |d| (less 1e-4 |d| or 1e-5 of the size) (a face can lie all in a corner made sharp, farther than |d|: fb_offset.hpp makes such faces too, so that is not asked); faces that stay on the old skin (of a hollowed solid) are left
static int nearerOf(const Solid& S, double d, const Solid& A);
static void apart(const std::string& w, const Solid& S, double d, const Solid& A) { (void)nearerOf;
  const NearestPlace near(S); const double D = std::fabs(d), L = fmeet::boxOfAll(S).size(), lim = std::max(1e-4 * D, 1e-5 * L); int nearer = 0, seen = 0;  // (lim: as fb_offset.hpp asks of its own, 1e-5 of the size)
  for (int f = 0; f < (int)A.f.size(); ++f) { double lo = 1e300; std::vector<double> g; const int k = std::getenv("FBP_DENSE") ? std::atoi(std::getenv("FBP_DENSE")) : 3; for (const Spot& z : gridOn(A, f, k, k)) if (z.on) g.push_back(near(z.f.o).d); for (double x : g) lo = std::min(lo, x); if (g.empty() || lo <= 1e-6 * L) continue; ++seen;
    for (double x : g) if (x < D - lim) ++nearer;
    if (std::getenv("FBP_APART")) for (const Spot& z : gridOn(A, f, k, k)) if (z.on) { const Place pl = near(z.f.o); if (pl.d < D - lim) std::printf("  nearer: face %d kind %d at (%.4f %.4f %.4f) %.6f of %.6f, to face %d edge %d (%.4f %.4f %.4f)\n", f, (int)A.f[(size_t)f].s.kind, z.f.o.x, z.f.o.y, z.f.o.z, pl.d, D, pl.face, pl.edge, pl.p.x, pl.p.y, pl.p.z); } }
  ok(nearer == 0 && seen > 0, w + ": " + std::to_string(nearer) + " places on " + std::to_string(seen) + " new faces are nearer than the distance"); }
static int nearerOf(const Solid& S, double d, const Solid& A) { const NearestPlace near(S); const double D = std::fabs(d), L = fmeet::boxOfAll(S).size(), lim = std::max(1e-4 * D, 1e-5 * L); int n = 0; for (int f = 0; f < (int)A.f.size(); ++f) for (const Spot& z : gridOn(A, f, 3, 3)) if (z.on) { const double x = near(z.f.o).d; if (x > 1e-6 * L && x < D - lim) ++n; } return n; }
static void referee(const std::string& w, const Solid& S, double d, const Solid& A, const Solid& B, double area) {
  std::string why; ok(fastCheck(A, &why), w + ": " + why); CheckOptions one; one.one = true; ok(fastCheck(A, &why, one), w + ", as one solid: " + why);
  const double V = fastVolume(S), a = fastVolume(A) - V, b = fastVolume(B) - V; ok(std::fabs(4 * b - a - area * d) <= 0.05 * std::fabs(area * d), w + ": grows by " + std::to_string(4 * b - a) + " for " + std::to_string(area * d));
  { const SolidMesh M = meshSolid(A); double m = 0; try { m = checkMesh(M).volume; } catch (const FastError&) {} ok(std::fabs(m - fastVolume(A)) <= 1e-3 * std::fabs(fastVolume(A)), w + ": its triangles hold " + std::to_string(m)); }
  ok(foff::whole(S, std::vector<double>(S.f.size(), d), A), w + ": a part of the new skin is missing");
  apart(w, S, d, A); apart(w + " / 2", S, 0.5 * d, B);
  // places of the old faces moved by 0.98 d lie inside (outwards) or are not nearer to the new border than that (inwards); places moved by 1.02 d where no other face is near lie outside
  FastInside in(A); int bad = 0, seen = 0; for (int f = 0; f < (int)S.f.size(); ++f) for (const Spot& z : gridOn(S, f, 3, 3)) if (z.on) { ++seen; const P3 x = z.f.o + z.f.z * (0.98 * d); if (d > 0 ? !in(x) : in(z.f.o + z.f.z * (0.02 * d))) ++bad; } ok(bad == 0, w + ": " + std::to_string(bad) + " of " + std::to_string(seen) + " places of the old faces are on the wrong side");
  try { const double v = fastVolume(back(A)); ok(std::fabs(v - fastVolume(A)) <= 1e-6 * fastVolume(A), w + ": from its file " + std::to_string(v)); } catch (const FastError& e) { ok(false, w + ", its file: " + e.what()); } }

// a box with edges of its top rounded, opened at the top: the top goes on smoothly in the roundings. By parts it is refused or as shellSolid has it (while the top was pushed by pushFace, which takes such
// roundings along since 2026-12-26, the walls under them came out too thin: 127.76 for 136.01)
static void openBesideRounding() {
  const Solid b = makeBox(P3{0, 0, 0}, P3{10, 8, 6}); const P3 mid[] = {{5, 0, 6}, {5, 8, 6}, {0, 4, 6}}; for (int n = 1; n <= 3; ++n) { std::vector<FilletPick> p; for (int k = 0; k < n; ++k) for (size_t e = 0; e < b.e.size(); ++e) if (dist(ftidy::along(b.e[e], 0.5), mid[k]) < 1e-6) p.push_back({(int)e, n == 3 ? 1.0 : 2.0}); const Solid S = fastFillet(b, p); const int f = faceAt(S, {5, 4, 6}, {0, 0, 1});
    for (double t : {0.5, 0.9}) { const std::string w = "a box with " + std::to_string(n) + " rounded edges round the open face, walls " + std::to_string(t); double v = 0; try { v = fastVolume(shellSolid(S, t, {f})); ok(true, w); } catch (const FastError& e) { ok(false, w + ": shellSolid: " + e.what()); continue; }
      try { const double q = fastVolume(shellByParts(S, t, {f})); ok(std::fabs(q - v) < 1e-6 * v, w + ": by parts " + std::to_string(q) + ", shellSolid " + std::to_string(v)); } catch (const FastError& e) { ok(!e.kind.empty(), w); } } } }

// What lies in memory nobody has written to does not tell the answer. A smooth edge moved by its normals is cut into 96 equal lengths, and the last of them may lie a hair past the end by rounding: until 2026-12-26
// the place behind the lengths was read then. Fresh memory is filled here (operator new below), once with 0 and once with 127 (doubles of 1e306): the same solid, or the same refusal, to the last letter of the file.
// Half a cylinder with a slanted top whose bent edge is rounded; at h = 8, d = -0.2 two of its edges come past the end (Windows, x64), and the version before gives two files. Where rounding goes
// another way this may see nothing. (The threaded wasm build has an operator new of its own: there nothing is filled.)
static int g_fill = -1;  // below 0: memory as it comes
#ifndef __EMSCRIPTEN__
void* operator new(std::size_t n) { void* p = std::malloc(n ? n : 1); if (!p) throw std::bad_alloc(); if (g_fill >= 0) std::memset(p, g_fill, n); return p; }
void* operator new(std::size_t n, const std::nothrow_t&) noexcept { void* p = std::malloc(n ? n : 1); if (p && g_fill >= 0) std::memset(p, g_fill, n); return p; }  // (std::stable_sort asks this one)
void operator delete(void* p) noexcept { std::free(p); }
void operator delete(void* p, std::size_t) noexcept { std::free(p); }
#endif
// how many faces, those that go on in one another on one surface taken for one: the one way may leave a seam in a rounding where the other does not (part 4)
static size_t walls(Solid S) { mergeFaces(S, S.tol); return S.f.size(); }
static void pastTheEnd() {
  for (double h : {8.0, 8.25, 8.5}) { const Solid c = fastBoolean(makeCylinder(frameZ({0, 0, 0}, {0, 0, 1}), 5, 20), makePrism(frameZ({0, 0, h}, unit(P3{0.3, 0.2, 1})), {{-20, -20}, {20, -20}, {20, 20}, {-20, 20}}, {}, 0, 40), Op::Difference), w = fastBoolean(c, makeBox({-9, 0, -1}, {9, 9, 30}), Op::Difference);
    std::vector<FilletPick> P; for (size_t e = 0; e < w.e.size(); ++e) if (w.e[e].c.kind != Curve::Line && w.e[e].c.kind != Curve::Circle) P.push_back({(int)e, 0.8}); const Solid S = fastFillet(w, P);
    for (double d : {-0.15, -0.2}) { auto ask = [&](int fill) { std::string r; g_fill = fill; try { Solid T = offsetByParts(S, d); g_fill = -1; T.unit = "millimetre"; T.unitInMetres = 0.001; r = writeStepFast(T); } catch (const FastError& e) { r = "refused, " + e.kind + ": " + e.what(); } g_fill = -1; return r; };
      const std::string a = ask(0), b = ask(127), m = "half a slanted cylinder, h " + std::to_string(h) + ", offset " + std::to_string(d); ok(a.compare(0, 7, "refused") != 0, m + ": " + a.substr(0, 200)); ok(a == b, m + ": another answer when other things lie in fresh memory"); } } }

int main() {
  openBesideRounding(); pastTheEnd();
  const int N = std::getenv("FBP_N") ? std::atoi(std::getenv("FBP_N")) : 3; const unsigned from = std::getenv("FBP_FROM") ? (unsigned)std::atoi(std::getenv("FBP_FROM")) : 1u; const bool say = std::getenv("FBP_SAY") != nullptr, own = std::getenv("FBP_OWN") != nullptr; if (std::getenv("FBP_KINDS")) g_kinds = (unsigned)std::strtoul(std::getenv("FBP_KINDS"), nullptr, 0);
  if (std::getenv("FBP_MAXF")) g_maxf = std::atoi(std::getenv("FBP_MAXF"));
  // the cases: as asked; without anything asked, the plates made here with two features (seeds 1-12) and two parts of tools/fb/fb_parts.hpp that this way solves (11, 14)
  struct Case { bool own; unsigned seed; int maxf; }; std::vector<Case> cases; if (std::getenv("FBP_N") || std::getenv("FBP_OWN") || std::getenv("FBP_ONLY") || std::getenv("FBP_FROM")) { for (int i = 0; i < N; ++i) cases.push_back({own, from + (unsigned)i, g_maxf}); } else { for (unsigned i = 1; i <= 12; ++i) cases.push_back({true, i, 2}); cases.push_back({false, 11, 0}); cases.push_back({false, 14, 0}); }
  Tally off[2], parts[2], both[2], shell[2], shellP[2], shellE[2]; int only = 0, onlyBase = 0, onlyShell = 0;
  for (const Case& c : cases) { const unsigned seed = c.seed; g_maxf = c.maxf; if (std::getenv("FBP_ONLY") && (unsigned)std::atoi(std::getenv("FBP_ONLY")) != seed) continue; const auto t0 = std::chrono::steady_clock::now(); Solid S; std::string name; if (c.own) { const Part P = part(seed * 1000u); S = P.s; name = P.name; } else { const fparts::Part P = fparts::makePart(seed); S = P.s; name = P.base + ", " + std::to_string(P.steps.size()) + " steps"; } const double made = secs(t0);
    const double L = fmeet::boxOfAll(S).size(), area = fastArea(S); if (say) std::printf("part %u: %zu faces, %s (%.1f s)\n", seed, S.f.size(), name.c_str(), made);
    if (std::getenv("FBP_DUMP")) { for (size_t f = 0; f < S.f.size(); ++f) { const Box b = faceBox(S, (int)f); std::printf("  face %zu kind %d area %.3f box (%.2f %.2f %.2f)-(%.2f %.2f %.2f)\n", f, (int)S.f[f].s.kind, fastArea(faceSheet(S, (int)f)), b.lo.x, b.lo.y, b.lo.z, b.hi.x, b.hi.y, b.hi.z); } }
    rnd.seed(seed * 7919u + 17u); const int sign = (rnd() % 2u) ? 1 : -1; const double d = 0.002 * L * sign * R(0.5, 1.5), t = 0.004 * L * R(0.5, 1.5); const bool openOne = (rnd() % 2u) != 0; const unsigned pick = rnd() % 3u; const int k = d > 0 ? 0 : 1;
    // the offset, by d and by d / 2, both ways
    Solid A1, A2, B1, B2; std::string wa, wb; bool ga = false, gb = false; double sa, sb; fpart::Report rp;
    { const auto t1 = std::chrono::steady_clock::now(); try { A1 = offsetSolid(S, d); A2 = offsetSolid(S, 0.5 * d); ga = true; } catch (const FastError& e) { wa = e.what(); } sa = secs(t1); count(off[k], sa, ga ? nullptr : &wa); }
    { const auto t1 = std::chrono::steady_clock::now(); try { B1 = offsetByParts(S, d, {}, &rp); B2 = offsetByParts(S, 0.5 * d); gb = true; } catch (const FastError& e) { wb = e.what(); } sb = secs(t1); count(parts[k], sb, gb ? nullptr : &wb); }
    { const std::string* w = ga || gb ? nullptr : &wa; count(both[k], ga ? sa : sa + sb, w); }
    if (say) std::printf("  offset %.4f: %s (%.2f s); by parts: %s (%.2f s: %d sheets, %d pieces, %d kept)\n", d, ga ? "solved" : wa.c_str(), sa, gb ? "solved" : wb.c_str(), sb, rp.sheets, rp.pieces, rp.kept);
    const std::string w = "part " + std::to_string(seed) + ", offset " + std::to_string(d);
    if (ga && gb) for (int h = 0; h < 2; ++h) { const Solid &X = h ? A2 : A1, &Y = h ? B2 : B1; const std::string v = w + (h ? " / 2" : ""); const double a = fastVolume(X), b = fastVolume(Y); ok(std::fabs(a - b) <= 1e-7 * a, v + ": volumes " + std::to_string(a) + " and " + std::to_string(b)); const size_t nx = walls(X), ny = walls(Y); ok(nx == ny, v + ": faces " + std::to_string(nx) + " and " + std::to_string(ny)); FastInside ia(X), ib(Y); const Box bb = boxOf(X); int differ = 0; for (int q = 0; q < 300; ++q) { const P3 x{R(bb.lo.x, bb.hi.x), R(bb.lo.y, bb.hi.y), R(bb.lo.z, bb.hi.z)}; differ += ia(x) != ib(x); } ok(differ == 0, v + ": " + std::to_string(differ) + " places are inside the one and not the other"); }
    if (ga) { apart(w + " (fb_offset.hpp)", S, d, A1); static bool told = false; if (!told) { told = true; ok(nearerOf(S, 1.1 * d, A1) > 0, w + ": the referee of the distance does not see a solid moved by less than asked"); } }
    if (gb && !ga) { ++only; referee(w, S, d, B1, B2, area); } if (ga && !gb) ++onlyBase;
    // hollowed: by t and t / 2, without nothing or one of the three largest flat faces
    std::vector<int> open; if (openOne) { std::vector<std::pair<double, int>> l; for (int f = 0; f < (int)S.f.size(); ++f) if (S.f[(size_t)f].s.kind == Surf::Plane) l.push_back({fastArea(faceSheet(S, f)), f}); if (!l.empty()) { std::sort(l.rbegin(), l.rend()); open.push_back(l[std::min<size_t>(pick, l.size() - 1)].second); } }
    { const int o = open.empty() ? 0 : 1; Solid X1, X2, Y1, Y2; std::string w1, w2; bool g1 = false, g2 = false; const auto t1 = std::chrono::steady_clock::now(); try { X1 = shellSolid(S, t, open); X2 = shellSolid(S, 0.5 * t, open); g1 = true; } catch (const FastError& e) { w1 = e.what(); } const double s1 = secs(t1); count(shell[o], s1, g1 ? nullptr : &w1);
      const auto t2 = std::chrono::steady_clock::now(); try { Y1 = shellByParts(S, t, open); Y2 = shellByParts(S, 0.5 * t, open); g2 = true; } catch (const FastError& e) { w2 = e.what(); } const double s2 = secs(t2); count(shellP[o], s2, g2 ? nullptr : &w2); count(shellE[o], g1 ? s1 : s1 + s2, g1 || g2 ? nullptr : &w1);
      if (say) std::printf("  shell %.4f%s: %s (%.2f s); by parts: %s (%.2f s)\n", t, o ? " open" : "", g1 ? "solved" : w1.c_str(), s1, g2 ? "solved" : w2.c_str(), s2);
      const std::string ws = "part " + std::to_string(seed) + ", shell " + std::to_string(t) + (o ? " open" : "");
      if (g1 && g2) for (int h = 0; h < 2; ++h) { const Solid &X = h ? X2 : X1, &Y = h ? Y2 : Y1; const std::string v = ws + (h ? " / 2" : ""); const double a = fastVolume(X), b = fastVolume(Y); ok(std::fabs(a - b) <= 1e-7 * a, v + ": volumes " + std::to_string(a) + " and " + std::to_string(b)); FastInside ia(X), ib(Y); const Box bb = boxOf(X); int differ = 0; for (int q = 0; q < 300; ++q) { const P3 x{R(bb.lo.x, bb.hi.x), R(bb.lo.y, bb.hi.y), R(bb.lo.z, bb.hi.z)}; differ += ia(x) != ib(x); } ok(differ == 0, v + ": " + std::to_string(differ) + " places are inside the one and not the other"); }
      if (g2 && !g1) { ++onlyShell; std::string why; ok(fastCheck(Y1, &why), ws + ": " + why); const double V = fastVolume(S), a = fastVolume(Y1), b = fastVolume(Y2); double gone = 0; for (int f : open) gone += fastArea(faceSheet(S, f)); ok(fastVolume(Y1) < V && std::fabs(4 * b - a - (area - gone) * t) <= 0.05 * (area - gone) * t, ws + ": the walls hold " + std::to_string(4 * b - a) + " for " + std::to_string((area - gone) * t)); apart(ws, S, -t, Y1); apart(ws + " / 2", S, -0.5 * t, Y2); { FastInside in(Y1), was(S); int bad = 0, seen = 0; for (int f = 0; f < (int)S.f.size(); ++f) { if (std::find(open.begin(), open.end(), f) != open.end()) continue; for (const Spot& z : gridOn(S, f, 3, 3)) if (z.on) { const P3 x = z.f.o - z.f.z * (0.5 * t); bool w = false, y = false; try { w = was(x); } catch (const FastError&) {} if (!w) continue; ++seen; try { y = in(x); } catch (const FastError&) {} if (!y) ++bad; } } ok(bad == 0, ws + ": " + std::to_string(bad) + " of " + std::to_string(seen) + " places half a wall in are not in the walls"); } try { const double v = fastVolume(back(Y1)); ok(std::fabs(v - fastVolume(Y1)) <= 1e-6 * fastVolume(Y1), ws + ": from its file " + std::to_string(v)); } catch (const FastError& e) { ok(false, ws + ", its file: " + e.what()); } } } }
  const char* dir[2] = {"outwards", "inwards"}; for (int k = 0; k < 2; ++k) { std::printf(" %s\n", dir[k]); show("offset (fb_offset.hpp)", off[k]); show("offset (by parts)", parts[k]); show("offset (either)", both[k]); }
  const char* how[2] = {"closed", "one face open"}; for (int k = 0; k < 2; ++k) { std::printf(" shell, %s\n", how[k]); show("shell (fb_offset.hpp)", shell[k]); show("shell (by parts)", shellP[k]); show("shell (either)", shellE[k]); } std::printf("  offsets solved by parts only: %d, by fb_offset.hpp only: %d; shells by parts only: %d\n", only, onlyBase, onlyShell);
  // a moved smooth edge whose points came twice in a row (part 6 of tools/fb/fb_parts.hpp, offset d as above: 0.2375): refused for that once, not now (solved or refused for the shape)
  if (cases.size() == 14) { const Solid S = fparts::makePart(6).s; rnd.seed(6u * 7919u + 17u); const int sign = (rnd() % 2u) ? 1 : -1; const double d = 0.002 * fmeet::boxOfAll(S).size() * sign * R(0.5, 1.5); std::string why; try { offsetByParts(S, d); } catch (const FastError& e) { why = e.what(); } ok(why.find("twice in a row") == std::string::npos, "part 6, offset 0.2375: " + why); }
  // what it may take is told by the number of faces, not by the clock: a part of 102 faces is refused before anything is cut, moved and hollowed, closed and with a face left out
  if (cases.size() == 14) { const Solid S = fparts::makePart(1).s; const double d = 0.002 * fmeet::boxOfAll(S).size(); int flat = 0; while (S.f[(size_t)flat].s.kind != Surf::Plane) ++flat; ok(S.f.size() > 100, "part 1 has " + std::to_string(S.f.size()) + " faces");
    for (int k = 0; k < 4; ++k) { std::string kind = "solved", why; try { k < 2 ? offsetByParts(S, k ? -d : d) : k == 2 ? shellByParts(S, d) : shellByParts(S, d, {flat}); } catch (const FastError& e) { kind = e.kind; why = e.what(); } ok(kind == "slow" && why.find("too many faces") != std::string::npos, "part 1, " + std::to_string(k) + ": " + kind + ", " + why); } }
  std::printf("tests_fast_offset_parts: %d checks, %d failed\n", g_n, g_bad); return g_bad ? 1 : 0; }
