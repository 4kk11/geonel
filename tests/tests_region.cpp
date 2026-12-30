// tests_fast_region — the rooms that sheets enclose (include/ek/fast/fb_region.hpp).
//   FBR_N=n   random ones (default 60)   FBR_SEED=s   FBR_I=i   only that one
// The referees: volumes by formula; a solid cut by the same sheets one after the other (fastSplit, which goes another way: solids stay solids) must give the same
// rooms; points thrown in lie in one room at most, and in the room that the sides of the planes tell.
#include "fast/fb_extrude.hpp"
#include "fast/fb_region.hpp"
#include "fast/fb_step_open.hpp"
#include <cstdio>
#include <cstdlib>
#include <random>
using namespace fb;
static int g_n = 0, g_bad = 0;
static void ok(bool c, const std::string& w) { ++g_n; if (!c && ++g_bad < 60) std::printf("FAILED %s\n", w.c_str()); }
static std::string num(double v) { char b[40]; std::snprintf(b, sizeof b, "%.12g", v); return b; }
static void near(const std::string& w, double a, double b, double e) { ok(std::fabs(a - b) <= e * std::max(std::fabs(a), std::fabs(b)), w + ": " + num(a) + ", expected " + num(b)); }
template <class F> static void refused(const std::string& w, const std::string& kind, F f) { try { f(); ok(false, w + ": not refused"); } catch (const FastError& e) { ok(e.kind == kind, w + ": refused as " + e.kind + " (" + e.what() + ")"); } }
static std::mt19937 g; static unsigned g_seed = 1; static int g_only = -1;
static double U(double a, double b) { return a + (b - a) * (g() / 4294967296.0); }
static P3 any(double r) { const double x = U(-r, r), y = U(-r, r), z = U(-r, r); return {x, y, z}; }
static Solid plane(const P3& o, const P3& n, double r) { Frame f = frameZ(o, n); f.o = f.at(-r, -r, 0); return planeSheet(f, 2 * r, 2 * r); }

static void rooms(const std::string& w, const std::vector<Solid>& in, std::vector<double> want, double e = 1e-9, RegionReport* rep = nullptr) {
  try { RegionReport R; const auto r = regionsOf(in, {}, &R); if (rep) *rep = R; std::vector<double> v; for (const Solid& s : r) { std::string why; ok(fastCheck(s, &why), w + ": sound: " + why); v.push_back(fastVolume(s)); } std::sort(v.begin(), v.end()); std::sort(want.begin(), want.end()); ok(v.size() == want.size(), w + ": rooms: " + std::to_string(v.size()) + " for " + std::to_string(want.size())); if (v.size() == want.size()) for (size_t i = 0; i < v.size(); ++i) near(w + ": room " + std::to_string(i), v[i], want[i], e);
    double all = 0, back = 0; for (double x : v) all += x; for (const StepSolid& s : readStepFast(writeStepFast(r))) { ok(s.ok, w + ": through a file: " + s.why); back += s.volume; } near(w + ": through a file", back, all, 1e-7); }
  catch (const std::exception& x) { ok(false, w + ": " + x.what()); } }

// what the rooms found first: the nearest place of a curve of points whose range ends a hair past a point, or begins a hair before one
static void feet() {
const Solid wave = extrudeCurves({splinePath({{-9, 0, -9}, {-3, 1.5, -9}, {3, -1.7, -9}, {9, 0, -9}})}, linePath({{0, 0, 0}, {0, 0, 18}}))[0], s = cutSheet(wave, {plane({0.3, 0.1, 0.2}, {0.3, 1, 0.4}, 30), plane({1, 0, 0}, {1, 0.2, 0.7}, 30), makeSphere(frameZ({1, 0, 1}, {0, 0, 1}), 4)}).s; int n = 0; for (const Edge& e : s.e) { if (e.c.kind != Curve::Chain || e.c.pts.size() < 5) continue; std::vector<double> hairs{0.0, -4.6e-14, 1e-12, 1e-10}; for (int i = 1; i < 60; ++i) hairs.push_back(1.7e-15 * i); for (double hair : hairs) for (int k = 1; k + 3 < (int)e.c.pts.size() && k < 6; ++k) { const double t0 = k - hair, t1 = k + 2 + hair; for (double x : {0.02, 0.13, 0.5, 0.87, 0.98}) { const double t = t0 + x * (t1 - t0); double d; const double u = closestOnCurve(e.c, t0, t1, e.c.eval(t), &d); ++n; ok(d < 1e-6 && std::fabs(u - t) < 1e-4, "the foot at " + num(t) + " of " + num(t0) + " .. " + num(t1) + ": " + num(u) + ", off " + num(d)); } } } ok(n > 100, "feet on curves of points: " + std::to_string(n)); }

static void known() {
  const Frame F; auto six = [](const P3& lo, const P3& hi, double r) { return std::vector<Solid>{plane(lo, {1, 0, 0}, r), plane(hi, {1, 0, 0}, r), plane(lo, {0, 1, 0}, r), plane(hi, {0, 1, 0}, r), plane(lo, {0, 0, 1}, r), plane(hi, {0, 0, 1}, r)}; };
  rooms("six planes that stick out", six({0, 0, 0}, {2, 3, 4}, 9), {24}); { auto l = six({0, 0, 0}, {2, 3, 4}, 9); l.push_back(plane({0, 0, 1}, {0, 0, 1}, 9)); rooms("and one between", l, {6, 18}); l.push_back(plane({1, 0, 0}, {1, 1, 0}, 9)); l.push_back(plane({40, 0, 0}, {1, 0, 0}, 3)); rooms("one aslant, one far off", l, {0.5, 1.5, 5.5, 16.5, 0.5, 1.5, 2, 6}); l = six({0, 0, 0}, {2, 3, 4}, 9); l.push_back(plane({1, 1, 1}, {0, 0, 1}, 0.4)); RegionReport R; rooms("one that floats inside", l, {24}, 1e-9, &R); ok(R.left > 0, "it bounds nothing"); l = six({0, 0, 0}, {2, 3, 4}, 9); l.pop_back(); refused("one side open", "leak", [&] { regionsOf(l); }); }
  { std::vector<Solid> l; const Solid b = makeBox({0, 0, 0}, {2, 3, 4}); for (int f = 0; f < 6; ++f) l.push_back(faceSheet(b, f)); rooms("the faces of a box, that only meet", l, {24}); l.push_back(b); rooms("and the box itself", l, {24}); }
  rooms("a ball and a plane", {makeSphere(F, 5), plane({0, 0, 3}, {0, 0, 1}, 9)}, {PI * 4 * 13 / 3, 500 * PI / 3 - PI * 4 * 13 / 3}, 1e-8);
  { const double lens = 2 * PI * 4 * 13 / 3, ball = 500 * PI / 3; rooms("two balls and the plane through their middles", {makeSphere(F, 5), makeSphere(frameZ({6, 0, 0}, {0, 0, 1}), 5), plane({3, 0, 0}, {0, 0, 1}, 20)}, {lens / 2, lens / 2, (ball - lens) / 2, (ball - lens) / 2, (ball - lens) / 2, (ball - lens) / 2}, 1e-7); }
  rooms("a box in a box", {makeBox({0, 0, 0}, {4, 4, 4}), makeBox({1, 1, 1}, {2, 2, 2})}, {1, 63}); rooms("a box in a box in a box, and one beside", {makeBox({0, 0, 0}, {9, 9, 9}), makeBox({1, 1, 1}, {5, 5, 5}), makeBox({2, 2, 2}, {3, 3, 3}), makeBox({20, 0, 0}, {21, 1, 1})}, {1, 1, 63, 729 - 64}); rooms("two boxes that share a part", {makeBox({0, 0, 0}, {4, 4, 4}), makeBox({2, 2, 2}, {6, 6, 6})}, {8, 56, 56}); rooms("two that share a wall", {makeBox({0, 0, 0}, {4, 4, 4}), makeBox({4, 1, 1}, {6, 3, 3})}, {8, 64}); rooms("the same box twice", {makeBox({0, 0, 0}, {4, 4, 4}), makeBox({0, 0, 0}, {4, 4, 4})}, {64});
  { ExtrudeOptions o; o.lids = false; const Solid pipe = extrudeCurves({circlePath(F, 2)}, linePath({{0, 0, 0}, {0, 0, 9}}), o)[0]; rooms("a pipe and two planes", {pipe, plane({0, 0, 1}, {0, 0, 1}, 9), plane({0, 0, 6}, {0.3, 0, 1}, 9)}, {4 * PI * 5}, 1e-8); refused("a pipe and one plane", "leak", [&] { regionsOf({pipe, plane({0, 0, 1}, {0, 0, 1}, 9)}); }); const Solid roof = extrudeCurves({splinePath({{-9, 0, 5}, {-3, 0, 8}, {3, 0, 3}, {9, 0, 6}})}, linePath({{0, -9, 0}, {0, 9, 0}}))[0]; rooms("a pipe, a plane and a wavy roof", {pipe, plane({0, 0, 1}, {0, 0, 1}, 9), fextrude::shifted(roof, {0, -9, 0})}, {[&] { const Solid s = makeCylinder(frameZ({0, 0, 1}, {0, 0, 1}), 2, 20); const auto P = fastSplit(s, fextrude::shifted(roof, {0, -9, 0})); return std::min(fastVolume(P[0].s), fastVolume(P[1].s)); }()}, 1e-7); }
  refused("nothing", "input", [] { regionsOf({}); }); refused("one plane", "leak", [&] { regionsOf({plane({0, 0, 0}, {0, 0, 1}, 1)}); }); }

static void chance(int N) {
  int done = 0; std::map<std::string, int> no; for (int i = 0; i < N; ++i) { if (g_only >= 0 && i != g_only) continue; g.seed(g_seed * 100000u + (unsigned)i); const double k = std::pow(10, U(-3, 4)); const P3 o = any(i % 3 ? 5 : 1e3) * k; const Frame f = frameZ(o, any(1), any(1)); Solid room; switch (i % 3) { case 0: room = makeBox({f.at(-2 * k, -2 * k, -2 * k), f.x, f.y, f.z}, 4 * k, 5 * k, 4 * k); break; case 1: room = makeSphere(f, 2.5 * k); break; default: room = makeCylinder({f.at(0, 0, -2 * k), f.x, f.y, f.z}, 2 * k, 4 * k); } const int n = 1 + (int)(g() % 4); std::vector<Solid> by; for (int j = 0; j < n; ++j) { const P3 c = f.at(U(-1, 1) * k, U(-1, 1) * k, U(-1, 1) * k); if (g() % 3) { by.push_back(plane(c, any(1), 12 * k)); continue; } const Frame q = frameZ(c, any(1)); by.push_back(extrudeCurves({splinePath({q.at(-9 * k, 0, -9 * k), q.at(-3 * k, U(-2, 2) * k, -9 * k), q.at(3 * k, U(-2, 2) * k, -9 * k), q.at(9 * k, 0, -9 * k)})}, linePath({{0, 0, 0}, q.z * (18 * k)}))[0]); } const std::string w = "chance " + std::to_string(i) + " (" + num(k) + ")";
    std::vector<Solid> parts{room}; try { for (const Solid& b : by) { std::vector<Solid> q; for (const Solid& p : parts) for (SplitPart& x : fastSplit(p, b)) q.push_back(std::move(x.s)); parts = std::move(q); } } catch (const FastError&) { continue; } std::vector<double> want; for (const Solid& p : parts) want.push_back(fastVolume(p)); std::vector<Solid> in{room}; in.insert(in.end(), by.begin(), by.end()); std::shuffle(in.begin(), in.end(), g);
    // (a big box round the planes would close more rooms: they are all open outside, so the rooms are those within)
    try { const auto r = regionsOf(in); std::vector<double> v; double all = 0; for (const Solid& s : r) v.push_back(fastVolume(s)); const double whole = fastVolume(room); size_t inside = 0; for (double x : v) all += x; std::sort(want.begin(), want.end()); std::sort(v.begin(), v.end()); for (double x : want) for (double y : v) if (std::fabs(x - y) <= 1e-7 * whole) { ++inside; break; } ok(inside == want.size(), w + ": the rooms within: " + std::to_string(inside) + " of " + std::to_string(want.size())); ok(all >= whole * (1 - 1e-7), w + ": together no less than the solid"); ++done;
      std::vector<std::unique_ptr<FastInside>> q; for (const Solid& s : r) q.push_back(std::make_unique<FastInside>(s)); FastInside rin(room); int bad = 0; for (int j = 0; j < 40; ++j) { const P3 p = f.at(U(-3, 3) * k, U(-3, 3) * k, U(-3, 3) * k); int c = 0; for (auto& x : q) c += (*x)(p); if (c > 1 || (rin(p) && c != 1)) ++bad; } ok(bad == 0, w + ": points in one room each: " + std::to_string(bad)); }
    catch (const FastError& e) { ++no[e.kind + ": " + e.what()]; } }
  int lost = 0; for (const auto& q : no) { lost += q.second; std::printf("    %d x %s\n", q.second, q.first.c_str()); } std::printf("  chance: %d done, %d refused\n", done, lost); ok(lost <= N / 30, "few are refused: " + std::to_string(lost)); }

int main() {
  const char* e = std::getenv("FBR_N"); const int N = e ? std::atoi(e) : 60; e = std::getenv("FBR_SEED"); g_seed = e ? (unsigned)std::atoi(e) : 1u; e = std::getenv("FBR_I"); if (e) g_only = std::atoi(e); g.seed(g_seed);
  feet(); known(); chance(N); std::printf("tests_fast_region: %d checks, %d failed\n", g_n, g_bad); return g_bad ? 1 : 0; }
