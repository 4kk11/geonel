// tests_fast_shadow — bodies pressed flat (include/ek/fast/fb_shadow.hpp).   FBK_N=n random ones (default 40)   FBK_SEED=s
// The referees: areas known by formula; and for random bodies the triangles of a finer mesh thrown on a raster of points: a point is covered by the sheets just where a triangle covers it.
#include "fast/fb_entry.hpp"
#include "fast/fb_make.hpp"
#include "fast/fb_shadow.hpp"
#include "fast/fb_skin.hpp"
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <random>
using namespace fb;
static int g_n = 0, g_bad = 0;
static void ok(bool c, const std::string& w) { ++g_n; if (!c && ++g_bad < 60) std::printf("FAILED %s\n", w.c_str()); }
static std::string num(double v) { char b[40]; std::snprintf(b, sizeof b, "%.10g", v); return b; }
static void near(const std::string& w, double a, double b, double e) { ok(std::fabs(a - b) <= e * std::max(1.0, std::fabs(b)), w + ": " + num(a) + ", expected " + num(b)); }
static std::mt19937 g;
static double U(double a, double b) { return a + (b - a) * (g() / 4294967296.0); }
static P3 any(double r) { const double x = U(-r, r), y = U(-r, r), z = U(-r, r); return {x, y, z}; }
static double areaOf(const std::vector<Solid>& l) { double a = 0; for (const Solid& s : l) a += fastArea(s); return a; }
static Frame up(const P3& o) { Frame f; f.o = o; return f; }
static Solid cut(const Solid& a, const Solid& b) { return subtractMany(a, {b}, {}).s[0]; }

static void known() {
  auto one = [&](const std::string& w, const Solid& S, int axis, double area, size_t parts = 1, double e = 1e-9) { const auto l = pressedFlat(S, axis, 2.5); near(w, areaOf(l), area, e); ok(l.size() == parts, w + ": parts " + std::to_string(l.size())); for (const Solid& s : l) for (const Vertex& v : s.v) ok(std::fabs((axis == 0 ? v.p.x : axis == 1 ? v.p.y : v.p.z) - 2.5) < 1e-9, w + ": on its plane"); };
  const Solid box = makeBox(up({0, 0, 2}), 10, 6, 5); one("a box from above", box, 2, 60); one("from the side", box, 0, 30); one("from the front", box, 1, 50); { Frame f = frameZ({0, 0, 0}, {1, 0, 1}, {0, 1, 0}); one("a box on its edge", makeBox(f, 4, 3, 2), 2, 4 * (3 + 2) / std::sqrt(2.0)); }
  const Solid can = makeCylinder(up({1, 2, 0}), 3, 5); one("a cylinder from above", can, 2, 9 * PI); one("from the side", can, 0, 30); one("a ball", makeSphere(up({0, 0, 9}), 3), 2, 9 * PI, 1, 1e-7); one("a cone", makeCone(up({0, 0, 0}), 4, 0, 5), 1, 20, 1, 1e-7);
  one("a ring from above", makeTorus(up({0, 0, 0}), 5, 1), 2, PI * (36 - 16), 1, 1e-6); one("a ring from the side", makeTorus(up({0, 0, 0}), 5, 1), 0, 10 * 2 + PI, 1, 1e-5); one("a box with a hole through it", cut(makeBox(up({0, 0, 0}), 10, 10, 5), makeCylinder(up({5, 5, -1}), 2, 9)), 2, 100 - 4 * PI, 1, 1e-8); one("with one that does not go through", cut(makeBox(up({0, 0, 0}), 10, 10, 5), makeCylinder(up({5, 5, 2}), 2, 9)), 2, 100); one("the hole from the side", cut(makeBox(up({0, 0, 0}), 10, 10, 5), makeCylinder(up({5, 5, -1}), 2, 9)), 0, 50);
  { Solid two = makeBox(up({0, 0, 0}), 2, 2, 2); const Solid b = makeBox(up({5, 0, 7}), 2, 3, 2); const int v = (int)two.v.size(), e = (int)two.e.size(); for (const Vertex& x : b.v) two.v.push_back(x); for (Edge x : b.e) { x.v0 += v; x.v1 += v; two.e.push_back(x); } for (Face f : b.f) { for (Ring& r : f.rings) for (Half& h : r.h) h.e += e; two.f.push_back(f); } one("two apart", two, 2, 10, 2); }
  { const std::vector<Solid> disc = planarSheets({circlePath(up({0, 0, 4}), 3)}); one("a flat disc", disc[0], 2, 9 * PI); try { pressedFlat(disc[0], 0, 0); ok(false, "a disc from its edge is not refused"); } catch (const FastError& e) { ok(e.kind == "empty", "a disc from its edge: " + e.kind + " " + e.what()); } }
  { const Path p = pressedFlat(circlePath(frameZ({0, 0, 5}, {1, 0, 1}, {0, 1, 0}), 2), 2, 0); ok(wireClosed(p), "a leaning circle stays closed"); near("and becomes an ellipse", std::fabs(fwx::areaOf(p, Frame())), PI * 4 / std::sqrt(2.0), 1e-9); } }

// the last check: right answers pass, and one with a part missing, a hole filled, a hole too many or a small part missing (0.4% of the size across) does not. By the triangles as the operation takes them
static void held() {
  auto lines = [](const Solid& S, int axis) { std::vector<Path> l; for (const Path& w : silhouette(S, View(axis == 0 ? P3{1, 0, 0} : axis == 1 ? P3{0, 1, 0} : P3{0, 0, 1}))) for (const Strand& s : plainWire(w)) try { for (const Strand& q : pressedFlat(Path{s}, axis, 0)) l.push_back({q}); } catch (const FastError&) {} return l; };
  auto off = [&](const Solid& S, int axis, const std::vector<Solid>& l) { const double size = fvol::edgeBox(S).size(), sag = 4e-4 * size; return fshadow::differs(fshadow::Cover(S, axis, sag), l, lines(S, axis), axis, 0, sag); };
  auto sheet = [](double x0, double y0, double x1, double y1) { return planarSheets({linePath({{x0, y0, 0}, {x1, y0, 0}, {x1, y1, 0}, {x0, y1, 0}}, true)})[0]; };
  const Solid S = cut(cut(makeBox(up({0, 0, 0}), 10, 10, 5), makeCylinder(up({3, 3, -1}), 2, 9)), makeBox(up({7, 7, -1}), 0.05, 2, 9)); const std::vector<Solid> right = pressedFlat(S, 2, 0); ok(!off(S, 2, right), "held against the body: a right answer");
  ok(off(S, 2, {}), "held: nothing"); ok(off(S, 2, {sheet(0, 0, 10, 10)}), "held: the hole filled"); ok(off(S, 2, {cut(makeBox(up({0, 0, -1}), 10, 10, 1), makeCylinder(up({3, 3, -2}), 2, 9))}), "held: a slot of 0.4% of the size filled");
  { std::vector<Solid> l = right; l.push_back(sheet(11, 4, 11.1, 6)); ok(off(S, 2, l), "held: a strip too many"); } { const Solid B = makeBox(up({0, 0, 0}), 10, 10, 5); ok(!off(B, 2, {sheet(0, 0, 10, 10)}), "held: a square"); ok(off(B, 2, {sheet(0, 0, 9.9, 10)}), "held: a strip of 0.7% of the size missing"); ok(off(B, 2, {sheet(0, 0, 10, 5), sheet(0, 5.1, 10, 10)}), "held: a strip missing in the middle"); }
  const Solid can = makeCylinder(frameZ({0, 0, 0}, {1, 0.3, 0.2}), 2, 7); for (int a = 0; a < 3; ++a) { ok(!off(can, a, pressedFlat(can, a, 0)), "held: a leaning cylinder, axis " + std::to_string(a)); ok(off(can, a, pressedFlat(makeCylinder(frameZ({0, 0, 0}, {1, 0.3, 0.2}), 1.9, 7), a, 0)), "held: a thinner one, axis " + std::to_string(a)); } }

static void chance(int N) {
  double worst = 0; int refusedN = 0; for (int i = 0; i < N; ++i) {
    const std::string w = "chance " + std::to_string(i); auto body = [&]() { const Frame f = frameZ(any(3), any(1) + P3{0, 0, 0.3}, any(1)); switch (g() % 5) { case 0: return makeBox(f, U(2, 6), U(2, 6), U(2, 6)); case 1: return makeCylinder(f, U(1, 3), U(2, 6)); case 2: return makeCone(f, U(1, 3), 0, U(2, 6)); case 3: return makeSphere(f, U(1, 3)); default: return makeTorus(f, U(2, 3), U(0.5, 1.2)); } };
    Solid S = body(); if (i % 3 != 2) try { const auto l = i % 3 ? uniteMany({S, body()}, {}).s : subtractMany(S, {body()}, {}).s; if (!l.empty()) S = l[0]; } catch (const FastError&) {} const int axis = (int)(g() % 3); const auto t0 = std::chrono::steady_clock::now(); std::vector<Solid> l; try { l = pressedFlat(S, axis, 1); } catch (const FastError& e) { ++refusedN; std::printf("  %s refused: %s %s\n", w.c_str(), e.kind.c_str(), e.what()); continue; }
    const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count(); if (ms > 200) std::printf("  %s: %.0f ms, %zu faces, %zu parts\n", w.c_str(), ms, S.f.size(), l.size()); worst = std::max(worst, ms); const double size = fvol::edgeBox(S).size() + 1e-3; const fshadow::Cover a(S, axis, 4e-5 * size); std::vector<fshadow::Cover> b; for (const Solid& s : l) b.emplace_back(s, axis, 4e-5 * size); int off = 0, in = 0; const int n = 120; for (int x = 0; x < n; ++x) for (int y = 0; y < n; ++y) { const double p = a.x0 + (x + 0.37) / n * a.n * a.w, q = a.y0 + (y + 0.61) / n * a.n * a.w; const P3 c = axis == 0 ? P3{0, p, q} : axis == 1 ? P3{q, 0, p} : P3{p, q, 0}; const bool A = a.over(c, axis); bool B = false; for (const auto& z : b) B = B || z.over(c, axis); in += A; if (A != B) { int near_ = 0; for (int k = 0; k < 8; ++k) { const double e = 3e-4 * size, u = p + e * std::cos(k * PI / 4), v = q + e * std::sin(k * PI / 4); const P3 d = axis == 0 ? P3{0, u, v} : axis == 1 ? P3{v, 0, u} : P3{u, v, 0}; near_ += a.over(d, axis) != A; } off += near_ == 0; } }
    ok(off == 0 && in > 0, w + ": covered where the body is: " + std::to_string(off) + " of " + std::to_string(in)); for (const Solid& s : l) { CheckOptions o; o.sheet = true; std::string why; const bool good = fastCheck(s, &why, o); ok(good, w + ": a sound sheet: " + why); } }
  std::printf("  slowest %.0f ms, %d refused of %d\n", worst, refusedN, N); ok(refusedN * 20 <= N, "few are refused"); }

int main() {
  const int N = std::getenv("FBK_N") ? std::atoi(std::getenv("FBK_N")) : 40; g.seed(std::getenv("FBK_SEED") ? (unsigned)std::atoi(std::getenv("FBK_SEED")) : 1u);
  known(); held(); chance(N); std::printf("tests_fast_shadow: %d checks, %d failed\n", g_n, g_bad); return g_bad ? 1 : 0; }
