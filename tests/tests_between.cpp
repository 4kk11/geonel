// tests_fast_between — curves out of curves (include/ek/fast/fb_between.hpp).
//   FBW2_N=n   random ones of each kind (default 100)   FBW2_SEED=s
// The referees: curves moved or scaled, whose middle is known; circles; the plane and the profiles for a section; and a curve of space looked at from two sides,
// which has to come back, point by point.
#include "fast/fb_between.hpp"
#include <cstdio>
#include <cstdlib>
#include <random>
using namespace fb;
static int g_n = 0, g_bad = 0;
static void ok(bool c, const std::string& w) { ++g_n; if (!c && ++g_bad < 60) std::printf("FAILED %s\n", w.c_str()); }
static std::string num(double v) { char b[40]; std::snprintf(b, sizeof b, "%.10g", v); return b; }
static void near(const std::string& w, double a, double b, double e) { ok(std::fabs(a - b) <= e * std::fabs(b) + 1e-300, w + ": " + num(a) + ", expected " + num(b)); }
template <class F> static void refused(const std::string& w, const std::string& kind, F f) { try { f(); ok(false, w + ": not refused"); } catch (const FastError& e) { ok(e.kind == kind, w + ": refused as " + e.kind + " (" + e.what() + ")"); } }
static std::mt19937 g;
static double U(double a, double b) { return a + (b - a) * (g() / 4294967296.0); }
static P3 any(double r) { const double x = U(-r, r), y = U(-r, r), z = U(-r, r); return {x, y, z}; }
static double far(const Path& a, const Path& b) { double d = 0; for (int k = 0; k < 2; ++k) for (const Strand& s : k ? b : a) for (int i = 0; i <= 30; ++i) d = std::max(d, fsweep::nearTo(k ? a : b, s.c.eval(s.t0 + (s.t1 - s.t0) * i / 30)).d); return d; }
static Path curve(int k) { std::vector<P3> p; const int n = 5 + (int)(g() % 4); for (int i = 0; i < n; ++i) { const double a = TWO_PI * i / n; p.push_back(k % 2 ? P3{(4 + U(-1, 1)) * std::cos(a), (4 + U(-1, 1)) * std::sin(a), U(-0.5, 0.5)} : P3{2.0 * i, U(-1, 1), U(-1, 1)}); } return k % 5 == 4 ? linePath(p, k % 2 != 0) : interpPath(p, k % 2 != 0); }

static void between(int N) {
  for (int i = 0; i < N; ++i) { const Path a = curve(i); const P3 d = any(2) + P3{0, 0, 5}; Frame f; f.o = d; Path b = movedWire(a, f); if (g() % 2) b = fsweep::backwards(b); const int n = 1 + (int)(g() % 4); const std::vector<Path> r = tweenWires(a, b, n); ok((int)r.size() == n, "between " + std::to_string(i) + ": as many as asked"); double e = 0; for (int k = 1; k <= n; ++k) { Frame h; h.o = d * ((double)k / (n + 1)); e = std::max(e, far(r[(size_t)k - 1], movedWire(a, h))); } ok(e < 1e-9, "between " + std::to_string(i) + ", moved: on its way: " + num(e)); }
  Frame up; up.o = {0, 0, 3}; const std::vector<Path> r = tweenWires(circlePath(Frame(), 2), circlePath(up, 4), 1); ok(r[0].size() == 1 && r[0][0].c.kind == Curve::Circle, "between two circles: a circle"); near("its radius", r[0][0].c.r, 3, 1e-12); near("its height", r[0][0].c.f.o.z, 1.5, 1e-12); ok(tweenWires(linePath({{0, 0, 0}, {1, 0, 0}, {1, 1, 0}}), linePath({{0, 0, 2}, {2, 0, 2}, {2, 2, 2}}), 2)[0].size() == 2, "corner to corner"); refused("open and closed", "sections", [&] { tweenWires(circlePath(Frame(), 1), linePath({{0, 0, 0}, {1, 0, 0}}), 1); }); refused("none", "input", [&] { tweenWires(circlePath(Frame(), 1), circlePath(up, 1), 0); }); }

static void sections(int N) {
  for (int i = 0; i < N; ++i) { const int m = 3 + (int)(g() % 5); std::vector<Path> p; for (int k = 0; k < m; ++k) { const double a = TWO_PI * k / m, c = std::cos(a), s = std::sin(a); std::vector<P3> l; for (int j = 0; j < 5; ++j) { const double r = 3 + U(-0.4, 0.4); l.push_back({r * c, r * s, 2.0 * j}); } p.push_back(interpPath(l)); } const P3 o{0, 0, U(2, 6)}, n = unit(P3{U(-0.2, 0.2), U(-0.2, 0.2), 1}); const bool shut = i % 2 != 0; const std::vector<Path> r = crossSections(p, o, n, shut); ok(r.size() == 1 && wireClosed(r[0]) == shut, "a section " + std::to_string(i)); double e = 0; for (const Path& q : p) { double d = 1e300; for (int k = 0; k <= 4000; ++k) { const P3 x = q[0].c.eval(q[0].t0 + (q[0].t1 - q[0].t0) * k / 4000); d = std::min(d, fsweep::nearTo(r[0], x).d); } e = std::max(e, d); } ok(e < 3e-3, "a section " + std::to_string(i) + ": through every profile: " + num(e)); double off = 0; for (int k = 0; k <= 50; ++k) off = std::max(off, std::fabs(dot(r[0][0].c.eval(r[0][0].t0 + (r[0][0].t1 - r[0][0].t0) * k / 50) - o, n))); ok(off < 1e-9, "a section " + std::to_string(i) + ": in the plane: " + num(off)); }
  { std::vector<Path> p; for (int k = 0; k < 4; ++k) { Frame f; f.o = {0, 2.0 * k, 0}; f.y = {0, 0, 1}; f.z = {0, -1, 0}; p.push_back(circlePath(f, 3)); } ok(crossSections(p, {0, 0, 1}, {0, 0, 1}).size() == 2, "circles crossed twice: two curves"); refused("beside it", "miss", [&] { crossSections(p, {0, 0, 9}, {0, 0, 1}); }); } }

static void views(int N) {
  for (int i = 0; i < N; ++i) { std::vector<P3> p; const int n = 4 + (int)(g() % 4); for (int k = 0; k < n; ++k) p.push_back({3.0 * k, U(-1, 1), U(-1, 1)}); const Path c = interpPath(p); auto flat = [&](int axis) { Curve q = c[0].c; for (P3& x : q.cp) (axis ? x.y : x.z) = axis ? -5.0 : 0.0; return Path{strandOf(q, q.k.lo(), q.k.hi())}; }; const Frame w = frameZ(any(3), any(1) + P3{0, 0, 1.5}, any(1)); const std::vector<Path> r = fromTwoViews(movedWire(flat(0), w), movedWire(flat(1), w)); ok(r.size() == 1, "two views " + std::to_string(i) + ": one curve: " + std::to_string(r.size())); ok(far(r[0], movedWire(c, w)) < 5e-6, "two views " + std::to_string(i) + ": the one that was looked at: " + num(far(r[0], movedWire(c, w)))); }
  Frame a, b; b.y = {0, 0, 1}; b.z = {0, -1, 0}; refused("one plane", "flat", [&] { fromTwoViews(circlePath(a, 1), circlePath(a, 2)); }); refused("nothing looks so", "miss", [&] { Frame z = b; z.o = {50, 0, 0}; fromTwoViews(circlePath(a, 1), circlePath(z, 1)); }); }

int main() { const char *n = std::getenv("FBW2_N"), *s = std::getenv("FBW2_SEED"); const int N = n ? std::atoi(n) : 100; g.seed(s ? (unsigned)std::atoi(s) : 1); between(N); sections(N); views(N / 2); std::printf("tests_fast_between: %d checks, %d failed\n", g_n, g_bad); return g_bad ? 1 : 0; }
