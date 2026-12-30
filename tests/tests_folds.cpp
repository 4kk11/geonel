// tests_fast_folds.cpp — foldsBack (fb_patches.hpp) without looking at places, where the control points prove that no normal turns over (oneWay, goesRound): the same answer as place by place.
// Known surfaces, ones at the limit, and random ones, folded and not, against the places themselves. FBO_N (default 1500), FBO_SEED.
#include "fast/fb_patches.hpp"
#include "fast/fb_place.hpp"
#include <cstdio>
#include <cstdlib>
#include <random>
using namespace fb;
static int g_n = 0, g_bad = 0; static void ok(bool b, const std::string& w) { ++g_n; if (!b) { ++g_bad; std::printf("FAILED %s\n", w.c_str()); } }
static std::mt19937 g(1); static double U(double a, double b) { return std::uniform_real_distribution<double>(a, b)(g); } static int I(int a, int b) { return std::uniform_int_distribution<int>(a, b)(g); }

static Knots knots(int deg, int spans, int mult) { Knots k; k.deg = deg; k.t.assign((size_t)deg + 1, 0.0); double t = 0; for (int i = 1; i < spans; ++i) { t += U(0.2, 2); for (int m = 0; m < mult; ++m) k.t.push_back(t); } t += U(0.2, 2); for (int i = 0; i <= deg; ++i) k.t.push_back(t); return k; }
template <class F> static Surf net(const Knots& u, const Knots& v, F at) { Surf s; s.kind = Surf::BSpline; s.ku = u; s.kv = v; const int n = u.count(), m = v.count(); for (int i = 0; i < n; ++i) for (int j = 0; j < m; ++j) s.cp.push_back(at((double)i / (n - 1), (double)j / (m - 1))); return s; }

// the referee: the normals at 41 x 41 places; the widest angle between two of them is above 90 degrees where the least of all products is below 0
static double opposite(const Surf& s) { std::vector<P3> n; for (int i = 0; i <= 40; ++i) for (int j = 0; j <= 40; ++j) { P3 d[5]; s.evalB(s.ku.lo() + (s.ku.hi() - s.ku.lo()) * std::min(i / 40.0, 1 - 1e-9), s.kv.lo() + (s.kv.hi() - s.kv.lo()) * std::min(j / 40.0, 1 - 1e-9), d); n.push_back(unit(cross(d[0], d[1]))); } double w = 1; for (size_t i = 0; i < n.size(); i += 3) for (size_t j = 0; j < i; j += 5) w = std::min(w, dot(n[i], n[j])); return w; }

static void known() {
  const Knots l = knots(1, 1, 1), c = knots(3, 1, 1), c2 = knots(3, 2, 1);
  const Surf flat = net(l, l, [](double x, double y) { return P3{3 * x, 2 * y, 0}; }); ok(oneWay(flat), "a rectangle"); ok(!foldsBack(flat), "a rectangle does not fold");
  const Surf far = net(l, l, [](double x, double y) { return P3{1e3 + 3 * x, 2 * y, 0}; }); ok(oneWay(far), "a rectangle far out");
  const Surf lean = net(l, l, [](double x, double y) { return P3{3 * x + 5 * y, 2 * y, 0}; }); ok(oneWay(lean), "a leaning one");
  // over itself: the second row of poles beyond the third
  const Surf over = net(c, l, [](double x, double y) { return P3{x < 0.2 ? 0.0 : x < 0.5 ? 3.0 : x < 0.8 ? -2.0 : 1.0, y, 0}; }); ok(!oneWay(over), "one that folds is not proven"); ok(foldsBack(over) && foldsBack(over, true), "it folds");
  // crossed: a rectangle with two corners exchanged
  Surf bow = flat; std::swap(bow.cp[2], bow.cp[3]); ok(!oneWay(bow), "crossed corners are not proven"); ok(foldsBack(bow) == foldsBack(bow, true), "crossed corners");
  // a step of no length: a side drawn to a point
  Surf tip = flat; tip.cp[1] = tip.cp[0]; ok(!oneWay(tip), "a side that is a point is not told"); ok(foldsBack(tip) == foldsBack(tip, true), "a side that is a point");
  // weights that differ
  Surf w = flat; w.w = {1, 2, 1, 1}; ok(!oneWay(w), "weights that differ are not told"); w.w = {2, 2, 2, 2}; ok(oneWay(w), "weights all the same");
  // a bend: within 90 degrees (between the steps from pole to pole) it may be proven, well above that never
  for (double a : {0.5, 1.0, 1.5, 1.7, 2.5, 3.5}) { const Surf b = net(c2, l, [&](double x, double y) { return P3{std::sin(a * x) / a, y, (1 - std::cos(a * x)) / a}; }); const bool t = oneWay(b); ok(a <= 1.0 ? t : a >= 2.5 ? !t : true, "a bend by " + std::to_string(a)); ok(foldsBack(b) == foldsBack(b, true), "a bend, the same answer"); }
  Surf plane; plane.kind = Surf::Plane; ok(!oneWay(plane) && !foldsBack(plane), "no B-spline"); }

// between two circles, or more, or arcs of them: weights, a normal that goes all round
static Surf round(const std::vector<std::array<double, 5>>& C, int spans, double turn, int dv) {  // C: the middle, the radius, how far turned
  Surf s; s.kind = Surf::BSpline; s.ku = knots(2, spans, 2); s.kv = knots(dv, (int)C.size() - dv, 1); const double h = turn / spans / 2, w = std::cos(h); const int n = 2 * spans + 1;
  for (int i = 0; i < n; ++i) for (const auto& c : C) { const double a = c[4] + h * i, r = i % 2 ? c[3] / w : c[3]; s.cp.push_back({c[0] + r * std::cos(a), c[1] + r * std::sin(a), c[2]}); s.w.push_back(i % 2 ? w : 1); } return s; }
static void rounds(int N) {
  ok(goesRound(round({{0, 0, 0, 3, 0}, {0, 0, 5, 1, 0}}, 4, TWO_PI, 1)), "a cone"); ok(goesRound(round({{0, 0, 0, 3, 0}, {2, 1, 5, 1, 0}}, 4, TWO_PI, 1)), "between two circles aside"); ok(goesRound(round({{0, 0, 0, 3, 0}, {0, 0, 0, 1, 0}}, 4, TWO_PI, 1)), "a flat ring");
  { Surf s = round({{0, 0, 0, 3, 0}, {0, 0, 5, 1, 0}}, 4, TWO_PI, 1); s.w[1] = 1.5; ok(!goesRound(s), "weights that differ along the other way too are not told"); s = round({{0, 0, 0, 3, 0}, {0, 0, 5, 0, 0}}, 4, TWO_PI, 1); ok(!goesRound(s), "a tip is not told"); ok(!foldsBack(s) && !foldsBack(s, true), "a tip does not fold");
    s = round({{0, 0, 0, 3, 0}, {4, 0, 0, 3, 0}}, 4, TWO_PI, 1); ok(!goesRound(s), "a circle pushed over in its own plane is not told"); ok(foldsBack(s) && foldsBack(s, true), "it folds"); s = round({{0, 0, 0, 3, 0}, {0, 0, 5, 3, PI}}, 4, TWO_PI, 1); ok(!goesRound(s), "half a turn between them is not told"); }
  int told = 0, folds = 0, open = 0; for (int k = 0; k < N; ++k) { const int spans = I(1, 8), m = I(2, 5), dv = I(1, std::min(3, m - 1)); const double turn = k % 2 ? TWO_PI : U(0.3, 2.6 * spans < TWO_PI ? 2.6 * spans : TWO_PI), aside = std::pow(10, U(-2, 0.7)), twist = std::pow(10, U(-2, 0.3)), size = std::pow(10, U(-3, 3)); if (turn / spans > 2.8) continue; std::vector<std::array<double, 5>> C; double z = 0;
    for (int i = 0; i < m; ++i) { C.push_back({size * aside * U(-1, 1), size * aside * U(-1, 1), size * z, size * U(0.2, 2), twist * U(-1, 1)}); z += U(-0.05, 1); } Surf s = round(C, spans, turn, dv); const Frame f = frameZ(P3{U(-1, 1), U(-1, 1), U(-1, 1)} * (k % 3 ? 10 * size : 0), unit(P3{U(-1, 1), U(-1, 1), U(0.1, 1)}), {1, 0.1, 0}); for (P3& p : s.cp) p = f.at(p.x, p.y, p.z);
    const bool t = goesRound(s), a = foldsBack(s), b = foldsBack(s, true); const std::string w = "round " + std::to_string(k); ok(a == b, w + ": another answer than place by place"); told += t; folds += b; open += !t && !b; if (!t) continue;
    // (the referee: no two places next to each other, and none less than a third of a span apart, look opposite ways)
    double least = 1; const int n = 12 * spans; std::vector<P3> q[3]; for (int i = 0; i <= n; ++i) { const int e = std::min(i / 12, spans - 1); const double u0 = s.ku.t[(size_t)(2 * e + 2)], u1 = s.ku.t[(size_t)(2 * e + 3)], u = u0 + (u1 - u0) * std::min((i - 12 * e) / 12.0, 1 - 1e-9); std::vector<P3> r; for (int j = 0; j <= 12; ++j) { P3 d[5]; s.evalB(u, s.kv.hi() * std::min(j / 12.0, 1 - 1e-9), d); r.push_back(unit(cross(d[0], d[1]))); }
      for (const auto* o : {&r, &q[0], &q[1], &q[2]}) for (const P3& x : *o) for (const P3& y : r) least = std::min(least, dot(x, y)); q[2] = q[1]; q[1] = q[0]; q[0] = r; } ok(least > -1e-9, w + ": two normals near each other look opposite ways"); }
  std::printf("%d that go round: %d proven, %d fold, %d neither\n", N, told, folds, open); ok(told > N / 10 && folds > N / 10, "enough of both that go round"); }

int main() { auto env = [](const char* n, int d) { const char* e = std::getenv(n); return e && *e ? std::atoi(e) : d; }; const int N = env("FBO_N", 1500); g.seed((unsigned)env("FBO_SEED", 1)); known(); rounds(N);
  int told = 0, folds = 0, open = 0; double least = 1;
  for (int k = 0; k < N; ++k) { const Knots u = knots(I(1, 3), I(1, 3), 1), v = knots(I(1, 3), I(1, 3), 1); const double size = std::pow(10, U(-3, 3)), rough = std::pow(10, U(-2, 1)), shear = U(-2, 2), bend = U(0, 2), wide = U(0.2, 5);
    const Frame f = frameZ(P3{U(-1, 1), U(-1, 1), U(-1, 1)} * (k % 3 ? 10 * size : 0), unit(P3{U(-1, 1), U(-1, 1), U(0.1, 1)}), {1, 0.1, 0});
    const Surf s = net(u, v, [&](double x, double y) { const P3 p{wide * x + shear * y + rough * U(-1, 1) * wide * 0.3, y + rough * U(-1, 1) * 0.3, bend * x * x + rough * U(-1, 1) * 0.3}; return f.at(size * p.x, size * p.y, size * p.z); });
    const bool t = oneWay(s), a = foldsBack(s), b = foldsBack(s, true); const std::string w = "surface " + std::to_string(k); ok(a == b, w + ": another answer than place by place"); told += t; folds += b; open += !t && !b; if (t) { const double o = opposite(s); least = std::min(least, o); ok(o >= -1e-9, w + ": two normals more than 90 degrees apart"); } }
  std::printf("%d surfaces: %d proven, %d fold, %d neither; of the proven ones the widest two normals make %.1f degrees\n", N, told, folds, open, std::acos(least) * 180 / PI); ok(told > N / 10 && folds > N / 10, "enough of both");
  std::printf("tests_fast_folds: %d checks, %d failed\n", g_n, g_bad); return g_bad ? 1 : 0; }
