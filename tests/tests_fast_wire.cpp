// tests_fast_wire — curves as things of their own (include/ek/fast/fb_wire.hpp).
//   FBW_N=n   random ones of each kind (default 300)   FBW_SEED=s
// The referees: lengths by formula and by fine chords; the points a curve has to go through; its second derivative by differences on both sides of
// them; the way a helix is defined; volumes of what is extruded from a rounded outline, by the area formula; and Pappus for borders used again.
#include "fast/fb_sweep.hpp"
#include "fast/fb_volume.hpp"
#include "fast/fb_wire.hpp"
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <random>
using namespace fb;
static int g_n = 0, g_bad = 0;
static void ok(bool c, const std::string& w) { ++g_n; if (!c && ++g_bad < 60) std::printf("FAILED %s\n", w.c_str()); }
static std::string num(double v) { char b[40]; std::snprintf(b, sizeof b, "%.10g", v); return b; }
static void near(const std::string& w, double a, double b, double e) { ok(std::fabs(a - b) <= e * std::max(1.0, std::fabs(b)), w + ": " + num(a) + ", expected " + num(b)); }
template <class F> static void refused(const std::string& w, const std::string& kind, F f) { try { f(); ok(false, w + ": not refused"); } catch (const FastError& e) { ok(e.kind == kind, w + ": refused as " + e.kind + " (" + e.what() + ")"); } }
static std::mt19937 g;
static double U(double a, double b) { return a + (b - a) * (g() / 4294967296.0); }
static P3 any(double r) { const double x = U(-r, r), y = U(-r, r), z = U(-r, r); return {x, y, z}; }
static P3 at(const Strand& s, double k) { return s.c.eval(s.rev ? s.t1 - k * (s.t1 - s.t0) : s.t0 + k * (s.t1 - s.t0)); }
static double chords(const Path& p) { double l = 0; for (const Strand& s : p) { double c[2] = {0, 0}; for (int k = 0; k < 2; ++k) { const int n = k ? 20000 : 10000; P3 a = at(s, 0); for (int i = 1; i <= n; ++i) { const P3 b = at(s, (double)i / n); c[k] += dist(a, b); a = b; } } l += c[1] + (c[1] - c[0]) / 3; } return l; }
static double far(const Path& p, const P3& x) { return fsweep::nearTo(p, x).d; }
static bool follows(const Path& p, double e) { for (size_t i = 0; i + 1 < p.size(); ++i) if (dist(fsweep::last(p[i]), fsweep::first(p[i + 1])) > e) return false; return true; }
static double stand(const Path& rail, const Path& section) { return fastVolume(fastSweep1(rail, section, {}, nullptr, 0)); }

static void known() {
  const Frame F; near("a line", wireLength(linePath({{0, 0, 0}, {3, 4, 12}})), 13, 1e-14); near("a circle", wireLength(circlePath(F, 2)), 4 * PI, 1e-14); near("an arc", wireLength(arcPath(F, 2, 0.5, 2)), 3, 1e-14);
  near("an ellipse", wireLength(ellipsePath(F, 5, 3)), 25.526998863398131, 1e-12); near("a very thin ellipse", wireLength(ellipsePath(F, 1, 1e-9)), 4, 1e-12); ok(ellipsePath(F, 2, 2)[0].c.kind == Curve::Circle, "an ellipse of one radius is a circle"); near("a hexagon", wireLength(polygonPath(F, 6, 2)), 12, 1e-14); ok(wireClosed(polygonPath(F, 6, 2)) && wireClosed(circlePath(F, 1)) && !wireClosed(arcPath(F, 1, 0, 3)), "closed or not");
  near("a helix", wireLength(helixPath(F, 3, 3, 10, 4)), std::hypot(TWO_PI * 12, 10), 1e-7); { const double b = 2 / TWO_PI, q = TWO_PI * 3; near("a flat spiral from its middle", wireLength(helixPath(F, 0, 6, 0, 3)), 0.5 * b * (q * std::sqrt(1 + q * q) + std::asinh(q)), 1e-7); }
  { const Path h = helixPath(F, 3, 3, 10, -2); double e = 0; for (int i = 0; i <= 500; ++i) { const P3 p = at(h[0], i / 500.0); const double a = -TWO_PI * 2 * p.z / 10; e = std::max(e, dist(p, {3 * std::cos(a), 3 * std::sin(a), p.z})); } ok(e < 3e-6, "a helix, the other way round, is where it should be: " + num(e)); }
  refused("no radius", "input", [&] { arcPath(F, 0, 0, 1); }); refused("more than once round", "input", [&] { arcPath(F, 1, 0, 7); }); refused("two sides", "input", [&] { polygonPath(F, 2, 1); }); refused("a helix of no turns", "input", [&] { helixPath(F, 1, 1, 5, 0); }); refused("a helix of no radius", "input", [&] { helixPath(F, 0, 0, 5, 2); }); }

static void through(int N) {
  ok(interpPath({{0, 0, 0}, {1, 2, 3}})[0].c.kind == Curve::Line, "through two points: a line"); near("through points in a row: straight", wireLength(interpPath({{0, 0, 0}, {1, 1, 0}, {3, 3, 0}, {4, 4, 0}})), 4 * std::sqrt(2), 1e-13);
  { std::vector<P3> c; for (int i = 0; i < 24; ++i) c.push_back({5 * std::cos(TWO_PI * i / 24), 5 * std::sin(TWO_PI * i / 24), 0}); near("round a circle", wireLength(interpPath(c, true)), 10 * PI, 2e-5); c.push_back(c[0]); near("the first point given twice", wireLength(interpPath(c, true)), 10 * PI, 2e-5); }
  refused("the same point twice", "input", [&] { interpPath({{0, 0, 0}, {1, 0, 0}, {1, 0, 0}, {2, 1, 0}}); }); refused("one point", "input", [&] { interpPath({{0, 0, 0}}); }); refused("two points, closed", "input", [&] { interpPath({{0, 0, 0}, {1, 0, 0}}, true); });
  for (int i = 0; i < N; ++i) {
    const bool closed = i % 2 != 0; const size_t n = 3 + g() % 9, last = closed ? n : n - 1; std::vector<P3> p; for (size_t k = 0; k < n; ++k) p.push_back(any(10)); const std::string w = "through " + std::to_string(n) + " points, " + std::to_string(i); const Path s = interpPath(p, closed); const Curve& c = s[0].c; ok(c.cp.size() == last + 3, w + ": as few points as can be");
    std::vector<double> t{0}; for (size_t k = 0; k < last; ++k) t.push_back(t.back() + dist(p[k], p[(k + 1) % n])); double e = 0, jump = 0, size = 0; for (size_t k = 0; k <= last; ++k) e = std::max(e, dist(c.eval(t[k]), p[k % n]));
    // the second derivative just after and just before a point: on one cubic piece it is linear, so differences there are exact but for rounding
    auto side = [&](size_t k, int dir) { const double h = dir * 0.125 * std::fabs(t[k + (dir > 0 ? 1 : 0)] - t[k - (dir > 0 ? 0 : 1)]); auto D = [&](double x) { return (c.eval(x - h) - c.eval(x) * 2 + c.eval(x + h)) * (1 / (h * h)); }; return D(t[k] + h) * 2 - D(t[k] + 2 * h); };
    for (size_t k = 0; k < last; ++k) size = std::max(size, norm(side(k, 1))); for (size_t k = 1; k < last; ++k) jump = std::max(jump, norm(side(k, 1) - side(k, -1))); if (closed) jump = std::max(jump, norm(side(0, 1) - side(last, -1)));
    // the ends, as Rhino has them: the way the parabola through the three points there sets out, one long. The parabola by Lagrange, both slopes by differences (exact on a cubic)
    if (!closed) for (int end = 0; end < 2; ++end) { const size_t q0 = end ? last : 0, q1 = end ? last - 1 : 1, q2 = end ? last - 2 : 2; const double x1 = std::fabs(t[q1] - t[q0]), x2 = std::fabs(t[q2] - t[q0]), h = 0.1 * x1; auto L = [&](double x) { return p[q0] * ((x - x1) * (x - x2) / (x1 * x2)) + p[q1] * (x * (x - x2) / (x1 * (x1 - x2))) + p[q2] * (x * (x - x1) / (x2 * (x2 - x1))); }; auto C = [&](double x) { return c.eval(end ? t[last] - x : x); }; const P3 want = (L(h) - L(-h)) * (0.5 / h), got = (C(0) * -11 + C(h) * 18 - C(2 * h) * 9 + C(3 * h) * 2) * (1 / (6 * h)); ok(fsweep::angle(want, got) < 1e-7 && std::fabs(norm(got) - 1) < 1e-8, w + ": how it sets out: " + num(fsweep::angle(want, got)) + " " + num(norm(got))); }
    ok(e < 1e-11, w + ": it goes through them: " + num(e)); ok(jump <= 1e-8 * (1 + size), w + ": it bends on: " + num(jump) + " of " + num(size)); if (closed) ok(wireClosed(s) && fsweep::angle(fsweep::way(s[0], false), fsweep::way(s[0], true)) < 1e-7, w + ": closed without a corner"); if (i < 60) near(w + ": length", wireLength(s), chords(s), 1e-6); } }

static void corners(int N) {
  const Frame F; const Path sq = linePath({{0, 0, 0}, {10, 0, 0}, {10, 10, 0}, {0, 10, 0}}, true), r = filletCorners(sq, 2); ok(r.size() == 8 && wireClosed(r) && follows(r, 1e-12), "a square rounded: eight pieces"); near("its length", wireLength(r), 24 + 4 * PI, 1e-13); ok(filletCorners(sq, 5).size() == 4, "rounded to a circle: four arcs"); ok(filletCorners(linePath({{0, 0, 0}, {5, 0, 0}, {9, 0, 0}, {9, 9, 0}}), 1).size() == 4, "a point on a straight line is no corner");
  refused("too large", "radius", [&] { filletCorners(sq, 5.01); }); refused("nothing to round", "input", [&] { filletCorners(linePath({{0, 0, 0}, {5, 0, 0}, {9, 0, 0}}), 1); }); refused("a circle has no corner", "input", [&] { filletCorners(circlePath(F, 2), 1); }); refused("straight back", "radius", [&] { filletCorners(linePath({{0, 0, 0}, {5, 0, 0}, {1, 0, 0}}), 0.1); });
  for (int i = 0; i < N; ++i) {  // the volume of what stands on it, by the area: a corner of the angle t loses r^2 (tan t/2 - t/2)
    const size_t n = 3 + g() % 6; const P3 o = any(5), z = any(1) + P3{0, 0, 2}, h = any(1); const Frame f = frameZ(o, z, h); std::vector<P3> c; std::vector<double> x, y; for (size_t k = 0; k < n; ++k) { const double a = TWO_PI * (k + U(0.1, 0.6)) / n, q = U(6, 12); x.push_back(q * std::cos(a)); y.push_back(q * std::sin(a)); c.push_back(f.at(x[k], y[k], 0)); }
    const double q = U(0.05, 0.6); double area = 0; for (size_t k = 0; k < n; ++k) { const size_t a = (k + n - 1) % n, d = (k + 1) % n; area += 0.5 * (x[k] * y[d] - x[d] * y[k]); const double s = std::atan2((x[k] - x[a]) * (y[d] - y[k]) - (y[k] - y[a]) * (x[d] - x[k]), (x[k] - x[a]) * (x[d] - x[k]) + (y[k] - y[a]) * (y[d] - y[k])), t = std::fabs(s); area -= (s > 0 ? 1 : -1) * q * q * (std::tan(t / 2) - t / 2); }
    const std::string w = "a rounded outline of " + std::to_string(n) + ", " + std::to_string(i); try { const Path l = filletCorners(linePath(c, true), q); ok(follows(l, 1e-11) && wireClosed(l), w + ": it holds together"); double kink = 0; for (size_t k = 0; k < l.size(); ++k) kink = std::max(kink, fsweep::angle(fsweep::way(l[k], true), fsweep::way(l[(k + 1) % l.size()], false))); ok(kink < 1e-7, w + ": no corner is left: " + num(kink)); near(w + ": volume", stand(linePath({f.o, f.at(0, 0, 3)}), l), 3 * area, 1e-9); } catch (const FastError& e) { double least = 1e300; if (e.kind != "radius") for (const Strand& k : filletCorners(linePath(c, true), q)) least = std::min(least, wireLength({k})); ok(e.kind == "radius" || least < 1e-4, w + ": " + e.what()); } } }  // (a sweep refuses an outline with a side of almost nothing)

static void joined(int N) {
  for (int i = 0; i < N; ++i) {  // pieces put together again, in any order and direction
    const bool closed = i % 2 != 0; const size_t n = 3 + g() % 8; std::vector<P3> p; for (size_t k = 0; k < n; ++k) p.push_back(any(10)); const Path whole = linePath(p, closed); std::vector<Path> l; for (const Strand& s : whole) l.push_back(g() % 2 ? fsweep::backwards({s}) : Path{s}); std::shuffle(l.begin(), l.end(), g); l.push_back(circlePath(frameZ({50, 0, 0}, {0, 0, 1}), 1));
    const std::vector<Path> r = joinWires(l, 1e-9); const std::string w = "joined, " + std::to_string(i); ok(r.size() == 2, w + ": one curve and the circle: " + std::to_string(r.size())); const Path& q = r[0]; ok(q.size() == whole.size() && follows(q, 1e-9) && wireClosed(q) == closed, w + ": in a row"); near(w + ": length", wireLength(q), wireLength(whole), 1e-12); }
  const Frame F; ok(joinWires({linePath({{0, 0, 0}, {1, 0, 0}}), linePath({{1, 0.01, 0}, {2, 0, 0}})}, 1e-6).size() == 2, "a gap is not joined over"); const Path c = closeWire(arcPath(F, 1, 0, PI)); near("a half circle closed", wireLength(c), PI + 2, 1e-14); ok(wireClosed(c) && closeWire(c).size() == 2, "and it stays closed"); refused("a line closed", "input", [&] { closeWire(linePath({{0, 0, 0}, {1, 0, 0}})); });
  for (int i = 0; i < N; ++i) {  // moved: every kind, lengths grow with the scale, places go where they should
    const std::vector<P3> p{any(5), any(5), any(5), any(5)}; const P3 o = any(3), z = any(1) + P3{0, 0, 2}; const Path l[] = {linePath(p), splinePath(p), interpPath(p, i % 4 > 1), arcPath(frameZ(o, z), 2, 0.3, 4), ellipsePath(frameZ(o, z), 3, 1), helixPath(F, 1, 2, 3, 1.5)}; const Path& a = l[i % 6]; const P3 mo = any(9), mz = any(1) + P3{0, 0, 2}, mx = any(1); const Frame m = frameZ(mo, mz, mx); const double k = U(0.2, 5); const Path b = movedWire(fsweep::backwards(a), m, k); const std::string w = "moved, " + std::to_string(i);
    near(w + ": length", wireLength(b), k * wireLength(a), 1e-10); const P3 q = fsweep::last(a.back()), s = fsweep::first(b[0]); ok(dist(s, m.at(q.x * k, q.y * k, q.z * k)) < 1e-10, w + ": the end is the start now"); } }

static void taken() {
  const Frame F; const Solid box = makeBox(F, 2, 3, 5), rod = makeCylinder(F, 2, 7); size_t n = 0; for (int f = 0; f < 6; ++f) { const std::vector<Path> b = borderWires(box, f); ok(b.size() == 1 && wireClosed(b[0]) && b[0].size() == 4, "round a face of a box"); n += b[0].size(); } ok(n == 24, "every edge twice"); ok(borderWires(rod, 2).size() == 2, "round the wall of a cylinder: two circles"); ok(borderWires(makeCylinder(F, 2, 7, true), 2).size() == 2, "its seam is no border");
  refused("round a ball", "input", [&] { borderWires(makeSphere(F, 1), 0); }); refused("no such face", "input", [&] { borderWires(box, 6); }); refused("a closed solid has no rim", "input", [&] { rimWires(box); }); refused("no edges", "input", [&] { edgeWires(box, {}); }); ok(edgeWires(box, {0, 1, 2, 3}).size() == 1 && edgeWires(box, {0, 2}).size() == 2, "edges chosen: those that meet are one");
  const Solid sheet = fastSweep1(linePath({{0, 0, 0}, {0, 0, 4}}), arcPath(F, 3, 0, 2), {}, nullptr, 0); const std::vector<Path> r = rimWires(sheet); ok(r.size() == 1 && wireClosed(r[0]), "the rim of a sheet"); near("its length", wireLength(r[0]), 2 * 6 + 2 * 4, 1e-9);
  near("the top of a box, extruded", stand(linePath({{0, 0, 5}, {0, 0, 6}}), borderWires(box, 1)[0]), 6, 1e-10); near("a pipe along an edge", stand(edgeWires(rod, {0})[0], circlePath(frameZ({2, 0, 0}, {0, 1, 0}), 0.5)), PI * 0.25 * TWO_PI * 2, 1e-6);
  const Path h = helixPath(F, 5, 5, 12, 3); { const Solid coil = fastSweep1(h, circlePath(frameZ(fsweep::first(h[0]), fsweep::way(h[0], false)), 0.8), {}, nullptr, 0); ok(coil.f.size() == 3, "a spring is one wall and two ends: " + std::to_string(coil.f.size())); }
  { double e = 0; for (int i = 0; i <= 4000; ++i) { const P3 p = at(h[0], i / 4000.0); const double a = TWO_PI * 3 * p.z / 12; e = std::max(e, dist(p, {5 * std::cos(a), 5 * std::sin(a), p.z})); } ok(e < 5e-6, "and lies where it should: " + num(e)); const Path flat = helixPath(F, 1, 9, 0, 2.5); e = 0; for (int i = 0; i <= 4000; ++i) { const P3 p = at(flat[0], i / 4000.0); const double r = std::hypot(p.x, p.y), a = (r - 1) / 8 * TWO_PI * 2.5; e = std::max(e, dist(p, {r * std::cos(a), r * std::sin(a), 0}) / std::hypot(1, r * TWO_PI * 2.5 / 8)); } ok(e < 1.8e-5, "a flat spiral as well: " + num(e)); }
  near("a spring", stand(h, circlePath(frameZ(fsweep::first(h[0]), fsweep::way(h[0], false)), 0.8)), PI * 0.64 * std::hypot(TWO_PI * 15, 12), 3e-5);
  const Path s = interpPath({{0, 0, 0}, {5, 3, 1}, {9, -2, 4}, {15, 0, 3}}); near("a pipe through points", stand(s, circlePath(frameZ(fsweep::first(s[0]), fsweep::way(s[0], false)), 0.3)), PI * 0.09 * wireLength(s), 1e-5); ok(far(s, {5, 3, 1}) < 1e-9, "and it passes them"); }

// numbers that are no numbers, or too large, end in a refusal (before 2026-12-25 the length halved such a curve some 2^40 times), and a curve that all
// but stops still ends
static void ends() {
  const std::vector<P3> p{{0, 0, 0}, {1, 2, 0}, {3, 1, 0}, {4, 3, 0}, {6, 0, 0}};
  for (double v : {(double)NAN, (double)INFINITY, 1e300, 1e160}) { std::vector<P3> q = p; q[2].x = v; refused("the length of a curve with a point at " + num(v), "input", [&] { wireLength(splinePath(q, 3)); }); }
  refused("weights all but 0: the length does not settle", "budget", [&] { wireLength(splinePath(p, 3, false, {1, 1e-300, 1e-300, 1e-300, 1})); });
  refused("a polygon of too many sides", "budget", [&] { polygonPath(Frame(), 2000000000, 1); }); ok(polygonPath(Frame(), 100000, 1).size() == 100000, "a polygon of 100000 sides"); }

int main() {
  const int N = std::getenv("FBW_N") ? std::atoi(std::getenv("FBW_N")) : 300; g.seed(std::getenv("FBW_SEED") ? (unsigned)std::atoi(std::getenv("FBW_SEED")) : 1u);
  known(); through(N); corners(N); joined(N); taken(); ends(); std::printf("tests_fast_wire: %d checks, %d failed\n", g_n, g_bad); return g_bad ? 1 : 0; }
