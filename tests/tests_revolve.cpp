// tests_fast_revolve — profiles turned round an axis, touching it or not (include/ek/fast/fb_revolve.hpp), and the simple solids of fb_prim.hpp.
//   FBR_N=n   random ones of each kind (default 150)   FBR_SEED=s
// The referees: volumes by formula; for any profile the integral of r^2 dz / 2 over a fine polyline of it, times the angle (Pappus), for a rail times twice the area
// the rail goes over; what a cut leaves of an ellipsoid, by formula; both parts of a cut together; the file and back.
#include "fast/fb_entry.hpp"
#include "fast/fb_prim.hpp"
#include <cstdio>
#include <cstdlib>
#include <random>
using namespace fb;
static int g_n = 0, g_bad = 0;
static bool ok(bool c, const std::string& w) { ++g_n; if (!c && ++g_bad < 60) std::printf("FAILED %s\n", w.c_str()); return c; }
static std::string num(double v) { char b[40]; std::snprintf(b, sizeof b, "%.12g", v); return b; }
static void near(const std::string& w, double a, double b, double e) { ok(std::fabs(a - b) <= e * std::fabs(b), w + ": " + num(a) + ", expected " + num(b)); }
template <class F> static void refused(const std::string& w, const std::string& kind, F f) { try { f(); ok(false, w + ": not refused"); } catch (const FastError& e) { ok(e.kind == kind, w + ": refused as " + e.kind + " (" + e.what() + ")"); } }
static std::mt19937 g;
static double U(double a, double b) { return a + (b - a) * (g() / 4294967296.0); }
static P3 any(double r) { const double x = U(-r, r), y = U(-r, r), z = U(-r, r); return {x, y, z}; }
static Frame some(double far) { const P3 o = any(far), z = any(1) + P3{0, 0, 1.2}, x = any(1); return frameZ(o, z, x); }
static bool sound(const std::string& w, const Solid& S) { std::string why; return ok(fastCheck(S, &why), w + ": " + why); }
static Solid back(const Solid& S) { Solid T = S; T.unitInMetres = 0.001; T.unit = "millimetre"; const std::vector<Solid> r = solidsOfStepFast(writeStepFast(T)); if (r.size() != 1) throw FastError("back", std::to_string(r.size()) + " solids are read back"); return r[0]; }

static void known() {
  const Frame F; const P3 O, Z{0, 0, 1}; auto vol = [&](const std::string& w, const Solid& S, double v, size_t faces, double e = 1e-12) { sound(w, S); near(w, fastVolume(S), v, e); ok(S.f.size() == faces, w + ": " + std::to_string(S.f.size()) + " faces"); near(w + ", from its file", fastVolume(back(S)), v, 1e-7); };
  auto L = [](std::vector<P3> p, bool c = false) { return linePath(p, c); };
  vol("a tube", makeTube(F, 10, 7, 20), PI * 51 * 20, 4); for (int n : {3, 4, 5, 6, 12, 100}) { const double a = 0.5 * n * std::sin(TWO_PI / n) * 9; vol("a pyramid", makePyramid(F, n, 3, 0, 4), a * 4 / 3, (size_t)n + 1); vol("a cut pyramid", makePyramid(F, n, 3, 1.5, 4), a * 4 / 3 * 1.75, (size_t)n + 2); vol("a pyramid on its head", makePyramid(F, n, 1.5, 3, 4), a * 4 / 3 * 1.75, (size_t)n + 2); }
  vol("an ellipsoid", makeEllipsoid(F, 3, 2, 1), 8 * PI, 1, 1e-8); vol("a ball of three radii", makeEllipsoid(F, 2, 2, 2), 32 * PI / 3, 1); vol("two radii", makeEllipsoid(F, 2, 5, 2), 80 * PI / 3, 1, 1e-8); vol("a needle", makeEllipsoid(F, 100, 1, 1), 400 * PI / 3, 1, 1e-6); vol("a paraboloid", makeParaboloid(F, 1, 4), 32 * PI, 2); ok(makeParaboloid(F, 1, 4, false).f.size() == 1, "a paraboloid without a lid");
  const std::vector<P3> tri{{0, 0, 0}, {3, 0, 0}, {0, 0, 4}}; vol("a cone", fastRevolve(L(tri), O, Z), 12 * PI, 2); vol("its profile closed", fastRevolve(L(tri, true), O, Z), 12 * PI, 2); vol("the other way", fastRevolve(L({tri[2], tri[1], tri[0]}), O, Z), 12 * PI, 2); vol("round the axis upside down", fastRevolve(L(tri), {0, 0, 7}, {0, 0, -5}), 12 * PI, 2);
  for (double a : {0.1, 1.0, 3.0, PI, 5.0, 6.2, -0.7, -4.0}) vol("a part of a cone, " + num(a), fastRevolve(L(tri, true), O, Z, a), 6 * std::fabs(a), 4);
  const Frame up{{0, 0, 0}, {0, 0, -1}, {1, 0, 0}, {0, 1, 0}}; const Solid ball = fastRevolve(arcPath(up, 2, 0, PI), O, Z); vol("a ball", ball, 32 * PI / 3, 1); ok(ball.f[0].s.kind == Surf::Sphere, "a ball is a ball"); vol("a slice of a ball", fastRevolve(closeWire(arcPath(up, 2, 0, PI)), O, Z, 1), 16.0 / 3, 3);
  { Path p = arcPath(up, 2, 0, 1); p.push_back(L({fsweep::last(p[0]), {0, 0, -2 * std::cos(1.0)}})[0]); const double h = 2 - 2 * std::cos(1.0); vol("a cap of a ball", fastRevolve(p, O, Z), PI * h * h * (6 - h) / 3, 2); }
  const std::vector<P3> C{{0, 0, 0}, {5, 0, 0}, {5, 0, 5}, {0, 0, 5}, {0, 0, 4}, {4, 0, 4}, {4, 0, 1}, {0, 0, 1}}; vol("a tin with a hollow", fastRevolve(L(C, true), O, Z), PI * (125 - 48), 6); vol("a part of it", fastRevolve(L(C, true), O, Z, 2), 77, 8);
  vol("a wedge that touches the axis in a point", fastRevolve(L({{0, 0, 0}, {3, 0, 1}, {3, 0, -1}}, true), O, Z, 1), 6, 5); vol("a ring", fastRevolve(circlePath(frameZ({5, 0, 0}, {0, 1, 0}), 2), O, Z), 40 * PI * PI, 1); vol("a part of a ring", fastRevolve(circlePath(frameZ({5, 0, 0}, {0, 1, 0}), 2), O, Z, 1), 20 * PI, 3);
  vol("two pieces on the axis", fastRevolve(L({{0, 0, 0}, {3, 0, 0}, {3, 0, 4}, {0, 0, 4}, {0, 0, 1}}, true), O, Z), 36 * PI, 3); vol("a part of it", fastRevolve(L({{0, 0, 0}, {3, 0, 0}, {3, 0, 4}, {0, 0, 4}, {0, 0, 1}}, true), O, Z, 1), 18, 5); vol("an open one that begins along the axis", fastRevolve(L({{0, 0, -5}, {0, 0, 0}, {3, 0, 0}, {0, 0, 4}, {0, 0, 9}}), O, Z), 12 * PI, 2);
  ok(rimWires(fastRevolve(L({{3, 0, 0}, {0, 0, 4}}), O, Z)).size() == 1, "an open one gives a sheet"); ok(rimWires(fastRevolve(L({{3, 0, 0}, {2, 0, 4}}), O, Z)).size() == 2, "with two rims"); ok(rimWires(fastRevolve(L(tri), O, Z, 1)).size() == 1, "an open one turned a part of the way is a sheet");
  { const Path sk = circlePath(frameZ({9, 0, 0}, {0.6, 1, 0.3}), 2); vol("a circle that leans, turned", fastRevolve(sk, O, Z, 1), PI * 4 / std::sqrt(1.45) * 9, 3, 1e-7); }
  // along a rail
  vol("a cone over an ellipse", fastRailRevolve(L(tri), ellipsePath(F, 3, 2), O, Z), 8 * PI, 2); vol("over a square", fastRailRevolve(L(tri), L({{3, 3, 0}, {-3, 3, 0}, {-3, -3, 0}, {3, -3, 0}}, true), O, Z), 48, 8); vol("over a circle", fastRailRevolve(L(tri), circlePath(F, 3), O, Z), 12 * PI, 2); vol("along an open rail", fastRailRevolve(L(tri, true), L({{3, 0, 0}, {0, 3, 0}, {-3, 0, 0}}), O, Z), 12, 6); vol("the rail the other way round", fastRailRevolve(L(tri), fsweep::backwards(ellipsePath(F, 3, 2)), O, Z), 8 * PI, 2);
  { std::vector<P3> w; for (int i = 0; i < 12; ++i) w.push_back({6 * std::cos(TWO_PI * i / 12), 4 * std::sin(TWO_PI * i / 12), 3 + 0.5 * std::cos(2 * TWO_PI * i / 12)}); RevolveOptions q; q.scaleHeight = true; const Path rail = interpPath(w, true); const Solid S = fastRailRevolve(splinePath({{0, 0, 5}, {4, 0, 5}, {6, 0, 3.5}}), rail, O, Z, q), M = fastRailRevolve(splinePath({{3, 0, 5}, {4, 0, 5}, {6, 0, 3.5}}), rail, O, Z); double e = 0, m = 0; for (int i = 0; i < 100; ++i) { const P3 p = rail[0].c.eval(rail[0].t0 + (rail[0].t1 - rail[0].t0) * i / 100); for (const auto& s : {&S, &M}) { double d = 1e300; for (const Edge& k : s->e) { double x; closestOnCurve(k.c, k.t0, k.t1, p, &x); d = std::min(d, x); } (s == &S ? e : m) = std::max(s == &S ? e : m, d); } } ok(e < 1e-9 && m < 1e-9, "a rail that rises and falls is an edge: " + num(e) + " " + num(m)); }
  // refused
  refused("across the axis", "axis", [&] { fastRevolve(L({{-1, 0, 0}, {3, 0, 1}, {3, 0, -1}}, true), O, Z); }); refused("a point on the axis", "axis", [&] { fastRevolve(L({{0, 0, 0}, {3, 0, 1}, {3, 0, -1}}, true), O, Z); }); refused("a circle on the axis", "axis", [&] { fastRevolve(circlePath(frameZ({2, 0, 0}, {0, 1, 0}), 2), O, Z); }); refused("on the axis", "axis", [&] { fastRevolve(L({{0, 0, 0}, {0, 0, 3}}), O, Z); }); refused("an open one that comes back to the axis", "axis", [&] { fastRevolve(L({{3, 0, 0}, {0, 0, 2}, {3, 0, 4}}), O, Z); });
  refused("a bow", "cross", [&] { fastRevolve(L({{1, 0, 0}, {3, 0, 2}, {3, 0, 0}, {1, 0, 2}}, true), O, Z); }); refused("one that touches itself", "cross", [&] { fastRevolve(L({{1, 0, 0}, {5, 0, 0}, {5, 0, 4}, {3, 0, 0}, {1, 0, 4}}, true), O, Z); }); refused("no angle", "input", [&] { fastRevolve(L(tri), O, Z, 0); }); refused("too far", "input", [&] { fastRevolve(L(tri), O, Z, 7); }); refused("no axis", "input", [&] { fastRevolve(L(tri), O, {}); }); refused("no profile", "input", [&] { fastRevolve({}, O, Z); });
  refused("a rail beside the axis", "rails", [&] { fastRailRevolve(L(tri), circlePath(frameZ({9, 0, 0}, Z), 3), O, Z); }); refused("a rail through the axis", "rails", [&] { fastRailRevolve(L(tri), L({{3, 0, 0}, {-3, 0, 0}}), O, Z); }); refused("a rail that turns back", "rails", [&] { fastRailRevolve(L(tri), L({{3, 0, 0}, {0, 3, 0}, {2, 2, 0}}), O, Z); }); refused("a rail elsewhere", "rails", [&] { fastRailRevolve(L(tri), L({{0, 3, 0}, {-3, 0, 0}}), O, Z); }); refused("a rail that rises, and a profile on the axis", "axis", [&] { fastRailRevolve(L(tri), L({{3, 0, 0}, {0, 3, 1}, {-3, 0, 0}}), O, Z); });
  refused("a tube with a hole too wide", "input", [&] { makeTube(F, 3, 3, 1); }); refused("a pyramid of two sides", "input", [&] { makePyramid(F, 2, 3, 0, 1); }); refused("a flat ellipsoid", "input", [&] { makeEllipsoid(F, 3, 0, 1); }); refused("a paraboloid of no focus", "input", [&] { makeParaboloid(F, 0, 1); }); }

// a random profile beside the axis (x: distance, z: height): what it is made of, whether it is closed, how it stands on the axis
struct Prof { Path p; bool solid; std::string name; };
static Prof profile(const Frame& f, double s, int kind) {
  auto P = [&](double x, double z) { return f.at(s * x, 0, s * z); }; Prof r; const int style = (int)(g() % 3); const bool touch = kind % 2 == 0; r.solid = true;
  if (kind % 5 == 4) {  // an arc or an ellipse beside the axis
    const double a = U(0.3, 1.5), x = a + U(0.05, 3); Frame q = frameZ(P(x, U(-2, 2)), f.y, f.x); r.p = g() % 2 ? circlePath(q, s * a) : ellipsePath(q, s * a, s * U(0.2, 3)); r.name = "round"; return r; }
  // heights that rise, distances as they come: no such profile crosses itself
  const int n = 2 + (int)(g() % 5); std::vector<P3> l; double z = U(-2, 0); if (touch) l.push_back(P(0, z)); for (int i = 0; i < n; ++i) { if (i || !touch || g() % 2) z += U(0.2, 1); l.push_back(P(U(0.6, 3), z)); } if (touch) { if (g() % 2) z += U(0.2, 1); l.push_back(P(0, z)); }
  if (style == 0) r.p = linePath(l); else if (style == 1) { r.p = splinePath(l, 2 + (int)(g() % 2)); } else { std::vector<P3> m(l.begin() + (touch ? 1 : 0), l.end() - (touch ? 1 : 0)); r.p = m.size() > 1 ? splinePath(m) : Path{}; if (touch) { Path q = linePath({l[0], m[0]}); q.insert(q.end(), r.p.begin(), r.p.end()); q.push_back(linePath({m.back(), l.back()})[0]); r.p = q; } }
  r.name = std::string(style == 0 ? "lines" : style == 1 ? "a spline" : "both") + (touch ? " on the axis" : ""); if (!touch) { const P3 a = fsweep::first(r.p[0]), b = fsweep::last(r.p.back()); const double x0 = f.local(a).x / s, x1 = f.local(b).x / s, za = f.local(a).z / s, zb = f.local(b).z / s; const double in = 0.02; (void)x0; (void)x1; for (const Strand& k : linePath({b, P(in, zb), P(in, za), a})) r.p.push_back(k); } return r; }
static double pappus(const Path& p, const Frame& f, bool closed) {  // the integral of r^2 / 2 dz
  double v = 0; P3 a = f.local(fsweep::first(p[0])); const P3 a0 = a; auto add = [&](const P3& b) { const double x = std::hypot(a.x, a.y), y = std::hypot(b.x, b.y); v += (x * x + x * y + y * y) * (b.z - a.z) / 6; a = b; }; for (const Strand& s : p) { const int n = s.c.kind == Curve::Line ? 1 : 20000; for (int i = 1; i <= n; ++i) add(f.local(s.c.eval(s.rev ? s.t1 - (s.t1 - s.t0) * i / n : s.t0 + (s.t1 - s.t0) * i / n))); } if (closed) add(a0); return std::fabs(v); }

static void chance(int N) {
  int cuts = 0; for (int i = 0; i < N; ++i) {
    const double s = i % 7 == 5 ? 1e-3 : i % 7 == 6 ? 1e4 : 1; const Frame f = some(s * (i % 3 == 2 ? 200 : 5)); const int kind = (int)(g() % 20); const Prof p = profile(f, s, kind); const bool part = g() % 3 == 0; const double a = part ? U(0.1, 6.1) * (g() % 2 ? 1 : -1) : TWO_PI; const std::string w = "chance " + std::to_string(i) + ", " + p.name + (part ? ", a part" : "");
    const bool touch = p.name.find("axis") != std::string::npos; Path pr = p.p; if (part && touch) pr = closeWire(pr); if (g() % 2) pr = fsweep::backwards(pr); Solid S;
    try { S = fastRevolve(pr, f.at(0, 0, s * U(-9, 9)), g() % 2 ? f.z : f.z * -1, a); } catch (const FastError& e) { ok(false, w + ": " + e.kind + ", " + e.what()); continue; }
    const double want = pappus(p.p, f, !touch) * std::fabs(a), v = fastVolume(S); near(w, v, want, 2e-7); try { near(w + ", from its file", fastVolume(back(S)), v * (S.unitInMetres > 0 ? 1 : 1), 1e-6); } catch (const FastError& e) { ok(s != 1, w + ", the file: " + e.what()); }
    if (i % 2) continue;  // cut by a box or a rod that goes through it
    const Box b = boxOf(S); const P3 c = b.lo + (b.hi - b.lo) * U(0.3, 0.7); const double z = b.size(); Frame q = frameZ(c, any(1) + P3{0, 0, 1.2}, any(1)); const Solid T = g() % 2 ? makeBox(q, z, z, z) : makeCylinder(q, U(0.05, 0.3) * z, z); try { const Solid d = fastBoolean(S, T, Op::Difference), k = fastBoolean(S, T, Op::Intersection); const double x = fastVolume(d) + fastVolume(k); near(w + ", both parts of a cut", x, v, 1e-6); sound(w + ", cut", d); ++cuts; } catch (const FastError& e) { if (e.kind != "empty" && e.kind != "near") ok(false, w + ", cut: " + e.kind + ", " + e.what()); } }
  ok(cuts > N / 3, "cuts: " + std::to_string(cuts) + " of " + std::to_string(N / 2)); }

static void rails(int N) {
  for (int i = 0; i < N; ++i) {
    const Frame f = some(5); const Prof p = profile(f, 1, (int)(g() % 20)); const bool touch = p.name.find("axis") != std::string::npos; const size_t n = 4 + g() % 6; std::vector<P3> l; const double h = U(-3, 3), r0 = U(1, 4); for (size_t k = 0; k < n; ++k) { const double a = TWO_PI * ((double)k + (k ? U(-0.2, 0.2) : 0)) / (double)n, r = k ? r0 * U(0.85, 1.15) : r0; l.push_back(f.at(r * std::cos(a), r * std::sin(a), h)); }
    const int kind = (int)(g() % 3); const bool shut = g() % 3 != 0; const Path rail = kind == 0 ? linePath(l, shut) : interpPath(l, shut); const std::string w = "rail " + std::to_string(i) + ", " + p.name + (shut ? ", closed" : ", open"); double area = 0; for (const Strand& s : rail) { const int m = s.c.kind == Curve::Line ? 1 : 40000; P3 a = f.local(s.c.eval(s.t0)); for (int k = 1; k <= m; ++k) { const P3 b = f.local(s.c.eval(s.t0 + (s.t1 - s.t0) * k / m)); area += 0.5 * (a.x * b.y - a.y * b.x); a = b; } }
    Path pr = p.p; if (!shut && touch) pr = closeWire(pr); try { const Solid S = fastRailRevolve(pr, g() % 2 ? rail : fsweep::backwards(rail), f.o, f.z); const double v = fastVolume(S); near(w, v, pappus(p.p, f, !touch) * 2 * std::fabs(area) / (r0 * r0), 3e-7); near(w + ", from its file", fastVolume(back(S)), v, 1e-6); } catch (const FastError& e) { ok(false, w + ": " + e.kind + ", " + e.what()); } } }

static void eggs(int N) {  // an ellipsoid cut by a plane: the ball it is made of, cut at the same share
  for (int i = 0; i < N; ++i) { const Frame f = some(5); const double a = U(0.5, 4), b = U(0.5, 4), c = U(0.5, 4), all = 4 * PI * a * b * c / 3; const Solid S = makeEllipsoid(f, a, b, c); const std::string w = "ellipsoid " + std::to_string(i); sound(w, S); near(w, fastVolume(S), all, 1e-8);
    const P3 n = unit(any(1) + P3{0, 0.1, 0}), nl = {dot(n, f.x), dot(n, f.y), dot(n, f.z)}; const double sup = norm(P3{a * nl.x, b * nl.y, c * nl.z}), t = U(-0.95, 0.95), h = 1 - t; const Frame q = frameZ(f.o + n * (t * sup), n, any(1)); Frame k = q; k.o = q.at(-20, -20, 0); try { const Solid d = fastBoolean(S, makeBox(k, 40, 40, 40), Op::Intersection); near(w + ", what is above a plane", fastVolume(d), all * h * h * (3 - h) / 4, 1e-6); sound(w + ", cut", d); } catch (const FastError& e) { ok(false, w + ", cut: " + e.kind + ", " + e.what()); } } }

// (2026-12-25) the samples of the profile crowd towards the ends of each piece; two of them a few places apart were counted as the profile touching itself:
// a circle far from the axis, a narrow strip, a strip at a corner. The volume by Pappus: 2 pi times the distance of the middle times the area
static void crowded() {
  auto solve = [](const std::string& w, const Path& p, double want) { try { const Solid S = fastRevolve(p, {0, 0, 0}, {0, 0, 1}); sound(w, S); near(w, fastVolume(S), want, 1e-9); } catch (const FastError& e) { ok(false, w + ": refused " + e.kind + " " + e.what()); } };
  for (double R : {1e3, 1e4, 1e6}) solve("a circle " + num(R) + " from the axis", circlePath(frameZ({R, 0, 0}, {0, 1, 0}), 1), TWO_PI * R * PI);
  for (double w : {1e-3, 1e-4, 1e-5}) solve("a strip " + num(w) + " wide", linePath({{3, 0, -1}, {3 + w, 0, -1}, {3 + w, 0, 1}, {3, 0, 1}}, true), TWO_PI * (3 + w / 2) * 2 * w);
  solve("an L far out", linePath({{500, 0, 0}, {502, 0, 0}, {502, 0, 1e-3}, {500.001, 0, 1e-3}, {500.001, 0, 2}, {500, 0, 2}}, true), TWO_PI * (2 * 1e-3 * 501 + 1e-3 * (2 - 1e-3) * 500.0005));
  // what touches itself is still refused: a strip folded back on itself to within the tolerance
  try { fastRevolve(linePath({{3, 0, 0}, {4, 0, 0}, {4, 0, 1}, {3, 0, 1}, {3, 0, 0.5 + 1e-9}, {3.9, 0, 0.5 + 1e-9}, {3.9, 0, 0.5}, {3, 0, 0.5}}, true), {0, 0, 0}, {0, 0, 1}); ok(false, "a profile that touches itself is refused"); } catch (const FastError& e) { ok(e.kind == "cross", std::string("a profile that touches itself: ") + e.kind); }
}
int main() {
  const int N = std::getenv("FBR_N") ? std::atoi(std::getenv("FBR_N")) : 150; g.seed(std::getenv("FBR_SEED") ? (unsigned)std::atoi(std::getenv("FBR_SEED")) : 1u);
  known(); crowded(); chance(N); rails(N); eggs(N); std::printf("tests_fast_revolve: %d checks, %d failed\n", g_n, g_bad); return g_bad ? 1 : 0; }
