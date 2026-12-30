// tests_fast_cap — flat faces inside curves and over the openings of a sheet (include/ek/fast/fb_cap.hpp, fb_cross.hpp).
//   FBC_N=n   random ones (default 300)   FBC_SEED=s
// The referees: areas and volumes by formula (shoelace, sectors, Pappus) and, for free forms, by a fine polygon; every solid is checked, written and read
// back; a sheet capped the other way round must give the same solid; what is wrong (crossing, not flat, not closed) has to be refused, by its kind.
#include "fast/fb_boolean.hpp"
#include "fast/fb_cap.hpp"
#include "fast/fb_split.hpp"
#include "fast/fb_step_open.hpp"
#include <array>
#include <cstdio>
#include <cstdlib>
#include <random>
using namespace fb;
static int g_n = 0, g_bad = 0;
static void ok(bool c, const std::string& w) { ++g_n; if (!c && ++g_bad < 60) std::printf("FAILED %s\n", w.c_str()); }
static std::string num(double v) { char b[40]; std::snprintf(b, sizeof b, "%.12g", v); return b; }
static void near(const std::string& w, double a, double b, double e) { ok(std::fabs(a - b) <= e * std::max(std::fabs(a), std::fabs(b)), w + ": " + num(a) + ", expected " + num(b)); }
template <class F> static void refused(const std::string& w, const std::string& kind, F f) { try { f(); ok(false, w + ": not refused"); } catch (const FastError& e) { ok(e.kind == kind, w + ": refused as " + e.kind + " (" + e.what() + ")"); } }
static std::mt19937 g;
static double U(double a, double b) { return a + (b - a) * (g() / 4294967296.0); }
static P3 any(double r) { const double x = U(-r, r), y = U(-r, r), z = U(-r, r); return {x, y, z}; }
static Solid without(Solid S, std::vector<int> faces) { std::sort(faces.rbegin(), faces.rend()); for (int f : faces) S.f.erase(S.f.begin() + f); ftidy::compact(S); return S; }
static Solid turned(Solid S) { for (Face& f : S.f) fcap::turn(f); return S; }
static std::vector<int> flats(const Solid& S) { std::vector<int> l; for (size_t i = 0; i < S.f.size(); ++i) if (S.f[i].s.kind == Surf::Plane) l.push_back((int)i); return l; }
static P3 at(const Strand& s, double k) { return s.c.eval(s.rev ? s.t1 - k * (s.t1 - s.t0) : s.t0 + k * (s.t1 - s.t0)); }

// a solid with some of its flat faces taken away, capped again: sound, the volume and the faces it had, whichever way the sheet looks; and through a file
static void again(const std::string& w, const Solid& S, const std::vector<int>& gone, double vol, double e = 1e-9, bool together = false) {
  CapOptions O; O.together = together;
  for (bool other : {false, true}) try { Solid s = without(S, gone); if (other) s = turned(s); CapReport R; const Solid c = capHoles(s, O, &R); std::string why; ok(fastCheck(c, &why), w + ": sound: " + why); near(w + ": volume", fastVolume(c), vol, e); ok(R.caps == (int)gone.size() && R.left == 0 && R.solids == 1 && c.f.size() == S.f.size(), w + ": as many faces as before: " + std::to_string(R.caps)); if (other) continue; near(w + ": area", fastArea(c), fastArea(S), e);
      const auto B = readStepFast(writeStepFast(c)); ok(B.size() == 1 && B[0].ok && std::fabs(B[0].volume - vol) <= std::max(e, 1e-9) * vol, w + ": through a file"); }
    catch (const std::exception& x) { ok(false, w + (other ? ", turned: " : ": ") + x.what()); } }

static void known() {
  const Frame F, T = frameZ({3, -2, 5}, {1, 2, 2}, {1, 0, 1});
  for (const Frame& f : {F, T}) {
    const Solid box = makeBox(f, 2, 3, 4); for (int i = 0; i < 6; ++i) again("a box without a side", box, {i}, 24); again("without two that meet not", box, {0, 1}, 24); again("without two others", box, {2, 4}, 24);
    for (bool seam : {false, true}) { again("a pipe", makeCylinder(f, 2, 5, seam), {0, 1}, 20 * PI); again("a cup", makeCylinder(f, 2, 5, seam), {1}, 20 * PI); again("a cone", makeCone(f, 3, 0, 4, seam), {0}, 12 * PI); again("a cut cone", makeCone(f, 3, 1, 2, seam), {0, 1}, PI * 2 / 3 * 13); }
    { const Solid t = fastBoolean(makeCylinder(f, 3, 5), makeCylinder({f.at(0, 0, -1), f.x, f.y, f.z}, 2, 9), Op::Difference); const auto l = flats(t); ok(l.size() == 2, "a tube has two ends"); again("a tube without one end: a ring", t, {l[0]}, 25 * PI); }
    { Solid b = fastBoolean(makeSphere(f, 5), makeBox({f.at(-9, -9, 3), f.x, f.y, f.z}, 18, 18, 9), Op::Difference); again("a ball cut open", b, flats(b), 500 * PI / 3 - PI * 4 * (15 - 2) / 3, 1e-8); }
    { const Solid h = fastBoolean(makeTorus(f, 5, 1), makeBox({f.at(-9, 0, -3), f.x, f.y, f.z}, 18, 9, 9), Op::Intersection); again("half a ring: both ends in one plane", h, flats(h), 5 * PI * PI, 1e-8); }
    { const Solid s = fastSweep1(splinePath({f.at(0, 0, 0), f.at(0, 0, 4), f.at(5, 0, 4), f.at(5, 0, 0), f.at(5, 0, -4), f.at(10, 0, -4), f.at(10, 0, 0)}), circlePath(f, 0.7), {}, nullptr, 0); again("a bent pipe", s, flats(s), fastVolume(s), 1e-9); }
    // two tubes, one in the other, tied by a ring at the bottom: the opening above is a ring, and one face
    { const Solid cup = fastBoolean(makeCylinder(f, 3, 5), makeCylinder({f.at(0, 0, 1), f.x, f.y, f.z}, 2, 9), Op::Difference); for (int i : flats(cup)) { const bool rim = cup.f[(size_t)i].rings.size() > 1; again("a cup with a thick wall", cup, {i}, 45 * PI - 16 * PI, 1e-9, rim); if (rim) { CapReport R; const Solid c = capHoles(without(cup, {i}), {}, &R); ok(R.solids == 2 && R.caps == 2, "or taken as the two parts it is"); near("both full", fastVolume(c), 45 * PI + 16 * PI, 1e-9); } } again("without its bottom and its inner floor", cup, [&] { std::vector<int> l; for (int i : flats(cup)) if (cup.f[(size_t)i].rings.size() == 1) l.push_back(i); return l; }(), 29 * PI); } }
  // four cells of a tray: the openings meet in corners and in one point
  { Solid tray = makeBox({0, 0, 0}, {4, 4, 1}); for (const P3& o : {P3{0.5, 0.5, 0.2}, P3{2, 2, 0.2}}) tray = fastBoolean(tray, makeBox(o, o + P3{1.4, 1.4, 5}), Op::Difference); near("a tray", fastVolume(tray), 16 - 2 * 1.96 * 0.8, 1e-9); again("a tray without its rim", tray, [&] { std::vector<int> l; for (int i : flats(tray)) if (tray.f[(size_t)i].rings.size() > 1) l.push_back(i); return l; }(), 16 - 2 * 1.96 * 0.8, 1e-9, true); }
  // walls of cells that share a corner post line: from one vertex two openings begin
  { Solid s; const double c[7][2] = {{0, 0}, {1, 0}, {1, 1}, {2, 1}, {2, 2}, {1, 2}, {0, 1}}; for (int k = 0; k < 2; ++k) for (const auto& q : c) s.v.push_back({{q[0], q[1], (double)k}, 0}); auto edge = [&](int a, int b) { for (size_t i = 0; i < s.e.size(); ++i) if ((s.e[i].v0 == a && s.e[i].v1 == b) || (s.e[i].v0 == b && s.e[i].v1 == a)) return Half{(int)i, s.e[i].v0 != a}; s.e.push_back(lineEdge(a, b, s.v[(size_t)a].p, s.v[(size_t)b].p)); return Half{(int)s.e.size() - 1, false}; };
    for (const auto& l : {std::vector<int>{0, 1, 2, 6}, std::vector<int>{2, 3, 4, 5}}) for (size_t i = 0; i < 4; ++i) { const int a = l[i], b = l[(i + 1) % 4]; Face q; q.s = planeSurf(s.v[(size_t)a].p, cross(s.v[(size_t)b].p - s.v[(size_t)a].p, {0, 0, 1}), s.v[(size_t)b].p - s.v[(size_t)a].p); q.rings = {Ring{{edge(a, b), edge(b, b + 7), edge(b + 7, a + 7), edge(a + 7, a)}, -1}}; s.f.push_back(q); }
    s.tol = 1e-7; bool said = false; try { capHoles(s); } catch (const FastError& e) { said = e.kind == "input" || e.kind == "check"; } ok(said, "four walls on one edge are no sheet"); } }

static void refusals() {
  const Frame F; refused("a closed box", "miss", [&] { capHoles(makeBox(F, 1, 1, 1)); }); refused("nothing", "input", [&] { capHoles(Solid()); });
  // an opening that is not flat
  { const Solid s = fastBoolean(makeCylinder(F, 2, 9), makeSphere(frameZ({1, 0, 9}, {0, 0, 1}), 3), Op::Difference); std::vector<int> b, all; for (size_t i = 0; i < s.f.size(); ++i) { if (s.f[i].s.kind == Surf::Sphere) b.push_back((int)i); if (s.f[i].s.kind != Surf::Cylinder) all.push_back((int)i); } refused("a bent opening", "flat", [&] { capHoles(without(s, b)); }); CapReport R; const Solid c = capHoles(without(s, all), {}, &R); ok(R.caps >= 1 && R.left == 1 && R.solids == 0, "the flat one is capped, the bent one stays: " + std::to_string(R.caps) + " " + std::to_string(R.left)); std::string why; CheckOptions o; o.sheet = true; ok(fastCheck(c, &why, o), "and it is sound: " + why); bool open = false; try { fcap::openings(c, fcap::partsOf(c)); open = !fcap::openings(c, fcap::partsOf(c)).empty(); } catch (...) {} ok(open, "and open"); }
  // a bottle whose neck is pushed in through the opening: the wall comes back through the cap
  { const Solid s = fastSweep1(circlePath(F, 0.001), linePath({{4, 0, 0}, {4, 0, 5}}), {}, nullptr, 0); (void)s; const Path wall = linePath({{4, 0, 0}, {5, 0, 3}, {2, 0, 3}, {2, 0, -1}, {1, 0, -1}}); const Solid r = fastSweep1({strandOf(circleCurve(F, 5), 0, TWO_PI)}, wall, {}, nullptr, 0); refused("a wall that comes through its own cap", "cross", [&] { capHoles(r); }); CapOptions o; o.cross = false; o.check = false; ok(capHoles(r, o).f.size() == r.f.size() + 2, "(it would have two caps)"); }
  { const Path ball = {strandOf(circleCurve(frameZ({3, 0, 0}, {0, -1, 0}, {1, 0, 0}), 2), -2, 2)}; const Solid r = fastSweep1({strandOf(circleCurve(F, 3), 0, TWO_PI)}, ball, {}, nullptr, 0); CapReport R; const Solid c = capHoles(r, {}, &R); ok(R.caps == 2 && fastCheck(c), "a belly: two caps that go through nothing"); }
  // two tubes that hang together: the caps lie over one another
  { Solid a = without(makeCylinder(F, 3, 5), {0, 1}); refused("two parts, one in the other, taken for one, looking the same way", "cross", [&] { CapOptions o; o.together = true; capHoles(fbool::Job().both(a, without(makeCylinder(F, 2, 5), {0, 1})), o); }); CapReport R; CapOptions o; o.together = true; const Solid t = capHoles(fbool::Job().both(a, turned(without(makeCylinder(F, 2, 5), {0, 1}))), o, &R); near("looking apart: a tube", fastVolume(t), 25 * PI, 1e-12); ok(R.caps == 2 && t.f.size() == 4 && fastCheck(t), "with two rings"); }
  { const Path eight = linePath({{0, 0, 0}, {4, 3, 0}, {4, 0, 0}, {0, 3, 0}}, true); refused("a bow tie", "input", [&] { planarSheets({eight}); }); refused("a lopsided bow tie", "cross", [&] { planarSheets({linePath({{0, 0, 0}, {4, 3, 0}, {4, 0, 0}, {0, 2, 0}}, true)}); }); }
  refused("an open curve", "unclosed", [&] { planarSheets({linePath({{0, 0, 0}, {1, 0, 0}, {1, 1, 0}})}); }); refused("a bent curve", "flat", [&] { planarSheets({linePath({{0, 0, 0}, {1, 0, 0}, {1, 1, 0.01}, {0, 1, 0}}, true)}); }); { CapOptions o; o.tol = 0.02; ok(planarSheets({linePath({{0, 0, 0}, {1, 0, 0}, {1, 1, 0.01}, {0, 1, 0}}, true)}, o).size() == 1, "flat enough, if one says so"); } refused("no curve", "input", [&] { planarSheets({}); }); refused("there and back", "input", [&] { planarSheets({linePath({{0, 0, 0}, {1, 0, 0}}, true)}); });
  { const Path hole = linePath({{0.5, 0.5, 0}, {1.5, 0.5, 0}, {1.5, 1.5, 0}, {0.5, 1.5, 0}}, true), other = linePath({{1, 1, 0}, {2, 1, 0}, {2, 2, 0}, {1, 2, 0}}, true); refused("two holes that cross", "cross", [&] { planarSheets({linePath({{0, 0, 0}, {3, 0, 0}, {3, 3, 0}, {0, 3, 0}}, true), hole, other}); }); const auto two = planarSheets({hole, other}); ok(two.size() == 2 && std::fabs(fastArea(two[0]) - 1) < 1e-12 && std::fabs(fastArea(two[1]) - 1) < 1e-12, "two that cross: a face each"); } }

static double polygon(const Path& p, const Frame& f, double* len = nullptr) { double c[2] = {0, 0}, l = 0; for (int k = 0; k < 2; ++k) { const int n = k ? 8000 : 4000; std::vector<P3> q; for (const Strand& s : p) for (int i = 0; i < n; ++i) q.push_back(f.local(at(s, (double)i / n))); for (size_t i = 0; i < q.size(); ++i) { const P3 &a = q[i], &b = q[(i + 1) % q.size()]; c[k] += 0.5 * (a.x * b.y - a.y * b.x); if (k) l += dist(a, b); } } if (len) *len = l; return std::fabs(c[1] + (c[1] - c[0]) / 3); }

static void flatFaces() {
  const Frame F, T = frameZ({3, -2, 5}, {1, 2, 2}, {1, 0, 1});
  for (const Frame& f : {F, T}) { const auto a = planarSheets({circlePath(f, 5)}); ok(a.size() == 1, "a disc"); near("its area", fastArea(a[0]), 25 * PI, 1e-12); ok(a[0].f[0].s.f.z.z > 0, "it looks up"); near("an ellipse", fastArea(planarSheets({ellipsePath(f, 5, 3)})[0]), 15 * PI, 1e-10);
    // nested: a face with two holes, one of them with an island that has a hole; the order given does not matter; the way each runs neither
    std::vector<Path> l{outlinePath(f, {{-9, -9}, {9, -9}, {9, 9}, {-9, 9}}), circlePath({f.at(-4, 0, 0), f.x, f.y, f.z}, 3), circlePath({f.at(5, 0, 0), f.x, f.y, f.z}, 2), circlePath({f.at(-4, 0, 0), f.x, f.y, f.z}, 2), circlePath({f.at(-4.5, 0, 0), f.x, f.y, f.z}, 1)};
    for (int i = 0; i < 12; ++i) { std::shuffle(l.begin(), l.end(), g); for (Path& p : l) if (g() % 2) p = fsweep::backwards(p); const auto s = planarSheets(l); std::vector<double> x; for (const Solid& q : s) { x.push_back(fastArea(q)); ok(q.f[0].s.f.z.z > 0, "it looks up"); } std::sort(x.begin(), x.end()); ok(s.size() == 2, "a plate and an island"); if (x.size() == 2) { near("the island", x[0], 3 * PI, 1e-10); near("the plate", x[1], 324 - 13 * PI, 1e-10); } }
    // other planes, one above the other
    { Path up = circlePath({f.at(0, 0, 1), f.x, f.y, f.z}, 2); const auto s = planarSheets({circlePath(f, 5), up}); ok(s.size() == 2, "two planes"); if (s.size() == 2) near("no hole of one another", fastArea(s[0]) + fastArea(s[1]), 29 * PI, 1e-10); }
    { const Path blob = splinePath({f.at(0, 0, 0), f.at(6, 0, 0), f.at(7, 5, 0), f.at(3, 2, 0), f.at(-1, 6, 0)}, 3, true); near("a blob", fastArea(planarSheets({blob})[0]), polygon(blob, f), 1e-9); }
    // a hole that touches the border in a point
    { const auto s = planarSheets({circlePath(f, 5), circlePath({f.at(3, 0, 0), f.x, f.y, f.z}, 1.9999)}); ok(s.size() == 1, "a hole close by the border"); near("its area", fastArea(s[0]), PI * (25 - 1.9999 * 1.9999), 1e-9); } } }

static void planes() {
  const Frame T = frameZ({3, -2, 5}, {1, 2, 2}, {1, 0, 1}); near("a rectangle", fastArea(planeSheet(T, 3, 4)), 12, 1e-14); std::string why; CheckOptions o; o.sheet = true; ok(fastCheck(planeSheet(T, 3, 4), &why, o), "it is sound: " + why); refused("no width", "input", [&] { planeSheet(T, 0, 1); });
  { std::vector<P3> p; for (int i = 0; i < 40; ++i) p.push_back(T.at(U(-5, 5), U(-2, 2), 0)); p.push_back(T.at(-5, -2, 0)); p.push_back(T.at(5, 2, 0)); p.push_back(T.at(-5, 2, 0)); p.push_back(T.at(5, -2, 0)); const Solid s = planeThrough(p); double off = 0; int in = 0; const Domain D = faceDomain(s, 0); for (const P3& q : p) { off = std::max(off, std::fabs(s.f[0].s.side(q))); in += D.where(q, 1e-7) >= 0; } ok(off < 1e-12 && in == (int)p.size(), "a plane through points holds them all: " + num(off)); ok(std::fabs(dot(s.f[0].s.f.z, T.z)) > 1 - 1e-12, "its normal"); }
  { std::vector<P3> p; for (int i = 0; i < 2000; ++i) p.push_back(T.at(U(-5, 5), U(-3, 3), i % 2 ? 0.1 : -0.1)); const P3 n = planeThrough(p).f[0].s.f.z; ok(std::fabs(dot(n, T.z)) > 1 - 1e-4, "the nearest plane of points beside it"); } refused("two points", "input", [] { planeThrough({{0, 0, 0}, {1, 0, 0}}); }); refused("points in a line", "input", [] { planeThrough({{0, 0, 0}, {1, 1, 1}, {2, 2, 2}, {5, 5, 5}}); });
  { const Solid b = makeBox({1, 2, 3}, {5, 8, 6}); const Solid c = planeAcross(boxOf(b), {2, 2, 3}, {4, 8, 3}, {0, 0, 1}); const auto P = fastSplit(b, c); ok(P.size() == 2, "a plane across a box cuts it"); if (P.size() == 2) { near("in the parts one expects", std::min(fastVolume(P[0].s), fastVolume(P[1].s)), 6 * 3 * (1 + 3) * 0.5, 1e-9); } refused("a line straight up", "input", [&] { planeAcross(boxOf(b), {0, 0, 0}, {0, 0, 3}, {0, 0, 1}); }); } }

// pipes along free curves, of round, flat and free sections: the ends taken off and put on again
static void pipes(int N) {
  int solved = 0; for (int i = 0; i < N; ++i) { const double k = std::pow(10, U(-3, 4)); const Frame f = frameZ(any(20) * k, any(1), any(1)); std::vector<P3> r{f.o}; for (int j = 0; j < 4; ++j) r.push_back(r.back() + f.at(U(-3, 3) * k, U(-3, 3) * k, U(3, 6) * k) - f.o); const Path rail = i % 2 ? splinePath(r) : linePath(r); const P3 w = fsweep::way(rail[0], false); const Frame h = frameZ(f.o, w); const Path sec = i % 3 == 0 ? circlePath(h, 0.5 * k) : i % 3 == 1 ? ellipsePath(h, 0.7 * k, 0.4 * k) : splinePath({h.at(-0.6 * k, 0, 0), h.at(0, -0.5 * k, 0), h.at(0.7 * k, 0, 0), h.at(0.1 * k, 0.6 * k, 0)}, 3, true);
    Solid s; try { s = fastSweep1(rail, sec, {}, nullptr, 0); } catch (const FastError&) { continue; } ++solved; std::vector<int> l; for (int j : flats(s)) if (dist(s.f[(size_t)j].s.f.o, f.o) < 2 * k || dist(s.f[(size_t)j].s.f.o, r.back()) < 2 * k) l.push_back(j); if (l.size() != 2) continue; again("pipe " + std::to_string(i), s, l, fastVolume(s), 1e-9); }
  ok(solved > N / 2, "most of the pipes could be made: " + std::to_string(solved)); }

static void chance(int N) {
  int solved = 0; for (int i = 0; i < N; ++i) { const double k = std::pow(10, U(-3, 4)); const Frame f = frameZ(any(i % 3 ? 10 : 1e3) * k, any(1), any(1)); const std::string w = "chance " + std::to_string(i) + " (" + num(k) + ")"; auto shape = [&](double cx, double cy, double r0, double r1, double& area, double& len) { std::vector<std::array<double, 2>> c; std::vector<double> b; const int n = (r0 > 5 ? 5 : 3) + (int)(g() % 5); for (int j = 0; j < n; ++j) { const double a = TWO_PI * (j + U(0.2, 0.8)) / n, r = U(r0, r1) * k; c.push_back({cx * k + r * std::cos(a), cy * k + r * std::sin(a)}); b.push_back(g() % 2 ? 0 : U(0.02, 0.2)); } area = len = 0;
        for (int j = 0; j < n; ++j) { const auto &p = c[(size_t)j], &q = c[(size_t)((j + 1) % n)]; const double L = std::hypot(q[0] - p[0], q[1] - p[1]), t = 4 * std::atan(b[(size_t)j]); area += 0.5 * (p[0] * q[1] - p[1] * q[0]); if (t > 0) { const double r = L / 2 / std::sin(t / 2); area += 0.5 * r * r * (t - std::sin(t)); len += r * t; } else len += L; } return outlinePath(f, c, b); };
    double a0, l0, a1, l1, a2, l2; const Path out = shape(0, 0, 9, 12, a0, l0), in = shape(-2.2, 0, 1, 1.6, a1, l1), in2 = shape(2.2, 0, 1, 1.6, a2, l2); const double e = std::max(1e-9, 1e-13 * norm(f.o) / k), h = U(0.2, 5) * k;
    try { std::vector<Path> l{in, out, in2}; const auto s = planarSheets(l); ok(s.size() == 1, w + ": one plate"); if (s.size() != 1) continue; near(w + ": its area", fastArea(s[0]), a0 - a1 - a2, e); std::vector<Path> rim = rimWires(s[0]); double r = 0; for (const Path& p : rim) r += wireLength(p); ok(rim.size() == 3, w + ": three borders"); near(w + ": how long", r, l0 + l1 + l2, e);
      // walls over the three, those of the holes turned: capped together, a plate with two holes
      const Path up = linePath({f.o, f.at(0, 0, h)}); auto wall = [&](const Path& p) { Solid q = fastSweep1(up, p, {}, nullptr, 0); return without(q, [&] { std::vector<int> z; for (int j : flats(q)) if (std::fabs(dot(q.f[(size_t)j].s.f.z, f.z)) > 0.999) z.push_back(j); return z; }()); }; Solid all = fbool::Job().both(fbool::Job().both(wall(out), turned(wall(in))), turned(wall(in2))); all.tol = 1e-7 * k; if (g() % 2) all = turned(all); CapOptions o; o.together = true; CapReport R; const Solid c = capHoles(all, o, &R); ok(R.caps == 2 && R.solids == 1 && R.left == 0, w + ": two caps"); near(w + ": volume", fastVolume(c), (a0 - a1 - a2) * h, e); std::string why; ok(fastCheck(c, &why), w + ": sound: " + why); ++solved;
      if (i % 5 == 0) { const Solid d = fastBoolean(c, makeSphere(frameZ(f.at(6.5 * k, 0, h), f.z), 0.8 * k), Op::Difference), x = fastBoolean(c, makeSphere(frameZ(f.at(6.5 * k, 0, h), f.z), 0.8 * k), Op::Intersection); near(w + ": used in a Boolean", fastVolume(d) + fastVolume(x), fastVolume(c), 1e-8); } }
    catch (const std::exception& x) { ok(false, w + ": " + x.what()); } }
  ok(solved == N, "all of them solved: " + std::to_string(solved)); }

// an outline that goes out and home the same way: whichever way the spike goes, wherever it stands and starts, it is refused, and without it all is well.
// The judge of what is right: the area of the corners by formula
static void spikes(int N) {
  std::mt19937 r(4711); auto R = [&](double a, double b) { return a + (b - a) * (r() / 4294967296.0); }; for (int i = 0; i < N; ++i) {
    const int n = 3 + i % 6; const double k = i % 5 == 0 ? 1e-3 : i % 5 == 1 ? 1e3 : 1; std::vector<std::array<double, 2>> c; for (int j = 0; j < n; ++j) { const double t = TWO_PI * (j + R(0, 0.4)) / n, d = R(4, 9) * k; c.push_back({d * std::cos(t), d * std::sin(t)}); } const Frame f = frameZ({R(-9, 9) * k, R(-9, 9) * k, R(-9, 9) * k}, unit({R(-1, 1), R(-1, 1), R(0.2, 1)}));
    double area = 0; for (int j = 0; j < n; ++j) { const auto &a = c[(size_t)j], &b = c[(size_t)((j + 1) % n)]; area += 0.5 * (a[0] * b[1] - a[1] * b[0]); } const std::string w = "spike " + std::to_string(i);
    std::vector<std::array<double, 2>> l; const int at = (int)(r() % (size_t)n), legs = 1 + i % 3; const bool corner = i % 4 == 0; for (int j = 0; j < n; ++j) { l.push_back(c[(size_t)j]); if (j != at) continue; const auto &a = c[(size_t)j], &b = c[(size_t)((j + 1) % n)]; const double s = R(0.1, 0.9); const std::array<double, 2> o = corner ? a : std::array<double, 2>{a[0] + s * (b[0] - a[0]), a[1] + s * (b[1] - a[1])}; if (!corner) l.push_back(o); std::vector<std::array<double, 2>> out; for (int q = 0; q < legs; ++q) out.push_back({R(-9, 9) * k, R(-9, 9) * k}); l.insert(l.end(), out.begin(), out.end()); for (int q = legs - 2; q >= 0; --q) l.push_back(out[(size_t)q]); l.push_back(o); }
    std::rotate(l.begin(), l.begin() + (long long)(r() % l.size()), l.end()); if (r() % 2) std::reverse(l.begin(), l.end()); auto path = [&](const std::vector<std::array<double, 2>>& q) { std::vector<P3> p; for (const auto& x : q) p.push_back(f.at(x[0], x[1], 0)); return linePath(p, true); }; const Path good = path(c), bad = path(l);
    // a slit all but shut is no spike: down to a few times the tolerance of the solid (1e-7 of the size) it is made, with both its walls
    if (i % 3 == 0) for (double s : {1e-3, 1e-5, 3e-6}) { const double q = s * k; try { ok(planarSheets({linePath({f.at(0, 0, 0), f.at(0.5 * k, 0, 0), f.at(0.5 * k, 0.6 * k, 0), f.at(0.5 * k + q, 0.6 * k, 0), f.at(0.5 * k + q, 0, 0), f.at(k, 0, 0), f.at(k, 0.7 * k, 0), f.at(0, 0.7 * k, 0)}, true)})[0].e.size() == 8, w + ": a slit " + num(s) + " wide"); const double z = 3e-7 * k; ok(planarSheets({linePath({f.at(0, 0, 0), f.at(0.5 * k, 0, 0), f.at(0.5 * k + 0.5 * z, 0.6 * k, 0), f.at(0.5 * k + z, 0, 0), f.at(k, 0, 0), f.at(k, 0.7 * k, 0), f.at(0, 0.7 * k, 0)}, true)})[0].e.size() == 7, w + ": a wedge open by three tolerances"); } catch (const FastError& e) { ok(false, w + ": a slit " + num(s) + " wide: " + e.what()); } }
    try { const auto s = planarSheets({good}); ok(s.size() == 1 && std::fabs(fastArea(s[0]) / area - 1) < 1e-9, w + ": without it, the area"); } catch (const FastError& e) { ok(false, w + ": without it: " + e.what()); } refused(w, "doubled", [&] { planarSheets({bad}); });
  } }

int main() {
  const char* e = std::getenv("FBC_N"); const int N = e ? std::atoi(e) : 300; e = std::getenv("FBC_SEED"); g.seed(e ? (unsigned)std::atoi(e) : 1u);
  known(); refusals(); spikes(N); flatFaces(); planes(); pipes(N / 4); chance(N); std::printf("tests_fast_cap: %d checks, %d failed\n", g_n, g_bad); return g_bad ? 1 : 0; }
