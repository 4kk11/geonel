// tests_infill — a solid with a gyroid inside (include/geonel/infill.hpp).
//   FBI_N=n   random ones (default 12, of those with regions 6)   FBI_SEED=s   FBI_ONLY=kacrpq   only these parts (known, awkward, carried, random, regions, random regions)
// The referees do not use the header: how deep a point lies is a formula for each of the solids here (ball, box, drilled box), how far it is from the gyroid is found by this test's own search
// (the foot of the perpendicular, from several starts), and whether a point is in the material of the triangles is told by counting along a ray. Near the border of the material the two may
// differ by what the grid allows; anywhere else they may not.
#include "geonel/infill.hpp"
#include "geonel/make.hpp"
#include "geonel/volume.hpp"
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <random>
using namespace geonel;
static int g_n = 0, g_bad = 0;
static void ok(bool c, const std::string& w) { ++g_n; if (!c && ++g_bad < 60) std::printf("FAILED %s\n", w.c_str()); }
static std::string num(double v) { char b[40]; std::snprintf(b, sizeof b, "%.9g", v); return b; }
static void near(const std::string& w, double a, double b, double e) { ok(std::fabs(a - b) <= e * std::max(std::fabs(a), std::fabs(b)), w + ": " + num(a) + ", expected " + num(b)); }
template <class F> static void refused(const std::string& w, const std::string& kind, F f) { try { f(); ok(false, w + ": not refused"); } catch (const Error& e) { ok(e.kind == kind, w + ": refused as " + e.kind + " (" + e.what() + ")"); } }
template <class F> static void run(const std::string& w, F f) { try { f(w); } catch (const std::exception& x) { ok(false, w + ": " + x.what()); } }
static std::mt19937 g;
static double U(double a, double b) { return a + (b - a) * (g() / 4294967296.0); }
static P3 way() { for (;;) { const P3 p{U(-1, 1), U(-1, 1), U(-1, 1)}; const double n = norm(p); if (n > 0.1 && n < 1) return p * (1 / n); } }

// the referee's gyroid: the value, and the nearest point by Newton's method for  x + t grad G(x) = p,  G(x) = 0, with the slopes by differences; the best of 27 starts
static double value(const Infill& F, const P3& p) { const P3 d = p - F.f.o; const double w = TWO_PI / F.cell, x = w * dot(d, F.f.x), y = w * dot(d, F.f.y), z = w * dot(d, F.f.z); return std::sin(x) * std::cos(y) + std::sin(y) * std::cos(z) + std::sin(z) * std::cos(x); }
static P3 slope(const Infill& F, const P3& p) { const double e = 1e-5 * F.cell; return P3{value(F, p + P3{e, 0, 0}) - value(F, p - P3{e, 0, 0}), value(F, p + P3{0, e, 0}) - value(F, p - P3{0, e, 0}), value(F, p + P3{0, 0, e}) - value(F, p - P3{0, 0, e})} * (1 / (2 * e)); }
static double sheet(const Infill& F, const P3& p) {
  double best = 1e300; const double r = 0.12 * F.cell; for (int s = 0; s < 27; ++s) { P3 q = p + P3{(s % 3 - 1) * r, (s / 3 % 3 - 1) * r, (s / 9 - 1) * r};
    for (int i = 0; i < 60; ++i) { const P3 n = slope(F, q); const double nn = dot(n, n); if (!(nn > 0)) break; const P3 on = q - n * (value(F, q) / nn), d = p - on, side = d - n * (dot(d, n) / nn); const P3 to = on + side * 0.5; if (dist(to, q) < 1e-9 * F.cell) { q = to; break; } q = to; }
    if (std::fabs(value(F, q)) < 1e-5) best = std::min(best, dist(p, q)); } return best; }

// inside the triangles: a ray, counted
static bool within(const PolyMesh& M, const P3& p, const P3& d) { int n = 0; for (const auto& f : M.f) { const P3 &a = M.v[(size_t)f[0]], e = M.v[(size_t)f[1]] - a, h = M.v[(size_t)f[2]] - a, q = cross(d, h); const double k = dot(e, q); if (k == 0) continue; const P3 s = p - a; const double u = dot(s, q) / k; if (u < 0 || u > 1) continue; const P3 r = cross(s, e); const double v = dot(d, r) / k; if (v < 0 || u + v > 1) continue; n += dot(h, r) / k > 0; } return n & 1; }

// depth(p): how far p is from the faces, above nothing inside. R: points are taken from the ball of this radius about c
template <class D> static void judged(const std::string& w, const Filled& X, D depth, const P3& c, double R, int points, const FillOptions& o = {}) {
  const FilledMesh M = meshOf(X, o); const double v = volume(X.s), h = M.step; const Infill& F = X.fill; const PolyLook L = lookedAt(M.m); ok(L.closed && !L.thin, w + ": closed"); ok(M.volume < v * (1 + 1e-6), w + ": less than the solid"); ok(M.skin > 0.8 * F.skin, w + ": the skin " + num(M.skin)); ok(M.asked < 200, w + ": asked " + std::to_string(M.asked));
  const P3 d = way(); const double slack = 0.35 * h; int wrong = 0, close = 0, in = 0, mat = 0; double worst = 0; for (int i = 0; i < points; ++i) { const P3 p = c + P3{U(-R, R), U(-R, R), U(-R, R)}; const double a = depth(p); if (std::fabs(a) < 0.02 * R) continue; const double s = a > F.skin - slack ? sheet(F, p) - 0.5 * F.wall : 1e300; const double hollow = std::min(a - F.skin, s); const bool want = a > 0 && !(hollow > 0), got = within(M.m, p, d);
    if (a > 0) { ++in; mat += want; } if (want != got) { if (a > 0 && std::fabs(hollow) < slack) ++close; else { ++wrong; worst = std::max(worst, std::fabs(hollow)); } } }
  ok(wrong == 0, w + ": " + std::to_string(wrong) + " of " + std::to_string(points) + " points on the wrong side, by " + num(worst / h) + " steps"); ok(close < 0.04 * points, w + ": " + std::to_string(close) + " close ones");
  // the volume by lot: four times the spread of the lot, and what a layer of a tenth of a step over the hollows may hold
  if (in > 500) { const double q = (double)mat / in, e = 4 * std::sqrt(q * (1 - q) / in) * v + 0.1 * h * L.area; ok(std::fabs(M.volume - q * v) < e + 0.02 * v, w + ": the volume " + num(M.volume) + ", by lot " + num(q * v)); }
  if (M.wallMost > 0) ok(M.wallLeast > F.wall - 0.5 * h && M.wallMost < F.wall + 0.5 * h, w + ": the sheet " + num(M.wallLeast) + " to " + num(M.wallMost) + ", asked " + num(F.wall)); }

static double inBox(const P3& p, const P3& l, const P3& h) { const double x = std::max(l.x - p.x, p.x - h.x), y = std::max(l.y - p.y, p.y - h.y), z = std::max(l.z - p.z, p.z - h.z); return -(std::hypot(std::hypot(std::max(x, 0.), std::max(y, 0.)), std::max(z, 0.)) + std::min(0., std::max({x, y, z}))); }
static Filled of(const Solid& s, double cell, double wall, double skin, const Frame& f = Frame()) { Filled X; X.s = s; X.fill.f = f; X.fill.cell = cell; X.fill.wall = wall; X.fill.skin = skin; return X; }
// a box 20 20 20 with a round hole of 3 along z through its middle
static Solid drilled() { Frame f; f.o = {10, 10, -1}; return boolean(makeBox({0, 0, 0}, {20, 20, 20}), makeCylinder(f, 3, 22), Op::Difference); }
static double inDrilled(const P3& p) { const double b = inBox(p, {0, 0, 0}, {20, 20, 20}), r = std::hypot(p.x - 10, p.y - 10) - 3; if (b > 0) return r > 0 ? std::min(b, r) : r; return b; }

static void known() {
  const P3 mid{10, 10, 10};
  run("a box", [&](const std::string& w) { judged(w, of(makeBox({0, 0, 0}, {20, 20, 20}), 10, 1, 1.5), [](const P3& p) { return inBox(p, {0, 0, 0}, {20, 20, 20}); }, mid, 11, 1500); });
  run("a hole has a skin too", [&](const std::string& w) { const Filled X = of(drilled(), 10, 1, 1.5); judged(w, X, inDrilled, mid, 11, 1500);
    // the same infill, only the solid is another: the box filled first and drilled then
    Filled Y = of(makeBox({0, 0, 0}, {20, 20, 20}), 10, 1, 1.5); Frame f; f.o = {10, 10, -1}; Y.s = boolean(Y.s, makeCylinder(f, 3, 22), Op::Difference); const FilledMesh a = meshOf(X), b = meshOf(Y); near(w + ": the same", a.volume, b.volume, 1e-12); });
  run("the corners stay", [&](const std::string& w) { const Solid B = drilled(); const FilledMesh M = meshOf(of(B, 10, 1, 1.5)); for (const Vertex& v : B.v) { double d = 1e300; for (const P3& p : M.m.v) d = std::min(d, dist(p, v.p)); ok(d < 1e-12, w + ": off by " + num(d)); } });
  // no room for a hollow: the solid as it is
  run("all skin", [&](const std::string& w) { const FilledMesh M = meshOf(of(makeBox({0, 0, 0}, {20, 20, 3}), 10, 1, 1.5)); ok(M.hollows == 0, w + ": " + std::to_string(M.hollows) + " hollows"); near(w, M.volume, 1200, 1e-12); });
  run("two apart", [&](const std::string& w) { const Solid A = makeBox({0, 0, 0}, {10, 10, 10}), B = makeBox({14, 0, 0}, {24, 10, 10}); judged(w, of(boolean(A, B, Op::Union), 8, 0.8, 1), [](const P3& p) { return std::max(inBox(p, {0, 0, 0}, {10, 10, 10}), inBox(p, {14, 0, 0}, {24, 10, 10})); }, {12, 5, 5}, 13, 1500); });
  // a hollow solid: the skin is on the inner wall as well, and nothing is put into what was empty
  run("a hollow ball", [&](const std::string& w) { Frame f; judged(w, of(boolean(makeSphere(f, 12), makeSphere(f, 5), Op::Difference), 8, 0.8, 1), [](const P3& p) { const double r = norm(p); return r > 8.5 ? 12 - r : r - 5; }, {0, 0, 0}, 12.5, 1500); });
  // finer: nearer to the truth, here the finest of them
  run("finer", [&](const std::string& w) { double v[4]; int i = 0; const Filled X = of(makeBox({0, 0, 0}, {12, 12, 12}), 8, 1, 1.2); for (double h : {0.5, 0.25, 0.125, 0.0625}) { FillOptions o; o.step = h; v[i++] = meshOf(X, o).volume; } ok(std::fabs(v[1] - v[3]) < 0.5 * std::fabs(v[0] - v[3]) && std::fabs(v[2] - v[3]) < 0.5 * std::fabs(v[1] - v[3]) && std::fabs(v[2] / v[3] - 1) < 5e-3, w + ": " + num(v[0]) + " " + num(v[1]) + " " + num(v[2]) + " " + num(v[3])); }); }

// where things fall on one another: faces on the planes of the grid and on the middle planes of the gyroid, hollows as thin as the step, the coarsest step there may be
static void awkward() {
  run("on the grid", [&](const std::string& w) { for (double skin : {1.0, 2.0}) for (double off : {0.0, 2.0, 1e-9}) { FillOptions o; o.step = 0.25; const P3 l{off, off, off}, h{off + 16, off + 16, off + 16}; judged(w + " " + num(skin) + " " + num(off), of(makeBox(l, h), 8, 1, skin), [&](const P3& p) { return inBox(p, l, h); }, (l + h) * 0.5, 8.5, 400, o); } });
  run("a hair of room", [&](const std::string& w) { for (double t : {3.0, 3.0 + 1e-9, 3.01, 3.2, 3.6, 4.0}) { const FilledMesh M = meshOf(of(makeBox({0, 0, 0}, {20, 20, t}), 10, 1, 1.5)); ok(lookedAt(M.m).closed, w + " " + num(t) + ": closed"); ok(M.volume <= 400 * t * (1 + 1e-12) && M.volume > 400 * 2.9, w + " " + num(t) + ": " + num(M.volume)); } });
  run("the coarsest step", [&](const std::string& w) { FillOptions o; o.step = 0.5; const FilledMesh M = meshOf(of(drilled(), 10, 1, 1), o); ok(lookedAt(M.m).closed, w + ": closed"); ok(M.skin > 0.8, w + ": skin " + num(M.skin)); });
  run("a knife", [&](const std::string& w) { Frame f; const Solid K = makePrism(f, {{0, 0}, {30, 0}, {30, 4}}, {}, 0, 12); const FilledMesh M = meshOf(of(K, 6, 0.6, 0.8)); ok(lookedAt(M.m).closed && M.volume < 720, w + ": " + num(M.volume)); });
  const Solid B = makeBox({0, 0, 0}, {20, 20, 20}); auto go = [](const Filled& X, double step = 0, size_t most = 30000000) { FillOptions o; o.step = step; o.most = most; return meshOf(X, o); };
  refused("no cell", "input", [&] { go(of(B, 0, 1, 1)); }); refused("no wall", "input", [&] { go(of(B, 10, 0, 1)); }); refused("a skin less than nothing", "input", [&] { go(of(B, 10, 1, -1)); }); refused("not a number", "input", [&] { go(of(B, std::nan(""), 1, 1)); }); refused("a thick wall", "input", [&] { go(of(B, 10, 2.6, 1)); });
  refused("a coarse step", "input", [&] { go(of(B, 10, 1, 1.5), 0.6); }); refused("too many points", "many", [&] { go(of(B, 10, 1, 1.5), 0.01); }); refused("nothing", "input", [&] { go(of(Solid(), 10, 1, 1)); }); refused("a sheet", "input", [&] { Solid O = B; O.f.pop_back(); go(of(O, 10, 1, 1)); }); refused("a mirror", "input", [&] { moved(of(B, 10, 1, 1), Frame(), -1); });
  refused("a rough outside", "input", [&] { FillOptions o; o.outside.sag = 1; meshOf(of(B, 10, 1, 1.5), o); }); }

static void carried() {
  run("carried", [&](const std::string& w) { const Filled X = of(drilled(), 10, 1, 1.5, frameZ({1, 2, 3}, {1, 1, 2})); const Frame m = frameZ({40, -7, 3}, way(), way()); const Filled Y = moved(X, m, 2.5); int bad = 0; for (int i = 0; i < 200; ++i) { const P3 p{U(0, 20), U(0, 20), U(0, 20)}, q = m.at(2.5 * p.x, 2.5 * p.y, 2.5 * p.z); bad += std::fabs(value(X.fill, p) - value(Y.fill, q)) > 1e-9; } ok(!bad, w + ": the formula goes with it"); near(w + ": wall", Y.fill.wall, 2.5, 1e-12); near(w + ": skin", Y.fill.skin, 3.75, 1e-12);
    near(w + ": the volume", meshOf(Y).volume / std::pow(2.5, 3), meshOf(X).volume, 4e-3); });
  run("the file", [&](const std::string& w) { const FilledMesh M = meshOf(of(makeBox({0, 0, 0}, {12, 12, 12}), 8, 1, 1.2)); const PolyLook L = lookedAt(readStl(writeStl(M.m))); ok(L.closed, w + ": closed when it is read again"); near(w + ": the volume", L.volume, M.volume, 1e-5); });
  run("threads", [&](const std::string& w) { const Filled X = of(drilled(), 10, 1, 1.5); const int n = par::threads(); par::most(1); const FilledMesh a = meshOf(X); par::most(4); const FilledMesh b = meshOf(X); par::most(n); bool same = a.m.v.size() == b.m.v.size() && a.m.f == b.m.f; for (size_t i = 0; same && i < a.m.v.size(); ++i) same = dist(a.m.v[i], b.m.v[i]) == 0; ok(same, w + ": the same triangles"); }); }

static void random(int n) {
  for (int i = 0; i < n; ++i) { const double cell = U(5, 12), wall = U(0.06, 0.2) * cell, skin = U(0.5, 2); const Frame f = frameZ(way() * 5, way(), way()), m = frameZ(way() * 30, way(), way()); const int kind = i % 3; const std::string w = "random " + std::to_string(i) + " (cell " + num(cell) + ", wall " + num(wall) + ", skin " + num(skin) + ")";
    run(w, [&](const std::string& s) { auto home = [&](const P3& p) { return m.local(p); };
      if (kind == 0) { const double r = U(7, 11); judged(s + " ball", of(moved(makeSphere(Frame(), r), m), cell, wall, skin, f), [&](const P3& p) { return r - dist(p, m.o); }, m.o, r * 1.05, 600); }
      else if (kind == 1) { const P3 h{U(8, 20), U(8, 20), U(8, 20)}; judged(s + " box", of(moved(makeBox({0, 0, 0}, h), m), cell, wall, skin, f), [&](const P3& p) { return inBox(home(p), {0, 0, 0}, h); }, m.at(h.x / 2, h.y / 2, h.z / 2), 14, 600); }
      else judged(s + " drilled", of(moved(drilled(), m), cell, wall, skin, f), [&](const P3& p) { return inDrilled(home(p)); }, m.at(10, 10, 10), 15, 600); }); } }

// ---- regions. The referee: in[i](p) is how far p is inside the i-th (less than nothing outside), by a formula; the first that holds a point has it, and half of the seam stands on either side
using Deep = std::function<double(const P3&)>;
static void parted(const std::string& w, const Filled& X, const Deep& depth, const std::vector<Deep>& in, const P3& c, double R, int points) {
  const FilledMesh M = meshOf(X); const double v = volume(X.s); const size_t n = X.in.size(); const PolyLook L = lookedAt(M.m); ok(L.closed && !L.thin, w + ": closed"); ok(M.of.size() == n + 1, w + ": a look at each"); ok(M.asked <= M.points / 20, w + ": asked " + std::to_string(M.asked) + " of " + std::to_string(M.points)); near(w + ": solid and hollows", M.volume + M.hollow, lookedAt(triangled(meshOf(X.s, [&] { PolyOptions o; double t = 1e300; for (size_t i = 0; i <= n; ++i) if (!(i < n ? X.in[i].full : X.full)) t = std::min(t, (i < n ? X.in[i].fill : X.fill).skin); o.sag = std::min(4e-4 * fmeet::boxOfAll(X.s).size(), 0.05 * t); return o; }()))).volume, 1e-6);
  for (size_t i = 0; i <= n; ++i) { const FillLook& l = M.of[i]; const Infill& F = i < n ? X.in[i].fill : X.fill; if (i < n ? X.in[i].full : X.full) ok(l.hollows == 0, w + ": full"); if (!l.hollows) continue; ok(l.skin > 0.8 * F.skin, w + ": the skin of " + std::to_string(i) + ": " + num(l.skin)); if (n) ok(l.seam > 0.8 * X.seam, w + ": the seam of " + std::to_string(i) + ": " + num(l.seam)); if (l.wallMost > 0) ok(l.wallLeast > F.wall - 0.5 * l.step && l.wallMost < F.wall + 0.5 * l.step, w + ": the sheet of " + std::to_string(i) + ": " + num(l.wallLeast) + " to " + num(l.wallMost)); }
  const P3 d = way(); int wrong = 0, close = 0, inside = 0, mat = 0; double worst = 0; for (int k = 0; k < points; ++k) { const P3 p = c + P3{U(-R, R), U(-R, R), U(-R, R)}; const double a = depth(p); if (std::fabs(a) < 0.02 * R) continue;
    size_t i = 0; double edge = 1e300; for (; i < n; ++i) { const double t = in[i](p); edge = std::min(edge, std::fabs(t)); if (t > 0) break; } const bool full = i < n ? X.in[i].full : X.full; const Infill& F = i < n ? X.in[i].fill : X.fill; const double slack = full ? 0 : 0.35 * M.of[i].step;
    double hollow = full ? -1e300 : std::min(a - F.skin, edge - 0.5 * X.seam); if (hollow > -slack) hollow = std::min(hollow, sheet(F, p) - 0.5 * F.wall); const bool want = a > 0 && !(hollow > 0), got = within(M.m, p, d);
    if (a > 0) { ++inside; mat += want; } if (want != got) { if (a > 0 && std::fabs(hollow) < slack) ++close; else { ++wrong; worst = std::max(worst, std::fabs(hollow)); } } }
  ok(wrong == 0, w + ": " + std::to_string(wrong) + " of " + std::to_string(points) + " points on the wrong side, by " + num(worst)); ok(close < 0.04 * points, w + ": " + std::to_string(close) + " close ones");
  if (inside > 400) { const double q = (double)mat / inside; ok(std::fabs(M.volume - q * v) < 4 * std::sqrt(q * (1 - q) / inside) * v + 0.1 * M.step * L.area + 0.02 * v, w + ": the volume " + num(M.volume) + ", by lot " + num(q * v)); } }
static Region part(const Solid& s, double cell, double wall, double skin) { Region q; q.where = s; q.fill.cell = cell; q.fill.wall = wall; q.fill.skin = skin; return q; }
static Region block(const Solid& s) { Region q; q.where = s; q.full = true; return q; }
static Solid ball(const P3& c, double r) { Frame f; f.o = c; return makeSphere(f, r); }
static Solid rod(const P3& c, double r, double h) { Frame f; f.o = c; return makeCylinder(f, r, h); }

static void regions() {
  const P3 mid{10, 10, 10}; const Solid B = makeBox({0, 0, 0}, {20, 20, 20}); const Deep inB = [](const P3& p) { return inBox(p, {0, 0, 0}, {20, 20, 20}); }; auto X0 = [&] { return of(B, 10, 1, 1.5); };
  // (the three kinds together: full about the hole, fine in the lower part, the rest as it was. The first two overlap)
  run("three in one", [&](const std::string& w) { Filled X = of(drilled(), 10, 1, 1.5); X.in = {block(rod({10, 10, -2}, 5, 24)), part(makeBox({-3, -3, -3}, {23, 23, 8}), 5, 0.6, 1)}; const std::vector<Deep> in = {[](const P3& p) { return std::min(5 - std::hypot(p.x - 10, p.y - 10), std::min(p.z + 2, 22 - p.z)); }, [](const P3& p) { return inBox(p, {-3, -3, -3}, {23, 23, 8}); }}; parted(w, X, inDrilled, in, mid, 11, 1500);
    const std::vector<Solid> S = partsOf(X); ok(S.size() == 3, w + ": three solids"); near(w + ": the sleeve", volume(S[0]), 16 * PI * 20, 1e-9); near(w + ": the lower part", volume(S[1]), (400 - 25 * PI) * 8, 1e-9); near(w + ": the rest", volume(S[2]), (400 - 25 * PI) * 12, 1e-9); });
  run("the first has it", [&](const std::string& w) { const Solid a = ball({10, 10, 10}, 6), b = makeBox({10, -1, -1}, {21, 21, 21}); const Deep ia = [](const P3& p) { return 6 - dist(p, {10, 10, 10}); }, ib = [](const P3& p) { return inBox(p, {10, -1, -1}, {21, 21, 21}); }; Filled X = X0(); X.in = {part(a, 5, 0.6, 1), block(b)}; parted(w + " ball", X, inB, {ia, ib}, mid, 11, 1000); std::swap(X.in[0], X.in[1]); parted(w + " box", X, inB, {ib, ia}, mid, 11, 1000); });
  run("only there", [&](const std::string& w) { Filled X = X0(); X.full = true; X.in = {part(ball(mid, 8), 6, 0.8, 1)}; parted(w, X, inB, {[&](const P3& p) { return 8 - dist(p, mid); }}, mid, 11, 1000); });
  run("full everywhere", [&](const std::string& w) { Filled X = X0(); X.full = true; X.in = {block(ball(mid, 5))}; const FilledMesh M = meshOf(X); near(w, M.volume, 8000, 1e-12); ok(M.hollows == 0, w); });
  run("outside", [&](const std::string& w) { Filled X = X0(), Y = X0(); Y.in = {part(ball({60, 0, 0}, 5), 5, 0.5, 1)}; const FilledMesh a = meshOf(X), b = meshOf(Y); ok(b.of[0].hollows == 0, w); near(w + ": as without", a.volume, b.volume, 1e-3); const std::vector<Solid> S = partsOf(Y); ok(S[0].f.empty(), w + ": no part"); near(w + ": the rest", volume(S[1]), 8000, 1e-12); });
  run("all of it", [&](const std::string& w) { Filled X = of(B, 9, 2, 3), Y = X0(); X.in = {part(makeBox({-9, -9, -9}, {29, 29, 29}), 10, 1, 1.5)}; const FilledMesh a = meshOf(X), b = meshOf(Y); ok(a.of[1].hollows == 0, w + ": nothing is left for the rest"); near(w, a.volume, b.volume, 1e-3); });
  // one step for each: the coarse part has no more points than it asks for itself
  run("its own grid", [&](const std::string& w) { Filled X = X0(); X.in = {part(ball(mid, 3), 2, 0.2, 1)}; const FilledMesh M = meshOf(X); ok(M.of[0].step < 0.07 && M.of[1].step > 0.3, w + ": the steps " + num(M.of[0].step) + " " + num(M.of[1].step)); ok(M.points < 2500000, w + ": " + std::to_string(M.points) + " points"); });
  // cut afterwards: the regions need not change, and the new faces have a skin
  run("cut afterwards", [&](const std::string& w) { Filled X = X0(); X.in = {part(makeBox({-1, -1, -1}, {21, 21, 9}), 5, 0.6, 1)}; X.s = boolean(X.s, rod({10, 10, -1}, 3, 22), Op::Difference); parted(w, X, inDrilled, {[](const P3& p) { return inBox(p, {-1, -1, -1}, {21, 21, 9}); }}, mid, 11, 1000); });

  // faces of a region on those of the solid, on those of another region, touching, and the solid itself
  run("face on face", [&](const std::string& w) { Filled X = X0(); X.in = {part(makeBox({0, 0, 0}, {20, 20, 7}), 5, 0.6, 1), part(makeBox({0, 0, 7}, {20, 20, 13}), 6, 0.9, 1.2)}; const std::vector<Deep> in = {[](const P3& p) { return inBox(p, {0, 0, 0}, {20, 20, 7}); }, [](const P3& p) { return inBox(p, {0, 0, 7}, {20, 20, 13}); }}; parted(w, X, inB, in, mid, 11, 1000); const std::vector<Solid> S = partsOf(X); near(w + ": 1", volume(S[0]), 2800, 1e-9); near(w + ": 2", volume(S[1]), 2400, 1e-9); near(w + ": 3", volume(S[2]), 2800, 1e-9); });
  run("touching", [&](const std::string& w) { Filled X = X0(); X.in = {part(ball(mid, 10), 6, 0.8, 1)}; parted(w, X, inB, {[&](const P3& p) { return 10 - dist(p, mid); }}, mid, 11, 800); });
  run("the solid itself", [&](const std::string& w) { Filled X = X0(); X.in = {part(B, 6, 0.8, 1)}; parted(w, X, inB, {inB}, mid, 11, 800); });
  auto with = [&](Region q, double seam = 1) { Filled X = X0(); X.seam = seam; X.in = {std::move(q)}; return X; };
  // the coarsest grid: the points beside the seam lie past the faces where the regions meet
  run("two parts", [&](const std::string& w) { FillOptions o; o.parts = 2; for (const P3& c : {mid, P3{12.3, 9.1, 10.7}, P3{7, 7, 7}}) { const Filled X = with(part(ball(c, 6), 5, 0.9, 1)); const FilledMesh a = meshOf(X, o), b = meshOf(X); ok(a.seam > 0.93 * X.seam, w + ": the seam " + num(a.seam)); near(w, a.volume, b.volume, 0.02); } });
  run("behind another", [&](const std::string& w) { Filled X = X0(); X.in = {block(ball(mid, 7)), part(ball(mid, 5), 5, 0.6, 1)}; const FilledMesh M = meshOf(X); ok(M.of[1].hollows == 0, w + ": hidden wholly"); });
  const Solid b5 = ball(mid, 5);
  refused("no seam", "input", [&] { meshOf(with(part(b5, 5, 0.6, 1), 0)); }); refused("an open region", "input", [&] { Solid O = B; O.f.pop_back(); meshOf(with(block(O))); }); refused("an empty region", "input", [&] { meshOf(with(block(Solid()))); }); refused("a region with a thick wall", "input", [&] { meshOf(with(part(b5, 5, 2, 1))); });
  refused("a thin seam for the step", "input", [&] { FillOptions o; o.step = 0.3; meshOf(with(part(b5, 5, 0.9, 1), 0.5), o); }); refused("too few parts", "input", [&] { FillOptions o; o.parts = 1.5; meshOf(with(part(b5, 5, 0.9, 1)), o); }); 
  refused("too many together", "many", [&] { FillOptions o; o.most = 400000; meshOf(with(part(b5, 2, 0.2, 1)), o); });
  // (a small lump in the middle of a hollow)
  refused("a lump without a hold", "loose", [&] { Filled X = of(B, 40, 1, 1.5, [] { Frame f; f.o = {-5, -5, -5}; return f; }()); P3 best = mid; double far = 0; for (int i = 0; i < 400; ++i) { const P3 p{U(5, 15), U(5, 15), U(5, 15)}; const double d = sheet(X.fill, p); if (d > far) { far = d; best = p; } } ok(far > 3, "room for a lump: " + num(far)); X.in = {block(ball(best, 1))}; meshOf(X); });
  run("carried with its regions", [&](const std::string& w) { Filled X = of(drilled(), 10, 1, 1.5, frameZ({1, 2, 3}, {1, 1, 2})); X.in = {part(ball({6, 6, 6}, 7), 5, 0.6, 1), block(rod({10, 10, -2}, 5, 24))}; const Filled Y = moved(X, frameZ({40, -7, 3}, way(), way()), 2.5); near(w + ": seam", Y.seam, 2.5, 1e-12); const FilledMesh a = meshOf(X), b = meshOf(Y); near(w, b.volume / std::pow(2.5, 3), a.volume, 4e-3); near(w + ": the first", b.of[0].hollow / std::pow(2.5, 3), a.of[0].hollow, 2e-2); }); }

static void randomRegions(int n) {
  for (int i = 0; i < n; ++i) { const P3 h{U(14, 22), U(14, 22), U(14, 22)}; const Frame m = frameZ(way() * 30, way(), way()); Filled X = of(moved(makeBox({0, 0, 0}, h), m), U(7, 12), U(0.6, 1.4), U(0.8, 1.8), frameZ(way() * 5, way(), way())); X.seam = U(0.6, 1.6); X.full = i % 5 == 4; std::vector<Deep> in; std::string w = "random regions " + std::to_string(i) + ":";
    for (int k = 1 + i % 3; k > 0; --k) { const P3 c = m.at(U(0, h.x), U(0, h.y), U(0, h.z)); const double cell = U(5, 9); Region q; const int kind = (int)(g() % 3); w += kind == 0 ? " ball" : kind == 1 ? " box" : " rod";
      if (kind == 0) { const double r = U(4, 10); q.where = ball(c, r); in.push_back([=](const P3& p) { return r - dist(p, c); }); } else if (kind == 1) { const Frame f = frameZ(c, way(), way()); const P3 e{U(5, 15), U(5, 15), U(5, 15)}; q.where = moved(makeBox({0, 0, 0}, e), f); in.push_back([=](const P3& p) { return inBox(f.local(p), {0, 0, 0}, e); }); }
      else { const Frame f = frameZ(c, way(), way()); const double r = U(3, 7), l = U(8, 30); q.where = makeCylinder(f, r, l); in.push_back([=](const P3& p) { const P3 a = f.local(p); const double x = std::hypot(a.x, a.y) - r, y = std::max(-a.z, a.z - l); return x > 0 && y > 0 ? -std::hypot(x, y) : -std::max(x, y); }); }
      q.fill.cell = cell; q.fill.wall = U(0.08, 0.2) * cell; q.fill.skin = U(0.6, 1.5); q.fill.f = frameZ(way() * 5, way(), way()); q.full = g() % 4 == 0; X.in.push_back(std::move(q)); }
    run(w, [&](const std::string& s) { try { parted(s, X, [&](const P3& p) { return inBox(m.local(p), {0, 0, 0}, h); }, in, m.at(h.x / 2, h.y / 2, h.z / 2), 15, 500); } catch (const Error& e) { if (e.kind != "loose") throw; std::printf("%s refused: %s\n", s.c_str(), e.what()); return; }
      double sum = 0; const std::vector<Solid> S = partsOf(X); for (const Solid& p : S) sum += p.f.empty() ? 0 : volume(p); near(s + " the parts", sum, h.x * h.y * h.z, 1e-6);
      // each part by lot, against the boolean: the first region that holds a point
      std::vector<int> c(S.size(), 0); const int lot = 20000; for (int k = 0; k < lot; ++k) { const P3 p = m.at(U(0, h.x), U(0, h.y), U(0, h.z)); size_t j = 0; while (j < in.size() && !(in[j](p) > 0)) ++j; ++c[j]; } for (size_t j = 0; j < S.size(); ++j) ok(std::fabs((S[j].f.empty() ? 0 : volume(S[j])) / sum - (double)c[j] / lot) < 0.02, s + " part " + std::to_string(j)); }); } }

int main() { const char* n = std::getenv("FBI_N"); const char* s = std::getenv("FBI_SEED"); g.seed(s ? (unsigned)std::atoi(s) : 1u); const char* only = std::getenv("FBI_ONLY"); auto part = [&](char c) { return !only || std::strchr(only, c); }; if (part('k')) known(); if (part('a')) awkward(); if (part('c')) carried(); if (part('r')) random(n ? std::atoi(n) : 12); if (part('p')) regions(); if (part('q')) randomRegions(n ? std::atoi(n) : 6); std::printf("tests_infill: %d checks, %d failed\n", g_n, g_bad); return g_bad ? 1 : 0; }
