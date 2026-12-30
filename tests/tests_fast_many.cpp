// tests_fast_many — Booleans of more than two solids (include/ek/fast/fb_many.hpp).
//   FBM_N=n   scenes of the random part (default 300)      FBM_SEED=s
// The referees: volumes by formula; the same scene in another order; points asked of the operands by formula and of the result.
#include "fast/fb_make.hpp"
#include "fast/fb_many.hpp"
#include "fast/fb_prim.hpp"
#include <cstdio>
#include <functional>
#include <random>
using namespace fb;

static long long g_n = 0, g_bad = 0;
static void ok(bool c, const std::string& what) { ++g_n; if (!c) { ++g_bad; if (g_bad < 100) std::printf("FAILED %s\n", what.c_str()); } }
static double vol(const Many& m) { double v = 0; for (const Solid& s : m.s) v += fastVolume(s); return v; }
static size_t faces(const Many& m) { size_t n = 0; for (const Solid& s : m.s) n += s.f.size(); return n; }
static Frame at(double x, double y, double z) { Frame f; f.o = {x, y, z}; return f; }
static Solid box(double x, double y, double z, double a, double b, double c) { return makeBox(at(x, y, z), a, b, c); }
static void near(double got, double want, const std::string& what, double rel = 1e-9) { ok(std::fabs(got - want) <= rel * std::max(1.0, std::fabs(want)), what + ": " + std::to_string(got) + ", expected " + std::to_string(want)); }
static void sound(const Many& m, const std::string& what) { for (const Solid& s : m.s) { std::string why; ok(fastCheck(s, &why), what + ": " + why); } }
static std::string refusedKind(const std::function<void()>& f) { try { f(); } catch (const FastError& e) { return e.kind; } return ""; }

static void known() {
  ManyOptions M; M.bo.merge = 1;
  { std::vector<Solid> L; for (int i = 0; i < 27; ++i) L.push_back(box(i % 3, i / 3 % 3, i / 9, 1, 1, 1)); const Many m = uniteMany(L, M); near(vol(m), 27, "27 cubes"); ok(m.s.size() == 1 && faces(m) == 6, "27 cubes: one block of 6 faces, got " + std::to_string(m.s.size()) + " / " + std::to_string(faces(m))); sound(m, "27 cubes"); }
  // cubes of a chess board: every pair touches along an edge, no two of them make a solid; with the slab below they do
  { std::vector<Solid> L; for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) if ((i + j) % 2 == 0) L.push_back(box(i, j, 0, 1, 1, 1)); const Many m = uniteMany(L, M); near(vol(m), 8, "chess board"); ok(m.s.size() == 8 && m.touching > 0, "chess board: 8 cubes stay, " + std::to_string(m.s.size())); }
  { const Solid a = box(0, 0, 0, 1, 1, 1), b = box(1, 1, 0, 1, 1, 1), c = box(.5, .5, 0, 1, 1, 1); ok(refusedKind([&] { fastBoolean(a, b, Op::Union); }) == "config", "two cubes along an edge are no solid"); const Many m = uniteMany({a, b, c}, M); near(vol(m), 2.5, "edge, then a cube over it"); ok(m.s.size() == 1, "edge, then a cube over it: one"); sound(m, "edge cube"); }
  // a plate with 144 holes; the same one after the other
  { std::vector<Solid> T; for (int i = 0; i < 144; ++i) T.push_back(makeCylinder(at(1 + i % 12, 1 + i / 12, -1), .3, 3)); const Solid p = box(0, 0, 0, 13, 13, 1); const double t0 = (double)clock() / CLOCKS_PER_SEC; const Many m = subtractMany(p, T, M); const double t1 = (double)clock() / CLOCKS_PER_SEC;
    near(vol(m), 169 - 144 * PI * .09, "plate"); ok(faces(m) == 150 && m.steps == 1, "plate: 150 faces in one step"); sound(m, "plate"); std::printf("  a plate less 144 cylinders: %.0f ms\n", 1e3 * (t1 - t0)); }
  { const Many m = subtractMany(box(0, 0, 0, 3, 1, 1), {box(1, -1, -1, 1, 3, 3)}); near(vol(m), 2, "cut in two"); }
  { const Many m = subtractMany(box(0, 0, 0, 1, 1, 1), {box(-1, -1, -1, 1.5, 3, 3), box(.5, -1, -1, 1, 3, 3)}); ok(m.s.empty(), "taken off whole"); }
  { const Many m = subtractMany(box(0, 0, 0, 1, 1, 1), {}); near(vol(m), 1, "nothing taken off"); }
  // the first tool alone leaves two halves that hang together along an edge; the second takes the edge
  { const Many m = subtractMany(box(0, 0, 0, 2, 2, 1), {box(0, 0, -1, 1, 1, 3), box(1, 1, -1, 1, 1, 3), box(.5, .5, -1, 1, 1, 3)}, M); near(vol(m), 1.5, "an edge, then off"); ok(m.putOff > 0, "an edge, then off: a step was put off"); sound(m, "an edge, then off"); }
  ok(refusedKind([&] { subtractMany(box(0, 0, 0, 2, 2, 1), {box(0, 0, -1, 1, 1, 3), box(1, 1, -1, 1, 1, 3)}); }) == "config", "a result along an edge is refused");
  { const Many m = commonMany({box(0, 0, 0, 2, 2, 2), box(1, 0, 0, 2, 2, 2), box(0, 1, 0, 2, 2, 2), box(0, 0, 1, 2, 2, 2)}); near(vol(m), 1, "common to four"); }
  { const Many m = commonMany({box(0, 0, 0, 1, 1, 1), box(5, 0, 0, 1, 1, 1), box(0, 0, 0, 9, 9, 9)}); ok(m.s.empty(), "nothing in common"); }
  { const Many m = cutMany(box(0, 0, 0, 10, 1, 1), {box(1, -1, -1, 1, 3, 3), box(3, -1, -1, 2, 3, 3), box(4, -1, -1, 2, 3, 3), box(20, 0, 0, 1, 1, 1)}, M); near(vol(m), 4, "cut by several"); ok(m.s.size() == 2, "cut by several: two pieces"); }
  { ok(uniteMany({}).s.empty() && commonMany({}).s.empty(), "nothing in"); const Solid b = box(0, 0, 0, 1, 1, 1); near(vol(uniteMany({b, b, b})), 1, "the same three times"); near(vol(commonMany({b, b, b})), 1, "common to the same"); ok(subtractMany(b, {b, b}).s.empty(), "less itself twice"); }
  // Steinmetz: three cylinders across each other: 8 (2 - sqrt 2) r^3
  { std::vector<Solid> C; Frame f; f.o = {0, 0, -2}; C.push_back(makeCylinder(f, 1, 4)); f.o = {-2, 0, 0}; f.x = {0, 1, 0}; f.y = {0, 0, 1}; f.z = {1, 0, 0}; C.push_back(makeCylinder(f, 1, 4)); f.o = {0, -2, 0}; f.x = {0, 0, 1}; f.y = {1, 0, 0}; f.z = {0, 1, 0}; C.push_back(makeCylinder(f, 1, 4));
    // (the three pass through common points: refused is allowed, a wrong volume is not)
    try { near(vol(commonMany(C)), 8 * (2 - std::sqrt(2.0)), "three cylinders", 1e-6); std::printf("  three cylinders across each other: solved\n"); } catch (const FastError& e) { std::printf("  three cylinders across each other: refused (%s: %s)\n", e.kind.c_str(), e.what()); } }
}

// a solid and many that meet only it: those go into it in one step. Volume by formula, the numbers of faces, edges and vertices as one by one
static void several() {
  ManyOptions M; M.bo.merge = 1; const int n = 12; const double w = 6. * n + 14; auto plate = [&] { return box(-10, -10, 0, w, w, 4); }; auto pin = [](double x, double y, double z, double r, double h) { return makeCylinder(at(x, y, z), r, h); };
  auto pins = [&](double z, double h) { std::vector<Solid> L{plate()}; for (int i = 0; i < n * n; ++i) L.push_back(pin(6. * (i % n), 6. * (i / n), z, 2, h)); return L; };
  // one after the other, by hand
  auto turn = [&](const std::vector<Solid>& L) { Solid r = L[0]; for (size_t i = 1; i < L.size(); ++i) r = fastBoolean(r, L[i], Op::Union, M.bo); return r; };
  auto alike = [&](const Solid& a, const Solid& b, const std::string& nm) { bool f = a.f.size() == b.f.size() && a.e.size() == b.e.size() && a.v.size() == b.v.size(); for (size_t i = 0; f && i < a.f.size(); ++i) { const Face &p = a.f[i], &q = b.f[i]; f = p.s.kind == q.s.kind && p.flip == q.flip && p.rings.size() == q.rings.size(); for (size_t k = 0; f && k < p.rings.size(); ++k) { const Ring &x = p.rings[k], &y = q.rings[k]; f = x.pole == y.pole && x.h.size() == y.h.size(); for (size_t j = 0; f && j < x.h.size(); ++j) f = x.h[j].e == y.h[j].e && x.h[j].rev == y.h[j].rev; } }
    for (size_t i = 0; f && i < a.e.size(); ++i) f = a.e[i].v0 == b.e[i].v0 && a.e[i].v1 == b.e[i].v1 && a.e[i].tol <= b.e[i].tol + 1e-12 && dist(a.v[(size_t)a.e[i].v0].p, b.v[(size_t)b.e[i].v0].p) < 1e-9; ok(f, nm + ": the numbers are not those of one after the other"); };
  const double one = PI * 4, N = n * n, whole = w * w * 4;
  // apart, through the upper side; the plate may stand anywhere among them
  { std::vector<Solid> L = pins(2, 5); const Many m = uniteMany(L, M); near(vol(m), whole + N * one * 3, "a plate and 144 pins"); ok(m.s.size() == 1 && faces(m) == 6 + 2 * 144 && m.steps <= 3, "a plate and 144 pins: " + std::to_string(m.steps) + " steps"); sound(m, "a plate and 144 pins"); alike(m.s[0], turn(L), "a plate and 144 pins"); std::rotate(L.begin(), L.begin() + 50, L.end()); const Many k = uniteMany(L, M); near(vol(k), vol(m), "the plate among them"); ok(k.steps <= 4, "the plate among them: " + std::to_string(k.steps) + " steps"); }
  // pins whose feet lie in the lower side, each with a ball under it, and pins that go through: the rim of the ball is a ring of the foot, and gets into the plate only when the two faces are made one (2026-12-26)
  for (int merge : {0, 1, 2}) { M.bo.merge = merge; std::vector<Solid> L{plate()}; for (int i = 0; i < 12; ++i) { L.push_back(pin(6. * i, 6. * (i % 7), 0, 2, 7)); if (i % 2 == 0) L.push_back(makeSphere(at(6. * i, 6. * (i % 7), -.3), 1)); } for (int i = 0; i < 12; ++i) L.push_back(pin(6. * i, 6. * (i % 7) + 9, -1, 2, 8)); const std::string nm = "balls under pins, merge " + std::to_string(merge); const Many m = uniteMany(L, M);
    // (a ball of 1, its middle .3 below: a cap of it above the plane, of height .7)
    near(vol(m), whole + 24 * one * 3 + 12 * one + 6 * (4. / 3 * PI - PI * .49 * (3 - .7) / 3), nm, 1e-9); sound(m, nm); std::vector<Solid> K{plate()}; for (int i = 0; i < 12; ++i) if (i % 2) K.push_back(pin(6. * i, 6. * (i % 7), 0, 2, 7)); for (int i = 0; i < 12; ++i) K.push_back(pin(6. * i, 6. * (i % 7) + 9, -1, 2, 8)); for (int i = 0; i < 12; i += 2) K.push_back(fastBoolean(pin(6. * i, 6. * (i % 7), 0, 2, 7), makeSphere(at(6. * i, 6. * (i % 7), -.3), 1), Op::Union, M.bo)); alike(m.s[0], turn(K), nm);
    std::reverse(L.begin() + 1, L.end()); std::rotate(L.begin() + 1, L.begin() + 7, L.end()); sound(uniteMany(L, M), nm + ", another order"); }
  // the same, but the pins that go through have more faces (a ball at their heads too), so that they come after those with the balls
  { M.bo.merge = 1; std::vector<Solid> L{plate()}, K{plate()}; for (int i = 0; i < 6; ++i) { L.push_back(pin(6. * i, 0, 0, 2, 7)); L.push_back(makeSphere(at(6. * i, 0, -.3), 1)); K.push_back(fastBoolean(L[L.size() - 2], L.back(), Op::Union, M.bo)); }
    for (int i = 0; i < 6; ++i) { const Solid c = fastBoolean(pin(6. * i, 12, -1, 2, 8), pin(6. * i, 12, -2, 1, 11), Op::Union, M.bo); L.push_back(c); K.push_back(c); } const Many m = uniteMany(L, M); ok(m.s.size() == 1, "balls under pins, then others: one solid"); sound(m, "balls under pins, then others"); alike(m.s[0], turn(K), "balls under pins, then others"); }
  // touching: they stand on it, their feet lie in its lower side, they stand against its side; one that has an edge in common with it, or a line, cannot be made one with it and stays
  { const std::vector<Solid> L = pins(4, 3); const Many m = uniteMany(L, M); near(vol(m), whole + N * one * 3, "pins that stand on it"); ok(m.steps <= 3, "pins that stand on it: " + std::to_string(m.steps) + " steps"); sound(m, "pins that stand on it"); alike(m.s[0], turn(L), "pins that stand on it"); }
  for (int merge : {0, 1}) { M.bo.merge = merge; const std::vector<Solid> L = pins(0, 7); const Many m = uniteMany(L, M); near(vol(m), whole + N * one * 3, "pins flush below"); ok(faces(m) == (merge ? 6 + 2 * 144u : 6 + 3 * 144u) && m.steps <= 3, "pins flush below: " + std::to_string(faces(m)) + " faces, " + std::to_string(m.steps) + " steps"); sound(m, "pins flush below"); alike(m.s[0], turn(L), "pins flush below, merge " + std::to_string(merge)); M.bo.merge = 1; }
  { std::vector<Solid> L{plate()}; for (int i = 0; i < n; ++i) L.push_back(box(w - 10, 6. * i, 1, 3, 2, 2)); const Many m = uniteMany(L, M); near(vol(m), whole + n * 12, "blocks against the side"); sound(m, "blocks against the side"); alike(m.s[0], turn(L), "blocks against the side"); }
  { std::vector<Solid> L = pins(2, 5); L.insert(L.begin() + 1, pin(-12, 5, 1, 2, 2)); L.push_back(box(w - 10, w - 10, 0, 2, 2, 4)); const Many m = uniteMany(L, M); near(vol(m), whole + N * one * 3 + one * 2 + 16, "two that touch along a line"); ok(m.s.size() == 3 && m.touching == 2 && m.steps < 20, "two that touch along a line: " + std::to_string(m.s.size()) + " solids, " + std::to_string(m.steps) + " steps"); sound(m, "two that touch along a line"); }
  // some overlap each other: pairs, each the same twice, and a row over the border of the plate
  { std::vector<Solid> L = pins(2, 5); double more = 0; for (int i = 0; i < n; ++i) { L.push_back(pin(6. * i + 1, 6. * (i % 5), 2, 2, 5)); more += 3 * (4 * PI - (8 * std::acos(0.25) - 0.5 * std::sqrt(15.0))); } const Many m = uniteMany(L, M); near(vol(m), whole + N * one * 3 + more, "some pins overlap"); ok(m.steps < 20, "some pins overlap: " + std::to_string(m.steps) + " steps"); sound(m, "some pins overlap"); }
  { std::vector<Solid> L = pins(2, 5); for (int i = 0; i < n; ++i) L.push_back(L[1 + 13 * (size_t)i]); const Many m = uniteMany(L, M); near(vol(m), whole + N * one * 3, "some pins twice"); sound(m, "some pins twice"); }
  { std::vector<Solid> L{plate()}; for (int i = 0; i < n; ++i) L.push_back(pin(6. * i, -10, 1, 2, 2)); for (int i = 0; i < n; ++i) L.push_back(pin(6. * i, 20, 2, 2, 5)); const Many m = uniteMany(L, M); near(vol(m), whole + n * one + n * one * 3, "a row over the border"); sound(m, "a row over the border"); alike(m.s[0], turn(L), "a row over the border"); }
  // side by side, from touching to a few tolerances apart: never a wrong volume. (1e-6: the slits are narrower than the tolerance, and the check that is asked again here takes the two walls for one: so it was one by one, too, 2026-12-26)
  for (double gap : {0., 1e-12, 1e-9, 1e-8, 1e-7, 3e-7, 1e-6, 3e-6, 1e-5, 1e-4, 1e-3}) { std::vector<Solid> L{plate()}; for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) L.push_back(box((4 + gap) * i, 9. * j, 2, 4, 4, 5)); const std::string nm = "blocks " + std::to_string(gap * 1e6) + "e-6 apart"; double v[2] = {-1, -1}; for (int k = 0; k < 2; ++k) { try { const Many m = uniteMany(L, M); if (gap != 1e-6) sound(m, nm); v[k] = vol(m); near(v[k], whole + 16 * 48, nm, 1e-6); } catch (const FastError& e) { ok(gap > 0 && gap < 1e-4, nm + ": refused, " + e.what()); } std::reverse(L.begin(), L.end()); } }
}

struct Shape { Solid s; std::function<double(const P3&)> f; };
static std::mt19937 rng(11);
static double U(double a, double b) { return std::uniform_real_distribution<double>(a, b)(rng); }
static Shape any() {
  Frame f; f.o = {U(0, 3), U(0, 3), U(0, 3)}; if (rng() % 2) { const P3 z = unit(P3{U(-1, 1), U(-1, 1), U(.1, 1)}), x = unit(cross(z, P3{.3, .9, .1})); f.z = z; f.x = x; f.y = cross(z, x); } Shape r;
  switch (rng() % 3) {
    case 0: { const double a = U(.3, 2), b = U(.3, 2), c = U(.3, 2); r.s = makeBox(f, a, b, c); r.f = [=](const P3& p) { const P3 l = f.local(p); return std::max({-l.x, l.x - a, -l.y, l.y - b, -l.z, l.z - c}); }; break; }
    case 1: { const double q = U(.2, .8), h = U(.4, 3); r.s = makeCylinder(f, q, h); r.f = [=](const P3& p) { const P3 l = f.local(p); return std::max({std::hypot(l.x, l.y) - q, -l.z, l.z - h}); }; break; }
    default: { const double q = U(.3, 1); r.s = makeSphere(f, q); r.f = [=](const P3& p) { return dist(p, f.o) - q; }; } }
  return r; }

static void randomSets() {
  const int N = std::getenv("FBM_N") ? std::atoi(std::getenv("FBM_N")) : 300; if (const char* s = std::getenv("FBM_SEED")) rng.seed((unsigned)std::atoi(s));
  int solved = 0, refused = 0, steps = 0, putOff = 0, asked = 0, unchecked = 0; std::map<std::string, int> why; double worst = 0;
  for (int c = 0; c < N; ++c) { const int n = 3 + (int)(rng() % 8); std::vector<Shape> S; for (int i = 0; i < n; ++i) S.push_back(any()); std::vector<Solid> all, tools; for (const Shape& s : S) all.push_back(s.s); tools.assign(all.begin() + 1, all.end()); std::vector<Solid> back(all.rbegin(), all.rend()), toolsBack(tools.rbegin(), tools.rend());
    double v[4] = {-1, -1, -1, -1};
    for (int k = 0; k < 4; ++k) { const std::string nm = "scene " + std::to_string(c) + " op " + std::to_string(k); auto run = [&](bool turn) { const std::vector<Solid>&L = turn ? back : all, &T = turn ? toolsBack : tools; return k == 0 ? uniteMany(L) : k == 1 ? commonMany(L) : k == 2 ? subtractMany(all[0], T) : cutMany(all[0], T); };
      try { const Many m = run(false); ++solved; steps += m.steps; putOff += m.putOff; unchecked += m.unchecked; worst = std::max(worst, m.worst); v[k] = vol(m); sound(m, nm); double sum = 0; for (const Solid& s : all) sum += fastVolume(s);
        std::vector<std::unique_ptr<FastInside>> in; for (const Solid& s : m.s) in.push_back(std::make_unique<FastInside>(s)); int wrong = 0;
        for (int q = 0; q < 40; ++q) { const P3 p{U(-.5, 4.5), U(-.5, 4.5), U(-.5, 4.5)}; bool close = false, any_ = false, every = true, tool = false; for (int i = 0; i < n; ++i) { const double d = S[(size_t)i].f(p); if (std::fabs(d) < 1e-5) close = true; if (d < 0) { any_ = true; if (i) tool = true; } else every = false; } if (close) continue; const bool a = S[0].f(p) < 0, want = k == 0 ? any_ : k == 1 ? every : k == 2 ? a && !tool : a && tool; bool got = false;
          try { for (auto& x : in) got = got || (*x)(p); } catch (const FastError&) { continue; } ++asked; if (got != want) ++wrong; }
        ok(wrong == 0, nm + ": " + std::to_string(wrong) + " points on the wrong side");
        try { const double w = vol(run(true)); ok(std::fabs(w - v[k]) <= 1e-6 * sum, nm + ": another order, another volume " + std::to_string(v[k]) + " " + std::to_string(w)); } catch (const FastError&) {}
      } catch (const FastError& e) { ++refused; ++why[e.kind + ": " + e.what()]; ok(e.kind != "sums", nm + ": " + e.what()); } }
    if (v[2] >= 0 && v[3] >= 0) { const double a = fastVolume(all[0]); ok(std::fabs(v[2] + v[3] - a) <= 1e-6 * a, "scene " + std::to_string(c) + ": A less the tools and A in the tools are not A"); } }
  std::printf("  random: %d scenes of 3 to 10 solids, 4 operations each: solved %d, refused %d; %d steps, %d put off, %d without a companion; %d points; the sums miss by %.1e at most\n", N, solved, refused, steps, putOff, unchecked, asked, worst); for (const auto& w : why) std::printf("    refused %d: %s\n", w.second, w.first.c_str());
  ok(refused * 50 <= solved, "more than 2 % refused"); }

// two of 30,000 plates with cylinders, boxes, balls and cones on them where the numbers were not those of one after the other (2026-12-26): 1034, the rim of a ball under a foot; 4982, a ball that touches nothing but comes near on the way.
// want: what the numbers came to when all were united one after the other (a9aa7d16)
static void numbers() {
  // (P: the plate, a box or, x = 0, a round one; C a cylinder, B a box, S a ball, O a cone; x, y, z of the middle of the foot, or of the ball; the radius; the height)
  struct Part { char k; double x, y, z, r, h; }; struct Lot { int seed, merge; unsigned long long want; double v; std::vector<Part> p; }; const Lot lots[] = {
    {1034, 1, 0xcbe92751c11a39fbull, 4089.693163, {{'S', 14.430762723088264, 15.324125900864601, 0.29999999999999999, 2.4777993918396533, 6.9383042110130191}, {'S', 16.071574106812477, 8.4517616480588913, -0.69999999999999996, 0.78975439770147204, 1.3444220391102135}, {'C', 16.22072497010231, 0.024636179208755493, 2, 2.1354983563767744, 1.5042633987031877}, {'B', 29.996361024677753, 3.8958166614174843, 3.5, 1.4795813309028745, 5.0463230018503964}, {'C', 15.83108177781105, 25.666225351393223, -1, 1.9628250642446801, 4.3566760295070708}, {'O', 12.155786775052547, 30.784956187009811, 4, 0.97800051511731001, 5.294146291911602}, {'S', 10.800731897354126, 28.684890277683735, 2.2999999999999998, 2.1150175893446432, 3.4490524041466415}, {'P', 1, 0, 0, 0, 0}, {'B', 5.6873287931084633, 9.7103955075144768, 3.5, 1.8486800284357743, 6.5076119950972497}, {'C', 24.682103917002678, 16.283960767090321, 3.5, 1.0208801162661985, 5.3444327306933701}, {'S', 19.787480868399143, 18.064449109137058, 2.2999999999999998, 1.417985421582125, 4.6124852476641536}, {'C', 20.419432580471039, 0.11092355847358704, 3.5, 2.4619526447728277, 2.5202807118184865}, {'B', 8.1216539815068245, 11.991830699145794, 3.5, 1.3619644899852574, 1.3504198454320431}, {'C', 16.313222467899323, -0.025075279176235199, 4, 0.81537125916220243, 4.6472239922732115}, {'C', 0.74741102755069733, 18.042368724942207, 4, 1.6748145706718789, 1.7970782220363617}, {'C', 17.662555173039436, 7.8259379267692566, 0, 2.5465558222495019, 3.8849014155566692}, {'B', 13.134681284427643, 16.213693127036095, 4, 2.1503516491968186, 6.3111186362802982}, {'S', -0.48358429223299026, 15.611459702253342, 4.2999999999999998, 1.9722443366190419, 4.1255722432397306}, {'B', 13.182195067405701, 19.29225929826498, 4, 2.5946859645424412, 3.268260061275214}, {'O', 29.260153606534004, 11.517771184444427, 3.5, 1.0529267651261762, 3.0367802223190665}, {'B', 19.425122044980526, 25.108069501817226, 0, 2.220773637248203, 3.6711481101810932}}},
    {4982, 0, 0xf4d561074f468a70ull, 3821.200424, {{'P', 1, 0, 0, 0, 0}, {'C', 4.6885907873511314, 5.6114764884114265, 2, 1.0729921959340571, 2.5468788640573621}, {'S', 18.922317259013653, 8.7458597421646118, 2.2999999999999998, 1.4872966327005996, 6.5143942665308714}, {'S', 6.4396388530731201, 10.599826194345951, -0.69999999999999996, 0.52891592057421799, 4.5199119620956481}, {'O', 24.83803091943264, 30.009299822151661, 0, 1.2772770629962906, 3.9505540020763874}, {'S', 22.346271008253098, 18.688960246741772, -0.69999999999999996, 1.4333423353964463, 4.5144835831597447}, {'C', 4.0226950496435165, 12.426442839205265, 4.0000001000000003, 0.72321041994728152, 2.2009738469496369}, {'C', 19.46797651797533, 9.6302564740180969, 4.0000001000000003, 2.4446097182109954, 1.2521171560510993}, {'C', 7.3236838355660439, 29.242914870381355, 2, 0.76926248371601114, 5.822823126334697}, {'C', 15.066661015152931, 17.804740853607655, -1, 2.5160779767669736, 6.8216554718092084}, {'C', 17.478034198284149, 21.53896252810955, 3.5, 1.0901847119675949, 3.5351169826462865}, {'C', 20.963504835963249, 15.958510957658291, -1, 2.1095834613312037, 2.4726796322502196}, {'O', 24.535285465419292, 27.52117682248354, 4.0000001000000003, 1.0179301492404194, 4.609627379104495}, {'C', 14.61049797385931, 15.681587353348732, 4.0000001000000003, 1.9423904711613431, 6.3453914462588727}, {'C', 11.72003747522831, 29.658911004662514, 2, 1.3502459255047143, 4.1224511759355664}}}};
  for (const Lot& l : lots) { const std::string nm = "lot " + std::to_string(l.seed); std::vector<Solid> K;
    for (const Part& p : l.p) K.push_back(p.k == 'P' ? p.x ? makeBox({0, 0, 0}, {30, 30, 4}) : makeCylinder(at(15, 15, 0), 16, 4) : p.k == 'C' ? makeCylinder(at(p.x, p.y, p.z), p.r, p.h) : p.k == 'B' ? makeBox({p.x - p.r, p.y - p.r, p.z}, {p.x + p.r, p.y + p.r, p.z + p.h}) : p.k == 'S' ? makeSphere(at(p.x, p.y, p.z), p.r) : makeCone(at(p.x, p.y, p.z), p.r, p.r * .4, p.h));
    ManyOptions M; M.bo.merge = l.merge; const Many m = uniteMany(K, M); near(vol(m), l.v, nm); sound(m, nm);
    unsigned long long h = 1469598103934665603ull; auto add = [&](long long x) { for (int i = 0; i < 8; ++i) { h ^= (unsigned long long)x >> (8 * i) & 255; h *= 1099511628211ull; } };
    for (const Solid& R : m.s) { add(-9); for (const Edge& e : R.e) { add(e.v0); add(e.v1); add((int)e.c.kind); } for (const Face& f : R.f) { add((int)f.s.kind); add(f.flip); for (const Ring& r : f.rings) { add(-7); add(r.pole); for (const Half& q : r.h) { add(q.e); add(q.rev); } } } }
    ok(h == l.want, nm + ": the numbers are not those of one after the other"); }
}
int main() { std::setvbuf(stdout, nullptr, _IONBF, 0); try { known(); several(); numbers(); randomSets(); } catch (const std::exception& e) { ok(false, std::string("thrown: ") + e.what()); } std::printf("%lld checks, %lld failed\n", g_n, g_bad); return g_bad ? 1 : 0; }
