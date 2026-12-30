// tests_fast_sew — sheets joined along edges that lie together (include/ek/fast/fb_sew.hpp).
//   FBJ_N=n   random ones (default 200)   FBJ_SEED=s
// The referee: solids whose volume, faces and corners are known are taken apart face by face, the faces turned round at random, moved a hair, their edges divided or
// begun elsewhere, and shuffled; joined again they must be the solid they were. What is farther apart than the tolerance must not be joined.
#include "fast/fb_extrude.hpp"
#include "fast/fb_sew.hpp"
#include "fast/fb_step_open.hpp"
#include "fast/fb_trim.hpp"
#include <cstdio>
#include <cstdlib>
#include <random>
using namespace fb;
static int g_n = 0, g_bad = 0;
static void ok(bool c, const std::string& w) { ++g_n; if (!c && ++g_bad < 60) std::printf("FAILED %s\n", w.c_str()); }
static std::string num(double v) { char b[40]; std::snprintf(b, sizeof b, "%.12g", v); return b; }
static void near(const std::string& w, double a, double b, double e) { ok(std::fabs(a - b) <= e * std::max(std::fabs(a), std::fabs(b)), w + ": " + num(a) + ", expected " + num(b)); }
template <class F> static void refused(const std::string& w, const std::string& kind, F f) { try { f(); ok(false, w + ": not refused"); } catch (const FastError& e) { ok(e.kind == kind, w + ": refused as " + e.kind + " (" + e.what() + ")"); } }
template <class F> static void run(const std::string& w, F f) { try { f(w); } catch (const std::exception& x) { ok(false, w + ": " + x.what()); } }
static std::mt19937 g;
static double U(double a, double b) { return a + (b - a) * (g() / 4294967296.0); }
static P3 any(double r) { const double x = U(-r, r), y = U(-r, r), z = U(-r, r); return {x, y, z}; }
static Solid face(const Solid& S, size_t f) { Solid T = S; T.f = {S.f[f]}; ftidy::compact(T); return T; }
static bool sound(const Solid& S, std::string& why, bool sheet) { CheckOptions o; o.sheet = sheet; return fastCheck(S, &why, o); }

// apart: every face by itself, turned at random, moved by up to `hair`, some edges in two, the circles begun elsewhere
static std::vector<Solid> apart(const Solid& S, double hair, bool divide) {
  std::vector<Solid> r; for (size_t i = 0; i < S.f.size(); ++i) { Solid T = face(S, i); if (g() % 2) fcap::turn(T.f[0]); if (hair > 0) T = fextrude::shifted(T, unit(any(1)) * U(0, hair));
    if (divide) { std::vector<int> n(T.e.size(), 0); for (const Ring& q : T.f[0].rings) for (const Half& h : q.h) ++n[(size_t)h.e]; for (size_t e = 0, m = T.e.size(); e < m; ++e) { if (n[e] != 1 || g() % 2) continue; Edge& E = T.e[e]; if (E.v0 == E.v1 && E.c.kind == Curve::Circle && T.f[0].rings.size() <= 2) { bool alone = true; for (const Ring& q : T.f[0].rings) for (const Half& h : q.h) alone = alone && (h.e != (int)e || q.h.size() == 1); if (alone) { const double a = U(0, TWO_PI); E.t0 += a; E.t1 += a; T.v[(size_t)E.v0].p = E.c.eval(E.t0); continue; } }
          const double t = E.t0 + U(0.2, 0.8) * (E.t1 - E.t0); Edge b = E; const int v = (int)T.v.size(); T.v.push_back({E.c.eval(t), 0}); b.t0 = t; b.v0 = v; E.t1 = t; E.v1 = v; const int k = (int)T.e.size(); T.e.push_back(b); for (Ring& q : T.f[0].rings) { std::vector<Half> h; for (const Half& x : q.h) { if (x.e != (int)e) { h.push_back(x); continue; } h.push_back(x.rev ? Half{k, true} : x); h.push_back(x.rev ? x : Half{k, false}); } q.h = h; } } }
    r.push_back(std::move(T)); }
  std::shuffle(r.begin(), r.end(), g); return r; }

static void back(const std::string& w, const Solid& S, double vol, double hair = 0, bool divide = false, double e = 1e-9) {
  run(w, [&](const std::string& n) { SewOptions o; const double size = fcap::sizeOf(S); o.tol = std::max(4 * hair, 1e-6 * size); SewReport R; const auto r = joinSheets(apart(S, hair, divide), o, &R); ok(r.size() == 1 && R.solids == 1 && R.left == 0 && !R.crowded && !R.twisted, n + ": one solid: " + std::to_string(r.size()) + " of them, " + std::to_string(R.left) + " edges free"); if (r.size() != 1) return; std::string why; ok(sound(r[0], why, false), n + ": sound: " + why); near(n + ": volume", fastVolume(r[0]), vol, std::max(e, 20 * hair / size)); ok(r[0].f.size() == S.f.size(), n + ": faces"); if (!divide) ok(r[0].v.size() == S.v.size(), n + ": corners: " + std::to_string(r[0].v.size()) + " for " + std::to_string(S.v.size())); ok(R.gap <= 2.1 * hair + 1e-9 * size, n + ": the gap that is told: " + num(R.gap));
    if (hair == 0) { const auto B = readStepFast(writeStepFast(r[0])); ok(B.size() == 1 && B[0].ok && std::fabs(B[0].volume - vol) <= std::max(1e-8, e) * vol, n + ": through a file"); } }); }

static void known() {
  const Frame F, T = frameZ({3, -2, 5}, {1, 2, 2}, {1, 0, 1});
  for (const Frame& f : {F, T}) for (const double hair : {0.0, 1e-5, 1e-3}) for (const bool d : {false, true}) { back("a box", makeBox(f, 2, 3, 4), 24, hair, d); for (bool seam : {false, true}) { back("a cylinder", makeCylinder(f, 2, 5, seam), 20 * PI, hair, d); back("a cone", makeCone(f, 3, 0, 4, seam), 12 * PI, hair, d); } back("a plate with a hole", fastBoolean(makeBox(f, 8, 8, 2), makeCylinder({f.at(4, 4, -1), f.x, f.y, f.z}, 2, 9), Op::Difference), 128 - 8 * PI, hair, d); back("a blob", extrudeCurves({splinePath({f.at(0, 0, 0), f.at(6, 0, 0), f.at(7, 5, 0), f.at(3, 2, 0), f.at(-1, 6, 0)}, 3, true)}, linePath({f.o, f.at(1, 1, 4)}))[0], 4 * fastArea(planarSheets({splinePath({f.at(0, 0, 0), f.at(6, 0, 0), f.at(7, 5, 0), f.at(3, 2, 0), f.at(-1, 6, 0)}, 3, true)})[0]), hair, d); const Solid b = fastBoolean(makeSphere(f, 5), makeBox({f.at(-9, -9, 3), f.x, f.y, f.z}, 18, 18, 9), Op::Difference); back("a ball cut off", b, 500 * PI / 3 - PI * 4 * 13 / 3, hair, d, 1e-8); }
  // open ones, long sides and short ones, what does not reach
  auto rect = [](double x, double y, double w, double h) { return planeSheet({{x, y, 0}}, w, h); }; auto open = [&](const std::string& w, const std::vector<Solid>& in, size_t lots, int joined, double area, double tol = 0) { run(w, [&](const std::string& n) { SewOptions o; o.tol = tol; SewReport R; const auto r = joinSheets(in, o, &R); ok(r.size() == lots, n + ": lots: " + std::to_string(r.size())); ok(R.joined == joined, n + ": joined: " + std::to_string(R.joined)); double a = 0; for (const Solid& s : r) { std::string why; ok(sound(s, why, true), n + ": sound: " + why); a += fastArea(s); } near(n + ": area", a, area, 1e-9); }); };
  open("two squares", {rect(0, 0, 2, 2), rect(2, 0, 2, 2)}, 1, 1, 8); open("one long side, two short ones", {rect(0, 0, 4, 2), rect(0, 2, 2, 2), rect(2, 2, 2, 2)}, 1, 3, 16); open("sides that overlap in part", {rect(0, 0, 4, 2), rect(1, 2, 5, 2)}, 1, 1, 18); open("apart", {rect(0, 0, 2, 2), rect(2.1, 0, 2, 2)}, 2, 0, 8); open("apart, but near enough", {rect(0, 0, 2, 2), rect(2.001, 0, 2, 2)}, 1, 1, 8.002, 0.01); open("a gap wider than that", {rect(0, 0, 2, 2), rect(2.03, 0, 2, 2)}, 2, 0, 8, 0.01); open("corner to corner", {rect(0, 0, 2, 2), rect(2, 2, 2, 2)}, 2, 0, 8); { const auto r = joinSheets({rect(0, 0, 2, 2), rect(2, 2, 2, 2)}); ok(r.size() == 2 && r[0].v.size() == 4, "a corner alone joins nothing"); }
  { Solid up = rect(2, 0, 2, 2), down = up; fcap::turn(down.f[0]); for (const Solid& s : {up, down}) { const auto r = joinSheets({rect(0, 0, 2, 2), s}); ok(r.size() == 1 && r[0].f.size() == 2, "either way up"); for (const Face& f : r[0].f) ok(f.s.f.z.z * (f.flip ? -1 : 1) > 0, "it looks as the first does"); } }
  { SewReport R; const auto r = joinSheets({rect(0, 0, 2, 2), rect(2, 0, 2, 2), planeSheet({{2, 0, 0}, {0, 1, 0}, {0, 0, 1}, {1, 0, 0}}, 2, 2)}, {}, &R); ok(r.size() == 2 && R.crowded > 0, "three on one edge: two are joined, one stays"); }
  // a band: straight it closes, twisted it keeps an edge
  { auto band = [&](double turns) { std::vector<Solid> r; const int n = 12; for (int i = 0; i < n; ++i) { auto side = [&](int k, double s) { const double a = TWO_PI * (k % n) / n, b = PI * turns * k / n; const P3 e{std::cos(a), std::sin(a), 0}; return e * 5 + (e * std::sin(b) + P3{0, 0, 1} * std::cos(b)) * s; }; Solid T; const P3 p[4] = {side(i, -1), side(i + 1, -1), side(i + 1, 1), side(i, 1)}; Ring q; for (int k = 0; k < 4; ++k) { T.v.push_back({p[k], 0}); T.e.push_back(lineEdge(k, (k + 1) % 4, p[k], p[(k + 1) % 4])); q.h.push_back({k, false}); } Face f; f.s.kind = Surf::BSpline; f.s.ku.deg = f.s.kv.deg = 1; f.s.ku.t = f.s.kv.t = {0, 0, 1, 1}; f.s.cp = {p[0], p[3], p[1], p[2]}; f.rings = {q}; T.f = {f}; T.tol = 1e-6; r.push_back(T); } return r; };
    for (double t : {0.0, 1.0, 2.0}) run("a band with " + num(t) + " half turns", [&](const std::string& w) { SewReport R; const auto r = joinSheets(band(t), {}, &R); ok(r.size() == 1, w + ": one"); ok(R.twisted == (t == 1) && R.joined == (t == 1 ? 11 : 12), w + ": " + std::to_string(R.joined) + " joined, " + std::to_string(R.twisted) + " twisted"); }); }
  // two edges whatever their distance
  refused("two sides of a square at a corner", "folded", [&] { joinEdges(rect(0, 0, 2, 2), 0, 1); }); refused("across from one another", "folded", [&] { joinEdges(rect(0, 0, 2, 2), 0, 2); });
  { const Solid s = beside(rect(0, 0, 2, 2), rect(2.5, 0, 2, 2)); run("two edges half a unit apart", [&](const std::string& w) { SewReport R; const Solid r = joinEdges(s, 1, 4 + 3, &R); ok(fsplit::pieces(r).size() == 1 && r.e.size() == 7, w); near(w + ": the gap is told", R.gap, 0.5, 1e-9); }); refused("an edge with itself", "input", [&] { joinEdges(s, 1, 1); }); refused("an edge that is not free", "input", [&] { joinEdges(makeBox(F, 1, 1, 1), 0, 1); }); }
  refused("nothing", "input", [] { joinSheets({}); }); refused("a closed one that runs through itself", "cross", [&] {  // two boxes' walls through one another, tied by a bow-tie wall and its two lids
    const std::vector<P3> p{{0, 0, 0}, {4, 3, 0}, {4, 0, 0}, {0, 2, 0}}; ExtrudeOptions o; o.lids = false; std::vector<Solid> q{extrudeCurves({linePath(p, true)}, linePath({{0, 0, 0}, {0, 0, 2}}), o)[0]}; for (double z : {0.0, 2.0}) { Solid T; Ring r; for (int k = 0; k < 4; ++k) { P3 a = p[(size_t)k], c = p[(size_t)((k + 1) % 4)]; a.z = c.z = z; T.v.push_back({a, 0}); T.e.push_back(lineEdge(k, (k + 1) % 4, a, c)); r.h.push_back({k, false}); } Face f; f.s.f.o = {0, 0, z}; f.rings = {r}; T.f = {f}; T.tol = 1e-6; q.push_back(T); } SewOptions so; so.check = false; joinSheets(q, so); }); }

// parts of a solid's skin that a sheet has cut: joined they are the skin again; and with the cutter's own part, each a solid
static void chance(int N) {
  int done = 0; for (int i = 0; i < N; ++i) { const double k = std::pow(10, U(-3, 4)); const Frame f = frameZ(any(i % 3 ? 5 : 1e3) * k, any(1), any(1)); Solid s; const std::string w = "chance " + std::to_string(i) + " (" + num(k) + ")"; const double hair = i % 4 == 0 ? 0 : std::pow(10, U(-7, -4)) * k;
    try { s = fastBoolean(makeBox({f.at(-2 * k, -2 * k, -2 * k), f.x, f.y, f.z}, 4 * k, 5 * k, 4 * k), i % 2 ? makeSphere(frameZ(f.at(U(-2, 2) * k, U(-2, 2) * k, U(-2, 2) * k), any(1)), U(1, 2) * k) : makeCylinder(frameZ(f.at(U(-1, 1) * k, U(-1, 1) * k, -5 * k), f.z), U(0.4, 0.9) * k, 12 * k), i % 5 ? Op::Difference : Op::Union); } catch (const FastError&) { continue; } if (fsplit::pieces(s).size() != 1) continue; ++done; back(w, s, fastVolume(s), hair, i % 3 == 0, 1e-8);
    if (i % 4 == 0) run(w + ", cut and joined", [&](const std::string& n) { Frame q = frameZ(f.at(U(-1, 1) * k, U(-1, 1) * k, U(-1, 1) * k), any(1)); q.o = q.at(-20 * k, -20 * k, 0); std::vector<Solid> P; try { P = splitSheet(s, {planeSheet(q, 40 * k, 40 * k)}); } catch (const FastError& e) { if (e.kind == "miss") return; throw; } const auto r = joinSheets(P); ok(r.size() == 1, n + ": one"); if (r.size() == 1) near(n, fastVolume(r[0]), fastVolume(s), 1e-7); }); }
  ok(done > N * 2 / 3, "most of them could be made: " + std::to_string(done)); }

int main() {
  const char* e = std::getenv("FBJ_N"); const int N = e ? std::atoi(e) : 200; e = std::getenv("FBJ_SEED"); g.seed(e ? (unsigned)std::atoi(e) : 1u);
  known(); chance(N); std::printf("tests_fast_sew: %d checks, %d failed\n", g_n, g_bad); return g_bad ? 1 : 0; }
