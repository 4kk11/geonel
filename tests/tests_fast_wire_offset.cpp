// tests_fast_wire_offset — flat curves moved sideways (include/ek/fast/fb_wire_offset.hpp).
//   FBO_N=n   random curves (default 120)   FBO_SEED=s
// The referees: lengths and areas by formula; and what an offset is, asked of thousands of places by chords: every place of the answer is d away from the
// curve and none nearer, it lies on the side that was asked for; and for closed ones, the places inside that are further than d away are just those
// inside the answer.
#include "fast/fb_wire_offset.hpp"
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
static P3 flat(double r) { const double x = U(-r, r), y = U(-r, r); return {x, y, 0}; }
struct Where { Frame f; double k; const char* name; };
static std::vector<Where> places() { return {{Frame(), 1, "as it is"}, {frameZ({3e4, -2e4, 1e4}, {0, 0, 1}), 1, "far off"}, {frameZ({1, 2, 3}, {1, -2, 0.7}, {0.3, 1, 1}), 1, "turned"}, {frameZ({0.001, 0.02, 0}, {1, 1, 1}), 1e-3, "small"}, {frameZ({-5e3, 0, 100}, {0.2, 0.1, 1}), 1e4, "large"}}; }
static bool follows(const Path& p, double e) { for (size_t i = 0; i + 1 < p.size(); ++i) if (dist(fsweep::last(p[i]), fsweep::first(p[i + 1])) > e) return false; return true; }

static void gives(const std::string& name, const Path& p, double d, std::vector<double> want, bool closed, Corner c = Corner::Sharp, double e = 1e-6) {
  std::sort(want.rbegin(), want.rend()); for (const Where& w : places()) for (int way = 0; way < 2; ++way) { const Path q = movedWire(way ? fsweep::backwards(p) : p, w.f, w.k); WireOffsetOptions o; o.corner = c; o.up = w.f.z; const std::string s = name + ", " + w.name + ", " + std::to_string(way); try { const std::vector<Path> r = offsetWire(q, (way ? -d : d) * w.k, o); std::string t; bool good = r.size() == want.size(), shut = true; for (size_t i = 0; i < r.size(); ++i) { const double l = wireLength(r[i]) / w.k; t += " " + num(l); good = good && std::fabs(l - want[i]) <= e * std::max(1.0, want[i]); shut = shut && (dist(fsweep::first(r[i][0]), fsweep::last(r[i].back())) <= 1e-9 * wireBox(q).size() + 1e-7 * w.k) == closed && follows(r[i], 1e-7 * wireBox(q).size()); } ok(good, s + ":" + t); ok(shut, s + ": in one piece, " + (closed ? "closed" : "open")); } catch (const FastError& x) { ok(false, s + ": " + x.kind + " " + x.what()); } } }

static void known() {
  const Frame F; const Path sq = linePath({{0, 0, 0}, {10, 0, 0}, {10, 10, 0}, {0, 10, 0}}, true), L = linePath({{0, 0, 0}, {10, 0, 0}, {10, 4, 0}, {4, 4, 0}, {4, 10, 0}, {0, 10, 0}}, true);
  gives("a line", linePath({{0, 0, 0}, {10, 0, 0}}), 2, {10}, false); gives("a square inwards", sq, 2, {24}, true); gives("a square outwards, sharp", sq, -2, {56}, true); gives("outwards, round", sq, -2, {40 + 4 * PI}, true, Corner::Round); gives("outwards, cut", sq, -2, {40 + 8 * std::sqrt(2)}, true, Corner::Chamfer); gives("an L inwards", L, 1, {32}, true); gives("an L inwards, round inside", L, 1, {32 - 2 + PI / 2}, true, Corner::Round); gives("an L outwards", L, -1, {48}, true); gives("an open L to its inside", linePath({{0, 0, 0}, {10, 0, 0}, {10, 10, 0}}), 2, {16}, false); gives("to its outside", linePath({{0, 0, 0}, {10, 0, 0}, {10, 10, 0}}), -2, {24}, false);
  gives("a circle inwards", circlePath(F, 5), 2, {6 * PI}, true); gives("a circle outwards", circlePath(F, 5), -2, {14 * PI}, true); gives("an arc", arcPath(F, 5, 0, 2), 2, {6}, false);
  { const Path r = filletCorners(sq, 2); gives("round corners inwards", r, 1, {24 + 2 * PI}, true); gives("by just their radius", r, 2, {24}, true); gives("by more than their radius", r, 3, {16}, true); gives("outwards", r, -1, {24 + 6 * PI}, true); const Path slot = outlinePath(F, {{0, 0}, {6, 0}, {6, 2}, {0, 2}}, {0, 1, 0, 1}); gives("a slot inwards", slot, 0.5, {12 + PI}, true); gives("a slot outwards", slot, -1, {12 + 4 * PI}, true); }
  { const Path bone = linePath({{0, 0, 0}, {6, 0, 0}, {6, 2, 0}, {10, 2, 0}, {10, 0, 0}, {16, 0, 0}, {16, 6, 0}, {10, 6, 0}, {10, 4, 0}, {6, 4, 0}, {6, 6, 0}, {0, 6, 0}}, true); gives("one with a narrow waist: two", bone, 1.5, {12, 12}, true); gives("while it is wide enough: one", bone, 0.5, {52 - 4}, true); } gives("a square nearly to nothing", sq, 4.999, {0.008}, true);
  for (const auto& x : std::vector<std::pair<Path, double>>{{sq, 5.001}, {circlePath(F, 5), 5.5}, {L, 2.5}, {ellipsePath(F, 5, 3), 3.1}}) refused("nothing is that far inside", "empty", [&] { offsetWire(x.first, x.second); }); refused("no distance", "input", [&] { offsetWire(sq, 0); }); refused("not flat", "flat", [&] { offsetWire(helixPath(F, 2, 2, 5, 1), 1); });
  // Steiner: outwards from a smooth convex curve the length grows by 2 pi d, the area by l d + pi d^2
  for (double d : {0.1, 1.0, 20.0}) { const Path e = ellipsePath(F, 5, 3); const std::vector<Path> r = offsetWire(e, -d); ok(r.size() == 1 && r[0].size() == 1, "round an ellipse: one curve of one piece"); near("its length", wireLength(r[0]), wireLength(e) + TWO_PI * d, 1e-6); near("its area", fwx::areaOf(r[0], F), 15 * PI + wireLength(e) * d + PI * d * d, 1e-6); } { const Path e = ellipsePath(F, 5, 3); const std::vector<Path> r = offsetWire(e, 1); near("inwards, less than it bends", wireLength(r[0]), wireLength(e) - TWO_PI, 1e-6); const std::vector<Path> s = offsetWire(e, 2.5); ok(s.size() == 1 && s[0].size() == 2, "inwards, more: two pieces with corners: " + std::to_string(s.size())); }
  near("the side of a point", wireSide(sq, {5, 3, 0}), 3, 1e-12); near("outside", wireSide(sq, {5, -3, 0}), -3, 1e-12); near("beyond a corner", wireSide(sq, {13, 14, 0}), -5, 1e-12); { const Path w = interpPath({{0, 0, 0}, {4, 3, 0}, {8, -2, 0}, {12, 1, 0}}); const P3 p{5, 0, 0}; const std::vector<Path> r = offsetWire(w, wireSide(w, p)); double best = 1e300; for (const Path& q : r) { double d; wireFoot(q, p, &d); best = std::min(best, d); } ok(best < 1e-4, "through a point: " + num(best)); } }

static std::vector<P3> chords(const Path& w, int n) { std::vector<P3> c; for (size_t i = 0; i < w.size(); ++i) for (int k = 0; k <= n; ++k) c.push_back(wireAt(w, (double)i + (double)k / n)); return c; }
static double away(const std::vector<P3>& c, const P3& x) { double d = 1e300; for (size_t i = 0; i + 1 < c.size(); ++i) { const P3 v = c[i + 1] - c[i]; const double l = dot(v, v), f = l > 0 ? std::min(1.0, std::max(0.0, dot(x - c[i], v) / l)) : 0; d = std::min(d, dist(x, c[i] + v * f)); } return d; }
static int turns(const std::vector<P3>& c, const P3& x) { int n = 0; for (size_t i = 0; i + 1 < c.size(); ++i) { const P3 &a = c[i], &b = c[i + 1]; if ((a.y <= x.y) != (b.y <= x.y) && a.x + (x.y - a.y) * (b.x - a.x) / (b.y - a.y) > x.x) n += b.y > a.y ? 1 : -1; } return n; }
static void chance(int N) {
  int answered = 0; for (int i = 0; i < N; ++i) {
    const int kind = (int)(g() % 5); Path p; std::vector<P3> v; const size_t n = 4 + g() % 5; for (size_t k = 0; k < n; ++k) { const double a = TWO_PI * ((double)k + U(0.1, 0.8)) / (double)n, r = U(3, 9); v.push_back({r * std::cos(a), r * std::sin(a), 0}); } if (kind == 0) p = linePath(v, true); else if (kind == 1) p = interpPath(v, true); else if (kind == 2) p = splinePath(v, 3, true); else if (kind == 3) p = ellipsePath(frameZ(flat(2), {0, 0, 1}, flat(1)), U(3, 8), U(1, 6)); else { std::vector<P3> q; double x = -8; for (int k = 0; k < 6; ++k) { q.push_back({x, U(-3, 3), 0}); x += U(1.5, 4); } p = interpPath(q); }
    if (kind != 4 && !crossSelf(p).empty()) continue; const double d = U(0.1, 2.5) * (g() % 2 ? 1 : -1); WireOffsetOptions o; o.corner = kind == 0 ? Corner::Round : Corner::Sharp; const std::string w = "chance " + std::to_string(i) + ", kind " + std::to_string(kind) + ", " + num(d); std::vector<Path> r; try { r = offsetWire(p, d, o); } catch (const FastError& e) { if (e.kind != "empty") ok(false, w + ": " + e.kind + " " + e.what()); if (e.kind != "empty" || kind == 4) continue; }
    ++answered; const std::vector<P3> c = chords(p, 1500); double lo = 1e300, hi = 0; bool side = true, row = true; for (const Path& q : r) { row = row && follows(q, 1e-5) && (kind == 4 || dist(fsweep::first(q[0]), fsweep::last(q.back())) < 1e-4); for (int k = 0; k <= 60; ++k) { const P3 x = wireAt(q, (double)q.size() * k / 60); const double a = away(c, x); lo = std::min(lo, a); hi = std::max(hi, a); } const double s = wireSide(p, wireAt(q, 0.37 * (double)q.size())); side = side && s * d > 0; } if (!r.empty()) { ok(lo > std::fabs(d) - 2e-3 && hi < std::fabs(d) + 2e-3, w + ": as far away everywhere: " + num(lo) + " .. " + num(hi)); ok(side, w + ": on its side"); { std::string t; if (!row) for (const Path& q : r) { t += " |"; for (size_t z = 0; z < q.size(); ++z) t += " " + num(dist(fsweep::last(q[z]), fsweep::first(q[(z + 1) % q.size()]))); } ok(row, w + ": in one piece each" + t); } }
    if (kind == 4) continue; std::vector<std::vector<P3>> in; for (const Path& q : r) in.push_back(chords(q, 300)); const int way = turns(c, {0, 0, 0}) >= 0 ? 1 : -1; bool same = true; std::string at; for (int k = 0; k < 300; ++k) { const P3 x = flat(12); const double a = away(c, x); if (std::fabs(a - std::fabs(d)) < 0.02 || a < 0.02) continue; const bool inside = turns(c, x) != 0; int m = 0; for (const auto& q : in) m += turns(q, x); const bool left = way > 0 ? inside : !inside, there = left == (d > 0) && a > std::fabs(d); const bool shrinks = (way > 0) == (d > 0); const bool told = shrinks ? m != 0 : m == 0; if (told != there) { same = false; at = num(x.x) + " " + num(x.y); } } ok(same, w + ": the places beyond it are those further away: " + at); }
  ok(answered > N / 3, "enough of them: " + std::to_string(answered)); }

// a curve through 1,000 points, waving and a little jagged, not crossing itself (no random numbers): its offset took minutes, as the place nearest to a point was looked for among all
// its arcs, each time anew (2026-12-25). The referees as above: every place of the answer d away by chords, on its side
static void crowded() {
  std::vector<P3> v; const int K = 1000; for (int i = 0; i < K; ++i) { const double a = TWO_PI * i / K * 3; v.push_back({a * 3 + 0.05 * std::sin(i * 7.3), 4 * std::sin(a * 5) + 0.05 * std::cos(i * 3.1), 0}); } const Path p = interpPath(v); const double d = 0.1;
  std::vector<Path> r; try { r = offsetWire(p, d); } catch (const FastError& e) { ok(false, std::string("crowded: ") + e.kind + " " + e.what()); return; } ok(!r.empty(), "crowded: some answer");
  const std::vector<P3> c = chords(p, 20 * K); double lo = 1e300, hi = 0; bool side = true; for (const Path& q : r) { for (int k = 0; k <= 200; ++k) { const double a = away(c, wireAt(q, (double)q.size() * k / 200)); lo = std::min(lo, a); hi = std::max(hi, a); } side = side && wireSide(p, wireAt(q, 0.37 * (double)q.size())) * d > 0; }
  ok(lo > d - 2e-3 && hi < d + 2e-3, "crowded: as far away everywhere: " + num(lo) + " .. " + num(hi)); ok(side, "crowded: on its side"); }

// a spiral whose turns lie 1 apart, moved by more than half of that: each turn's copy lies within d of the next turn and never meets its copy, so it was
// not cut there, and was left out whole: "nothing is that far away" (2026-12-25). The referee: the places of the true offset, d to the side of 20,000 places
// of the curve, that are no nearer than d to any of its chords; the length of the runs of them is the length of the answer
static void wound() {
  std::vector<P3> v; const int K = 60; for (int i = 0; i < K; ++i) { const double t = 0.5 + 4 * TWO_PI * i / (K - 1), r = 1 + t / TWO_PI; v.push_back({r * std::cos(t), r * std::sin(t), 0}); } const Path p = interpPath(v); const std::vector<P3> c = chords(p, 6000);
  for (double d : {0.3, 0.55, -0.55, -0.8, 1.2}) { const std::string w = "a spiral by " + num(d); std::vector<Path> r; try { r = offsetWire(p, d); } catch (const FastError& e) { ok(false, w + ": " + e.kind + " " + e.what()); continue; }
    double lo = 1e300, hi = 0, got = 0; for (const Path& q : r) { got += wireLength(q); for (int k = 0; k <= 400; ++k) { const double a = away(c, wireAt(q, (double)q.size() * k / 400)); lo = std::min(lo, a); hi = std::max(hi, a); } } ok(lo > std::fabs(d) - 1e-3 && hi < std::fabs(d) + 1e-3, w + ": as far away everywhere: " + num(lo) + " .. " + num(hi));
    double want = 0; P3 last; bool was = false; const int M = 20000; for (int k = 0; k <= M; ++k) { P3 t; const P3 x = wireAt(p, (double)k / M, &t); const P3 q = x + unit(P3{-t.y, t.x, 0}) * d; const bool in = away(c, q) > std::fabs(d) - 1e-4; if (in && was) want += dist(q, last); was = in; last = q; }
    near(w + ": as long as the true offset", got, want, 0.01); } }

// straight back at an end: it opens on both sides, whichever way the line runs (the sign of half a turn is but rounding)
static void back() {
  for (int i = 0; i < 40; ++i) { const double t = 0.157 * i, c = std::cos(t), s = std::sin(t), k = i % 3 == 0 ? 1e-3 : i % 3 == 1 ? 1 : 1e3; auto at = [&](double x) { return P3{x * c * k + 0.3 * k, x * s * k - 0.7 * k, 0}; }; for (double d : {0.2 * k, -0.2 * k}) { const std::string n = "back, turned by " + num(t) + (d > 0 ? ", left" : ", right"); gives(n, linePath({at(0), at(4), at(1)}), d, {(7 + 0.2 * PI) * k}, false); gives(n + ", closed", linePath({at(0), at(4)}, true), d, {(8 + 0.4 * PI) * k}, true); } } }

int main() {
  const int N = std::getenv("FBO_N") ? std::atoi(std::getenv("FBO_N")) : 120; g.seed(std::getenv("FBO_SEED") ? (unsigned)std::atoi(std::getenv("FBO_SEED")) : 1u);
  known(); back(); chance(N); crowded(); wound(); std::printf("tests_fast_wire_offset: %d checks, %d failed\n", g_n, g_bad); return g_bad ? 1 : 0; }
