// tests_fast_refit_trim — trimmed edges that become natural sides (include/ek/fast/fb_refit_trim.hpp).
//   FBT_N=n   random ones (default 60)   FBT_SEED=s
// The referees: points of the new face held against the old surface and the old face's border against the new sides, both measured here; areas; the two halves of a split share one edge to the
// last digits, and joined they are one sheet; every new face is whole: nothing of it is trimmed.
#include "fast/fb_extrude.hpp"
#include "fast/fb_refit_trim.hpp"
#include "fast/fb_sew.hpp"
#include "fast/fb_wire_cross.hpp"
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
static int edgeAt(const Solid& S, const P3& p) { int r = -1; double b = 1e300; for (size_t e = 0; e < S.e.size(); ++e) { double d; closestOnCurve(S.e[e].c, S.e[e].t0, S.e[e].t1, p, &d); if (d < b) { b = d; r = (int)e; } } return r; }

// a wavy patch, n x n control points, about 10 k wide
static Solid wavy(const Frame& f, double k, double high, int n = 6, int du = 3, int dv = 3) {
  Surf s; s.kind = Surf::BSpline; auto knots = [&](int d) { Knots q; q.deg = d; for (int i = 0; i <= d; ++i) q.t.push_back(0); for (int i = 1; i < n - d; ++i) q.t.push_back((double)i / (n - d)); for (int i = 0; i <= d; ++i) q.t.push_back(1); return q; }; s.ku = knots(du); s.kv = knots(dv); for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) s.cp.push_back(f.at(10 * k * i / (n - 1), 10 * k * j / (n - 1), k * U(-high, high))); return naturalSheet(s, 0, 1, 0, 1); }

// is the new face the old one: how far apart, both ways
static void same(const std::string& w, const Solid& a, const Solid& b, double tol) {
  const Surf &s = a.f[0].s; double off = 0; const Domain D = faceDomain(b, 0); const flocal::Bounds q = flocal::boundsOf(b, 0); int in = 0; for (int i = 0; i <= 14; ++i) for (int j = 0; j <= 14; ++j) { const UV h{q.u0 + (q.u1 - q.u0) * i / 14, q.v0 + (q.v1 - q.v0) * j / 14}; const P3 p = b.f[0].s.eval(h.u, h.v); if (D.where(p, 0) < 0) continue; ++in; const UV z = s.nearest(p); off = std::max(off, dist(s.eval(z.u, z.v), p)); } ok(in > 50, w + ": there is a face");
  for (int k = 0; k < 2; ++k) { const Solid &x = k ? b : a, &y = k ? a : b; for (const Edge& e : x.e) for (int i = 0; i <= 40; ++i) { const P3 p = e.c.eval(e.t0 + (e.t1 - e.t0) * i / 40); double d = 1e300; for (const Edge& o : y.e) { double z; closestOnCurve(o.c, o.t0, o.t1, p, &z); d = std::min(d, z); } off = std::max(off, d); } }
  ok(off <= tol, w + ": off by " + num(off / tol) + " of the tolerance"); near(w + ": the area", fastArea(b), fastArea(a), 1e-3); std::string why; CheckOptions o; o.sheet = true; ok(fastCheck(b, &why, o), w + ": sound: " + why); Surf whole; ok(b.f[0].s.closedU || b.f[0].s.closedV || wholeFace(b, 0, whole), w + ": nothing is trimmed");
  P3 n, m; for (const auto& f : measureSolid(a).faces) n = n + f.n; for (const auto& f : measureSolid(b).faces) m = m + f.n; if (norm(n) > 0.1 * fastArea(a)) ok(dot(n, m) > 0, w + ": it looks the same way"); }

static void known() {
  const Frame T = frameZ({3, -2, 5}, {1, 2, 2}, {1, 0, 1}); for (const Frame& f : {Frame(), T}) for (double k : {1.0, 1e-3, 1e4}) { const std::string z = "scale " + num(k) + ": "; auto P = [&](double x, double y, double h = 0) { return f.at(x * k, y * k, h * k); }; RefitTrimOptions o; o.tol = 1e-3 * k; auto poly = [&](std::vector<P3> l) { return planarSheets({linePath(l, true)})[0]; };
    run(z + "a flat face cut slanting", [&](const std::string& w) { const Solid S = poly({P(0, 0), P(10, 0), P(10, 7), P(0, 4)}); refused(w + ": four straight sides are natural ones", "miss", [&] { refitTrim(S, edgeAt(S, P(5, 5.5)), o); }); });
    run(z + "a flat face with a bowed side", [&](const std::string& w) { std::vector<P3> l; for (int i = 0; i <= 20; ++i) l.push_back(P(10 - .5 * i, 6 + std::sin(.3 * i))); Path p = linePath({P(0, l.size() ? 0 : 0), P(10, 0)}); p.push_back(linePath({P(10, 0), l[0]})[0]); const Path q = interpPath(l); p.insert(p.end(), q.begin(), q.end()); p.push_back(linePath({l.back(), P(0, 0)})[0]); const Solid S = planarSheets({p})[0]; RefitTrimReport r; const Solid N = refitTrim(S, edgeAt(S, l[10]), o, &r); same(w, S, N, 1.2 * o.tol); near(w + ": the area, closely", fastArea(N), fastArea(S), 1e-4); refused(w + ": a side of it", "partway", [&] { refitTrim(planarSheets({p, circlePath({P(5, 3), f.x, f.y, f.z}, k)})[0], edgeAt(S, l[10]), o); }); });
    run(z + "a pipe cut slanting", [&](const std::string& w) { const Solid c = makeCylinder(f, 2 * k, 10 * k); int side = 0; while (c.f[(size_t)side].s.kind != Surf::Cylinder) ++side; const Solid pipe = faceSheet(c, side); const P3 n = unit(f.z * 2 + f.x); const Frame q = frameZ(P(0, 0, 6), n); const auto l = splitSheet(pipe, {planeSheet({q.at(-20 * k, -20 * k, 0), q.x, q.y, q.z}, 40 * k, 40 * k)}); ok(l.size() == 2, w + ": two"); const Solid& S = l[pieceAt(l, P(2, 0, 1))]; RefitTrimReport r; const Solid N = refitTrim(S, edgeAt(S, P(0, 2, 6)), o, &r); same(w, S, N, 1.2 * o.tol); near(w + ": by formula", fastArea(N), 24 * PI * k * k, 1e-3); ok(N.f[0].s.closedV || N.f[0].s.closedU, w + ": round still"); });
    g.seed(5); const Solid W = wavy(f, k, .8); std::vector<P3> c; for (int i = 0; i <= 12; ++i) c.push_back(P(6 + 1.5 * std::sin(.5 * i), -1 + i, 3)); const Path curve = interpPath(c);
    run(z + "a wavy face", [&](const std::string& w) { Drawn d; d.w = pullWire(curve, W, 0); d.off = 1e-5 * k; const auto l = splitSheet(W, {}, {}, d); ok(l.size() == 2, w); for (const Solid& S : l) { const int e = edgeAt(S, wireAt(d.w[0], .5)); for (double t : {1e-2, 1e-3, 1e-4}) { o.tol = t * k; RefitTrimReport r; const Solid N = refitTrim(S, e, o, &r); same(w + " within " + num(t), S, N, 1.2 * o.tol + 1e-5 * k); ok(r.off <= o.tol, w + ": what is told: " + num(r.off / k)); } } o.tol = 1e-3 * k; });
    run(z + "a wavy face cut and laid down anew", [&](const std::string& w) { RefitTrimReport r; const auto l = splitRefit(W, curve, o, &r); ok(l.size() == 2, w); double a = 0; for (const Solid& S : l) a += fastArea(S); near(w + ": the area", a, fastArea(W), 1e-3); int hit = 0; for (const Edge& x : l[0].e) for (const Edge& y : l[1].e) { double d = 0; for (int i = 0; i <= 30; ++i) { double q; closestOnCurve(y.c, y.t0, y.t1, x.c.eval(x.t0 + (x.t1 - x.t0) * i / 30), &q); d = std::max(d, q); } hit += d < 1e-10 * k; } ok(hit == 1, w + ": one edge is the same"); const auto j = joinSheets(l); ok(j.size() == 1 && j[0].f.size() == 2, w + ": joined"); });
    refused(z + "all of a face", "miss", [&] { refitTrim(W, 0, o); }); refused(z + "a curve that ends within", "miss", [&] { splitRefit(W, linePath({P(3, 3, 3), P(6, 6, 3)}), o); }); refused(z + "a ring", "partway", [&] { splitRefit(W, circlePath({P(5, 5, 3), f.x, f.y, f.z}, 2 * k), o); }); refused(z + "a corner cut off", "partway", [&] { splitRefit(W, linePath({P(-1, 4, 3), P(4, -1, 3)}), o); });
    { const Solid S = wavy(f, k, 0.3); const Path bend = linePath({P(5, -1, 3), P(7, 5, 3), P(5, 11, 3)}); refused(z + "a corner in the edge", "kinked", [&] { splitRefit(S, bend, o); }); } } }

static void random(int N, unsigned seed) {
  int done = 0, far = 0; for (int i = 0; i < N; ++i) { g.seed(seed * 33331u + (unsigned)i); const double k = std::pow(10, U(-3, 4)); const Frame f = frameZ(any(10 * k), any(1) + P3{0, 0, 2}, any(1) + P3{3, 0, 0}); const std::string w = "random " + std::to_string(i); const Solid W = wavy(f, k, U(.1, 1), 5 + (int)(g() % 5), 2 + (int)(g() % 3), 2 + (int)(g() % 3)); const bool turn = g() % 2; std::vector<P3> c; const double m = U(3, 7); for (int j = 0; j <= 6; ++j) { const double a = m + U(-1, 1), b = -1 + 2.0 * j; c.push_back(turn ? f.at(b * k, a * k, 3 * k) : f.at(a * k, b * k, 3 * k)); } RefitTrimOptions o; o.tol = std::pow(10, U(-4, -2)) * k; o.degS = g() % 2 ? 0 : 4; o.along = f.z;
    try { RefitTrimReport r; const auto l = splitRefit(W, interpPath(c), o, &r); ++done; ok(l.size() == 2 && r.off <= o.tol && r.along == turn, w + ": told: " + num(r.off / o.tol)); double a = 0; for (const Solid& S : l) { a += fastArea(S); Surf q; ok(wholeFace(S, 0, q), w + ": whole"); double off = 0; for (int x = 0; x <= 12; ++x) for (int y = 0; y <= 12; ++y) { const Surf& s = S.f[0].s; const P3 p = s.eval(s.ku.lo() + (s.ku.hi() - s.ku.lo()) * x / 12, s.kv.lo() + (s.kv.hi() - s.kv.lo()) * y / 12); const UV h = W.f[0].s.nearest(p); off = std::max(off, dist(W.f[0].s.eval(h.u, h.v), p)); } ok(off <= 1.1 * o.tol, w + ": off the old face by " + num(off / o.tol)); } near(w + ": the area", a, fastArea(W), 5e-3); ok(joinSheets(l).size() == 1, w + ": they meet"); } catch (const FastError& e) { ++far; std::printf("  %s: %s: %s\n", w.c_str(), e.kind.c_str(), e.what()); } }
  std::printf("  laid down %d of %d, refused %d\n", done, N, far); ok(far <= N / 20, "random: refused " + std::to_string(far)); }

int main() { const char *n = std::getenv("FBT_N"), *s = std::getenv("FBT_SEED"); known(); random(n ? std::atoi(n) : 60, s ? (unsigned)std::atoi(s) : 1); std::printf("tests_fast_refit_trim: %d checks, %d failed\n", g_n, g_bad); return g_bad != 0; }
