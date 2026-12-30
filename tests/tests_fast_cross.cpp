// tests_fast_cross — a border that crosses itself by little: borderCrosses has to say so from some ten times the tolerance on, however rough the border is first drawn, and to
// say nothing of one that only comes near to itself, touches itself, or goes through itself by less than the tolerance. The truth is known: each shape is made d deep.
#include "fast/fb_check.hpp"
#include "fast/fb_make.hpp"
#include "fast/fb_affine.hpp"
#include <array>
#include <chrono>
#include <cstdio>
#include <random>
using namespace fb;
static int g_n = 0, g_bad = 0;
static void ok(bool c, const std::string& w) { ++g_n; if (!c) { ++g_bad; std::printf("FAILED %s\n", w.c_str()); } }
static std::mt19937 g; static double U(double a, double b) { return std::uniform_real_distribution<double>(a, b)(g); }
struct B { Solid S; Frame f; std::vector<std::vector<int>> r; int v(P3 p) { S.v.push_back({p, 0}); return (int)S.v.size() - 1; } P3 at(double x, double y) { return f.at(x, y, 0); }
  void line(int a, int b) { Edge e; e.v0 = a; e.v1 = b; const P3 p = S.v[(size_t)a].p, q = S.v[(size_t)b].p; e.c.f = f; e.c.f.o = p; e.c.f.x = unit(q - p); e.t1 = dist(p, q); S.e.push_back(e); r.back().push_back((int)S.e.size() - 1); }
  void quad(int a, P3 m, int b) { Edge e; e.v0 = a; e.v1 = b; e.c.kind = Curve::BSpline; e.c.k.deg = 2; e.c.k.t = {0, 0, 0, 1, 1, 1}; e.c.cp = {S.v[(size_t)a].p, m, S.v[(size_t)b].p}; S.e.push_back(e); r.back().push_back((int)S.e.size() - 1); }
  Domain dom(double tol) { S.tol = tol; Face F; F.s.f = f; for (auto& x : r) { Ring q; for (int e : x) q.h.push_back({e, false}); F.rings.push_back(q); } S.f = {F}; return faceDomain(S, 0); } };
// y = x^2 / 2R + c between x = -w and w: its middle control point is at (0, c - w^2 / 2R)
static void bow(B& b, int p, int q, double w, double R, double c) { b.quad(p, b.at(0, c - w * w / (2 * R)), q); }
// 0: a bow into a straight side. 1: two bows bent the same way, R and R'. 2: a round hole through a straight side. 3: a thin wedge's tip through a bow
static B shape(int kind, double d, bool turned) {
  B b; b.f = turned ? frameZ({U(-1, 1), U(-1, 1), U(-1, 1)}, {U(-1, 1), U(-1, 1), 1}) : Frame{}; const double s = U(-0.4, 0.4); if (!turned) b.f.o = {s, 0, 0}; const double w = U(0.7, 1); b.r.push_back({});
  if (kind <= 1) { const double R = U(0.5, 4), h = w * w / (2 * R) - d, R1 = kind ? R * U(1.2, 4) : 0, h1 = kind ? w * w / (2 * R1) : 0; const double e = U(0.1, 0.4); const int p0 = b.v(b.at(-w - e, h1)), a0 = b.v(b.at(-w, h1)), a1 = b.v(b.at(w, h1)), p1 = b.v(b.at(w + e, h1)), c1 = b.v(b.at(w, h)), c0 = b.v(b.at(-w, h)), t1 = b.v(b.at(w + e, h + 0.2)), t0 = b.v(b.at(-w - e, h + 0.2)); (void)c1; (void)c0;
    b.line(p0, a0); if (kind) bow(b, a0, a1, w, R1, 0); else b.line(a0, a1); b.line(a1, p1); b.line(p1, t1); b.line(t1, c1); { Edge x; x.v0 = c1; x.v1 = c0; x.c.kind = Curve::BSpline; x.c.k.deg = 2; x.c.k.t = {0, 0, 0, 1, 1, 1}; x.c.cp = {b.at(w, h), b.at(0, -d - w * w / (2 * R)), b.at(-w, h)}; b.S.e.push_back(x); b.r[0].push_back((int)b.S.e.size() - 1); } b.line(c0, t0); b.line(t0, p0); }
  else if (kind == 2) { const double r = U(0.1, 0.4); const int q0 = b.v(b.at(-w, 0)), q1 = b.v(b.at(w, 0)), q2 = b.v(b.at(w, 1)), q3 = b.v(b.at(-w, 1)); b.line(q0, q1); b.line(q1, q2); b.line(q2, q3); b.line(q3, q0); b.r.push_back({}); Edge x; x.c.kind = Curve::Circle; x.c.f = b.f; x.c.f.o = b.at(U(-0.2, 0.2), r - d); x.c.f.y = b.f.y * -1; x.c.f.z = b.f.z * -1; x.c.r = x.c.r2 = r; x.t1 = TWO_PI; x.v0 = x.v1 = b.v(x.c.f.o + x.c.f.x * r); b.S.e.push_back(x); b.r[1].push_back((int)b.S.e.size() - 1); }
  else { const double R = U(0.5, 2), h = w * w / (2 * R), x = U(-0.4, 0.4) * w, y = x * x / (2 * R) - d, t = U(0.02, 0.2); const int a0 = b.v(b.at(-w, h)), a1 = b.v(b.at(w, h)), t1 = b.v(b.at(w, h + 0.5)), c1 = b.v(b.at(x + t, h + 0.5)), m = b.v(b.at(x, y)), c0 = b.v(b.at(x - t, h + 0.5)), t0 = b.v(b.at(-w, h + 0.5)); bow(b, a0, a1, w, R, 0); b.line(a1, t1); b.line(t1, c1); b.line(c1, m); b.line(m, c0); b.line(c0, t0); b.line(t0, a0); }
  return b; }
// a border that goes out and comes back on itself. 0: past a corner and back. 1: a tooth whose back lies on a side. 2: the same, two teeth. 3: a sound notch, its tip on a side
static B hair(int kind, double L, bool turned) {
  B b; b.f = turned ? frameZ({U(-1, 1), U(-1, 1), U(-1, 1)}, {U(-1, 1), U(-1, 1), 1}) : Frame{}; b.r.push_back({}); const double w = U(0.6, 1), h = U(0.6, 1); std::vector<std::array<double, 2>> p;
  if (kind == 0) p = {{0, 0}, {w + L, 0}, {w, 0}, {w, h}, {0, h}};
  else if (kind <= 2) { const double m = L * h; p = {{0, h}, {0, 0}, {w, 0}, {w, 0.1 * h}, {0, 0.1 * h}, {0, 0.1 * h + m}, {w, 0.1 * h + m}}; if (kind == 2) { p.push_back({w, 0.5 * h}); p.push_back({0, 0.5 * h}); p.push_back({0, 0.5 * h + m}); p.push_back({w, 0.5 * h + m}); } p.push_back({w, h}); }
  else p = {{0, 0}, {w, 0}, {w, h}, {0.5 * w + 0.5 * L, h}, {0.4 * w, 0}, {0.5 * w - 0.5 * L, h}, {0, h}};
  std::vector<int> v; for (auto& q : p) v.push_back(b.v(b.at(q[0], q[1]))); for (size_t i = 0; i < v.size(); ++i) b.line(v[i], v[(i + 1) % v.size()]); return b; }
// two rings round a cylinder: a circle, and a plane's cut that comes down to d below it at one place
static Solid sleeve(double d, double tol) {
  const double r = U(0.3, 2), t = U(0.05, 1), q = U(0, TWO_PI); Solid S; S.tol = tol; Frame f = frameZ({U(-1, 1), U(-1, 1), U(-1, 1)}, {U(-1, 1), U(-1, 1), 1}); const P3 x = f.x * std::cos(q) + f.y * std::sin(q); f.y = cross(f.z, x); f.x = x;
  for (int k = 0; k < 2; ++k) { Edge e; e.c.f = f; e.t1 = TWO_PI; e.v0 = e.v1 = k; if (!k) { e.c.kind = Curve::Circle; e.c.r = e.c.r2 = r; } else { e.c.kind = Curve::Ellipse; e.c.f.o = f.o + f.z * (t * r - d); const P3 a = f.x * r - f.z * (t * r); e.c.r = norm(a); e.c.r2 = r; e.c.f.x = unit(a); e.c.f.z = cross(e.c.f.x, f.y); } S.v.push_back({e.c.eval(0), 0}); S.e.push_back(e); }
  Face F; F.s.kind = Surf::Cylinder; F.s.f = f; F.s.r = r; F.rings = {Ring{{{0, false}}, -1}, Ring{{{1, true}}, -1}}; S.f = {F}; return S; }

// two edges that run a twentieth of the tolerance apart all the way, one of them in two parts, so that their pieces do not match: drawn as polylines they cross at thousands of places
// crossed: at one end of them the border goes through itself besides, by far
static B along(double tol, bool crossed = false) {
  B b; b.f = frameZ({U(-1, 1), U(-1, 1), U(-1, 1)}, {U(-1, 1), U(-1, 1), 1}); b.r.push_back({}); const double R = U(0.5, 1), w = U(0.7, 1), k = 1 / (2 * R), h = k * w * w, z = 0.05 * tol, m = U(-0.3, 0.3) * w;
  const int a0 = b.v(b.at(-w, h)), a1 = b.v(b.at(w, h)), r1 = b.v(b.at(w + 0.2, h)), t1 = b.v(crossed ? b.at(w + 0.1, h - 0.1) : b.at(w + 0.2, h + 0.3)), s1 = b.v(crossed ? b.at(w + 0.1, h + 0.3) : b.at(w, h + 0.3)), c1 = b.v(b.at(w, h + z)), c = b.v(b.at(m, k * m * m + z)), c0 = b.v(b.at(-w, h + z)), t0 = b.v(b.at(-w, h + 0.3)), u0 = b.v(b.at(-w - 0.2, h + 0.3)), l0 = b.v(b.at(-w - 0.2, h));
  bow(b, a0, a1, w, R, 0); b.line(a1, r1); b.line(r1, t1); b.line(t1, s1); b.line(s1, c1); b.quad(c1, b.at(0.5 * (w + m), k * w * m + z), c); b.quad(c, b.at(0.5 * (m - w), -k * w * m + z), c0); b.line(c0, t0); b.line(t0, u0); b.line(u0, l0); b.line(l0, a0); return b; }

// a round hole in a disc (or, out: a disc beside a hole), gap apart where they are nearest (below 0: they cross), of one arc or of two
static B rings(double gap, bool out) {
  B b; b.f = frameZ({U(-1, 1), U(-1, 1), U(-1, 1)}, {U(-1, 1), U(-1, 1), 1}); const double R = U(0.5, 2), r = out ? U(0.3, 2) : R * U(0.3, 0.999), q = U(0, TWO_PI), d = out ? R + r + gap : std::fabs(R - r - gap); if (!out && R - r - gap < 0) return rings(gap, out);
  for (int k = 0; k < 2; ++k) { b.r.push_back({}); const int n = 1 + (int)(g() % 2); Curve c; c.kind = Curve::Circle; c.f = b.f; c.f.o = b.at(k * d * std::cos(q), k * d * std::sin(q)); if (k) { c.f.y = c.f.y * -1; c.f.z = c.f.z * -1; } c.r = c.r2 = k ? r : R; const double s = U(0, 3); std::vector<int> v; for (int i = 0; i < n; ++i) v.push_back(b.v(c.eval(s + i * TWO_PI / n)));
    for (int i = 0; i < n; ++i) { Edge e; e.c = c; e.t0 = s + i * TWO_PI / n; e.t1 = s + (i + 1) * TWO_PI / n; e.v0 = v[(size_t)i]; e.v1 = v[(size_t)((i + 1) % n)]; b.S.e.push_back(e); b.r.back().push_back((int)b.S.e.size() - 1); } }
  return b; }

int main() {
  // circles are told apart by their radii and centres (circlesApart): told only where they are, and what crosses is told as before
  const int M = 12;
  for (bool out : {false, true}) for (double tol : {1e-9, 1e-7, 1e-5}) for (double by : {1e4, 1e2, 10.0, 2.5, 1.5, 0.0, -30.0, -1e2, -1e3, -1e4}) { const double gap = by * tol; if (std::fabs(gap) > 0.02) continue; int told = 0, apart = 0; for (int i = 0; i < M; ++i) { g.seed((unsigned)(i * 7919 + out)); B b = rings(gap, out); const Domain D = b.dom(tol); UV z; told += borderCrosses(D, tol, z); const Curve &x = b.S.e[0].c, &y = b.S.e.back().c; apart += circlesApart(x, y, tol) + circlesApart(y, x, tol); }
    const std::string w = std::string(out ? "a disc beside a hole" : "a hole in a disc") + ", " + std::to_string(by) + " tolerances apart, tolerance " + std::to_string(tol * 1e9) + "e-9"; ok(told == (by < 0 ? M : 0), w + ": told to cross " + std::to_string(told) + " of " + std::to_string(M)); ok(apart == (by > 2 ? 2 * M : 0), w + ": told apart " + std::to_string(apart) + " of " + std::to_string(2 * M)); }
  { Curve a, b; a.kind = b.kind = Curve::Circle; a.r = a.r2 = 1; b.r = b.r2 = 0.5; ok(circlesApart(a, b, 1e-6), "one circle in another"); b.f.o = {0, 0, 1e-3}; ok(!circlesApart(a, b, 1e-6), "a circle above the other's plane is not told of"); b.f = frameZ({}, {1e-3, 0, 1}); ok(!circlesApart(a, b, 1e-6), "a circle that leans is not told of"); b = a; ok(!circlesApart(a, b, 1e-6), "the same circle twice is not told apart"); b.kind = Curve::Ellipse; b.r2 = 0.5; ok(!circlesApart(a, b, 1e-6), "an ellipse is not told of"); }
  const int N = 100; const char* K[] = {"a bow into a line", "a bow in a bow", "a hole over a side", "a wedge through a bow", "two rings round a cylinder"};
  for (int k = 0; k < 5; ++k) for (bool free : {false, true}) for (double tol : {1e-6, 1e-4}) for (double by : {-1e3, -10.0, -1.0, 0.0, 1.0, 30.0, 1e2, 1e3, 1e4}) { const double d = by * tol; if (std::fabs(d) > 0.03) continue; int told = 0, n = 0; for (int i = 0; i < N; ++i) { g.seed((unsigned)(i * 7919 + k)); Solid S; if (k < 4) { B b = shape(k, d, true); b.dom(tol); S = b.S; } else S = sleeve(d, tol); if (free) { S = nurbsSolid(S); S.tol = tol; } const Domain D = faceDomain(S, 0); UV z; ++n; told += borderCrosses(D, tol, z); }
      const std::string nm = std::string(K[k]) + (free ? ", free form" : "") + ", " + std::to_string(by) + " tolerances of " + std::to_string(tol) + " deep: told " + std::to_string(told) + " of " + std::to_string(n); ok(by > 1 ? told == n : told == 0, nm); }
  // (edges that lie on one another cross or not as the rounding has it: about half of these are told, and none of those along the axes. That none at all is told must not come back)
  for (int k = 0; k < 4; ++k) for (double L : {1e-4, 1e-2, 0.3}) { int told = 0; for (int i = 0; i < 2 * N; ++i) { g.seed((unsigned)(i * 7919 + k)); B b = hair(k, L, true); UV z; const Domain D = b.dom(1e-6); told += borderCrosses(D, 1e-6, z); } ok(k < 3 ? told > N / 2 : told == 0, "a border back on itself, " + std::to_string(k) + ", " + std::to_string(L) + " long: told " + std::to_string(told) + " of " + std::to_string(2 * N)); }
#ifdef __SANITIZE_ADDRESS__
  const double soon = 30;  // (the checks of the memory make it some ten times slower: only the time differs)
#else
  const double soon = 3;
#endif
  // no crossing, and told so soon: each place where the polylines cross must not look at all of both edges again
  { double most = 0; int told = 0; for (int i = 0; i < 10; ++i) { g.seed((unsigned)(i * 7919)); B b = along(1e-9); const Domain D = b.dom(1e-9); UV z; const auto t = std::chrono::steady_clock::now(); told += borderCrosses(D, 1e-9, z); most = std::max(most, std::chrono::duration<double>(std::chrono::steady_clock::now() - t).count()); }
    std::printf("two edges along one another: %.2f s at most\n", most); ok(told == 0, "two edges a twentieth of the tolerance apart: told " + std::to_string(told) + " of 10"); ok(most < soon, "two edges along one another take " + std::to_string(most) + " s"); }
  // (drawn finer as a whole, as it once was, such a border took from 7 s to more than could be waited for: a tool of a blend, two edges along one another all round a ring and two others that cross)
  { double most = 0; int told = 0; for (int i = 0; i < 10; ++i) { g.seed((unsigned)(i * 7919)); B b = along(1e-9, true); const Domain D = b.dom(1e-9); UV z; const auto t = std::chrono::steady_clock::now(); told += borderCrosses(D, 1e-9, z); most = std::max(most, std::chrono::duration<double>(std::chrono::steady_clock::now() - t).count()); }
    std::printf("the same, and a crossing beside: %.2f s at most\n", most); ok(told == 10, "a crossing beside two edges along one another: told " + std::to_string(told) + " of 10"); ok(most < soon, "a crossing beside two edges along one another takes " + std::to_string(most) + " s"); }
  std::printf("tests_fast_cross: %d checks, %d failed\n", g_n, g_bad); return g_bad != 0; }
