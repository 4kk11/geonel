// tests_fast_through — a face that runs through another one far from every edge they share (include/ek/fast/fb_through.hpp, fb_cross.hpp), and what must not be told so.
//   FBL_N=n   random ones of each kind (default 40)   FBL_SEED=s
// The referees: two solids laid into one another as they are, where a formula for each says how deep a point lies in it: a surface with places well inside the other solid and places well outside goes
// through its surface; one with neither does not. fastCheck, which has to be content with what is broken so. For the inside of a face of a torus: the rectangle in (u, v) that it is.
#include "fast/fb_boolean.hpp"
#include "fast/fb_fillet.hpp"
#include "fast/fb_place.hpp"
#include "fast/fb_make.hpp"
#include "fast/fb_sweep.hpp"
#include "fast/fb_wire.hpp"
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <numeric>
#include <random>
using namespace fb;
static int g_n = 0, g_bad = 0;
static void ok(bool c, const std::string& w) { ++g_n; if (!c && ++g_bad < 60) std::printf("FAILED %s\n", w.c_str()); }
static std::mt19937 g;
static double U(double a, double b) { return a + (b - a) * (g() / 4294967296.0); }
static P3 any(double r) { const double x = U(-r, r), y = U(-r, r), z = U(-r, r); return {x, y, z}; }
static Frame somewhere(double r) { Frame f; do f = frameZ(any(r), any(1), any(1)); while (!(std::fabs(norm(f.x) - 1) < 1e-6 && std::fabs(norm(f.z) - 1) < 1e-6)); return f; }

// a solid with how far inside a point is (below 0: outside, by no more than told)
struct Body { Solid S; std::function<double(const P3&)> deep; };
static const char* const KIND[] = {"box", "cylinder", "cone", "ball", "ring"};
static Body body(int k, const Frame& f, double s) {
  Body b; if (k == 0) { const double x = s * U(0.8, 2), y = s * U(0.8, 2), z = s * U(0.8, 2); Frame h = f; h.o = f.o - f.x * (x / 2) - f.y * (y / 2) - f.z * (z / 2); b.S = makeBox(h, x, y, z); b.deep = [=](const P3& p) { const P3 l = f.local(p); return std::min({x / 2 - std::fabs(l.x), y / 2 - std::fabs(l.y), z / 2 - std::fabs(l.z)}); }; }
  else if (k <= 2) { const double r = s * U(0.3, 1), h = s * U(0.8, 3), t = k == 2 ? s * U(0.1, 1) : r; Frame q = f; q.o = f.o - f.z * (h / 2); b.S = k == 1 ? makeCylinder(q, r, h) : makeCone(q, r, t, h); b.deep = [=](const P3& p) { const P3 l = q.local(p); const double c = h / std::hypot(h, t - r); return std::min({l.z, h - l.z, (r + (t - r) * l.z / h - std::hypot(l.x, l.y)) * c}); }; }
  else if (k == 3) { const double r = s * U(0.4, 1.2); b.S = makeSphere(f, r); b.deep = [=](const P3& p) { return r - dist(p, f.o); }; }
  else { const double R = s * U(0.8, 1.5), r = s * U(0.2, 0.7); b.S = makeTorus(f, R, r); b.deep = [=](const P3& p) { const P3 l = f.local(p); return r - std::hypot(std::hypot(l.x, l.y) - R, l.z); }; }
  return b; }
// the two as one, and which face is whose
static Solid beside(const Solid& A, const Solid& B, std::vector<int>& from) {
  Solid R = A; R.tol = std::max(A.tol, B.tol); const int nv = (int)R.v.size(), ne = (int)R.e.size(); R.v.insert(R.v.end(), B.v.begin(), B.v.end()); for (Edge e : B.e) { e.v0 += nv; e.v1 += nv; R.e.push_back(e); }
  for (Face f : B.f) { for (Ring& r : f.rings) { if (r.pole >= 0) r.pole += nv; for (Half& h : r.h) h.e += ne; } R.f.push_back(f); } from.assign(A.f.size(), 0); from.resize(R.f.size(), 1); return R; }
static bool through(const Solid& R, const std::vector<int>& from, Crossing* where = nullptr) {
  std::vector<Box> b; std::vector<std::unique_ptr<Domain>> d(R.f.size()); for (size_t i = 0; i < R.f.size(); ++i) { b.push_back(faceBox(R, (int)i)); b.back().grow(1.5 * R.tol); }
  return runsThrough(R, from, b, [&](int f) -> const Domain& { auto& q = d[(size_t)f]; if (!q) q.reset(new Domain(faceDomain(R, f))); return *q; }, R.tol, where); }
static void places(const Solid& S, std::vector<P3>& p) { for (int f = 0; f < (int)S.f.size(); ++f) for (const Spot& s : gridOn(S, f, 40, 40)) if (s.on) p.push_back(s.f.o); for (const Edge& e : S.e) for (int i = 0; i <= 40; ++i) p.push_back(e.c.eval(e.t0 + (e.t1 - e.t0) * i / 40)); }

// 1  two solids of every two kinds in one another, as if the Boolean had missed that they meet
static void broken(int N) {
  for (int a = 0; a < 5; ++a) for (int b = a; b < 5; ++b) { int cross = 0, told = 0, flank = 0, saw = 0, clear = 0, sound = 0; for (int i = 0; i < 30 * N && (cross < N || flank < N / 8 || clear < N / 2); ++i) {
      const double size = i % 7 == 6 ? 1e-3 : i % 7 == 5 ? 100 : 1; const Frame f = somewhere(size * (i % 7 == 4 ? 1000 : 1)); Frame h = somewhere(1); h.o = f.o + any(1.6 * size); const Body A = body(a, f, size), B = body(b, h, size); std::vector<P3> p, q; places(A.S, p); places(B.S, q); double lo[2] = {1e300, 1e300}, hi[2] = {-1e300, -1e300}; for (const P3& x : p) { const double d = B.deep(x); lo[0] = std::min(lo[0], d); hi[0] = std::max(hi[0], d); } for (const P3& x : q) { const double d = A.deep(x); lo[1] = std::min(lo[1], d); hi[1] = std::max(hi[1], d); }
      const double m = 0.02 * size; const bool in = (lo[0] < -m && hi[0] > m) || (lo[1] < -m && hi[1] > m), out = !in && ((hi[0] < -m && hi[1] < -m) || lo[0] > m || lo[1] > m); if (!in && !out) continue; std::vector<int> from; const Solid R = beside(A.S, B.S, from); Crossing c; const bool t = through(R, from, &c); const std::string w = std::string(KIND[a]) + " and " + KIND[b] + " " + std::to_string(i);
      if (out) { ++clear; ok(!t, w + ": apart, or one in the other, and told to run through"); continue; }
      std::string why; const bool s = fastCheck(R, &why); sound += s; ok(s, w + ": fastCheck by itself sees it: " + why); ++cross; told += t; if (t) ok(std::fabs(A.deep(c.p)) < 1e-6 * size && std::fabs(B.deep(c.p)) < 1e-6 * size, w + ": the place told is on both");
      // no edge of the one with places on both sides of the skin of the other: only the insides of faces meet
      bool edge = false; for (int k = 0; k < 2; ++k) for (const Edge& e : (k ? B : A).S.e) { double u = 1e300, v = -1e300; for (int j = 0; j <= 60; ++j) { const double d = (k ? A : B).deep(e.c.eval(e.t0 + (e.t1 - e.t0) * j / 60)); u = std::min(u, d); v = std::max(v, d); } if (v > -0.2 * m && u < 0.2 * m) edge = true; }
      if (!edge) { ++flank; saw += t; } }
    std::printf("%-8s and %-8s: %3d through, %3d told (in the midst of faces %d of %d); %d not, none told\n", KIND[a], KIND[b], cross, told, saw, flank, clear); ok(cross >= N / 2, "enough that run through"); ok((cross - told) * (a == 4 ? 10 : 40) <= cross, std::string(KIND[a]) + " and " + KIND[b] + ": " + std::to_string(cross - told) + " not told");  } }

// 2  the Boolean itself, made blind for the faces that meet: what it puts together then passes fastCheck, and is refused all the same
static void blind(int N) {
  int put = 0, refused = 0; for (int i = 0; i < N; ++i) { const Frame f = somewhere(1); const Solid A = makeBox(f, 4, 4, 1); Frame h = f; h.o = f.o + f.x * U(1, 3) + f.y * U(1, 3) - f.z * U(0.5, 3); const Solid B = i % 3 == 0 ? makeCylinder(h, U(0.2, 0.7), 5) : i % 3 == 1 ? makeCone(h, 0.7, 0.2, 5) : (h.o = h.o + f.z * (dot(f.o - h.o, f.z) + 0.8), makeSphere(h, U(0.3, 0.7)));
    for (Op op : {Op::Union, Op::Intersection, Op::Difference}) { fbool::Job j; j.op = op; j.S[0] = &A; j.S[1] = &B; j.tol = std::max(A.tol, B.tol); try { j.boxes(); if (!j.pairUp()) continue; j.pairs.clear(); for (int s = 0; s < 2; ++s) { j.candE[s].clear(); j.candV[s].clear(); } j.vertices(); j.edgesFaces(); j.edgePieces(); j.sections(); j.splitFaces(); j.classify(); const Solid R = j.assemble(); if (R.f.size() <= std::max(A.f.size(), B.f.size())) continue; ++put; } catch (const FastError& e) { if (std::string(e.what()).find("runs through") != std::string::npos) ++refused; } } }
  std::printf("a Boolean made blind: %d refused for it, %d given\n", refused, put); ok(refused >= N / 4, "the Boolean asks: " + std::to_string(refused)); ok(put == 0, "nothing broken is given"); }

// 3  what must not be told: touching, and walls that go on in one another over an edge they share
static std::vector<std::pair<std::string, Solid>> rounded() {
  std::vector<std::pair<std::string, Solid>> l; auto top = [](const Solid& a, double r) { std::vector<FilletPick> p; double z = -1e300; for (const Edge& e : a.e) z = std::max(z, e.c.eval(0.5 * (e.t0 + e.t1)).z); for (int e = 0; e < (int)a.e.size(); ++e) if (a.e[(size_t)e].c.eval(0.5 * (a.e[(size_t)e].t0 + a.e[(size_t)e].t1)).z > z - 1e-6) { FilletPick q; q.edge = e; q.r = r; p.push_back(q); } return fastFillet(a, p); }; const Path up = linePath({{0, 0, 0}, {0, 0, 5}});
  l.push_back({"a can", top(makeCylinder(Frame{}, 3, 4), 1)}); l.push_back({"an L", top(fastSweep1(up, filletCorners(linePath({{0, 0, 0}, {10, 0, 0}, {10, 4, 0}, {4, 4, 0}, {4, 10, 0}, {0, 10, 0}}, true), 1.9)), 0.7)}); l.push_back({"a step", top(fastSweep1(up, filletCorners(linePath({{0, 0, 0}, {10, 0, 0}, {10, 3, 0}, {7, 3, 0}, {7, 6, 0}, {0, 6, 0}}, true), 1.5)), 0.7)});
  l.push_back({"a pipe", fastSweep1(filletCorners(linePath({{0, 0, 0}, {0, 0, 9}, {9, 0, 9}, {9, 9, 9}}), 3), circlePath(Frame{}, 1))}); { const Solid b = makeBox(Frame{}, 6, 5, 4); std::vector<FilletPick> p; for (int e = 0; e < (int)b.e.size(); ++e) { FilletPick q; q.edge = e; q.r = 1; p.push_back(q); } l.push_back({"a pebble", fastFillet(b, p)}); }
  return l; }
static void touching(int N) {
  long asked = 0; for (const auto& t : rounded()) { ok(t.second.f.size() >= 4, t.first + ": faces"); const double size = boxOf(t.second).size(); for (double eps : {0.0, 1e-9, 1e-7, 1e-6}) for (int i = 0; i < N; ++i) { Solid T = moved(t.second, somewhere(size)); const std::string w = t.first + ", loose by " + std::to_string(eps * 1e9) + "e-9, " + std::to_string(i);
      if (eps > 0) { for (Face& f : T.f) { f.s.f.o = f.s.f.o + unit(any(1)) * (eps * size); if (f.s.kind != Surf::Plane) (f.s.kind == Surf::Torus ? f.s.r2 : f.s.r) += U(-1, 1) * eps * size; } for (Edge& e : T.e) e.tol = std::max(e.tol, 2.2 * eps * size); for (Vertex& v : T.v) v.tol = std::max(v.tol, 3 * eps * size); }
      std::string why; ok(fastCheck(T, &why), w + ": sound: " + why); std::vector<int> l(T.f.size()); std::iota(l.begin(), l.end(), 0); try { Crossing c; const bool x = facesCross(T, l, &c); ok(!x, w + ": facesCross: kinds " + std::to_string(x ? (int)T.f[(size_t)c.a].s.kind : -1) + " and " + std::to_string(x ? (int)T.f[(size_t)c.b].s.kind : -1)); } catch (const FastError& e) { ok(false, w + ": facesCross gives up: " + e.what()); }
      std::vector<int> from; for (size_t f = 0; f < T.f.size(); ++f) from.push_back((int)(g() % 2)); ok(!through(T, from), w + ": runsThrough"); ++asked; } }
  // on one another without crossing: a ball on a wall, a cylinder along a wall, two cylinders side by side, a ball in the hollow of a ring, a cone on its side
  for (int i = 0; i < N; ++i) { const Frame f = somewhere(3); std::vector<std::pair<Solid, Solid>> l; const Solid wall = makeBox(f, 6, 6, 1); auto at = [&](double x, double y, double z, const P3& up) { return frameZ(f.o + f.x * x + f.y * y + f.z * z, f.x * up.x + f.y * up.y + f.z * up.z, f.x * 0.3 + f.y * 0.8 + f.z * 0.4); }; const double r = U(0.3, 1);
    l.push_back({wall, makeSphere(at(3, 3, 1 + r, {0, 0, 1}), r)}); l.push_back({wall, makeCylinder(at(1, 3, 1 + r, {1, 0.2, 0}), r, 3)}); l.push_back({wall, makeTorus(at(3, 3, 1 + r / 2, {0, 0, 1}), 1.5, r / 2)}); { const double a = 0.3; l.push_back({wall, makeCone(at(2, 3, 1 + 0.9 * std::cos(a), {std::cos(a), 0, -std::sin(a)}), 0.9, 0.9 - 2 * std::tan(a), 2)}); }
    l.push_back({makeCylinder(at(0, 0, 0, {0, 0, 1}), 1, 4), makeCylinder(at(1 + r, 0, 1, {0, 0.6, 0.8}), r, 2)}); l.push_back({makeCylinder(at(0, 0, 0, {0, 0, 1}), 1, 4), makeSphere(at(1 + r, 0, 2, {0, 0, 1}), r)}); l.push_back({makeSphere(at(0, 0, 0, {0, 0, 1}), 1), makeSphere(at(1 + r, 0, 0, {0, 0, 1}), r)}); l.push_back({makeTorus(at(0, 0, 0, {0, 0, 1}), 2, 0.5), makeSphere(at(0, 0, 0, {1, 0, 1}), 1.5)});
    int k = 0; for (const auto& t : l) { std::vector<int> from; const Solid R = beside(t.first, t.second, from); ok(!through(R, from), "on one another " + std::to_string(k++) + " " + std::to_string(i)); ++asked; } }
  std::printf("must not be told: %ld\n", asked); }

// 4  places in the line of a rim of a face of a torus, far from that rim (what facesCross stumbled over: the count of the borders between such a place and the inside was one off)
static void rims(int N) {
  long n = 0, bad = 0; for (int k = 0; k < 15 * N; ++k) { const Frame f = k % 5 ? somewhere(50) : Frame{}; const double R = U(5, 6), r = U(1, 2); const int d = 4 * (k % 3 + 1); const auto q = [&](int i) { return i * TWO_PI / d; }; const int a = (int)(g() % (unsigned)d), b = 1 + (int)(g() % (unsigned)(d - 1)), c = (int)(g() % (unsigned)d), e = 1 + (int)(g() % (unsigned)(d - 1)); const double u0 = q(a), u1 = q(a + b), v0 = q(c), v1 = q(c + e);
    Solid S; S.tol = 1e-6; Face F; F.s.kind = Surf::Torus; F.s.f = f; F.s.r = R; F.s.r2 = r; const double x[4] = {u0, u1, u1, u0}, y[4] = {v0, v0, v1, v1}; for (int i = 0; i < 4; ++i) S.v.push_back({F.s.eval(x[i], y[i]), 0}); Ring ring;
    for (int i = 0; i < 4; ++i) { Edge E; E.v0 = i; E.v1 = (i + 1) % 4; E.c.kind = Curve::Circle; const bool along = i % 2 == 0; double t0 = along ? x[i] : y[i], t1 = along ? x[(i + 1) % 4] : y[(i + 1) % 4]; bool rev = false; if (t1 < t0) { std::swap(t0, t1); std::swap(E.v0, E.v1); rev = true; }
      if (along) { E.c.f = f; E.c.f.o = f.o + f.z * (r * std::sin(y[i])); E.c.r = E.c.r2 = R + r * std::cos(y[i]); } else { const P3 z = f.x * std::cos(x[i]) + f.y * std::sin(x[i]); E.c.f.o = f.o + z * R; E.c.f.x = z; E.c.f.y = f.z; E.c.f.z = cross(z, f.z); E.c.r = E.c.r2 = r; } E.t0 = t0; E.t1 = t1; if (g() % 2) { E.c.f.y = E.c.f.y * -1; E.c.f.z = E.c.f.z * -1; E.t0 = -t1; E.t1 = -t0; std::swap(E.v0, E.v1); rev = !rev; } S.e.push_back(E); ring.h.push_back({i, rev}); }
    F.rings.push_back(ring); S.f.push_back(F); const Domain D = faceDomain(S, 0); for (int i = 0; i < 4 * d; ++i) for (int j = 0; j < 4 * d; ++j) { const int how = (int)(g() % 3); const double u = how == 1 ? U(0, TWO_PI) : i * TWO_PI / (4 * d), v = how == 2 ? U(0, TWO_PI) : j * TWO_PI / (4 * d); auto off = [&](double t, double lo, double w) { t -= lo; t -= TWO_PI * std::floor((t + 1e-9) / TWO_PI); return t < 1e-9 || std::fabs(t - w) < 1e-9 ? 0 : t < w ? 1 : -1; };
      const int s = off(u, u0, u1 - u0), t = off(v, v0, v1 - v0), want = s < 0 || t < 0 ? -1 : s == 0 || t == 0 ? 0 : 1; ++n; if (D.where(F.s.eval(u, v), 1e-7) != want) ++bad; } }
  std::printf("places on a torus: %ld, %ld told wrong\n", n, bad); ok(bad == 0, std::to_string(bad) + " places on a torus told wrong"); }

// 5  a square bar with blind holes in all four sides (more than 32 edges to a side, and the long edges of the bar between two such sides: no face with few edges asks for them), and a slab round its middle,
// where there are no holes. Only those four edges run through the slab. A slab with a window as large as the bar and more, and one beyond the end: nothing does
static void holedBar(int N) {
  int told = 0; for (int i = 0; i < N; ++i) { const Frame f = somewhere(3); const double r = U(0.05, 0.12), deep = U(0.1, 0.4), gap = U(0.5, 0.8); const int n = 9 + i % 4; const double L = 2 * n * gap + 6, m = L / 2; Solid pins; auto at = [&](double x, double y, double z) { return f.o + f.x * x + f.y * y + f.z * z; };
    for (int s = 0; s < 4; ++s) for (int e = 0; e < 2; ++e) for (int j = 0; j < n; ++j) for (int k = 0; k < 2; ++k) { const double c[4] = {1, 0, -1, 0}, d[4] = {0, 1, 0, -1}, z = e ? m + 2.5 + j * gap : m - 2.5 - j * gap, w = k ? 0.45 : -0.45, h = 1 - deep; const Frame q = frameZ(at(c[s] * h - d[s] * w, d[s] * h + c[s] * w, z), f.x * c[s] + f.y * d[s]); const Solid P = makeCylinder(q, r, deep + 0.5); if (pins.f.empty()) pins = P; else { std::vector<int> from; pins = beside(pins, P, from); } }
    Frame b = f; b.o = at(-1, -1, 0); const std::string w = "a bar with holes " + std::to_string(i); try { const Solid B = fastBoolean(makeBox(b, 2, 2, L), pins, Op::Difference); size_t many = 0; for (const Face& x : B.f) { size_t c = 0; for (const Ring& q : x.rings) c += q.h.size(); many += c > 32; } ok(many == 4, w + ": sides with many edges: " + std::to_string(many));
      Frame h = f; h.o = at(-3, -3, m - 0.5); const double t = U(-0.2, 0.2); h.z = unit(f.z + f.x * t); h.x = unit(f.x - f.z * t); h.y = f.y; const Solid slab = makeBox(h, 6, 6, 0.6); std::vector<int> from; Crossing c; const Solid R = beside(B, slab, from); const bool x = through(R, from, &c); told += x; ok(x, w + ": through a slab, and not told"); { const Solid Q = beside(slab, B, from); ok(through(Q, from), w + ": the slab first, and not told"); }
      Frame o = f; o.o = at(-1 - 1e-3, -1 - 1e-3, -1); const Solid ring = fastBoolean(makeBox(h, 6, 6, 0.6), makeBox(o, 2 + 2e-3, 2 + 2e-3, L + 2), Op::Difference); const Solid T = beside(B, ring, from); ok(!through(T, from), w + ": through the window of a slab, and told"); Frame a = h; a.o = at(-3, -3, L + 1.5); const Solid V = beside(B, makeBox(a, 6, 6, 0.6), from); ok(!through(V, from), w + ": a slab beyond the end, and told");
    } catch (const FastError& e) { ok(false, w + ": " + e.what()); } }
  std::printf("a bar with holes in all its sides through a slab: %d of %d told\n", told, N); }

int main() { std::setvbuf(stdout, nullptr, _IOLBF, 0); auto env = [](const char* n, int d) { const char* e = std::getenv(n); return e && *e ? std::atoi(e) : d; }; const int N = env("FBL_N", 40); g.seed((unsigned)env("FBL_SEED", 1)); broken(N); blind(N); touching(N / 4); rims(N); holedBar(std::max(4, N / 4)); std::printf("tests_fast_through: %d checks, %d failed\n", g_n, g_bad); return g_bad ? 1 : 0; }
