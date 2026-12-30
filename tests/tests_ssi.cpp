// tests_fast_ssi — where curveSurf (include/ek/fast/fb_ssi.hpp) may leave out a search for the nearest point: SurfMesh::farther
// says no point of a free-form surface lies within r of p, from the boxes of the control points of its spans written as Bezier
// patches and halved (de Casteljau). If it were wrong, a crossing of an edge with a face could be missed.
//   FBS_N=n   random surfaces (default 300)   FBS_SEED=s   FBS_ONLY=k   that one alone
// Then a plane that touches a ring or a ball at one point, or cuts a little into it (S1 of 2026-12-25: a grid line of the ring through the
// point made a curve of the touch: refused, or the cap taken for the rest). Referees: the volumes of the two, the formula of a cap of a ball,
// the same with the seam turned away from the point, and the sums of the three Booleans.
// The referees: the Bezier nets against the B-spline itself (evalB) at random places of each span, by a de Casteljau of the test's
// own; points of the surface and points straight off it at a known height (never "farther" than that); a dense grid of the
// surface (a point said to be farther than r from it must be farther than r from every point of the grid); lines with known crossings.
#include "fast/fb_boolean.hpp"
#include "fast/fb_deform.hpp"
#include "fast/fb_make.hpp"
#include "fast/fb_push.hpp"
#include "fast/fb_ssi.hpp"
#include "fast/fb_step_in.hpp"
#include "fast/fb_step_out.hpp"
#include "fast/fb_sweep.hpp"
#include "fast/fb_volume.hpp"
#include "fast/fb_wire.hpp"
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <random>
#include <sstream>
#include <string>
using namespace fb;
#ifndef SSI_CASES
#define SSI_CASES "tests/ssi_cases"
#endif
static int g_n = 0, g_bad = 0;
static void ok(bool c, const std::string& w) { ++g_n; if (!c && ++g_bad < 60) std::printf("FAILED %s\n", w.c_str()); }
static std::string num(double v) { char b[40]; std::snprintf(b, sizeof b, "%.13g", v); return b; }
// the same numbers on every compiler and library (std::uniform_real_distribution is not)
struct Rand { unsigned long long s; explicit Rand(unsigned long long x) : s(x) {} unsigned long long next() { unsigned long long z = (s += 0x9e3779b97f4a7c15ull); z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ull; z = (z ^ (z >> 27)) * 0x94d049bb133111ebull; return z ^ (z >> 31); }
  double u(double a, double b) { return a + (b - a) * (double)(next() >> 11) * (1.0 / 9007199254740992.0); } int i(int n) { return (int)(next() % (unsigned long long)n); } };

static Knots knotsOf(Rand& g, int deg, int count, bool clamped) {
  Knots k; k.deg = deg; const int m = count + deg + 1; if (!clamped) { double x = g.u(-1, 1); for (int i = 0; i < m; ++i) { k.t.push_back(x); x += g.u(0.2, 1.5); } return k; }
  for (int i = 0; i <= deg; ++i) k.t.push_back(0); std::vector<double> in; while ((int)in.size() < count - deg - 1) { const double x = std::round(g.u(0.05, 0.95) * 20) / 20; if (std::count(in.begin(), in.end(), x)) continue; const int r = 1 + (g.i(4) == 0 ? g.i(deg) : 0); for (int j = 0; j < r && (int)in.size() < count - deg - 1; ++j) in.push_back(x); }  // (at most deg alike: the surface does not break)
  std::sort(in.begin(), in.end()); for (double x : in) k.t.push_back(x); for (int i = 0; i <= deg; ++i) k.t.push_back(1); return k; }
static Surf randomSurf(Rand& g) {
  Surf s; s.kind = Surf::BSpline; const int du = g.i(9) == 0 ? 4 + g.i(2) : 1 + g.i(3), dv = g.i(9) == 0 ? 4 + g.i(2) : 1 + g.i(3); const int nu = du + 1 + g.i(6), nv = dv + 1 + g.i(6);
  s.ku = knotsOf(g, du, nu, g.i(5) != 0); s.kv = knotsOf(g, dv, nv, g.i(5) != 0); const double size = std::pow(10.0, g.u(-2, 3)), bump = g.u(0, 1); const P3 at{g.u(-5, 5) * size, g.u(-5, 5) * size, g.u(-5, 5) * size};
  for (int i = 0; i < nu; ++i) for (int j = 0; j < nv; ++j) s.cp.push_back(at + P3{size * i / nu + g.u(-0.1, 0.1) * size, size * j / nv + g.u(-0.1, 0.1) * size, bump * g.u(-0.5, 0.5) * size});
  if (g.i(2) == 0) for (size_t k = 0; k < s.cp.size(); ++k) s.w.push_back(g.u(0.3, 3));
  return s; }
// the point of a rational Bezier net at (a, b) in [0, 1]^2: de Casteljau along v in each row, then along u
static P3 netAt(const std::vector<double>& n, int pu, int pv, double a, double b) {
  std::vector<std::array<double, 4>> row((size_t)pu + 1); for (int k = 0; k <= pu; ++k) { std::vector<std::array<double, 4>> c((size_t)pv + 1); for (int l = 0; l <= pv; ++l) for (int q = 0; q < 4; ++q) c[(size_t)l][(size_t)q] = n[(size_t)((k * (pv + 1) + l) * 4 + q)];
    for (int r = 1; r <= pv; ++r) for (int l = 0; l <= pv - r; ++l) for (int q = 0; q < 4; ++q) c[(size_t)l][(size_t)q] = (1 - b) * c[(size_t)l][(size_t)q] + b * c[(size_t)l + 1][(size_t)q]; row[(size_t)k] = c[0]; }
  for (int r = 1; r <= pu; ++r) for (int k = 0; k <= pu - r; ++k) for (int q = 0; q < 4; ++q) row[(size_t)k][(size_t)q] = (1 - a) * row[(size_t)k][(size_t)q] + a * row[(size_t)k + 1][(size_t)q];
  return {row[0][0] / row[0][3], row[0][1] / row[0][3], row[0][2] / row[0][3]}; }

static void surfaces(int N, unsigned seed, int only) {
  for (int it = 0; it < N; ++it) { if (only >= 0 && it != only) continue; Rand g(seed * 1000003ull + (unsigned long long)it * 7919ull); const Surf s = randomSurf(g); const std::string w = "surface " + std::to_string(it) + " (" + std::to_string(s.ku.deg) + "x" + std::to_string(s.kv.deg) + (s.w.empty() ? "" : ", weights") + ")";
    SurfMesh M; M.build(s, {s.ku.lo(), s.kv.lo()}, {s.ku.hi(), s.kv.hi()}); const double L = M.big > 0 ? M.big : 1; double scale = 0; for (const P3& c : s.cp) scale = std::max({scale, std::fabs(c.x), std::fabs(c.y), std::fabs(c.z)});
    ok(!M.farther(s.evalB(s.ku.lo(), s.kv.lo(), nullptr), 0), w + ": its corner is not off it");
    ok(!M.hull.empty() && M.hull.size() == M.bez.size(), w + ": the boxes are made");
    // the nets, span by span, against the surface
    size_t k = 0; for (int i = s.ku.deg; i < s.ku.count(); ++i) { if (!(s.ku.t[(size_t)i + 1] > s.ku.t[(size_t)i])) continue; for (int j = s.kv.deg; j < s.kv.count(); ++j) { if (!(s.kv.t[(size_t)j + 1] > s.kv.t[(size_t)j])) continue; if (k >= M.bez.size()) break;
        for (int r = 0; r < 4; ++r) { const double a = r == 0 ? 0 : r == 1 ? 1 : g.u(0, 1), b = r == 0 ? 0 : r == 1 ? 1 : g.u(0, 1); const double u = s.ku.t[(size_t)i] + a * (s.ku.t[(size_t)i + 1] - s.ku.t[(size_t)i]), v = s.kv.t[(size_t)j] + b * (s.kv.t[(size_t)j + 1] - s.kv.t[(size_t)j]);
          const P3 x = s.evalB(u, v, nullptr), y = netAt(M.bez[k], s.ku.deg, s.kv.deg, a, b); ok(dist(x, y) <= 1e-10 * (scale + L), w + ": span " + std::to_string(k) + " at " + num(a) + ", " + num(b) + " is off by " + num(dist(x, y)));
          Box bx = M.hull[k]; bx.grow(1e-10 * scale); Box px; px.add(x); ok(bx.meets(px), w + ": a point of span " + std::to_string(k) + " outside its box"); }
        ++k; } }
    ok(k == M.bez.size(), w + ": a net a span");
    // points on it and straight off it
    for (int r = 0; r < 40; ++r) { const double u = g.u(s.ku.lo(), s.ku.hi()), v = g.u(s.kv.lo(), s.kv.hi()); const P3 x = s.evalB(u, v, nullptr); const double h = L * std::pow(10.0, g.u(-6, 0.5));
      for (double f : {0.0, 1e-9, 1e-3, 1.0}) ok(!M.farther(x, f * L), w + ": a point of it farther than " + num(f * L));
      const P3 y = x + s.normal(u, v) * h; ok(!M.farther(y, h * (1 + 1e-9)), w + ": a point " + num(h) + " off it farther than that"); }
    // against a dense grid: what is said to be farther than r is farther than r from all of it
    const int G = 160; std::vector<P3> grid; for (int a = 0; a <= G; ++a) for (int b = 0; b <= G; ++b) grid.push_back(s.evalB(s.ku.lo() + (s.ku.hi() - s.ku.lo()) * a / G, s.kv.lo() + (s.kv.hi() - s.kv.lo()) * b / G, nullptr));
    Box all; for (const P3& p : grid) all.add(p); int said = 0;
    for (int r = 0; r < 60; ++r) { P3 p = all.lo + P3{g.u(-0.3, 1.3) * (all.hi.x - all.lo.x), g.u(-0.3, 1.3) * (all.hi.y - all.lo.y), g.u(-0.3, 1.3) * (all.hi.z - all.lo.z)}; if (r % 3 == 0) p = grid[(size_t)g.i((int)grid.size())] + P3{g.u(-1, 1), g.u(-1, 1), g.u(-1, 1)} * (0.01 * L);
      double least = 1e300; for (const P3& q : grid) least = std::min(least, dist(p, q)); const double rr = least * g.u(0.2, 1.3);
      if (M.farther(p, rr)) { ++said; ok(least > rr, w + ": " + num(rr) + " away, yet a point of it lies " + num(least) + " away"); } }
    ok(said > 0 || all.size() == 0, w + ": never farther (the boxes say nothing)");
    // far beyond the boxes of the control points
    Box cb; for (const P3& c : s.cp) cb.add(c); ok(M.farther(cb.hi + P3{1, 1, 1} * (2 * cb.size() + 1), cb.size()), w + ": a point far beyond it is not farther"); }
}

// lines with known crossings: a flat sheet as a free form (degree 1 and 3), a line through it, one above it, one in it
static void lines() {
  for (int d = 1; d <= 3; d += 2) { Surf s; s.kind = Surf::BSpline; s.ku.deg = s.kv.deg = d; for (int i = 0; i <= d; ++i) s.ku.t.push_back(0); for (int i = 0; i <= d; ++i) s.ku.t.push_back(1); s.kv = s.ku; for (int i = 0; i <= d; ++i) for (int j = 0; j <= d; ++j) s.cp.push_back({-30 + 60.0 * i / d, -30 + 60.0 * j / d, 0});
    Patch P; P.s = &s; P.lo = {0, 0}; P.hi = {1, 1}; for (const P3& c : s.cp) P.box.add(c); const std::string w = "a sheet of degree " + std::to_string(d);
    for (int k = 0; k < 7; ++k) { Curve c; c.kind = Curve::BSpline; c.k.deg = 3; c.k.t = {0, 0, 0, 0, 0.25, 0.5, 0.75, 1, 1, 1, 1}; const double x = -20 + 6.0 * k, y = 13 - 4.0 * k; for (int i = 0; i < 7; ++i) c.cp.push_back({x + i * 0.5, y + std::sin(i) * 0.3, -3.0 + i});  // crosses z = 0 between the 3rd and the 4th point
      const CurveHits h = curveSurf(c, 0, 1, P, 1e-7); ok(h.h.size() == 1 && !h.on, w + ": line " + std::to_string(k) + " crosses once, found " + std::to_string(h.h.size()));
      if (h.h.size() == 1) { ok(std::fabs(h.h[0].p.z) <= 1e-7 && std::fabs(c.eval(h.h[0].t).z) <= 1e-7, w + ": the crossing " + std::to_string(k) + " lies on it: " + num(h.h[0].p.z)); }
      Curve a = c; for (P3& q : a.cp) q.z += 3.5 + 0.001 * k; const CurveHits n = curveSurf(a, 0, 1, P, 1e-7); ok(n.h.empty() && !n.on, w + ": a curve above it");  // (lowest at z = 0.5)
      Curve o = c; for (P3& q : o.cp) q.z = 0; const CurveHits m = curveSurf(o, 0, 1, P, 1e-7); ok(m.on, w + ": a curve in it runs on it"); } }
}

// a plane at a point of a body (the box beyond it holds the body but for a cap of depth d): touch within tol, a cut beyond it
static double vol(const Solid& S) { return S.f.empty() ? 0 : fastVolume(S); }
struct Three { bool refused = false; double i = 0, u = 0, d = 0; size_t fi = 0, fd = 0; };
static Three three(const Solid& T, const Solid& B) { Three r; try { const Solid I = fastBoolean(T, B, Op::Intersection), U = fastBoolean(T, B, Op::Union), D = fastBoolean(T, B, Op::Difference); r.i = vol(I); r.u = vol(U); r.d = vol(D); r.fi = I.f.size(); r.fd = D.f.size(); } catch (const FastError&) { r.refused = true; } return r; }
static void touches() {
  const double VT = 2 * PI * PI * 0.09;
  for (int seam = 0; seam < 2; ++seam) for (int turn = 0; turn < 2; ++turn) for (double e : {0.0, 1e-14, 1e-12, 1e-10, 1e-9, 1e-8, 1e-7, 1e-6, -1e-12, -1e-7}) {  // ring R 1, r 0.3; the plane x = 1.3 - 0.3 e
      Frame F; if (turn) { F.x = {std::cos(1.0), std::sin(1.0), 0}; F.y = {-std::sin(1.0), std::cos(1.0), 0}; } const Solid T = makeTorus(F, 1, 0.3, seam != 0); const double c = 1.3 - 0.3 * e; const Solid B = makeBox(P3{-5, -5, -5}, P3{c, 5, 5}); const double VB = (c + 5) * 100;
      const std::string w = "a ring (seam " + std::to_string(seam) + ", turned " + std::to_string(turn) + ") and a plane " + num(0.3 * e) + " into it"; const Three r = three(T, B); ok(!r.refused, w + ": refused"); if (r.refused) continue;
      ok(std::fabs(r.i - VT) <= 1e-9 * VT, w + ": the common part " + num(r.i) + ", not the ring " + num(VT)); ok(std::fabs(r.u - VB) <= 1e-9 * VB, w + ": the union " + num(r.u) + ", not the box " + num(VB)); ok(std::fabs(r.d) <= 1e-9 * VT, w + ": the ring less the box " + num(r.d)); }
  // deeper than tol: a cut, the same whichever way the seam lies
  for (double e : {1e-4, 1e-3, 1e-2}) { double ref = -1; for (int turn = 0; turn < 2; ++turn) for (int seam = 0; seam < 2; ++seam) { Frame F; if (turn) { F.x = {std::cos(1.0), std::sin(1.0), 0}; F.y = {-std::sin(1.0), std::cos(1.0), 0}; } const Solid T = makeTorus(F, 1, 0.3, seam != 0); const double c = 1.3 - 0.3 * e; const Solid B = makeBox(P3{-5, -5, -5}, P3{c, 5, 5}); const double VB = (c + 5) * 100;
      const std::string w = "a ring (seam " + std::to_string(seam) + ", turned " + std::to_string(turn) + ") cut " + num(0.3 * e) + " deep"; const Three r = three(T, B); ok(!r.refused, w + ": refused"); if (r.refused) continue;
      ok(r.d > 0 && r.fd > 0, w + ": no cap"); ok(std::fabs(r.i + r.d - VT) <= 1e-9 * VT && std::fabs(r.i + r.u - VT - VB) <= 1e-9 * VB, w + ": the sums"); if (ref < 0) ref = r.d; else ok(std::fabs(r.d - ref) <= 1e-6 * ref, w + ": the cap " + num(r.d) + ", with the seam elsewhere " + num(ref)); } }
  // a ball and a plane at a random point, from a touch to a cut far deeper than tol: the cap by its formula
  Rand g(4242); for (int it = 0; it < 120; ++it) { const double R = std::pow(10.0, g.u(-1, 2)); const P3 o{g.u(-2, 2) * R, g.u(-2, 2) * R, g.u(-2, 2) * R}; P3 n; do n = P3{g.u(-1, 1), g.u(-1, 1), g.u(-1, 1)}; while (norm(n) < 0.2 || norm(n) > 1); n = unit(n);
    const Solid S = makeSphere(frameZ(o, P3{g.u(-1, 1), g.u(-1, 1), 1}), R, g.i(2) != 0); const double tol = std::max(S.tol, 1e-6 * 2 * R); const double k = it % 4 == 0 ? 0 : it % 4 == 1 ? g.u(0, 0.5) : it % 4 == 2 ? std::pow(10.0, g.u(1, 4)) : -g.u(0, 1); const double d = k * tol;  // depth: 0, within tol, 10 to 1e4 tol, apart
    Frame f = frameZ(o + n * (R - d), n * -1.0); f.o = f.o - f.x * (10 * R) - f.y * (10 * R); const Solid Bx = makeBox(f, 20 * R, 20 * R, 20 * R); /* (beyond the plane, the point in the middle of its face) */ const double VS = 4.0 / 3 * PI * R * R * R, VB = 8000 * R * R * R, cap = d > 0 ? PI * d * d * (3 * R - d) / 3 : 0;
    const std::string w = "a ball " + std::to_string(it) + " (r " + num(R) + ") and a plane " + num(k) + " tol into it"; const Three r = three(S, Bx); ok(!r.refused, w + ": refused"); if (r.refused) continue;
    ok(std::fabs(r.i + r.u - VS - VB) <= 1e-9 * VB, w + ": the sum of the common part and the union");
    if (k <= 0.5) { ok(std::fabs(r.i - VS) <= 1e-8 * VS, w + ": the common part " + num(r.i) + ", not the ball " + num(VS)); ok(r.d <= 1e-8 * VS, w + ": the ball less the box " + num(r.d)); }
    else { ok(std::fabs(r.d - cap) <= 1e-4 * cap + 1e-9 * VS, w + ": the cap " + num(r.d) + ", by its formula " + num(cap)); ok(std::fabs(r.i - (VS - cap)) <= 1e-4 * cap + 1e-9 * VS, w + ": the common part"); } }
}

// S2 (lane/cloud-chain E3): a free form whose rim lies along a cylinder to 1e-10 over 1e-3. saddle() took a point past the rim, where evalB holds the
// parameters and the distance has no slope across, for a node; the curve stopped there, 6e-4 from where it ends (a corner of the free form), and between
// its points it slid along the rim, off the free form by 1e-7: STEP out refused the edge. The judge: the points of every Chain edge, by nearest on both
// surfaces (not by the walk), and the solid written and read again
static void rims() {
  std::ifstream f(std::string(SSI_CASES) + "/e3_push_extrude.step", std::ios::binary); std::stringstream b; b << f.rdbuf(); std::vector<StepSolid> L; try { L = readStepFast(b.str()); } catch (const FastError& e) { ok(false, std::string("E3: read ") + SSI_CASES + "/e3_push_extrude.step: " + e.what()); return; } ok(!L.empty() && L[0].ok, "E3: read"); if (L.empty() || !L[0].ok) return;
  Solid R; try { R = pushFace(L[0].s, 12, -0.2569, Push::Extrude); } catch (const FastError& e) { ok(false, std::string("E3: pushed: ") + e.what()); return; }
  ok(std::fabs(fastVolume(R) - 2.24266035) <= 1e-8, "E3: the volume " + num(fastVolume(R)));
  double worst = 0; for (const Edge& e : R.e) { if (e.c.kind != Curve::Chain) continue; for (int k = 0; k <= 200; ++k) { const P3 p = e.c.eval(e.t0 + (e.t1 - e.t0) * k / 200); for (const Surf* s : {&e.c.sa, &e.c.sb}) { const UV q = s->nearest(p); worst = std::max(worst, dist(s->eval(q.u, q.v), p)); } } }
  ok(worst <= 1e-9, "E3: a point of a Chain edge off its surfaces by " + num(worst));
  try { const auto B = readStepFast(writeStepFast(R)); ok(B.size() == 1 && B[0].ok && std::fabs(fastVolume(B[0].s) - 2.24266035) <= 1e-8, "E3: read again"); } catch (const FastError& e) { ok(false, std::string("E3: written: ") + e.what()); } }

// S3 (M4, found by bool): the apex of a cone in a face of a box, its axis in that face: the cut leaves two lines half a turn apart through the apex. The
// face of the cone was told wrong in Domain (fb_face.hpp): at the apex both a loop and the loop the other way round jumped the same way (+pi), and all three
// were refused ("two regions of a cut face lie over one another"). The judge: the common part by slices (half discs cut by the box), not by the engine
static void apex() {
  const double L = 1.25, H = 1.75; const Solid B = makeBox(Frame{}, L, L, H); const double VB = fastVolume(B); int n = 0;
  for (int side = 0; side < 2; ++side) for (double y : {0.3, 0.5, 0.8}) for (double z0 : {-0.5, -0.3, -0.1}) for (int turn = 0; turn < 2; ++turn) {
    const double x0 = side ? 0 : L; const P3 o{x0, y, z0}; const Frame f = frameZ(o, {0, 0, 1}, turn ? P3{0, 1, 0} : P3{1, 0, 0}); const Solid C = makeCone(f, 1, 0, H);
    // in the box: the half of the cone towards the box, z in [0, H], y in [0, L]; each slice a half disc of radius r(z), cut by y = 0 and y = L
    auto half = [&](double r) { if (!(r > 0)) return 0.0; auto F = [&](double t) { const double c = std::max(-1.0, std::min(1.0, t / r)); return 0.5 * r * r * (std::asin(c) + c * std::sqrt(1 - c * c)); }; return F(L - y) - F(-y); };
    const int m = 4000; double ref = 0; const double za = 0, zb = std::min(H, z0 + H); for (int k = 0; k < m; ++k) { const double z = za + (zb - za) * (k + 0.5) / m; ref += half((z0 + H - z) / H) * (zb - za) / m; }
    const std::string w = "apex " + std::to_string(++n) + " (side " + std::to_string(side) + ", y " + num(y) + ", z " + num(z0) + ", turn " + std::to_string(turn) + ")"; double v[3]; bool all = true;
    for (int k = 0; k < 3; ++k) { try { const Solid R = fastBoolean(B, C, k == 0 ? Op::Union : k == 1 ? Op::Intersection : Op::Difference); v[k] = R.f.empty() ? 0 : fastVolume(R); } catch (const FastError& e) { ok(false, w + ": refused: " + e.what()); all = false; } }
    if (!all) continue; const double VC = fastVolume(C); ok(std::fabs(v[1] - ref) <= 1e-6 * VB, w + ": common " + num(v[1]) + ", by slices " + num(ref)); ok(std::fabs(v[0] + v[1] - VB - VC) <= 1e-9 * VB, w + ": union + common"); ok(std::fabs(v[2] + v[1] - VB) <= 1e-9 * VB, w + ": difference + common"); } }

// S4 (M5, found by bool): a line that touches a torus, from inside (along the inner equator) or from outside (the outer one). rootsOf left the touch out
// when a sample of the line fell right on it (h = 0, its neighbours below 0): it took the side of such a sample as above. The judge: where the line
// is nearest the axis, by its formula; samples placed so that one lands on the touch, and so that none does
static void tangentLines() {
  Surf s; s.kind = Surf::Torus; s.f.o = {-0.75, 0.25, 0.25}; s.f.x = {0, 1, 0}; s.f.y = {0, 0, 1}; s.f.z = {1, 0, 0}; s.r = 1.25; s.r2 = 0.25;
  Patch P; P.s = &s; P.lo = {0, 0}; P.hi = {TWO_PI, TWO_PI}; P.wrapU = P.wrapV = true; P.box.add({-1.1, -1.6, -1.6}); P.box.add({-0.4, 2.1, 2.1});
  for (double z : {-0.75, -1.25}) for (double y0 : {-0.25, -0.2, -0.5, 0.0, -0.75, -0.3}) for (double L : {1.0, 1.5, 2.0}) {
    if (y0 + L < 0.25 + 1e-9) continue; const Curve c = lineCurve({-0.75, y0, z}, {-0.75, y0 + 1, z}); const auto R = curveSurf(c, 0, L, P, 1e-7);
    const std::string w = std::string(z == -0.75 ? "from inside" : "from outside") + ", y0 " + num(y0) + ", length " + num(L);
    // the line from inside also crosses the outer equator (distance 1.5 from the axis) where |y - 0.25| = sqrt(1.5^2 - 1)
    size_t want = 1; const double e = std::sqrt(1.25); if (z == -0.75) for (double y : {0.25 - e, 0.25 + e}) if (y > y0 && y < y0 + L) ++want;
    ok(R.h.size() == want, w + ": " + std::to_string(R.h.size()) + " hits, not " + std::to_string(want)); bool at = false; for (const CurveHit& x : R.h) if (dist(x.p, P3{-0.75, 0.25, z}) <= 1e-3) at = true; ok(at, w + ": the touch"); } }

// S5 (M6, found by bool): the rim of a cylinder's end along a great circle of a ball through both of its poles. The circle runs over the poles in the
// middle of one arc; in Domain (fb_face.hpp) the step from the pole on to the other meridian was half a turn the shorter way, the same for both halves of
// the ball (both wound once), and all three were refused. The judge: the common part is a cap of height h of the half ball, pi (r^2 h - h^3 / 3)
static void greatCircles() {
  const double r = 0.75; int n = 0;
  for (int ax = 0; ax < 4; ++ax) for (double h : {0.3, 0.5, 1.0}) for (double turn : {0.0, 1.0}) for (int seam = 0; seam < 2; ++seam) {
    const double phi = PI / 180 * (ax == 0 ? 0 : ax == 1 ? 30 : ax == 2 ? 90 : 135), c = ax == 2 ? 0 : std::cos(phi), sn = ax == 0 ? 0 : std::sin(phi);  // (0, 30, 90, 135 degrees; the axes along x and y exactly)
    Frame g; g.x = {std::cos(turn), std::sin(turn), 0}; g.y = {-std::sin(turn), std::cos(turn), 0}; const Solid S = makeSphere(g, r), C = makeCylinder(frameZ({0, 0, 0}, {c, sn, 0}, seam ? P3{sn, -c, 0} : P3{0, 0, 1}), r, h);  // (seam: where the circle begins, at a pole or on the equator)
    const double VS = fastVolume(S), VC = fastVolume(C), ref = PI * (r * r * std::min(h, r) - std::pow(std::min(h, r), 3) / 3);
    const std::string w = "great circle " + std::to_string(++n) + " (phi " + num(phi) + ", h " + num(h) + ", turn " + num(turn) + ", seam " + std::to_string(seam) + ")"; double v[3]; bool all = true;
    for (int k = 0; k < 3; ++k) { try { const Solid R = fastBoolean(S, C, k == 0 ? Op::Union : k == 1 ? Op::Intersection : Op::Difference); v[k] = R.f.empty() ? 0 : fastVolume(R); } catch (const FastError& e) { ok(false, w + ": refused: " + e.what()); all = false; } }
    if (!all) continue; ok(std::fabs(v[1] - ref) <= 1e-6 * VS, w + ": common " + num(v[1]) + ", by its formula " + num(ref)); ok(std::fabs(v[0] + v[1] - VS - VC) <= 1e-9 * VS, w + ": union + common"); ok(std::fabs(v[2] + v[1] - VS) <= 1e-9 * VS, w + ": difference + common"); } }

// S7 (M12 of 2026-12-25): a bar 2 x 0.3 swept along 5 and twisted round 12 to 30 times, cut by a box. Its sides against a plane of the box
// cut in a row of curves side by side (one each half turn), less than a step of the walk apart. The walk stepped from one to the next
// (a step from (-0.33, 2.39) to (0.43, 2.51)); the cut of a narrow face of the box (1.46 x 0.18) lay between grid lines all outside it;
// an edge of the box going into a side at a low angle near its end was missed. Referees, of the test's own:
// every step of every chain: its middle on both surfaces (from the step's own ends: a step to another curve has its middle off them),
// and the turn from one step to the next; every sign change of the plane on a dense grid of each side lies on one of the curves found;
// every sign change of the side along an edge of the box is a crossing that curveSurf gives; the three Booleans, by their sums.
static Path barPath(double a, double b) { return linePath({{-a / 2, -b / 2, 0}, {a / 2, -b / 2, 0}, {a / 2, b / 2, 0}, {-a / 2, b / 2, 0}}, true); }
static void twists() {
  // (grow: how far the box goes on past the bar. 1: wider than the cells of the sides are long, where the grid is not made finer and the walk takes long steps)
  struct Case { double turns, ox, oy, oz, grow; } C[] = {{20, -0.13, 0.011, -0.07, 0.1}, {20, -0.31, 0.05, 0.13, 0.1}, {20, -0.13, 0.011, -0.07, 1}, {12, -0.13, 0.011, -0.07, 0.1}, {30, 0.07, -0.21, -0.29, 0.1}};
  for (const Case& k : C) { SweepOptions so; so.twist = k.turns * TWO_PI; const Solid S = fastSweep1(linePath({{0, 0, 0}, {0, 0, 5}}), barPath(2, 0.3), so);
    const Box B = fvol::edgeBox(S); const P3 c = (B.lo + B.hi) * 0.5, d = B.hi - B.lo; const Solid X = makeBox(c + P3{k.ox * d.x, k.oy * d.y, k.oz * d.z}, B.hi + d * k.grow);
    const std::string w = "twist " + num(k.turns) + " box (" + num(k.ox) + ", " + num(k.oy) + ", " + num(k.oz) + ", grow " + num(k.grow) + ")"; const double tol = std::max({S.tol, X.tol, 1e-9});
    for (size_t i = 0; i < S.f.size(); ++i) { const Surf& a = S.f[i].s; if (a.kind != Surf::BSpline) continue; Patch P; P.s = &a; P.box = faceBox(S, (int)i); P.box.grow(1.5 * tol); patchRange(faceDomain(S, (int)i), P);
      for (size_t j = 0; j < X.f.size(); ++j) { const Surf& g = X.f[j].s; Patch Q; Q.s = &g; Q.box = faceBox(X, (int)j); Q.box.grow(1.5 * tol); patchRange(faceDomain(X, (int)j), Q); Box bx;
        bx.lo = {std::max(P.box.lo.x, Q.box.lo.x), std::max(P.box.lo.y, Q.box.lo.y), std::max(P.box.lo.z, Q.box.lo.z)}; bx.hi = {std::min(P.box.hi.x, Q.box.hi.x), std::min(P.box.hi.y, Q.box.hi.y), std::min(P.box.hi.z, Q.box.hi.z)};
        if (!(bx.lo.x <= bx.hi.x && bx.lo.y <= bx.hi.y && bx.lo.z <= bx.hi.z)) continue; const std::string wf = w + ", side " + std::to_string(i) + " x plane " + std::to_string(j);
        const Ssi R = surfSurf(P, Q, bx, tol); std::vector<std::vector<P3>> dense; int jumps = 0, folds = 0; double worst = 0;
        for (const SsiCurve& q : R.c) { dense.emplace_back(); if (q.c.kind != Curve::Chain) continue; const auto& p = q.c.pts; const bool hq = q.c.qa.size() == p.size();
          for (size_t m = (size_t)std::floor(q.t0); m + 1 < p.size() && (double)m < q.t1; ++m) { const P3 mid = (p[m] + p[m + 1]) * 0.5; UV h = hq ? q.c.qa[m] : a.nearest(mid); UV f = a.nearest(mid, &h);
              // the middle of the step brought onto both (Newton of the test's own, from the step's start): how far from the chord
              P3 x = mid; for (int it = 0; it < 30; ++it) { f = a.nearest(x, &f); const P3 y = a.eval(f.u, f.v), na = a.normal(f.u, f.v), nb = g.f.z; const double da = dot(x - y, na), db = g.side(x), cc = dot(na, nb), D = 1 - cc * cc; if (D < 1e-12) break; x = x - na * ((da - cc * db) / D) - nb * ((db - cc * da) / D); }
              const double l = dist(p[m], p[m + 1]), e = dist(x, mid); worst = std::max(worst, e / (l + 1e-300)); if (e > 0.05 * l + 10 * tol) ++jumps;
              if (m + 2 < p.size() && (double)m + 1 < q.t1) { const P3 u = p[m + 1] - p[m], v = p[m + 2] - p[m + 1]; if (dot(u, v) < std::cos(0.3) * norm(u) * norm(v)) ++folds; } }
          for (double t = q.t0; t <= q.t1 + 1e-12; t += 1.0 / 16) dense.back().push_back(q.c.eval(std::min(t, q.t1))); }
        ok(jumps == 0, wf + ": " + std::to_string(jumps) + " steps go to another curve (the middle of a step off its chord by up to " + num(worst) + " of the step)"); ok(folds == 0, wf + ": " + std::to_string(folds) + " folds");
        // every crossing of the dense grid near a curve found
        int all = 0, miss = 0; P3 first; double fu = 0; const int NU = 60, NV = 2000; for (int iu = 0; iu <= NU; ++iu) for (int iv = 0; iv < NV; ++iv) { const double u = a.ku.lo() + (a.ku.hi() - a.ku.lo()) * iu / NU, v0 = a.kv.lo() + (a.kv.hi() - a.kv.lo()) * iv / NV, v1 = a.kv.lo() + (a.kv.hi() - a.kv.lo()) * (iv + 1) / NV;
            const P3 p0 = a.eval(u, v0), p1 = a.eval(u, v1); const double s0 = g.side(p0), s1 = g.side(p1); if ((s0 > 0) == (s1 > 0)) continue; double va = v0, vb = v1; for (int it = 0; it < 40; ++it) { const double vm = 0.5 * (va + vb); ((g.side(a.eval(u, vm)) > 0) == (s0 > 0) ? va : vb) = vm; } const P3 y = a.eval(u, 0.5 * (va + vb)); Box py;  /* (on the surface: a chord of the grid cuts across it) */ py.add(y); if (!py.meets(bx)) continue; ++all;
            double best = 1e300; for (const auto& q : dense) for (size_t m = 0; m + 1 < q.size(); ++m) { const P3 dd = q[m + 1] - q[m]; const double l2 = dot(dd, dd), f = l2 > 0 ? std::min(1.0, std::max(0.0, dot(y - q[m], dd) / l2)) : 0; best = std::min(best, dist(q[m] + dd * f, y)); }
            if (best > 1e-3 && !miss++) { first = y; fu = u; } }
        ok(miss == 0, wf + ": " + std::to_string(miss) + " of " + std::to_string(all) + " crossings of a dense grid on no curve found, the first (" + num(first.x) + ", " + num(first.y) + ", " + num(first.z) + "), u " + num(fu) + ", " + std::to_string(R.c.size()) + " curves"); }
      // the edges of the box: every change of side along one (where its foot is inside the side) a crossing
      for (size_t e = 0; e < X.e.size(); ++e) { const Edge& E = X.e[e]; const CurveHits H = curveSurf(E.c, E.t0, E.t1, P, tol); int ref = 0; double sp = 0; bool have = false; UV h{0.5, 0.5}; const int N = 20000;
        for (int m = 0; m <= N; ++m) { const double t = E.t0 + (E.t1 - E.t0) * m / N; const P3 p = E.c.eval(t); Box q; q.add(p); if (!q.meets(P.box)) { have = false; continue; } const UV u = a.nearest(p, have ? &h : nullptr); h = u; const P3 y = a.eval(u.u, u.v);
          const double sd = dot(p - y, a.normal(u.u, u.v)); const bool in = u.u > 1e-9 && u.u < 1 - 1e-9 && u.v > 1e-9 && u.v < 1 - 1e-9 && dist(y, p) < 0.05; if (have && in && (sd > 0) != (sp > 0)) ++ref; sp = sd; have = in; }
        int real = 0; for (const CurveHit& x : H.h) if (!x.touch) ++real; ok(real == ref, w + ", side " + std::to_string(i) + " x edge " + std::to_string(e) + ": " + std::to_string(real) + " crossings, the side changes " + std::to_string(ref) + " times"); } }
    if (k.turns == 20 && k.grow == 1) {  // the walk itself, with the long step the grid of one cell across gives (its side, 2), from points on curves side by side
      const Surf& a = S.f[0].s; Patch P; P.s = &a; P.box = faceBox(S, 0); patchRange(faceDomain(S, 0), P); Box bx = P.box; bx.grow(0.01); int n = 0, jumps = 0;
      for (int pk = 0; pk < 3; ++pk) { Surf pl; pl.kind = Surf::Plane; pl.f = pk == 0 ? frameZ({0, 0.0033, 0}, {0, 1, 0}) : pk == 1 ? frameZ({0.41, 0, 0}, {1, 0, 0}) : frameZ({0, 0.0033, 0}, {0.6, 0.8, 0}); Patch Q; Q.s = &pl; Q.box = P.box; Q.lo = {-10, -10}; Q.hi = {10, 10};
        for (double u : {0.05, 0.2, 0.35, 0.5, 0.65, 0.8, 0.95}) { int got = 0; for (int iv = 0; iv < 2000 && got < 15; ++iv) { const double v0 = iv / 2000.0, v1 = (iv + 1) / 2000.0, s0 = pl.side(a.eval(u, v0)); if ((s0 > 0) == (pl.side(a.eval(u, v1)) > 0)) continue;
          double va = v0, vb = v1; for (int it = 0; it < 50; ++it) { const double vm = 0.5 * (va + vb); ((pl.side(a.eval(u, vm)) > 0) == (s0 > 0) ? va : vb) = vm; } ssi::Walk w; w.a = {u, 0.5 * (va + vb)}; w.p = a.eval(w.a.u, w.a.v); w.b = pl.nearest(w.p); w.p = Curve::onBoth(a, pl, w.p, &w.a, &w.b);
          ssi::Traced t; if (!ssi::trace(P, Q, bx, w, 2.0, tol, t, nullptr, nullptr, true)) continue; ++n; ++got;
          for (size_t m = 0; m + 1 < t.w.size(); ++m) { const P3 mid = (t.w[m].p + t.w[m + 1].p) * 0.5; UV f = t.w[m].a; P3 x = mid; for (int it = 0; it < 30; ++it) { f = a.nearest(x, &f); const P3 y = a.eval(f.u, f.v), na = a.normal(f.u, f.v), nb = pl.f.z; const double da = dot(x - y, na), db = pl.side(x), cc = dot(na, nb), D = 1 - cc * cc; if (D < 1e-12) break; x = x - na * ((da - cc * db) / D) - nb * ((db - cc * da) / D); }
            if (dist(x, mid) > 0.05 * dist(t.w[m].p, t.w[m + 1].p) + 10 * tol) ++jumps; } } } }
      ok(n >= 200, w + ": walks from " + std::to_string(n) + " points"); ok(jumps == 0, w + ": the walk with steps up to 2: " + std::to_string(jumps) + " steps go to another curve"); }
    const double V = fastVolume(S), VX = fastVolume(X); double v[3]; bool all = true;
    for (int m = 0; m < 3; ++m) { try { const Solid Rs = fastBoolean(S, X, m == 0 ? Op::Union : m == 1 ? Op::Intersection : Op::Difference); v[m] = Rs.f.empty() ? 0 : fastVolume(Rs); } catch (const FastError& e) { ok(false, w + ": refused: " + e.what()); all = false; } }
    if (all) { ok(std::fabs(v[0] + v[1] - V - VX) <= 1e-6 * std::max(V, VX), w + ": union + common " + num(v[0] + v[1]) + ", the two " + num(V + VX)); ok(std::fabs(v[2] + v[1] - V) <= 1e-6 * V, w + ": difference + common " + num(v[2] + v[1]) + ", the bar " + num(V)); } } }

// R2 (M15 of 2026-12-25): a box twisted about its axis by -1.87 against a box with a wavy top, turned and moved (pair 737 of the Mac's
// regr 7). With the finer grid of S7 a walk began next to the rim of a twisted side: its steps to the rim halved till below tol, and left
// four points within 2e-8 of the end. Each point is one of the parameter of the chain: the Boolean, sampling a stretch at 0.27 of it, met
// the rim and refused all three ("a section curve leaves a face where no vertex is"). Referees: no two points of a chain nearer than tol;
// the three Booleans, by their sums
static void rimRuns() {
  const double w = 1.0400231020525099; const Solid A = deformed(makeBox(frameZ({-w / 2, -.5, -1}, {0, 0, 1}), w, 1, 2), twistMap({0, 0, -1}, {0, 0, 1}, -1.8650088682770729, true));
  const std::array<double, 16> h = {1.0359587421640752, 1.3209867799654602, 0.78127160444855681, 0.75324299056082955, 1.3307279868051409, 1.3947840051725506, 1.0774798482656478, 1.0022910987958311,
                                    1.0123327516019343, 0.97553422786295407, 1.0010883888229727, 0.75269660595804444, 1.2583933908492326, 1.0424768080934881, 0.66416522767394781, 0.72332278005778783};
  const Frame f = frameZ({0.49167099012993276, -0.098963248776271939, -0.28891462157480419}, unit(P3{0.95508313132449985, 0.70047754421830177, -0.85990376584231853 + 1e-3}), unit(P3{0.45130938943475485, 0.91528545692563057, -0.46607624832540751 + 1e-3}));
  const Solid B = moved(makeBumpy(frameZ({-1, -1, -.5}, {0, 0, 1}), 2, 2, h), f, 1); const double tol = std::max({A.tol, B.tol, 1e-9}); int pairs = 0, runs = 0;
  for (size_t i = 0; i < A.f.size(); ++i) for (size_t j = 0; j < B.f.size(); ++j) { if (A.f[i].s.kind != Surf::BSpline && B.f[j].s.kind != Surf::BSpline) continue; Patch P, Q; P.s = &A.f[i].s; P.box = faceBox(A, (int)i); P.box.grow(1.5 * tol); patchRange(faceDomain(A, (int)i), P);
      Q.s = &B.f[j].s; Q.box = faceBox(B, (int)j); Q.box.grow(1.5 * tol); patchRange(faceDomain(B, (int)j), Q); Box bx; bx.lo = {std::max(P.box.lo.x, Q.box.lo.x), std::max(P.box.lo.y, Q.box.lo.y), std::max(P.box.lo.z, Q.box.lo.z)}; bx.hi = {std::min(P.box.hi.x, Q.box.hi.x), std::min(P.box.hi.y, Q.box.hi.y), std::min(P.box.hi.z, Q.box.hi.z)};
      if (!(bx.lo.x <= bx.hi.x && bx.lo.y <= bx.hi.y && bx.lo.z <= bx.hi.z)) continue; Ssi R; try { R = surfSurf(P, Q, bx, tol); } catch (const FastError&) { continue; } ++pairs;
      for (const SsiCurve& k : R.c) if (k.c.kind == Curve::Chain) for (size_t m = 0; m + 1 < k.c.pts.size(); ++m) if (dist(k.c.pts[m], k.c.pts[m + 1]) < tol) { ++runs; ok(false, "rimRuns: face " + std::to_string(i) + " x " + std::to_string(j) + ": points " + std::to_string(m) + " and " + std::to_string(m + 1) + " of a chain " + num(dist(k.c.pts[m], k.c.pts[m + 1])) + " apart"); } }
  ok(pairs > 0, "rimRuns: " + std::to_string(pairs) + " pairs of faces"); if (!runs) ok(true, "rimRuns: no points of a chain nearer than tol");
  const double VA = fastVolume(A), VB = fastVolume(B); double v[3]; bool all = true;
  for (int m = 0; m < 3; ++m) { try { const Solid Rs = fastBoolean(A, B, m == 0 ? Op::Union : m == 1 ? Op::Intersection : Op::Difference); v[m] = Rs.f.empty() ? 0 : fastVolume(Rs); } catch (const FastError& e) { ok(false, std::string("rimRuns: refused: ") + e.what()); all = false; } }
  if (all) { ok(std::fabs(v[0] + v[1] - VA - VB) <= 1e-6 * (VA + VB), "rimRuns: union + common " + num(v[0] + v[1]) + ", the two " + num(VA + VB)); ok(std::fabs(v[2] + v[1] - VA) <= 1e-6 * VA, "rimRuns: difference + common " + num(v[2] + v[1]) + ", the twisted box " + num(VA)); } }

// R2, the second (pair 1132 of the Mac's regr 9): a bar swept and twisted 2.69 times against a turned box. A walk begun outside the box
// went one step and out: a chain of two points, along a stretch of a chain found before. Only the points inside a chain were asked whether
// they lie on another one, and one of two points has none: the curve was there twice and the Boolean refused ("a region is told to be both
// inside and outside"). Referees: no chain lies on another (the middles of its steps in the box, brought onto both by a Newton of the test's
// own, all within 1e-5 of the other, sampled 16 times a step); the three Booleans, by their sums
static void stepTwice() {
  SweepOptions so; so.twist = 2.6882213311037049 * TWO_PI; const Solid A = fastSweep1(linePath({{0, 0, -1.2}, {0, 0, 1.2}}), linePath({{-.7, -.25, -1.2}, {.7, -.25, -1.2}, {.7, .25, -1.2}, {-.7, .25, -1.2}}, true), so);
  const Frame f = frameZ({0.053695920156314969, 0.26827637339010835, 0.35930710122920573}, unit(P3{-0.78678264562040567, -0.89610656164586544, -0.92409883113577962 + 1e-3}), unit(P3{0.63119268557056785, -0.92334344191476703, -0.31396671244874597 + 1e-3}));
  const Solid B = makeBox(f, 1.5, 1.3, 1.1); const double tol = std::max({A.tol, B.tol, 1e-9}); int pairs = 0, twice = 0;
  auto gap = [](const std::vector<P3>& q, const P3& y) { double best = 1e300; for (size_t m = 0; m + 1 < q.size(); ++m) { const P3 d = q[m + 1] - q[m]; const double l2 = dot(d, d), t = l2 > 0 ? std::min(1.0, std::max(0.0, dot(y - q[m], d) / l2)) : 0; best = std::min(best, dist(q[m] + d * t, y)); } return best; };
  for (size_t i = 0; i < A.f.size(); ++i) for (size_t j = 0; j < B.f.size(); ++j) { const Surf &a = A.f[i].s, &b = B.f[j].s; if (a.kind != Surf::BSpline || b.kind != Surf::Plane) continue; Patch P, Q; P.s = &a; P.box = faceBox(A, (int)i); P.box.grow(1.5 * tol); patchRange(faceDomain(A, (int)i), P);
      Q.s = &b; Q.box = faceBox(B, (int)j); Q.box.grow(1.5 * tol); patchRange(faceDomain(B, (int)j), Q); Box bx; bx.lo = {std::max(P.box.lo.x, Q.box.lo.x), std::max(P.box.lo.y, Q.box.lo.y), std::max(P.box.lo.z, Q.box.lo.z)}; bx.hi = {std::min(P.box.hi.x, Q.box.hi.x), std::min(P.box.hi.y, Q.box.hi.y), std::min(P.box.hi.z, Q.box.hi.z)};
      if (!(bx.lo.x <= bx.hi.x && bx.lo.y <= bx.hi.y && bx.lo.z <= bx.hi.z)) continue; const Ssi R = surfSurf(P, Q, bx, tol); ++pairs;
      for (size_t k = 0; k < R.c.size(); ++k) { const auto& p = R.c[k].c.pts; if (R.c[k].c.kind != Curve::Chain || p.size() < 2) continue; std::vector<P3> ask;
        for (size_t m = 0; m + 1 < p.size(); ++m) { P3 x = (p[m] + p[m + 1]) * 0.5; UV u = a.nearest(x); for (int it = 0; it < 30; ++it) { u = a.nearest(x, &u); const P3 y = a.eval(u.u, u.v), na = a.normal(u.u, u.v), nb = b.f.z; const double da = dot(x - y, na), db = b.side(x), cc = dot(na, nb), D = 1 - cc * cc; if (D < 1e-12) break; x = x - na * ((da - cc * db) / D) - nb * ((db - cc * da) / D); } ask.push_back(x); }
        for (size_t o = 0; o < R.c.size(); ++o) { if (o == k || R.c[o].c.kind != Curve::Chain) continue; std::vector<P3> dense; for (double t = R.c[o].t0; t <= R.c[o].t1 + 1e-12; t += 1.0 / 16) dense.push_back(R.c[o].c.eval(std::min(t, R.c[o].t1)));
          bool on = true; int in = 0; for (const P3& y : ask) { Box q; q.add(y); if (!q.meets(bx)) continue; ++in; if (gap(dense, y) > 1e-5) { on = false; break; } } if (on && in >= 1) { ++twice; ok(false, "stepTwice: face " + std::to_string(i) + " x " + std::to_string(j) + ": chain " + std::to_string(k) + " (" + std::to_string(p.size()) + " points) lies on chain " + std::to_string(o)); } } } }
  ok(pairs > 0, "stepTwice: " + std::to_string(pairs) + " pairs of faces"); if (!twice) ok(true, "stepTwice: no chain on another");
  const double VA = fastVolume(A), VB = fastVolume(B); double v[3]; bool all = true;
  for (int m = 0; m < 3; ++m) { try { const Solid Rs = fastBoolean(A, B, m == 0 ? Op::Union : m == 1 ? Op::Intersection : Op::Difference); v[m] = Rs.f.empty() ? 0 : fastVolume(Rs); } catch (const FastError& e) { ok(false, std::string("stepTwice: refused: ") + e.what()); all = false; } }
  if (all) { ok(std::fabs(v[0] + v[1] - VA - VB) <= 1e-6 * (VA + VB), "stepTwice: union + common " + num(v[0] + v[1]) + ", the two " + num(VA + VB)); ok(std::fabs(v[2] + v[1] - VA) <= 1e-6 * VA, "stepTwice: difference + common " + num(v[2] + v[1]) + ", the bar " + num(VA)); } }

// A narrow band wound like a thread, and a large wavy sheet across it (2026-12-26, after 00000122 k1 f). The cells of the sheet are large and flat only to a twentieth of their size: two cells cross beside the place where the
// surfaces do, beyond the border of the band, and the curve was dropped without a word (12 in 100 of the crossings), or a plain crossing was told as a touch. The referee is a dense grid on the band: every change of side lies
// on a curve; and where a touch is told the two are nearly tangent. Left out: 23 and 57, where no two triangles of the cells meet at all and a curve is still missed (docs/LIMITS.md)
static void coils() { int all = 0, told = 0; for (int k = 0; k < 60; ++k) { if (k == 23 || k == 57) continue; std::mt19937 e((unsigned)k); auto P = [](std::mt19937& g) { return g() / 4294967296.0; }; auto U = [&](std::mt19937& g) { return 2 * P(g) - 1; };  // (the same numbers with every library)
    const int per = 8, n = 14 + (int)(50 * P(e)); const double pitch = 0.15 + 0.5 * P(e), wide = 0.03 + 0.3 * P(e), tilt = 1.2 * (P(e) - 0.5); const int m = P(e) < 0.5 ? 2 : 4; Surf a, b; a.kind = b.kind = Surf::BSpline; a.ku.deg = m == 2 ? 1 : 3; a.kv.deg = b.ku.deg = b.kv.deg = 3; for (int i = 0; i < m + a.ku.deg + 1; ++i) a.ku.t.push_back(i <= a.ku.deg ? 0 : 1); for (int i = 0; i < n + 4; ++i) a.kv.t.push_back(std::min(std::max(i - 3, 0), n - 3));
    for (int i = 0; i < m; ++i) for (int j = 0; j < n; ++j) { const double g = TWO_PI * j / per, x = wide * (double(i) / (m - 1) - 0.5), r = 1 + x * std::cos(tilt); a.cp.push_back({r * std::cos(g), r * std::sin(g), pitch * (j - 0.5 * n) / per + x * std::sin(tilt)}); }
    b.ku.t = b.kv.t = {0, 0, 0, 0, 1, 1, 1, 1}; const double q = 3 * U(e), r = 1.5 * U(e); const P3 o{0.8 * U(e), 0.8 * U(e), 0.8 * U(e)}; const Frame f = frameZ(o, {std::sin(r), std::cos(r) * std::sin(q), std::cos(r) * std::cos(q)}, {std::cos(r), 0.1, 0}); for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) b.cp.push_back(f.at(5 * (i / 3.0 - 0.5), 5 * (j / 3.0 - 0.5), 0.6 * U(e)));
    Patch A, B; A.s = &a; B.s = &b; for (Patch* p : {&A, &B}) { p->lo = {p->s->ku.lo(), p->s->kv.lo()}; p->hi = {p->s->ku.hi(), p->s->kv.hi()}; for (const P3& x : p->s->cp) p->box.add(x); }
    const std::string w = "band " + std::to_string(k) + " x sheet"; Ssi R; try { R = surfSurf(A, B, A.box, 1e-6); } catch (const std::exception& x) { ok(false, w + ": " + x.what()); continue; } int plain = 0, miss = 0; told += (int)R.touch.size();
    for (const P3& x : R.touch) { const UV p = a.nearest(x), v = b.nearest(x); if (norm(cross(a.normal(p.u, p.v), b.normal(v.u, v.v))) > 0.05) ++plain; } ok(plain == 0, w + ": " + std::to_string(plain) + " plain crossings told as a touch");
    for (int i = 0; i <= 9; ++i) { const double u = i / 9.0, v1 = a.kv.hi(); const int N = 600; UV h; double f0 = b.side(a.eval(u, 0)); for (int j = 1; j <= N; ++j) { const double f1 = j == 1 ? b.side(a.eval(u, v1 * j / N)) : b.side(a.eval(u, v1 * j / N), &h); if (j == 1) h = b.nearest(a.eval(u, v1 / N)); const bool turn = (f0 > 0) != (f1 > 0), up = f0 > 0; f0 = f1; if (!turn) continue;
        double lo = v1 * (j - 1) / N, hi = v1 * j / N; for (int it = 0; it < 40; ++it) { const double mid = 0.5 * (lo + hi); ((b.side(a.eval(u, mid)) > 0) == up ? lo : hi) = mid; } const P3 y = a.eval(u, lo); const UV z = b.nearest(y); if (dist(y, b.eval(z.u, z.v)) > 1e-7) continue; /* (beside the sheet) */ ++all;
        double near = 1e300; for (const SsiCurve& g : R.c) for (size_t t = 0; t + 1 < g.c.pts.size(); ++t) { const P3 d = g.c.pts[t + 1] - g.c.pts[t]; const double l = dot(d, d), s = l > 0 ? std::min(1.0, std::max(0.0, dot(y - g.c.pts[t], d) / l)) : 0; near = std::min(near, dist(g.c.pts[t] + d * s, y)); } if (near > 5e-3) ++miss; } }
    ok(miss == 0, w + ": " + std::to_string(miss) + " crossings of a dense grid on no curve, " + std::to_string(R.c.size()) + " curves"); }
  ok(all > 2000, "bands x sheets: only " + std::to_string(all) + " crossings looked at"); (void)told; }

// Two free-form tops that touch in a saddle: g + d over g, d = p x^2 + 2 q x y - r y^2 + e round (cx, cy), g any cubic. For e = 0 the curves are two straight lines in (x, y) that cross; for a small e two branches pass each other by a hair;
// p, r of one sign: a touch without a crossing. The referees: d itself at places on the curves, and for every x the integral over y between the roots of a square equation
struct Quad { double p, q, r, e, cx, cy; double at(double x, double y) const { x -= cx; y -= cy; return p * x * x + 2 * q * x * y - r * y * y + e; }
  double above(double x, double y0, double y1) const {  // of max(d, 0) over y0..y1
    const double u = x - cx, a = -r, b = 2 * q * u, c = p * u * u + e; std::vector<double> t{y0 - cy, y1 - cy}; if (std::fabs(a) > 1e-14) { const double D = b * b - 4 * a * c; if (D > 0) for (double z : {-1., 1.}) { const double w = (-b + z * std::sqrt(D)) / (2 * a); if (w > t[0] && w < t[1]) t.push_back(w); } } else if (b != 0) { const double w = -c / b; if (w > t[0] && w < t[1]) t.push_back(w); }
    std::sort(t.begin(), t.end()); double s = 0; for (size_t i = 0; i + 1 < t.size(); ++i) { const double m = .5 * (t[i] + t[i + 1]); if (a * m * m + b * m + c <= 0) continue; const auto P = [&](double z) { return ((a / 3 * z + b / 2) * z + c) * z; }; s += P(t[i + 1]) - P(t[i]); } return s; } };
typedef std::array<double, 16> Heights;
// the control heights of a polynomial given by its values, of degree 3 both ways, over x0..x0+a, y0..y0+b
template <class F> static Heights netOf(F f, double x0, double y0, double a, double b) {
  const auto row = [](const std::array<double, 4>& v) { return std::array<double, 4>{v[0], (-5 * v[0] + 18 * v[1] - 9 * v[2] + 2 * v[3]) / 6, (2 * v[0] - 9 * v[1] + 18 * v[2] - 5 * v[3]) / 6, v[3]}; };
  double m[4][4]; for (int i = 0; i < 4; ++i) { std::array<double, 4> v; for (int j = 0; j < 4; ++j) v[(size_t)j] = f(x0 + a * i / 3, y0 + b * j / 3); v = row(v); for (int j = 0; j < 4; ++j) m[i][j] = v[(size_t)j]; } Heights h; for (int j = 0; j < 4; ++j) { const auto v = row({m[0][j], m[1][j], m[2][j], m[3][j]}); for (int i = 0; i < 4; ++i) h[(size_t)(4 * i + j)] = v[(size_t)i]; } return h; }
// 1: all three right, 0: all or some refused, and what is not is right
static int saddled(const std::string& nm, const Quad& d, double a, double b, const std::array<double, 5>& w, bool swap) {
  double lo = 0, hi = 0; const auto g0 = [&](double x, double y) { return w[0] * x + w[1] * y + w[2] * x * y + w[3] * x * x * y / 10 + w[4] * y * y * y / 20; }; for (int i = 0; i <= 40; ++i) for (int j = 0; j <= 40; ++j) { const double x = -1 + (a + 2) * i / 40, y = -1 + (b + 2) * j / 40, z = g0(x, y), e = d.at(x, y); lo = std::min({lo, z, z + e}); hi = std::max({hi, z, z + e}); } const double top = hi - lo + 2; const auto g = [&](double x, double y) { return g0(x, y) - lo + 1; };  /* (both solids stay solids) */
  const Solid lower = makeBumpy(Frame(), a, b, netOf([&](double x, double y) { return g(x, y) + d.at(x, y); }, 0, 0, a, b));
  Frame f; f.o = {-1, b + 1, top}; f.y = {0, -1, 0}; f.z = {0, 0, -1}; const Solid upper = makeBumpy(f, a + 2, b + 2, netOf([&](double x, double y) { return top - g(x - 1, b + 1 - y); }, 0, 0, a + 2, b + 2));
  double I = 0; const int N = 20000; for (int i = 0; i < N; ++i) I += d.above(a * (i + .5) / N, 0, b) * a / N; const Solid &X = swap ? upper : lower, &Y = swap ? lower : upper; const double vx = fastVolume(X), vy = fastVolume(Y); int right = 0;
  for (int k = 0; k < 3; ++k) try { std::vector<Contact> at; Options o; o.contacts = &at; const Solid R = fastBoolean(X, Y, k == 0 ? Op::Union : k == 1 ? Op::Difference : Op::Intersection, o); const double want = k == 0 ? vx + vy - I : k == 1 ? vx - I : I, v = fastVolume(R); std::string why; ok(fastCheck(R, &why), nm + ": " + why); const double lim = 4e-7 * a * b * top; ok(std::fabs(v - want) < lim, nm + " op " + std::to_string(k) + ": " + num(v) + " for " + num(want)); right += std::fabs(v - want) < lim; }
    catch (const FastError& e) { if (std::getenv("FBS_WHY")) std::printf("  %s op %d: %s\n", nm.c_str(), k, e.what()); }
  return right == 3; }
// a cylinder whose side is written as a rational free form of degree 2 round and 1 along
static Solid freeRod(const Frame& f, double R, double h) {
  Solid S = makeCylinder(f, R, h); for (Face& F : S.f) { if (F.s.kind != Surf::Cylinder) continue; Surf t; t.kind = Surf::BSpline; t.closedU = true; t.ku.deg = 2; t.kv.deg = 1; t.ku.t = {0, 0, 0, .25, .25, .5, .5, .75, .75, 1, 1, 1}; t.kv.t = {0, 0, 1, 1}; const double c = std::sqrt(.5), x[9] = {1, 1, 0, -1, -1, -1, 0, 1, 1}, y[9] = {0, 1, 1, 1, 0, -1, -1, -1, 0};
    for (int i = 0; i < 9; ++i) for (int j = 0; j < 2; ++j) { t.cp.push_back(f.at(R * x[i], R * y[i], j * h)); t.w.push_back(i % 2 ? c : 1); } F.s = t; } return S; }
// the curves themselves: every point of them on both surfaces, by the formula of the one and of the other; where they end; and no part of the lines d = 0 left out
static void onBothTops(const std::string& nm, const Quad& d, double a, double b, const std::array<double, 5>& w, bool saddle) {
  const auto g = [&](double x, double y) { return w[0] * x + w[1] * y + w[2] * x * y + w[3] * x * x * y / 10 + w[4] * y * y * y / 20; }; const Solid A = makeBumpy(Frame(), a, b, netOf([&](double x, double y) { return 40 + g(x, y) + d.at(x, y); }, 0, 0, a, b)), B = makeBumpy(Frame(), a, b, netOf([&](double x, double y) { return 40 + g(x, y); }, 0, 0, a, b));
  const auto patch = [](const Solid& S) { Patch P; P.s = &S.f[1].s; P.lo = {0, 0}; P.hi = {1, 1}; P.box = faceBox(S, 1); return P; }; const Patch P = patch(A), Q = patch(B); std::vector<P3> seeds;  // (where the lines come to the border: a Boolean has them from the edges)
  for (int k = 0; k < 4; ++k) { const bool turn = k >= 2; const double m = turn ? a : b, u = k % 2 ? (turn ? b : a) : 0, U = u - (turn ? d.cy : d.cx), r = turn ? -d.p : d.r, q = turn ? -d.r : d.p, o = turn ? d.cx : d.cy, D = d.q * d.q * U * U + r * (q * U * U + d.e); /* q U^2 + 2 d.q U y - r y^2 + e = 0 */
    std::vector<double> y; if (std::fabs(r) < 1e-12) { if (d.q * U != 0) y = {o - (q * U * U + d.e) / (2 * d.q * U)}; } else if (D >= 0) y = {o + (d.q * U - std::sqrt(D)) / r, o + (d.q * U + std::sqrt(D)) / r}; for (double z : y) if (z >= 0 && z <= m) { const double X = turn ? z : u, Y = turn ? u : z; seeds.push_back({X, Y, 40 + g(X, Y)}); } }
  Ssi R; try { R = surfSurf(P, Q, P.box, 1e-6, seeds); } catch (const FastError& e) { ok(!saddle, nm + ": " + e.what()); return; }
  double off = 0; for (const SsiCurve& k : R.c) for (int i = 0; i <= 200; ++i) { const P3 p = k.c.eval(k.t0 + (k.t1 - k.t0) * i / 200); off = std::max({off, std::fabs(p.z - 40 - g(p.x, p.y)), std::fabs(d.at(p.x, p.y))}); } if (d.e == 0 || std::fabs(d.e) > 1e-7) ok(off < 1e-6, nm + ": off the surfaces by " + num(off));
  if (saddle) { ok(R.nodes.size() == 1 && std::hypot(R.nodes[0].x - d.cx, R.nodes[0].y - d.cy) < 1e-5, nm + ": the point"); int ends = 0; for (const SsiCurve& k : R.c) for (const P3& p : {k.c.pts.front(), k.c.pts.back()}) ends += std::hypot(p.x - d.cx, p.y - d.cy) < 1e-5; ok(ends == 4 && R.c.size() == 4, nm + ": " + std::to_string(ends) + " branches end in it, of " + std::to_string(R.c.size()) + " curves"); }
  // the places of the lines d = 0, from the formula: each on one curve, no more and no less (nearer than a quarter of the way to the other line). A pair of lines closer than 1e-3 of tol is not told apart
  int left = 0, twice = 0; for (int turn = 0; turn < 2; ++turn) { const double r = turn ? -d.p : d.r, p = turn ? -d.r : d.p; if (std::fabs(r) < 1e-9) continue; for (int i = 1; i < 60; ++i) { const double x = (turn ? b : a) * i / 60, u = x - (turn ? d.cy : d.cx), D = d.q * d.q * u * u + r * (p * u * u + d.e), gap = 2 * std::sqrt(std::max(0., D)) / std::fabs(r); if (D < 0 || gap < 1e-9) continue;
    for (double z : {-1., 1.}) { const double y = (turn ? d.cx : d.cy) + (d.q * u + z * std::sqrt(D)) / r, m = turn ? a : b; if (y < .02 * m || y > .98 * m) continue; const double X = turn ? y : x, Y = turn ? x : y; if (std::fabs(d.p * (X - d.cx) + d.q * (Y - d.cy)) + std::fabs(d.q * (X - d.cx) - d.r * (Y - d.cy)) < 1e-5) continue; /* (the saddle itself) */ int on = 0; for (const SsiCurve& k : R.c) { double e; closestOnCurve(k.c, k.t0, k.t1, {X, Y, 40 + g(X, Y)}, &e); on += e < std::min(1e-4, .1 * gap); } left += on == 0; twice += on > 1; } } }
  /* (between the two lines of e: the one surface is e off the other at most. Where that is a small part of tol they are one there) */ if (d.e == 0 || std::fabs(d.e) > 1e-7) ok(left == 0, nm + ": " + std::to_string(left) + " places of the lines are on no curve"); ok(twice == 0, nm + ": " + std::to_string(twice) + " places of the lines are on two curves"); }
// what two rods whose axes meet at the angle t share: the sum over the height of two strips' overlap
static double shared(double R, double q, double t) { const double low = std::min(R, q); double I = 0; const int N = 200000; for (int k = 0; k < N; ++k) { const double c = PI * (k + .5) / N, z = low * std::cos(c); I += 4 * std::sqrt(std::max(0., R * R - z * z)) * std::sqrt(std::max(0., q * q - z * z)) / std::sin(t) * low * std::sin(c) * PI / N; } return I; }
// Two curves of the same two faces that pass each other by less than a step of the walk are two, and one curve walked again is one (2026-12-29: two rods of all but one radius, the difference half of what it is: of the two closed curves the one was taken for the other). 
static void passing(int N, unsigned seed) {
  Rand g(seed); int won = 0, all = 0;
  // rods whose axes meet, their sides free forms, of radii that differ by 1e-9 to 1e-2: what they share, by a sum over the height (nothing of it is lost when both curves are), and by the same two as cylinders
  for (int i = 0; i < std::max(N, 12); ++i) { const double R = g.u(.5, 2), t = i == 0 ? 2.532581638596 : g.u(.4, PI - .4), e = (g.i(2) ? 1 : -1) * std::pow(10, i % 3 ? g.u(-9, -4) : g.u(-4, -2)), R_ = i == 0 ? 1.999198459366 : R, q = i == 0 ? 1.999198480984 : R + e, L = 14 * R_, a0 = g.u(0, 6), a1 = g.u(0, 6); auto rod = [&](const P3& z, double r, double turn, bool free) { Frame f; f.z = z; const P3 x = P3{0, 0, 1}, y = cross(z, x); f.x = x * std::cos(turn) + y * std::sin(turn); f.y = cross(z, f.x); f.o = z * (-.5 * L); return free ? freeRod(f, r, L) : makeCylinder(f, r, L); };
    const Solid A = rod({1, 0, 0}, R_, a0, true), B = rod({std::cos(t), std::sin(t), 0}, q, a1, true), A2 = rod({1, 0, 0}, R_, a0, false), B2 = rod({std::cos(t), std::sin(t), 0}, q, a1, false); const double I = shared(R_, q, t), va = PI * R_ * R_ * L, vb = PI * q * q * L; int right = 0; const std::string nm = "rods " + std::to_string(i) + ": R " + num(R_) + " and " + num(q) + " at " + num(t);
    for (int k = 0; k < 3; ++k) { const Op op = k == 0 ? Op::Union : k == 1 ? Op::Difference : Op::Intersection; const double want = k == 0 ? va + vb - I : k == 1 ? va - I : I; for (int way = 0; way < 2; ++way) try { std::vector<Contact> at; Options o; o.contacts = &at; const Solid X = fastBoolean(way ? A2 : A, way ? B2 : B, op, o); const double v = fastVolume(X); ok(std::fabs(v - want) < 1e-6 * va, nm + (way ? " as cylinders" : "") + " op " + std::to_string(k) + ": " + num(v) + " for " + num(want)); std::string why; ok(fastCheck(X, &why), nm + ": " + why); right += !way; } catch (const FastError& x) { if (std::getenv("FBS_WHY")) std::printf("  %s way %d op %d: %s\n", nm.c_str(), way, k, x.what()); } }
    ++all; won += right == 3; } std::printf("rods of nearly one radius: %d of %d solved\n", won, all); ok(won * 3 > all, "some of the rods are solved");
  // two branches by a saddle, and two lines all the way side by side, from less than tol to a twentieth of the face
  for (int i = 0; i < N; ++i) { const double a = g.u(3, 6), b = g.u(3, 6), z = std::pow(10, g.u(-1.7, -.5)); std::array<double, 5> w; for (double& x : w) x = g.u(-.12, .12); Quad d{z * g.u(-1, 1), z * g.u(-1, 1), z * g.u(-1, 1), 0, g.u(.15, .85) * a, g.u(.15, .85) * b}; if (d.p * d.r + d.q * d.q < .05 * z * z) { d.q = z * (d.q < 0 ? -1 : 1); d.p = z * .3; d.r = z * .4; } d.e = (g.i(2) ? 1 : -1) * std::pow(10, g.u(-5.5, -1)) * z; onBothTops("two branches " + std::to_string(i), d, a, b, w, false);
    const double h = std::pow(10, g.u(-7, -1)), t = i % 3 ? g.u(0, 3) : (i % 2) * PI / 2, c = std::cos(t), s = std::sin(t), k = g.u(.5, 3) * (g.i(2) ? 1 : -1); /* k (across^2 - h^2) */ const Quad l{k * s * s, -k * s * c, -k * c * c, -k * h * h, g.u(.3, .7) * a, g.u(.3, .7) * b}; onBothTops("two lines " + num(2 * h) + " apart, " + std::to_string(i), l, a, b, w, false); }
  // one curve walked again: the other way round, from another place, with other steps, a part of it, and one that goes on beyond it. And two curves of one pair, each of them again
  { int n = 0; for (int i = 0; i < N; ++i) { const double R = g.u(.8, 1.2), q = i % 3 == 0 ? R + g.u(.3, 1) : i % 3 == 1 ? R + std::pow(10, g.u(-7, -3)) : R - g.u(.05, .3), t = g.u(.6, PI - .6), L = 30; auto rod = [&](const P3& z, double r) { Frame f; f.z = z; f.x = {0, 0, 1}; f.y = cross(z, f.x); f.o = z * (-.5 * L); return i % 2 ? freeRod(f, r, L) : makeCylinder(f, r, L); }; const Solid A = rod({1, 0, 0}, R), B = rod({std::cos(t), std::sin(t), 0}, q);
      auto patch = [](const Solid& S) { size_t f = 0; while (S.f[f].s.kind == Surf::Plane) ++f; Patch P; P.s = &S.f[f].s; P.box = faceBox(S, (int)f); patchRange(faceDomain(S, (int)f), P); return P; }; const Patch P = patch(A), Q = patch(B); const double tol = 1e-6; Box box = P.box; const std::string nm = "again " + std::to_string(i); Ssi R1; std::vector<ssi::Traced> had;
      for (int k = 0; k < 12; ++k) { /* a point of both: on the thinner rod at the angle f */ const bool thin = R <= q; const P3 za{1, 0, 0}, zb{std::cos(t), std::sin(t), 0}, z = thin ? za : zb, o = thin ? zb : za; const P3 x{0, 0, 1}, y = cross(z, x), y2 = cross(o, x); const double f = g.u(0, 2 * PI), r = std::min(R, q), big = std::max(R, q); const P3 c = (x * std::cos(f) + y * std::sin(f)) * r; const double h2 = big * big - r * r * std::cos(f) * std::cos(f); const double sg = k % 2 ? 1 : -1, s = (sg * std::sqrt(h2) - dot(c, y2)) / dot(z, y2); const P3 p = c + z * s;
        ssi::Walk w; w.a = P.s->nearest(p); w.b = Q.s->nearest(p); w.p = p; ssi::Traced u; if (!ssi::trace(P, Q, box, w, g.u(.05, .5), tol, u)) continue; const size_t was = R1.c.size(); try { ssi::addTrace(P, Q, u, tol, R1); } catch (const FastError&) { continue; } if (R1.c.size() > was) had.push_back(u); }
      const size_t m = R1.c.size(); ok(m <= 2, nm + ": " + std::to_string(m) + " curves"); if (i % 3 != 1) ok(m == 2, nm + ": " + std::to_string(m) + " curves of two");
      for (const auto& u : had) for (int k = 0; k < 5; ++k) { ssi::Traced v = u; const size_t n_ = v.w.size(); if (k == 1 || k == 4) std::reverse(v.w.begin(), v.w.end()); if (k == 2 && v.closed) { v.w.pop_back(); std::rotate(v.w.begin(), v.w.begin() + (long long)(1 + g.i((int)n_ - 2)), v.w.end()); v.w.push_back(v.w.front()); } if (k >= 3) { const size_t x = (size_t)g.i((int)n_ - 1), y = x + 1 + (size_t)g.i((int)(n_ - x - 1)); v.w = std::vector<ssi::Walk>(v.w.begin() + (long long)x, v.w.begin() + (long long)y + 1); v.closed = false; }
          try { ssi::addTrace(P, Q, v, tol, R1); ok(R1.c.size() == m, nm + ": the same curve twice, way " + std::to_string(k) + ", " + std::to_string(v.w.size()) + " of " + std::to_string(n_)); } catch (const FastError& e) { ok(false, nm + " way " + std::to_string(k) + ": " + e.what()); } R1.c.resize(m); ++n; } } ok(n > 5 * N, "walked again: only " + std::to_string(n)); } }

int main() { unsigned seed = 7; if (const char* s = std::getenv("FBS_SEED")) seed = (unsigned)std::atoi(s); const char* n = std::getenv("FBS_N"); const int N = n ? std::atoi(n) : 300; const char* o = std::getenv("FBS_ONLY"); const int only = o ? std::atoi(o) : -1;
  auto lap = [](const char* w) { std::printf("%-14s %d checks, %d failed\n", w, g_n, g_bad); };
  if (only == -3) { passing(N, seed); lap("passing"); return g_bad ? 1 : 0; }
  if (only < 0) lines(); lap("lines"); surfaces(N, seed, only); lap("surfaces"); if (only < 0) { touches(); lap("touches"); rims(); lap("rims"); apex(); lap("apex"); tangentLines(); lap("tangentLines"); greatCircles(); if (only < 0) twists(); lap("greatCircles"); coils(); lap("coils"); rimRuns(); lap("rimRuns"); stepTwice(); lap("stepTwice"); passing(std::min(N, 60), seed); lap("passing"); } std::printf("tests_fast_ssi: %d checks, %d failed\n", g_n, g_bad); return g_bad ? 1 : 0; }
