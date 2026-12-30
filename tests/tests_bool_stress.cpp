// tests_fast_bool_stress — the Boolean of two (fb_boolean.hpp) and the cut by a sheet (fb_split.hpp) on placings made to be
// awkward: faces flush, an edge on a face, a corner on a face, touching, nearly touching, very thin walls, very small parts left
// over, the same solid turned. Each case is asked again moved, turned and scaled, and with the two the other way round.
//   FBS_N=n        cases of each random family (default 60)       FBS_ONLY=name   only the families whose name has this in it
//                  (the ring family, n / 2: its triangles are slow. The default stays near a minute with g++; FBS_N=120 gives the ring family as before)
//   FBS_VERBOSE=1  every refusal and every case                    FBS_CASE=k      only case k of the families run
// The referees do not come from the engine: volumes by formula (one integral for the ring, by Simpson's rule), the identities
// |A u B| + |A n B| = |A| + |B| and |A - B| + |A n B| = |A|, points asked of the formulas of A and B, and the same answer
// after a rigid move and a scale. A refusal is never a failure here, but it is counted; a wrong answer is.
// Random numbers: std::mt19937 only, turned into doubles by hand (the distributions of the standard library are not the
// same in libstdc++ and libc++), one call per statement (the order in which arguments are evaluated is free).
#include "fast/fb_boolean.hpp"
#include "fast/fb_fillet.hpp"
#include "fast/fb_deform.hpp"
#include "fast/fb_multi.hpp"
#include "fast/fb_extrude.hpp"
#include "fast/fb_cap.hpp"
#include "fast/fb_wire.hpp"
#include "fast/fb_make.hpp"
#include "fast/fb_mesh.hpp"
#include "fast/fb_many.hpp"
#include "fast/fb_split.hpp"
#include "fast/fb_trim.hpp"
#include "fast/fb_volume.hpp"
#include "tests_fast_shapes.hpp"
#include <chrono>
#include <cstring>
#include <memory>
#include <cstdio>
#include <map>

static long long g_n = 0, g_bad = 0; static bool g_verbose = false; static std::string g_case; static unsigned g_seed = 1;
static void ok(bool c, const std::string& what) { ++g_n; if (!c) { ++g_bad; if (g_bad < 300) std::printf("FAILED %s\n", what.c_str()); } }
static std::string num(double v) { char b[40]; std::snprintf(b, sizeof b, "%.10g", v); return b; }

static std::mt19937 g_rng(1); static Options g_opt;  // FBS_NORETRY=1: without the second and third tolerance (to see why the first one refused)
static double R01() { return (double)g_rng() / 4294967296.0; }
static double RU(double a, double b) { const double t = R01(); return a + (b - a) * t; }
static int RI(int n) { return (int)(g_rng() % (unsigned)n); }
static P3 RP(double a, double b) { const double x = RU(a, b); const double y = RU(a, b); const double z = RU(a, b); return {x, y, z}; }
static Frame RF(double spread) { const P3 o = RP(-spread, spread); const P3 z = RP(-1, 1); const P3 x = RP(-1, 1); return frameZ(o, norm(z) > 1e-3 ? z : P3{0, 0, 1}, x); }

// a shape moved rigidly by m and scaled by k: x -> m.at(k x)
static Shape movedShape(const Shape& s, const Frame& m, double k) {
  Shape r; r.s = moved(s.s, m, k); r.vol = s.vol < 0 ? -1 : s.vol * k * k * k; r.name = s.name; const auto f = s.f; r.f = [=](const P3& p) { const P3 l = m.local(p); return k * f(l * (1 / k)); }; return r; }
static Frame compose(const Frame& m, const Frame& f) {  // f given in m's coordinates, as a frame of the world
  Frame r; r.o = m.at(f.o.x, f.o.y, f.o.z); auto D = [&](const P3& p) { return m.x * p.x + m.y * p.y + m.z * p.z; }; r.x = D(f.x); r.y = D(f.y); r.z = D(f.z); return r; }

// ---- the volume of the part of a ring (centre 0, axis z, radii R, q) with x < c, by an integral over the radius
static double ringBelow(double R, double q, double c) {
  auto g = [&](double t) { const double rho = R + q * std::sin(t); double ang; if (c >= rho) ang = TWO_PI; else if (c <= -rho) ang = 0; else ang = TWO_PI - 2 * std::acos(c / rho);
    return 2 * q * std::cos(t) * q * std::cos(t) * rho * ang; };  // d rho = q cos t dt, the height of the disk 2 q cos t
  // split where rho = |c| (the kink), Simpson on every piece, fine
  std::vector<double> cuts{-PI / 2, PI / 2}; for (double z : {c, -c}) { const double s = (std::fabs(z) - R) / q; if (s > -1 && s < 1) cuts.push_back(std::asin(s)); } std::sort(cuts.begin(), cuts.end());
  double v = 0; for (size_t i = 0; i + 1 < cuts.size(); ++i) { const double a = cuts[i], b = cuts[i + 1]; const int n = 4000; const double h = (b - a) / n; double s = g(a) + g(b); for (int k = 1; k < n; ++k) s += g(a + k * h) * (k % 2 ? 4 : 2); v += s * h / 3; } return v; }

// ---- what one case gives
struct Tally { int cases = 0, solved = 0, wrongs = 0, measure = 0; std::map<std::string, int> refused; double worst = 0, ms = 0, slowest = 0; std::string slow; };
static std::map<std::string, Tally> g_t;

// the volume of the triangles (fb_mesh.hpp, which lifts the faces as fb_face.hpp does): a second measure, apart from fb_volume.hpp
static double meshVolumeNow(const Solid& S) { if (S.f.empty()) return 0; MeshOptions o; o.sag = 2e-5 * boxOf(S).size(); const SolidMesh M = meshSolid(S, o); double v = 0; for (const FaceMesh& f : M.f) { if (!f.ok) return std::nan(""); for (size_t i = 0; i + 2 < f.tri.size(); i += 3) { const P3 &a = f.p[(size_t)f.tri[i]], &b = f.p[(size_t)f.tri[i + 1]], &c = f.p[(size_t)f.tri[i + 2]]; v += dot(a, cross(b, c)) / 6; } } return v; }
// meshFace may not end on a ring face with a very small hole (an area of less than 1e-11 of the whole ring in (u, v): a ring cut off at its outer
// equator by 1e-10 of the tube; 1e-9, about 7e-11 of the ring, still ends; more than 40 s, mesh lane told, 2026-12-25). Such a solid is not given to the triangles: NaN, and the case counts as
// failed if its volume missed. No thread (the build for the browser, wasm, has none): a time limit would need one
static bool tinyHole(const Solid& S) {
  for (int f = 0; f < (int)S.f.size(); ++f) { if (S.f[(size_t)f].s.kind != Surf::Torus) continue; const Domain D = faceDomain(S, f); if (!(D.Tx > 0 && D.Ty > 0)) continue; double hole = 0;
    for (const auto& l : D.loops) { if (l.wx || l.wy) continue; double A = 0; for (size_t k = 0; k + 1 < l.q.size(); ++k) A += 0.5 * (l.q[k].u * l.q[k + 1].v - l.q[k + 1].u * l.q[k].v); hole += std::fabs(A); }
    if (hole > 0 && hole < 1e-11 * D.Tx * D.Ty) return true; }
  return false; }
static double meshVolume(const Solid& S) { if (tinyHole(S)) { std::printf("  (a ring face with a very small hole: not given to the triangles)\n"); return std::nan(""); } return meshVolumeNow(S); }

struct Answer { bool solved[3] = {false, false, false}; double v[3] = {0, 0, 0}; std::string why[3]; };

// all three operations, checked against the formulas. want: |A n B| by formula (< 0: not known). Returns what was solved
static Answer three(Tally& T, const std::string& nm, const Shape& A, const Shape& B, double want, double rel, bool points = true) {
  Answer a; const double va = fastVolume(A.s), vb = fastVolume(B.s), sum = va + vb; Box q = boxOf(A.s); { const Box w = boxOf(B.s); q.add(w.lo); q.add(w.hi); }
  if (A.vol > 0) ok(std::fabs(va - A.vol) <= 1e-7 * A.vol, nm + ": the volume of A " + num(va) + " not " + num(A.vol));
  if (B.vol > 0) ok(std::fabs(vb - B.vol) <= 1e-7 * B.vol, nm + ": the volume of B " + num(vb) + " not " + num(B.vol));
  const double eps = 20 * std::max({A.s.tol, B.s.tol, 1e-9 * q.size()}); std::vector<P3> ps; if (points) for (int i = 0; i < 60; ++i) { const double x = RU(q.lo.x, q.hi.x); const double y = RU(q.lo.y, q.hi.y); const double z = RU(q.lo.z, q.hi.z); ps.push_back({x, y, z}); }
  bool wrong = false; Solid keep[3];
  for (int k = 0; k < 3; ++k) { Solid& R = keep[k]; const auto t0 = std::chrono::steady_clock::now();
    try { R = fastBoolean(A.s, B.s, (Op)k, g_opt); a.solved[k] = true; } catch (const FastError& e) { a.why[k] = e.kind + ": " + e.what(); ++T.refused[a.why[k]]; if (g_verbose) std::printf("  %s op %d refused: %s\n", nm.c_str(), k, a.why[k].c_str()); }
    const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count(); T.ms += ms; if (ms > T.slowest) { T.slowest = ms; T.slow = nm + " op " + std::to_string(k); }
    if (!a.solved[k]) continue; std::string why; if (!R.f.empty() && !fastCheck(R, &why)) { ok(false, nm + " op " + std::to_string(k) + ": check " + why); wrong = true; }
    a.v[k] = R.f.empty() ? 0 : fastVolume(R); if (!std::isfinite(a.v[k])) { ok(false, nm + " op " + std::to_string(k) + ": no volume"); wrong = true; continue; }
    // points by formula
    int bad = 0; std::string where; if (!R.f.empty()) { FastInside in(R); for (const P3& p : ps) { const double fa = A.f(p), fb_ = B.f(p); if (std::fabs(fa) < eps || std::fabs(fb_) < eps) continue; const bool ia = fa < 0, ib = fb_ < 0, w = k == 0 ? ia || ib : k == 1 ? ia && ib : ia && !ib; bool g; try { g = in(p); } catch (const FastError&) { continue; } if (g != w) { ++bad; where = "(" + num(p.x) + " " + num(p.y) + " " + num(p.z) + ")"; } } }
    else for (const P3& p : ps) { const double fa = A.f(p), fb_ = B.f(p); if (k == 0 ? std::min(fa, fb_) < -eps : k == 1 ? std::max(fa, fb_) < -eps : fa < -eps && fb_ > eps) { ++bad; where = "(" + num(p.x) + " " + num(p.y) + " " + num(p.z) + ")"; } }
    if (bad) { ok(false, nm + " op " + std::to_string(k) + ": " + std::to_string(bad) + " points on the wrong side, e.g. " + where); wrong = true; } }
  // the volumes: by fb_volume.hpp; where they miss, once more by triangles. What the triangles find right is a fault of the measure, not of the
  // Boolean: told apart (MEASURE), and not a failure of this file
  auto miss = [&](const double* v, double xa, double xb, double r, std::string& why) { const double s2 = xa + xb; bool m = false; const double e0 = (v[0] + v[1] - s2) / s2, e1 = (v[2] + v[1] - xa) / s2;
    if (a.solved[0] && a.solved[1] && std::fabs(e0) > r) { m = true; why += " u + n - a - b = " + num(e0) + " of a + b (u " + num(v[0]) + " n " + num(v[1]) + " a " + num(xa) + " b " + num(xb) + ")"; }
    if (a.solved[2] && a.solved[1] && std::fabs(e1) > r) { m = true; why += " d + n - a = " + num(e1) + " of a + b (d " + num(v[2]) + " n " + num(v[1]) + ")"; }
    if (want >= 0) { const double w = want; if (a.solved[1] && std::fabs(v[1] - w) > r * s2) { m = true; why += " n " + num(v[1]) + " not " + num(w); } if (a.solved[0] && std::fabs(v[0] - (s2 - w)) > r * s2) { m = true; why += " u " + num(v[0]) + " not " + num(s2 - w); } if (a.solved[2] && std::fabs(v[2] - (xa - w)) > r * s2) { m = true; why += " d " + num(v[2]) + " not " + num(xa - w); } }
    return m; };
  { std::string why; if (miss(a.v, va, vb, rel, why)) { double mv[3] = {0, 0, 0}; for (int k = 0; k < 3; ++k) if (a.solved[k]) mv[k] = meshVolume(keep[k]); std::string w2; const bool also = miss(mv, meshVolume(A.s), meshVolume(B.s), 2e-3, w2) || !std::isfinite(mv[0] + mv[1] + mv[2]);
      if (also) { ok(false, nm + ":" + why); wrong = true; } else { ++T.measure; std::printf("MEASURE %s: fb_volume.hpp%s; the triangles: u %s n %s d %s\n", nm.c_str(), why.c_str(), num(mv[0]).c_str(), num(mv[1]).c_str(), num(mv[2]).c_str()); } } }
  const double e0 = (a.v[0] + a.v[1] - sum) / sum, e1 = (a.v[2] + a.v[1] - va) / sum;
  if (a.solved[0] && a.solved[1]) T.worst = std::max(T.worst, std::fabs(e0)); if (a.solved[2] && a.solved[1]) T.worst = std::max(T.worst, std::fabs(e1));
  ++T.cases; if (a.solved[0] && a.solved[1] && a.solved[2]) ++T.solved; if (wrong) ++T.wrongs; ++g_n; return a; }

// every case draws its numbers from a generator of its own: case k of a family is the same whatever else runs (FBS_CASE=family#k)
static std::string g_at; static int g_idx = 0;
static void at(const char* fam, int i) { unsigned h = 2166136261u; for (const char* c = fam; *c; ++c) h = (h ^ (unsigned char)*c) * 16777619u; g_rng.seed(h ^ (g_seed * 2654435761u) ^ (unsigned)(i * 40503)); g_at = std::string(fam) + "#" + std::to_string(i); g_idx = i; }
static bool skip() { return !g_case.empty() && g_case != g_at; }

// the case, then moved and scaled, then the other way round: the volumes go with k^3, a union and a common part stay
static void caseOf(const std::string& fam, const std::string& nm, const Shape& A, const Shape& B, double want, double rel = 1e-6, bool points = true) {
  if (skip()) return; const int idx = g_idx; Tally& T = g_t[fam]; const std::string id = g_at + " " + nm;
  if (g_verbose) std::printf("%s\n", id.c_str());
  const Answer a = three(T, id, A, B, want, rel, points);
  // moved and scaled (the formulas go with them)
  const double ks[3] = {1e-3, 1, 1e3}; const double k = ks[idx % 3]; const Frame m = RF(5 * k);
  const Shape A2 = movedShape(A, m, k), B2 = movedShape(B, m, k); const Answer b = three(T, id + " [moved, k " + num(k) + "]", A2, B2, want < 0 ? -1 : want * k * k * k, rel, points);
  const double k3 = k * k * k; for (int o = 0; o < 3; ++o) if (a.solved[o] && b.solved[o]) { const double s = (fastVolume(A.s) + fastVolume(B.s)); if (std::fabs(b.v[o] / k3 - a.v[o]) > rel * s) ok(false, id + " op " + std::to_string(o) + ": moved and scaled, " + num(b.v[o] / k3) + " not " + num(a.v[o])); }
  // the other way round: union and common part the same
  for (Op o : {Op::Union, Op::Intersection}) { const int i = (int)o; if (!a.solved[i]) continue; try { const Solid R = fastBoolean(B.s, A.s, o, g_opt); const double v = R.f.empty() ? 0 : fastVolume(R); const double s = fastVolume(A.s) + fastVolume(B.s); if (std::fabs(v - a.v[i]) > rel * s) ok(false, id + " op " + std::to_string(i) + ": B, A gives " + num(v) + " not " + num(a.v[i])); } catch (const FastError& e) { ++T.refused["(B, A only) " + e.kind + ": " + e.what()]; } } }

// ---------------------------------------------------------------- the families
static const double G = 0.25;  // the grid
static double grid(double a, double b) { const double x = RU(a, b); return std::max(G, G * std::round(x / G)); }

// 1 boxes, cylinders and balls on a grid: faces flush, edges on faces, corners on corners. The common part of two boxes by formula
static void flush(int n) {
  for (int i = 0; i < n; ++i) { at("flush", i); const double a = grid(.25, 2), b = grid(.25, 2), c = grid(.25, 2); const double x = G * RI(9) - 1, y = G * RI(9) - 1, z = G * RI(9) - 1; const double p = grid(.25, 2), q = grid(.25, 2), r = grid(.25, 2);
    auto ov = [](double lo0, double hi0, double lo1, double hi1) { return std::max(0.0, std::min(hi0, hi1) - std::max(lo0, lo1)); };
    const double want = ov(0, a, x, x + p) * ov(0, b, y, y + q) * ov(0, c, z, z + r); const Frame m = i % 2 ? RF(1) : Frame();
    caseOf("flush boxes", "", movedShape(box(Frame(), a, b, c), m, 1), movedShape(box(at(x, y, z), p, q, r), m, 1), want); }
  for (int i = 0; i < n; ++i) { at("flushround", i); const double a = grid(.5, 2), b = grid(.5, 2), c = grid(.5, 2); const int kind = RI(4); const double rad = grid(.25, 1); const double x = G * RI(9), y = G * RI(9), z = G * RI(5) - .5, h = grid(.25, 2.5); const bool seam = RI(2) == 1; const Frame m = i % 2 ? RF(1) : Frame();
    Shape B = kind == 0 ? cone(at(x, y, z), rad, rad, h, seam) : kind == 1 ? ball(at(x, y, z), rad, seam) : kind == 2 ? cone(at(x, y, z), rad, 0, h, seam) : cone(frameZ({x - 1, y, z + rad}, {1, 0, 0}), rad, rad, a + 2, seam);
    caseOf("flush box and round", B.name + " box " + num(a) + " " + num(b) + " " + num(c) + " r " + num(rad) + " at " + num(x) + " " + num(y) + " " + num(z) + " h " + num(h) + (seam ? " seam" : ""), movedShape(box(Frame(), a, b, c), m, 1), movedShape(B, m, 1), -1); } }

// 2 an edge of a box turned 45 degrees about x, on the top face of another, dipping in by d (d < 0: above): the common part a prism
static void edgeOnFace(int n) {
  for (int i = 0; i < n; ++i) { at("edge", i); const double a = RU(.5, 2), b = RU(.5, 2), c = RU(.5, 2), s = RU(.3, 1.5), L = RU(.3, 3), x0 = RU(-1, a), y0 = RU(.2, b - .2);
    const double ds[] = {0, 0, 1e-9, -1e-9, 1e-7, -1e-7, 1e-5, -1e-5, 1e-3, .1}; const double d = ds[i % 10] * (i % 10 == 9 ? s : 1);
    Frame f; f.o = {x0, y0, c - d}; f.x = {1, 0, 0}; f.y = unit(P3{0, 1, 1}); f.z = unit(P3{0, -1, 1});  // the edge along x at o, the square above it
    const double lx = std::max(0.0, std::min(a, x0 + L) - std::max(0.0, x0)); const double want = d > 0 ? lx * d * d : 0; const Frame m = i % 3 ? RF(1) : Frame();
    caseOf("edge on face", "d " + num(d), movedShape(box(Frame(), a, b, c), m, 1), movedShape(box(f, L, s, s), m, 1), want, d != 0 && std::fabs(d) < 1e-4 ? 1e-5 : 1e-6); } }

// 3 a corner of a cube that points down along its diagonal, on the top face of a box, dipping in by d: the common part a tetrahedron
static void cornerOnFace(int n) {
  for (int i = 0; i < n; ++i) { at("corner", i); const double a = RU(1, 3), c = RU(.5, 2), s = RU(.3, 1); const double ds[] = {0, 1e-9, -1e-9, 1e-6, -1e-6, 1e-4, 1e-2, .2}; const double d = ds[i % 8] * (i % 8 == 7 ? s : 1);
    const P3 diag = unit(P3{1, 1, 1}); const P3 zx = unit(cross(diag, P3{0, 0, 1})); const double spin = RU(0, TWO_PI);  // turn the cube so that its diagonal from the corner at o is +z: the corner points down
    // the turn about one axis that takes the diagonal to +z, then a spin about z
    const P3 t = P3{0, 0, 1}; const P3 ax = unit(cross(diag, t)); const double an = std::acos(dot(diag, t)); auto rot = [&](const P3& v, const P3& k, double th) { return v * std::cos(th) + cross(k, v) * std::sin(th) + k * dot(k, v) * (1 - std::cos(th)); };
    Frame f; f.x = rot(rot({1, 0, 0}, ax, an), t, spin); f.y = rot(rot({0, 1, 0}, ax, an), t, spin); f.z = rot(rot({0, 0, 1}, ax, an), t, spin); (void)zx; f.o = {RU(.4, a - .4), RU(.4, a - .4), c - d};
    const double want = d > 0 ? std::sqrt(3.0) / 2 * d * d * d : 0; const Frame m = i % 2 ? RF(1) : Frame();
    caseOf("corner on face", "d " + num(d), movedShape(box(Frame(), a, a, c), m, 1), movedShape(box(f, s, s, s), m, 1), want, d != 0 && std::fabs(d) < 1e-3 ? 1e-5 : 1e-6); } }

// 4 touching and nearly touching: a ball on a face, a cylinder lying on a face, a ball in a ball, a cylinder in a box of its width
static void touching(int n) {
  const double es[] = {0, 1e-12, -1e-12, 1e-9, -1e-9, 1e-7, -1e-7, 1e-6, -1e-6, 1e-5, -1e-5, 1e-4, -1e-4, 1e-3, -1e-3, .05};
  for (int i = 0; i < n; ++i) { at("touching", i); const double e = es[i % 16]; const double R = RU(.3, 1), a = RU(2.5, 4), c = RU(.5, 2); const bool seam = RI(2) == 1; const Frame m = i % 2 ? RF(1) : Frame(); const int kind = (i / 16) % 4;
    if (kind == 0) { const double bx = RU(1, a - 1); const double by = RU(1, a - 1); const double h = -e * R; const double want = h > 0 ? PI * h * h * (3 * R - h) / 3 : 0;  // a ball on the top face
      caseOf("touching", "ball on a face e " + num(e), movedShape(box(Frame(), a, a, c), m, 1), movedShape(ball(at(bx, by, c + R + e * R), R, seam), m, 1), want, std::fabs(e) < 1e-3 && e != 0 ? 1e-5 : 1e-6); }
    else if (kind == 1) { const double h = -e * R; const double seg = h > 0 ? R * R * std::acos((R - h) / R) - (R - h) * std::sqrt(std::max(0.0, 2 * R * h - h * h)) : 0;  // a cylinder lying on the top face, across it
      caseOf("touching", "cylinder on a face e " + num(e), movedShape(box(Frame(), a, a, c), m, 1), movedShape(cone(frameZ({-1, RU(1, a - 1), c + R + e * R}, {1, 0, 0}), R, R, a + 2, seam), m, 1), seg * a, std::fabs(e) < 1e-3 && e != 0 ? 1e-5 : 1e-6); }
    else if (kind == 2) { const double r = RU(.2, .8) * R; const P3 dir = unit(RP(-1, 1)); const double off = R - r + e * R;  // a ball inside a ball, touching it from inside (e > 0: out a little)
      caseOf("touching", "ball in a ball e " + num(e), movedShape(ball(Frame(), R, seam), m, 1), movedShape(ball(at(dir.x * off, dir.y * off, dir.z * off), r, RI(2) == 1), m, 1), e <= 0 ? 4 * PI * r * r * r / 3 : -1, std::fabs(e) < 1e-3 && e != 0 ? 1e-5 : 1e-6); }
    else { const double w = 2 * R; const double side = w * (1 + e);  // a cylinder standing in a box as wide as it (e > 0: the box a little wider)
      caseOf("touching", "cylinder in its box e " + num(e), movedShape(box(Frame(), side, side, c), m, 1), movedShape(cone(at(side / 2, side / 2, -.5), R, R, c + 1, seam), m, 1), -1, std::fabs(e) < 1e-3 && e != 0 ? 1e-5 : 1e-6); } } }

// 5 very thin: what is left between two boxes, a box and a cylinder, two balls is a wall of 1e-2 .. 1e-6 of the size
static void thin(int n) {
  const double ws[] = {1e-2, 1e-3, 1e-4, 1e-5, 2e-6, 1e-6, 5e-7};
  for (int i = 0; i < n; ++i) { at("thin", i); const double w = ws[i % 7]; const Frame m = i % 2 ? RF(1) : Frame(); const int kind = (i / 7) % 3; const double a = RU(1, 2), b = RU(1, 2), c = RU(1, 2);
    if (kind == 0) { const double p = RU(.3, a - .1);  // a pocket in a box that leaves a floor w thick
      caseOf("thin", "floor " + num(w), movedShape(box(Frame(), a, b, c), m, 1), movedShape(box(at(.05 * a, .05 * b, w), .9 * a, .9 * b, c), m, 1), .81 * a * b * (c - w), 1e-6); (void)p; }
    else if (kind == 1) { const double r = RU(.2, .45) * std::min(a, b);  // a hole whose wall to the side is w thick
      caseOf("thin", "hole by the side " + num(w), movedShape(box(Frame(), a, b, c), m, 1), movedShape(cone(at(r + w, b / 2, -.5), r, r, c + 1, RI(2) == 1), m, 1), PI * r * r * c, 1e-6); }
    else { const double R = RU(.5, 1), r = R - w;  // a ball out of a ball, one centre: a shell w thick
      caseOf("thin", "shell " + num(w), movedShape(ball(Frame(), R, RI(2) == 1), m, 1), movedShape(ball(Frame(), r, RI(2) == 1), m, 1), 4 * PI * r * r * r / 3, 1e-6); } } }

// 6 a very small part left over: the same solid moved by a hair
static void hair(int n) {
  const double ds[] = {1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 3e-8};
  for (int i = 0; i < n; ++i) { at("hair", i); const double d = ds[i % 6]; const Frame m = i % 2 ? RF(1) : Frame(); const int kind = (i / 6) % 4; const P3 dir = unit(RP(-1, 1)); const P3 sh = dir * d; const bool seam = RI(2) == 1;
    if (kind == 0) { const double a = RU(.5, 2), b = RU(.5, 2), c = RU(.5, 2); const double want = std::max(0.0, a - std::fabs(sh.x)) * std::max(0.0, b - std::fabs(sh.y)) * std::max(0.0, c - std::fabs(sh.z));
      caseOf("hair", "box by " + num(d), movedShape(box(Frame(), a, b, c), m, 1), movedShape(box(at(sh.x, sh.y, sh.z), a, b, c), m, 1), want, 1e-6); }
    else if (kind == 1) { const double r = RU(.3, 1), h = RU(.5, 2);  // a cylinder moved along its axis: the common part by formula
      caseOf("hair", "cylinder along by " + num(d), movedShape(cone(Frame(), r, r, h, seam), m, 1), movedShape(cone(at(0, 0, d), r, r, h, RI(2) == 1), m, 1), PI * r * r * (h - d), 1e-6); }
    else if (kind == 2) { const double R = RU(.3, 1); const double dd = d; const double want = PI * (4 * R + dd) * (2 * R - dd) * (2 * R - dd) / 12;  // two balls d apart: a lens
      caseOf("hair", "ball by " + num(d), movedShape(ball(Frame(), R, seam), m, 1), movedShape(ball(at(sh.x, sh.y, sh.z), R, RI(2) == 1), m, 1), want, 1e-6); }
    else { const double R = RU(.6, 1), q = RU(.1, .3) * R;  // a ring moved along its axis
      caseOf("hair", "ring along by " + num(d), movedShape(ring(Frame(), R, q, seam), m, 1), movedShape(ring(at(0, 0, d), R, q, RI(2) == 1), m, 1), -1, 1e-6); } } }

// 7 the same solid turned: about its own axis (the same solid, its seam elsewhere), by a hair about any axis, by 90 degrees (a cube)
static void turned(int n) {
  for (int i = 0; i < n; ++i) { at("turned", i); const int kind = i % 6; const Frame m = i % 2 ? RF(1) : Frame(); const double an = (i / 6) % 3 == 0 ? RU(0, TWO_PI) : (i / 6) % 3 == 1 ? 1e-6 : 1e-3; const bool seam = RI(2) == 1; const bool seam2 = RI(2) == 1;
    auto spun = [&](const P3& ax) { Frame f; const P3 k = unit(ax); auto rot = [&](const P3& v) { return v * std::cos(an) + cross(k, v) * std::sin(an) + k * dot(k, v) * (1 - std::cos(an)); }; f.x = rot({1, 0, 0}); f.y = rot({0, 1, 0}); f.z = rot({0, 0, 1}); return f; };
    if (kind == 0) { const double r = RU(.3, 1), h = RU(.5, 2); Frame f = spun({0, 0, 1}); caseOf("turned", "cylinder about its axis " + num(an), movedShape(cone(Frame(), r, r, h, seam), m, 1), movedShape(cone(f, r, r, h, seam2), m, 1), PI * r * r * h, 1e-6); }
    else if (kind == 1) { const double R = RU(.3, 1); Frame f = spun(RP(-1, 1)); caseOf("turned", "ball about its centre " + num(an), movedShape(ball(Frame(), R, seam), m, 1), movedShape(ball(f, R, seam2), m, 1), 4 * PI * R * R * R / 3, 1e-6); }
    else if (kind == 2) { const double R = RU(.6, 1), q = RU(.1, .4) * R; Frame f = spun({0, 0, 1}); caseOf("turned", "ring about its axis " + num(an), movedShape(ring(Frame(), R, q, seam), m, 1), movedShape(ring(f, R, q, seam2), m, 1), 2 * PI * PI * R * q * q, 1e-6); }
    else if (kind == 3) { const double r = RU(.3, 1), h = RU(.5, 2); Frame f = spun({0, 0, 1}); caseOf("turned", "cone about its axis " + num(an), movedShape(cone(Frame(), r, 0, h, seam), m, 1), movedShape(cone(f, r, 0, h, seam2), m, 1), PI * r * r * h / 3, 1e-6); }
    else if (kind == 4) { const double s = RU(.5, 2); const int q = RI(3); Frame f; f.o = {s, 0, 0}; if (q == 0) { f.x = {0, 1, 0}; f.y = {-1, 0, 0}; f.o = {s, 0, 0}; } else if (q == 1) { f.x = {-1, 0, 0}; f.y = {0, -1, 0}; f.o = {s, s, 0}; } else { f.x = {0, 0, 1}; f.y = {0, 1, 0}; f.z = {-1, 0, 0}; f.o = {s, 0, 0}; }
      caseOf("turned", "cube onto itself", movedShape(box(Frame(), s, s, s), m, 1), movedShape(box(f, s, s, s), m, 1), s * s * s, 1e-6); }
    else { const double s = RU(.5, 2); const P3 c{s / 2, s / 2, s / 2}; Frame f = spun(RP(-1, 1)); f.o = c - (f.x * c.x + f.y * c.y + f.z * c.z);  // a cube turned a little about its centre
      caseOf("turned", "cube about its centre " + num(an), movedShape(box(Frame(), s, s, s), m, 1), movedShape(box(f, s, s, s), m, 1), -1, 1e-6); } } }

// 8 a ring and a plane: through the inner equator (the section crosses itself there), near it, through the axis, along the top
static void ringPlane(int n) {
  for (int i = 0; i < n; ++i) { at("ring", i); const double R = RU(.6, 1.2), q = RU(.15, .45) * R; const bool seam = RI(2) == 1; const Frame m = i % 2 ? RF(1) : Frame(); const double es[] = {0, 1e-9, -1e-9, 1e-6, -1e-6, 1e-3, -1e-3, 0}; const double e = es[i % 8];
    const int kind = (i / 8) % 3; double c; std::string w;
    if (kind == 0) { c = R - q + e * q; w = "inner equator"; } else if (kind == 1) { c = R + q - e * q; w = "outer equator"; } else { c = e * q; w = "axis"; }
    // the box x < c, big: the common part is the ring below c
    const double want = ringBelow(R, q, c); const double L = 3 * (R + q);
    caseOf("ring and plane", w + " e " + num(e), movedShape(ring(Frame(), R, q, seam), m, 1), movedShape(box(at(c - 2 * L, -L, -L), 2 * L, 2 * L, 2 * L), m, 1), want, std::fabs(e) < 1e-3 && e != 0 ? 1e-5 : 2e-6);
    // and cut by a sheet: the plane itself
    if (!skip()) { Tally& T = g_t["ring split"]; ++T.cases; Solid sh; { Solid b = makeBox(at(c, -L, -L), 1, 2 * L, 2 * L); std::vector<Face> k{b.f[0]}; for (const Face& F : b.f) if (F.s.kind == Surf::Plane && std::fabs(std::fabs(F.s.f.z.x) - 1) < 1e-12 && std::fabs(F.s.f.o.x - c) < 1e-12) { k = {F}; break; } b.f = k; ftidy::compact(b); sh = moved(b, m, 1); }
      try { const auto P = fastSplit(moved(ring(Frame(), R, q, seam).s, m, 1), sh); double lo = 0, all = 0; for (const SplitPart& p : P) { const double v = fastVolume(p.s); all += v; const P3 x = m.local(p.s.v.empty() ? p.s.f[0].s.eval(.1, .1) : p.s.v[0].p); (void)x; }
        const double tot = 2 * PI * PI * R * q * q; ok(std::fabs(all - tot) <= 1e-6 * tot, "ring split " + w + " e " + num(e) + ": the parts " + num(all) + " not " + num(tot)); (void)lo; ++T.solved; }
      catch (const FastError& er) { ++T.refused[er.kind + ": " + er.what()]; if (g_verbose) std::printf("  ring split %s e %s refused: %s\n", w.c_str(), num(e).c_str(), er.what()); } } } }

// 9 random pairs of nine kinds (as tests_fast_boolean), placed by this file's own random numbers
static Shape pick(int kind, const Frame& f) {
  switch (kind) { case 0: { const double a = RU(.3, 2), b = RU(.3, 2), c = RU(.3, 2); return box(f, a, b, c); } case 1: { const double r = RU(.2, 1), h = RU(.3, 2.5); return cone(f, r, r, h, RI(2) == 1); }
    case 2: { const double a = RU(.3, 1), b = RU(.1, .9), h = RU(.3, 2); return cone(f, a, b, h, RI(2) == 1); } case 3: { const double a = RU(.3, 1), h = RU(.3, 2); return cone(f, a, 0, h, RI(2) == 1); }
    case 4: { const double r = RU(.2, 1); return ball(f, r, RI(2) == 1); } case 5: { const double R = RU(.4, 1), q = RU(.1, .35); return ring(f, R, std::min(q, .9 * R), RI(2) == 1); }
    case 6: { const double L = RU(.5, 2), q = RU(.1, .5), h = RU(.3, 1.5); return slot(f, L, q, h); } case 7: { const double a = RU(1, 3), b = RU(1, 3), q = RU(.1, .4), h = RU(.3, 1.5); return rounded(f, a, b, q, h); }
    default: { std::array<double, 16> h; for (double& x : h) x = RU(.5, 1.6); const double a = RU(.8, 2), b = RU(.8, 2); return bumpy(f, a, b, h); } } }
static void randomPairs(int n) {
  for (int i = 0; i < n; ++i) { at("random", i); const int ka = RI(9), kb = RI(9); const Frame fa = RF(.8), fb_ = RF(.8); const Shape A = pick(ka, fa); const Shape B = pick(kb, fb_); caseOf("random", A.name + ", " + B.name, A, B, -1, 2e-6); } }

// 10 free forms that lie on others: a B-spline top that is a plane (flat or leaning), with a box on it, in it, through it;
// a ball as one free form against the same ball as a sphere, and a hair larger or smaller
static void freeFlush(int n) {
  const double es[] = {0, 0, 1e-9, -1e-9, 1e-6, -1e-6, 1e-3, -1e-3};
  for (int i = 0; i < n; ++i) { at("freeflush", i); const double e = es[i % 8]; const Frame m = i % 2 ? RF(1) : Frame(); const int kind = (i / 8) % 3;
    if (kind < 2) { const double a = RU(1, 2), b = RU(1, 2), t = kind == 0 ? 0 : RU(-.2, .2); std::array<double, 16> h; for (int k = 0; k < 16; ++k) h[(size_t)k] = 1 + t * ((k / 4) / 3.0 - .5);  // heights linear in x: a plane
      const double x0 = RU(.1, .4) * a, y0 = RU(.1, .4) * b, w = RU(.3, .5) * a, d = RU(.3, .5) * b; const double xm = x0 + w / 2;  // a box from below whose top lies on the top of the free form (+ e)
      const double top = 1 + t * (x0 / a - .5);  // the plane at x0 (the box leans with it only when t = 0)
      Shape F = bumpy(Frame(), a, b, h); const double hh = top + e - .2; Shape B = box(at(x0, y0, .2), w, d, kind == 0 ? hh : 1.5); (void)xm;
      const double want = kind == 0 ? w * d * (std::min(1.0, top + e) - .2) : -1; caseOf("free flush", (kind == 0 ? "flat top e " : "leaning top, box through ") + num(e), movedShape(F, m, 1), movedShape(B, m, 1), want, 1e-6); }
    else { const double R = RU(.5, 1); Shape g = freeBall(Frame(), R); Shape k = ball(Frame(), R * (1 + e), RI(2) == 1); const double r = std::min(R, R * (1 + e));
      caseOf("free flush", "free ball and ball e " + num(e), movedShape(g, m, 1), movedShape(k, m, 1), 4 * PI * r * r * r / 3, 1e-6); } } }

// 11 many solids on a grid: unions of boxes that share faces, edges and corners (the volume by counting cells), and a plate less pins
// that touch each other and the rim
static void manyGrid(int n) {
  for (int i = 0; i < n; ++i) { at("many", i); if (skip()) continue; Tally& T = g_t["many"]; ++T.cases; const int k = 3 + RI(8); std::vector<Solid> L; const int N = 8; std::vector<char> cell(N * N * N, 0); const Frame m = i % 2 ? RF(1) : Frame();
    for (int j = 0; j < k; ++j) { const int x = RI(5), y = RI(5), z = RI(5); const int a = 1 + RI(3), b = 1 + RI(3), c = 1 + RI(3); L.push_back(moved(makeBox(at(x * G, y * G, z * G), a * G, b * G, c * G), m, 1)); for (int p = x; p < x + a; ++p) for (int q = y; q < y + b; ++q) for (int r = z; r < z + c; ++r) cell[(size_t)((p * N + q) * N + r)] = 1; }
    double want = 0; for (char c : cell) want += c; want *= G * G * G; const std::string id = g_at + " " + std::to_string(k) + " boxes";
    const auto t0 = std::chrono::steady_clock::now();
    try { const Many M = uniteMany(L); double v = 0; for (const Solid& S : M.s) { std::string why; if (!fastCheck(S, &why)) ok(false, id + ": check " + why); v += fastVolume(S); } if (std::fabs(v - want) > 1e-7 * want) { ok(false, id + ": union " + num(v) + " not " + num(want)); ++T.wrongs; } else ++T.solved; }
    catch (const FastError& e) { ++T.refused[e.kind + ": " + e.what()]; if (g_verbose) std::printf("  %s refused: %s\n", id.c_str(), e.what()); }
    T.ms += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count(); }
  for (int i = 0; i < n; ++i) { at("pins", i); if (skip()) continue; Tally& T = g_t["many"]; ++T.cases; const int cols = 2 + RI(5), rows = 2 + RI(4); const double sp = RU(.3, .6), rr = sp / 2 * (RI(3) == 0 ? 1 : RU(.5, .99)); const Frame m = i % 2 ? RF(1) : Frame();
    const double W = cols * sp, H = rows * sp, th = RU(.2, .6); std::vector<Solid> pins; for (int x = 0; x < cols; ++x) for (int y = 0; y < rows; ++y) pins.push_back(moved(makeCylinder(at(sp / 2 + x * sp, sp / 2 + y * sp, -.5), rr, th + 1, RI(2) == 1), m, 1));
    const double want = W * H * th - cols * rows * PI * rr * rr * th; const std::string id = g_at + " plate " + std::to_string(cols) + "x" + std::to_string(rows) + " r/half " + num(rr / (sp / 2));
    const auto t0 = std::chrono::steady_clock::now();
    try { const Many M = subtractMany(moved(makeBox(Frame(), W, H, th), m, 1), pins); double v = 0; for (const Solid& S : M.s) v += fastVolume(S); if (std::fabs(v - want) > 1e-7 * W * H * th) { ok(false, id + ": " + num(v) + " not " + num(want)); ++T.wrongs; } else ++T.solved; }
    catch (const FastError& e) { ++T.refused[e.kind + ": " + e.what()]; if (g_verbose) std::printf("  %s refused: %s\n", id.c_str(), e.what()); }
    T.ms += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count(); } }

// 12 sheets in awkward places: on a face of the box, through two opposite edges, through a corner, along a cylinder (touching it), a hair inside
static Solid sheetPlane(const Frame& f, double a, double b) { Solid S = makeBox(f, a, b, 1); S.f = {S.f[0]}; ftidy::compact(S); for (Face& F : S.f) { F.flip = !F.flip; for (Ring& r : F.rings) { std::reverse(r.h.begin(), r.h.end()); for (Half& h : r.h) h.rev = !h.rev; } } return S; }
static void sheets(int n) {
  const double es[] = {0, 1e-9, -1e-9, 1e-6, -1e-6, 1e-3};
  for (int i = 0; i < n; ++i) { at("sheet", i); if (skip()) continue; Tally& T = g_t["sheet"]; ++T.cases; const double e = es[i % 6]; const int kind = (i / 6) % 4; const Frame m = i % 2 ? RF(1) : Frame(); const double a = RU(.5, 2), b = RU(.5, 2), c = RU(.5, 2);
    Shape A; Solid sh; std::vector<double> want; std::string w;
    if (kind == 0) { A = box(Frame(), a, b, c); sh = sheetPlane(at(-1, -1, c - e * c), a + 2, b + 2); w = "on the top face"; if (e > 1e-7) want = {a * b * (c - e * c), a * b * e * c}; else want = {a * b * c}; }
    else if (kind == 1) { A = box(Frame(), a, b, c); const double L = std::hypot(a, c); Frame f; f.o = {e, -1, 0}; f.x = {a / L, 0, c / L}; f.y = {0, 1, 0}; f.z = cross(f.x, f.y); sh = sheetPlane(f, L * 1.0000001 + 1e-9, b + 2); w = "through two edges"; want = {a * b * c / 2, a * b * c / 2}; if (e != 0) want.clear(); }
    else if (kind == 2) { A = box(Frame(), a, a, a); const P3 nn = unit(P3{1, 1, 1}); Frame f = frameZ(P3{a, a, 0} * (1.0 / 1) + nn * (e * a), nn); f.o = f.at(-3 * a, -3 * a, 0); sh = sheetPlane(f, 6 * a, 6 * a); w = "through three corners"; want = {a * a * a / 6, 5 * a * a * a / 6}; if (std::fabs(e) > 1e-7) want.clear(); }
    else { const double r = RU(.3, 1), h = RU(.5, 2); A = cone(Frame(), r, r, h, RI(2) == 1); sh = sheetPlane(at(r - e * r, -2, -1), 1, 4); { Frame f; f.o = {r - e * r, -2, -1}; f.x = {0, 1, 0}; f.y = {0, 0, 1}; f.z = {1, 0, 0}; sh = sheetPlane(f, 4, h + 2); } w = "along a cylinder";
      if (e > 1e-7 && e * r < 10 * A.s.tol) want.clear();  // a sliver of 1.5 to 4 tolerances: the two cross at 1e-3 radians and may be taken to touch (then A, uncut); only the sum is asked
      else if (e > 1e-7) { const double d = e * r; const double seg = r * r * std::acos((r - d) / r) - (r - d) * std::sqrt(2 * r * d - d * d); want = {PI * r * r * h - seg * h, seg * h}; } else want = {PI * r * r * h}; }
    const std::string id = g_at + " " + w + " e " + num(e); const auto t0 = std::chrono::steady_clock::now();
    try { const auto P = fastSplit(moved(A.s, m, 1), moved(sh, m, 1)); std::vector<double> got; double all = 0; for (const SplitPart& p : P) { std::string why; if (!fastCheck(p.s, &why)) ok(false, id + ": check " + why); got.push_back(fastVolume(p.s)); all += got.back(); }
      bool bad = std::fabs(all - A.vol) > 1e-6 * A.vol; std::sort(got.begin(), got.end()); std::sort(want.begin(), want.end()); if (!want.empty()) { if (got.size() != want.size()) bad = true; else for (size_t k = 0; k < got.size(); ++k) if (std::fabs(got[k] - want[k]) > 1e-6 * A.vol) bad = true; }
      std::string g; for (double x : got) g += " " + num(x); std::string ww; for (double x : want) ww += " " + num(x); if (bad) { ok(false, id + ": parts" + g + ", not" + ww); ++T.wrongs; } else ++T.solved; ++g_n; }
    catch (const FastError& er) { ++T.refused[er.kind + ": " + er.what()]; if (g_verbose) std::printf("  %s refused: %s\n", id.c_str(), er.what()); }
    T.ms += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count(); } }

// 13 a square sheet cut by a pipe in awkward places (fb_trim.hpp): the circle touching a side from inside or outside, through a corner, round a
// corner, touching two sides, a hair off each. The referee: the area of a disc and a rectangle in common, in closed form
static double quadrant(double x, double y, double r) {  // the area of the disc of radius r round 0 with X < x and Y < y
  auto G = [r](double X) { const double c = std::max(-r, std::min(r, X)), s = std::sqrt(std::max(0.0, r * r - c * c)); return 0.5 * (c * s + r * r * std::asin(c / r)); };
  const double xc = std::max(-r, std::min(r, x)); if (y <= -r) return 0; if (y >= r) return 2 * (G(xc) - G(-r));
  const double w = std::sqrt(r * r - y * y); auto I = [&](double a, double b, bool chord) { if (b <= a) return 0.0; return chord ? y * (b - a) + G(b) - G(a) : (y >= 0 ? 2 * (G(b) - G(a)) : 0.0); };
  return I(-r, std::min(xc, -w), false) + I(-w, std::min(xc, w), true) + I(w, xc, false); }
static double discInRect(double cx, double cy, double r, double x0, double x1, double y0, double y1) { return quadrant(x1 - cx, y1 - cy, r) - quadrant(x0 - cx, y1 - cy, r) - quadrant(x1 - cx, y0 - cy, r) + quadrant(x0 - cx, y0 - cy, r); }
// the same with a ball touching the sheet (a small disc or a point), a plane along a side, a plane through two corners
static void trimOther(Tally& T, int i, int kind, double e, const Frame& m, double W, double H, double r) {
  (void)i; const double all = W * H; const Solid sq = moved(planeSheet(Frame(), W, H), m, 1); Solid cut; std::vector<double> want; bool sure = true; std::string w;
  if (kind == 5) { const double cx = RU(r, W - r), cy = RU(r, H - r), h = r * (1 + e); cut = moved(makeSphere(at(cx, cy, h), r), m, 1); w = "a ball touching it"; const double rho2 = r * r - h * h; if (rho2 > 0) { const double d = PI * rho2; want = {d, all - d}; } else want = {all}; const double tol = 1e-7 * std::max(W, H); if (std::fabs(h - r) < 1e3 * tol) sure = false; }
  else if (kind == 6) { const double x = e * W; Frame f; f.o = {x, -1, -1}; f.x = {0, 1, 0}; f.y = {0, 0, 1}; f.z = {1, 0, 0}; cut = moved(planeSheet(f, H + 2, 2), m, 1); w = "a plane along a side"; if (x > 0) want = {x * H, all - x * H}; else want = {all}; if (std::fabs(x) < 1e-5 * W) sure = false; }
  else { const double L = std::hypot(W, H); Frame f; f.x = {W / L, H / L, 0}; f.y = {0, 0, 1}; f.z = cross(f.x, f.y); f.o = P3{0, 0, -1} - f.x * 1.0 + f.z * (e * L); cut = moved(planeSheet(f, L + 2, 2), m, 1); w = "a plane through two corners"; const P3 n = f.z; auto side = [&](double x, double y) { return x * n.x + y * n.y - e * L; }; std::vector<std::array<double, 2>> q = {{0, 0}, {W, 0}, {W, H}, {0, H}}, c;  // the rectangle clipped to the side below the plane
    for (size_t k = 0; k < q.size(); ++k) { const auto &a = q[k], &b = q[(k + 1) % q.size()]; const double sa = side(a[0], a[1]), sb = side(b[0], b[1]); if (sa <= 0) c.push_back(a); if ((sa < 0) != (sb < 0) && sa != 0 && sb != 0) { const double t = sa / (sa - sb); c.push_back({a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])}); } }
    double A = 0; for (size_t k = 0; k < c.size(); ++k) { const auto &a = c[k], &b = c[(k + 1) % c.size()]; A += 0.5 * (a[0] * b[1] - a[1] * b[0]); } A = std::fabs(A); want = {A, all - A}; if (std::fabs(e) * L < 1e-5 * L) sure = false; }
  const std::string id = g_at + " " + w + " e " + num(e); const auto t0 = std::chrono::steady_clock::now();
  try { const auto P = splitSheet(sq, {cut}); std::vector<double> got; double sum = 0; for (const Solid& p : P) { CheckOptions co; co.sheet = true; std::string why; if (!fastCheck(p, &why, co)) ok(false, id + ": check " + why); got.push_back(fastArea(p)); sum += got.back(); }
    bool bad = std::fabs(sum - all) > 1e-7 * all; std::sort(got.begin(), got.end()); std::sort(want.begin(), want.end()); if (sure && got.size() != want.size()) bad = true; else if (got.size() == want.size()) for (size_t k = 0; k < got.size(); ++k) if (std::fabs(got[k] - want[k]) > 1e-7 * all) bad = true;
    std::string g; for (double x : got) g += " " + num(x); std::string ww; for (double x : want) ww += " " + num(x); if (bad) { ok(false, id + ": parts" + g + ", not" + ww); ++T.wrongs; } else ++T.solved; ++g_n; }
  catch (const FastError& er) { if (want.size() < 2 && er.kind == "miss") { ++T.solved; ++g_n; } else { ++T.refused[er.kind + ": " + er.what()]; if (g_verbose) std::printf("  %s refused: %s\n", id.c_str(), er.what()); } }
  T.ms += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count(); }
static void trims(int n) {
  const double es[] = {0, 1e-9, -1e-9, 1e-6, -1e-6, 1e-3};
  for (int i = 0; i < n; ++i) { at("trim", i); if (skip()) continue; Tally& T = g_t["trim"]; ++T.cases; const double e = es[i % 6]; const int kind = (i / 6) % 8; const Frame m = i % 2 ? RF(1) : Frame(); const double W = RU(1, 3), H = RU(1, 3), r = RU(.2, .45) * std::min(W, H);
    if (kind >= 5) { trimOther(T, i, kind, e, m, W, H, r); continue; }
    double cx = 0, cy = 0; std::string w;
    if (kind == 0) { cx = RU(r, W - r); cy = r + e * r; w = "touching a side from inside"; } else if (kind == 1) { cx = RU(r, W - r); cy = -r - e * r; w = "touching a side from outside"; } else if (kind == 2) { const double a = RU(0.3, 1.2); cx = r * std::cos(a) * (1 + e); cy = r * std::sin(a) * (1 + e); w = "through a corner"; } else if (kind == 3) { cx = e * r; cy = e * r; w = "round a corner"; } else { cx = r + e * r; cy = r + e * r; w = "touching two sides"; }
    const Solid sq = moved(planeSheet(Frame(), W, H), m, 1); Solid pipe = makeCylinder(at(cx, cy, -1), r, 2, RI(2) == 1); { std::vector<Face> k; for (const Face& f : pipe.f) if (f.s.kind == Surf::Cylinder) k.push_back(f); pipe.f = k; ftidy::compact(pipe); } pipe = moved(pipe, m, 1);
    // the corner at 0 cut off from the rest when the circle crosses both sides near it (or touches both): a piece of its own
    double corner = 0; if (cx <= r && cy <= r && cx * cx + cy * cy > r * r) { const double a = cx - std::sqrt(r * r - cy * cy), b = cy - std::sqrt(r * r - cx * cx); if (a >= 0 && b >= 0) corner = a * b - discInRect(cx, cy, r, 0, a, 0, b); }
    const double in = discInRect(cx, cy, r, 0, W, 0, H), all = W * H; std::vector<double> want; if (in > 1e-7 * all && all - in > 1e-7 * all) want = {in, all - in}; else want = {all}; if (corner > 1e-7 * all && want.size() == 2) want = {in, corner, all - in - corner};
    // a sliver of 1e-12 to 1e-5 may be cut or not; the circle a hair off both sides may be taken to touch them (then the corner is a piece)
    const bool sure = (in > 1e-5 * all || in < 1e-12 * all) && (corner > 1e-5 * all || corner == 0) && !(kind == 4 && e > 0 && e * r < 1e-6 * std::max(W, H));
    const std::string id = g_at + " " + w + " e " + num(e); const auto t0 = std::chrono::steady_clock::now();
    try { const auto P = splitSheet(sq, {pipe}); std::vector<double> got; double sum = 0; for (const Solid& p : P) { CheckOptions co; co.sheet = true; std::string why; if (!fastCheck(p, &why, co)) ok(false, id + ": check " + why); got.push_back(fastArea(p)); sum += got.back(); }
      bool bad = std::fabs(sum - all) > 1e-7 * all; std::sort(got.begin(), got.end()); std::sort(want.begin(), want.end()); if (sure && got.size() != want.size()) bad = true; else if (got.size() == want.size()) for (size_t k = 0; k < got.size(); ++k) if (std::fabs(got[k] - want[k]) > 1e-7 * all) bad = true;
      std::string g; for (double x : got) g += " " + num(x); std::string ww; for (double x : want) ww += " " + num(x); if (bad) { ok(false, id + ": parts" + g + ", not" + ww); ++T.wrongs; } else ++T.solved; ++g_n; }
    catch (const FastError& er) { const bool none = want.size() < 2 && er.kind == "miss"; if (none) { ++T.solved; ++g_n; } else { ++T.refused[er.kind + ": " + er.what()]; if (g_verbose) std::printf("  %s refused: %s\n", id.c_str(), er.what()); } }
    T.ms += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count(); } }

// 14 many round solids (fb_many.hpp): balls, cylinders and rings on a coarse grid (so that they touch, are flush and pass through each other's
// centres), united, and taken off a plate. The referees: points asked of the formulas (inside one of them; inside the plate and in none of the
// tools), and the same volume in the other order
static Shape roundOne(const Frame& m) { const int k = RI(3); const double x = grid(-.5, .5), y = grid(-.5, .5), z = grid(-.5, .5), r = G * (1 + RI(3)); const bool seam = RI(2) == 1;
  if (k == 0) return movedShape(ball(at(x, y, z), r, seam), m, 1); if (k == 1) { const int ax = RI(3); Frame f = at(x, y, z); if (ax == 1) { f.x = {0, 1, 0}; f.y = {0, 0, 1}; f.z = {1, 0, 0}; } else if (ax == 2) { f.x = {0, 0, 1}; f.y = {1, 0, 0}; f.z = {0, 1, 0}; } return movedShape(cone(f, r, r, G * (2 + RI(4)), seam), m, 1); }
  return movedShape(ring(at(x, y, z), r + G, G * 0.5 * (1 + RI(2)), seam), m, 1); }
static void manyRound(int n) {
  for (int i = 0; i < n; ++i) { at("manyround", i); if (skip()) continue; Tally& T = g_t["many round"]; ++T.cases; const Frame m = i % 2 ? RF(1) : Frame(); const int k = 2 + RI(4); std::vector<Shape> L; for (int j = 0; j < k; ++j) L.push_back(roundOne(m)); const bool cut = i % 3 == 2;
    Shape plate; if (cut) plate = movedShape(box(at(-1, -1, -G), 2, 2, 2 * G), m, 1); std::vector<Solid> S; for (const Shape& x : L) S.push_back(x.s); std::string nm; for (const Shape& x : L) nm += " " + x.name;
    const std::string id = g_at + (cut ? " plate minus" : " union of") + nm; const auto t0 = std::chrono::steady_clock::now();
    if (std::getenv("FBS_PAIRS")) { std::vector<Shape> all = L; if (cut) all.insert(all.begin(), plate); for (size_t a = 0; a < all.size(); ++a) { const P3 o = all[a].s.f[0].s.f.o; for (const Face& F : all[a].s.f) { const Surf& q = F.s; std::printf("  %zu %s kind %d o (%.4g %.4g %.4g) z (%.3g %.3g %.3g) r %.4g r2 %.4g\n", a, all[a].name.c_str(), (int)q.kind, q.f.o.x, q.f.o.y, q.f.o.z, q.f.z.x, q.f.z.y, q.f.z.z, q.r, q.r2); } (void)o; } for (size_t a = 0; a < all.size(); ++a) for (size_t b = a + 1; b < all.size(); ++b) for (int op = 0; op < 3; ++op) try { fastBoolean(all[a].s, all[b].s, (Op)op); } catch (const FastError& e) { std::printf("  pair %zu %zu op %d: %s: %s\n", a, b, op, e.kind.c_str(), e.what()); } }
    try { const Many M = cut ? subtractMany(plate.s, S) : uniteMany(S); double v = 0; for (const Solid& R : M.s) { std::string why; if (!fastCheck(R, &why)) ok(false, id + ": check " + why); v += fastVolume(R); }
      int bad = 0; std::string where; std::vector<std::unique_ptr<FastInside>> in; for (const Solid& R : M.s) in.emplace_back(new FastInside(R)); const Box bb = boxOf(cut ? plate.s : S[0]);
      for (int t = 0; t < 300; ++t) { P3 p = RP(-1.6, 1.6); p = m.at(p.x, p.y, p.z); bool want = false, nearOne = false; for (const Shape& x : L) { const double f = x.f(p); if (std::fabs(f) < 1e-6) nearOne = true; if (f < 0) want = true; } if (cut) { const double f = plate.f(p); if (std::fabs(f) < 1e-6) nearOne = true; want = f < 0 && !want; } if (nearOne) continue;
        bool got = false; try { for (auto& q : in) if ((*q)(p)) got = true; } catch (const FastError&) { continue; } if (got != want) { ++bad; where = "(" + num(p.x) + " " + num(p.y) + " " + num(p.z) + ")"; } }
      (void)bb; bool wrong = bad > 0; if (wrong) ok(false, id + ": " + std::to_string(bad) + " points on the wrong side, as " + where);
      { std::vector<Solid> back(S.rbegin(), S.rend()); try { const Many N = cut ? subtractMany(plate.s, back) : uniteMany(back); double w = 0; for (const Solid& R : N.s) w += fastVolume(R); if (std::fabs(v - w) > 1e-7 * std::max(v, 1.0)) { ok(false, id + ": the other order " + num(w) + " not " + num(v)); wrong = true; } else ++g_n; } catch (const FastError&) {} }
      if (wrong) ++T.wrongs; else ++T.solved; ++g_n; }
    catch (const FastError& e) { ++T.refused[e.kind + ": " + e.what()]; if (g_verbose) std::printf("  %s refused: %s\n", id.c_str(), e.what()); }
    const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count(); T.ms += ms; if (ms > T.slowest) { T.slowest = ms; T.slow = id; } } }

// 15 a cone with its apex near a cut (the apex must stay an apex: a lone vertex on a cone far from the apex is read past, 2026-12-25): the top of a box a
// hair below, at, a hair above the apex; a side of a box through the axis. The common part by formula
static void apexCuts(int n) {
  const double es[] = {0, 1e-9, -1e-9, 1e-6, -1e-6, 1e-3};
  for (int i = 0; i < n; ++i) { at("apex", i); if (skip()) continue; const double e = es[i % 6]; const int kind = (i / 6) % 2; const double r = RU(.3, 1), h = RU(.5, 2); const bool seam = RI(2) == 1; const Frame m = i % 2 ? RF(1) : Frame(); const Shape C = cone(Frame(), r, 0, h, seam);
    if (kind == 0) { const double c = h * (1 - e), L = 3 * (r + h); const double t = std::max(0.0, h - c), want = PI * r * r * h / 3 - PI * (r * t / h) * (r * t / h) * t / 3; caseOf("apex", "a box top by the apex " + num(e), movedShape(C, m, 1), movedShape(box(at(-L, -L, -L), 2 * L, 2 * L, c + L), m, 1), want, 1e-6); }
    else { const double d = e * r, L = 3 * (r + h); if (std::fabs(e) > 1e-7) continue; caseOf("apex", "a box side through the axis " + num(e), movedShape(C, m, 1), movedShape(box(at(-L, -L, -L), L + d, 2 * L, 2 * L), m, 1), PI * r * r * h / 6, 1e-6); } } }

// 16 boxes bent by a map (fb_deform: a twist of two turns, a swirl), and a bar swept with 20 turns (fb_sweep), and a box through them at nine places. The edges once as given,
// once with the gap of each edge from its faces measured here: 33 places on the edge, the nearest point on the face sought from the last one and
// afresh, the nearer kept (either is a point of the face, so the gap is at most that). As the map gave them every Boolean was refused (the edges were said to be
// 1e5 times farther from their faces than they are), and the sweep was refused (its sections jumped between branches): both mended (lanes surfs and ssi,
// main 313d7e2), and now every one must be solved: a refusal here fails. The sweep (its own volume 3 within the 1e-5 of its fit; slow) at three places only,
// its edges as given; more with FBS_N
// The referee: the common part with the box by sums of areas, not by the engine. The twist and the sweep: in each layer z the rectangle turned by its angle there, cut by
// the box's rectangle (Sutherland-Hodgman), its area; Simpson over z. The swirl keeps every circle about the axis: at radius r, the angles inside the
// box's rectangle and, turned back by the swirl's angle there, inside the rectangle of the box that was swirled; their measure from the places where
// the circle crosses a side, tried in the middle of each piece; Simpson over r. No points by FastInside here: on the twisted box it is wrong at 21
// of 31,352 points without any Boolean (lane check)
static Solid edgesMeasured(Solid S) {
  for (Edge& e : S.e) e.tol = 0;
  for (size_t f = 0; f < S.f.size(); ++f) for (const Ring& r : S.f[f].rings) for (const Half& h : r.h) { Edge& e = S.e[(size_t)h.e]; double far = 0; UV q; bool have = false;
      for (int k = 0; k <= 32; ++k) { const P3 p = e.c.eval(e.t0 + (e.t1 - e.t0) * k / 32); const UV a = S.f[f].s.nearest(p, have ? &q : nullptr), b = S.f[f].s.nearest(p); const double da = dist(S.f[f].s.eval(a.u, a.v), p), db = dist(S.f[f].s.eval(b.u, b.v), p); q = da <= db ? a : b; have = true; far = std::max(far, std::min(da, db)); }
      if (far > S.tol) e.tol = std::max(e.tol, 1.1 * far); }
  return S; }

static double clippedArea(std::vector<std::pair<double, double>> P, double x0, double x1, double y0, double y1) {
  auto cut = [&](int w, double c, bool lo) { std::vector<std::pair<double, double>> Q; const size_t n = P.size(); auto val = [&](const std::pair<double, double>& p) { return (w ? p.second : p.first) - c; }; auto in = [&](const std::pair<double, double>& p) { return lo ? val(p) >= 0 : val(p) <= 0; };
    for (size_t i = 0; i < n; ++i) { const auto &a = P[i], &b = P[(i + 1) % n]; const bool ia = in(a), ib = in(b); if (ia) Q.push_back(a); if (ia != ib) { const double t = val(a) / (val(a) - val(b)); Q.push_back({a.first + t * (b.first - a.first), a.second + t * (b.second - a.second)}); } } P = Q; };
  cut(0, x0, true); cut(0, x1, false); cut(1, y0, true); cut(1, y1, false); double A = 0; for (size_t i = 0; i < P.size(); ++i) { const auto &a = P[i], &b = P[(i + 1) % P.size()]; A += a.first * b.second - b.first * a.second; } return 0.5 * std::fabs(A); }
static double twistCommon(const P3& lo, const P3& hi, double bx = 1, double by = 0.5, double H = 1, double turns = 2, int n = 6000) {
  const double z0 = std::max(0.0, lo.z), z1 = std::min(H, hi.z); if (!(z1 > z0)) return 0; double s = 0;
  for (int i = 0; i <= n; ++i) { const double z = z0 + (z1 - z0) * i / n, a = turns * TWO_PI * z / H, c = std::cos(a), sn = std::sin(a); std::vector<std::pair<double, double>> P; for (const auto& q : {std::make_pair(-bx, -by), std::make_pair(bx, -by), std::make_pair(bx, by), std::make_pair(-bx, by)}) P.push_back({q.first * c - q.second * sn, q.first * sn + q.second * c});
    s += (i == 0 || i == n ? 1 : i % 2 ? 4 : 2) * clippedArea(P, lo.x, hi.x, lo.y, hi.y); }
  return s * (z1 - z0) / (3 * n); }
static double swirlCommon(const P3& lo, const P3& hi) {
  const double h = std::max(0.0, std::min(0.5, hi.z) - std::max(0.0, lo.z)); if (!(h > 0)) return 0;
  auto inRect = [](double x, double y, double x0, double x1, double y0, double y1) { return x >= x0 && x <= x1 && y >= y0 && y <= y1; };
  auto crossings = [](double r, double x0, double x1, double y0, double y1, double turn, std::vector<double>& t) { for (double c : {x0, x1}) if (std::fabs(c) < r) { const double a = std::acos(c / r); t.push_back(a + turn); t.push_back(-a + turn); } for (double c : {y0, y1}) if (std::fabs(c) < r) { const double a = std::asin(c / r); t.push_back(a + turn); t.push_back(PI - a + turn); } };
  auto measure = [&](double r) { const double x = std::min(1.0, std::max(0.0, (2 - r) / 2)), phi = 4 * PI * x * x * x * (10 + x * (6 * x - 15)); std::vector<double> t{0}; crossings(r, lo.x, hi.x, lo.y, hi.y, 0, t); crossings(r, -1, 1, -1, 1, phi, t);
    for (double& a : t) a = a - TWO_PI * std::floor(a / TWO_PI); std::sort(t.begin(), t.end()); t.push_back(t[0] + TWO_PI); double m = 0;
    for (size_t i = 0; i + 1 < t.size(); ++i) { const double a = 0.5 * (t[i] + t[i + 1]), px = r * std::cos(a), py = r * std::sin(a), bx = r * std::cos(a - phi), by = r * std::sin(a - phi); if (inRect(px, py, lo.x, hi.x, lo.y, hi.y) && inRect(bx, by, -1, 1, -1, 1)) m += t[i + 1] - t[i]; } return m; };
  const int n = 20000; const double R = std::sqrt(2.0); double s = 0; for (int i = 0; i <= n; ++i) { const double r = R * i / n; s += (i == 0 || i == n ? 1 : i % 2 ? 4 : 2) * r * measure(r); } return s * R / (3 * n) * h; }
static void madeBoxes(int n) {
  static Solid bent[3]; static bool have = false; Tally& T = g_t["made"];
  if (!have) { have = true; bent[0] = deformed(makeBox(frameZ({-1, -0.5, 0}, {0, 0, 1}), 2, 1, 1), twistMap({0, 0, 0}, {0, 0, 1}, 2 * TWO_PI, true)); bent[1] = deformed(makeBox(frameZ({-1, -1, 0}, {0, 0, 1}), 2, 2, 0.5), swirlMap({0, 0, 0}, {0, 0, 1}, 2, 0, 4 * PI));
    SweepOptions so; so.twist = 20 * TWO_PI; bent[2] = fastSweep1(linePath({{0, 0, 0}, {0, 0, 5}}), linePath({{-1, -0.15, 0}, {1, -0.15, 0}, {1, 0.15, 0}, {-1, 0.15, 0}}, true), so); }
  for (int i = 0; i < n; ++i) { at("made", i); if (skip()) continue; int kind = i % 2, place = (i / 2) % 9; bool raw = (i / 18) % 2 == 1;
    if (i >= 36 && i < 39) { kind = 2; place = 4 * (i - 36); raw = true; } else if (i >= 39) { kind = i % 3; place = RI(9); raw = RI(2) == 1; }
    Shape A; A.s = raw ? bent[kind] : edgesMeasured(bent[kind]); A.vol = kind == 2 ? -1 : 2; A.name = kind == 2 ? "bar swept with 20 turns" : kind ? "swirled box" : "twisted box";
    A.f = [](const P3&) { return 1.0; };
    const Box B = fvol::edgeBox(A.s); const P3 c = (B.lo + B.hi) * 0.5, d = B.hi - B.lo; const double k = 1 + 0.003 * (place - 4) + (i >= 39 ? RU(-0.05, 0.05) : 0); const P3 lo = c + P3{-0.13 * d.x * k, 0.011 * d.y * k, -0.07 * d.z * k}, hi = B.hi + d * 0.1;
    const double want = kind == 2 ? twistCommon(lo, hi, 1, 0.15, 5, 20, 40000) : kind ? swirlCommon(lo, hi) : twistCommon(lo, hi);
    const std::string nm = A.name + (raw ? " (edges as given)" : "") + " place " + std::to_string(place); const int c0 = T.cases, s0 = T.solved;
    caseOf("made", nm, A, box(at(lo.x, lo.y, lo.z), hi.x - lo.x, hi.y - lo.y, hi.z - lo.z), want, 1e-5, false); ok(T.solved - s0 == T.cases - c0, g_at + " " + nm + ": refused"); } }

// 17 a ball in a cylinder of (nearly) its radius: the circle in the middle of the side touches the ball, or a band of the ball sticks out (B2, 2026-12-25:
// the point a ray was asked from lay on the ball; half of them with the middle of the cylinder at the ball's equator). The common part by formula: the ball less what lies farther than a from the axis, 4/3 pi (R^2 - a^2)^(3/2)
static void ballInTube(int n) {
  const double es[] = {0, 0, 1e-9, -1e-9, 1e-6, -1e-6, 1e-3, -1e-3, 0.05, -0.05};
  for (int i = 0; i < n; ++i) { at("tube", i); if (skip()) continue; const double R = RU(.5, 3), e = es[i % 10], a = R * (1 + e), L = R * RU(1.05, 2), z0 = (i / 10) % 2 ? -L : -R * RU(1.05, 2), h = (i / 10) % 2 ? 2 * L : R * RU(2.1, 4) - z0 - R; const bool s1 = RI(2) == 1, s2 = RI(2) == 1; const Frame m = i % 2 ? RF(1) : Frame();
    const double want = 4 * PI * R * R * R / 3 - (a < R ? 4 * PI * std::pow(R * R - a * a, 1.5) / 3 : 0);
    caseOf("tube", "a ball in a cylinder, radius " + num(e) + " more", movedShape(ball(Frame(), R, s1), m, 1), movedShape(cone(at(0, 0, z0), a, a, h, s2), m, 1), want); } }

// ---- found by the families above, kept small (each failed before it was mended, 2026-12-25)
static void found() {
  // two equal rings on one axis a hair apart, turned: the two sides of one circle were told to be one region at the first tolerance
  // ("a region without an inside"; the second try, 4.3 times as coarse, then took the two for one). The common part by Pappus: 2 pi R times a lens
  { const double R = 0.81673313854262231, q = 0.17050912084773515; const Frame m = frameZ({-0.67407115316018462, -0.33269539196044207, -0.37698490172624588}, {0.72106130048632622, -0.4990265928208828, 0.057990603614598513}, {0.064776903484016657, -0.30845788074657321, -0.76133906096220016});
    for (double d : {1e-6, 1e-5, 1e-4}) { Frame f; f.o = {0, 0, d}; const Solid A = moved(makeTorus(Frame(), R, q, false), m), B = moved(makeTorus(f, R, q, false), m); const double lens = 2 * q * q * std::acos(d / (2 * q)) - d / 2 * std::sqrt(4 * q * q - d * d), want = TWO_PI * R * lens, all = 2 * PI * PI * R * q * q;
      Options o; o.retry = false; for (int k = 0; k < 3; ++k) try { const Solid X = fastBoolean(A, B, (Op)k, o); const double v = X.f.empty() ? 0 : fastVolume(X), w = k == 0 ? 2 * all - want : k == 1 ? want : all - want; ok(std::fabs(v - w) <= 1e-7 * all, "found: rings a hair apart, turned, d " + num(d) + " op " + std::to_string(k) + ": " + num(v) + " not " + num(w)); }
      catch (const FastError& e) { ok(false, "found: rings a hair apart, turned, d " + num(d) + " op " + std::to_string(k) + " refused at the first tolerance: " + e.what()); } } }
  // a ring cut off at its outer equator by a hair (less than the tolerance): a part with the sheet in it and its main shell taken for a void, given
  // as one part without a check (the volume of the main shell is measured wrong, fb_volume.hpp: see the log). Now refused or right, never wrong
  { const double R = 1, q = .3, L = 3 * (R + q); for (double e : {1e-10, 1e-9, 1e-8}) { const double c = R + q - e * q; Solid b = makeBox(at(c, -L, -L), 1, 2 * L, 2 * L); b.f = {b.f[(size_t)[&] { for (size_t k = 0; k < b.f.size(); ++k) if (std::fabs(b.f[k].s.f.z.x + 1) < 1e-12) return (int)k; return 0; }()]}; ftidy::compact(b);
      const Solid T = makeTorus(Frame(), R, q, false); try { const auto P = fastSplit(T, b); double v = 0; for (const SplitPart& p : P) v += fastVolume(p.s); ok(std::fabs(v - fastVolume(T)) <= 1e-6 * fastVolume(T), "found: a ring cut at its outer equator by a hair, e " + num(e) + ": the parts " + num(v)); } catch (const FastError&) { ++g_n; } } }
  // a rounded frustum whose seam the rounding left reaching past the face (an edge there and back on the cone, taken for its apex, on the rim): "the apex
  // is in no region" for nearly every Boolean with a box (18 of 18 here; lane chain, B1). Now as with the same frustum made without a seam
  { auto rounded = [](bool seam) { const Solid C = makeCone(Frame(), 0.433, 0.2165, 1.299, seam); std::vector<FilletPick> p; for (size_t e = 0; e < C.e.size(); ++e) if (C.e[e].c.kind != Curve::Line) p.push_back({(int)e, 0.0184}); return fastFillet(C, p); };
    try { const Solid A = rounded(true), B = rounded(false); const double vb = fastVolume(B); for (int k = 0; k < 6; ++k) { Frame f; f.o = P3{0.1 * k - 0.3, 0.05 * k - 0.2, 0.07 * k + 0.35}; const Solid T = makeBox(f, 0.5, 0.5, 0.5);
        for (int op = 0; op < 3; ++op) { double w = -1; try { const Solid R = fastBoolean(B, T, (Op)op); w = R.f.empty() ? 0 : fastVolume(R); } catch (const FastError&) { continue; }
          const std::string nm = "found: a rounded frustum with its seam, box " + std::to_string(k) + " op " + std::to_string(op); try { const Solid R = fastBoolean(A, T, (Op)op); const double v = R.f.empty() ? 0 : fastVolume(R); ok(std::fabs(v - w) <= 1e-7 * vb, nm + ": " + num(v) + " not " + num(w)); } catch (const FastError& er) { ok(false, nm + " refused: " + er.what()); } } } }
    catch (const FastError& er) { ok(false, std::string("found: a rounded frustum: the rounding was refused: ") + er.what()); } }
  // a ball of radius 5 in a cylinder of radius 5 (B2, lane ssi): the point a ray was asked from, in the middle of the side, lay on the ball and was said to be
  // inside; the lids outside: "one part is told to be both inside and outside" for all three. The union is the cylinder, the common part the ball
  { const Solid A = makeSphere(Frame(), 5), B = makeCylinder(frameZ({0, 0, -9}, {0, 0, 1}), 5, 18); const double vb = 4 * PI * 125 / 3, vc = PI * 25 * 18;
    for (int sw = 0; sw < 2; ++sw) for (Op o : {Op::Union, Op::Intersection}) { const std::string nm = std::string("found: a ball in a cylinder of its radius") + (sw ? ", the other way" : "") + (o == Op::Union ? ", union" : ", common part");
        try { const Solid R = sw ? fastBoolean(B, A, o) : fastBoolean(A, B, o); const double v = fastVolume(R), w = o == Op::Union ? vc : vb; ok(std::fabs(v - w) <= 1e-7 * vc, nm + ": " + num(v) + " not " + num(w)); } catch (const FastError& er) { ok(false, nm + " refused: " + er.what()); } }
    try { const Solid R = fastBoolean(A, B, Op::Difference); ok(R.f.empty(), "found: a ball less a cylinder of its radius: not empty"); } catch (const FastError& er) { ok(false, std::string("found: a ball less a cylinder of its radius refused: ") + er.what()); } }
  // FastInside on a box twisted two turns (no Boolean): one ray was believed, and where it ran into a face and out again close by one root was missed, the count
  // odd outside: 21 of 31,352 points wrong, as far as 0.47 from the box. Here two of them and 6,912 more; the points by the twist turned back. Where six rays did not say two more one way, it was refused: 6,744 answered then, 6,758 with twelve rays more (M7; the rest lay in the band of the edges, 0.08 wide as fb_deform gave them before 313d7e2)
  { const Solid T = deformed(makeBox(frameZ({-1, -0.5, 0}, {0, 0, 1}), 2, 1, 1), twistMap({0, 0, 0}, {0, 0, 1}, 2 * TWO_PI, true)); FastInside in(T); int bad = 0, asked = 0; std::string where;
    auto check = [&](const P3& p) { const double a = -2 * TWO_PI * p.z, x = p.x * std::cos(a) - p.y * std::sin(a), y = p.x * std::sin(a) + p.y * std::cos(a), f = std::max({-1 - x, x - 1, -0.5 - y, y - 0.5, -p.z, p.z - 1}); if (std::fabs(f) < 0.01) return; bool g; try { g = in(p); } catch (const FastError&) { return; } ++asked; if (g != (f < 0)) { ++bad; where = num(p.x) + " " + num(p.y) + " " + num(p.z); } };
    check({-0.970213653, -0.5407950186, 0.2195228834}); check({-1.1178, 0.1566, 0.5715}); for (int i = 0; i < 24; ++i) for (int j = 0; j < 24; ++j) for (int k = 0; k < 12; ++k) check({-1.2 + 2.4 * (i + 0.37) / 24, -1.2 + 2.4 * (j + 0.61) / 24, (k + 0.43) / 12});
    std::printf("  (inside a twisted box: %d points answered)\n", asked); ok(bad == 0 && asked > 6750, "found: inside a twisted box: " + std::to_string(bad) + " of " + std::to_string(asked) + " points wrong, e.g. " + where); }
  // a cone 1e-6 high (about 3 tolerances) cut by a plane through its middle, tilted (B4, lane surfs): two parts whose volumes, each by itself, were 0.876 of the
  // cone; the sum taken from one point hid it (the gaps of the two parts cancel). Now refused there; from 1e-2 to 1e-5 high it is cut, and the parts add up
  for (double h : {1e-2, 1e-3, 1e-4, 1e-5, 1e-6}) for (int t = 0; t < 4; ++t) {
    const Solid C = extrudeCurvesTo({circlePath(frameZ({0, 0, 0}, {0, 0, 1}), 1)}, {0, 0, h}).at(0); const Box B = fvol::edgeBox(C); const P3 d = B.hi - B.lo, c = (B.lo + B.hi) * 0.5; const double z = B.size(), V = fastVolume(C);
    Frame f = frameZ(c + P3{(0.03 + 0.005 * t) * d.x, -0.02 * d.y, 0.01 * d.z}, unit(P3{0.2, t % 2 ? 0.35 : 0.3, 1})); f.o = f.o - f.x * (1.5 * z) - f.y * (1.5 * z);
    const std::string nm = "found: a cone " + num(h) + " high cut, plane " + std::to_string(t);
    try { const auto P = fastSplit(C, planeSheet(f, 3 * z, 3 * z)); double v = 0; for (const SplitPart& q : P) v += fastVolume(q.s); ok(P.size() == 2 && std::fabs(v - V) <= 1e-6 * V, nm + ": " + std::to_string(P.size()) + " parts, " + num(v / V) + " of it"); }
    catch (const FastError& er) { ok(h < 3e-6, nm + " refused: " + er.what()); } }
  // a box with a long flat hollow in it (a chord 2 wide, the arc over it h high) cut across: in the sheet the hollow is a loop whose arc is one straight piece as well
  // at h = 0.001, a loop with no width where the chord runs along the scan (00000068, 100, 186, 346, 2026-12-26: "two regions of a cut face lie over one another")
  for (double h : {1e-2, 1e-3}) for (int t = 0; t < 6; ++t) {
    const double R = (1 + h * h) / (2 * h), V = 6 * 6 * 4 - 2 * (R * R * std::asin(1 / R) - (R - h)), a = t < 3 ? 0 : 0.1 * (t - 2), c = 0.3 + 0.05 * t; const std::string nm = "found: a flat hollow " + num(h) + " high cut, plane " + std::to_string(t);
    try { const Solid bar = fastBoolean(makeCylinder(frameZ({0, -1, h - R}, {0, 1, 0}), R, 2), makeBox(frameZ({-1.5, -1.5, 0}, {0, 0, 1}), 3, 3, 1), Op::Intersection), A = fastBoolean(makeBox(frameZ({-3, -3, -2}, {0, 0, 1}), 6, 6, 4), bar, Op::Difference);
      Frame f = frameZ({0, c, 0}, {std::sin(a), std::cos(a), 0}, t % 2 ? P3{0, 0, 1} : P3{std::cos(a), -std::sin(a), 0}); f.o = f.o - f.x * 6 - f.y * 6; const auto P = fastSplit(A, planeSheet(f, 12, 12)); double v[2] = {0, 0}; for (const SplitPart& q : P) v[q.side > 0] += fastVolume(q.s);
      ok(P.size() == 2 && std::fabs(v[0] + v[1] - V) <= 1e-9 * V, nm + ": " + std::to_string(P.size()) + " parts, " + num(v[0] + v[1]) + ", by the formula " + num(V));
      // the part behind the plane: the hollow is cut at y = c - x tan a, and its section is even about x = 0
      const double back = 6 * 4 * (3 + c) - (R * R * std::asin(1 / R) - (R - h)) * (1 + c); ok(P.size() == 2 && std::fabs(v[0] - back) <= 1e-9 * V, nm + ": behind it " + num(v[0]) + ", by the formula " + num(back)); }
    catch (const FastError& er) { ok(false, nm + " refused: " + er.what()); } }
  // two bores that meet in a block, cut by a plane that passes the rim between them at a hair (00000492): the rim is loose (the small bore eps wider than its edges), so
  // whether the plane reaches it is not told by the file, and the parts must be those of the block without the gap. With the rim sharp and just on the plane, two parts do touch
  { Frame x; x.x = {0, 1, 0}; x.y = {0, 0, 1}; x.z = {1, 0, 0}; const double c = std::sqrt(0.5);
    const Solid sharp = fastBoolean(fastBoolean(makeBox(Frame{{-2, -2, -2}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}}, 4, 4, 4), makeCylinder(frameZ({0, 0, -3}, {0, 0, 1}), 1, 6), Op::Difference), makeCylinder(x, 0.6, 6), Op::Difference);
    auto cut = [&](const Solid& A, double d) { Frame f; f.z = {c, 0, c}; f.x = {0, 1, 0}; f.y = cross(f.z, f.x); f.o = f.z * (1.6 * c + d) - f.x * 9 - f.y * 9; std::array<double, 2> v{0, 0}; for (const SplitPart& q : fastSplit(A, planeSheet(f, 18, 18))) v[q.side > 0] += fastVolume(q.s); return v; };
    for (double eps : {1e-5, 3e-5}) { Solid A = sharp; for (Face& f : A.f) if (f.s.kind == Surf::Cylinder && f.s.r < 0.7) { f.s.r += eps; for (const Ring& r : f.rings) for (const Half& h : r.h) { Edge& e = A.e[(size_t)h.e]; e.tol = std::max(e.tol, eps); for (int w : {e.v0, e.v1}) A.v[(size_t)w].tol = std::max(A.v[(size_t)w].tol, eps); } }
      const double d = -0.6 * eps; const std::string nm = "found: two bores " + num(eps) + " apart from their rim, cut beside it"; try { const auto v = cut(A, d), w = cut(sharp, d); ok(std::fabs(v[0] - w[0]) <= 10 * eps && std::fabs(v[1] - w[1]) <= 10 * eps, nm + ": " + num(v[0] - w[0]) + " " + num(v[1] - w[1])); } catch (const FastError& e) { ok(false, nm + ": " + e.what()); } }
    std::string why; try { cut(sharp, 0); } catch (const FastError& e) { why = e.what(); } ok(why.find("touch at a point") != std::string::npos, "found: two bores with a sharp rim on the plane: " + why); }
  // a box whose upper edges lie eps to one side of its walls, as in a loose file: the gaps on the two sides cancel in the whole box and do not in the halves (00000199,
  // 222, 290, 475, 492, 2026-12-26: "a part is not closed"). The halves are right to within the gap, and a gap that A does not have is still told: the cone above
  for (double eps : {1e-3, 1e-4, 1e-5}) for (int t = 0; t < 4; ++t) {
    Solid A = makeBox(frameZ({-1, -1, -1}, {0, 0, 1}), 2, 2, 2); for (Vertex& v : A.v) { v.tol = 2 * eps; if (v.p.z > 0) v.p = v.p + P3{eps, t % 2 ? 0.5 * eps : 0, 0}; }
    for (Edge& e : A.e) { const P3 a = A.v[(size_t)e.v0].p, d = unit(A.v[(size_t)e.v1].p - a); e.c.f = frameZ(a, P3{0.3, 0.5, 0.7}); e.c.f.x = d; e.t0 = 0; e.t1 = dist(a, A.v[(size_t)e.v1].p); e.tol = 2 * eps; }
    const double c = 0.1 + 0.03 * t; Frame f = frameZ({c, 0, 0}, {1, 0.1 * (t / 2), 0}); f.o = f.o - f.x * 4 - f.y * 4; const std::string nm = "found: a box with edges " + num(eps) + " off cut, plane " + std::to_string(t);
    try { const auto P = fastSplit(A, planeSheet(f, 8, 8)); double v[2] = {0, 0}; for (const SplitPart& q : P) v[q.side > 0] += fastVolume(q.s); ok(P.size() == 2 && std::fabs(v[0] - 4 * (1 + c)) <= 4 * eps && std::fabs(v[1] - 4 * (1 - c)) <= 4 * eps, nm + ": " + std::to_string(P.size()) + " parts, " + num(v[0]) + " and " + num(v[1])); }
    catch (const FastError& er) { ok(false, nm + " refused: " + er.what()); } }
  // and a part with a gap of its own is not let through by the gaps of A: one of its edges moved off as well, where A's are on
  { const Solid A = makeBox(frameZ({-1, -1, -1}, {0, 0, 1}), 2, 2, 2); Frame f = frameZ({0.1, 0, 0}, {1, 0, 0}); f.o = f.o - f.x * 4 - f.y * 4; auto P = fastSplit(A, planeSheet(f, 8, 8)); Solid S = P.at(0).s; for (Edge& e : S.e) if (std::fabs(e.c.eval(0.5 * (e.t0 + e.t1)).x - 0.1) < 1e-9 && e.c.eval(0.5 * (e.t0 + e.t1)).z > 0.9) e.c.f.o = e.c.f.o + P3{1e-3, 0, 0};
    const P3 d = splitDrift(S, A), g = fsplit::ownGap(S, A); ok(splitMost(d) > 1e-4 && norm(g) < 1e-12, "found: a gap that the cut made: moves " + num(splitMost(d)) + ", of A's own " + num(norm(g))); }
  std::printf("found: %lld checks, %lld failed\n", g_n, g_bad); }

int main() { std::setvbuf(stdout, nullptr, _IONBF, 0);
  auto env = [](const char* nm, int d) { const char* e = std::getenv(nm); return e && *e ? std::atoi(e) : d; }; g_verbose = env("FBS_VERBOSE", 0) != 0; { const char* c = std::getenv("FBS_CASE"); if (c) g_case = c; } const int n = env("FBS_N", 60); g_opt.retry = env("FBS_NORETRY", 0) == 0; g_seed = (unsigned)env("FBS_SEED", 1);
  const char* only = std::getenv("FBS_ONLY"); auto run = [&](const char* nm, void (*f)(int), int k) { if (only && *only && !std::strstr(nm, only)) return; const auto t0 = std::chrono::steady_clock::now(); f(k); std::printf("%-24s %.1f s\n", nm, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count()); };
  if (g_case.empty() && !(only && *only)) found();
  run("flush", flush, n); run("edge on face", edgeOnFace, n); run("corner on face", cornerOnFace, n); run("touching", touching, 2 * n); run("thin", thin, n); run("hair", hair, n); run("turned", turned, n); run("ring and plane", ringPlane, std::max(1, n / 2)); run("random", randomPairs, 2 * n); run("free flush", freeFlush, n); run("many", manyGrid, n); run("sheets", sheets, n); run("trim", trims, n); run("many round", manyRound, n); run("apex", apexCuts, n); run("made", madeBoxes, std::max(1, n * 13 / 20)); run("tube", ballInTube, n);
  std::printf("\n%-22s %6s %6s %6s %8s %8s %9s %9s\n", "family", "cases", "all 3", "wrong", "measure", "refusals", "worst", "ms");
  for (const auto& x : g_t) { const Tally& t = x.second; int r = 0; for (const auto& y : t.refused) r += y.second; std::printf("%-22s %6d %6d %6d %8d %8d %9.1e %9.0f   slowest %.0f ms: %s\n", x.first.c_str(), t.cases, t.solved, t.wrongs, t.measure, r, t.worst, t.ms, t.slowest, t.slow.c_str()); for (const auto& y : t.refused) std::printf("      %4d  %s\n", y.second, y.first.c_str()); }
  std::printf("%lld checks, %lld failed\n", g_n, g_bad); return g_bad ? 1 : 0; }
