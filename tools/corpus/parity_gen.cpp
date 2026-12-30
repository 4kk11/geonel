// parity_gen.cpp - the "Rhino comparison corpus v1 (pairs of solids)" of docs/RHINO_PARITY.md, section A-1.
//
//   build/parity_gen gen <dir>          writes <name>_A.step, <name>_B.step for every pair and <dir>/manifest.json
//   build/parity_gen list               prints the names of the pairs, one per line
//   build/parity_gen run <pair> <op>    builds pair number <pair> again and runs one Boolean (op: 0 union,
//                                       1 intersection, 2 difference A - B); prints one line of JSON. The Boolean
//                                       itself has LIMIT (60) seconds of processor time (ITIMER_PROF; the kernel is
//                                       single-threaded, so on a quiet machine that is the time on the clock; on a
//                                       busy one it does not depend on what else is running) and 4 x LIMIT on the
//                                       clock: when it does not end, the process dies of SIGPROF or SIGALRM and the
//                                       caller (tools/corpus/parity_run.py) records "timeout". "seconds" is processor time,
//                                       "wall" the time on the clock.
//                                       (On Windows there are no such signals: the process ends itself with
//                                       exit code 155 or 142 instead, see cpuLimit below.)
//
// The corpus is fixed: 334 pairs = 1002 operations, in four categories
//   aa  analytic x analytic      67 pairs (201 operations)   boxes, L prisms, balls, cylinders, cones, tori
//   af  analytic x free-form    100 pairs (300 operations)
//   ff  free-form x free-form   100 pairs (300 operations)   solids of whole NURBS patches: revolved cubic profiles,
//                                                            extruded closed cubics, spheroids, and tori / balls /
//                                                            cylinders / frusta written as NURBS
//   sp  special positions        67 pairs (201 operations)   29 templates: flush faces, touching, shared edges, the
//                                                            same surface, a corner on an edge, a tool through a seam...
// Every pair has its own seed (BASE_SEED, category, index), so one pair can be built without the others.
// Random numbers: the raw output of std::mt19937 only (the same on every platform; no std::*_distribution), one draw
// per statement (the order of evaluation of arguments differs between compilers), and integers only (no doubles decide
// anything). Directions are columns of rotation matrices of small integer quaternions: rational and of length one.
#include "geonel/exact/display.hpp"
#include "geonel/exact/generic.hpp"
#include "geonel/exact/ops.hpp"
#include "geonel/exact/patch_boolean.hpp"
#include "geonel/exact/step.hpp"
#include <chrono>
#include <csignal>
#include <cstdio>
#include <fstream>
#include <random>
#include <string>
#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#define NOMINMAX
#define NOGDI
#include <windows.h>
#include <atomic>
#else
#include <sys/resource.h>
#include <sys/time.h>
#include <unistd.h>
#endif
using namespace geonel::exact;

static const unsigned BASE_SEED = 20261202u;
static const int N_PAIRS[4] = {67, 100, 100, 67};
static const char* CAT[4] = {"aa", "af", "ff", "sp"};
static const char* CAT_LONG[4] = {"analytic x analytic", "analytic x free-form", "free-form x free-form", "special positions"};
#ifndef LIMIT
#define LIMIT 60
#endif

static Q q(long long a, long long b = 1) { return Q(BigInt(a), BigInt(b)); }
static std::vector<Q> qs(std::initializer_list<long long> v) { std::vector<Q> r; for (long long x : v) r.push_back(q(x)); return r; }
static V3 v3(Q x, Q y, Q z) { return V3(x, y, z); }

struct Rng {
  std::mt19937 g;
  explicit Rng(unsigned s) : g(s) {}
  long long ri(long long lo, long long hi) { const unsigned long r = (unsigned long)g(); return lo + (long long)(r % (unsigned long)(hi - lo + 1)); }
};

// ---------------------------------------------------------------- frames
struct Fr { V3 o, x, y, z; bool aligned = true; std::string d; };
static V3 P(const Fr& f, const Q& a, const Q& b, const Q& c) { return f.o + f.x * a + f.y * b + f.z * c; }
static V3 D(const Fr& f, const Q& a, const Q& b, const Q& c) { return f.x * a + f.y * b + f.z * c; }
static Fr at(const Fr& f, const Q& a, const Q& b, const Q& c) { Fr g = f; g.o = P(f, a, b, c); return g; }
// the same frame with the axes renamed: k = 1: local z is the old x; k = 2: local z is the old y
static Fr turned(const Fr& f, int k) { Fr g = f; if (k == 1) { g.x = f.y; g.y = f.z; g.z = f.x; } if (k == 2) { g.x = f.z; g.y = f.x; g.z = f.y; } return g; }
// local z reversed (still right-handed)
static Fr flipped(const Fr& f) { Fr g = f; g.y = f.y * q(-1); g.z = f.z * q(-1); return g; }
static bool quatMatrix(long long a, long long b, long long c, long long d, long long M[9], long long& n) {
  n = a * a + b * b + c * c + d * d; if (n == 0) return false;
  M[0] = a * a + b * b - c * c - d * d; M[1] = 2 * (b * c - a * d); M[2] = 2 * (b * d + a * c);
  M[3] = 2 * (b * c + a * d); M[4] = a * a - b * b + c * c - d * d; M[5] = 2 * (c * d - a * b);
  M[6] = 2 * (b * d - a * c); M[7] = 2 * (c * d + a * b); M[8] = a * a - b * b - c * c + d * d;
  return true;
}
// a rotation: along the coordinate axes (one of the 24) or oblique (entries with denominators up to 12)
static Fr randomFrame(Rng& r, bool wantAligned, const V3& o) {
  for (;;) {
    const long long a = r.ri(-2, 2); const long long b = r.ri(-2, 2); const long long c = r.ri(-2, 2); const long long d = r.ri(-2, 2);
    long long M[9], n; if (!quatMatrix(a, b, c, d, M, n)) continue;
    bool al = true; for (int i = 0; i < 9; ++i) if (M[i] % n != 0) al = false;
    if (al != wantAligned || n > 12) continue;
    Fr f; f.o = o; f.x = v3(q(M[0], n), q(M[3], n), q(M[6], n)); f.y = v3(q(M[1], n), q(M[4], n), q(M[7], n)); f.z = v3(q(M[2], n), q(M[5], n), q(M[8], n));
    f.aligned = al; f.d = "quat(" + std::to_string(a) + "," + std::to_string(b) + "," + std::to_string(c) + "," + std::to_string(d) + ") o(" + o[0].str() + "," + o[1].str() + "," + o[2].str() + ")";
    return f;
  }
}

// ---------------------------------------------------------------- curves
static NurbsCurve circle3(const V3& c, const V3& e1, const V3& e2, const Q& r) {
  const long long X[9] = {1, 1, 0, -1, -1, -1, 0, 1, 1}, Y[9] = {0, 1, 1, 1, 0, -1, -1, -1, 0}, W[9] = {1, 1, 2, 2, 4, 4, 8, 8, 16};
  std::vector<V3> p; std::vector<Q> w;
  for (int i = 0; i < 9; ++i) { p.push_back(c + e1 * (r * q(X[i])) + e2 * (r * q(Y[i]))); w.push_back(q(W[i])); }
  return NurbsCurve::make(2, qs({0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4}), p, w);
}
static NurbsCurve polyline(const std::vector<V3>& p) {
  std::vector<Q> k{q(0)}; for (size_t i = 0; i < p.size(); ++i) k.push_back(q((long long)i)); k.push_back(q((long long)p.size() - 1));
  return NurbsCurve::make(1, k, p);
}
static double vol(const MixedSolid& m) { return m.faces.empty() ? 0.0 : volume(m); }

// ---------------------------------------------------------------- solids in a frame
struct Sh { MixedSolid m; std::string kind, desc; bool freeform = false; long long r2 = 8; };  // r2: about twice the mean radius (for placing the other solid)
static std::string S(const Q& x) { return x.str(); }
static Sh mBox(const Fr& f, const Q& x0, const Q& y0, const Q& z0, const Q& x1, const Q& y1, const Q& z1) {
  Sh s; s.kind = "box"; s.m = toMixed(detail::makeBlock(P(f, x0, y0, z0), f.x * (x1 - x0), f.y * (y1 - y0), f.z * (z1 - z0)));
  s.desc = "box [" + S(x0) + "," + S(x1) + "]x[" + S(y0) + "," + S(y1) + "]x[" + S(z0) + "," + S(z1) + "]"; return s;
}
static Sh mBlock(const V3& o, const V3& u, const V3& v, const V3& w) { Sh s; s.kind = "box"; s.m = toMixed(detail::makeBlock(o, u, v, w)); s.desc = "block (turned)"; return s; }
static Sh mBall(const Fr& f, const Q& r) { Sh s; s.kind = "ball"; s.m = toMixed(BallSolid{Sphere{f.o, r * r}}); s.desc = "ball r=" + S(r); return s; }
static Sh mCyl(const Fr& f, const Q& r, const Q& h0, const Q& h1) { Sh s; s.kind = "cylinder"; s.m = toMixed(CylinderSolid{Cylinder{f.o, f.z, r * r}, h0, h1}); s.desc = "cylinder r=" + S(r) + " h=[" + S(h0) + "," + S(h1) + "]"; return s; }
// apex f.o, opening along +z, radius = slope * height, between the heights t0 and t1
static Sh mCone(const Fr& f, const Q& slope, const Q& t0, const Q& t1) { Sh s; s.kind = "cone"; s.m = toMixed(ConeSolid{Cone{f.o, f.z, slope * slope}, t0, t1}); s.desc = "cone slope=" + S(slope) + " t=[" + S(t0) + "," + S(t1) + "]"; return s; }
static Sh mTorus(const Fr& f, const Q& R, const Q& r) { Sh s; s.kind = "torus"; s.m = toMixed(TorusSolid{Torus{f.o, f.z, R, r}}); s.desc = "torus R=" + S(R) + " r=" + S(r); return s; }
// an L: the rectangle a x b without the corner (a - c) x (b - d) at the far end, height h, centred
static Sh mPrismL(const Fr& f, const Q& a, const Q& b, const Q& c, const Q& d, const Q& h) {
  const Q xa = a * q(-1, 2), ya = b * q(-1, 2), z0 = h * q(-1, 2);
  const std::vector<std::pair<Q, Q>> ring = {{xa, ya}, {xa + a, ya}, {xa + a, ya + d}, {xa + c, ya + d}, {xa + c, ya + b}, {xa, ya + b}};
  Solid so; const int n = (int)ring.size();
  for (int k = 0; k < 2; ++k) for (const auto& p : ring) so.verts.push_back(P(f, p.first, p.second, k == 0 ? z0 : z0 + h));
  std::vector<int> bot, top; for (int i = 0; i < n; ++i) { bot.push_back(n - 1 - i); top.push_back(n + i); }
  addFace(so, {bot}); addFace(so, {top});
  for (int i = 0; i < n; ++i) { const int j = (i + 1) % n; addFace(so, {{i, j, n + j, n + i}}); }
  Sh s; s.kind = "prism"; s.m = toMixed(so); s.desc = "L prism " + S(a) + "x" + S(b) + " arm " + S(c) + "," + S(d) + " h=" + S(h); return s;
}
// free-form: a cubic profile (radius, height) in the plane of local x and z, turned round local z
static Sh mVase(const Fr& f, const std::vector<std::pair<Q, Q>>& prof) {
  std::vector<V3> p; std::string d = "vase profile";
  for (const auto& rz : prof) { p.push_back(P(f, rz.first, q(0), rz.second)); d += " (" + S(rz.first) + "," + S(rz.second) + ")"; }
  Sh s; s.kind = "vase"; s.freeform = true; s.m = toMixed(solidOfRevolution(NurbsCurve::make(3, qs({0, 0, 0, 0, 1, 2, 2, 2, 2}), p), f.o, f.z)); s.desc = d; return s;
}
// free-form: half an ellipse (semi-axes a across, c along local z) turned round local z
static Sh mSpheroid(const Fr& f, const Q& a, const Q& c) {
  const long long X[5] = {0, 1, 1, 1, 0}, Z[5] = {-1, -1, 0, 1, 1}, W[5] = {1, 1, 2, 2, 4};
  std::vector<V3> p; std::vector<Q> w; for (int i = 0; i < 5; ++i) { p.push_back(P(f, a * q(X[i]), q(0), c * q(Z[i]))); w.push_back(q(W[i])); }
  Sh s; s.kind = a == c ? "nball" : "spheroid"; s.freeform = true; s.m = toMixed(solidOfRevolution(NurbsCurve::make(2, qs({0, 0, 0, 1, 1, 2, 2, 2}), p, w), f.o, f.z));
  s.desc = (a == c ? "NURBS ball r=" + S(a) : "spheroid a=" + S(a) + " c=" + S(c)); return s;
}
// free-form: a closed cubic (control points in the plane of local x and y) pushed along dir (local coordinates)
static Sh mBlob(const Fr& f, const std::vector<std::pair<Q, Q>>& ring, const Q& dx, const Q& dy, const Q& dz) {
  std::vector<V3> p; std::string d = "extruded closed cubic";
  for (const auto& xy : ring) { p.push_back(P(f, xy.first, xy.second, q(0))); d += " (" + S(xy.first) + "," + S(xy.second) + ")"; }
  p.push_back(p.front()); const int n = (int)p.size(); std::vector<Q> k;
  for (int i = 0; i < 4; ++i) k.push_back(q(0));
  for (int i = 1; i <= n - 4; ++i) k.push_back(q(i));
  for (int i = 0; i < 4; ++i) k.push_back(q(n - 3));
  Sh s; s.kind = "blob"; s.freeform = true; s.m = toMixed(extrusionSolid(NurbsCurve::make(3, k, p), D(f, dx, dy, dz))); s.desc = d + " along (" + S(dx) + "," + S(dy) + "," + S(dz) + ")"; return s;
}
static Sh mNTorus(const Fr& f, const Q& R, const Q& r) { Sh s; s.kind = "ntorus"; s.freeform = true; s.m = toMixed(solidOfRevolution(circle3(P(f, R, q(0), q(0)), f.x, f.z, r), f.o, f.z)); s.desc = "NURBS torus R=" + S(R) + " r=" + S(r); return s; }
// the circle starts (its seam) at local (r, 0); from height 0 to h
static Sh mNCyl(const Fr& f, const Q& r, const Q& h) { Sh s; s.kind = "ncylinder"; s.freeform = true; s.m = toMixed(extrusionSolid(circle3(f.o, f.x, f.y, r), f.z * h)); s.desc = "NURBS cylinder r=" + S(r) + " h=" + S(h); return s; }
static Sh mNFrustum(const Fr& f, const Q& r0, const Q& z0, const Q& r1, const Q& z1) { Sh s; s.kind = "nfrustum"; s.freeform = true; s.m = toMixed(solidOfRevolution(polyline({P(f, r0, q(0), z0), P(f, r1, q(0), z1)}), f.o, f.z)); s.desc = "NURBS frustum r=" + S(r0) + ".." + S(r1) + " z=[" + S(z0) + "," + S(z1) + "]"; return s; }

static std::vector<std::pair<Q, Q>> randomProfile(Rng& r, long long H, long long& meanR2) {
  std::vector<std::pair<Q, Q>> p; meanR2 = 0;
  for (int i = 0; i < 5; ++i) { const long long rho = r.ri(3, 14); meanR2 += rho; p.push_back({q(rho, 2), q(-H * 2 + H * i, 4)}); }
  meanR2 /= 5; return p;
}
static std::vector<std::pair<Q, Q>> randomRing(Rng& r, long long& meanR2) {
  const long long HX[6] = {2, 1, -1, -2, -1, 1}, HY[6] = {0, 2, 2, 0, -2, -2};
  std::vector<std::pair<Q, Q>> p; meanR2 = 0;
  for (int i = 0; i < 6; ++i) { const long long s = r.ri(3, 8); meanR2 += 2 * s; p.push_back({q(HX[i] * s, 2), q(HY[i] * s, 2)}); }
  meanR2 /= 6; return p;
}
// a random solid about the origin of f
static Sh randomSolid(Rng& r, bool freeform, const Fr& f) {
  Sh s; const long long k = r.ri(0, 99);
  if (!freeform) {
    if (k < 25) { const long long a = r.ri(4, 16); const long long b = r.ri(4, 16); const long long c = r.ri(4, 16); s = mBox(f, q(-a, 2), q(-b, 2), q(-c, 2), q(a, 2), q(b, 2), q(c, 2)); s.r2 = (a + b + c) / 3; }
    else if (k < 40) { const long long a = r.ri(6, 20); s = mBall(f, q(a, 2)); s.r2 = a; }
    else if (k < 60) { const long long a = r.ri(4, 14); const long long h = r.ri(6, 24); s = mCyl(f, q(a, 2), q(-h, 2), q(h, 2)); s.r2 = (a + h) / 2; }
    else if (k < 75) { const long long SN[6] = {1, 1, 1, 2, 3, 1}, SD[6] = {4, 3, 2, 3, 4, 1}; const long long i = r.ri(0, 5); const long long t0 = r.ri(0, 1) ? r.ri(2, 8) : 0; const long long len = r.ri(8, 20);
      s = mCone(at(f, q(0), q(0), q(-(2 * t0 + len), 2)), q(SN[i], SD[i]), q(t0), q(t0 + len)); s.r2 = (2 * (t0 + len) * SN[i] / SD[i] + len) / 2; if (s.r2 < 4) s.r2 = 4; }
    else if (k < 90) { const long long R = r.ri(8, 20); const long long rr = r.ri(2, std::min(8LL, R - 2)); s = mTorus(f, q(R, 2), q(rr, 2)); s.r2 = R; }
    else { const long long a = r.ri(8, 18); const long long b = r.ri(8, 18); const long long c = r.ri(2, a - 3); const long long d = r.ri(2, b - 3); const long long h = r.ri(4, 14); s = mPrismL(f, q(a), q(b), q(c), q(d), q(h)); s.r2 = (a + b + h) * 2 / 3; }
  } else {
    if (k < 30) { const long long H = r.ri(10, 24); long long mr; const auto p = randomProfile(r, H, mr); s = mVase(f, p); s.r2 = (mr + H) / 2; }
    else if (k < 55) { long long mr; const auto ring = randomRing(r, mr); const long long h = r.ri(6, 20); const long long sh = r.ri(-1, 1); s = mBlob(at(f, q(-sh * h, 8), q(0), q(-h, 2)), ring, q(sh * h, 4), q(0), q(h)); s.r2 = (mr + h) ; }
    else if (k < 70) { const long long a = r.ri(4, 14); long long c = r.ri(4, 16); if (c == a) ++c; s = mSpheroid(f, q(a, 2), q(c, 2)); s.r2 = (a + c) / 2; }
    else if (k < 78) { const long long R = r.ri(8, 20); const long long rr = r.ri(2, std::min(8LL, R - 2)); s = mNTorus(f, q(R, 2), q(rr, 2)); s.r2 = R; }
    else if (k < 85) { const long long a = r.ri(6, 20); s = mSpheroid(f, q(a, 2), q(a, 2)); s.r2 = a; }
    else if (k < 93) { const long long a = r.ri(4, 14); const long long h = r.ri(6, 24); s = mNCyl(at(f, q(0), q(0), q(-h, 2)), q(a, 2), q(h)); s.r2 = (a + h) / 2; }
    else { const long long a = r.ri(3, 12); long long b = r.ri(3, 12); if (b == a) ++b; const long long h = r.ri(6, 20); s = mNFrustum(f, q(a, 2), q(-h, 2), q(b, 2), q(h, 2)); s.r2 = (a + b + 2 * h) / 4; }
  }
  return s;
}

struct Pair { std::string name, what, frameA, frameB; int cat = 0, index = 0; unsigned seed = 0; bool alignedA = true, alignedB = true; Sh a, b; };

// ---------------------------------------------------------------- the special positions
static const int N_TEMPLATES = 29;
static const char* TEMPLATE[N_TEMPLATES] = {
  "flush_boxes", "box_in_corner", "boxes_face_touch", "boxes_edge_touch", "corner_on_edge", "cyl_flush_hole", "cyl_tangent_face",
  "ball_tangent_inside", "ball_touch_outside", "coaxial_same_radius", "equal_cyl_cross", "identical", "torus_box_inner_equator",
  "torus_box_top_plane", "ncyl_box_through_seam", "ncyl_ncyl_tangent_seam", "vase_box_flush_top", "blob_box_flush_cap",
  "vase_coaxial_cyl", "balls_touching", "cone_apex_on_face", "cyl_internal_tangent", "cyl_blind_flush", "cyl_boss_on_face",
  "ball_on_box_corner", "ball_on_box_edge", "nball_coaxial_cyl", "ntorus_box_midplane", "cyl_axis_on_box_edge"};
static void special(int t, Rng& r, const Fr& G, Sh& A, Sh& B) {
  const Q o = q(0);
  const long long a = r.ri(8, 16); const long long b = r.ri(6, 14); const long long c = r.ri(6, 14);
  switch (t) {
  case 0: { const long long p = r.ri(2, a - 2); A = mBox(G, o, o, o, q(a), q(b), q(c)); B = mBox(G, q(p), o, o, q(p + a), q(b), q(c)); break; }
  case 1: { const long long a2 = r.ri(2, a - 2); const long long b2 = r.ri(2, b - 2); const long long c2 = r.ri(2, c - 2); A = mBox(G, o, o, o, q(a), q(b), q(c)); B = mBox(G, o, o, o, q(a2), q(b2), q(c2)); break; }
  case 2: { const long long d = r.ri(3, 9); const long long y0 = r.ri(-3, b - 3); const long long e = r.ri(4, 10); const long long z0 = r.ri(-3, c - 3); const long long g = r.ri(4, 10);
    A = mBox(G, o, o, o, q(a), q(b), q(c)); B = mBox(G, q(a), q(y0), q(z0), q(a + d), q(y0 + e), q(z0 + g)); break; }
  case 3: { const long long d = r.ri(3, 9); const long long e = r.ri(4, 10); const long long z0 = r.ri(-3, c - 3); const long long g = r.ri(4, 10);
    A = mBox(G, o, o, o, q(a), q(b), q(c)); B = mBox(G, q(a), q(b), q(z0), q(a + d), q(b + e), q(z0 + g)); break; }
  case 4: { const long long y0 = r.ri(1, b - 1); const long long s1 = r.ri(6, 12); const long long s2 = r.ri(6, 12); const long long s3 = r.ri(6, 12);
    A = mBox(G, o, o, o, q(a), q(b), q(c));  // a corner of B on the edge x = a, z = c of A; B's edges along (-2,1,-2), (-2,-2,1), (-1,2,2)
    B = mBlock(P(G, q(a), q(y0), q(c)), D(G, q(-2), q(1), q(-2)) * q(s1, 3), D(G, q(-2), q(-2), q(1)) * q(s2, 3), D(G, q(-1), q(2), q(2)) * q(s3, 3)); break; }
  case 5: { const long long rr = r.ri(2, 5); const long long x0 = r.ri(-(a - rr - 1), a - rr - 1); const long long y0 = r.ri(-(b - rr - 1), b - rr - 1);
    A = mBox(G, q(-a), q(-b), o, q(a), q(b), q(c)); B = mCyl(at(G, q(x0), q(y0), o), q(rr), o, q(c)); break; }
  case 6: { const long long rr = r.ri(2, 5); const long long y0 = r.ri(-(b - rr - 1), b - rr - 1);
    A = mBox(G, q(-a), q(-b), o, q(a), q(b), q(c)); B = mCyl(at(G, q(a - rr), q(y0), o), q(rr), q(-2), q(c + 2)); break; }
  case 7: { const long long rr = r.ri(3, 6); const long long x0 = r.ri(-(a - 2), a - 2); const long long y0 = r.ri(-(b - 2), b - 2);
    A = mBox(G, q(-a), q(-b), o, q(a), q(b), q(c)); B = mBall(at(G, q(x0), q(y0), q(rr)), q(rr)); break; }
  case 8: { const long long rr = r.ri(3, 6); const long long x0 = r.ri(-(a - 2), a - 2); const long long y0 = r.ri(-(b - 2), b - 2);
    A = mBox(G, q(-a), q(-b), o, q(a), q(b), q(c)); B = mBall(at(G, q(x0), q(y0), q(-rr)), q(rr)); break; }
  case 9: { const long long rr = r.ri(3, 8); const long long s = r.ri(1, a - 1); const long long h2 = r.ri(4, 14);
    A = mCyl(G, q(rr), o, q(a)); B = mCyl(G, q(rr), q(s), q(s + h2)); break; }
  case 10: { const long long rr = r.ri(2, 6); A = mCyl(G, q(rr), q(-a), q(a)); B = mCyl(turned(G, 1), q(rr), q(-b - 2), q(b + 2)); break; }
  case 11: { const long long k = r.ri(0, 3); const long long rr = r.ri(2, 4);
    if (k == 0) { A = mBox(G, o, o, o, q(a), q(b), q(c)); B = mBox(G, o, o, o, q(a), q(b), q(c)); }
    if (k == 1) { A = mBall(G, q(b, 2)); B = mBall(G, q(b, 2)); }
    if (k == 2) { A = mCyl(G, q(b, 2), o, q(a)); B = mCyl(G, q(b, 2), o, q(a)); }
    if (k == 3) { A = mTorus(G, q(a, 2), q(rr)); B = mTorus(G, q(a, 2), q(rr)); }
    break; }
  case 12: { const long long rr = r.ri(1, 3); const long long R = rr + r.ri(1, 4); const long long x0 = r.ri(1, 3); const long long x1 = r.ri(1, R + rr + 2); const long long y1 = r.ri(1, R + rr + 2); const long long z0 = r.ri(1, 3); const long long z1 = r.ri(1, 3);
    A = mTorus(G, q(R), q(rr)); B = mBox(G, q(-x0, 2), q(-(R - rr)), q(-z0), q(x1), q(y1), q(z1, 2)); break; }
  case 13: { const long long rr = r.ri(1, 3); const long long R = rr + r.ri(1, 4); A = mTorus(G, q(R), q(rr)); B = mBox(G, q(-a), q(-b), q(rr), q(a), q(b), q(rr + c)); break; }
  case 14: { const long long rr = r.ri(2, 6); const long long x0 = r.ri(-1, rr - 1); const long long x1 = rr + r.ri(1, 4); const long long y1 = r.ri(1, rr + 2); const long long z0 = r.ri(1, a - 3); const long long z1 = z0 + r.ri(2, a);
    A = mNCyl(G, q(rr), q(a)); B = mBox(G, q(x0), o, q(z0), q(x1), q(y1), q(z1)); break; }
  case 15: { const long long r1 = r.ri(3, 7); const long long r2 = r.ri(1, r1 - 1); A = mNCyl(G, q(r1), q(a)); B = mNCyl(at(G, q(r1 - r2), o, q(-2)), q(r2), q(a + 4)); break; }
  case 16: { const long long H = r.ri(10, 20); long long mr; const auto p = randomProfile(r, H, mr); const long long d = r.ri(2, 6); const long long x0 = r.ri(-2, 2); const long long y0 = r.ri(-2, 2);
    A = mVase(G, p); B = mBox(G, q(x0), q(y0), q(H * 2 - 4 * d, 4), q(x0 + a), q(y0 + b), q(H, 2)); break; }
  case 17: { long long mr; const auto ring = randomRing(r, mr); const long long h = r.ri(6, 16); const long long d = r.ri(2, 5); const long long x0 = r.ri(0, 4); const long long y0 = r.ri(-3, 3);
    A = mBlob(G, ring, o, o, q(h)); B = mBox(G, q(x0), q(y0), o, q(x0 + a), q(y0 + b), q(d)); break; }
  case 18: { const long long H = r.ri(10, 20); long long mr; const auto p = randomProfile(r, H, mr); const long long rc = r.ri(4, 12); const long long h0 = r.ri(-H, 0); const long long h1 = r.ri(1, H);
    A = mVase(G, p); B = mCyl(G, q(rc, 2), q(h0, 2), q(h1, 2)); break; }
  case 19: { const long long r1 = r.ri(2, 8); const long long r2 = r.ri(2, 8); A = mBall(G, q(r1)); B = mBall(at(G, q(3 * (r1 + r2), 5), q(4 * (r1 + r2), 5), o), q(r2)); break; }
  case 20: { const long long x0 = r.ri(-(a - 3), a - 3); const long long y0 = r.ri(-(b - 3), b - 3); const long long len = r.ri(3, c + 4); const long long i = r.ri(0, 2); const long long SN[3] = {1, 1, 2}, SD[3] = {3, 2, 3};
    A = mBox(G, q(-a), q(-b), o, q(a), q(b), q(c)); B = mCone(flipped(at(G, q(x0), q(y0), q(c))), q(SN[i], SD[i]), o, q(len)); break; }
  case 21: { const long long r1 = r.ri(3, 8); const long long r2 = r.ri(1, r1 - 1); A = mCyl(G, q(r1), o, q(a)); B = mCyl(at(G, q(r1 - r2), o, o), q(r2), q(-2), q(a + 2)); break; }
  case 22: { const long long rr = r.ri(2, 5); const long long x0 = r.ri(-(a - rr - 1), a - rr - 1); const long long y0 = r.ri(-(b - rr - 1), b - rr - 1); const long long d = r.ri(1, c - 1);
    A = mBox(G, q(-a), q(-b), o, q(a), q(b), q(c)); B = mCyl(at(G, q(x0), q(y0), o), q(rr), q(c - d), q(c)); break; }
  case 23: { const long long rr = r.ri(2, 5); const long long x0 = r.ri(-(a - rr - 1), a - rr - 1); const long long y0 = r.ri(-(b - rr - 1), b - rr - 1); const long long d = r.ri(2, 8);
    A = mBox(G, q(-a), q(-b), o, q(a), q(b), q(c)); B = mCyl(at(G, q(x0), q(y0), o), q(rr), q(c), q(c + d)); break; }
  case 24: { const long long rr = r.ri(2, 5); A = mBox(G, o, o, o, q(a), q(b), q(c)); B = mBall(at(G, q(a), q(b), q(c)), q(rr)); break; }
  case 25: { const long long rr = r.ri(2, 5); const long long y0 = r.ri(1, b - 1); A = mBox(G, o, o, o, q(a), q(b), q(c)); B = mBall(at(G, q(a), q(y0), q(c)), q(rr)); break; }
  case 26: { const long long rr = r.ri(4, 9); const long long rc = r.ri(1, rr - 1); A = mSpheroid(G, q(rr), q(rr)); B = mCyl(G, q(rc), q(-rr - 2), q(rr + 2)); break; }
  case 27: { const long long rr = r.ri(1, 3); const long long R = rr + r.ri(1, 4); const long long x0 = r.ri(-R, R); const long long y0 = r.ri(-R, R); const long long z1 = r.ri(1, 4);
    A = mNTorus(G, q(R), q(rr)); B = mBox(G, q(x0), q(y0), o, q(x0 + a), q(y0 + b), q(z1)); break; }
  default: { const long long rr = r.ri(2, 5); A = mBox(G, o, o, o, q(a), q(b), q(c)); B = mCyl(at(G, q(a), q(b), o), q(rr), q(-2), q(c + 2)); break; }
  }
}

static long long isqrt(long long n) { long long x = 0; while ((x + 1) * (x + 1) <= n) ++x; return x; }
static Pair buildPair(int id) {
  int cat = 0, idx = id; while (cat < 4 && idx >= N_PAIRS[cat]) { idx -= N_PAIRS[cat]; ++cat; }
  if (cat >= 4 || id < 0) throw std::runtime_error("no such pair");
  Pair p; p.cat = cat; p.index = idx;
  for (unsigned attempt = 0;; ++attempt) {
    p.seed = BASE_SEED + 100003u * (unsigned)cat + 1009u * (unsigned)idx + 7919u * 7919u * attempt;
    Rng r(p.seed);
    try {
      if (cat == 3) {
        const int t = idx % N_TEMPLATES; const bool al = r.ri(0, 2) != 0;
        const long long ox = r.ri(-8, 8); const long long oy = r.ri(-8, 8); const long long oz = r.ri(-8, 8);
        const Fr G = randomFrame(r, al, v3(q(ox, 2), q(oy, 2), q(oz, 2)));
        special(t, r, G, p.a, p.b); p.what = TEMPLATE[t]; p.frameA = p.frameB = G.d; p.alignedA = p.alignedB = G.aligned;
      } else {
        bool fa = cat == 2, fb = cat >= 1;
        if (cat == 1 && r.ri(0, 1)) { fa = true; fb = false; }
        const bool alA = r.ri(0, 1) == 0; const bool alB = r.ri(0, 1) == 0;
        const long long ox = r.ri(-9, 9); const long long oy = r.ri(-9, 9); const long long oz = r.ri(-9, 9);
        const Fr FA = randomFrame(r, alA, v3(q(ox, 3), q(oy, 3), q(oz, 3)));
        p.a = randomSolid(r, fa, FA);
        long long dx, dy, dz; do { dx = r.ri(-3, 3); dy = r.ri(-3, 3); dz = r.ri(-3, 3); } while (dx == 0 && dy == 0 && dz == 0);
        // the centre of B: at 0.3 to 1.2 of A's mean radius from A's centre (integers only: j / 7 of the direction)
        const long long u = r.ri(0, 9); const long long T = p.a.r2 * (3 + u);  // the distance, in 1/20
        const long long j = isqrt(49 * T * T / (400 * (dx * dx + dy * dy + dz * dz)));
        const Fr FB = randomFrame(r, alB, FA.o + v3(q(dx * j, 7), q(dy * j, 7), q(dz * j, 7)));
        p.b = randomSolid(r, fb, FB);
        p.what = p.a.kind + "_" + p.b.kind; p.frameA = FA.d; p.frameB = FB.d; p.alignedA = FA.aligned; p.alignedB = FB.aligned;
      }
      break;
    } catch (const std::exception&) { if (attempt > 50) throw; }  // (a shape the kernel does not take as an input: draw again)
  }
  char buf[64]; std::snprintf(buf, sizeof buf, "%s_%03d_", CAT[cat], idx); p.name = buf + p.what;
  return p;
}
static int totalPairs() { return N_PAIRS[0] + N_PAIRS[1] + N_PAIRS[2] + N_PAIRS[3]; }
#ifdef _WIN32
// (Windows has neither ITIMER_PROF nor alarm: a watchdog thread looks every 20 ms at the processor time of the process (user + kernel of all threads, what ITIMER_PROF counts) and at the clock, and ends the process at once, nothing flushed, with exit code 155 for the processor time (128 + SIGPROF) or 142 for the clock (128 + SIGALRM). tools/corpus/parity_run.py knows these two codes.)
// (The processor time: the cycles the process has run (QueryProcessCycleTime) by the rate of the processor's counter (~MHz in the registry; within about 1 % of GetProcessTimes over seconds). GetProcessTimes itself moves in steps of 1/64 s, too coarse for steps of a few ms; it is used when the rate cannot be read.)
static double cpuSeconds() {
  static const double hz = [] { DWORD m = 0, n = sizeof m; return RegGetValueA(HKEY_LOCAL_MACHINE, "HARDWARE\\DESCRIPTION\\System\\CentralProcessor\\0", "~MHz", RRF_RT_REG_DWORD, nullptr, &m, &n) == ERROR_SUCCESS ? 1e6 * (double)m : 0.0; }();
  ULONG64 cyc; if (hz > 0 && QueryProcessCycleTime(GetCurrentProcess(), &cyc)) return (double)cyc / hz;
  FILETIME c, e, k, u; GetProcessTimes(GetCurrentProcess(), &c, &e, &k, &u); return 1e-7 * ((double)(((unsigned long long)k.dwHighDateTime << 32) | k.dwLowDateTime) + (double)(((unsigned long long)u.dwHighDateTime << 32) | u.dwLowDateTime));
}
static std::atomic<double> cpuEnd{0};        // (the limit of the processor time, as cpuSeconds() counts; 0: none)
static std::atomic<long long> clockEnd{0};   // (the limit on the clock, in ms of GetTickCount64; 0: none)
static DWORD WINAPI watchdog(LPVOID) { for (;;) { Sleep(20); const double c = cpuEnd.load(); const long long w = clockEnd.load(); if (c > 0 && cpuSeconds() >= c) TerminateProcess(GetCurrentProcess(), 155); if (w && (long long)GetTickCount64() >= w) TerminateProcess(GetCurrentProcess(), 142); } }
static void watch() { static const HANDLE h = CreateThread(nullptr, 0, watchdog, nullptr, 0, nullptr); (void)h; }
static void cpuLimit(int seconds) { cpuEnd = seconds > 0 ? cpuSeconds() + seconds : 0.0; watch(); }
static unsigned alarm(unsigned seconds) { clockEnd = seconds ? (long long)GetTickCount64() + seconds * 1000LL : 0; watch(); return 0; }
#else
static double cpuSeconds() { rusage u; getrusage(RUSAGE_SELF, &u); return (double)u.ru_utime.tv_sec + (double)u.ru_stime.tv_sec + 1e-6 * ((double)u.ru_utime.tv_usec + (double)u.ru_stime.tv_usec); }
static void cpuLimit(int seconds) { itimerval t; t.it_interval.tv_sec = 0; t.it_interval.tv_usec = 0; t.it_value.tv_sec = seconds; t.it_value.tv_usec = 0; setitimer(ITIMER_PROF, &t, nullptr); }
#endif
static std::string esc(const std::string& s) { std::string o; for (char ch : s) { if (ch == '"' || ch == '\\') { o += '\\'; o += ch; } else if (ch == '\n' || ch == '\r' || ch == '\t') o += ' '; else if ((unsigned char)ch < 0x20) o += '?'; else o += ch; } return o; }

int main(int argc, char** argv) {
  const std::string mode = argc > 1 ? argv[1] : "";
  if (mode == "list") { for (int i = 0; i < totalPairs(); ++i) std::printf("%s\n", buildPair(i).name.c_str()); return 0; }
  if (mode == "gen" && argc > 2) {
    const std::string dir = argv[2]; std::ofstream man(dir + "/manifest.json");
    man << "{\"base_seed\": " << BASE_SEED << ", \"limit_seconds\": " << LIMIT << ", \"pairs\": [\n";
    for (int i = 0; i < totalPairs(); ++i) {
      const Pair p = buildPair(i);
      std::ofstream(dir + "/" + p.name + "_A.step") << writeStep(p.a.m, p.name + "_A");
      std::ofstream(dir + "/" + p.name + "_B.step") << writeStep(p.b.m, p.name + "_B");
      char buf[200]; std::snprintf(buf, sizeof buf, "\"volume_A\": %.12g, \"volume_B\": %.12g", vol(p.a.m), vol(p.b.m));
      man << (i ? ",\n" : "") << " {\"id\": " << i << ", \"name\": \"" << p.name << "\", \"category\": \"" << CAT[p.cat] << "\", \"category_long\": \"" << CAT_LONG[p.cat] << "\", \"seed\": " << p.seed
          << ", \"kind_A\": \"" << p.a.kind << "\", \"kind_B\": \"" << p.b.kind << "\", \"freeform_A\": " << (p.a.freeform ? "true" : "false") << ", \"freeform_B\": " << (p.b.freeform ? "true" : "false")
          << ", \"aligned_A\": " << (p.alignedA ? "true" : "false") << ", \"aligned_B\": " << (p.alignedB ? "true" : "false")
          << ", \"A\": \"" << esc(p.a.desc + " @ " + p.frameA) << "\", \"B\": \"" << esc(p.b.desc + " @ " + p.frameB) << "\", " << buf << "}";
      std::printf("%3d %s\n", i, p.name.c_str()); std::fflush(stdout);
    }
    man << "\n]}\n"; return 0;
  }
  if (mode == "run" && argc > 3) {
    const int id = std::atoi(argv[2]), k = std::atoi(argv[3]); const Op op = k == 0 ? Op::Union : k == 1 ? Op::Intersection : Op::Difference;
    const Pair p = buildPair(id); std::string status = "solved", stage, reason; MixedSolid res; double sec = 0;
    alarm(4 * LIMIT); cpuLimit(LIMIT);
    const auto t0 = std::chrono::steady_clock::now(); const double c0 = cpuSeconds();
    try { res = boolean(p.a.m, p.b.m, op); }
    catch (const BoolError& e) { status = "refused"; stage = e.stage; reason = e.what(); }
    catch (const PatchArrangeError& e) { status = "refused"; stage = "patch arrangement"; reason = e.what(); }
    catch (const std::bad_alloc&) { status = "error"; stage = "bad_alloc"; reason = "out of memory"; }
    catch (const std::exception& e) { status = "refused"; stage = "exception"; reason = e.what(); }
    sec = cpuSeconds() - c0; const double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    cpuLimit(0); alarm(0);
    std::printf("{\"name\": \"%s\", \"pair\": %d, \"op\": %d, \"status\": \"%s\", \"seconds\": %.6f, \"wall\": %.6f", p.name.c_str(), id, k, status.c_str(), sec, wall);
    if (status != "solved") std::printf(", \"stage\": \"%s\", \"reason\": \"%s\"}\n", esc(stage).c_str(), esc(reason).c_str());
    else {
      std::fflush(stdout); alarm(120);  // (measuring the result is not part of the time; it has its own limit)
      try {
        const double v = vol(res); const MTopo t = analyze(res);
        std::printf(", \"volume\": %.12g, \"faces\": %zu, \"edges\": %zu, \"vertices\": %zu, \"shells\": %zu, \"genus\": %lld, \"closed\": %s, \"manifold\": %s, \"bare\": %zu, \"boxed\": %s}\n",
                    v, t.F, t.E, t.V, t.S, t.genus, (res.faces.empty() || t.closed) ? "true" : "false", (res.faces.empty() || t.manifold) ? "true" : "false", t.bare, hasBoxedVertices(res) ? "true" : "false");
      } catch (const std::exception& e) { std::printf(", \"measure_error\": \"%s\"}\n", esc(e.what()).c_str()); }
    }
    return 0;
  }
  std::fprintf(stderr, "usage: parity_gen gen <dir> | list | run <pair> <op>\n"); return 2;
}
