// tb_seam36 — a plane (or another surface) of one solid ALONG A SIDE OF A PATCH of a surface of the other: the
// arrangements of the survey of 2026-12-19 (docs/DECISIONS.md, "パッチの境を通る交線"; work-equator36). The curve of the
// two surfaces is then a side of a patch (or a part of one), which intersectSurfaces gives as a curve of its own kind
// and the B-rep of trimmed faces left out until that date - a whole ball or torus cut so was answered WRONGLY.
// An experiment, not a test: for every arrangement the three Booleans (or the cut), three times -
//   before   GEONEL_TB_NOSEAMRUN=1: the pieces along sides of patches left out, as before 2026-12-19
//   refuse   GEONEL_TB_NOSEAMAWAY=1: such a piece is refused, and nothing more is tried
//   after    as the library is: refused pieces are tried again on other patches of the same surfaces (tbSeamsAway)
// and each answer judged by a closed formula of the volume (where there is one) and by POINTS: random points asked of
// the two operands and of the result (tbPointInSolid, which knows nothing of the Boolean) must agree with the operation.
//   "right"  solved, and formula and points agree;  "WRONG"  solved, and one of them disagrees;  "refused: ..."
//
//   tb_seam36 [name ...]      without names: every arrangement.   TB_SEAM_POINTS=<n>: points per answer (default 150)
//
// build (Windows, llvm-mingw):
//   clang++ -std=c++17 -O2 -Iinclude tools/tb/tb_seam36.cpp -o build/tb_seam36.exe -Wl,--stack,8388608
#include "geonel/exact/step_tb_tangent.hpp"
#include "geonel/exact/tb_boolean.hpp"
#include "geonel/exact/tb_any.hpp"
#include "geonel/exact/tb_step_out.hpp"
#include <fstream>
#include "geonel/exact/ops.hpp"
#include "geonel/exact/nurbs_csg.hpp"
#include <chrono>
#include <cstdio>
#include <cstring>
using namespace geonel::exact;
static Q q(long long a, long long b = 1) { return Q(BigInt(a), BigInt(b)); }
static V3 v3(Q x, Q y, Q z) { return V3(x, y, z); }
static const double PI = std::acos(-1.0);
static const V3 EX = v3(q(1), q(0), q(0)), EY = v3(q(0), q(1), q(0)), EZ = v3(q(0), q(0), q(1));
static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
typedef std::array<double, 3> P3;
static P3 d3(const V3& v) { return {v[0].toDouble(), v[1].toDouble(), v[2].toDouble()}; }
// (the three helpers below are those of tests/exact/tests_tb_boolean.cpp)
static NurbsCurve circleAt(const V3& c, const V3& e1, const V3& e2, const Q& r) {
  const long long X[9] = {1, 1, 0, -1, -1, -1, 0, 1, 1}, Y[9] = {0, 1, 1, 1, 0, -1, -1, -1, 0}, W[9] = {1, 1, 2, 2, 4, 4, 8, 8, 16};
  std::vector<V3> p; std::vector<Q> w; for (int i = 0; i < 9; ++i) { p.push_back(c + e1 * (r * q(X[i])) + e2 * (r * q(Y[i]))); w.push_back(q(W[i])); }
  std::vector<Q> k; for (int x : {0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4}) k.push_back(q(x));
  return NurbsCurve::make(2, k, p, w);
}
static int signFrom(const std::vector<BezierPatch>& S, const P3& in) {
  const tb_detail::PatchD D(S[0]); double X[3], Xu[3], Xv[3]; D.eval(0.4, 0.6, X, Xu, Xv);
  const double N[3] = {Xu[1] * Xv[2] - Xu[2] * Xv[1], Xu[2] * Xv[0] - Xu[0] * Xv[2], Xu[0] * Xv[1] - Xu[1] * Xv[0]};
  return N[0] * (X[0] - in[0]) + N[1] * (X[1] - in[1]) + N[2] * (X[2] - in[2]) > 0 ? 1 : -1;
}
static std::vector<P3> circlePts(const P3& c, const P3& e1, const P3& e2, double r, int n = 64) {
  std::vector<P3> g; for (int i = 0; i < n; ++i) { const double t = 2 * PI * i / n, cs = r * std::cos(t), sn = r * std::sin(t); g.push_back({c[0] + cs * e1[0] + sn * e2[0], c[1] + cs * e1[1] + sn * e2[1], c[2] + cs * e1[2] + sn * e2[2]}); }
  return g;
}
static TbSpecEdge closedEdge(int f0, int f1, int s0, int s1, const std::vector<P3>& g) { TbSpecEdge e; e.f0 = f0; e.f1 = f1; e.side0 = s0; e.side1 = s1; e.guide = g; return e; }
// a cylinder of radius r round the line through c along the coordinate axis `ax`, between the heights h0 and h1 from c
static TbSolid tbCylinder(const V3& c, int ax, const Q& r, const Q& h0, const Q& h1, int salt = 0) {
  const V3 E[3] = {EX, EY, EZ}; const V3 a = E[ax], e1 = E[(ax + 1) % 3], e2 = E[(ax + 2) % 3]; TbSpec sp; const double rd = r.toDouble();
  sp.surfaces.push_back(extrude(circleAt(c + a * (h0 - r), e1, e2, r), a * (h1 - h0 + r * q(2))).patches());
  sp.surfaces.push_back({tbPlane(a, dot(a, c) + h0, c, 3 * rd, 1 + salt)}); sp.surfaces.push_back({tbPlane(a, dot(a, c) + h1, c, 3 * rd, 2 + salt)});
  const int sg = signFrom(sp.surfaces[0], d3(c + a * ((h0 + h1) * q(1, 2))));
  sp.faces = {{0, sg}, {1, -1}, {2, 1}}; sp.tol = 1e-7 * rd;
  sp.edges.push_back(closedEdge(0, 1, 1, -sg, circlePts(d3(c + a * h0), d3(e1), d3(e2), rd)));
  sp.edges.push_back(closedEdge(0, 2, -1, -sg, circlePts(d3(c + a * h1), d3(e1), d3(e2), rd)));
  return tbBuild(sp);
}
static NurbsCurve halfCircle(const V3& c, const Q& r) {  // in the plane y = c.y, from the south pole to the north pole
  const long long X[5] = {0, 1, 1, 1, 0}, Z[5] = {-1, -1, 0, 1, 1}, W[5] = {1, 1, 2, 2, 4};
  std::vector<V3> p; std::vector<Q> w; for (int i = 0; i < 5; ++i) { p.push_back(c + v3(r * q(X[i]), q(0), r * q(Z[i]))); w.push_back(q(W[i])); }
  std::vector<Q> k; for (int x : {0, 0, 0, 1, 1, 2, 2, 2}) k.push_back(q(x));
  return NurbsCurve::make(2, k, p, w);
}
static TbSolid tbBall(const V3& c, const Q& r) {  // a whole ball: one face without edges
  TbSpec sp; sp.surfaces.push_back(revolve(halfCircle(c, r), c, EZ).patches());
  sp.faces = {{0, signFrom(sp.surfaces[0], d3(c))}};
  return tbBuild(sp);
}
static TbSolid tbTorus(const Q& R, const Q& r) {  // a whole torus round the z axis: one face without edges
  const V3 O = v3(q(0), q(0), q(0)); TbSpec sp; sp.surfaces.push_back(revolve(circleAt(v3(R, q(0), q(0)), EX, EZ, r), O, EZ).patches());
  const tb_detail::PatchD D(sp.surfaces[0][0]); double X[3]; D.eval(0.4, 0.6, X); const double rho = std::hypot(X[0], X[1]), Rd = R.toDouble();
  sp.faces = {{0, signFrom(sp.surfaces[0], {Rd * X[0] / rho, Rd * X[1] / rho, 0})}}; return tbBuild(sp);
}
static TbSolid box(const Q& x0, const Q& y0, const Q& z0, const Q& x1, const Q& y1, const Q& z1) { return tbBox(v3(x0, y0, z0), v3(x1, y1, z1)); }

#include <random>

static void envSet(const char* k, const char* v) {
#ifdef _WIN32
  _putenv_s(k, v ? v : "");
#else
  if (v) setenv(k, v, 1); else unsetenv(k);
#endif
}
static NurbsCurve halfEllipse(const Q& a, const Q& c) {  // in the plane y = 0, from (0, 0, -c) to (0, 0, c): the half circle of halfCircle, stretched
  const long long X[5] = {0, 1, 1, 1, 0}, Z[5] = {-1, -1, 0, 1, 1}, W[5] = {1, 1, 2, 2, 4};
  std::vector<V3> p; std::vector<Q> w; for (int i = 0; i < 5; ++i) { p.push_back(v3(a * q(X[i]), q(0), c * q(Z[i]))); w.push_back(q(W[i])); }
  std::vector<Q> k; for (int x : {0, 0, 0, 1, 1, 2, 2, 2}) k.push_back(q(x));
  return NurbsCurve::make(2, k, p, w);
}
static TbSolid wholeOf(const NurbsCurve& profile) {  // the solid of revolution of a profile from the z axis to the z axis: one face without edges
  TbSpec sp; sp.surfaces.push_back(revolve(profile, v3(q(0), q(0), q(0)), EZ).patches()); sp.faces = {{0, signFrom(sp.surfaces[0], {0, 0, 0})}}; return tbBuild(sp);
}
// a barrel: the profile is a spline of degree 2 with ONE inner knot (two parabolas that meet in (1, 0) with one tangent
// and different curvatures' derivatives: the two patches along the circle z = 0 are NOT one analytic surface)
static TbSolid tbBarrel() {
  return wholeOf(NurbsCurve::make(2, {q(0), q(0), q(0), q(1), q(2), q(2), q(2)}, {v3(q(0), q(0), q(-1)), v3(q(1), q(0), q(-1)), v3(q(1), q(0), q(1)), v3(q(0), q(0), q(1))}));
}
static TbSolid tbFrustum(const V3& c, int ax, const Q& m, const Q& t0, const Q& t1, int salt = 0) {  // (tests/exact/tests_tb_boolean.cpp)
  const V3 E[3] = {EX, EY, EZ}; const V3 a = E[ax], e1 = E[(ax + 1) % 3], e2 = E[(ax + 2) % 3]; TbSpec sp; const Q T = t1 * q(10, 7); const double rd = (m * t1).toDouble() + t1.toDouble();
  sp.surfaces.push_back(revolve(NurbsCurve::make(1, {q(0), q(0), q(1), q(1)}, {c, c + a * T + e1 * (m * T)}, {q(1), q(1)}), c, a).patches());
  const int sg = signFrom(sp.surfaces[0], d3(c + a * ((t0 + t1) * q(1, 2)))); sp.faces.push_back({0, sg}); sp.tol = 1e-7 * rd;
  if (t0.sign() > 0) { sp.surfaces.push_back({tbPlane(a, dot(a, c) + t0, c + a * t0, 3 * rd, 1 + salt)}); sp.faces.push_back({(int)sp.surfaces.size() - 1, -1});
    sp.edges.push_back(closedEdge(0, (int)sp.surfaces.size() - 1, 1, -sg, circlePts(d3(c + a * t0), d3(e1), d3(e2), (m * t0).toDouble()))); }
  sp.surfaces.push_back({tbPlane(a, dot(a, c) + t1, c + a * t1, 3 * rd, 2 + salt)}); sp.faces.push_back({(int)sp.surfaces.size() - 1, 1});
  sp.edges.push_back(closedEdge(0, (int)sp.surfaces.size() - 1, -1, -sg, circlePts(d3(c + a * t1), d3(e1), d3(e2), (m * t1).toDouble())));
  return tbBuild(sp);
}
static TbSolid readBack(const TbSolid& T) {  // written as STEP and read again: the patches are the reader's own
  const std::vector<TbRead> r = tbSolidsOfStepAny(tbWriteStep(T, "part")); if (r.size() != 1 || !r[0].ok) throw std::runtime_error("a solid written as STEP is not read again: " + (r.size() == 1 ? r[0].tb.why : std::string("not one solid"))); return r[0].solid;
}

// ---- the referee by points
static int g_points = 150;
struct Judged { int asked = 0, told = 0, wrong = 0; };
static Judged byPoints(const TbSolid& A, const TbSolid& B, const TbSolid& R, Op op, const double lo[6], const double hi[6], unsigned seed) {
  Judged j; std::mt19937 rng(seed); std::uniform_int_distribution<long long> d(1, 4095);
  for (int n = 0; n < g_points; ++n) { ++j.asked;  // (every second point in the box of the smaller solid: where the two meet)
    const double* l = n % 2 ? lo + 3 : lo; const double* h = n % 2 ? hi + 3 : hi;
    Q c[3]; for (int k = 0; k < 3; ++k) c[k] = Q::fromDouble(l[k]) + (Q::fromDouble(h[k]) - Q::fromDouble(l[k])) * q(d(rng), 4096);
    const V3 p = v3(c[0], c[1], c[2]);
    try { const int a = tbPointInSolid(A, p), b = tbPointInSolid(B, p), r = R.faces.empty() ? 0 : tbPointInSolid(R, p);
      const int want = op == Op::Union ? (a | b) : op == Op::Intersection ? (a & b) : (a & (1 - b)); ++j.told; if (r != want) ++j.wrong; }
    catch (const BoolError& e) { if (e.stage == "internal") throw; } }
  return j;
}
static bool want(int argc, char** argv, const char* name) { int names = 0; for (int i = 1; i < argc; ++i) if (argv[i][0] != '-') { ++names; if (!std::strcmp(argv[i], name)) return true; } return names == 0; }
static std::string shortWhy(const std::string& w0) { std::string w = w0; const size_t c = w.rfind("trimmed B-rep: "); if (c != std::string::npos) w = w.substr(c + 15); return w.substr(0, 90); }
static const char* const MODES[3] = {"before", "refuse", "after "};
static void setMode(int m) { envSet("GEONEL_TB_NOSEAMRUN", m == 0 ? "1" : nullptr); envSet("GEONEL_TB_NOSEAMAWAY", m == 1 ? "1" : nullptr); }
static int g_wrong[3] = {0, 0, 0}, g_right[3] = {0, 0, 0}, g_refused[3] = {0, 0, 0};
// the three Booleans of A and B in the three modes; `should`: the volumes by a formula (< 0: none)
static void three(const char* name, const char* what, const TbSolid& A, const TbSolid& B, const double should[3]) {
  std::printf("== %s: %s%c", name, what, 10);
  double lo[6] = {1e300, 1e300, 1e300, 0, 0, 0}, hi[6] = {-1e300, -1e300, -1e300, 0, 0, 0}, small = 1e300;  // (the box of both, then the box of the smaller one)
  for (const TbSolid* T : {&A, &B}) { tb_detail::Ctx C(*T); double l[3], h[3]; if (!tbb_detail::solidBox(C, l, h)) continue; for (int k = 0; k < 3; ++k) { lo[k] = std::min(lo[k], l[k]); hi[k] = std::max(hi[k], h[k]); }
    const double sz = (h[0] - l[0]) * (h[1] - l[1]) * (h[2] - l[2]); if (sz < small) { small = sz; for (int k = 0; k < 3; ++k) { lo[3 + k] = l[k]; hi[3 + k] = h[k]; } } }
  for (int k = 0; k < 6; ++k) { const double pad = 0.03125 * (hi[k] - lo[k]); lo[k] -= pad; hi[k] += pad; }
  static const char* ops[3] = {"union       ", "intersection", "difference  "};
  for (int o = 0; o < 3; ++o) { const Op op = o == 0 ? Op::Union : o == 1 ? Op::Intersection : Op::Difference;
    std::printf("   %s", ops[o]);
    for (int m = 0; m < 3; ++m) { setMode(m); const double t0 = now(); std::string out;
      try { const TbSolid R = tbBoolean(A, B, op); const double v = R.faces.empty() ? 0.0 : tbVolume(R).mean(), sec = now() - t0;
        const Judged j = byPoints(A, B, R, op, lo, hi, 20261219u + (unsigned)o);
        const bool okF = should[o] < 0 || std::fabs(v - should[o]) <= 1e-7 * std::max(1.0, std::fabs(should[o]));
        const bool ok = okF && j.wrong == 0; ++(ok ? g_right : g_wrong)[m];
        char buf[256]; std::snprintf(buf, sizeof buf, "%s (volume %.10g%s, faces %zu, points %d/%d wrong of %d told, %.1f s)", ok ? "right" : "WRONG", v, should[o] < 0 ? "" : okF ? " = formula" : " NOT the formula", R.faces.size(), j.wrong, j.asked, j.told, sec); out = buf; if (!okF) { std::snprintf(buf, sizeof buf, " [formula %.10g]", should[o]); out += buf; } }
      catch (const BoolError& e) { ++g_refused[m]; out = std::string(e.stage == "internal" ? "INTERNAL: " : "refused: ") + shortWhy(e.what()); }
      catch (const std::exception& e) { ++g_wrong[m]; out = std::string("EXCEPTION: ") + e.what(); }
      std::printf("%s%s %s: %s%c", m ? "                " : " ", "", MODES[m], out.c_str(), 10); std::fflush(stdout); }
  }
  setMode(2);
}
// the cut of T by the plane n . x = d in the three modes; `should`: the volumes of the two parts (< 0: none)
static void cutOf(const char* name, const char* what, const TbSolid& T, const V3& n, const Q& d, const double should[2]) {
  std::printf("== %s: %s%c", name, what, 10);
  for (int m = 0; m < 3; ++m) { setMode(m); const double t0 = now(); std::string out;
    try { const std::array<TbSolid, 2> P = tbCut(T, n, d); const double v0 = P[0].faces.empty() ? 0.0 : tbVolume(P[0]).mean(), v1 = P[1].faces.empty() ? 0.0 : tbVolume(P[1]).mean();
      const bool ok = (should[0] < 0 || std::fabs(v0 - should[0]) <= 1e-7) && (should[1] < 0 || std::fabs(v1 - should[1]) <= 1e-7) && std::fabs(v0 + v1 - tbVolume(T).mean()) <= 1e-7; ++(ok ? g_right : g_wrong)[m];
      char buf[256]; std::snprintf(buf, sizeof buf, "%s (volumes %.10g and %.10g, faces %zu and %zu; formula %.10g and %.10g, %.1f s)", ok ? "right" : "WRONG", v0, v1, P[0].faces.size(), P[1].faces.size(), should[0], should[1], now() - t0); out = buf; }
    catch (const BoolError& e) { ++g_refused[m]; out = std::string(e.stage == "internal" ? "INTERNAL: " : "refused: ") + shortWhy(e.what()); }
    catch (const std::exception& e) { ++g_wrong[m]; out = std::string("EXCEPTION: ") + e.what(); }
    std::printf("   cut          %s: %s%c", MODES[m], out.c_str(), 10); std::fflush(stdout); }
  setMode(2);
}
int main(int argc, char** argv) {
  geonel::exact::tbProfFromEnv(); if (const char* e = std::getenv("TB_SEAM_POINTS")) g_points = std::atoi(e);
  const Q h = q(1, 2); const double vb = 4 * PI / 3 / 8, vr = 2 * PI * PI * 0.0625, disc = PI / 4; const V3 O0 = v3(q(0), q(0), q(0));
  const double none[3] = {-1, -1, -1};
  try {
    const TbSolid ball = tbBall(O0, h), ring = tbTorus(q(1), q(1, 4));
    // ---- whole balls and tori (faces without edges), a plane of a box in the plane of a circle in which patches meet
    if (want(argc, argv, "ball-equator")) { const double s[3] = {16 + vb / 2, vb / 2, 16 - vb / 2}; three("ball-equator", "a box up to z = 0 and a whole ball of radius 1/2 round the origin (the circle z = 0 is a side of its eight patches)", box(q(-2), q(-2), q(-1), q(2), q(2), q(0)), ball, s); }
    if (want(argc, argv, "ball-equator-swapped")) { const double s[3] = {16 + vb / 2, vb / 2, vb / 2}; three("ball-equator-swapped", "the same, the ball first", ball, box(q(-2), q(-2), q(-1), q(2), q(2), q(0)), s); }
    if (want(argc, argv, "torus-equator")) { const double s[3] = {16 + vr / 2, vr / 2, 16 - vr / 2}; three("torus-equator", "a box up to z = 0 and a whole torus (R 1, r 1/4) in the plane z = 0 (the circles of radius 3/4 and 5/4 are sides of its patches)", box(q(-2), q(-2), q(-1), q(2), q(2), q(0)), ring, s); }
    if (want(argc, argv, "torus-meridian")) { const double s[3] = {16 + vr / 2, vr / 2, 16 - vr / 2}; three("torus-meridian", "a box up to x = 0 and the torus (the plane x = 0 holds two circles of the tube, sides of its patches the other way)", box(q(-2), q(-2), q(-1), q(0), q(2), q(1)), ring, s); }
    if (want(argc, argv, "ball-meridian")) { const double s[3] = {16 + vb / 2, vb / 2, 16 - vb / 2}; three("ball-meridian", "a box up to x = 0 and the ball (the plane x = 0 holds two half circles between the poles, sides of its patches)", box(q(-2), q(-2), q(-1), q(0), q(2), q(1)), ball, s); }
    if (want(argc, argv, "ball-top")) { const double s[3] = {16 + vb, 0, 16}; three("ball-top", "a box up to z = -1/2 and the ball: the plane touches the ball in its pole (no curve; nothing along a side)", box(q(-2), q(-2), q(-2), q(2), q(2), q(-1, 2)), ball, s); }
    // ---- the other solid is no box
    if (want(argc, argv, "ball-cylinder")) { const double s[3] = {PI + vb / 2, vb / 2, PI - vb / 2}; three("ball-cylinder", "a cylinder of radius 1 from z = -1 to z = 0 and the ball (the cap of the cylinder in the plane of the circle)", tbCylinder(O0, 2, q(1), q(-1), q(0)), ball, s); }
    if (want(argc, argv, "ball-ball")) { const double cap = 13 * PI / 384, v2 = 4 * PI / 3 * 125 / 512; const double s[3] = {vb + v2 - (vb / 2 + cap), vb / 2 + cap, vb / 2 - cap};
      three("ball-ball", "the ball and a ball of radius 5/8 round (0, 0, 3/8): the two spheres meet in the circle z = 0 of the first, a side of its patches (and a circle inside the patches of the second)", ball, tbBall(v3(q(0), q(0), q(3, 8)), q(5, 8)), s); }
    if (want(argc, argv, "torus-ball")) three("torus-ball", "the torus and a ball of radius 13/4 round (0, 0, 3): the sphere passes through the outer circle of the torus (a side of patches) and through a second circle inside patches", ring, tbBall(v3(q(0), q(0), q(3)), q(13, 4)), none);
    // ---- surfaces of revolution that are no spheres
    if (want(argc, argv, "ellipsoid-equator")) { const double s[3] = {32 + PI / 6, PI / 6, 32 - PI / 6}; three("ellipsoid-equator", "a box up to z = 0 and an ellipsoid of revolution (half axes 1/2, 1/2, 1): a free-form surface for the kernel; its two rows of patches are one analytic surface", box(q(-2), q(-2), q(-2), q(2), q(2), q(0)), wholeOf(halfEllipse(h, q(1))), s); }
    if (want(argc, argv, "barrel-equator")) { const double half = 11 * PI / 15; const double s[3] = {32 + half, half, 32 - half}; three("barrel-equator", "a box up to z = 0 and a barrel whose profile is a spline with a knot at z = 0: its two rows of patches are NOT one analytic surface", box(q(-2), q(-2), q(-2), q(2), q(2), q(0)), tbBarrel(), s); }
    // ---- faces with edges
    if (want(argc, argv, "cylinder-seam")) { const double s[3] = {8 + 3 * disc - disc / 2, disc / 2, 8 - disc / 2}; three("cylinder-seam", "a box up to y = 0 (z from 0 to 1) and a cylinder of radius 1/2 round the z axis from z = -1 to 2: the plane y = 0 holds two lines between its patches, and they pass through the faces", box(q(-2), q(-2), q(0), q(2), q(0), q(1)), tbCylinder(O0, 2, h, q(-1), q(2)), s); }
    if (want(argc, argv, "cylinder-seam-far")) { const double s[3] = {2 + 3 * disc, 0, 2}; three("cylinder-seam-far", "the same cylinder and a box from x = 3 to 4 up to y = 0: the plane y = 0 holds the lines, the face in it is far from them (nothing to refuse)", box(q(3), q(-2), q(0), q(4), q(0), q(1)), tbCylinder(O0, 2, h, q(-1), q(2)), s); }
    if (want(argc, argv, "cylinder-seam-inside")) { const double s[3] = {3 * disc, 1.0 / 128, 1.0 / 64 - 1.0 / 128}; three("cylinder-seam-inside", "the same cylinder and a small cube inside it, from y = -1/8 to 1/8: no plane along a line (nothing to refuse)", box(q(-1, 8), q(-1, 8), q(0), q(1, 8), q(1, 8), q(1)), tbCylinder(O0, 2, h, q(-1), q(2)), none); }
    if (want(argc, argv, "cone-seam")) { const double fr = PI / 12 * (8 - 1); const double s[3] = {-1, fr / 2, -1}; three("cone-seam", "a box up to y = 0 and a frustum round the z axis (radius = height / 2, from z = 1 to 2): the plane y = 0 holds two lines between its patches", box(q(-2), q(-2), q(1, 2), q(2), q(0), q(5, 2)), tbFrustum(O0, 2, h, q(1), q(2)), s); }
    // ---- faces of the two solids in one plane as well (tb_flush.hpp)
    if (want(argc, argv, "flush-ball")) { const TbSolid two = tbBoolean(ball, box(q(2), q(-2), q(-1), q(3), q(2), q(0)), Op::Union);
      const double s[3] = {20 + vb / 2, vb / 2, 16 - vb / 2}; three("flush-ball", "a box up to z = 0 and a solid of two parts: the ball, and a box beside the first with its top in the same plane (flush faces)", box(q(-2), q(-2), q(-1), q(2), q(2), q(0)), two, s); }
    // ---- read from STEP (the reader's own patches)
    if (want(argc, argv, "step-ball")) { const TbSolid rb = readBack(ball); std::printf("-- the ball written and read: %zu patches%c", rb.surfaces[0].size(), 10);
      { const double s[3] = {16 + vb / 2, vb / 2, 16 - vb / 2}; three("step-ball z", "a box up to z = 0 and the ball as read from STEP", box(q(-2), q(-2), q(-1), q(2), q(2), q(0)), rb, s);
        three("step-ball x", "a box up to x = 0 and the ball as read from STEP", box(q(-2), q(-2), q(-1), q(0), q(2), q(1)), rb, s); three("step-ball y", "a box up to y = 0 and the ball as read from STEP", box(q(-2), q(-2), q(-1), q(2), q(0), q(1)), rb, s); } }
    if (want(argc, argv, "step-torus")) { const TbSolid rt = readBack(ring); std::printf("-- the torus written and read: %zu patches%c", rt.surfaces[0].size(), 10);
      { const double s[3] = {16 + vr / 2, vr / 2, 16 - vr / 2}; three("step-torus z", "a box up to z = 0 and the torus as read from STEP", box(q(-2), q(-2), q(-1), q(2), q(2), q(0)), rt, s);
        three("step-torus x", "a box up to x = 0 and the torus as read from STEP", box(q(-2), q(-2), q(-1), q(0), q(2), q(1)), rt, s); three("step-torus y", "a box up to y = 0 and the torus as read from STEP", box(q(-2), q(-2), q(-1), q(2), q(0), q(1)), rt, s); } }
    // ---- the cut by a plane (tbCut)
    if (want(argc, argv, "cut-ball")) { const double s[2] = {vb / 2, vb / 2}; cutOf("cut-ball", "the ball cut by the plane z = 0", ball, EZ, q(0), s); cutOf("cut-ball x", "the ball cut by the plane x = 0", ball, EX, q(0), s); }
    if (want(argc, argv, "cut-torus")) { const double s[2] = {vr / 2, vr / 2}; cutOf("cut-torus", "the torus cut by the plane z = 0", ring, EZ, q(0), s); cutOf("cut-torus x", "the torus cut by the plane x = 0", ring, EX, q(0), s); }
    if (want(argc, argv, "cut-cylinder")) { const double s[2] = {1.5 * disc, 1.5 * disc}; cutOf("cut-cylinder", "the cylinder cut by the plane y = 0 (along two lines between its patches)", tbCylinder(O0, 2, h, q(-1), q(2)), EY, q(0), s); }
    if (want(argc, argv, "cut-barrel")) { const double s[2] = {11 * PI / 15, 11 * PI / 15}; cutOf("cut-barrel", "the barrel cut by the plane z = 0", tbBarrel(), EZ, q(0), s); }
  } catch (const std::exception& e) { std::printf("EXCEPTION while making the solids: %s%c", e.what(), 10); return 1; }
  for (int m = 0; m < 3; ++m) std::printf("%s: right %d, WRONG %d, refused %d%c", MODES[m], g_right[m], g_wrong[m], g_refused[m], 10);
  return 0;
}
