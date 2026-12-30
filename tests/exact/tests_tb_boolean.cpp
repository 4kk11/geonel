// tests_tb_boolean.cpp — the Boolean of two B-reps of trimmed faces and the point-in-solid test (tb_boolean.hpp).
// Judged by (1) closed formulas (volumes of the results, the numbers of their faces; points whose side a formula
// tells); (2) what must be refused or answered rightly (flush faces, touching faces, an edge in a face, a vertex on a
// face, one solid inside the other, apart, the same solid twice); (3) independent referees for random placements:
// the kernel's other engines for the same shapes - boolean() of mixed.hpp (boxes, cylinders, balls) and booleanMany of
// nurbs_csg.hpp (whole NURBS solids) - and the identities |A u B| + |A n B| = |A| + |B|, |A - B| + |A n B| = |A|.
// The same three for solids with tangent edges (rounded edges made by filletEdge / filletRim of ops.hpp, written to
// STEP and read by step_tb_tangent.hpp; the referee is boolean() on the rounded solids themselves), and for small
// pieces in large patches and narrow faces between straight edges (the lines across a patch that place them).
// And the same three for solids with faces in one plane (tb_flush.hpp; testFlush): boxes on boxes and side by side,
// an L and the box in its notch, cylinders with a cap in a face, plates with holes, rounded boxes - against formulas,
// the numbers of faces and boolean(); what stays refused there (a curved surface of both, three planes through one
// line, results that touch in an edge or a point); random placements with planes in common; results as operands.
// A short run (-DRANDOM_N below 12, as `make test-fast` gives) leaves out what takes minutes: see SLOW_EVERY, the
// `heavy` placements of testDegenerate and nTorus in testTangent. The full run leaves out nothing.
#include "geonel/exact/step_tb_tangent.hpp"
#include "geonel/exact/tb_boolean.hpp"
#include "geonel/exact/tb_any.hpp"
#include "geonel/exact/tb_step_out.hpp"
#include "geonel/exact/ops.hpp"
#include "geonel/exact/nurbs_csg.hpp"
#include "tb_judge.hpp"
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <random>
using namespace geonel::exact;
#ifndef RANDOM_N
#define RANDOM_N 12  // how many random placements per family (the suite's own measure; `make test-fast` and `make sanitize` give a smaller one)
#endif

static int g_fail = 0, g_checks = 0;
#define CHECK(cond) do { ++g_checks; if (!(cond)) { ++g_fail; std::printf("  FAIL %s:%d  %s\n", __FILE__, __LINE__, #cond); } } while (0)
// (2026-12-20) The referee by points (tb_judge.hpp) for the operations that no formula and no other engine judges - the
// identities alone do not see a solid, or a face without edges, put on the wrong side as a whole. The same rational
// points (random ones, and points just inside and outside the faces of both solids) asked of the operands and the result.
static TbJudge g_judge; static unsigned g_judgeSeed = 20261220u; static int g_judgedOps = 0;
static void byPoints(const TbSolid& A, const TbSolid& B, const TbSolid* U, const TbSolid* N, const TbSolid* D, const char* what, int nRandom = 6, int nNear = 10) {
  TbJudge j; try { tbJudgeOps(j, A, B, U, N, D, nRandom, nNear, ++g_judgeSeed, what); } catch (const BoolError& e) { CHECK(false); std::printf("    %s, the points: %s\n", what, e.what()); }
  CHECK(j.wrong == 0); g_judge.add(j); g_judgedOps += (U ? 1 : 0) + (N ? 1 : 0) + (D ? 1 : 0);
}
static void byPoints1(const TbSolid& A, const TbSolid& B, const TbSolid& R, Op op, const char* what, int nRandom = 6, int nNear = 10) { byPoints(A, B, op == Op::Union ? &R : nullptr, op == Op::Intersection ? &R : nullptr, op == Op::Difference ? &R : nullptr, what, nRandom, nNear); }
static void judgeEnd() { if (g_judge.asked) { std::printf("\n[the referee by points, where no formula and no other engine judged: %d operations]\n", g_judgedOps); tbJudgeReport("points", g_judge); } }
static Q q(long long a, long long b = 1) { return Q(BigInt(a), BigInt(b)); }
static V3 v3(Q x, Q y, Q z) { return V3(x, y, z); }
static bool near(double a, double b, double eps = 1e-9) { return std::fabs(a - b) <= eps * std::max(1.0, std::fabs(b)); }
static const double PI = std::acos(-1.0);
static const V3 O = v3(q(0), q(0), q(0)), EX = v3(q(1), q(0), q(0)), EY = v3(q(0), q(1), q(0)), EZ = v3(q(0), q(0), q(1));
static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
typedef std::array<double, 3> P3;
static P3 d3(const V3& v) { return {v[0].toDouble(), v[1].toDouble(), v[2].toDouble()}; }

static NurbsCurve circleAt(const V3& c, const V3& e1, const V3& e2, const Q& r) {
  const long long X[9] = {1, 1, 0, -1, -1, -1, 0, 1, 1}, Y[9] = {0, 1, 1, 1, 0, -1, -1, -1, 0}, W[9] = {1, 1, 2, 2, 4, 4, 8, 8, 16};
  std::vector<V3> p; std::vector<Q> w; for (int i = 0; i < 9; ++i) { p.push_back(c + e1 * (r * q(X[i])) + e2 * (r * q(Y[i]))); w.push_back(q(W[i])); }
  std::vector<Q> k; for (int x : {0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4}) k.push_back(q(x));
  return NurbsCurve::make(2, k, p, w);
}
static NurbsCurve halfCircle(const V3& c, const Q& r) {  // in the plane y = c.y, from the south pole to the north pole
  const long long X[5] = {0, 1, 1, 1, 0}, Z[5] = {-1, -1, 0, 1, 1}, W[5] = {1, 1, 2, 2, 4};
  std::vector<V3> p; std::vector<Q> w; for (int i = 0; i < 5; ++i) { p.push_back(c + v3(r * q(X[i]), q(0), r * q(Z[i]))); w.push_back(q(W[i])); }
  std::vector<Q> k; for (int x : {0, 0, 0, 1, 1, 2, 2, 2}) k.push_back(q(x));
  return NurbsCurve::make(2, k, p, w);
}
// +1 when the normals X_u x X_v of a closed surface point away from the point `in`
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

// ---------------------------------------------------------------- the solids, as B-reps of trimmed faces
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
// a whole ball: one face without edges
static TbSolid tbBall(const V3& c, const Q& r) {
  TbSpec sp; sp.surfaces.push_back(revolve(halfCircle(c, r), c, EZ).patches());
  sp.faces = {{0, signFrom(sp.surfaces[0], d3(c))}};
  return tbBuild(sp);
}
static TbSolid box(const Q& x0, const Q& y0, const Q& z0, const Q& x1, const Q& y1, const Q& z1) { return tbBox(v3(x0, y0, z0), v3(x1, y1, z1)); }
// the graph z = h0 + k (x^2 + y^2) over the square [-L, L]^2, as one patch of degree 2 x 2 (its normal looks up)
static BezierPatch paraboloid(const Q& L, const Q& h0, const Q& k) {
  BezierPatch P; P.du = P.dv = 2; P.u0 = P.v0 = q(0); P.u1 = P.v1 = q(1); const Q xs[3] = {-L, q(0), L}, c2[3] = {q(1), q(-1), q(1)};
  for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) P.h.push_back(toH(v3(xs[i], xs[j], h0 + k * L * L * (c2[i] + c2[j])), q(1)));
  return P;
}
// a tube of radius 1 round the z axis, closed by two domes: z = 2 - (x^2 + y^2) / 2 above, z = -2 + (x^2 + y^2) / 2 below. The volume is 7 pi / 2.
static TbSolid tbCapsule() {
  TbSpec sp;
  sp.surfaces.push_back(extrude(circleAt(v3(q(0), q(0), q(-3)), EX, EY, q(1)), EZ * q(6)).patches());
  sp.surfaces.push_back({paraboloid(q(3, 2), q(2), q(-1, 2))}); sp.surfaces.push_back({paraboloid(q(3, 2), q(-2), q(1, 2))});
  sp.faces = {{0, 1}, {1, 1}, {2, -1}};
  sp.edges.push_back(closedEdge(0, 1, -1, -1, circlePts({0, 0, 1.5}, {1, 0, 0}, {0, 1, 0}, 1)));
  sp.edges.push_back(closedEdge(0, 2, 1, -1, circlePts({0, 0, -1.5}, {1, 0, 0}, {0, 1, 0}, 1)));
  return tbBuild(sp);
}
// the part of the torus (R = 2, r = 1/2, round the z axis) between the half planes through the axis along (2, 1, 0) and along (1, 2, 0)
static const double TORUS_ANGLE = std::atan2(3.0, 4.0);
static TbSolid tbTorusSector() {
  TbSpec sp; const double s5 = std::sqrt(5.0);
  sp.surfaces.push_back(revolve(circleAt(v3(q(2), q(0), q(0)), EX, EZ, q(1, 2)), O, EZ).patches());
  sp.surfaces.push_back({tbPlane(v3(q(1), q(-2), q(0)), q(0), O, 4, 1)}); sp.surfaces.push_back({tbPlane(v3(q(2), q(-1), q(0)), q(0), O, 4, 2)});
  int sg; { const tb_detail::PatchD D(sp.surfaces[0][0]); double X[3]; D.eval(0.4, 0.6, X); const double rho = std::hypot(X[0], X[1]); sg = signFrom(sp.surfaces[0], {2 * X[0] / rho, 2 * X[1] / rho, 0}); }
  sp.faces = {{0, sg}, {1, 1}, {2, -1}};
  sp.edges.push_back(closedEdge(0, 1, -1, -sg, circlePts({4 / s5, 2 / s5, 0}, {2 / s5, 1 / s5, 0}, {0, 0, 1}, 0.5)));
  sp.edges.push_back(closedEdge(0, 2, 1, -sg, circlePts({2 / s5, 4 / s5, 0}, {1 / s5, 2 / s5, 0}, {0, 0, 1}, 0.5)));
  return tbBuild(sp);
}
// A block with a free-form top: [0, 2] x [0, 2] in x and y, from z = 0 up to a bicubic patch that is the graph of a
// polynomial over [-1, 3]^2 (x and y linear in the parameters). Five planes, one patch, twelve edges, eight vertices.
static const long long BUMP_Z[4][4] = {{9, 14, 8, 11}, {13, 7, 16, 9}, {8, 15, 6, 14}, {12, 9, 13, 8}};  // the heights of the control points, in eighths
static BezierPatch bumpPatch() {
  BezierPatch P; P.du = P.dv = 3; P.u0 = P.v0 = q(0); P.u1 = P.v1 = q(1);
  for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) P.h.push_back(toH(v3(q(-1) + q(4 * i, 3), q(-1) + q(4 * j, 3), q(BUMP_Z[i][j], 8)), q(1)));
  return P;
}
static double bumpZ(double x, double y) { const tb_detail::PatchD D(bumpPatch()); double X[3]; D.eval((x + 1) / 4, (y + 1) / 4, X); return X[2]; }
// the volume under the patch over [x0, x1] x [y0, y1] (Gauss-Legendre: exact for this polynomial up to rounding)
static double bumpVolume(double x0, double x1, double y0, double y1) {
  double s = 0; for (const auto& gx : tb_detail::gauss16()) for (const auto& gy : tb_detail::gauss16()) s += gx.second * gy.second * bumpZ(x0 + (x1 - x0) * gx.first, y0 + (y1 - y0) * gy.first);
  return s * (x1 - x0) * (y1 - y0);
}
static TbSolid tbBump() {
  TbSpec sp; const V3 mid = v3(q(1), q(1), q(1, 2));
  // faces: 0 x = 0, 1 x = 2, 2 y = 0, 3 y = 2, 4 z = 0, 5 the patch
  sp.surfaces.push_back({tbPlane(EX, q(0), mid, 5, 1)}); sp.surfaces.push_back({tbPlane(EX, q(2), mid, 5, 2)}); sp.surfaces.push_back({tbPlane(EY, q(0), mid, 5, 3)}); sp.surfaces.push_back({tbPlane(EY, q(2), mid, 5, 4)});
  sp.surfaces.push_back({tbPlane(EZ, q(0), mid, 5, 5)}); sp.surfaces.push_back({bumpPatch()});
  sp.faces = {{0, -1}, {1, 1}, {2, -1}, {3, 1}, {4, -1}, {5, 1}};
  for (int v = 0; v < 8; ++v) { const double x = (v & 1) ? 2 : 0, y = (v & 2) ? 2 : 0; sp.verts.push_back({x, y, (v & 4) ? bumpZ(x, y) : 0.0}); }
  auto edge = [&](int f0, int f1, int s0, int s1, int v0, int v1, const std::function<P3(double)>& at) { TbSpecEdge e; e.f0 = f0; e.f1 = f1; e.side0 = s0; e.side1 = s1; e.v0 = v0; e.v1 = v1; for (int i = 0; i <= 16; ++i) e.guide.push_back(at(i / 16.0)); sp.edges.push_back(e); };
  for (int hx = 0; hx < 2; ++hx) for (int hy = 0; hy < 2; ++hy) { const double x = 2 * hx, y = 2 * hy; edge(hx, 2 + hy, hy ? -1 : 1, hx ? -1 : 1, hx | (hy << 1), hx | (hy << 1) | 4, [=](double t) { return P3{x, y, t * bumpZ(x, y)}; }); }  // the four upright edges
  for (int h = 0; h < 2; ++h) { const double c = 2 * h;
    edge(h, 4, 1, h ? -1 : 1, h, h | 2, [=](double t) { return P3{c, 2 * t, 0}; });                      // x = c, z = 0
    edge(2 + h, 4, 1, h ? -1 : 1, h << 1, (h << 1) | 1, [=](double t) { return P3{2 * t, c, 0}; });      // y = c, z = 0
    edge(h, 5, -1, h ? -1 : 1, h | 4, h | 6, [=](double t) { return P3{c, 2 * t, bumpZ(c, 2 * t)}; });   // x = c, on the patch (the face x = c lies below the patch: against its normal)
    edge(2 + h, 5, -1, h ? -1 : 1, (h << 1) | 4, (h << 1) | 5, [=](double t) { return P3{2 * t, c, bumpZ(2 * t, c)}; });
  }
  return tbBuild(sp);
}

// ---------------------------------------------------------------- helpers
static bool refused(const std::function<void()>& f, const char* what, std::string* why = nullptr) {
  try { f(); } catch (const BoolError& e) { if (why) *why = e.what(); if (e.stage == "internal") std::printf("    %s: %s\n", what, e.what()); return e.stage == "unsupported" || e.stage == "input"; }
  std::printf("    %s: not refused\n", what); return false;
}
static double vol(const TbSolid& T) { return T.faces.empty() ? 0 : tbVolume(T).mean(); }
struct Three { TbSolid u, n, d; double vu = 0, vn = 0, vd = 0; };
static Three three(const TbSolid& A, const TbSolid& B) {
  Three r; r.u = tbBoolean(A, B, Op::Union); r.n = tbBoolean(A, B, Op::Intersection); r.d = tbBoolean(A, B, Op::Difference);
  r.vu = vol(r.u); r.vn = vol(r.n); r.vd = vol(r.d); return r;
}
static void show(const char* name, const Three& r, double expectN, double va, double vb) {
  std::printf("  %-36s n: faces %zu edges %zu vertices %zu volume %.12g (formula %.12g, off by %.1e); u %.12g; d %.12g; identities %.1e %.1e\n", name, tbCounts(r.n).faces, tbCounts(r.n).edges, tbCounts(r.n).vertices,
              r.vn, expectN, r.vn - expectN, r.vu, r.vd, r.vu + r.vn - va - vb, r.vd + r.vn - va);
}
// the identities, and the volume of the intersection against a formula
static void judge(const char* name, const TbSolid& A, const TbSolid& B, double expectN, double eps = 1e-9) {
  const double t0 = now(); const double va = vol(A), vb = vol(B); const Three r = three(A, B);
  show(name, r, expectN, va, vb);
  CHECK(near(r.vn, expectN, eps)); CHECK(near(r.vu + r.vn, va + vb, eps)); CHECK(near(r.vd + r.vn, va, eps));
  for (const TbSolid* T : {&r.u, &r.n, &r.d}) if (!T->faces.empty()) CHECK(tbVolume(*T).spread() < 1e-8 * std::max(1.0, va + vb));
  std::printf("    (%.1f s)\n", now() - t0);
}
// the points of a grid, each asked of the solid and of a formula (sd(x, y, z) < 0 inside, > 0 outside; near 0: not asked)
static void grid(const char* name, const TbSolid& T, const double lo[3], const double hi[3], int n, const std::function<double(double, double, double)>& sd, int every = 1) {
  int in = 0, out = 0, wrong = 0, refusedN = 0; const double t0 = now(); std::string why;
  for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) for (int k = 0; k < n; ++k) {
    if (every > 1 && ((i * n + j) * n + k) % every) continue;  // (a short run: one point in `every`)
    // (points with denominators that no face, edge or seam of the solids here has)
    const Q x = Q::fromDouble(lo[0]) + (Q::fromDouble(hi[0]) - Q::fromDouble(lo[0])) * q(97 * i + 13, 97 * n), y = Q::fromDouble(lo[1]) + (Q::fromDouble(hi[1]) - Q::fromDouble(lo[1])) * q(89 * j + 31, 89 * n), z = Q::fromDouble(lo[2]) + (Q::fromDouble(hi[2]) - Q::fromDouble(lo[2])) * q(83 * k + 29, 83 * n);
    const double s = sd(x.toDouble(), y.toDouble(), z.toDouble()); if (std::fabs(s) < 1e-6) continue;
    int got = -1; try { got = tbPointInSolid(T, v3(x, y, z)); } catch (const BoolError& e) { if (e.stage == "internal") { CHECK(false); std::printf("    %s\n", e.what()); } ++refusedN; why = e.what(); continue; }
    if (got != (s < 0 ? 1 : 0)) { ++wrong; std::printf("    wrong at (%g, %g, %g): %d, the formula says %g\n", x.toDouble(), y.toDouble(), z.toDouble(), got, s); }
    ++(got ? in : out);
  }
  std::printf("  %-28s %d points inside, %d outside, %d wrong, %d refused  (%.1f s)%s%s\n", name, in, out, wrong, refusedN, now() - t0, refusedN ? "  last: " : "", refusedN ? why.c_str() : "");
  CHECK(wrong == 0); CHECK(in > 0 && out > 0); CHECK(refusedN * 20 <= in + out);
}
static double simpson(const std::function<double(double)>& f, double a, double b, int n = 20000) { double s = 0; for (int i = 0; i <= n; ++i) s += f(a + (b - a) * i / n) * (i == 0 || i == n ? 1 : i % 2 ? 4 : 2); return s * (b - a) / n / 3; }
// the area of the part z < h of a disc of radius r round z = 0
static double discBelow(double r, double h) { return PI * r * r - (r * r * std::acos(h / r) - h * std::sqrt(r * r - h * h)); }

// ---------------------------------------------------------------- 1. known solutions
static void testKnown() {
  std::printf("[known solutions: the volumes against closed formulas, the faces counted]\n");
  { // two boxes: the common part is the box [1, 2] x [1, 3] x [1, 7/2]
    const TbSolid A = box(q(0), q(0), q(0), q(2), q(3), q(5)), B = box(q(1), q(1), q(1), q(4), q(5), q(7, 2));
    judge("box, box", A, B, 5); const Three r = three(A, B);
    CHECK(tbCounts(r.n).faces == 6 && tbCounts(r.n).edges == 12 && tbCounts(r.n).vertices == 8); CHECK(tbCounts(r.u).faces == 12 && tbCounts(r.u).edges == 30 && tbCounts(r.u).vertices == 20); CHECK(tbCounts(r.d).faces == 10 && tbCounts(r.d).edges == 24 && tbCounts(r.d).vertices == 16);
    // (results as operands, with a third box C: |(A u B) n C| = |A n C| + |B n C| - |(A n B) n C|, and the identities for A u B and C, A - B and C)
    const TbSolid C = box(q(1, 2), q(1, 2), q(3, 2), q(3), q(4), q(9, 2));
    const double abc = vol(tbBoolean(r.n, C, Op::Intersection)), ac = vol(tbBoolean(A, C, Op::Intersection)), bc = vol(tbBoolean(B, C, Op::Intersection));
    const Three s = three(r.u, C), t = three(r.d, C);
    std::printf("  box, box, box                        |(A u B) n C| %.12g, by inclusion and exclusion %.12g; |A n B n C| %.12g\n", s.vn, ac + bc - abc, abc);
    CHECK(near(abc, 4)); CHECK(near(s.vn, ac + bc - abc)); CHECK(near(s.vu + s.vn, r.vu + vol(C))); CHECK(near(s.vd + s.vn, r.vu)); CHECK(near(t.vn, ac - abc)); CHECK(near(t.vu + t.vn, r.vd + vol(C)));
  }
  { // a box through a cylinder: the segment x > 1/3 of the unit disc, one high
    const TbSolid A = tbCylinder(O, 2, q(1), q(0), q(2)), B = box(q(1, 3), q(-3), q(1, 2), q(3), q(3), q(3, 2));
    const double seg = std::acos(1.0 / 3) - (1.0 / 3) * std::sqrt(1 - 1.0 / 9);
    judge("cylinder, box", A, B, seg); const Three r = three(A, B); CHECK(tbCounts(r.n).faces == 4 && tbCounts(r.n).edges == 6 && tbCounts(r.n).vertices == 4);
  }
  { // two balls of radius 1, their centres d apart: the lens pi (4 r + d) (2 r - d)^2 / 12
    const TbSolid A = tbBall(O, q(1)), B = tbBall(v3(q(3, 5), q(1, 7), q(4, 5)), q(1)); const double d = std::sqrt(1 + 1.0 / 49);
    judge("ball, ball (a lens)", A, B, PI * (4 + d) * (2 - d) * (2 - d) / 12); const Three r = three(A, B); CHECK(tbCounts(r.n).faces == 2 && tbCounts(r.n).edges == 1 && tbCounts(r.n).vertices == 0);
  }
  { // two cylinders at right angles, radii 1 and 1/2, their axes 1/7 apart: the integral of 4 sqrt(1 - (1/7 + t)^2) sqrt(1/4 - t^2) over |t| < 1/2
    const TbSolid A = tbCylinder(v3(q(0), q(0), q(-2)), 2, q(1), q(0), q(4)), B = tbCylinder(v3(q(-3), q(1, 7), q(1, 9)), 0, q(1, 2), q(0), q(6), 2);
    const double ref = simpson([](double th) { const double t = 0.5 * std::sin(th), y = 1.0 / 7 + t; return 4 * std::sqrt(1 - y * y) * 0.5 * std::cos(th) * 0.5 * std::cos(th); }, -PI / 2, PI / 2);
    judge("cylinder, cylinder (right angle)", A, B, ref); const Three r = three(A, B); CHECK(tbCounts(r.n).faces == 3 && tbCounts(r.n).edges == 2 && tbCounts(r.n).vertices == 0);  // (the narrow tube, one face of two rings; the two pieces of the wide tube, where the narrow one goes in and where it comes out: a face each since 2026-12-19 - one face of two outer rings before)
  }
  { // the piece of a torus and a box that holds the part z < 1/8 of it
    const TbSolid A = tbTorusSector(), B = box(q(-1), q(-1), q(-3), q(4), q(4), q(1, 8));
    judge("piece of a torus, box", A, B, TORUS_ANGLE * 2 * discBelow(0.5, 0.125)); const Three r = three(A, B); CHECK(tbCounts(r.n).faces == 4 && tbCounts(r.n).vertices == 4);
  }
  { // a solid with free-form faces and a box: the tube with two domes above z = 7/4; the block with a bicubic top and a box across it
    const TbSolid A = tbCapsule(), B = box(q(-3), q(-3), q(7, 4), q(3), q(3), q(4));
    judge("tube with two domes, box", A, B, PI / 16); const Three r = three(A, B); CHECK(tbCounts(r.n).faces == 2 && tbCounts(r.n).edges == 1);
    const TbSolid C = tbBump(); CHECK(near(vol(C), bumpVolume(0, 2, 0, 2))); CHECK(tbCounts(C).faces == 6 && tbCounts(C).edges == 12 && tbCounts(C).vertices == 8);
    const TbSolid D = box(q(1, 2), q(-1, 2), q(-1, 3), q(3, 2), q(5, 4), q(3));  // through the top, the bottom and the side y = 0
    judge("block with a bicubic top, box", C, D, bumpVolume(0.5, 1.5, 0, 1.25)); const Three r2 = three(C, D); CHECK(tbCounts(r2.n).faces == 6 && tbCounts(r2.n).edges == 12 && tbCounts(r2.n).vertices == 8);
    const TbSolid E = box(q(1, 2), q(1, 3), q(1, 4), q(3, 2), q(5, 4), q(3));  // through the top only
    judge("block with a bicubic top, box (2)", C, E, bumpVolume(0.5, 1.5, 1.0 / 3, 1.25) - 0.25 * (1.25 - 1.0 / 3));
  }
}

// ---------------------------------------------------------------- 1b. points
// (the two slow solids - 0.8 s a point: all 125 points of the grid in the full run, one in four in a short one)
static const int SLOW_EVERY = RANDOM_N >= 12 ? 1 : 4;
static void testPoints() {
  std::printf("[points: inside or outside, against a formula, on a grid]\n");
  { const TbSolid T = box(q(0), q(0), q(0), q(2), q(3), q(5)); const double lo[3] = {-1, -1, -1}, hi[3] = {3, 4, 6};
    grid("box", T, lo, hi, 6, [](double x, double y, double z) { return std::max(std::max(std::fabs(x - 1) - 1, std::fabs(y - 1.5) - 1.5), std::fabs(z - 2.5) - 2.5); }); }
  { const TbSolid T = tbCylinder(O, 2, q(1), q(0), q(2)); const double lo[3] = {-1.5, -1.5, -0.5}, hi[3] = {1.5, 1.5, 2.5};
    grid("cylinder", T, lo, hi, 5, [](double x, double y, double z) { return std::max(std::hypot(x, y) - 1, std::fabs(z - 1) - 1); }, RANDOM_N >= 12 ? 1 : 2); }
  { const TbSolid T = tbBall(v3(q(1, 3), q(0), q(1, 5)), q(1)); const double lo[3] = {-1, -1.3, -1}, hi[3] = {1.6, 1.3, 1.4};
    grid("ball", T, lo, hi, 5, [](double x, double y, double z) { return std::sqrt((x - 1.0 / 3) * (x - 1.0 / 3) + y * y + (z - 0.2) * (z - 0.2)) - 1; }, RANDOM_N >= 12 ? 1 : 2); }
  { const TbSolid T = tbTorusSector(); const double lo[3] = {0.5, 0.5, -0.7}, hi[3] = {2.6, 2.6, 0.7};
    grid("piece of a torus", T, lo, hi, 5, [](double x, double y, double z) { return std::max(std::hypot(std::hypot(x, y) - 2, z) - 0.5, std::max(x - 2 * y, y - 2 * x) / std::sqrt(5.0)); }, SLOW_EVERY); }
  { const TbSolid T = tbCapsule(); const double lo[3] = {-1.3, -1.3, -2.3}, hi[3] = {1.3, 1.3, 2.3};
    grid("tube with two domes", T, lo, hi, 5, [](double x, double y, double z) { const double r2 = x * x + y * y; return std::max(std::sqrt(r2) - 1, std::max(z - (2 - r2 / 2), (-2 + r2 / 2) - z)); }, SLOW_EVERY); }
  { const TbSolid T = tbBump(); const double lo[3] = {-0.5, -0.5, -0.5}, hi[3] = {2.5, 2.5, 2.5};
    grid("block with a bicubic top", T, lo, hi, 5, [](double x, double y, double z) { return std::max(std::max(std::fabs(x - 1) - 1, std::fabs(y - 1) - 1), std::max(-z, z - bumpZ(std::min(3.0, std::max(-1.0, x)), std::min(3.0, std::max(-1.0, y))))); }, RANDOM_N >= 12 ? 1 : 2); }
  // a point on the boundary is refused, never answered
  { const TbSolid T = box(q(0), q(0), q(0), q(2), q(3), q(5)); std::string why;
    CHECK(refused([&] { tbPointInSolid(T, v3(q(2), q(1), q(1))); }, "a point on a face", &why)); std::printf("  a point on a face: %s\n", why.c_str());
    CHECK(refused([&] { tbPointInSolid(T, v3(q(2), q(3), q(1))); }, "a point on an edge")); CHECK(refused([&] { tbPointInSolid(T, v3(q(0), q(0), q(0))); }, "a point in a vertex"));
    CHECK(tbPointInSolid(T, v3(q(2) - q(1, 1000000), q(1), q(1))) == 1 && tbPointInSolid(T, v3(q(2) + q(1, 1000000), q(1), q(1))) == 0); }
}

// ---------------------------------------------------------------- 2. degenerate placements: refused, or answered rightly
// Both orders, three operations: the volume given, or refused where it is negative (the result is not a solid).
// (For the placements with a plane that touches a cylinder along a line, refused as a whole until 2026-12-11: section 20.)
static void givenOrRefused(const char* name, const TbSolid& A, const TbSolid& B, double eu, double en, double edab, double edba) {
  const double e[6] = {eu, en, edab, eu, en, edba}; const Op ops[3] = {Op::Union, Op::Intersection, Op::Difference}; bool ok = true; std::string line;
  for (int k = 0; k < 6; ++k) { const bool ab = k < 3; char buf[64];
    try { const double v = vol(tbBoolean(ab ? A : B, ab ? B : A, ops[k % 3])); std::snprintf(buf, sizeof buf, " %.9g", v); line += buf;
      if (e[k] < 0 || !near(v, e[k])) { ok = false; std::printf("    %s, %s, operation %d: %.15g, expected %s%c", name, ab ? "A B" : "B A", k % 3, v, e[k] < 0 ? "a refusal" : std::to_string(e[k]).c_str(), 10); } }
    catch (const BoolError& er) { line += " refused"; if (e[k] >= 0 || er.stage != "unsupported") { ok = false; std::printf("    %s, %s, operation %d: %s%c", name, ab ? "A B" : "B A", k % 3, er.what(), 10); } } }
  CHECK(ok); std::printf("  %-44s u n d, then the other order:%s%c", name, line.c_str(), 10);
}
static void testDegenerate() {
  std::printf("[degenerate placements: flush, touching, an edge in a face, a vertex on a face, edges that meet, inside, apart, the same solid]\n");
  std::string why; const double t0 = now();
  // refused for all three operations (and both orders; a short run: A u B and B n A only, and a placement that takes a minute an operation not at all)
  auto all = [&](const char* name, const TbSolid& A, const TbSolid& B, bool heavy = false) {
    if (heavy && RANDOM_N < 12) { std::printf("  %-44s (left out of a short run: a minute an operation)\n", name); return; }
    bool ok = true; const double t1 = now();
    if (RANDOM_N >= 12) { for (Op op : {Op::Union, Op::Intersection, Op::Difference}) { ok = refused([&] { tbBoolean(A, B, op); }, name, &why) && ok; ok = refused([&] { tbBoolean(B, A, op); }, name) && ok; } }
    else { ok = refused([&] { tbBoolean(A, B, Op::Union); }, name, &why) && ok; ok = refused([&] { tbBoolean(B, A, Op::Intersection); }, name) && ok; }
    CHECK(ok); std::printf("  %-44s %s", name, why.c_str()); if (now() - t1 > 5) std::printf("  (%.1f s)", now() - t1); std::printf("\n");
  };
  const TbSolid cube = box(q(0), q(0), q(0), q(2), q(2), q(2)), cyl = tbCylinder(O, 2, q(1), q(-1), q(1)), ball = tbBall(O, q(1));
  // (flush faces, two cylinders on one tube: solved since tests 8 - "two cylinders on one tube, overlapping")
  all("the same solid twice (balls)", ball, tbBall(O, q(1)));
  all("touching: a ball on a face of a box", box(q(-2), q(-2), q(-3), q(2), q(2), q(-1)), ball);
  all("touching: two balls", ball, tbBall(v3(q(4, 7), q(6, 7), q(12, 7)), q(1)), true);  // (the centres 2 apart: they touch in (2/7, 3/7, 6/7))
  // (the two together touch along a line - not a solid, refused; they have no volume in common, and either without the other is itself: since 2026-12-11)
  givenOrRefused("touching: a cylinder along a face of a box", cyl, box(q(1), q(-2), q(-1, 2), q(3), q(2), q(1, 2)), -1, 0, 2 * PI, 8);
  all("an edge of a box in the tube of a cylinder", cyl, box(q(3, 5), q(4, 5), q(-1, 2), q(2), q(2), q(1, 2)));
  // (the two together touch in a point - not a solid, refused; they have no volume in common, and either without the
  //  other is itself: since 2026-12-20, when the point of the ball in the vertex of the box became one exact point -
  //  tb_flush.hpp, lateCorner. Until then all six were refused.)
  givenOrRefused("a vertex of a box on a ball", ball, box(q(2, 7), q(3, 7), q(6, 7), q(2), q(2), q(2)), -1, 0, 4 * PI / 3, 1056.0 / 343);
  all("the rims of two cylinders through one point", cyl, tbCylinder(v3(q(3, 5), q(1, 2), q(3, 5)), 0, q(1, 2), q(0), q(3), 2));  // ((3/5, 4/5, 1) on both rims)
  // one inside the other, and apart: answered
  { const TbSolid in = box(q(1, 3), q(1, 2), q(1, 4), q(1), q(3, 2), q(5, 4)); const Three r = three(cube, in), s = three(in, cube);
    std::printf("  a box inside a box                           u %.12g n %.12g d %.12g; the other way round: u %.12g n %.12g d %.12g\n", r.vu, r.vn, r.vd, s.vu, s.vn, s.vd);
    CHECK(near(r.vu, 8) && near(r.vn, 2.0 / 3) && near(r.vd, 8 - 2.0 / 3)); CHECK(near(s.vu, 8) && near(s.vn, 2.0 / 3) && s.d.faces.empty());
    CHECK(tbCounts(r.u).faces == 6 && tbCounts(r.n).faces == 6 && tbCounts(r.d).faces == 12); }
  { const TbSolid in = tbBall(v3(q(1), q(1, 1), q(9, 10)), q(2, 3)); const Three r = three(cube, in), s = three(in, cube); const double vb = 4 * PI * 8 / 81;
    std::printf("  a ball inside a box                          u %.12g n %.12g d %.12g\n", r.vu, r.vn, r.vd);
    CHECK(near(r.vu, 8) && near(r.vn, vb) && near(r.vd, 8 - vb)); CHECK(near(s.vu, 8) && near(s.vn, vb) && s.d.faces.empty()); CHECK(tbCounts(r.d).faces == 7 && tbCounts(r.n).faces == 1); }
  { const TbSolid out = tbBall(v3(q(1), q(1), q(1)), q(9, 5)); const Three r = three(cube, out); const double vb = 4 * PI * 729 / 375;  // (the box inside the ball: its corners at sqrt 3 < 9/5)
    std::printf("  a box inside a ball                          u %.12g n %.12g d %.12g\n", r.vu, r.vn, r.vd); CHECK(near(r.vu, vb) && near(r.vn, 8) && r.d.faces.empty()); }
  { const TbSolid far_ = tbCylinder(v3(q(5), q(1, 3), q(1, 4)), 1, q(1), q(0), q(2)); const Three r = three(cube, far_), s = three(far_, cube);
    std::printf("  a box and a cylinder apart                   u %.12g n %.12g d %.12g\n", r.vu, r.vn, r.vd);
    CHECK(near(r.vu, 8 + 2 * PI) && r.n.faces.empty() && near(r.vd, 8)); CHECK(near(s.vu, 8 + 2 * PI) && s.n.faces.empty() && near(s.vd, 2 * PI)); CHECK(tbCounts(r.u).faces == 9); }
  { // apart, but the boxes of their patches meet (a ball in the hollow corner between a box and nothing: next to a corner of the cube)
    const TbSolid nearBall = tbBall(v3(q(13, 5), q(13, 5), q(13, 5)), q(1)); const Three r = three(cube, nearBall);  // (the corner (2, 2, 2) is at 3 sqrt 3 / 5 > 1 from its centre)
    CHECK(near(r.vu, 8 + 4 * PI / 3) && r.n.faces.empty() && near(r.vd, 8)); }
  std::printf("  (%.1f s)\n", now() - t0);
}

// ---------------------------------------------------------------- 3. independent referees
static NurbsSolid nBall(const V3& c, const Q& r) { return solidOfRevolution(halfCircle(c, r), c, EZ); }
struct Tally { int solved = 0, refusedN = 0, refereeRefused = 0, notAsked = 0; double worst = 0, worstId = 0, secHere = 0, secRef = 0; std::map<std::string, int> why; };
static void report(const char* name, const Tally& t, double sec) {
  std::printf("  %-34s %d operations solved by both, %d refused here, %d by the referee; the worst difference to the referee %.1e (relative), the worst identity %.1e  (%.1f s)\n", name, t.solved, t.refusedN, t.refereeRefused, t.worst, t.worstId, sec);
  for (const auto& kv : t.why) std::printf("      refused x%d: %s\n", kv.second, kv.first.c_str());
  if (t.notAsked) std::printf("      (%d of them by the identities alone: the referee was not asked)%c", t.notAsked, 10);
  if (t.secHere + t.secRef > 10) std::printf("      (of the time: %.1f s here, %.1f s the referee)\n", t.secHere, t.secRef);
  std::fflush(stdout);
}
// A and B three ways here, and the same three by the kernel's exact engine for analytic solids (boolean() of mixed.hpp)
static void against(Tally& t, const TbSolid& A, const TbSolid& B, const MixedSolid& mA, const MixedSolid& mB, const char* what, bool referee = true) {
  double v[3] = {0, 0, 0}; bool ok = true; TbSolid R[3];
  const Op ops[3] = {Op::Union, Op::Intersection, Op::Difference};
  for (int k = 0; k < 3 && ok; ++k) {
    const double t0 = now();
    try { R[k] = tbBoolean(A, B, ops[k]); v[k] = vol(R[k]); } catch (const BoolError& e) { if (e.stage == "internal") { CHECK(false); std::printf("    %s: %s\n", what, e.what()); } ++t.refusedN; ++t.why[e.what()]; ok = false; }
    if (now() - t0 > 20) { std::printf("    (slow: %s, operation %d: %.1f s)%c", what, k, now() - t0, 10); std::fflush(stdout); }
    t.secHere += now() - t0;
  }
  if (!ok) return;
  const double va = vol(A), vb = vol(B), scale = std::max(va, vb);
  const double id1 = std::fabs(v[0] + v[1] - va - vb) / scale, id2 = std::fabs(v[2] + v[1] - va) / scale; t.worstId = std::max(t.worstId, std::max(id1, id2));
  CHECK(id1 < 1e-9 && id2 < 1e-9); if (!(id1 < 1e-9 && id2 < 1e-9)) std::printf("    %s: identities off by %.3g %.3g\n", what, id1, id2);
  if (!referee) { byPoints(A, B, &R[0], &R[1], &R[2], what); t.solved += 3; t.notAsked += 3; return; }  // (the identities, and points)
  for (int k = 0; k < 3; ++k) {
    double ref; const double t1 = now(); try { ref = volume(boolean(mA, mB, ops[k])); } catch (const std::exception&) { ++t.refereeRefused; t.secRef += now() - t1; byPoints1(A, B, R[k], ops[k], what); continue; }
    t.secRef += now() - t1;
    const double d = std::fabs(v[k] - ref) / scale; t.worst = std::max(t.worst, d); ++t.solved;
    CHECK(d < 1e-9); if (!(d < 1e-9)) std::printf("    %s, operation %d: here %.15g, the referee %.15g (relative difference %.3g)\n", what, k, v[k], ref, d);
  }
}
static void testReferees() {
  std::printf("[independent referees: boolean() of mixed.hpp, booleanMany of nurbs_csg.hpp, the identities]\n");
  std::mt19937 rng(20261208); auto ri = [&](int lo, int hi) { return (int)(rng() % (unsigned)(hi - lo + 1)) + lo; };
  auto rq = [&](int lo, int hi, int den) { return q(ri(lo, hi), den); };
  const V3 E[3] = {EX, EY, EZ}; double t0 = now(); char what[200];
  { // two boxes
    Tally t;
    for (int it = 0; it < 2 * RANDOM_N; ++it) {
      Q a[6], b[6]; for (int k = 0; k < 3; ++k) { a[k] = rq(-60, 20, 97); a[k + 3] = a[k] + rq(40, 160, 89); b[k] = rq(-40, 60, 83); b[k + 3] = b[k] + rq(30, 150, 79); }
      std::snprintf(what, sizeof what, "boxes %d", it);
      against(t, box(a[0], a[1], a[2], a[3], a[4], a[5]), box(b[0], b[1], b[2], b[3], b[4], b[5]), toMixed(makeBox(a[0], a[1], a[2], a[3], a[4], a[5])), toMixed(makeBox(b[0], b[1], b[2], b[3], b[4], b[5])), what);
    }
    report("box, box", t, now() - t0); CHECK(t.solved >= 3 * RANDOM_N); t0 = now();
  }
  { // a box and a cylinder along one of the three axes
    Tally t;
    for (int it = 0; it < 2 * RANDOM_N; ++it) {
      Q a[6]; for (int k = 0; k < 3; ++k) { a[k] = rq(-90, 10, 97); a[k + 3] = a[k] + rq(50, 200, 89); }
      const int ax = ri(0, 2); const V3 c = v3(rq(-40, 60, 83), rq(-40, 60, 79), rq(-40, 60, 73)); const Q r = rq(20, 90, 71), h0 = rq(-80, -10, 67), h1 = rq(10, 90, 61);
      std::snprintf(what, sizeof what, "box and cylinder %d", it);
      against(t, box(a[0], a[1], a[2], a[3], a[4], a[5]), tbCylinder(c, ax, r, h0, h1), toMixed(makeBox(a[0], a[1], a[2], a[3], a[4], a[5])), toMixed(CylinderSolid{Cylinder{c, E[ax], r * r}, h0, h1}), what);
    }
    report("box, cylinder", t, now() - t0); CHECK(t.solved >= 3 * RANDOM_N); t0 = now();
  }
  { // a ball and a box; a ball and a cylinder; two balls
    Tally tb, tc, ts;
    for (int it = 0; it < RANDOM_N; ++it) {
      const V3 c = v3(rq(-30, 30, 97), rq(-30, 30, 89), rq(-30, 30, 83)); const Q r = rq(50, 110, 79);
      Q a[6]; for (int k = 0; k < 3; ++k) { a[k] = rq(-90, 10, 97); a[k + 3] = a[k] + rq(50, 200, 89); }
      std::snprintf(what, sizeof what, "ball and box %d", it);
      against(tb, tbBall(c, r), box(a[0], a[1], a[2], a[3], a[4], a[5]), toMixed(BallSolid{Sphere{c, r * r}}), toMixed(makeBox(a[0], a[1], a[2], a[3], a[4], a[5])), what);
      const int ax = ri(0, 2); const V3 c2 = v3(rq(-40, 60, 83), rq(-40, 60, 79), rq(-40, 60, 73)); const Q r2 = rq(20, 60, 71), h0 = rq(-120, -10, 67), h1 = rq(10, 120, 61);
      std::snprintf(what, sizeof what, "ball and cylinder %d", it);
      against(tc, tbBall(c, r), tbCylinder(c2, ax, r2, h0, h1), toMixed(BallSolid{Sphere{c, r * r}}), toMixed(CylinderSolid{Cylinder{c2, E[ax], r2 * r2}, h0, h1}), what);
      const V3 c3 = c + v3(rq(-60, 60, 73), rq(-60, 60, 71), rq(-60, 60, 67)); const Q r3 = rq(40, 100, 61);
      std::snprintf(what, sizeof what, "two balls %d", it);
      against(ts, tbBall(c, r), tbBall(c3, r3), toMixed(BallSolid{Sphere{c, r * r}}), toMixed(BallSolid{Sphere{c3, r3 * r3}}), what);
    }
    report("ball, box", tb, now() - t0); report("ball, cylinder", tc, 0); report("ball, ball", ts, 0); CHECK(tb.solved + tc.solved + ts.solved >= 4 * RANDOM_N); t0 = now();
  }
  { // two cylinders: axes at right angles, and parallel
    Tally t;
    for (int it = 0; it < RANDOM_N; ++it) {
      const int ax = ri(0, 2), bx = it % 3 == 2 ? ax : (ax + 1 + ri(0, 1)) % 3;
      const V3 c = v3(rq(-20, 20, 97), rq(-20, 20, 89), rq(-20, 20, 83)), c2 = v3(rq(-40, 40, 83), rq(-40, 40, 79), rq(-40, 40, 73)); const Q r = rq(60, 110, 79), r2 = rq(25, 70, 71);
      const Q h0 = rq(-150, -60, 67), h1 = rq(60, 150, 61), g0 = rq(-260, -30, 59), g1 = rq(30, 260, 53);
      std::snprintf(what, sizeof what, "two cylinders %d (axes %d %d)", it, ax, bx);
      against(t, tbCylinder(c, ax, r, h0, h1), tbCylinder(c2, bx, r2, g0, g1, 2), toMixed(CylinderSolid{Cylinder{c, E[ax], r * r}, h0, h1}), toMixed(CylinderSolid{Cylinder{c2, E[bx], r2 * r2}, g0, g1}), what);
    }
    report("cylinder, cylinder", t, now() - t0); CHECK(t.solved >= RANDOM_N); t0 = now();
  }
  { // whole NURBS solids: the Boolean of nurbs_csg.hpp (booleanMany) for a free-form prism, a torus and a ball
    const long long px[6] = {9, 13, 12, 8, 5, 6}, py[6] = {-3, -1, 3, 4, 1, -2};
    auto profile = [&](const Q& z) { std::vector<V3> prof; for (int i = 0; i < 8; ++i) prof.push_back(v3(q(px[i % 6], 4), q(py[i % 6], 4), z)); std::vector<Q> pk; for (int i = 0; i <= 10; ++i) pk.push_back(q(i)); return NurbsCurve::make(2, pk, prof); };
    const NurbsSolid nPrism = extrusionSolid(profile(q(0)), EZ * q(2)), nTorus = solidOfRevolution(circleAt(v3(q(2), q(0), q(0)), EX, EZ, q(1, 2)), O, EZ);
    TbSolid tPrism, tTorus;
    { TbSpec sp; sp.surfaces.push_back(extrude(profile(q(-1)), EZ * q(4)).patches()); sp.surfaces.push_back({tbPlane(EZ, q(0), v3(q(9, 4), q(0), q(1)), 6, 1)}); sp.surfaces.push_back({tbPlane(EZ, q(2), v3(q(9, 4), q(0), q(1)), 6, 2)});
      const int sg = signFrom(sp.surfaces[0], {2.25, 0.5, 1}); sp.faces = {{0, sg}, {1, -1}, {2, 1}};
      for (int top = 0; top < 2; ++top) { std::vector<P3> g; const NurbsCurve c = profile(q(top ? 2 : 0)); for (int i = 0; i < 240; ++i) g.push_back(d3(c.eval(q(2) + q(6 * i, 240)))); sp.edges.push_back(closedEdge(0, 1 + top, top ? -1 : 1, -sg, g)); }
      tPrism = tbBuild(sp); }
    { TbSpec sp; sp.surfaces.push_back(revolve(circleAt(v3(q(2), q(0), q(0)), EX, EZ, q(1, 2)), O, EZ).patches());
      const tb_detail::PatchD D(sp.surfaces[0][0]); double X[3]; D.eval(0.4, 0.6, X); const double rho = std::hypot(X[0], X[1]); sp.faces = {{0, signFrom(sp.surfaces[0], {2 * X[0] / rho, 2 * X[1] / rho, 0})}}; tTorus = tbBuild(sp); }
    std::printf("  free-form prism: volume %.12g (the whole NURBS solid: %.12g); torus: %.12g (pi^2: %.12g)\n", vol(tPrism), volume(nPrism), vol(tTorus), PI * PI);
    CHECK(near(vol(tPrism), volume(nPrism), 1e-9)); CHECK(near(vol(tTorus), PI * PI));
    Tally t; const std::vector<std::function<bool(unsigned)>> fs{[](unsigned b) { return b != 0; }, [](unsigned b) { return b == 3; }, [](unsigned b) { return b == 1; }};
    const Op ops[3] = {Op::Union, Op::Intersection, Op::Difference};
    for (int it = 0; it < RANDOM_N; ++it) {
      const bool onTorus = it % 2 == 1;
      const V3 c = onTorus ? v3(q(2) + rq(-30, 30, 97), rq(-40, 40, 89), rq(-30, 30, 83)) : v3(q(9, 4) + rq(-80, 80, 97), rq(-80, 80, 89), q(1) + rq(-70, 70, 83)); const Q r = onTorus ? rq(40, 80, 79) : rq(50, 100, 79);
      const TbSolid& A = onTorus ? tTorus : tPrism; const TbSolid B = tbBall(c, r); double v[3]; bool ok = true; TbSolid Rk[3];
      for (int k = 0; k < 3 && ok; ++k) { try { Rk[k] = tbBoolean(A, B, ops[k]); v[k] = vol(Rk[k]); } catch (const BoolError& e) { if (e.stage == "internal") { CHECK(false); std::printf("    %s\n", e.what()); } ++t.refusedN; ++t.why[e.what()]; ok = false; } }
      if (!ok) continue;
      const double va = vol(A), vb = vol(B), id1 = std::fabs(v[0] + v[1] - va - vb), id2 = std::fabs(v[2] + v[1] - va); t.worstId = std::max(t.worstId, std::max(id1, id2)); CHECK(id1 < 1e-9 * (va + vb) && id2 < 1e-9 * (va + vb));
      std::vector<NurbsCsg> R; try { R = booleanMany({onTorus ? nTorus : nPrism, nBall(c, r)}, fs); } catch (const std::exception&) { t.refereeRefused += 3; byPoints(A, B, &Rk[0], &Rk[1], &Rk[2], onTorus ? "torus and a ball" : "prism and a ball"); continue; }
      for (int k = 0; k < 3; ++k) { const double d = std::fabs(v[k] - R[(size_t)k].volume) / std::max(va, vb); t.worst = std::max(t.worst, d); ++t.solved; CHECK(d < 1e-6); if (!(d < 1e-6)) std::printf("    %s and a ball, %d, operation %d: here %.15g, the referee %.15g\n", onTorus ? "torus" : "prism", it, k, v[k], R[(size_t)k].volume); }
    }
    report("free-form prism / torus, ball", t, now() - t0); CHECK(t.solved >= RANDOM_N); t0 = now();
  }
  { // results as operands: (A op B) op' C for three boxes, against the same by boolean()
    Tally t; const Op ops[3] = {Op::Union, Op::Intersection, Op::Difference};
    for (int it = 0; it < RANDOM_N; ++it) {
      Q a[3][6]; for (int s = 0; s < 3; ++s) for (int k = 0; k < 3; ++k) { a[s][k] = rq(-60, 20, 97 - 6 * s); a[s][k + 3] = a[s][k] + rq(60, 160, 89 - 6 * s); }
      const Op o1 = ops[ri(0, 2)], o2 = ops[ri(0, 2)];
      try {
        const TbSolid AB = tbBoolean(box(a[0][0], a[0][1], a[0][2], a[0][3], a[0][4], a[0][5]), box(a[1][0], a[1][1], a[1][2], a[1][3], a[1][4], a[1][5]), o1); if (AB.faces.empty()) continue;
        const double v = vol(tbBoolean(AB, box(a[2][0], a[2][1], a[2][2], a[2][3], a[2][4], a[2][5]), o2));
        double ref; try { ref = volume(boolean(boolean(toMixed(makeBox(a[0][0], a[0][1], a[0][2], a[0][3], a[0][4], a[0][5])), toMixed(makeBox(a[1][0], a[1][1], a[1][2], a[1][3], a[1][4], a[1][5])), o1), toMixed(makeBox(a[2][0], a[2][1], a[2][2], a[2][3], a[2][4], a[2][5])), o2)); } catch (const std::exception&) { ++t.refereeRefused; continue; }
        const double d = std::fabs(v - ref); t.worst = std::max(t.worst, d); ++t.solved; CHECK(d < 1e-9 * std::max(1.0, ref)); if (!(d < 1e-9 * std::max(1.0, ref))) std::printf("    three boxes %d (operations %d %d): here %.15g, the referee %.15g\n", it, (int)o1, (int)o2, v, ref);
      } catch (const BoolError& e) { if (e.stage == "internal") { CHECK(false); std::printf("    %s\n", e.what()); } ++t.refusedN; ++t.why[e.what()]; }
    }
    report("three boxes, two operations", t, now() - t0); CHECK(2 * t.solved >= RANDOM_N); t0 = now();
  }
}

// ---- faces in one plane (tbMergePlanes)
// The prism over a polygon in the plane z = z0 (counter-clockwise) up to z1, every side face on a flat patch of its
// own - as a solid read from a file has them: two sides on one line are two surfaces in one plane.
static TbSolid tbPrism(const std::vector<std::array<Q, 2>>& P, const Q& z0, const Q& z1) {
  TbSpec sp; const int n = (int)P.size(); const double h = (z1 - z0).toDouble(); double size = h;
  for (int i = 0; i < n; ++i) { const auto &a = P[(size_t)i], &b = P[(size_t)((i + 1) % n)]; const V3 nn = v3(b[1] - a[1], a[0] - b[0], q(0));
    const double len = std::hypot((b[0] - a[0]).toDouble(), (b[1] - a[1]).toDouble()); size = std::max(size, len);
    sp.surfaces.push_back({tbPlane(nn, nn[0] * a[0] + nn[1] * a[1], v3((a[0] + b[0]) / q(2), (a[1] + b[1]) / q(2), (z0 + z1) / q(2)), 0.5 * (len + h), i)}); sp.faces.push_back({i, 1}); }
  Q cx = q(0), cy = q(0); for (const auto& p : P) { cx = cx + p[0]; cy = cy + p[1]; } cx = cx / q(n); cy = cy / q(n);
  sp.surfaces.push_back({tbPlane(EZ * q(-1), z0 * q(-1), v3(cx, cy, z0), 2 * size, n)}); sp.faces.push_back({n, 1});
  sp.surfaces.push_back({tbPlane(EZ, z1, v3(cx, cy, z1), 2 * size, n + 1)}); sp.faces.push_back({n + 1, 1});
  for (int i = 0; i < n; ++i) for (int up = 0; up < 2; ++up) sp.verts.push_back({P[(size_t)i][0].toDouble(), P[(size_t)i][1].toDouble(), (up ? z1 : z0).toDouble()});
  auto edge = [&](int f0, int f1, int side, int v0, int v1) { TbSpecEdge e; e.f0 = f0; e.f1 = f1; e.side0 = e.side1 = side; e.v0 = v0; e.v1 = v1;
    for (int i = 0; i <= 4; ++i) { P3 x; for (size_t k = 0; k < 3; ++k) x[k] = sp.verts[(size_t)v0][k] + (sp.verts[(size_t)v1][k] - sp.verts[(size_t)v0][k]) * i / 4.0; e.guide.push_back(x); } sp.edges.push_back(e); };
  for (int i = 0; i < n; ++i) { const int j = (i + 1) % n, k = (i + n - 1) % n;
    const Q turn = (P[(size_t)i][0] - P[(size_t)k][0]) * (P[(size_t)j][1] - P[(size_t)i][1]) - (P[(size_t)i][1] - P[(size_t)k][1]) * (P[(size_t)j][0] - P[(size_t)i][0]);
    edge(k, i, turn.sign() > 0 ? -1 : 1, 2 * i, 2 * i + 1);  // (the edge up at corner i: of the sides before and after it; a corner that turns in has the faces on the outer sides)
    edge(i, n, -1, 2 * i, 2 * j); edge(i, n + 1, -1, 2 * i + 1, 2 * j + 1); }
  sp.tol = 1e-9 * size; return tbBuild(sp);
}
static double overlap(double a0, double a1, double b0, double b1) { return std::max(0.0, std::min(a1, b1) - std::max(a0, b0)); }
static void testPlanes() {
  std::printf("[faces in one plane: two flat patches of one solid in one plane are put together before the Boolean]\n");
  double t0 = now();
  // a U: the rectangle [0, 5] x [0, 3] without the slot [3/2, 7/2] x [1, 3]; its two tips are faces in the plane y = 3
  const std::vector<std::array<Q, 2>> U{{q(0), q(0)}, {q(5), q(0)}, {q(5), q(3)}, {q(7, 2), q(3)}, {q(7, 2), q(1)}, {q(3, 2), q(1)}, {q(3, 2), q(3)}, {q(0), q(3)}};
  const TbSolid tU = tbPrism(U, q(0), q(2)); TbSolid mU; const bool merged = tbMergePlanes(tU, mU);
  std::printf("  the U: faces %zu, volume %.12g (formula 22); put together: %s, faces %zu, edges %zu, vertices %zu, volume %.12g\n", tbCounts(tU).faces, vol(tU), merged ? "yes" : "no", merged ? tbCounts(mU).faces : 0, merged ? tbCounts(mU).edges : 0, merged ? tbCounts(mU).vertices : 0, merged ? vol(mU) : 0);
  CHECK(tbCounts(tU).faces == 10 && near(vol(tU), 22)); CHECK(merged);
  if (merged) { CHECK(tbCounts(mU).faces == 9 && tbCounts(mU).edges == 24 && tbCounts(mU).vertices == 16 && tbCounts(mU).rings == 10); CHECK(near(vol(mU), 22)); TbSolid again; CHECK(!tbMergePlanes(mU, again)); }
  // a box across both tips: its edges cross the plane y = 3 where the two patches of the tips overlap. As the solid
  // is given: refused (two surfaces through one point of an edge). With the faces put together: the formula.
  auto uBox = [&](double x0, double y0, double z0, double x1, double y1, double z1) { return (overlap(0, 5, x0, x1) * overlap(0, 3, y0, y1) - overlap(1.5, 3.5, x0, x1) * overlap(1, 3, y0, y1)) * overlap(0, 2, z0, z1); };
  { const TbSolid B = box(q(-1), q(13, 6), q(3, 7), q(27, 5), q(4), q(11, 7)); std::string why;
    const bool given = refused([&] { (void)tbBooleanAsGiven(tU, B, Op::Intersection); }, "the U as it is given", &why);
    std::printf("  the U as it is given and a box across both tips: %s\n", given ? why.c_str() : "solved");
    if (!given) CHECK(near(vol(tbBooleanAsGiven(tU, B, Op::Intersection)), uBox(-1, 13.0 / 6, 3.0 / 7, 27.0 / 5, 4, 11.0 / 7)));  // (refused, or right)
    judge("the U and a box across both tips", tU, B, uBox(-1, 13.0 / 6, 3.0 / 7, 27.0 / 5, 4, 11.0 / 7));
    judge("the U and a box across one tip", tU, box(q(-1), q(13, 6), q(3, 7), q(12, 5), q(4), q(11, 7)), uBox(-1, 13.0 / 6, 3.0 / 7, 12.0 / 5, 4, 11.0 / 7));
    judge("the U and a box in the slot and both arms", tU, box(q(4, 5), q(3, 2), q(-1), q(21, 5), q(17, 6), q(5, 7)), uBox(0.8, 1.5, -1, 4.2, 17.0 / 6, 5.0 / 7));
    // (a point of the U: as given and put together)
    CHECK(tbPointInSolid(tU, v3(q(1, 2), q(5, 2), q(1))) == 1 && tbPointInSolid(tU, v3(q(5, 2), q(5, 2), q(1))) == 0);
    if (merged) CHECK(tbPointInSolid(mU, v3(q(9, 2), q(5, 2), q(1))) == 1 && tbPointInSolid(mU, v3(q(5, 2), q(5, 2), q(1))) == 0 && tbPointInSolid(mU, v3(q(5, 2), q(1, 2), q(1))) == 1);
  }
  // degenerate: two faces in one plane back to back (a Z: one looks up, the other down) stay two faces - refused or right
  { const std::vector<std::array<Q, 2>> Zp{{q(0), q(0)}, {q(2), q(0)}, {q(2), q(1)}, {q(4), q(1)}, {q(4), q(2)}, {q(1), q(2)}, {q(1), q(1)}, {q(0), q(1)}};
    const TbSolid tZ = tbPrism(Zp, q(0), q(2)); TbSolid mZ; const bool m = tbMergePlanes(tZ, mZ);
    std::printf("  the Z (two faces back to back in the plane y = 1): volume %.12g (formula 10); put together: %s\n", vol(tZ), m ? "yes" : "no"); CHECK(near(vol(tZ), 10)); CHECK(!m);
    const TbSolid B = box(q(1, 3), q(2, 7), q(3, 7), q(17, 5), q(13, 7), q(11, 7)); const double x0 = 1.0 / 3, x1 = 17.0 / 5, y0 = 2.0 / 7, y1 = 13.0 / 7, hz = 8.0 / 7;
    const double expect = (overlap(0, 2, x0, x1) * overlap(0, 1, y0, y1) + overlap(1, 4, x0, x1) * overlap(1, 2, y0, y1)) * hz;
    try { const double v = vol(tbBoolean(tZ, B, Op::Intersection)); std::printf("  the Z and a box: %.12g (formula %.12g)\n", v, expect); CHECK(near(v, expect)); }
    catch (const BoolError& e) { std::printf("  the Z and a box: %s\n", e.what()); CHECK(e.stage == "unsupported"); }
  }
  // random boxes and the U, against boolean() of mixed.hpp (the U there: a box without a box)
  { std::mt19937 rng(20261209); auto ri = [&](int lo, int hi) { return (int)(rng() % (unsigned)(hi - lo + 1)) + lo; }; auto rq = [&](int lo, int hi, int den) { return q(ri(lo, hi), den); };
    const MixedSolid mixU = boolean(toMixed(makeBox(q(0), q(0), q(0), q(5), q(3), q(2))), toMixed(makeBox(q(3, 2), q(1), q(-1), q(7, 2), q(4), q(3))), Op::Difference);
    Tally t; char what[80]; double worstF = 0;
    for (int it = 0; it < RANDOM_N; ++it) {
      Q a[6]; a[0] = rq(-90, 200, 97); a[3] = a[0] + rq(120, 450, 89); a[1] = rq(60, 250, 83); a[4] = a[1] + rq(60, 250, 79); a[2] = rq(-60, 120, 73); a[5] = a[2] + rq(40, 200, 71);
      std::snprintf(what, sizeof what, "the U and a box %d", it);
      const int before = t.solved; against(t, tU, box(a[0], a[1], a[2], a[3], a[4], a[5]), mixU, toMixed(makeBox(a[0], a[1], a[2], a[3], a[4], a[5])), what);
      if (t.solved > before) { const double f = uBox(a[0].toDouble(), a[1].toDouble(), a[2].toDouble(), a[3].toDouble(), a[4].toDouble(), a[5].toDouble()), v = vol(tbBoolean(tU, box(a[0], a[1], a[2], a[3], a[4], a[5]), Op::Intersection)); worstF = std::max(worstF, std::fabs(v - f)); CHECK(near(v, f)); }
    }
    report("the U, box", t, now() - t0); std::printf("      the intersections against the formula: worst %.1e\n", worstF); CHECK(t.solved >= 2 * RANDOM_N);
  }
}

// ---------------------------------------------------------------- 5. solids with tangent edges (rounded edges: tb_tangent.hpp)
// The solids are made by the kernel's own engine (ops.hpp: filletEdge, filletRim), written to a file and read as
// B-reps of trimmed faces with tangent edges (step_tb_tangent.hpp). The engine's boolean() of the same two solids is
// the referee: another implementation, another representation (whole surfaces, one algebraic number per vertex).
static int mVertexAt(const MixedSolid& m, double x, double y, double z) {
  for (size_t i = 0; i < m.verts.size(); ++i) if (std::fabs(m.verts[i].p[0] - x) + std::fabs(m.verts[i].p[1] - y) + std::fabs(m.verts[i].p[2] - z) < 1e-9)
    for (const auto& f : m.faces) for (const auto& l : f.loops) for (const auto& e : l) if (e.kind != EKind::Closed && (e.from == (int)i || e.to == (int)i)) return (int)i;
  return -1;
}
static int mCircleAt(const MixedSolid& m, double z, double rad) {
  for (size_t i = 0; i < m.conics.size(); ++i) { const Conic& k = m.conics[i]; if (k.type == ConicType::Circle && std::fabs(k.center[2].toDouble() - z) < 1e-12 && std::fabs(std::sqrt(k.semiMinor2.toDouble()) - rad) < 1e-12) { for (const MFace& f : m.faces) for (const auto& l : f.loops) for (const HalfEdge& e : l) if (e.kind == EKind::Closed && e.conic == (int)i) return (int)i; } }
  return -1;
}
static MixedSolid mCylZ(Q x, Q y, Q r, Q z0, Q z1) { return toMixed(CylinderSolid{Cylinder{v3(x, y, q(0)), v3(q(0), q(0), q(1)), r * r}, z0, z1}); }
static MixedSolid mBox(Q x0, Q y0, Q z0, Q x1, Q y1, Q z1) { return toMixed(makeBox(x0, y0, z0, x1, y1, z1)); }
static MixedSolid roundedEdge(Q a, Q b, Q h, Q r) { const MixedSolid B = mBox(q(0), q(0), q(0), a, b, h); return filletEdge(B, mVertexAt(B, 0, 0, 0), mVertexAt(B, 0, 0, h.toDouble()), r); }  // the edge x = y = 0 of a box
static MixedSolid roundedFour(Q a, Q b, Q h, Q r) {
  MixedSolid g = mBox(q(0), q(0), q(0), a, b, h); const double A = a.toDouble(), B = b.toDouble(), H = h.toDouble();
  for (auto xy : {std::pair<double, double>{0, 0}, {A, 0}, {A, B}, {0, B}}) g = filletEdge(g, mVertexAt(g, xy.first, xy.second, 0), mVertexAt(g, xy.first, xy.second, H), r);
  return g;
}
static MixedSolid shaft(Q rho, Q h, Q r) { const MixedSolid s = mCylZ(q(0), q(0), rho, q(0), h); return filletRim(s, mCircleAt(s, h.toDouble(), rho.toDouble()), r); }  // a cylinder, its upper rim rounded
static MixedSolid boss(Q rho, Q r) {  // a plate with a boss, the foot of the boss rounded (an inside corner)
  const MixedSolid plate = mBox(q(-6), q(-6), q(0), q(6), q(6), q(2)); const MixedSolid b = boolean(plate, mCylZ(q(0), q(0), rho, q(1), q(5)), Op::Union);
  return filletRim(b, mCircleAt(b, 2, rho.toDouble()), r);
}
static MixedSolid hole(Q r) {  // a plate with a hole, the mouth of the hole rounded
  const MixedSolid plate = mBox(q(-6), q(-6), q(0), q(6), q(6), q(2)); const MixedSolid h = boolean(plate, mCylZ(q(3), q(3), q(1), q(-1), q(3)), Op::Difference);
  return filletRim(h, mCircleAt(h, 2, 1), r);
}
static MixedSolid stepL(Q r) {  // an L-shaped prism, its inside edge rounded (a fillet in a step)
  const MixedSolid L = toMixed(makePrism({{{q(0), q(0)}, {q(4), q(0)}, {q(4), q(2)}, {q(2), q(2)}, {q(2), q(4)}, {q(0), q(4)}}}, q(0), q(1)));
  return filletEdge(L, mVertexAt(L, 2, 2, 0), mVertexAt(L, 2, 2, 1), r);
}
static TbSolid readTangent(const MixedSolid& m) {
  const std::vector<LooseBrep> b = readStep(writeStep(m, "part")); if (b.size() != 1) throw std::runtime_error("the file of a solid holds not one solid");
  double lo[3] = {1e300, 1e300, 1e300}, hi[3] = {-1e300, -1e300, -1e300}; for (const auto& v : m.verts) for (int c = 0; c < 3; ++c) { lo[c] = std::min(lo[c], v.p[c]); hi[c] = std::max(hi[c], v.p[c]); }
  const double diag = lo[0] <= hi[0] ? std::sqrt((hi[0] - lo[0]) * (hi[0] - lo[0]) + (hi[1] - lo[1]) * (hi[1] - lo[1]) + (hi[2] - lo[2]) * (hi[2] - lo[2])) : 10;
  TbSolid T; std::string why; if (!ttSolidOfBrep(b[0], 1e-5 * diag, T, why)) throw std::runtime_error("a solid with tangent edges is not read: " + why);
  return T;
}
static size_t twinsOf(const TbSolid& T) { size_t n = 0; for (int t : T.twin) if (t >= 0) ++n; return n / 2; }

static void testTangent() {
  std::printf("[solids with tangent edges (rounded edges): known volumes, placements that must be refused, the kernel's other engine as the referee]\n");
  double t0 = now(); std::string why; char what[200];
  const MixedSolid mE = roundedEdge(q(4), q(3), q(2), q(1)), mF = roundedFour(q(4), q(3), q(2), q(1, 2)), mS = shaft(q(2), q(3), q(1, 2)), mB = boss(q(2), q(1, 2)), mH = hole(q(1, 2)), mL = stepL(q(1, 2));
  const TbSolid tE = readTangent(mE), tF = readTangent(mF), tS = readTangent(mS), tB = readTangent(mB), tH = readTangent(mH), tL = readTangent(mL);
  std::printf("  read: a box with one rounded edge (%zu tangent edges), with four (%zu), a shaft with a rounded rim (%zu), a boss with a rounded foot (%zu), a hole with a rounded mouth (%zu), a step with a fillet (%zu)  (%.1f s)\n", twinsOf(tE), twinsOf(tF), twinsOf(tS), twinsOf(tB), twinsOf(tH), twinsOf(tL), now() - t0);
  CHECK(twinsOf(tE) == 2 && twinsOf(tF) == 8 && twinsOf(tS) == 2 && twinsOf(tB) == 2 && twinsOf(tH) == 2 && twinsOf(tL) == 2);
  // ---- 5a. known volumes (formulas), and the engine
  t0 = now();
  { // the rounded corner cut by a small box across it: the part of [0, 1/3]^2 inside the circle of radius 1 round (1, 1), one high
    const double x0 = 1 - std::sqrt(5.0) / 3, f = simpson([](double x) { return 1.0 / 3 - (1 - std::sqrt(1 - (1 - x) * (1 - x))); }, x0, 1.0 / 3);
    judge("rounded edge n a box across it", tE, box(q(-1), q(-1), q(1, 2), q(1, 3), q(1, 3), q(3, 2)), f);
    const TbSolid n = tbBoolean(tE, box(q(-1), q(-1), q(1, 2), q(1, 3), q(1, 3), q(3, 2)), Op::Intersection);
    CHECK(tbCounts(n).faces == 5 && twinsOf(n) == 0);  // (the fillet and four planes of the box; the tangent edges are outside)
  }
  { // a box that cuts one tangent edge: [-1, 1/3] x [1/2, 7/4] x [1/2, 3/2]
    const double x1 = 1 - std::sqrt(3.0) / 2;  // (where the circle is at y = 1/2)
    const double a = 0.75 * x1 + (PI / 12 - std::sqrt(3.0) / 8) + (1.0 / 3 - x1) * 5.0 / 4;  // (below the circle from x = 0 to x1: pi / 12 - sqrt 3 / 8)
    judge("rounded edge n a box over a tangent edge", tE, box(q(-1), q(1, 2), q(1, 2), q(1, 3), q(7, 4), q(3, 2)), a);
    const TbSolid n = tbBoolean(tE, box(q(-1), q(1, 2), q(1, 2), q(1, 3), q(7, 4), q(3, 2)), Op::Intersection), d = tbBoolean(tE, box(q(-1), q(1, 2), q(1, 2), q(1, 3), q(7, 4), q(3, 2)), Op::Difference);
    CHECK(twinsOf(n) == 1); CHECK(twinsOf(d) == 3);  // (the tangent edge between the fillet and x = 0: one piece inside the box, two outside; the other one whole)
    try { tbCheck(n); tbCheck(d); } catch (const std::exception& e) { CHECK(false); std::printf("    %s\n", e.what()); }
  }
  judge("rounded edge n its upper half", tE, box(q(-1), q(-1), q(1), q(5), q(4), q(3)), 11 + PI / 4);
  { // four rounded edges, a round hole through the middle: (12 - (1 - pi / 4)) * 2 - pi / 2 = 22
    const TbSolid drill = tbCylinder(v3(q(2), q(3, 2), q(0)), 2, q(1, 2), q(-1), q(3));
    const TbSolid d = tbBoolean(tF, drill, Op::Difference); std::printf("  four rounded edges - a hole through it      volume %.12g (22), %zu faces, %zu tangent edges\n", vol(d), tbCounts(d).faces, twinsOf(d));
    CHECK(near(vol(d), 22)); CHECK(twinsOf(d) == 8 && tbCounts(d).faces == 11);
    judge("four rounded edges n a drill", tF, drill, PI / 2);
    // the result of one operation is an operand of the next: the books of the tangent edges go on
    const TbSolid half = tbBoolean(d, box(q(-1), q(-1), q(-2), q(9, 4), q(4), q(4)), Op::Intersection);  // (x < 9/4. Not between z = -1 and 3: the planes of the drill's caps are still surfaces of d, with their points on its curves)
    const double seg = discBelow(0.5, 0.25);  // (the part of the disc of radius 1/2 with x - 2 < 1/4)
    std::printf("  ... n the half x < 9/4                      volume %.12g (formula %.12g), %zu tangent edges\n", vol(half), 2 * (9.0 / 4 * 3 - 2 * 0.25 * (1 - PI / 4) - seg), twinsOf(half));
    CHECK(near(vol(half), 2 * (9.0 / 4 * 3 - 2 * 0.25 * (1 - PI / 4) - seg))); CHECK(twinsOf(half) == 4);
  }
  { // a shaft with a rounded rim (a torus, two tangent circles) and a box over a quarter of it: x, y > 1/7
    Tally t; against(t, tS, box(q(1, 7), q(1, 7), q(-1), q(5), q(5), q(5)), mS, mBox(q(1, 7), q(1, 7), q(-1), q(5), q(5), q(5)), "shaft and box"); report("a shaft with a rounded rim, a box", t, 0); CHECK(t.solved == 3);
    const TbSolid n = tbBoolean(tS, box(q(1, 7), q(1, 7), q(-1), q(5), q(5), q(5)), Op::Intersection); CHECK(twinsOf(n) == 2);
  }
  std::printf("  (known volumes: %.1f s)\n", now() - t0); t0 = now();
  // ---- a point and a solid with tangent edges
  { const double lo[3] = {-0.3, -0.3, -0.3}, hi[3] = {4.3, 3.3, 2.3};
    grid("rounded edge, points", tE, lo, hi, 5, [](double x, double y, double z) { double m = std::min(std::min(std::min(x, 4 - x), std::min(y, 3 - y)), std::min(z, 2 - z)); if (x < 1 && y < 1) m = std::min(m, 1 - std::sqrt((x - 1) * (x - 1) + (y - 1) * (y - 1))); return -m; });
    // (points next to the tangent edge x = 0, y = 1: just inside and just outside)
    for (int k = 0; k < 4; ++k) { const Q z = q(1 + k, 3); int a = -1, b = -1;
      try { a = tbPointInSolid(tE, v3(q(1, 1000), q(1001 - 2 * (k % 2), 1000), z)); b = tbPointInSolid(tE, v3(q(-1, 1000), q(1001 - 2 * (k % 2), 1000), z)); } catch (const BoolError& e) { std::printf("    a point next to a tangent edge: %s\n", e.what()); }
      CHECK(a == 1 && b == 0); }
  }
  // ---- 5b. placements that must be refused (never answered wrongly)
  t0 = now();
  auto all = [&](const char* name, const TbSolid& A, const TbSolid& B) {
    bool ok = true; for (Op op : {Op::Union, Op::Intersection, Op::Difference}) { ok = refused([&] { tbBoolean(A, B, op); }, name, &why) && ok; ok = refused([&] { tbBoolean(B, A, op); }, name) && ok; }
    CHECK(ok); std::printf("  %-52s %s\n", name, why.substr(0, 230).c_str());
  };
  // (the rounded edge of tE: the fillet touches x = 0 along the line (0, 1, z) and y = 0 along (1, 0, z))
  all("a face of the box holds a tangent line (cuts along it)", tE, box(q(-1), q(1), q(1, 2), q(2), q(5), q(3, 2)));
  { // (An edge of the box along a tangent line, a side of the box in the tangent edge's auxiliary plane y = 1: refused
    //  until 2026-12-10, solved since - the auxiliary plane and the box's plane are one surface, and the result along
    //  the line is told by the sectors round it, tb_flush.hpp. The box lies against the face x = 0 from outside.)
    const TbSolid bx = box(q(-1), q(1), q(1, 3), q(0), q(5), q(3, 2)); const MixedSolid mb = mBox(q(-1), q(1), q(1, 3), q(0), q(5), q(3, 2));
    judge("an edge of the box along a tangent line", tE, bx, 0); judge("... the box first", bx, tE, 0);
    CHECK(near(vol(tbBoolean(tE, bx, Op::Union)), 24 - 2 * (1 - PI / 4) + 14.0 / 3)); CHECK(near(vol(tbBoolean(bx, tE, Op::Difference)), 14.0 / 3));
    Tally t; against(t, tE, bx, mE, mb, "an edge of the box along a tangent line"); report("... against boolean()", t, 0); CHECK(t.refusedN == 0 && t.solved + t.refereeRefused == 3); }
  // (the box lies against x = 0 from outside, over the tangent line (0, 1, z): together they have a cusp between the fillet and the box's face - a groove of angle zero, a solid all the same: solved since 2026-12-12, testCusp;
  //  nothing in common, and either without the other is itself: since 2026-12-11)
  givenOrRefused("a face of the box in the plane of a face next to a fillet", tE, box(q(-1), q(-1), q(1, 2), q(0), q(2), q(3, 2)), 24 - 2 * (1 - PI / 4) + 3, 0, 24 - 2 * (1 - PI / 4), 3);
  all("a tube through the end of a tangent edge", tE, tbCylinder(v3(q(-1), q(8, 5), q(14, 5)), 0, q(1), q(0), q(3)));  // ((y - 8/5)^2 + (z - 14/5)^2 = 1 through (0, 1, 2))
  // (the box's plane y = 2 touches the fillet's cylinder along (1, 2, z), where neither has a face: the two have the cube [3, 4] x [2, 3] x [1, 2] in common - solved since 2026-12-11)
  givenOrRefused("a plane that touches the unused part of the fillet's cylinder", tE, box(q(3), q(2), q(1), q(5), q(4), q(3)), 24 - 2 * (1 - PI / 4) + 7, 1, 24 - 2 * (1 - PI / 4) - 1, 7);
  // (the shaft: the top z = 3 touches the torus along the circle of radius 3/2 round the axis; (9/10, 6/5, 3) is on it)
  all("an edge of the box through a tangent circle", tS, box(q(9, 10), q(6, 5), q(11, 4), q(3), q(3), q(4)));
  all("a face of the box in the plane of a tangent circle", tS, box(q(-1, 3), q(-1, 4), q(5, 2), q(3), q(3), q(4)));  // (z = 5/2: the circle where the torus touches the cylinder)
  std::printf("  (refused placements: %.1f s)\n", now() - t0); t0 = now();
  // ---- 5c. the referee: boolean() of mixed.hpp on random placements
  std::mt19937 rng(20261209); auto ri = [&](int lo, int hi) { return (int)(rng() % (unsigned)(hi - lo + 1)) + lo; };
  auto rq = [&](int lo, int hi, int den) { return q(ri(lo, hi), den); };
  const int nTorus = std::max(1, RANDOM_N / 4);  // (the shapes with a torus: the referee takes a minute for a cylinder against one - one cylinder each in the full run, the identities alone otherwise)
  struct Shape { const char* name; const TbSolid* T; const MixedSolid* m; double lo[3], hi[3]; int n; };
  const Shape shapes[] = {{"one rounded edge", &tE, &mE, {0, 0, 0}, {4, 3, 2}, RANDOM_N}, {"four rounded edges", &tF, &mF, {0, 0, 0}, {4, 3, 2}, RANDOM_N}, {"a shaft, rounded rim", &tS, &mS, {-2, -2, 0}, {2, 2, 3}, nTorus},
                          {"a boss, rounded foot", &tB, &mB, {-3, -3, 1}, {3, 3, 5}, nTorus}, {"a hole, rounded mouth", &tH, &mH, {1, 1, 0}, {5, 5, 3}, nTorus}, {"a step with a fillet", &tL, &mL, {0, 0, 0}, {4, 4, 1}, RANDOM_N}};
  const V3 E[3] = {EX, EY, EZ}; int withTwins = 0, total = 0;
  for (const Shape& s : shapes) {
    Tally tb, tc;
    for (int it = 0; it < s.n; ++it) {
      // a box with a corner in the solid's box (so that it cuts through the rounded part as often as not), and a cylinder along an axis through it
      Q a[6]; for (int k = 0; k < 3; ++k) { const double w = s.hi[k] - s.lo[k]; const Q c = Q::fromDouble(s.lo[k]) + Q::fromDouble(w) * rq(8, 89, 97); if (ri(0, 1)) { a[k] = c; a[k + 3] = c + Q::fromDouble(w) * rq(40, 150, 101); } else { a[k + 3] = c; a[k] = c - Q::fromDouble(w) * rq(40, 150, 103); } }
      std::snprintf(what, sizeof what, "%s and box %d", s.name, it);
      const int before = tb.solved;
      against(tb, *s.T, box(a[0], a[1], a[2], a[3], a[4], a[5]), *s.m, mBox(a[0], a[1], a[2], a[3], a[4], a[5]), what);
      if (tb.solved > before) { try { if (twinsOf(tbBoolean(*s.T, box(a[0], a[1], a[2], a[3], a[4], a[5]), Op::Difference)) > 0) ++withTwins; } catch (const BoolError&) {} }
      const int ax = ri(0, 2); V3 c = v3(q(0), q(0), q(0)); for (int k = 0; k < 3; ++k) c[k] = Q::fromDouble(s.lo[k]) + Q::fromDouble(s.hi[k] - s.lo[k]) * rq(10, 87, 97);
      const Q r = Q::fromDouble(std::min(s.hi[(ax + 1) % 3] - s.lo[(ax + 1) % 3], s.hi[(ax + 2) % 3] - s.lo[(ax + 2) % 3])) * rq(12, 45, 101), h0 = Q::fromDouble(s.hi[ax] - s.lo[ax]) * rq(-140, -15, 103), h1 = Q::fromDouble(s.hi[ax] - s.lo[ax]) * rq(15, 140, 107);
      std::snprintf(what, sizeof what, "%s and cylinder %d", s.name, it);
      against(tc, *s.T, tbCylinder(c, ax, r, h0, h1), *s.m, toMixed(CylinderSolid{Cylinder{c, E[ax], r * r}, h0, h1}), what, s.n == RANDOM_N || (RANDOM_N >= 12 && it == 0));
    }
    std::snprintf(what, sizeof what, "%s, box", s.name); report(what, tb, now() - t0); CHECK(tb.solved >= s.n); total += tb.solved;
    std::snprintf(what, sizeof what, "%s, cylinder", s.name); report(what, tc, 0); CHECK(tc.solved >= s.n); t0 = now();
  }
  std::printf("  results that keep tangent edges (difference with a box): %d\n", withTwins); CHECK(6 * withTwins >= total);
  // two solids with tangent edges: the rounded box and the shaft moved into it
  { Tally t; rng.seed(20261210);  // (its own seed: the placements do not depend on how many came before)
    for (int it = 0; it < std::max(2, RANDOM_N / 3); ++it) {
      const Q x = rq(20, 380, 97), y = rq(20, 280, 97), r = rq(60, 110, 101), h = rq(250, 330, 103), z0 = rq(-150, 60, 107);
      const MixedSolid s0 = toMixed(CylinderSolid{Cylinder{v3(x, y, q(0)), EZ, r * r}, z0, z0 + h}); int ci = -1;
      for (size_t i = 0; i < s0.conics.size(); ++i) if (s0.conics[i].type == ConicType::Circle && s0.conics[i].center[2] == z0 + h) ci = (int)i;
      MixedSolid m; TbSolid T;
      try { m = filletRim(s0, ci, r * q(1, 3)); T = readTangent(m); } catch (const std::exception& e) { std::printf("    a moved shaft: %s\n", e.what()); continue; }
      std::snprintf(what, sizeof what, "rounded box and rounded shaft %d", it); against(t, tF, T, mF, m, what);
    }
    report("four rounded edges, a rounded shaft", t, now() - t0); CHECK(t.solved >= 3);
  }
}

// ---------------------------------------------------------------- 6. small pieces in large patches, narrow faces between straight edges
// (the lines across a patch that tell where a piece or a face lies: on a finer grid for a small piece, through straight edges too)
static void testSmall() {
  std::printf("[small pieces in large patches, narrow faces between straight edges]\n"); double t0 = now(); std::string why; char what[160];
  // (the small solids lie at the origin: the volume here is a sum in doubles over the faces, and far from the origin the
  //  sum for a small solid loses digits - 1/1000 across at 20 from the origin: 2e-9 of its volume, measured)
  const TbSolid big = box(q(-10), q(-10), q(-20), q(10), q(10), q(0));
  const TbSolid cyl = tbCylinder(O, 2, q(1), q(-1), q(1)); const MixedSolid mCyl = toMixed(CylinderSolid{Cylinder{O, EZ, q(1)}, q(-1), q(1)});
  auto capOf = [](double r, double depth) { const double h = r - depth; return PI * h * h * (3 * r - h) / 3; };  // (of a ball of radius r: the part beyond a plane at `depth` from its centre)
  // ---- 6a. known volumes
  { // a ball of radius 1/1000 through the top of a box of side 20: its circle spans 1/10000 of the patch of the plane (a line of the grid of 1/4096 passes it by)
    const Q r = q(1, 1000); const TbSolid b = tbBall(v3(q(1, 700), q(1, 900), q(1, 3000)), r); const double vb = 4 * PI * 1e-9 / 3, in = capOf(1e-3, 1.0 / 3000);
    const Three x = three(b, big);
    std::printf("  a ball of radius 1/1000 in the top of a box of side 20: n %.12g (formula %.12g, off by %.1e of the ball), d %.12g (off by %.1e), u off by %.1e of the box\n", x.vn, in, (x.vn - in) / vb, x.vd, (x.vd - (vb - in)) / vb, (x.vu - (8000 + vb - in)) / 8000);
    CHECK(std::fabs(x.vn - in) < 1e-9 * vb && std::fabs(x.vd - (vb - in)) < 1e-9 * vb && std::fabs(x.vu - (8000 + vb - in)) < 1e-12 * 8000); CHECK(tbCounts(x.n).faces == 2 && tbCounts(x.n).edges == 1 && tbCounts(x.u).faces == 7);
    const Three y = three(big, b); std::printf("    the other way round: n off by %.1e of the ball, d off by %.1e of the box%c", (y.vn - in) / vb, (y.vd - (8000 - in)) / 8000, 10);
    // (the box first: the circle is traced in the parameters of the plane's patch, where it is 1/10000 across, and the volume - a sum
    //  in doubles over the points of the edges - is good to 1e-5 of the ball only, measured 2.6e-6. The solid is the same.)
    CHECK(std::fabs(y.vn - in) < 1e-5 * vb && std::fabs(y.vd - (8000 - in)) < 1e-11 * 8000); CHECK(tbCounts(y.n).faces == 2 && tbCounts(y.n).edges == 1);
  }
  { // a narrow box through the tube of a cylinder: the face of the result on the tube is a strip between two straight edges (rulings) and
    // two short arcs, 1/157 of a patch wide - no edge crosses a side of a patch, and only the arcs (two points each) cross a line u = c
    const Q x0 = q(9, 10), y0 = q(1, 10), y1 = q(11, 100), z0 = q(1, 5), z1 = q(1, 2);
    auto F = [](double y) { return (y * std::sqrt(1 - y * y) + std::asin(y)) / 2; }; const double in = 0.3 * (F(0.11) - F(0.1) - 0.9 * 0.01), vbx = 1.1 * 0.01 * 0.3;
    const TbSolid nb = box(x0, y0, z0, q(2), y1, z1); const Three x = three(cyl, nb);
    std::printf("  a narrow box through the tube of a cylinder: n %.12g (formula %.12g, off by %.1e of the box), identities %.1e %.1e\n", x.vn, in, (x.vn - in) / vbx, x.vu + x.vn - 2 * PI - vbx, x.vd + x.vn - 2 * PI);
    CHECK(std::fabs(x.vn - in) < 1e-9 * vbx && std::fabs(x.vd - (2 * PI - in)) < 1e-11 && std::fabs(x.vu - (2 * PI + vbx - in)) < 1e-11); CHECK(tbCounts(x.n).faces == 6 && tbCounts(x.n).vertices == 8);
    const Three y = three(nb, cyl); CHECK(std::fabs(y.vn - in) < 1e-9 * vbx && std::fabs(y.vd - (vbx - in)) < 1e-9 * vbx);
  }
  std::printf("  (known volumes: %.1f s)\n", now() - t0); t0 = now();
  // ---- 6b. placements that must be refused
  { auto all = [&](const char* name, const TbSolid& A, const TbSolid& B) {
      bool ok = true; for (Op op : {Op::Union, Op::Intersection, Op::Difference}) { ok = refused([&] { tbBoolean(A, B, op); }, name, &why) && ok; ok = refused([&] { tbBoolean(B, A, op); }, name) && ok; }
      CHECK(ok); std::printf("  %-52s %s\n", name, why.substr(0, 200).c_str()); };
    all("a small ball that touches the top of the box", big, tbBall(v3(q(1, 700), q(1, 900), q(1, 1000)), q(1, 1000)));
    { // a narrow box with its top in the plane of the cylinder's cap: faces in one plane - solved since tb_flush.hpp, or refused; never another volume
      const TbSolid nb = box(q(9, 10), q(1, 10), q(1, 2), q(2), q(11, 100), q(1)); const double vb = 1.1 * 0.01 * 0.5, vn = 0.5 * simpson([](double y) { return std::sqrt(1 - y * y) - 0.9; }, 0.1, 0.11, 2000);
      const double expect[3] = {2 * PI + vb - vn, vn, 2 * PI - vn}; const Op ops[3] = {Op::Union, Op::Intersection, Op::Difference}; int n = 0; why.clear();
      for (int k = 0; k < 3; ++k) { try { const double v = vol(tbBoolean(cyl, nb, ops[k])); ++n; CHECK(std::fabs(v - expect[k]) < 1e-9 * 2 * PI); if (!(std::fabs(v - expect[k]) < 1e-9 * 2 * PI)) std::printf("    operation %d: %.15g, should be %.15g\n", k, v, expect[k]); }
        catch (const BoolError& e) { CHECK(e.stage == "unsupported"); why = e.what(); } }
      std::printf("  %-52s %d of 3 solved%s%s\n", "a narrow box with a face in the cylinder's cap", n, why.empty() ? "" : "; refused: ", why.substr(0, 160).c_str()); }
    all("a narrow box with an edge on the tube", cyl, box(q(3, 5), q(4, 5), q(1, 5), q(2), q(81, 100), q(1, 2)));  // ((3/5, 4/5) is on the circle)
    std::printf("  (refused placements: %.1f s)\n", now() - t0); t0 = now();
  }
  // ---- 6c. the referee: boolean() of mixed.hpp, the differences measured against the small solid
  std::mt19937 rng(20261211); auto ri = [&](int lo, int hi) { return (int)(rng() % (unsigned)(hi - lo + 1)) + lo; }; auto rq = [&](int lo, int hi, int den) { return q(ri(lo, hi), den); };
  int solved = 0, refusedN = 0, refereeRefused = 0; double worst = 0, worstId = 0; const Op ops[3] = {Op::Union, Op::Intersection, Op::Difference};
  auto small = [&](const TbSolid& S, const TbSolid& L, const MixedSolid& mS, const MixedSolid& mL, const char* name) {  // S op L: the intersection and the difference are small
    double v[3]; TbSolid R[3]; try { for (int k = 0; k < 3; ++k) { R[k] = tbBoolean(S, L, ops[k]); v[k] = vol(R[k]); } } catch (const BoolError& e) { if (e.stage == "internal") CHECK(false); std::printf("    %s: %s\n", name, e.what()); ++refusedN; return; }
    const double vs = vol(S), vl = vol(L); const double id1 = std::fabs(v[0] + v[1] - vs - vl) / vl, id2 = std::fabs(v[2] + v[1] - vs) / vs; worstId = std::max(worstId, std::max(id1, id2)); CHECK(id1 < 1e-9 && id2 < 1e-9);
    for (int k = 0; k < 3; ++k) { double ref; try { ref = volume(boolean(mS, mL, ops[k])); } catch (const std::exception&) { ++refereeRefused; byPoints1(S, L, R[k], ops[k], name); continue; }
      const double d = std::fabs(v[k] - ref) / (k == 0 ? vl : vs); worst = std::max(worst, d); ++solved; CHECK(d < 1e-9); if (!(d < 1e-9)) std::printf("    %s, operation %d: here %.15g, the referee %.15g\n", name, k, v[k], ref); }
  };
  for (int it = 0; it < RANDOM_N; ++it) {
    // a small ball at the origin, through a face of a box of side 20 (its centre within 0.8 of its radius of the face)
    const int ax = ri(0, 2), hiSide = ri(0, 1); const Q r = rq(5, 20, 9973); V3 c = v3(rq(-100, 100, 10007), rq(-100, 100, 10009), rq(-100, 100, 10037)); c[ax] = r * rq(-80, 80, 101);
    Q lo[3] = {q(-10), q(-10), q(-10)}, hi[3] = {q(10), q(10), q(10)}; lo[ax] = hiSide ? q(-20) : q(0); hi[ax] = hiSide ? q(0) : q(20);
    std::snprintf(what, sizeof what, "small ball %d", it); small(tbBall(c, r), box(lo[0], lo[1], lo[2], hi[0], hi[1], hi[2]), toMixed(BallSolid{Sphere{c, r * r}}), mBox(lo[0], lo[1], lo[2], hi[0], hi[1], hi[2]), what);
    // a narrow box through the tube of the cylinder (away from the seams of its patches, which lie on the axes)
    const Q y0 = rq(8, 80, 101), w = rq(1, 4, 211), x0 = rq(30, 55, 103), z0 = rq(-80, 20, 107), z1 = z0 + rq(10, 60, 109);
    std::snprintf(what, sizeof what, "narrow box %d", it); small(box(x0, y0, z0, q(2), y0 + w, z1), cyl, mBox(x0, y0, z0, q(2), y0 + w, z1), mCyl, what);
  }
  std::printf("  small balls in a big box, narrow boxes through a tube: %d operations solved by both, %d placements refused here, %d operations by the referee; the worst difference to the referee %.1e (of the small solid; of the large one for the union), the worst identity %.1e  (%.1f s)\n", solved, refusedN, refereeRefused, worst, worstId, now() - t0);
  CHECK(solved >= 4 * RANDOM_N);
}

// ---------------------------------------------------------------- 7. faces of the two solids in one plane (tb_flush.hpp)
// One operation three ways: the volume against a formula, the number of faces, and the volume of boolean() for the same solids.
static void flushCase(const char* name, const TbSolid& A, const TbSolid& B, const MixedSolid& mA, const MixedSolid& mB, double eu, double en, double ed, int fu, int fn, int fd) {
  const Op ops[3] = {Op::Union, Op::Intersection, Op::Difference}; const double e[3] = {eu, en, ed}; const int f[3] = {fu, fn, fd}; const double scale = std::max(vol(A), vol(B)), t0 = now();
  std::printf("  %-58s", name);
  for (int k = 0; k < 3; ++k) {
    TbSolid R; try { R = tbBoolean(A, B, ops[k]); } catch (const BoolError& x) { CHECK(false); std::printf(" %c refused: %s\n", "und"[k], x.what()); return; }
    const double v = vol(R); const int nf = R.faces.empty() ? 0 : (int)tbCounts(R).faces;
    double ref = -1; try { ref = volume(boolean(mA, mB, ops[k])); } catch (const std::exception&) {}
    std::printf(" %c %.10g (%d faces)", "und"[k], v, nf);
    const bool okV = std::fabs(v - e[k]) < 1e-9 * scale, okF = f[k] < 0 || nf == f[k], okR = ref >= 0 && std::fabs(v - ref) < 1e-9 * scale;
    CHECK(okV); CHECK(okF); CHECK(okR);
    if (!okV || !okF || !okR) std::printf(" [the formula %.12g, faces %d, the referee %.12g]", e[k], f[k], ref);
    if (!R.faces.empty()) CHECK(tbVolume(R).spread() < 1e-8 * std::max(1.0, scale));
  }
  std::printf("  (%.1f s)\n", now() - t0);
}
// refused, or the volume `expect` (what a placement next to a refused one must give: never another volume)
static int rightOrRefused(const char* name, const TbSolid& A, const TbSolid& B, Op op, double expect, std::string* why = nullptr) {
  try { const double v = vol(tbBoolean(A, B, op)); const bool ok = std::fabs(v - expect) < 1e-9 * std::max(1.0, std::max(vol(A), vol(B))); CHECK(ok); if (!ok) std::printf("    %s, operation %d: %.15g, should be %.15g\n", name, (int)op, v, expect); return 1; }
  catch (const BoolError& e) { if (why) *why = e.what(); const bool ok = e.stage == "unsupported" || e.stage == "input"; CHECK(ok); if (!ok) std::printf("    %s: %s\n", name, e.what()); return 0; }
}
static MixedSolid mPrism(const std::vector<std::array<Q, 2>>& P, const Q& z0, const Q& z1) { std::vector<std::pair<Q, Q>> l; for (const auto& p : P) l.push_back({p[0], p[1]}); return toMixed(makePrism({l}, z0, z1)); }
static void testFlush() {
  std::printf("[faces of the two solids in one plane: one surface for both, the edges of both in it cut by each other]\n");
  double t0 = now(); std::string why; char what[200];
  const TbSolid cube = box(q(0), q(0), q(0), q(2), q(2), q(2)); const MixedSolid mcube = mBox(q(0), q(0), q(0), q(2), q(2), q(2));
  auto bx = [&](const char* name, Q x0, Q y0, Q z0, Q x1, Q y1, Q z1, double eu, double en, double ed, int fu, int fn, int fd) { flushCase(name, cube, box(x0, y0, z0, x1, y1, z1), mcube, mBox(x0, y0, z0, x1, y1, z1), eu, en, ed, fu, fn, fd); };
  // ---- 7a. known volumes and numbers of faces
  bx("a box on a box (inside its top)", q(1, 2), q(1, 3), q(2), q(3, 2), q(5, 3), q(3), 8 + 4.0 / 3, 0, 8, 11, 0, 6);
  bx("a box on a box, overhanging", q(1), q(1), q(2), q(3), q(3), q(3), 12, 0, 8, 12, 0, 6);
  bx("a box on a box, the sides flush too", q(0), q(0), q(2), q(2), q(2), q(3), 12, 0, 8, 6, 0, 6);
  bx("a box on a box, one side flush", q(0), q(1, 2), q(2), q(1), q(3, 2), q(3), 9, 0, 8, 10, 0, 6);
  bx("two boxes side by side", q(2), q(0), q(0), q(3), q(2), q(2), 12, 0, 8, 6, 0, 6);
  bx("two boxes on one plane, overlapping", q(1), q(1), q(0), q(3), q(3), q(1), 11, 1, 7, 11, 6, 9);
  bx("a box in the corner of a box (three planes)", q(0), q(0), q(0), q(1), q(1), q(1), 8, 1, 7, 6, 6, 9);
  bx("a box in an edge of a box (four planes)", q(0), q(0), q(0), q(2), q(1), q(1), 8, 2, 6, 6, 6, 8);
  bx("a slab through a box (its four sides)", q(0), q(0), q(1, 2), q(2), q(2), q(1), 8, 2, 6, 6, 6, 12);  // (the difference: the box below the slab and the box above it, 6 faces each - since 2026-12-19; before, 8: each of the four sides one face of two rectangles)
  bx("the same box twice", q(0), q(0), q(0), q(2), q(2), q(2), 8, 8, 0, 6, 6, 0);
  { const TbSolid b = box(q(0), q(0), q(0), q(1), q(1), q(1)); const MixedSolid mb = mBox(q(0), q(0), q(0), q(1), q(1), q(1)); flushCase("... the small box first: nothing is left of it", b, cube, mb, mcube, 8, 1, 0, 6, 6, 0); }
  { // an L (the square [0, 4]^2 without [2, 4]^2, between z = 0 and z = 1) and boxes in its notch
    const std::vector<std::array<Q, 2>> P = {{q(0), q(0)}, {q(4), q(0)}, {q(4), q(2)}, {q(2), q(2)}, {q(2), q(4)}, {q(0), q(4)}}; const TbSolid L = tbPrism(P, q(0), q(1)); const MixedSolid mL = mPrism(P, q(0), q(1));
    flushCase("an L and the box that fills its notch", L, box(q(2), q(2), q(0), q(4), q(4), q(1)), mL, mBox(q(2), q(2), q(0), q(4), q(4), q(1)), 16, 0, 12, 6, 0, 8);
    flushCase("an L and a box in its notch, taller and longer", L, box(q(2), q(2), q(0), q(3), q(5), q(2)), mL, mBox(q(2), q(2), q(0), q(3), q(5), q(2)), 18, 0, 12, -1, 0, 8);
    flushCase("an L and a box over its inner corner", L, box(q(1), q(1), q(0), q(3), q(3), q(1)), mL, mBox(q(1), q(1), q(0), q(3), q(3), q(1)), 13, 3, 9, -1, -1, -1);
    // a box on the L, flush with its two inner sides: in the union the faces in the planes x = 2 and y = 2 are two pieces each that meet
    // in one point, (2, 2, 1) - a face whose edges pass twice through a vertex, which a TbSolid does not hold (refused); the other two are solved
    { const TbSolid b = box(q(0), q(0), q(1), q(2), q(2), q(2)); const int n = rightOrRefused("a step on the L", L, b, Op::Union, 16, &why);
      CHECK(rightOrRefused("a step on the L", L, b, Op::Intersection, 0) == 1); CHECK(rightOrRefused("a step on the L", L, b, Op::Difference, 12) == 1);
      std::printf("  %-58s n and d solved; u %s%.100s\n", "a step: a box on the L, flush with its inner sides", n ? "solved" : "refused: ", n ? "" : why.c_str()); } }
  { // a prism over a triangle on the top of the cube: a vertex on an edge of the cube, a vertex on a corner of it (in the common plane)
    const std::vector<std::array<Q, 2>> T1 = {{q(2), q(1)}, {q(1, 2), q(3, 2)}, {q(1, 2), q(1, 2)}}, T2 = {{q(2), q(2)}, {q(1, 2), q(3, 2)}, {q(1), q(1, 2)}}, T3 = {{q(3), q(1)}, {q(1, 2), q(5, 2)}, {q(1, 2), q(1, 2)}};
    flushCase("a prism on a box, its edges across those of the top", cube, tbPrism(T3, q(2), q(3)), mcube, mPrism(T3, q(2), q(3)), 10.5, 0, 8, -1, 0, 6);
    // a vertex of the prism on an edge (on a corner) of the top: its upright edge lies in the plane of a side of the cube, which is no face of the prism -
    // three planes through one line (refused, by that name; never another volume)
    int n = 0; why.clear(); const TbSolid p1 = tbPrism(T1, q(2), q(3)), p2 = tbPrism(T2, q(2), q(3)), p3 = tbPrism(T1, q(1), q(2));
    n += rightOrRefused("prism, vertex on an edge", cube, p1, Op::Union, 8.75, &why); n += rightOrRefused("prism, vertex on a corner", cube, p2, Op::Union, 8.875, &why); n += rightOrRefused("prism in the box", cube, p3, Op::Difference, 7.25, &why); n += rightOrRefused("prism in the box", cube, p3, Op::Intersection, 0.75, &why);
    std::printf("  %-58s %d of 4 solved%s%.120s\n", "a prism, an upright edge of it in a side of the box", n, why.empty() ? "" : "; refused: ", why.c_str()); }
  { // cylinders with a cap in a face of the cube
    const double c = PI / 4;
    flushCase("a cylinder standing on a box", cube, tbCylinder(v3(q(1), q(1), q(2)), 2, q(1, 2), q(0), q(1)), mcube, mCylZ(q(1), q(1), q(1, 2), q(2), q(3)), 8 + c, 0, 8, 8, 0, 6);
    flushCase("... the cylinder first", tbCylinder(v3(q(1), q(1), q(2)), 2, q(1, 2), q(0), q(1)), cube, mCylZ(q(1), q(1), q(1, 2), q(2), q(3)), mcube, 8 + c, 0, c, 8, 0, 3);
    flushCase("a cylinder in a box, its cap in the top", cube, tbCylinder(v3(q(1), q(1), q(1)), 2, q(1, 2), q(0), q(1)), mcube, mCylZ(q(1), q(1), q(1, 2), q(1), q(2)), 8, c, 8 - c, 6, 3, 8);
    const double in = discBelow(0.5, -0.125);  // (the part x < 2 of the disc round x = 17/8: what of the cylinder is in the cube, per unit of height)
    flushCase("a cylinder on a box, over an edge of the top", cube, tbCylinder(v3(q(17, 8), q(1), q(2)), 2, q(1, 2), q(0), q(1)), mcube, mCylZ(q(17, 8), q(1), q(1, 2), q(2), q(3)), 8 + c, 0, 8, -1, 0, 6);
    flushCase("a cylinder through a side of a box, its cap in the top", cube, tbCylinder(v3(q(17, 8), q(1), q(1)), 2, q(1, 2), q(0), q(1)), mcube, mCylZ(q(17, 8), q(1), q(1, 2), q(1), q(2)), 8 + c - in, in, 8 - in, -1, 4, -1); }
  TbSolid plate; MixedSolid mPlate;
  { // plates with a hole, one on the other
    auto holed = [&](Q x0, Q y0, Q z0, Q x1, Q y1, Q z1, Q cx, Q cy, Q r, TbSolid& T, MixedSolid& m) { T = tbBoolean(box(x0, y0, z0, x1, y1, z1), tbCylinder(v3(cx, cy, z0), 2, r, q(-1), z1 - z0 + q(1)), Op::Difference); m = boolean(mBox(x0, y0, z0, x1, y1, z1), mCylZ(cx, cy, r, z0 - q(1), z1 + q(1)), Op::Difference); };
    TbSolid p2, p3, p4; MixedSolid m2, m3, m4;
    holed(q(0), q(0), q(0), q(6), q(4), q(1), q(2), q(2), q(1), plate, mPlate); holed(q(0), q(0), q(1), q(6), q(4), q(2), q(5, 2), q(2), q(1), p2, m2);
    holed(q(0), q(0), q(1), q(6), q(4), q(2), q(2), q(2), q(1), p3, m3); holed(q(1, 2), q(0), q(1), q(5), q(7, 2), q(2), q(2), q(2), q(1, 2), p4, m4);
    CHECK(near(vol(plate), 24 - PI));
    flushCase("two plates with holes, the holes shifted", plate, p2, mPlate, m2, 2 * (24 - PI), 0, 24 - PI, 10, 0, 7);
    flushCase("two plates with holes, a smaller hole in the other", plate, p4, mPlate, m4, 24 - PI + 15.75 - PI / 4, 0, 24 - PI, -1, 0, 7);
    (void)p3; (void)m3; }  // (the same hole in both - the two tubes are one cylinder: tests 8)
  { // a box with a rounded edge (a tangent edge on each side of the rounding) and boxes against its faces
    const MixedSolid mE = roundedEdge(q(4), q(3), q(2), q(1)); const TbSolid tE = readTangent(mE); const double vE = 24 - 2 * (1 - PI / 4);
    flushCase("a rounded box and a box against its far side", tE, box(q(4), q(0), q(0), q(6), q(3), q(2)), mE, mBox(q(4), q(0), q(0), q(6), q(3), q(2)), vE + 12, 0, vE, 7, 0, 7);
    flushCase("a rounded box and a box on its top", tE, box(q(3, 2), q(1, 2), q(2), q(3), q(5, 2), q(3)), mE, mBox(q(3, 2), q(1, 2), q(2), q(3), q(5, 2), q(3)), vE + 3, 0, vE, 12, 0, 7);
    flushCase("a rounded box and a box against the face next to the rounding", tE, box(q(-2), q(3, 2), q(0), q(0), q(5, 2), q(2)), mE, mBox(q(-2), q(3, 2), q(0), q(0), q(5, 2), q(2)), vE + 4, 0, vE, -1, 0, 7);
    flushCase("a rounded box and a box on its top, over the rounding", tE, box(q(-1), q(-1), q(2), q(3), q(5, 2), q(3)), mE, mBox(q(-1), q(-1), q(2), q(3), q(5, 2), q(3)), vE + 14, 0, vE, -1, 0, 7);
    // a box against the face next to the rounding and over the line where the rounding leaves that face: refused, or right
    const int n = rightOrRefused("over the tangent line", tE, box(q(-2), q(1, 2), q(0), q(0), q(5, 2), q(2)), Op::Union, vE + 8, &why);
    std::printf("  %-58s %s%.110s\n", "a rounded box and a box over the line of tangency", n ? "solved" : "refused: ", n ? "" : why.c_str()); }
  { // the result of one operation as the operand of the next
    const TbSolid u = tbBoolean(cube, box(q(1, 2), q(1, 3), q(2), q(3, 2), q(5, 3), q(3)), Op::Union); const MixedSolid mu = boolean(mcube, mBox(q(1, 2), q(1, 3), q(2), q(3, 2), q(5, 3), q(3)), Op::Union);
    flushCase("(a box on a box) and a box beside the upper one", u, box(q(3, 2), q(1, 3), q(2), q(2), q(5, 3), q(3)), mu, mBox(q(3, 2), q(1, 3), q(2), q(2), q(5, 3), q(3)), 8 + 4.0 / 3 + 2.0 / 3, 0, 8 + 4.0 / 3, -1, 0, 11);
    flushCase("(a box on a box) and a box flush with both", u, box(q(0), q(0), q(1), q(2), q(1), q(3)), mu, mBox(q(0), q(0), q(1), q(2), q(1), q(3)), 8 + 4.0 / 3 + 2 - 2.0 / 3, 2 + 2.0 / 3, 8 + 4.0 / 3 - 2 - 2.0 / 3, -1, -1, -1); }
  std::printf("  (known solutions: %.1f s)\n", now() - t0); t0 = now();
  // ---- 7b. what is refused, and what lies next to it
  { // the solids meet in an edge only, in a corner only: the union is not a solid with every edge between two faces (refused); nothing in common; A - B is A
    const TbSolid e = box(q(2), q(2), q(0), q(3), q(3), q(2)), c = box(q(2), q(2), q(2), q(3), q(3), q(3)), e2 = box(q(2), q(1, 2), q(2), q(3), q(3, 2), q(3));
    for (const auto& x : {std::make_pair("two boxes that share an edge only", &e), std::make_pair("two boxes that share a corner only", &c), std::make_pair("a box on a box, on a line of its top only", &e2)}) {
      CHECK(refused([&] { tbBoolean(cube, *x.second, Op::Union); }, x.first, &why)); CHECK(refused([&] { tbBoolean(*x.second, cube, Op::Union); }, x.first));
      const int a = rightOrRefused(x.first, cube, *x.second, Op::Intersection, 0), b = rightOrRefused(x.first, cube, *x.second, Op::Difference, 8);
      std::printf("  %-58s the union refused: %.90s; n %s, d %s\n", x.first, why.c_str(), a ? "empty" : "refused", b ? "A" : "refused"); } }
  { // in the common plane, a circle that touches an edge: the cap of a cylinder inside the top of the cube, touching its edge x = 2
    const TbSolid c = tbCylinder(v3(q(3, 2), q(1), q(2)), 2, q(1, 2), q(0), q(1)); int n = 0; why.clear();
    n += rightOrRefused("circle touching an edge", cube, c, Op::Union, 8 + PI / 4, &why); n += rightOrRefused("circle touching an edge", cube, c, Op::Intersection, 0, &why); n += rightOrRefused("circle touching an edge", c, cube, Op::Difference, PI / 4, &why);
    std::printf("  %-58s %d of 3 solved%s%.110s\n", "a cylinder on a box, its circle touching an edge", n, why.empty() ? "" : "; refused: ", why.c_str());
    const TbSolid c2 = tbCylinder(v3(q(3, 2), q(1), q(1)), 2, q(1, 2), q(0), q(1)); n = 0; why.clear();  // (the tube touches the face x = 2 from inside)
    for (Op op : {Op::Union, Op::Intersection, Op::Difference}) n += rightOrRefused("tube touching a face", cube, c2, op, op == Op::Union ? 8 : op == Op::Intersection ? PI / 4 : 8 - PI / 4, &why);
    std::printf("  %-58s %d of 3 solved%s%.110s\n", "a cylinder in a box, cap in the top, the tube touching", n, why.empty() ? "" : "; refused: ", why.c_str()); }
  // (two cylinders on one tube, one on the other - a curved surface in common: tests 8)
  { // nearly flush: 2^-40 above the top, 2^-40 below it. No plane in common: the answer is the exact one (or a refusal), never the flush one
    const Q eps = q(1, 1LL << 40); const double e = std::ldexp(1.0, -40);
    const TbSolid up = box(q(1, 2), q(1, 3), q(2) + eps, q(3, 2), q(5, 3), q(3)), down = box(q(1, 2), q(1, 3), q(2) - eps, q(3, 2), q(5, 3), q(3)); int n = 0; why.clear();
    n += rightOrRefused("2^-40 above", cube, up, Op::Union, 8 + 4.0 / 3 * (1 - e), &why); n += rightOrRefused("2^-40 above", cube, up, Op::Intersection, 0, &why); n += rightOrRefused("2^-40 above", cube, up, Op::Difference, 8, &why);
    n += rightOrRefused("2^-40 below", cube, down, Op::Union, 8 + 4.0 / 3, &why); n += rightOrRefused("2^-40 below", cube, down, Op::Difference, 8 - 4.0 / 3 * e, &why);
    try { const TbSolid R = tbBoolean(cube, down, Op::Intersection); const double v = vol(R); ++n; CHECK(tbCounts(R).faces == 6); CHECK(std::fabs(v - 4.0 / 3 * e) < 1e-6 * e); std::printf("  the slab of 2^-40 between two nearly flush boxes: volume %.6g (the formula %.6g), %zu faces\n", v, 4.0 / 3 * e, tbCounts(R).faces); }
    catch (const BoolError& x) { CHECK(x.stage == "unsupported"); why = x.what(); }
    std::printf("  %-58s %d of 6 solved%s%.110s\n", "a box 2^-40 above / below the top of a box", n, why.empty() ? "" : "; refused: ", why.c_str()); }
  std::printf("  (refused and next to refused: %.1f s)\n", now() - t0); t0 = now();
  // ---- 7c. random placements against boolean(), the identities, and results as operands
  std::mt19937 rng(20261209); auto ri = [&](int lo, int hi) { return (int)(rng() % (unsigned)(hi - lo + 1)) + lo; };
  // an interval for B against [a0, a1] of A: 0 across the upper end, 1 the same lower end, 2 the same upper end, 3 on top (from a1 up), 4 inside, 5 the same interval, 6 across the lower end
  auto against1 = [&](int mode, const Q& a0, const Q& a1, Q& b0, Q& b1) { const Q len = a1 - a0, f = q(ri(10, 80), 97), g = q(ri(10, 90), 89);
    switch (mode) { case 0: b0 = a0 + len * f; b1 = a1 + len * g; break; case 1: b0 = a0; b1 = a0 + len * (f + g); break; case 2: b1 = a1; b0 = a1 - len * (f + g); break; case 3: b0 = a1; b1 = a1 + len * g; break;
      case 4: b0 = a0 + len * f * q(1, 2); b1 = b0 + len * g * q(1, 2); break; case 5: b0 = a0; b1 = a1; break; default: b0 = a0 - len * g; b1 = a0 + len * f; } };
  auto modes = [&](int m[3]) { for (;;) { int flush = 0, top = 0; for (int k = 0; k < 3; ++k) { m[k] = ri(0, 6); flush += m[k] == 1 || m[k] == 2 || m[k] == 3 || m[k] == 5; top += m[k] == 3; } if (flush >= 1 && top <= 1) return; } };  // (a plane in common; not two solids that meet in an edge only)
  { // two boxes
    Tally t;
    for (int it = 0; it < 3 * RANDOM_N; ++it) {
      Q a[6], b[6]; int m[3]; modes(m); for (int k = 0; k < 3; ++k) { a[k] = q(ri(-60, 20), 97); a[k + 3] = a[k] + q(ri(40, 160), 89); against1(m[k], a[k], a[k + 3], b[k], b[k + 3]); }
      std::snprintf(what, sizeof what, "flush boxes %d (%d %d %d)", it, m[0], m[1], m[2]);
      const TbSolid A = box(a[0], a[1], a[2], a[3], a[4], a[5]), B = box(b[0], b[1], b[2], b[3], b[4], b[5]); const MixedSolid mA = mBox(a[0], a[1], a[2], a[3], a[4], a[5]), mB = mBox(b[0], b[1], b[2], b[3], b[4], b[5]);
      if (it % 2) against(t, B, A, mB, mA, what); else against(t, A, B, mA, mB, what);
    }
    report("box, box (planes in common)", t, now() - t0); CHECK(t.solved >= 8 * RANDOM_N); CHECK(t.refusedN == 0); t0 = now();
  }
  { // an L and a box: the corners of the box at corners of the L, on its sides, anywhere
    Tally t; const std::vector<std::array<Q, 2>> P = {{q(0), q(0)}, {q(4), q(0)}, {q(4), q(2)}, {q(2), q(2)}, {q(2), q(4)}, {q(0), q(4)}}; const TbSolid L = tbPrism(P, q(0), q(1)); const MixedSolid mL = mPrism(P, q(0), q(1));
    auto pick = [&](Q& lo, Q& hi) { const Q grid[3] = {q(0), q(2), q(4)}; for (;;) { lo = ri(0, 2) ? grid[ri(0, 2)] : q(ri(-40, 380), 97); hi = ri(0, 2) ? grid[ri(0, 2)] : q(ri(20, 440), 89); if (lo < hi) return; } };
    for (int it = 0; it < 2 * RANDOM_N; ++it) {
      Q b[6]; pick(b[0], b[3]); pick(b[1], b[4]); const int mz = ri(0, 3) == 0 ? 0 : ri(1, 5); against1(mz, q(0), q(1), b[2], b[5]);
      std::snprintf(what, sizeof what, "L and box %d [%g, %g] x [%g, %g] x [%g, %g]", it, b[0].toDouble(), b[3].toDouble(), b[1].toDouble(), b[4].toDouble(), b[2].toDouble(), b[5].toDouble());
      against(t, L, box(b[0], b[1], b[2], b[3], b[4], b[5]), mL, mBox(b[0], b[1], b[2], b[3], b[4], b[5]), what);
    }
    report("an L, box (planes in common)", t, now() - t0); CHECK(t.solved >= 3 * RANDOM_N); t0 = now();
  }
  { // a plate with a hole and a box or a cylinder on it, in it, against its side
    Tally t;
    for (int it = 0; it < 2 * RANDOM_N; ++it) {
      const int kind = it % 4;
      if (kind == 0 || kind == 2) { Q b[6]; int m[3] = {ri(0, 6), ri(0, 6), kind == 0 ? 3 : ri(1, 2)}; if (m[0] == 3) m[0] = 4; if (m[1] == 3) m[1] = 4;
        const Q lo[3] = {q(0), q(0), q(0)}, hi[3] = {q(6), q(4), q(1)}; for (int k = 0; k < 3; ++k) against1(m[k], lo[k], hi[k], b[k], b[k + 3]);
        std::snprintf(what, sizeof what, "plate with a hole and box %d (%d %d %d)", it, m[0], m[1], m[2]); against(t, plate, box(b[0], b[1], b[2], b[3], b[4], b[5]), mPlate, mBox(b[0], b[1], b[2], b[3], b[4], b[5]), what); }
      else { const Q cx = q(ri(60, 520), 97), cy = q(ri(60, 300), 89), r = q(ri(20, 60), 83), h = q(ri(30, 90), 71) + (kind == 1 ? q(0) : q(1)); const Q z0 = kind == 1 ? q(1) : q(0);  // (on the plate; or from its lower face up through it)
        std::snprintf(what, sizeof what, "plate with a hole and cylinder %d (%g, %g) r %g from %g", it, cx.toDouble(), cy.toDouble(), r.toDouble(), z0.toDouble());
        against(t, plate, tbCylinder(v3(cx, cy, z0), 2, r, q(0), h, 4), mPlate, mCylZ(cx, cy, r, z0, z0 + h), what); }
    }
    report("a plate with a hole, box / cylinder", t, now() - t0); CHECK(t.solved >= 3 * RANDOM_N); t0 = now();
  }
  { // a cylinder with a cap in a face of a box (on it, or in it), along any of the three axes
    Tally t; const V3 E[3] = {EX, EY, EZ};
    for (int it = 0; it < 2 * RANDOM_N; ++it) {
      Q a[6]; for (int k = 0; k < 3; ++k) { a[k] = q(ri(-90, 10), 97); a[k + 3] = a[k] + q(ri(100, 200), 89); }
      const int ax = ri(0, 2), up = ri(0, 1), on = ri(0, 1); V3 c = v3(q(ri(-40, 160), 83), q(ri(-40, 160), 79), q(ri(-40, 160), 73)); c[ax] = up ? a[ax + 3] : a[ax]; const Q r = q(ri(20, 70), 71), h = q(ri(20, 60), 67);
      const Q h0 = (up == on) ? q(0) : -h, h1 = (up == on) ? h : q(0);  // (on: outside the box, from the face away; otherwise into the box)
      std::snprintf(what, sizeof what, "box and cylinder with a cap in a face %d (axis %d, %s, %s)", it, ax, up ? "upper" : "lower", on ? "on" : "in");
      against(t, box(a[0], a[1], a[2], a[3], a[4], a[5]), tbCylinder(c, ax, r, h0, h1), mBox(a[0], a[1], a[2], a[3], a[4], a[5]), toMixed(CylinderSolid{Cylinder{c, E[ax], r * r}, h0, h1}), what);
    }
    report("box, cylinder (a cap in a face)", t, now() - t0); CHECK(t.solved >= 3 * RANDOM_N); t0 = now();
  }
  { // results as operands: with U = A u B, I = A n B, D = A - B of two boxes across each other (no plane in common), every pair of them has planes in common
    int solved = 0, refusedN = 0; double worst = 0; std::map<std::string, int> whyN;
    for (int it = 0; it < RANDOM_N; ++it) {
      Q a[6], b[6]; for (int k = 0; k < 3; ++k) { a[k] = q(ri(-60, 20), 97); a[k + 3] = a[k] + q(ri(40, 160), 89); against1(k == it % 3 ? 4 : 0, a[k], a[k + 3], b[k], b[k + 3]); }
      const TbSolid A = box(a[0], a[1], a[2], a[3], a[4], a[5]), B = box(b[0], b[1], b[2], b[3], b[4], b[5]); const double va = vol(A), vb = vol(B);
      const TbSolid U = tbBoolean(A, B, Op::Union), I = tbBoolean(A, B, Op::Intersection), D = tbBoolean(A, B, Op::Difference); const double vu = vol(U), vi = vol(I), vd = vol(D), scale = std::max(va, vb);
      struct Again { const char* name; const TbSolid *X, *Y; Op op; double expect; int faces; };
      const Again list[] = {{"(A - B) u (A n B) = A", &D, &I, Op::Union, va, 6}, {"(A u B) - B = A - B", &U, &B, Op::Difference, vd, -1}, {"(A u B) n A = A", &U, &A, Op::Intersection, va, 6}, {"(A u B) - A = B - A", &U, &A, Op::Difference, vb - vi, -1},
                            {"(A - B) n (A n B) = nothing", &D, &I, Op::Intersection, 0, 0}, {"(A - B) u B = A u B", &D, &B, Op::Union, vu, -1}, {"A - (A n B) = A - B", &A, &I, Op::Difference, vd, -1}, {"(A n B) u A = A", &I, &A, Op::Union, va, 6}};
      for (const Again& g : list) {
        try { const TbSolid R = tbBoolean(*g.X, *g.Y, g.op); const double v = vol(R), d = std::fabs(v - g.expect) / scale; worst = std::max(worst, d); ++solved; const int nf = R.faces.empty() ? 0 : (int)tbCounts(R).faces;
          CHECK(d < 1e-9); CHECK(g.faces < 0 || nf == g.faces); if (!(d < 1e-9) || !(g.faces < 0 || nf == g.faces)) std::printf("    boxes %d, %s: volume %.15g, should be %.15g; faces %d, should be %d\n", it, g.name, v, g.expect, nf, g.faces); }
        catch (const BoolError& e) { if (e.stage == "internal") { CHECK(false); std::printf("    boxes %d, %s: %s\n", it, g.name, e.what()); } ++refusedN; ++whyN[std::string(g.name) + ": " + e.what()]; }
      }
    }
    std::printf("  %-34s %d operations solved, %d refused; the worst difference to what the first operations say %.1e (relative)  (%.1f s)\n", "results as operands (boxes)", solved, refusedN, worst, now() - t0);
    for (const auto& kv : whyN) std::printf("      refused x%d: %.160s\n", kv.second, kv.first.c_str());
    CHECK(solved >= 6 * RANDOM_N);
  }
}

// ---------------------------------------------------------------- 8. one curved surface of both solids (the same cylinder)
static void testCurved() {
  std::printf("== one cylinder of both solids (a shaft in its hole, cylinders of one radius round one axis)\n");
  auto holed = [&](Q x0, Q y0, Q z0, Q x1, Q y1, Q z1, Q cx, Q cy, Q r, TbSolid& T, MixedSolid& m) { T = tbBoolean(box(x0, y0, z0, x1, y1, z1), tbCylinder(v3(cx, cy, z0), 2, r, q(-1), z1 - z0 + q(1)), Op::Difference); m = boolean(mBox(x0, y0, z0, x1, y1, z1), mCylZ(cx, cy, r, z0 - q(1), z1 + q(1)), Op::Difference); };
  TbSolid plate; MixedSolid mPlate; holed(q(0), q(0), q(0), q(6), q(4), q(1), q(2), q(2), q(1), plate, mPlate);
  const double vp = 24 - PI;
  { // the shaft that fits the hole
    flushCase("a shaft through its hole, longer than the plate", plate, tbCylinder(v3(q(2), q(2), q(0)), 2, q(1), q(-1), q(2), 3), mPlate, mCylZ(q(2), q(2), q(1), q(-1), q(2)), 24 + 2 * PI, 0, vp, 10, 0, 7);  // (the union: the shaft's tube below the plate and above it, a face each - since 2026-12-19; before, 9: one face of two bands)
    flushCase("a shaft as long as its hole (a plate without a hole)", plate, tbCylinder(v3(q(2), q(2), q(0)), 2, q(1), q(0), q(1), 3), mPlate, mCylZ(q(2), q(2), q(1), q(0), q(1)), 24, 0, vp, 6, 0, 7);
    flushCase("a shaft in its hole, one end in the face of the plate", plate, tbCylinder(v3(q(2), q(2), q(0)), 2, q(1), q(0), q(2), 3), mPlate, mCylZ(q(2), q(2), q(1), q(0), q(2)), 24 + PI, 0, vp, 8, 0, 7);
    flushCase("a shaft in its hole, shorter than the hole", plate, tbCylinder(v3(q(2), q(2), q(0)), 2, q(1), q(1, 4), q(3, 4), 3), mPlate, mCylZ(q(2), q(2), q(1), q(1, 4), q(3, 4)), 24 - PI / 2, 0, vp, -1, 0, 7);
    flushCase("a shaft half in its hole", plate, tbCylinder(v3(q(2), q(2), q(0)), 2, q(1), q(1, 2), q(5, 2), 3), mPlate, mCylZ(q(2), q(2), q(1), q(1, 2), q(5, 2)), 24 - PI / 2 + 3 * PI / 2, 0, vp, -1, 0, 7);
  }
  { // cylinders of one radius round one axis
    const TbSolid A = tbCylinder(O, 2, q(1), q(0), q(2)); const MixedSolid mA = mCylZ(q(0), q(0), q(1), q(0), q(2));
    flushCase("two cylinders, one axis and radius, shifted", A, tbCylinder(O, 2, q(1), q(1), q(3), 5), mA, mCylZ(q(0), q(0), q(1), q(1), q(3)), 3 * PI, PI, PI, 3, 3, 3);
    flushCase("two cylinders on one tube, overlapping", tbCylinder(O, 2, q(1), q(-1), q(1)), tbCylinder(O, 2, q(1), q(0), q(3), 4), mCylZ(q(0), q(0), q(1), q(-1), q(1)), mCylZ(q(0), q(0), q(1), q(0), q(3)), 4 * PI, PI, PI, 3, 3, 3);
    flushCase("two cylinders, one axis and radius, one on the other", A, tbCylinder(O, 2, q(1), q(2), q(3), 5), mA, mCylZ(q(0), q(0), q(1), q(2), q(3)), 3 * PI, 0, 2 * PI, 3, 0, 3);
    flushCase("two cylinders, one axis and radius, one within", A, tbCylinder(O, 2, q(1), q(1, 2), q(3, 2), 5), mA, mCylZ(q(0), q(0), q(1), q(1, 2), q(3, 2)), 2 * PI, PI, PI, 3, 3, -1);
    flushCase("the same cylinder twice", A, tbCylinder(O, 2, q(1), q(0), q(2), 5), mA, mA, 2 * PI, 2 * PI, 0, 3, 3, 0);
    flushCase("two cylinders, one axis and radius, apart", A, tbCylinder(O, 2, q(1), q(3), q(4), 5), mA, mCylZ(q(0), q(0), q(1), q(3), q(4)), 3 * PI, 0, 2 * PI, 6, 0, 3);  // (6 faces: two cylinders, 3 faces each - since 2026-12-19; before, 5: the two tubes were one face of the one cylinder)
    // (what tests 7 refused before: the cylinders with a cap in one plane as well, the tubes of two plates)
    flushCase("two cylinders of one tube, cap on cap, other patches", tbCylinder(O, 2, q(1), q(-1), q(1)), tbCylinder(O, 2, q(1), q(1), q(3), 4), mCylZ(q(0), q(0), q(1), q(-1), q(1)), mCylZ(q(0), q(0), q(1), q(1), q(3)), 4 * PI, 0, 2 * PI, 3, 0, 3);
    TbSolid p3; MixedSolid m3; holed(q(0), q(0), q(1), q(6), q(4), q(2), q(2), q(2), q(1), p3, m3);
    flushCase("two plates with the same hole (one tube)", plate, p3, mPlate, m3, 2 * vp, 0, vp, 7, 0, 7);
    TbSolid p5; MixedSolid m5; holed(q(1, 2), q(1, 2), q(1, 2), q(5), q(7, 2), q(3), q(2), q(2), q(1), p5, m5);
    flushCase("two plates with the same hole, one through the other", plate, p5, mPlate, m5, vp + (13.5 - PI) * 2.5 - (13.5 - PI) * 0.5, (13.5 - PI) * 0.5, vp - (13.5 - PI) * 0.5, -1, -1, -1);
  }
  double t0 = now(); std::string why;
  { // ---- nearly one cylinder: the radius 2^-40 larger, the axis leaning by 2^-40. Not one surface: the exact answer or a refusal,
    //      and never the answer of one surface (told by the number of faces: the volumes agree to 1e-11)
    const Q eps = q(1, 1LL << 40);
    auto leaning = [&](const V3& c, const Q& r, const Q& h0, const Q& h1, const Q& lean) {  // (circles in planes z = const round the line c + t (lean, 0, 1))
      const V3 d = v3(lean, q(0), q(1)); TbSpec sp; const double rd = r.toDouble();
      sp.surfaces.push_back(extrude(circleAt(c + d * (h0 - r), EX, EY, r), d * (h1 - h0 + r * q(2))).patches());
      sp.surfaces.push_back({tbPlane(EZ, dot(EZ, c) + h0, c, 3 * rd, 11)}); sp.surfaces.push_back({tbPlane(EZ, dot(EZ, c) + h1, c, 3 * rd, 12)});
      const int sg = signFrom(sp.surfaces[0], d3(c + d * ((h0 + h1) * q(1, 2))));
      sp.faces = {{0, sg}, {1, -1}, {2, 1}}; sp.tol = 1e-7 * rd;
      sp.edges.push_back(closedEdge(0, 1, 1, -sg, circlePts(d3(c + d * h0), d3(EX), d3(EY), rd)));
      sp.edges.push_back(closedEdge(0, 2, -1, -sg, circlePts(d3(c + d * h1), d3(EX), d3(EY), rd)));
      return tbBuild(sp); };
    const TbSolid A = tbCylinder(O, 2, q(1), q(0), q(2));
    struct Near { const char* name; TbSolid P, Q_; double e[3]; int flushFaces; };
    std::vector<Near> ns;
    ns.push_back({"cylinders shifted, the radius of one 2^-40 larger", A, tbCylinder(O, 2, q(1) + eps, q(1), q(3), 5), {3 * PI, PI, PI}, 3});
    ns.push_back({"cylinders shifted, the axis of one leaning by 2^-40", A, leaning(O, q(1), q(1), q(3), eps), {3 * PI, PI, PI}, 3});
    ns.push_back({"a shaft 2^-40 thinner than its hole", plate, tbCylinder(v3(q(2), q(2), q(0)), 2, q(1) - eps, q(-1), q(2), 3), {24 + 2 * PI, 0, vp}, 9});
    ns.push_back({"a shaft 2^-40 thicker than its hole", plate, tbCylinder(v3(q(2), q(2), q(0)), 2, q(1) + eps, q(-1), q(2), 3), {24 + 2 * PI, 0, vp}, 9});
    ns.push_back({"a shaft in its hole, leaning by 2^-40", plate, leaning(v3(q(2), q(2), q(0)), q(1), q(-1), q(2), eps), {24 + 2 * PI, 0, vp}, 9});
    for (const Near& n : ns) { int solvedN = 0; why.clear(); const double t1 = now();
      for (int k = 0; k < 3; ++k) { const Op op = k == 0 ? Op::Union : k == 1 ? Op::Intersection : Op::Difference;
        try { const TbSolid R = tbBoolean(n.P, n.Q_, op); const double v = vol(R); ++solvedN;
          const bool ok = std::fabs(v - n.e[k]) < 1e-9 * std::max(vol(n.P), vol(n.Q_)); CHECK(ok); if (!ok) std::printf("    %s, operation %d: %.15g, should be %.15g\n", n.name, k, v, n.e[k]);
          if (k == 0) { const bool two = (int)tbCounts(R).faces != n.flushFaces; CHECK(two); if (!two) std::printf("    %s: the union has the faces of one surface (%d)\n", n.name, n.flushFaces); } }
        catch (const BoolError& x) { const bool ok = x.stage == "unsupported" || x.stage == "input"; CHECK(ok); why = x.what(); if (!ok) std::printf("    %s: %s\n", n.name, x.what()); } }
      std::printf("  %-58s %d of 3 solved%s%.130s  (%.1f s)\n", n.name, solvedN, why.empty() ? "" : "; refused: ", why.c_str(), now() - t1); }
    // (and no cylinder in common where the quadrics differ: told exactly)
    CHECK(!tbSameCurved(A, tbCylinder(O, 2, q(1) + eps, q(1), q(3), 5))); CHECK(!tbSameCurved(A, leaning(O, q(1), q(1), q(3), eps))); CHECK(tbSameCurved(A, tbCylinder(O, 2, q(1), q(1), q(3), 5)));
    CHECK(!tbSameCurved(A, tbCylinder(v3(eps, q(0), q(0)), 2, q(1), q(1), q(3), 5)));
  }
  std::printf("  (nearly one cylinder: %.1f s)\n", now() - t0); t0 = now();
  { // ---- random placements against boolean() and the identities
    std::mt19937 rng(20261208); auto ri = [&](int lo, int hi) { return (int)(rng() % (unsigned)(hi - lo + 1)) + lo; }; auto rq = [&](int lo, int hi, int den) { return q(ri(lo, hi), den); };
    int solved = 0, refusedN = 0, refereeRefused = 0; double worst = 0, worstId = 0; std::map<std::string, int> whyN; const Op ops[3] = {Op::Union, Op::Intersection, Op::Difference};
    auto one = [&](const TbSolid& P, const TbSolid& Q_, const MixedSolid& mP, const MixedSolid& mQ, const char* name) {
      double v[3]; TbSolid R[3]; try { for (int k = 0; k < 3; ++k) { R[k] = tbBoolean(P, Q_, ops[k]); v[k] = vol(R[k]); } } catch (const BoolError& e) { if (e.stage == "internal") { CHECK(false); std::printf("    %s: %s\n", name, e.what()); } ++whyN[std::string(e.what()).substr(0, 150)]; ++refusedN; return; }
      const double vp_ = vol(P), vq = vol(Q_), sc = std::max(vp_, vq); const double id1 = std::fabs(v[0] + v[1] - vp_ - vq) / sc, id2 = std::fabs(v[2] + v[1] - vp_) / sc; worstId = std::max(worstId, std::max(id1, id2)); CHECK(id1 < 1e-9 && id2 < 1e-9);
      for (int k = 0; k < 3; ++k) { double ref; try { ref = volume(boolean(mP, mQ, ops[k])); } catch (const std::exception&) { ++refereeRefused; byPoints1(P, Q_, R[k], ops[k], name); continue; }
        const double d = std::fabs(v[k] - ref) / sc; worst = std::max(worst, d); ++solved; CHECK(d < 1e-9); if (!(d < 1e-9)) std::printf("    %s, operation %d: here %.15g, the referee %.15g\n", name, k, v[k], ref); }
    };
    char what[100];
    for (int it = 0; it < RANDOM_N; ++it) {
      // a plate with a hole and a shaft of the radius of the hole on its axis, between random heights
      const Q cx = rq(150, 450, 101), cy = rq(150, 250, 103), r = rq(30, 100, 107), z0 = rq(-50, 50, 109), th = rq(40, 200, 113), s0 = z0 + rq(-150, 150, 127), s1 = s0 + rq(20, 300, 131);
      TbSolid pl; MixedSolid mpl; holed(q(0), q(0), z0, q(6), q(4), z0 + th, cx, cy, r, pl, mpl);
      std::snprintf(what, sizeof what, "shaft %d", it); one(pl, tbCylinder(v3(cx, cy, q(0)), 2, r, s0, s1, it), mpl, mCylZ(cx, cy, r, s0, s1), what);
      std::snprintf(what, sizeof what, "shaft %d, the shaft first", it); if (it % 3 == 0) one(tbCylinder(v3(cx, cy, q(0)), 2, r, s0, s1, it), pl, mCylZ(cx, cy, r, s0, s1), mpl, what);
      // two cylinders of one radius round one line along a coordinate axis
      const int ax = ri(0, 2); V3 c = v3(rq(-100, 100, 137), rq(-100, 100, 139), rq(-100, 100, 149)); c[ax] = q(0); const V3 E[3] = {EX, EY, EZ};
      const Q rr = rq(30, 200, 151), a0 = rq(-100, 100, 157), a1 = a0 + rq(50, 300, 163), b0 = a0 + rq(-200, 400, 167), b1 = b0 + rq(50, 300, 173);
      std::snprintf(what, sizeof what, "cylinders %d", it);
      one(tbCylinder(c, ax, rr, a0, a1, it), tbCylinder(c, ax, rr, b0, b1, it + 7), toMixed(CylinderSolid{Cylinder{c, E[ax], rr * rr}, a0, a1}), toMixed(CylinderSolid{Cylinder{c, E[ax], rr * rr}, b0, b1}), what);
    }
    std::printf("  shafts in their holes, cylinders of one tube: %d operations solved by both, %d placements refused here, %d operations by the referee; the worst difference to the referee %.1e, the worst identity %.1e  (%.1f s)\n", solved, refusedN, refereeRefused, worst, worstId, now() - t0);
    for (const auto& kv : whyN) std::printf("      refused x%d: %.160s\n", kv.second, kv.first.c_str());
    CHECK(solved >= 4 * RANDOM_N);
  }
}

// ---------------------------------------------------------------- 9. operands with a vertex of four planes (TbCorner), and three planes like the sides of a prism
static void testCorners() {
  std::printf("== solids with a vertex of four or more planes (a pyramid, a cube cut through three of its corners) and boxes\n");
  double t0 = now(); std::string why;
  // the pyramid |x| + z <= 1, |y| + z <= 1, z >= 0 (volume 4/3; its tip is a vertex of four planes)
  const Solid b1 = detail::makeBlock(V3(q(0), q(-5), q(1)), V3(q(4), q(0), q(-4)), V3(q(-4), q(0), q(-4)), V3(q(0), q(10), q(0)));
  const Solid b2 = detail::makeBlock(V3(q(-5), q(0), q(1)), V3(q(0), q(-4), q(-4)), V3(q(0), q(4), q(-4)), V3(q(10), q(0), q(0)));
  const MixedSolid mPyr = boolean(boolean(toMixed(b1), toMixed(b2), Op::Intersection), mBox(q(-3), q(-3), q(0), q(3), q(3), q(2)), Op::Intersection);
  TbSolid pyr; if (!tbOfMixed(mPyr, pyr, why)) { CHECK(false); std::printf("  the pyramid is not made: %s\n", why.c_str()); return; }
  CHECK(pyr.corners.size() == 1); CHECK(near(vol(pyr), 4.0 / 3));
  // the cube [0, 2]^3 below the plane x + y + z = 4, which passes through three of its corners (volume 20/3; three vertices of four planes)
  const Solid half = detail::makeBlock(V3(q(10), q(-3), q(-3)), V3(q(-12), q(0), q(12)), V3(q(-12), q(12), q(0)), V3(q(-6), q(-6), q(-6)));
  const MixedSolid mCut = boolean(mBox(q(0), q(0), q(0), q(2), q(2), q(2)), toMixed(half), Op::Intersection);
  TbSolid cut; if (!tbOfMixed(mCut, cut, why)) { CHECK(false); std::printf("  the cut cube is not made: %s\n", why.c_str()); return; }
  CHECK(cut.corners.size() == 3); CHECK(near(vol(cut), 20.0 / 3));
  auto bx = [&](const char* name, const TbSolid& A, const MixedSolid& mA, Q x0, Q y0, Q z0, Q x1, Q y1, Q z1, double eu, double en, double ed, int fu, int fn, int fd) { flushCase(name, A, box(x0, y0, z0, x1, y1, z1), mA, mBox(x0, y0, z0, x1, y1, z1), eu, en, ed, fu, fn, fd); };
  // ---- 9a. known volumes
  bx("a pyramid and a box over its upper half", pyr, mPyr, q(-3), q(-3), q(1, 2), q(3), q(3), q(2), 54 + 4.0 / 3 - 1.0 / 6, 1.0 / 6, 4.0 / 3 - 1.0 / 6, 11, 5, 6);
  { const TbSolid tip = tbBoolean(pyr, box(q(-3), q(-3), q(1, 2), q(3), q(3), q(2)), Op::Intersection); CHECK(tip.corners.size() == 1);  // (the tip: a pyramid again, its vertex of four planes kept)
    // ((pyramid - box) + tip: faces of the two in one plane, and a vertex of four planes in one of them - the solid is built again without its corners: refused, or right)
    const int n = rightOrRefused("(pyramid - box) + tip", tbBoolean(pyr, box(q(-3), q(-3), q(1, 2), q(3), q(3), q(2)), Op::Difference), tip, Op::Union, 4.0 / 3, &why);
    std::printf("  %-58s %s%.120s\n", "(pyramid - box) + (pyramid and box): the pyramid again", n ? "solved" : "refused: ", n ? "" : why.c_str()); }
  bx("a pyramid and a box below its tip", pyr, mPyr, q(-3), q(-3), q(-1), q(3), q(3), q(1, 2), 54 + 1.0 / 6, 4.0 / 3 - 1.0 / 6, 1.0 / 6, -1, 6, 5);
  // (three planes like the sides of a prism - dependent normals, no common point: the box plane x = 1/7 and the planes z = 0, x + z = 1 of the pyramid)
  std::printf("  (known solutions: %.1f s)\n", now() - t0); t0 = now();
  // ---- 9b. next to it: a plane of the box through the tip, through a corner of four planes; an edge of the box in a plane of the pyramid. Right or refused.
  { struct D { const char* name; const TbSolid* A; const MixedSolid* mA; Q b[6]; bool must = false; };
    const D ds[] = {{"a box that holds the tip of the pyramid (must be solved)", &pyr, &mPyr, {q(-1, 3), q(-2, 7), q(5, 8), q(2, 9), q(3, 11), q(2)}, true},
                    {"a box with a face through the tip of the pyramid", &pyr, &mPyr, {q(-1, 3), q(-2, 7), q(1), q(2, 9), q(3, 11), q(2)}},
                    {"a box with a side through the tip of the pyramid", &pyr, &mPyr, {q(0), q(-2, 7), q(5, 8), q(2, 9), q(3, 11), q(2)}},
                    {"a box with an edge in a plane of the pyramid", &pyr, &mPyr, {q(1, 7), q(-2), q(-1), q(3), q(2), q(3)}},
                    {"a box on the base of the pyramid (flush)", &pyr, &mPyr, {q(-1, 2), q(-1, 3), q(0), q(1, 3), q(1, 2), q(3)}},
                    {"a box with a face through a corner of the cut cube", &cut, &mCut, {q(3, 2), q(5, 4), q(0), q(3), q(3), q(1, 3)}},
                    {"a box with an edge through an edge of the cut cube", &cut, &mCut, {q(1, 3), q(1, 7), q(1, 5), q(1), q(1), q(1)}}};
    for (const D& d : ds) { int n = 0; why.clear(); const TbSolid B = box(d.b[0], d.b[1], d.b[2], d.b[3], d.b[4], d.b[5]); const MixedSolid mB = mBox(d.b[0], d.b[1], d.b[2], d.b[3], d.b[4], d.b[5]);
      for (Op op : {Op::Union, Op::Intersection, Op::Difference}) { double ref; try { ref = volume(boolean(*d.mA, mB, op)); } catch (const std::exception&) { continue; } n += rightOrRefused(d.name, *d.A, B, op, ref, &why); }
      if (d.must) CHECK(n == 3);
      std::printf("  %-58s %d of 3 solved%s%.110s\n", d.name, n, why.empty() ? "" : "; refused: ", why.c_str()); } }
  std::printf("  (next to it: %.1f s)\n", now() - t0); t0 = now();
  // ---- 9c. random boxes against boolean() and the identities
  { std::mt19937 rng(20261209); auto ri = [&](int lo, int hi) { return (int)(rng() % (unsigned)(hi - lo + 1)) + lo; }; auto rq = [&](int lo, int hi, int den) { return q(ri(lo, hi), den); };
    int solved = 0, refusedN = 0, refereeRefused = 0; double worst = 0, worstId = 0; std::map<std::string, int> whyN; const Op ops[3] = {Op::Union, Op::Intersection, Op::Difference};
    auto one = [&](const TbSolid& P, const TbSolid& Q_, const MixedSolid& mP, const MixedSolid& mQ, const char* name) {
      double v[3]; TbSolid R[3]; try { for (int k = 0; k < 3; ++k) { R[k] = tbBoolean(P, Q_, ops[k]); v[k] = vol(R[k]); } } catch (const BoolError& e) { if (e.stage == "internal") { CHECK(false); std::printf("    %s: %s\n", name, e.what()); } ++whyN[std::string(e.what()).substr(0, 150)]; ++refusedN; return; }
      const double vp_ = vol(P), vq = vol(Q_), sc = std::max(vp_, vq); const double id1 = std::fabs(v[0] + v[1] - vp_ - vq) / sc, id2 = std::fabs(v[2] + v[1] - vp_) / sc; worstId = std::max(worstId, std::max(id1, id2)); CHECK(id1 < 1e-9 && id2 < 1e-9);
      for (int k = 0; k < 3; ++k) { double ref; try { ref = volume(boolean(mP, mQ, ops[k])); } catch (const std::exception&) { ++refereeRefused; byPoints1(P, Q_, R[k], ops[k], name); continue; }
        const double d = std::fabs(v[k] - ref) / sc; worst = std::max(worst, d); ++solved; CHECK(d < 1e-9); if (!(d < 1e-9)) std::printf("    %s, operation %d: here %.15g, the referee %.15g\n", name, k, v[k], ref); }
    };
    char what[100];
    for (int it = 0; it < 2 * RANDOM_N; ++it) {
      // a box with a corner inside the pyramid near its axis, reaching out of it (it holds the tip in one case of two)
      const Q x0 = rq(-60, 20, 101), y0 = rq(-60, 20, 103), z0 = it % 2 ? rq(10, 50, 107) : rq(-80, -10, 107), x1 = x0 + rq(30, 300, 109), y1 = y0 + rq(30, 300, 113), z1 = it % 2 ? q(2) + rq(1, 50, 127) : rq(10, 90, 127);
      std::snprintf(what, sizeof what, "pyramid %d", it);
      if (it % 4 < 2) one(pyr, box(x0, y0, z0, x1, y1, z1), mPyr, mBox(x0, y0, z0, x1, y1, z1), what); else one(box(x0, y0, z0, x1, y1, z1), pyr, mBox(x0, y0, z0, x1, y1, z1), mPyr, what);
    }
    std::printf("  a pyramid and random boxes: %d operations solved by both, %d placements refused here, %d operations by the referee; the worst difference to the referee %.1e, the worst identity %.1e  (%.1f s)\n", solved, refusedN, refereeRefused, worst, worstId, now() - t0);
    for (const auto& kv : whyN) std::printf("      refused x%d: %.160s\n", kv.second, kv.first.c_str());
    CHECK(solved >= 3 * RANDOM_N);
  }
}

// ---------------------------------------------------------------- 10. two solids of one file: read in one unit of length (step_tb.hpp, tbReadUnit)
// A large box and a small one against its side x = x0, x0 a number of the file that is no simple fraction. Each solid in its own
// unit (the power of two below its size) has x0 rounded to two different rationals: the faces are nearly flush, not flush.
// In one unit they are one plane, and the operation is that of flush faces.
static void testUnits() {
  std::printf("== two solids of one file, a face of the one against a face of the other: read in one unit of length\n");
  const double xd = 0.6180339887498949, t0 = now(); const Q x0 = Q::fromDouble(xd), w = q(1, 10); std::string why;
  const MixedSolid mA = mBox(q(0), q(0), q(0), x0, q(1), q(1)), mB = mBox(x0, q(1, 5), q(1, 5), x0 + w, q(3, 10), q(3, 10));
  auto read = [&](const MixedSolid& m, double unit, const char* name) {
    const std::vector<LooseBrep> b = readStep(writeStep(m, name)); if (b.size() != 1) throw std::runtime_error("the file of a solid holds not one solid");
    TbSolid T; std::string y; tbReadUnit() = unit; const bool ok = tbSolidOfBrep(b[0], 1e-6, T, y); tbReadUnit() = 0; if (!ok) throw std::runtime_error("a box is not read: " + y); return T; };
  auto planeAt = [&](const TbSolid& T) {  // the plane x = const of the solid nearest x0: its x, exact
    Q best(0); double bd = 1e300; for (const auto& S : T.surfaces) { const nbool_detail::FlatPatch f = nbool_detail::flatPatch(S[0]); if (!f.flat || f.n[1].sign() != 0 || f.n[2].sign() != 0) continue; const Q x = f.d / f.n[0]; const double d = std::fabs(x.toDouble() - xd); if (d < bd) { bd = d; best = x; } }
    return best; };
  const double ea = xd + 0.001;
  { // each in its own unit: 1 for the large box (its size 1.5...), 1/8 for the small one (0.17...)
    const TbSolid A = read(mA, 0, "a"), B = read(mB, 0, "b"); const bool same = planeAt(A) == planeAt(B);
    const int n = rightOrRefused("own units", A, B, Op::Union, ea, &why);
    std::printf("  %-58s the plane x = x0 of the two: %s (apart by %.2e); the union %s%.100s\n", "each solid in its own unit", same ? "one plane" : "two planes", std::fabs((planeAt(A) - planeAt(B)).toDouble()), n ? "solved" : "refused: ", n ? "" : why.c_str());
    CHECK(near(vol(A), xd)); CHECK(near(vol(B), 0.001)); }
  { // both in the unit of the larger
    const double unit = tbUnitOf(std::sqrt(xd * xd + 2)); const TbSolid A = read(mA, unit, "a"), B = read(mB, unit, "b");
    CHECK(planeAt(A) == planeAt(B)); CHECK(tbReadUnit() == 0);
    flushCase("both in the unit of the larger: flush", A, B, mA, mB, ea, 0, xd, 11, 0, 6);
    // (a power of two times the file: the same solids times that power - the unit goes with the size)
    CHECK(near(vol(read(mA, unit, "a")), vol(read(mA, 0, "a")), 1e-11)); }
  std::printf("  (%.1f s)\n", now() - t0);
}

// ---------------------------------------------------------------- the referee for "the result is not a solid"
// What tbBoolean refuses as "two parts of the result touch along an edge / in a vertex" must be a result that is no
// solid, and what it returns must be one. The referee is the boundary that boolean() - the other engine - makes for the
// same operation, read as a set of straight pieces in doubles (nothing of tb.hpp):
//   along an edge   every edge of every flat face, cut at every vertex that lies on it; a piece that is a side of more
//                   than two faces is a line along which the boundary meets itself, and so is a piece whose middle lies
//                   within another face (boolean() makes ONE face of two faces in one plane that look the same way: where
//                   two solids with such faces meet along an edge only, that edge runs through the middle of the face);
//   in a vertex     at a vertex the faces have corners - between an edge that leaves the vertex and the next edge of
//                   that face round its normal, on the side where the face lies (the loops run with the face on one
//                   side: by the sign of the area of the face's loops). The corners join the pieces that end in the
//                   vertex into rings; more than one ring: two sheets of the boundary with that one point in common.
//                   So is a vertex within a face that has no corner there.
// false: the solid has a face that is not flat or an edge that is not straight (no verdict).
struct RefTopo { bool ok = false; int alongEdge = 0, inVertex = 0; bool solid() const { return ok && alongEdge == 0 && inVertex == 0; } };
static RefTopo refTopology(const MixedSolid& M) {
  RefTopo r; std::vector<P3> pts; double scale = 1; for (const MVertex& v : M.verts) for (int k = 0; k < 3; ++k) scale = std::max(scale, std::fabs(v.p[k]));
  const double eps = 1e-9 * scale;
  auto idOf = [&](int v) { const P3 x{M.verts[(size_t)v].p[0], M.verts[(size_t)v].p[1], M.verts[(size_t)v].p[2]}; for (size_t k = 0; k < pts.size(); ++k) if (std::fabs(pts[k][0] - x[0]) < eps && std::fabs(pts[k][1] - x[1]) < eps && std::fabs(pts[k][2] - x[2]) < eps) return (int)k; pts.push_back(x); return (int)pts.size() - 1; };
  struct Seg { int a, b, face; }; std::vector<Seg> raw, segs; std::vector<P3> normal; std::vector<double> area;
  for (size_t f = 0; f < M.faces.size(); ++f) { const MFace& F = M.faces[f]; if (!F.planar) return r; const P3 n = d3(F.pl.n); normal.push_back(n); double ar = 0;
    for (const auto& loop : F.loops) for (const HalfEdge& h : loop) { if (h.kind != EKind::Line) return r; const int a = idOf(h.from), b = idOf(h.to); raw.push_back(Seg{a, b, (int)f});
      const P3 &A = pts[(size_t)a], &B = pts[(size_t)b]; ar += n[0] * (A[1] * B[2] - A[2] * B[1]) + n[1] * (A[2] * B[0] - A[0] * B[2]) + n[2] * (A[0] * B[1] - A[1] * B[0]); }
    area.push_back(ar); }
  for (const Seg& sg : raw) { const P3 &A = pts[(size_t)sg.a], &B = pts[(size_t)sg.b]; const P3 d{B[0] - A[0], B[1] - A[1], B[2] - A[2]}; const double dd = d[0] * d[0] + d[1] * d[1] + d[2] * d[2]; std::vector<std::pair<double, int>> on;
    if (dd < eps * eps) continue;
    for (int k = 0; k < (int)pts.size(); ++k) { if (k == sg.a || k == sg.b) continue; const P3 w{pts[(size_t)k][0] - A[0], pts[(size_t)k][1] - A[1], pts[(size_t)k][2] - A[2]}; const double t = (w[0] * d[0] + w[1] * d[1] + w[2] * d[2]) / dd; if (t <= 0 || t >= 1) continue;
      const P3 o{w[0] - t * d[0], w[1] - t * d[1], w[2] - t * d[2]}; if (o[0] * o[0] + o[1] * o[1] + o[2] * o[2] < eps * eps) on.push_back({t, k}); }
    std::sort(on.begin(), on.end()); int from = sg.a; for (const auto& o : on) { segs.push_back(Seg{from, o.second, sg.face}); from = o.second; } segs.push_back(Seg{from, sg.b, sg.face}); }
  std::map<std::pair<int, int>, int> cnt; for (const Seg& sg : segs) ++cnt[{std::min(sg.a, sg.b), std::max(sg.a, sg.b)}];
  // is the point X within the face f (1), off it (0), or on its boundary (-1)? -2: not told
  auto inFace = [&](int f, const P3& X) { const P3& n = normal[(size_t)f]; const double nn = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]); int first = -1;
    for (int k = 0; k < (int)segs.size(); ++k) if (segs[(size_t)k].face == f) { first = k; break; }
    if (first < 0) return 0; const P3& O = pts[(size_t)segs[(size_t)first].a];
    if (std::fabs((n[0] * (X[0] - O[0]) + n[1] * (X[1] - O[1]) + n[2] * (X[2] - O[2])) / nn) > eps) return 0;
    P3 e1{pts[(size_t)segs[(size_t)first].b][0] - O[0], pts[(size_t)segs[(size_t)first].b][1] - O[1], pts[(size_t)segs[(size_t)first].b][2] - O[2]}; const double l1 = std::sqrt(e1[0] * e1[0] + e1[1] * e1[1] + e1[2] * e1[2]); for (double& c : e1) c /= l1;
    const P3 e2{(n[1] * e1[2] - n[2] * e1[1]) / nn, (n[2] * e1[0] - n[0] * e1[2]) / nn, (n[0] * e1[1] - n[1] * e1[0]) / nn};
    auto uv = [&](const P3& Y) { return std::array<double, 2>{(Y[0] - X[0]) * e1[0] + (Y[1] - X[1]) * e1[1] + (Y[2] - X[2]) * e1[2], (Y[0] - X[0]) * e2[0] + (Y[1] - X[1]) * e2[1] + (Y[2] - X[2]) * e2[2]}; };
    for (int t = 0; t < 7; ++t) { const double ang = 0.37 + 0.83 * t, c = std::cos(ang), sn = std::sin(ang); int crossings = 0; bool clear = true;
      for (const Seg& sg : segs) { if (sg.face != f) continue; const auto A = uv(pts[(size_t)sg.a]), B = uv(pts[(size_t)sg.b]);
        const double ax = A[0] * c + A[1] * sn, ay = -A[0] * sn + A[1] * c, bx = B[0] * c + B[1] * sn, by = -B[0] * sn + B[1] * c;  // (the ray is the positive x axis)
        const double len = std::hypot(bx - ax, by - ay), dist = std::fabs(ax * (by - ay) - ay * (bx - ax)) / len, along = (-(ax * (bx - ax) + ay * (by - ay))) / (len * len);
        if (dist < eps && along > -1e-9 && along < 1 + 1e-9) return -1;
        if (std::fabs(ay) < 16 * eps || std::fabs(by) < 16 * eps) { clear = false; break; }
        if ((ay > 0) == (by > 0)) continue; const double x = ax + (bx - ax) * (-ay) / (by - ay); if (std::fabs(x) < 16 * eps) { clear = false; break; } if (x > 0) ++crossings; }
      if (clear) return crossings & 1; }
    return -2; };
  std::set<int> onBad; for (const auto& kv : cnt) { if (kv.second == 2) continue; if (kv.second < 2 || kv.second % 2) return r; ++r.alongEdge; onBad.insert(kv.first.first); onBad.insert(kv.first.second); }
  for (const auto& kv : cnt) { if (kv.second != 2) continue; const P3 &A = pts[(size_t)kv.first.first], &B = pts[(size_t)kv.first.second]; const P3 X{0.5 * (A[0] + B[0]), 0.5 * (A[1] + B[1]), 0.5 * (A[2] + B[2])};
    for (int f = 0; f < (int)M.faces.size(); ++f) { const int in = inFace(f, X); if (in == -2) return r; if (in == 1) { ++r.alongEdge; onBad.insert(kv.first.first); onBad.insert(kv.first.second); break; } } }
  for (int v = 0; v < (int)pts.size(); ++v) { if (onBad.count(v)) continue; for (int f = 0; f < (int)M.faces.size(); ++f) { const int in = inFace(f, pts[(size_t)v]); if (in == -2) return r; if (in == 1) { ++r.inVertex; onBad.insert(v); break; } } }
  // the corners at every vertex
  std::map<int, std::vector<int>> at; for (int k = 0; k < (int)segs.size(); ++k) { at[segs[(size_t)k].a].push_back(k); at[segs[(size_t)k].b].push_back(k); }
  for (const auto& kv : at) { const int v = kv.first; if (onBad.count(v)) continue; const P3& X = pts[(size_t)v];
    std::map<int, int> up; std::function<int(int)> root = [&](int x) { auto it = up.find(x); if (it == up.end()) { up[x] = x; return x; } return it->second == x ? x : up[x] = root(it->second); };
    std::map<int, std::vector<int>> byFace; for (int k : kv.second) { byFace[segs[(size_t)k].face].push_back(k); root(segs[(size_t)k].a == v ? segs[(size_t)k].b : segs[(size_t)k].a); }
    for (const auto& fv : byFace) { const P3& n = normal[(size_t)fv.first]; const int left = area[(size_t)fv.first] > 0 ? 1 : -1;
      struct Ray { double ang; int other; bool out; }; std::vector<Ray> rays; P3 e1{0, 0, 0}, e2{0, 0, 0};
      for (int k : fv.second) { const Seg& sg = segs[(size_t)k]; const bool out = sg.a == v; const int o = out ? sg.b : sg.a; P3 d{pts[(size_t)o][0] - X[0], pts[(size_t)o][1] - X[1], pts[(size_t)o][2] - X[2]};
        if (rays.empty()) { e1 = d; e2 = P3{n[1] * d[2] - n[2] * d[1], n[2] * d[0] - n[0] * d[2], n[0] * d[1] - n[1] * d[0]}; }
        rays.push_back(Ray{std::atan2((d[0] * e2[0] + d[1] * e2[1] + d[2] * e2[2]) / std::sqrt(e2[0] * e2[0] + e2[1] * e2[1] + e2[2] * e2[2]), (d[0] * e1[0] + d[1] * e1[1] + d[2] * e1[2]) / std::sqrt(e1[0] * e1[0] + e1[1] * e1[1] + e1[2] * e1[2])), o, out}); }
      std::sort(rays.begin(), rays.end(), [](const Ray& a, const Ray& b) { return a.ang < b.ang; });
      const size_t m = rays.size(); if (m % 2) return r;
      // (an edge that leaves the vertex has the face on its left - seen against the normal, where the area is positive: its corner is with the next ray that way)
      for (size_t k = 0; k < m; ++k) { if (!rays[k].out) continue; const Ray& nx = rays[(k + (left > 0 ? 1 : m - 1)) % m]; if (nx.out) return r; up[root(rays[k].other)] = root(nx.other); } }
    std::set<int> rings; for (const auto& u : up) rings.insert(root(u.first)); if (rings.size() > 1) ++r.inVertex; }
  r.ok = true; return r;
}
// the verdicts of the referee by what tbBoolean did: solved, or refused with a reason
struct TouchTally { std::map<std::string, std::array<int, 4>> n;  // [the referee: a solid, touching along an edge, touching in a vertex only, no verdict]
  void add(const std::string& what, const RefTopo& t) { ++n[what][(size_t)(!t.ok ? 3 : t.alongEdge ? 1 : t.inVertex ? 2 : 0)]; }
  void report() const { for (const auto& kv : n) std::printf("      the referee's boundary for %-28s a solid %d, meets itself along an edge %d, in a vertex only %d, no verdict %d\n", (kv.first + ":").c_str(), kv.second[0], kv.second[1], kv.second[2], kv.second[3]); }
  int count(const std::string& what, int k) const { const auto it = n.find(what); return it == n.end() ? 0 : it->second[(size_t)k]; } };
static std::string touchKind(const std::string& w) { return w.find("touch along an edge") != std::string::npos ? "refused: along an edge" : w.find("touch in a vertex") != std::string::npos ? "refused: in a vertex" : w.find("do not close up at a vertex") != std::string::npos ? "refused: a face narrows" : "refused: other"; }
// (what must hold: a result that is returned is a solid for the referee; "along an edge" is one for the referee too;
//  "in a vertex" is no solid for the referee - along an edge or in a vertex; a face that narrows and is not held is a solid)
static void touchChecks(const TouchTally& t) {
  CHECK(t.count("solved", 1) == 0); CHECK(t.count("solved", 2) == 0);
  CHECK(t.count("refused: along an edge", 0) == 0); CHECK(t.count("refused: along an edge", 2) == 0);
  CHECK(t.count("refused: in a vertex", 0) == 0);
}

// ---------------------------------------------------------------- 12. a plane, an edge or a vertex of one solid through a vertex of the other (not flush)
// Solids of planes: every vertex is a rational point, and the points of four or more planes are found exactly.
static MixedSolid mBlock(const V3& o, const V3& u, const V3& v, const V3& w) { return toMixed(dot(cross(u, v), w).sign() > 0 ? detail::makeBlock(o, u, v, w) : detail::makeBlock(o, v, u, w)); }
// The block o + a U + b V + c W, a, b, c in [0, 1], as a B-rep of trimmed faces with its six planes exact (tbBox, by the
// edges U, V, W instead of the axes). tbOfMixed passes the normals of planes through doubles: a plane of a turned
// block comes back turned by a rounding and no longer through the point it was put through.
static TbSolid tbBlock(const V3& o, const V3& U0, const V3& V0, const V3& W0) {
  const bool flip = dot(cross(U0, V0), W0).sign() < 0; const V3 E[3] = {flip ? V0 : U0, flip ? U0 : V0, W0};
  TbSpec sp; const V3 mid = o + E[0] * q(263, 512) + E[1] * q(249, 512) + E[2] * q(267, 512);
  double reach = 0; for (int k = 0; k < 3; ++k) reach += std::sqrt(dot(E[k], E[k]).toDouble());
  sp.tol = 1e-9 * reach;
  for (int k = 0; k < 3; ++k) for (int up = 0; up < 2; ++up) { const V3 n = cross(E[(k + 1) % 3], E[(k + 2) % 3]);  // (n . E[k] > 0)
    sp.surfaces.push_back({tbPlane(n, dot(n, up ? o + E[k] : o), mid, reach, 11 + 2 * k + up)}); sp.faces.push_back({2 * k + up, up ? 1 : -1}); }
  for (int v = 0; v < 8; ++v) { V3 x = o; for (int k = 0; k < 3; ++k) if (v & (1 << k)) x = x + E[k]; sp.verts.push_back(d3(x)); }
  for (int A = 0; A < 3; ++A) for (int B = A + 1; B < 3; ++B) for (int ha = 0; ha < 2; ++ha) for (int hb = 0; hb < 2; ++hb) {
    const int Cc = 3 - A - B; TbSpecEdge e; e.f0 = 2 * A + ha; e.f1 = 2 * B + hb; e.side0 = hb ? -1 : 1; e.side1 = ha ? -1 : 1;
    e.v0 = (ha << A) | (hb << B); e.v1 = e.v0 | (1 << Cc);
    for (int i = 0; i <= 4; ++i) { P3 x; for (size_t k = 0; k < 3; ++k) x[k] = sp.verts[(size_t)e.v0][k] + (sp.verts[(size_t)e.v1][k] - sp.verts[(size_t)e.v0][k]) * i / 4.0; e.guide.push_back(x); }
    sp.edges.push_back(e); }
  return tbBuild(sp);
}
static TbSolid tbOf(const MixedSolid& m) { TbSolid T; std::string why; if (!tbOfMixed(m, T, why)) throw std::runtime_error("a solid of planes is not made: " + why); return T; }
// each operation: the volume of a formula and of boolean(), the number of faces (f < 0: not asked) - or, e < 0: it must be refused, for a reason with `needle` in it
static void throughCase(const char* name, const MixedSolid& mA, const MixedSolid& mB, double eu, double en, double ed, int fu, int fn, int fd, const char* needle = "", const TbSolid* A0 = nullptr, const TbSolid* B0 = nullptr) {
  const TbSolid A = A0 ? *A0 : tbOf(mA), B = B0 ? *B0 : tbOf(mB);  // (A0, B0: the solids made exactly, where tbOfMixed would round a plane)
  const Op ops[3] = {Op::Union, Op::Intersection, Op::Difference}; const double e[3] = {eu, en, ed}; const int f[3] = {fu, fn, fd}; const double scale = std::max(vol(A), vol(B)), t0 = now();
  std::printf("  %-66s", name);
  for (int k = 0; k < 3; ++k) {
    double ref = -1; try { ref = volume(boolean(mA, mB, ops[k])); } catch (const std::exception&) {}
    TbSolid R;
    try { R = tbBoolean(A, B, ops[k]); }
    catch (const BoolError& x) { const std::string w = x.what(); const bool ok = e[k] < 0 && x.stage == "unsupported" && w.find(needle) != std::string::npos; CHECK(ok); std::printf(" %c refused%s", "und"[k], ok ? "" : " (NOT AS EXPECTED)"); if (!ok) std::printf(": %s\n", w.c_str()); continue; }
    const double v = vol(R); const int nf = R.faces.empty() ? 0 : (int)tbCounts(R).faces;
    std::printf(" %c %.10g (%d faces, %zu corners)", "und"[k], v, nf, R.corners.size());
    const bool okV = e[k] >= 0 && std::fabs(v - e[k]) < 1e-9 * scale, okF = f[k] < 0 || nf == f[k], okR = ref >= 0 && std::fabs(v - ref) < 1e-9 * scale;
    CHECK(okV); CHECK(okF); CHECK(okR);
    if (!okV || !okF || !okR) std::printf(" [the formula %.12g, faces %d, the referee %.12g]", e[k], f[k], ref);
    if (!R.faces.empty()) CHECK(tbVolume(R).spread() < 1e-8 * std::max(1.0, scale));
  }
  std::printf("  (%.1f s)\n", now() - t0);
}
// a rotation with rational entries, from a quaternion of whole numbers
static void rotationOf(long long a, long long b, long long c, long long d, V3 R[3]) {
  const Q n = q(a * a + b * b + c * c + d * d);
  R[0] = v3(q(a * a + b * b - c * c - d * d) / n, q(2 * (b * c + a * d)) / n, q(2 * (b * d - a * c)) / n);
  R[1] = v3(q(2 * (b * c - a * d)) / n, q(a * a - b * b + c * c - d * d) / n, q(2 * (c * d + a * b)) / n);
  R[2] = v3(q(2 * (b * d + a * c)) / n, q(2 * (c * d - a * b)) / n, q(a * a - b * b - c * c + d * d) / n);
}
static void testThrough() {
  std::printf("== a plane, an edge or a vertex of one solid through a vertex of the other, not flush (points of four or more planes, exact)\n");
  const double t00 = now(); const Q tiny = q(1, 1LL << 40);
  const MixedSolid cube = mBox(q(0), q(0), q(0), q(2), q(2), q(2));
  // the cube below x + y + z = 4 (through three of its corners): 8 - 4/3
  const MixedSolid cut = boolean(cube, mBlock(v3(q(10), q(-3), q(-3)), v3(q(-12), q(0), q(12)), v3(q(-12), q(12), q(0)), v3(q(-6), q(-6), q(-6))), Op::Intersection);
  // the tetrahedron x, y, z >= 0, x + y + z <= 1: 1/6. Its tip (0, 0, 1) is a vertex of three planes
  const MixedSolid tet = boolean(cube, mBlock(v3(q(7), q(-3), q(-3)), v3(q(-12), q(0), q(12)), v3(q(-12), q(12), q(0)), v3(q(-6), q(-6), q(-6))), Op::Intersection);
  // the cube without the wedge x + z >= 3 over one of its edges (a chamfer): 8 - 1
  const MixedSolid cham = boolean(cube, mBlock(v3(q(4), q(-1), q(-1)), v3(q(-4), q(0), q(4)), v3(q(0), q(4), q(0)), v3(q(4), q(0), q(4))), Op::Difference);
  CHECK(near(volume(cut), 20.0 / 3)); CHECK(near(volume(tet), 1.0 / 6)); CHECK(near(volume(cham), 7.0));
  // ---- 12a. known volumes
  { // a box in the corner (2, 2, 0) of the cut cube - a vertex of four planes of the cube and three of the box, the box cut by
    // the fourth: of the box, the corner beyond x + y + z = 4 (legs 1/2: 1/48) is outside the cut cube
    const double vb = 1 * 1.5 * 0.5, n = vb - 1.0 / 48;
    throughCase("cut cube, a box in its corner of four planes", cut, mBox(q(1), q(1, 2), q(0), q(2), q(2), q(1, 2)), 20.0 / 3 + 1.0 / 48, n, 20.0 / 3 - n, 8, 7, 10); }
  { // the top of a box through the tip of the tetrahedron (the tip inside the face of the box): the part of the tetrahedron
    // over z in [1/2, 1], 0 <= x <= a, 0 <= y <= b, x + y <= 1 - z, with a + b < 1/2: by the slices
    const double a = 2.0 / 9, b = 3.0 / 11, h = 0.5; auto c3 = [](double x) { return x > 0 ? x * x * x / 6 : 0; };
    const double n = c3(h) - c3(h - a) - c3(h - b) + c3(h - a - b), vb = (1.0 / 3 + a) * (2.0 / 7 + b) * 0.5;
    throughCase("tetrahedron, the top of a box through its tip", tet, mBox(q(-1, 3), q(-2, 7), q(1, 2), q(2, 9), q(3, 11), q(1)), 1.0 / 6 + vb - n, n, 1.0 / 6 - n, 10, 6, 7);
    // the bottom of the box through the tip: the two touch in that point alone. Nothing in common, the difference is
    // the tetrahedron; the union is not a solid at the point - refused
    throughCase("tetrahedron, the bottom of a box on its tip (touching)", tet, mBox(q(-1, 3), q(-2, 7), q(1), q(2, 9), q(3, 11), q(2)), -1, 0, 1.0 / 6, -1, 0, 4, "touch in a vertex"); }
  { // a block with a corner at the corner (2, 2, 2) of the cube, its three edges into the cube: inside the cube, touching
    // its boundary in that point alone. The intersection is the block, the union the cube; the cube without the block
    // is not a solid at the point - refused
    const V3 U = v3(q(-1), q(-1, 3), q(-1, 2)), V = v3(q(-1, 4), q(-1), q(-1, 3)), W = v3(q(-1, 3), q(-1, 2), q(-1)); const double det = std::fabs(dot(cross(U, V), W).toDouble());
    const TbSolid cubeT = box(q(0), q(0), q(0), q(2), q(2), q(2)), in = tbBlock(v3(q(2), q(2), q(2)), U, V, W), out = tbBlock(v3(q(2), q(2), q(2)), U * q(-1), V * q(-1), W * q(-1));
    throughCase("cube, a block inside with its corner at a corner", cube, mBlock(v3(q(2), q(2), q(2)), U, V, W), 8, det, -1, 6, 6, -1, "touch in a vertex", &cubeT, &in);
    // the same block outside (its edges away from the cube): touching in the corner alone
    throughCase("cube, a block outside with its corner at a corner", cube, mBlock(v3(q(2), q(2), q(2)), U * q(-1), V * q(-1), W * q(-1)), -1, 0, 8, -1, 0, 6, "touch in a vertex", &cubeT, &out); }
  { // the cube with one upright edge cut off (the prism over (0,0) (2,0) (2,1) (1,2) (0,2): 8 - 1) and the half space
    // 2x + y - z >= 3 (a block), its plane through the vertex (2, 1, 2) of the chamfer and along none of the three edges
    // there. Of the cube, 2x + y - z > 3 is 25/12 (with u = 2 - x, v = 2 - y, w = z: 2u + v + w < 3 in [0, 2]^3, 9/4 - 2/12);
    // of the part cut off, 11/12 (the integral of min(2, 3 - 2u - v) over u + v < 1: 1 - 1/12): 7/6 of the solid
    const std::vector<std::array<Q, 2>> P = {{q(0), q(0)}, {q(2), q(0)}, {q(2), q(1)}, {q(1), q(2)}, {q(0), q(2)}};
    const TbSolid chamT = tbPrism(P, q(0), q(2)); const MixedSolid chamM = mPrism(P, q(0), q(2)); CHECK(near(vol(chamT), 7.0)); CHECK(near(volume(chamM), 7.0));
    const V3 o = v3(q(2), q(-2), q(-1)), U = v3(q(-3), q(6), q(0)), V = v3(q(3), q(0), q(6)), W = v3(q(2), q(1), q(-1)); const double vb = std::fabs(dot(cross(U, V), W).toDouble());
    const TbSolid half = tbBlock(o, U, V, W); CHECK(near(vol(half), vb));
    throughCase("chamfered cube, a plane through a vertex of the chamfer", chamM, mBlock(o, U, V, W), 7 + vb - 7.0 / 6, 7.0 / 6, 7 - 7.0 / 6, 13, 6, 8, "", &chamT, &half);  // (the top of the cube has no face in the intersection: it meets it in the vertex alone)
    // ---- 12b. nearly through the vertex (2^-40 to either side): another arrangement - no point of four planes there.
    // Solved with the right volume or refused, and never taken for the arrangement through the vertex.
    for (int s : {-1, 1}) { const TbSolid B = tbBlock(o + W * (tiny * q(s)), U, V, W); int solved = 0;
      const Op ops[3] = {Op::Union, Op::Intersection, Op::Difference}; const double e[3] = {7 + vb - 7.0 / 6, 7.0 / 6, 7 - 7.0 / 6};
      for (int k = 0; k < 3; ++k) { try { const TbSolid R = tbBoolean(chamT, B, ops[k]); ++solved; CHECK(std::fabs(vol(R) - e[k]) < 1e-9 * vb); CHECK(R.corners.empty()); } catch (const BoolError& x) { CHECK(x.stage == "unsupported"); } }
      std::printf("  %-66s solved %d of 3 (the others refused)\n", s < 0 ? "  the plane 2^-40 short of the vertex" : "  the plane 2^-40 beyond the vertex", solved); } }
  { // the top of the box 2^-40 under the tip of the tetrahedron (a triangle of that size cut off) and 2^-40 over it
    const double a = 2.0 / 9, b = 3.0 / 11, h = 0.5; auto c3 = [](double x) { return x > 0 ? x * x * x / 6 : 0; }; const double n = c3(h) - c3(h - a) - c3(h - b) + c3(h - a - b);
    for (int s : {-1, 1}) { const MixedSolid mB = mBox(q(-1, 3), q(-2, 7), q(1, 2), q(2, 9), q(3, 11), q(1) + tiny * q(s)); const TbSolid A = tbOf(tet), B = tbOf(mB); int solved = 0;
      for (Op op : {Op::Intersection, Op::Difference}) { std::string why; solved += rightOrRefused("the top of a box nearly through the tip", A, B, op, op == Op::Intersection ? n : 1.0 / 6 - n, &why); }
      std::printf("  %-66s solved %d of 2 (the others refused)\n", s < 0 ? "  the top of the box 2^-40 under the tip" : "  the top of the box 2^-40 over the tip", solved); }
    // the block with its corner 2^-40 inside the corner of the cube (a hollow there: right or refused) and 2^-40 outside it
    const V3 U = v3(q(-1), q(-1, 3), q(-1, 2)), V = v3(q(-1, 4), q(-1), q(-1, 3)), W = v3(q(-1, 3), q(-1, 2), q(-1)); const double det = std::fabs(dot(cross(U, V), W).toDouble());
    for (int s : {-1, 1}) { const Q c = q(2) + tiny * q(s); const TbSolid A = box(q(0), q(0), q(0), q(2), q(2), q(2)), B = tbBlock(v3(c, c, c), U, V, W); int solved = 0; std::string why;
      solved += rightOrRefused("a block with its corner nearly at a corner", A, B, Op::Intersection, det, &why); solved += rightOrRefused("a block with its corner nearly at a corner", A, B, Op::Union, 8, &why); solved += rightOrRefused("a block with its corner nearly at a corner", A, B, Op::Difference, 8 - det, &why);
      std::printf("  %-66s solved %d of 3 (the others refused)\n", s < 0 ? "  the corner of the block 2^-40 inside the corner of the cube" : "  the corner of the block 2^-40 outside it", solved); } }
  // ---- 12c. random placements, against boolean(): a turned box with a corner, a point of an edge or a point of a face at
  // a vertex, a point of an edge or a point of a face of a cube, of the cut cube and of a pyramid with a tip of four planes
  { const Solid b1 = detail::makeBlock(V3(q(0), q(-5), q(1)), V3(q(4), q(0), q(-4)), V3(q(-2), q(0), q(-4)), V3(q(0), q(10), q(0)));
    const Solid b2 = detail::makeBlock(V3(q(-5), q(0), q(1)), V3(q(0), q(-2), q(-6)), V3(q(0), q(4), q(-4)), V3(q(10), q(0), q(0)));
    const MixedSolid pyr = boolean(boolean(toMixed(b1), toMixed(b2), Op::Intersection), mBox(q(-3), q(-3), q(0), q(3), q(3), q(2)), Op::Intersection);  // x + z <= 1, -2x + z <= 1, y + z <= 1, -3y + z <= 1, z >= 0
    struct Host { const char* name; const MixedSolid* m; TbSolid T; std::vector<V3> verts; std::vector<std::array<V3, 2>> edges; std::vector<std::array<V3, 3>> faces; };
    std::vector<Host> hosts(3); hosts[0].name = "cube"; hosts[0].m = &cube; hosts[1].name = "cut cube"; hosts[1].m = &cut; hosts[2].name = "pyramid"; hosts[2].m = &pyr;
    for (Host& h : hosts) h.T = tbOf(*h.m);
    hosts[0].verts = {v3(q(2), q(2), q(2)), v3(q(0), q(2), q(0))}; hosts[0].edges = {{v3(q(2), q(2), q(0)), v3(q(2), q(2), q(2))}, {v3(q(0), q(0), q(0)), v3(q(2), q(0), q(0))}}; hosts[0].faces = {{v3(q(0), q(0), q(2)), v3(q(2), q(0), q(2)), v3(q(0), q(2), q(2))}};
    hosts[1].verts = {v3(q(2), q(2), q(0)), v3(q(0), q(2), q(2)), v3(q(0), q(0), q(0))}; hosts[1].edges = {{v3(q(2), q(2), q(0)), v3(q(2), q(0), q(2))}, {v3(q(2), q(2), q(0)), v3(q(2), q(0), q(0))}}; hosts[1].faces = {{v3(q(2), q(2), q(0)), v3(q(2), q(0), q(2)), v3(q(0), q(2), q(2))}, {v3(q(2), q(0), q(0)), v3(q(2), q(2), q(0)), v3(q(2), q(0), q(2))}};
    hosts[2].verts = {v3(q(0), q(0), q(1)), v3(q(1), q(1), q(0))}; hosts[2].edges = {{v3(q(0), q(0), q(1)), v3(q(1), q(1), q(0))}, {v3(q(1), q(1), q(0)), v3(q(1), q(-1, 3), q(0))}}; hosts[2].faces = {{v3(q(0), q(0), q(1)), v3(q(1), q(1), q(0)), v3(q(1), q(-1, 3), q(0))}};
    std::mt19937 rng(20261209); auto ri = [&](int lo, int hi) { return (int)(rng() % (unsigned)(hi - lo + 1)) + lo; };
    const Op ops[3] = {Op::Union, Op::Intersection, Op::Difference}; const int N = 5 * RANDOM_N;
    int solved = 0, refusedN = 0, bad = 0, corners = 0; double worst = 0, worstId = 0; const double t0 = now(); std::map<std::string, int> whyN; TouchTally touch;
    for (int it = 0; it < N; ++it) {
      Host& h = hosts[(size_t)(it % 3)];
      const int hostKind = ri(0, 2), boxKind = hostKind == 0 ? ri(0, 2) : hostKind == 1 ? ri(0, 1) : 0; V3 p;
      if (hostKind == 0) p = h.verts[(size_t)ri(0, (int)h.verts.size() - 1)];
      else if (hostKind == 1) { const auto& e = h.edges[(size_t)ri(0, (int)h.edges.size() - 1)]; const Q t = q(ri(1, 6), 7); p = e[0] + (e[1] - e[0]) * t; }
      else { const auto& f = h.faces[(size_t)ri(0, (int)h.faces.size() - 1)]; const Q a = q(ri(1, 4), 11), b = q(ri(1, 4), 11); p = f[0] + (f[1] - f[0]) * a + (f[2] - f[0]) * b; }
      const long long qa = ri(1, 5), qb = ri(-4, 4), qc = ri(-4, 4), qd = ri(-4, 4); V3 R[3]; rotationOf(qa, qb, qc, qd, R);
      const Q len[3] = {q(ri(3, 9), 5), q(ri(3, 9), 7), q(ri(3, 9), 6)}; V3 U[3]; for (int k = 0; k < 3; ++k) U[k] = v3(R[0][k], R[1][k], R[2][k]) * len[k];
      Q al[3]; for (int k = 0; k < 3; ++k) al[k] = q(ri(0, 1));
      if (boxKind >= 1) al[ri(0, 2)] = q(ri(1, 4), 5);
      if (boxKind == 2) { int k = ri(0, 2); while (al[k].sign() != 0 && !(al[k] == q(1))) k = (k + 1) % 3; al[k] = q(ri(1, 6), 7); }
      const V3 o = p - U[0] * al[0] - U[1] * al[1] - U[2] * al[2];
      const MixedSolid mB = mBlock(o, U[0], U[1], U[2]); const TbSolid B = tbBlock(o, U[0], U[1], U[2]);  // (exact: a point of the block is at the point p)
      double v[3]; int got = 0; const double va = vol(h.T), vb = vol(B), sc = std::max(va, vb);
      for (int k = 0; k < 3; ++k) {
        double ref = -1; RefTopo topo; try { const MixedSolid mR = boolean(*h.m, mB, ops[k]); ref = volume(mR); topo = refTopology(mR); } catch (const std::exception&) {}
        try { const TbSolid Rr = tbBoolean(h.T, B, ops[k]); v[k] = vol(Rr); ++got; if (!Rr.corners.empty()) ++corners; if (!Rr.faces.empty()) touch.add("solved", topo);
          if (ref >= 0) { const double d = std::fabs(v[k] - ref) / sc; worst = std::max(worst, d); if (d < 1e-9) ++solved; else { ++bad; std::printf("    placement %d (%s), operation %d: %.15g, the referee %.15g\n", it, h.name, k, v[k], ref); } } else byPoints1(h.T, B, Rr, ops[k], h.name); }
        catch (const BoolError& e) { ++refusedN; if (e.stage != "unsupported") { ++bad; std::printf("    placement %d (%s), operation %d: %s\n", it, h.name, k, e.what()); }
          std::string w = e.what(); touch.add(touchKind(w), topo); const size_t sl = w.find(" / as points of four or more planes: "); if (sl != std::string::npos) w = w.substr(sl + 37); const size_t s2 = w.find(" / as lines of three or more planes: "); if (s2 != std::string::npos) w = w.substr(s2 + 37); const size_t c1 = w.find("trimmed B-rep: "); if (c1 != std::string::npos) w = w.substr(c1 + 15); { const size_t nw = w.find("is not held as its parts: "); ++whyN[w.substr(0, 60) + (nw != std::string::npos ? " ... " + w.substr(nw + 26) : std::string())]; } }
      }
      if (got == 3) { const double id1 = std::fabs(v[0] + v[1] - va - vb) / sc, id2 = std::fabs(v[2] + v[1] - va) / sc; worstId = std::max(worstId, std::max(id1, id2)); if (!(id1 < 1e-9 && id2 < 1e-9)) { ++bad; std::printf("    placement %d: the identities are off by %.2e %.2e\n", it, id1, id2); } }
    }
    std::printf("  %d placements, %d operations: %d right (against boolean(), worst %.1e; identities %.1e), %d refused, %d wrong; %d results with a vertex of four or more planes  (%.1f s)\n", N, 3 * N, solved, worst, worstId, refusedN, bad, corners, now() - t0);
    for (const auto& kv : whyN) std::printf("      refused x%d: %s\n", kv.second, kv.first.c_str());
    touch.report(); touchChecks(touch);
    CHECK(bad == 0); CHECK(solved >= 3 * N / 2); CHECK(solved + refusedN == 3 * N); }
  std::printf("  (%.1f s)\n", now() - t00);
}

// ---------------------------------------------------------------- 12'. three or more planes through one line (exact)
// An edge of one solid along an edge of the other, or in a face plane of the other, or a face plane through an edge:
// three or more planes of the two solids with faces through one line, not all of them common planes (tb_flush.hpp,
// "lines"; docs/DESIGN.md, "3 枚以上の平面が 1 本の直線を通る配置").
static void testLines() {
  std::printf("== three or more planes of two solids through one line (an edge along an edge, an edge in a face plane; exact)\n");
  const double t00 = now(); const Q tiny = q(1, 1LL << 40);
  const MixedSolid cube = mBox(q(0), q(0), q(0), q(2), q(2), q(2)); const TbSolid cubeT = box(q(0), q(0), q(0), q(2), q(2), q(2));
  const V3 W = v3(q(0), q(0), q(1)), o = v3(q(0), q(0), q(1, 2));
  auto both = [&](const char* name, const V3& at, const V3& U, const V3& V, const V3& Ww, double eu, double en, double ed, int fu, int fn, int fd, const char* needle = "") {
    const TbSolid B = tbBlock(at, U, V, Ww); throughCase(name, cube, mBlock(at, U, V, Ww), eu, en, ed, fu, fn, fd, needle, &cubeT, &B); };
  // ---- a. known volumes
  // the plane x = y of a large block through two upright edges of the cube: half of the cube on either side
  both("cube, a plane of a block through two of its edges", v3(q(-1), q(-1), q(-1)), v3(q(4), q(4), q(0)), v3(q(-3), q(3), q(0)), v3(q(0), q(0), q(4)), 96 + 8 - 4, 4, 4, 10, 5, 5);
  // an upright edge of a block along the edge x = y = 0 of the cube, the block (x = a - b/2, y = a/2 + b, a, b in [0, 1])
  // partly inside: of the unit square of (a, b), b <= 2a is inside the cube - 3/4 of it; the area of the block is 5/4
  both("cube, an edge of a block along its edge, the block across", o, v3(q(1), q(1, 2), q(0)), v3(q(-1, 2), q(1), q(0)), W, 8 + 5.0 / 4 - 15.0 / 16, 15.0 / 16, 8 - 15.0 / 16, 10, 6, 11);
  // the same edge, the block outside the cube: the two touch along a piece of the edge alone - nothing in common, the
  // difference is the cube; the union is not a solid along that piece - refused
  both("cube, an edge of a block along its edge, the block outside", o, v3(q(-1), q(-1, 2), q(0)), v3(q(1, 2), q(-1), q(0)), W, -1, 0, 8, -1, 0, 6, "touch along an edge");
  // the same edge, the block inside the cube: the union is the cube, the intersection the block (area 3/4); the cube
  // without the block is two wedges that touch along the piece of the edge - refused
  both("cube, an edge of a block along its edge, the block inside", o, v3(q(1), q(1, 2), q(0)), v3(q(1, 2), q(1), q(0)), W, 8, 3.0 / 4, -1, 6, 6, -1, "touch along an edge");
  // an upright edge of a block in the face x = 0 of the cube, away from its edges; the block (x = (a - b)/2) half inside
  both("cube, an edge of a block in its face", v3(q(0), q(1, 2), q(1, 2)), v3(q(1, 2), q(1, 2), q(0)), v3(q(-1, 2), q(1, 2), q(0)), W, 8 + 1.0 / 4, 1.0 / 4, 8 - 1.0 / 4, 10, 5, 10);
  { // a prism over the triangle (0, 0) (1, 1) (0, 1): its plane x = 0 is a plane of the cube (flush), its plane x = y
    // passes through the edge x = y = 0 of the cube - a common plane and a line of three planes at once
    const std::vector<std::array<Q, 2>> P = {{q(0), q(0)}, {q(1), q(1)}, {q(0), q(1)}}; const TbSolid B = tbPrism(P, q(1, 2), q(3, 2));
    throughCase("cube, a prism flush with a face, a plane through the edge", cube, mPrism(P, q(1, 2), q(3, 2)), 8, 0.5, 7.5, 6, 5, 10, "", &cubeT, &B); }
  // ---- b. nearly so. The edge of the block moved by 2^-40 within the plane y = 0 of the cube: still an edge in a
  // face plane (a line of three planes), 2^-40 beside the edge of the cube; moved by 2^-40 off both planes: no line of
  // three planes. Right or refused, never taken for the edge along the edge. And the edge of the block running on
  // past a corner of the cube (a point of five planes on the line), or ending in it: right or refused
  { const V3 U = v3(q(1), q(1, 2), q(0)), V = v3(q(-1, 2), q(1), q(0)); const double n = 15.0 / 16, vb = 5.0 / 4;
    for (int sg : {-2, -1, 1, 2}) { const TbSolid B = tbBlock(o + v3(tiny * q(sg > 0 ? 1 : -1), sg % 2 ? q(0) : tiny * q(sg > 0 ? 1 : -1), q(0)), U, V, W); int solved = 0; std::string why;
      solved += rightOrRefused("an edge nearly along an edge", cubeT, B, Op::Union, 8 + vb - n, &why); solved += rightOrRefused("an edge nearly along an edge", cubeT, B, Op::Intersection, n, &why); solved += rightOrRefused("an edge nearly along an edge", cubeT, B, Op::Difference, 8 - n, &why);
      std::printf("  %-66s solved %d of 3 (the others refused%s%s)\n", sg == -1 ? "  the edge of the block in the plane y = 0, 2^-40 outside the face" : sg == 1 ? "  the edge of the block in the face y = 0, 2^-40 from the edge" : sg < 0 ? "  the edge of the block 2^-40 outside both planes" : "  the edge of the block 2^-40 inside both planes", solved, solved < 3 ? ": " : "", solved < 3 ? why.substr(why.size() > 260 ? why.size() - 260 : 0).c_str() : ""); }
    { const TbSolid B = tbBlock(v3(q(0), q(0), q(3, 2)), U, V, W); int solved = 0; std::string why;
      solved += rightOrRefused("an edge along an edge, past a corner", cubeT, B, Op::Union, 8 + vb - n / 2, &why); solved += rightOrRefused("an edge along an edge, past a corner", cubeT, B, Op::Intersection, n / 2, &why); solved += rightOrRefused("an edge along an edge, past a corner", cubeT, B, Op::Difference, 8 - n / 2, &why);
      std::printf("  %-66s solved %d of 3 (the others refused%s%s)\n", "  the edge of the block along the edge, on past a corner of the cube", solved, solved < 3 ? ": " : "", solved < 3 ? why.substr(0, 150).c_str() : ""); }
    { const TbSolid B = tbBlock(v3(q(0), q(0), q(1)), U, V, W); int solved = 0; std::string why;  // (the top of the block in the top of the cube: flush there too)
      solved += rightOrRefused("an edge along an edge, up to the corner", cubeT, B, Op::Union, 8 + vb - n, &why); solved += rightOrRefused("an edge along an edge, up to the corner", cubeT, B, Op::Intersection, n, &why); solved += rightOrRefused("an edge along an edge, up to the corner", cubeT, B, Op::Difference, 8 - n, &why);
      std::printf("  %-66s solved %d of 3 (the others refused%s%s)\n", "  the edge of the block along the edge, ending in the corner (flush)", solved, solved < 3 ? ": " : "", solved < 3 ? why.substr(0, 150).c_str() : ""); } }
  // ---- c. random placements, against boolean(): a block (any three edges) with an edge along an edge of the host, a
  // face through an edge of the host, or an edge in a face plane of the host - a cube, the cut cube, a pyramid
  { const MixedSolid cut = boolean(cube, mBlock(v3(q(10), q(-3), q(-3)), v3(q(-12), q(0), q(12)), v3(q(-12), q(12), q(0)), v3(q(-6), q(-6), q(-6))), Op::Intersection);
    const Solid b1 = detail::makeBlock(V3(q(0), q(-5), q(1)), V3(q(4), q(0), q(-4)), V3(q(-2), q(0), q(-4)), V3(q(0), q(10), q(0)));
    const Solid b2 = detail::makeBlock(V3(q(-5), q(0), q(1)), V3(q(0), q(-2), q(-6)), V3(q(0), q(4), q(-4)), V3(q(10), q(0), q(0)));
    const MixedSolid pyr = boolean(boolean(toMixed(b1), toMixed(b2), Op::Intersection), mBox(q(-3), q(-3), q(0), q(3), q(3), q(2)), Op::Intersection);
    struct Host { const char* name; const MixedSolid* m; TbSolid T; std::vector<std::array<V3, 2>> edges; std::vector<std::array<V3, 3>> faces; };
    std::vector<Host> hosts(3); hosts[0].name = "cube"; hosts[0].m = &cube; hosts[1].name = "cut cube"; hosts[1].m = &cut; hosts[2].name = "pyramid"; hosts[2].m = &pyr;
    for (Host& h : hosts) h.T = tbOf(*h.m);
    hosts[0].edges = {{v3(q(2), q(2), q(0)), v3(q(2), q(2), q(2))}, {v3(q(0), q(0), q(0)), v3(q(2), q(0), q(0))}}; hosts[0].faces = {{v3(q(0), q(0), q(2)), v3(q(2), q(0), q(2)), v3(q(0), q(2), q(2))}};
    hosts[1].edges = {{v3(q(2), q(2), q(0)), v3(q(2), q(0), q(2))}, {v3(q(2), q(2), q(0)), v3(q(2), q(0), q(0))}}; hosts[1].faces = {{v3(q(2), q(2), q(0)), v3(q(2), q(0), q(2)), v3(q(0), q(2), q(2))}, {v3(q(2), q(0), q(0)), v3(q(2), q(2), q(0)), v3(q(2), q(0), q(2))}};
    hosts[2].edges = {{v3(q(0), q(0), q(1)), v3(q(1), q(1), q(0))}, {v3(q(1), q(1), q(0)), v3(q(1), q(-1, 3), q(0))}}; hosts[2].faces = {{v3(q(0), q(0), q(1)), v3(q(1), q(1), q(0)), v3(q(1), q(-1, 3), q(0))}};
    std::mt19937 rng(20261210); auto ri = [&](int lo, int hi) { return (int)(rng() % (unsigned)(hi - lo + 1)) + lo; };
    auto rv = [&]() { return v3(q(ri(-4, 4), 3), q(ri(-4, 4), 3), q(ri(-4, 4), 3)); };
    const Op ops[3] = {Op::Union, Op::Intersection, Op::Difference}; const int N = 4 * RANDOM_N;
    int solved = 0, refusedN = 0, bad = 0, noRef = 0, kinds[3] = {0, 0, 0}, solvedOf[3] = {0, 0, 0}; double worst = 0, worstId = 0; const double t0 = now(); std::map<std::string, int> whyN; TouchTally touch;
    for (int it = 0; it < N; ++it) {
      Host& h = hosts[(size_t)(it % 3)]; const int kind = ri(0, 2); V3 at, U[3];
      for (;;) {
        if (kind <= 1) { const auto& e = h.edges[(size_t)ri(0, (int)h.edges.size() - 1)]; const V3 d = e[1] - e[0];
          U[1] = rv(); U[2] = rv(); U[0] = d * q(ri(2, 9), 6); at = e[0] + d * q(ri(-2, 3), 4);
          if (kind == 1) { U[0] = U[0] + U[1] * q(ri(-1, 1), 3); at = at - U[0] * q(ri(1, 3), 4) - U[1] * q(ri(1, 4), 5); } }  // (the line of the edge through the inside of the face (U0, U1) of the block)
        else { const auto& f = h.faces[(size_t)ri(0, (int)h.faces.size() - 1)]; const V3 a = f[1] - f[0], b = f[2] - f[0];
          U[0] = a * q(ri(-3, 3), 5) + b * q(ri(-3, 3), 5); U[1] = rv(); U[2] = rv(); at = f[0] + a * q(ri(1, 4), 11) + b * q(ri(1, 4), 11); }  // (the edge U0 of the block in the plane of the face, from a point of the face)
        if (dot(cross(U[0], U[1]), U[2]).sign() != 0) break;
      }
      ++kinds[kind];
      const MixedSolid mB = mBlock(at, U[0], U[1], U[2]); const TbSolid B = tbBlock(at, U[0], U[1], U[2]);
      double v[3]; int got = 0; const double va = vol(h.T), vb = vol(B), sc = std::max(va, vb);
      for (int k = 0; k < 3; ++k) {
        double ref = -1; RefTopo topo; try { const MixedSolid mR = boolean(*h.m, mB, ops[k]); ref = volume(mR); topo = refTopology(mR); } catch (const std::exception&) {}
        try { const TbSolid Rr = tbBoolean(h.T, B, ops[k]); v[k] = vol(Rr); ++got; if (!Rr.faces.empty()) touch.add("solved", topo);
          if (ref >= 0) { const double dd = std::fabs(v[k] - ref) / sc; worst = std::max(worst, dd); if (dd < 1e-9) { ++solved; ++solvedOf[kind]; } else { ++bad; std::printf("    placement %d (%s, kind %d), operation %d: %.15g, the referee %.15g\n", it, h.name, kind, k, v[k], ref); } }
          else { ++noRef; ++solved; ++solvedOf[kind]; byPoints1(h.T, B, Rr, ops[k], h.name); } }  // (no referee for this one: the identities below judge it)
        catch (const BoolError& e) { ++refusedN; if (e.stage != "unsupported") { ++bad; std::printf("    placement %d (%s, kind %d), operation %d: %s\n", it, h.name, kind, k, e.what()); }
          std::string w = e.what(); touch.add(touchKind(w), topo); const size_t sl = w.find(" / as points of four or more planes: "); if (sl != std::string::npos) w = w.substr(sl + 37); const size_t s2 = w.find(" / as lines of three or more planes: "); if (s2 != std::string::npos) w = w.substr(s2 + 37); const size_t c1 = w.find("trimmed B-rep: "); if (c1 != std::string::npos) w = w.substr(c1 + 15); { const size_t nw = w.find("is not held as its parts: "); ++whyN[w.substr(0, 60) + (nw != std::string::npos ? " ... " + w.substr(nw + 26) : std::string())]; } }
      }
      if (got == 3) { const double id1 = std::fabs(v[0] + v[1] - va - vb) / sc, id2 = std::fabs(v[2] + v[1] - va) / sc; worstId = std::max(worstId, std::max(id1, id2)); if (!(id1 < 1e-9 && id2 < 1e-9)) { ++bad; std::printf("    placement %d: the identities are off by %.2e %.2e\n", it, id1, id2); } }
    }
    std::printf("  %d placements (an edge along an edge %d, a face through an edge %d, an edge in a face plane %d), %d operations: %d right (against boolean(), worst %.1e; %d without that referee; identities %.1e), %d refused, %d wrong; right by kind %d %d %d  (%.1f s)\n", N, kinds[0], kinds[1], kinds[2], 3 * N, solved, worst, noRef, worstId, refusedN, bad, solvedOf[0], solvedOf[1], solvedOf[2], now() - t0);
    for (const auto& kv : whyN) std::printf("      refused x%d: %s\n", kv.second, kv.first.c_str());
    touch.report(); touchChecks(touch);
    CHECK(bad == 0); CHECK(solved + refusedN == 3 * N); CHECK(solved >= N); }
  std::printf("  (%.1f s)\n", now() - t00);
}

// ---------------------------------------------------------------- 12''. a face of the result that narrows to a point (held as its parts)
// The union of two solids whose faces in one plane meet corner to corner, or the edge of one through the edge of the
// other: a face of the result is two regions with one point in common. tb_flush.hpp makes one TbFace of each part
// (docs/DESIGN.md, "くびれた面"); tbCheck takes the parts together where it asks whether edges cross.
// How many surfaces carry two or more faces that look the same way (the faces that were split):
// (the parts of a face that are apart - each a face since 2026-12-19, tbSplitRegions - are not counted: the solid with them one face again)
// (the last step of the operations off / on, and whether tbCheck asks every face for one connected part)
struct NoSplit { bool s, o; NoSplit(bool split, bool one) : s(tbRegionSplit()), o(tbRingOne()) { tbRegionSplit() = split; tbRingOne() = one; } ~NoSplit() { tbRegionSplit() = s; tbRingOne() = o; } };
static int narrowFaces(const TbSolid& T0) { TbSolid J; const TbSolid& T = tbJoinRegions(T0, J) ? J : T0; std::map<std::pair<int, int>, int> n; for (const TbFace& F : T.faces) ++n[{F.surf, F.sign}]; int c = 0; for (const auto& kv : n) if (kv.second > 1) ++c; return c; }
struct NarrowTally { int solids = 0, mesh = 0, meshRefused = 0, step = 0, stepRefused = 0, cut = 0, cutRefused = 0, op = 0, opRefused = 0, flushOp = 0, flushRefused = 0, point = 0, pointRefused = 0, bad = 0; std::map<std::string, int> why; };
static void tallyWhy(NarrowTally& t, const char* what, const BoolError& e) { std::string w = e.what(); const size_t c1 = w.rfind("trimmed B-rep"); if (c1 != std::string::npos) w = w.substr(c1); ++t.why[std::string(what) + ": " + w.substr(0, 110)]; }
// A result with such faces, handed on: the display mesh (closed, the same volume), the STEP file (read back: the same
// volume), a cut by a plane (the two parts add up, and the lower one is what boolean() gives for the referee's solid),
// the three operations with a box in general position and with a box flush with one of its planes (against boolean()),
// points inside and outside. Each is right or refused (counted); never another answer.
static void narrowOn(const char* name, const TbSolid& R, const MixedSolid& mR, NarrowTally& t, bool all = true) {
  ++t.solids; const double v = vol(R), sc = std::max(1.0, v); double lo[3] = {1e300, 1e300, 1e300}, hi[3] = {-1e300, -1e300, -1e300};
  for (const MVertex& mv : mR.verts) for (int k = 0; k < 3; ++k) { lo[k] = std::min(lo[k], mv.p[k]); hi[k] = std::max(hi[k], mv.p[k]); }
  auto wrong = [&](const char* what, double got, double want) { ++t.bad; CHECK(false); std::printf("    %s, %s: %.15g, should be %.15g\n", name, what, got, want); };
  try { const TbMesh M = tbMesh(R, 4); const TbMeshCheck c = tbMeshCheck(M); if (!c.closed) wrong("the mesh is open: sides", (double)c.open, 0); else if (std::fabs(c.volume - v) > 1e-9 * sc) wrong("the volume of the mesh", c.volume, v); else ++t.mesh; }
  catch (const BoolError& e) { if (e.stage != "unsupported") { ++t.bad; CHECK(false); std::printf("    %s, mesh: %s\n", name, e.what()); } ++t.meshRefused; tallyWhy(t, "mesh", e); }
  if (all) {
    try { TbStepReport rep; const std::string text = tbWriteStep(R, "narrow", &rep); double vb = 0; int n = 0; std::string why;
      for (const TbRead& r : tbSolidsOfStepAny(text)) { ++n; if (r.ok) vb += tbVolume(r.solid).mean(); else why = r.tb.why + " | " + r.tb.whyTangent; }
      if (!why.empty()) { ++t.stepRefused; ++t.why["step, read back: " + why.substr(0, 110)]; } else if (n != 1 || std::fabs(vb - v) > 1e-9 * sc) wrong("the volume of the file read back", vb, v); else ++t.step; }
    catch (const BoolError& e) { if (e.stage != "unsupported") { ++t.bad; CHECK(false); std::printf("    %s, step: %s\n", name, e.what()); } ++t.stepRefused; tallyWhy(t, "step", e); }
  }
  // a cut z = c (c at 5/11 and 8/13 of the height: no vertex there in these tests)
  for (int k = 0; k < (all ? 2 : 1); ++k) { const Q c = Q::fromDouble(lo[2]) + (Q::fromDouble(hi[2]) - Q::fromDouble(lo[2])) * (k ? q(8, 13) : q(5, 11));
    double ref = -1; try { ref = volume(boolean(mR, mBox(Q::fromDouble(lo[0] - 1), Q::fromDouble(lo[1] - 1), Q::fromDouble(lo[2] - 1), Q::fromDouble(hi[0] + 1), Q::fromDouble(hi[1] + 1), c), Op::Intersection)); } catch (const std::exception&) {}
    try { const std::array<TbSolid, 2> two = tbCut(R, v3(q(0), q(0), q(1)), c); const double a = vol(two[0]), b = vol(two[1]); const double below = ref >= 0 && std::fabs(a - ref) > std::fabs(b - ref) ? b : a;
      if (std::fabs(a + b - v) > 1e-9 * sc) wrong("the two parts of a cut", a + b, v); else if (ref >= 0 && std::fabs(below - ref) > 1e-9 * sc) wrong("the part below a cut", below, ref); else ++t.cut; }
    catch (const BoolError& e) { if (e.stage != "unsupported") { ++t.bad; CHECK(false); std::printf("    %s, cut: %s\n", name, e.what()); } ++t.cutRefused; tallyWhy(t, "cut", e); } }
  // a box in general position over a part of the solid, and a box with its top in the plane z = hi of the solid (flush)
  const Op ops[3] = {Op::Union, Op::Intersection, Op::Difference};
  for (int flush = 0; flush < (all ? 2 : 1); ++flush) {
    const Q x0 = Q::fromDouble(lo[0]) + (Q::fromDouble(hi[0]) - Q::fromDouble(lo[0])) * q(3, 7), y0 = Q::fromDouble(lo[1]) + (Q::fromDouble(hi[1]) - Q::fromDouble(lo[1])) * q(4, 9), z0 = Q::fromDouble(lo[2]) + (Q::fromDouble(hi[2]) - Q::fromDouble(lo[2])) * q(5, 13);
    const Q x1 = Q::fromDouble(hi[0]) + q(3, 11), y1 = Q::fromDouble(hi[1]) + q(2, 7), z1 = flush ? Q::fromDouble(hi[2]) : Q::fromDouble(hi[2]) + q(5, 17);
    const TbSolid B = box(x0, y0, z0, x1, y1, z1); const MixedSolid mB = mBox(x0, y0, z0, x1, y1, z1);
    for (int k = 0; k < 3; ++k) { double ref = -1; try { ref = volume(boolean(mR, mB, ops[k])); } catch (const std::exception&) {}
      try { const TbSolid S = tbBoolean(R, B, ops[k]); const double a = vol(S); if (ref < 0 || std::fabs(a - ref) > 1e-9 * std::max(sc, vol(B))) wrong(flush ? "an operation with a flush box" : "an operation with a box", a, ref); else ++(flush ? t.flushOp : t.op); }
      catch (const BoolError& e) { if (e.stage != "unsupported") { ++t.bad; CHECK(false); std::printf("    %s, operation: %s\n", name, e.what()); } ++(flush ? t.flushRefused : t.opRefused); tallyWhy(t, flush ? "flush operation" : "operation", e); } } }
  // points: the referee is the volume of boolean() with a small box round the point (all of it, or nothing)
  if (all) for (int k = 0; k < 4; ++k) { static const long long f[4][6] = {{1, 3, 2, 5, 3, 7}, {5, 7, 5, 9, 9, 11}, {2, 9, 7, 11, 6, 13}, {8, 9, 1, 12, 4, 5}};
    const V3 P = v3(Q::fromDouble(lo[0]) + (Q::fromDouble(hi[0]) - Q::fromDouble(lo[0])) * q(f[k][0], f[k][1]), Q::fromDouble(lo[1]) + (Q::fromDouble(hi[1]) - Q::fromDouble(lo[1])) * q(f[k][2], f[k][3]), Q::fromDouble(lo[2]) + (Q::fromDouble(hi[2]) - Q::fromDouble(lo[2])) * q(f[k][4], f[k][5]));
    const Q h = q(1, 1 << 20); double ref = -1; try { ref = volume(boolean(mR, mBox(P[0] - h, P[1] - h, P[2] - h, P[0] + h, P[1] + h, P[2] + h), Op::Intersection)); } catch (const std::exception&) {}
    const double full = 8 * h.toDouble() * h.toDouble() * h.toDouble(); const int want = ref < 0 ? -1 : ref > 0.999 * full ? 1 : ref < 0.001 * full ? 0 : -1;
    try { const int in = tbPointInSolid(R, P); if (want >= 0 && in != want) wrong("a point inside (1) or outside (0)", in, want); else ++t.point; }
    catch (const BoolError& e) { if (e.stage != "unsupported") { ++t.bad; CHECK(false); std::printf("    %s, point: %s\n", name, e.what()); } ++t.pointRefused; } }
}
static void narrowReport(const NarrowTally& t) {
  std::printf("  handed on, %d solids with a face in parts: mesh %d (refused %d), STEP and back %d (refused %d), cuts %d (refused %d), operations with a box %d (refused %d), with a flush box %d (refused %d), points %d (refused %d); wrong %d\n",
    t.solids, t.mesh, t.meshRefused, t.step, t.stepRefused, t.cut, t.cutRefused, t.op, t.opRefused, t.flushOp, t.flushRefused, t.point, t.pointRefused, t.bad);
  for (const auto& kv : t.why) std::printf("      refused x%d: %s\n", kv.second, kv.first.c_str());
}
static void testNarrow() {
  std::printf("== a face of the result that narrows to a point: one face for each of its parts (exact; tbCheck takes the parts together)\n");
  const double t00 = now(); const Q tiny = q(1, 1LL << 40); std::string why; NarrowTally tally;
  const MixedSolid cube = mBox(q(0), q(0), q(0), q(2), q(2), q(2)); const TbSolid cubeT = box(q(0), q(0), q(0), q(2), q(2), q(2));
  const Op ops[3] = {Op::Union, Op::Intersection, Op::Difference};
  // ---- a. known volumes
  { // the step: a box on an L, flush with its two inner sides. In the union the planes x = 2 and y = 2 carry two rectangles
    // each that meet in (2, 2, 1), and so does the top z = 1 of the L, of which the box leaves two rectangles: the 8 planes
    // of the L and the top of the box (its sides are in planes of the L), three faces in two parts - 9 surfaces, 12 faces
    const std::vector<std::array<Q, 2>> P = {{q(0), q(0)}, {q(4), q(0)}, {q(4), q(2)}, {q(2), q(2)}, {q(2), q(4)}, {q(0), q(4)}}; const TbSolid L = tbPrism(P, q(0), q(1)); const MixedSolid mL = mPrism(P, q(0), q(1));
    const TbSolid b = box(q(0), q(0), q(1), q(2), q(2), q(2)); const MixedSolid mb = mBox(q(0), q(0), q(1), q(2), q(2), q(2));
    throughCase("a step on an L, flush with its inner sides", mL, mb, 16, 0, 12, 12, 0, 8, "", &L, &b);
    const TbSolid R = tbBoolean(L, b, Op::Union); CHECK(narrowFaces(R) == 3); CHECK(tbCounts(R).surfaces == 9); narrowOn("the step", R, boolean(mL, mb, Op::Union), tally); }
  { // the cube and an oblique block o + a U + b V + c W with o = (2, 2, 2), U = (2, 0, 0), V = (0, 2, 0), W = (-1, -1, -1): the
    // tops of the two lie in z = 2 and meet in the corner (2, 2, 2) alone; below, the block leans into the cube. A point
    // of the block is in the cube when 2a <= c and 2b <= c: 1/12 of the block (volume 4). The union: the cube's five other
    // faces, the block's five, and the top in two parts - 12 faces on 11 surfaces
    const V3 o = v3(q(2), q(2), q(2)), U = v3(q(2), q(0), q(0)), V = v3(q(0), q(2), q(0)), W = v3(q(-1), q(-1), q(-1)); const TbSolid B = tbBlock(o, U, V, W); const MixedSolid mB = mBlock(o, U, V, W);
    throughCase("cube, an oblique block: the tops corner to corner", cube, mB, 12 - 1.0 / 3, 1.0 / 3, 8 - 1.0 / 3, 12, -1, -1, "", &cubeT, &B);
    const TbSolid R = tbBoolean(cubeT, B, Op::Union); CHECK(narrowFaces(R) == 1); CHECK(tbCounts(R).surfaces == 11); narrowOn("cube and oblique block", R, boolean(cube, mB, Op::Union), tally);
    // ---- b. nearly so: the block moved by 2^-40 along the diagonal of the top (the tops apart, or overlapping in a
    // square of that size), and up or down (not flush). Right or refused; a result that is solved has no face in parts
    for (int sg : {-1, 1}) for (int dir = 0; dir < 2; ++dir) { const V3 sh = dir ? v3(q(0), q(0), tiny * q(sg)) : v3(tiny * q(sg), tiny * q(sg), q(0)); const TbSolid B2 = tbBlock(o + sh, U, V, W); int solved = 0;
      const double d = tiny.toDouble() * sg, in = dir ? 1.0 / 3 : ((1 - d) * (1 - d) * (1 - d) + (d < 0 ? d * d * d : 0)) / 3;
      const double e[3] = {12 - in, in, 8 - in};
      for (int k = 0; k < 3; ++k) { try { const TbSolid R2 = tbBoolean(cubeT, B2, ops[k]); ++solved; CHECK(std::fabs(vol(R2) - e[k]) < 1e-9 * 8); CHECK(narrowFaces(R2) == 0); } catch (const BoolError& x) { CHECK(x.stage == "unsupported"); why = x.what(); } }
      std::printf("  %-66s solved %d of 3 (the others refused%s%.90s)\n", dir ? (sg < 0 ? "  the block 2^-40 lower" : "  the block 2^-40 higher") : (sg < 0 ? "  the block 2^-40 into the cube along the diagonal" : "  the block 2^-40 away along the diagonal"), solved, solved < 3 ? ": " : "", solved < 3 ? why.substr(why.size() > 90 ? why.size() - 90 : 0).c_str() : ""); } }
  { // a part that touches itself: a wedge with its edge through the point (2, 2, 1) of the upright edge of the cube, across
    // it, so small that what it takes from the sides x = 2 and y = 2 of the cube is a hole against the rim of each. That
    // is one region whose boundary passes the point twice: not held (the union and the cube without the wedge are refused by that name; what the two have in common is solved)
    const V3 X = v3(q(2), q(2), q(1)), U = v3(q(2), q(-2), q(0)), V = v3(q(-1, 4), q(-1, 4), q(1, 2)), W = v3(q(-1, 4), q(-1, 4), q(-1, 2)); const V3 o = X - U * q(1, 2);
    const TbSolid B = tbBlock(o, U, V, W); const MixedSolid mB = mBlock(o, U, V, W); const double vb = vol(B);
    double in = -1; try { in = volume(boolean(cube, mB, Op::Intersection)); } catch (const std::exception&) {}
    throughCase("cube, a small wedge across its edge (a hole against the rim)", cube, mB, -1, in, -1, -1, -1, -1, "a hole against its rim", &cubeT, &B); (void)vb; }
  // ---- c. random placements, against boolean(): a block with a corner (or a point of an edge) of its top at a corner or
  // a point of an edge of the top of the cube, the two tops in one plane, the block leaning any way below
  { std::mt19937 rng(20261211); auto ri = [&](int lo, int hi) { return (int)(rng() % (unsigned)(hi - lo + 1)) + lo; };
    const int N = 3 * RANDOM_N; int solved = 0, refusedN = 0, bad = 0, parts = 0, handed = 0; double worst = 0, worstId = 0; const double t0 = now(); std::map<std::string, int> whyN; TouchTally touch;
    for (int it = 0; it < N; ++it) {
      const int kind = ri(0, 2);  // 0: corner to corner; 1: a corner of the block on an edge of the cube's top; 2: an edge of the block's top through a corner of the cube's top
      V3 U, V, W;
      for (;;) { U = v3(q(ri(-6, 6), 3), q(ri(-6, 6), 3), q(0)); V = v3(q(ri(-6, 6), 3), q(ri(-6, 6), 3), q(0)); W = v3(q(ri(-5, 5), 4), q(ri(-5, 5), 4), q(-ri(1, 5), 3)); if (dot(cross(U, V), W).sign() != 0) break; }
      const V3 X = kind == 1 ? v3(q(2), q(ri(1, 6), 4), q(2)) : v3(q(2), q(2), q(2));
      const V3 o = kind == 2 ? X - U * q(ri(1, 4), 5) : X;
      const MixedSolid mB = mBlock(o, U, V, W); const TbSolid B = tbBlock(o, U, V, W);
      double v[3]; int got = 0; const double va = 8, vb = vol(B), sc = std::max(va, vb);
      for (int k = 0; k < 3; ++k) {
        double ref = -1; MixedSolid mR; RefTopo topo; try { mR = boolean(cube, mB, ops[k]); ref = volume(mR); topo = refTopology(mR); } catch (const std::exception&) {}
        try { const TbSolid Rr = tbBoolean(cubeT, B, ops[k]); v[k] = vol(Rr); ++got; const int nf = Rr.faces.empty() ? 0 : narrowFaces(Rr); if (nf) ++parts; if (!Rr.faces.empty()) touch.add("solved", topo);
          if (ref >= 0) { const double d = std::fabs(v[k] - ref) / sc; worst = std::max(worst, d); if (d < 1e-9) ++solved; else { ++bad; std::printf("    placement %d, operation %d: %.15g, the referee %.15g\n", it, k, v[k], ref); } } else { ++bad; std::printf("    placement %d, operation %d: no referee\n", it, k); }
          if (nf && ref >= 0 && handed < 2 * RANDOM_N) { ++handed; char nm[64]; std::snprintf(nm, sizeof nm, "placement %d, operation %d", it, k); narrowOn(nm, Rr, mR, tally, handed <= RANDOM_N / 2); } }
        catch (const BoolError& e) { ++refusedN; if (e.stage != "unsupported") { ++bad; std::printf("    placement %d, operation %d: %s\n", it, k, e.what()); }
          std::string w = e.what(); touch.add(touchKind(w), topo); if (std::getenv("TB_DBG_TOUCH")) { auto pv = [](const V3& x) { std::printf("(%.6g %.6g %.6g) ", x[0].toDouble(), x[1].toDouble(), x[2].toDouble()); }; std::printf("    DBG placement %d kind %d op %d: %s | referee ok %d edge %d vertex %d | o U V W: ", it, kind, k, touchKind(w).c_str(), (int)topo.ok, topo.alongEdge, topo.inVertex); pv(o); pv(U); pv(V); pv(W); std::printf(" :: %s :: ", w.c_str()); } const size_t sl = w.find(" / as points of four or more planes: "); if (sl != std::string::npos) w = w.substr(sl + 37); const size_t s2 = w.find(" / as lines of three or more planes: "); if (s2 != std::string::npos) w = w.substr(s2 + 37); const size_t c1 = w.find("trimmed B-rep: "); if (c1 != std::string::npos) w = w.substr(c1 + 15);
          { const size_t nw = w.find("is not held as its parts: "); ++whyN[w.substr(0, 60) + (nw != std::string::npos ? " ... " + w.substr(nw + 26) : std::string())]; } }
      }
      if (got == 3) { const double id1 = std::fabs(v[0] + v[1] - va - vb) / sc, id2 = std::fabs(v[2] + v[1] - va) / sc; worstId = std::max(worstId, std::max(id1, id2)); if (!(id1 < 1e-9 && id2 < 1e-9)) { ++bad; std::printf("    placement %d: the identities are off by %.2e %.2e\n", it, id1, id2); } }
    }
    std::printf("  %d placements, %d operations: %d right (against boolean(), worst %.1e; identities %.1e), %d refused, %d wrong; %d results with a face in parts  (%.1f s)\n", N, 3 * N, solved, worst, worstId, refusedN, bad, parts, now() - t0);
    for (const auto& kv : whyN) std::printf("      refused x%d: %s\n", kv.second, kv.first.c_str());
    touch.report(); touchChecks(touch);
    CHECK(bad == 0); CHECK(solved + refusedN == 3 * N); CHECK(solved >= N); CHECK(parts >= 1 || N < 18); }  // (few placements: none of them may leave a face in parts)
  narrowReport(tally); CHECK(tally.bad == 0); CHECK(tally.mesh + tally.cut + tally.op > 0);
  std::printf("  (%.1f s)\n", now() - t00);
}

// ---------------------------------------------------------------- 13. planes and circular cylinders without a common point (exact)
using tbb_detail::TbShape; using tbb_detail::tbShapesApart;
static TbShape shPlane(const V3& n, const Q& d) { TbShape s; s.kind = 1; s.n = n; s.d = d; return s; }
static TbShape shCyl(const V3& a, const V3& c, const Q& r2) { TbShape s; s.kind = 2; s.a = a; s.c = c; s.r2 = r2; return s; }
static void testApart() {
  std::printf("== planes and circular cylinders without a common point: decided exactly, before any search\n");
  const double t0 = now(); const Q tiny = q(1, 1LL << 40);
  // ---- 13a. known, and 2^-40 to either side of touching
  CHECK(tbShapesApart(shPlane(EZ, q(0)), shPlane(EZ, q(1)))); CHECK(tbShapesApart(shPlane(EZ, q(0)), shPlane(EZ * q(-3), q(-1))));
  CHECK(!tbShapesApart(shPlane(EZ, q(2)), shPlane(EZ * q(-3), q(-6)))); CHECK(!tbShapesApart(shPlane(EZ, q(0)), shPlane(EX, q(5)))); CHECK(!tbShapesApart(shPlane(EZ, q(0)), shPlane(v3(q(0), tiny, q(1)), q(1))));
  { const TbShape cy = shCyl(EZ * q(3), v3(q(1), q(1), q(7)), q(4));  // radius 2 about the line x = y = 1
    CHECK(!tbShapesApart(shPlane(EX, q(3)), cy)); CHECK(tbShapesApart(shPlane(EX, q(3) + tiny), cy)); CHECK(!tbShapesApart(cy, shPlane(EX, q(3) - tiny))); CHECK(tbShapesApart(cy, shPlane(EX * q(-2), q(3))));
    CHECK(!tbShapesApart(shPlane(v3(q(1), q(0), tiny), q(100)), cy));  // (not along the axis: they meet somewhere)
    // two cylinders with parallel axes, the points given on the axes at different heights: 5 apart
    const V3 c2 = v3(q(4), q(5), q(-2));
    CHECK(!tbShapesApart(cy, shCyl(EZ, c2, q(9)))); CHECK(tbShapesApart(cy, shCyl(EZ, c2, (q(3) - tiny) * (q(3) - tiny)))); CHECK(!tbShapesApart(cy, shCyl(EZ * q(-1), c2, (q(3) + tiny) * (q(3) + tiny))));
    CHECK(!tbShapesApart(cy, shCyl(EZ, c2, q(49)))); CHECK(tbShapesApart(cy, shCyl(EZ, c2, (q(7) + tiny) * (q(7) + tiny)))); CHECK(!tbShapesApart(cy, shCyl(EZ, c2, (q(7) - tiny) * (q(7) - tiny))));  // (the first inside the second)
    CHECK(tbShapesApart(cy, shCyl(EZ, v3(q(1), q(1), q(-40)), q(1)))); CHECK(!tbShapesApart(cy, shCyl(EZ, v3(q(1), q(1), q(-40)), q(4))));  // (one axis: other radii, the same radius)
    CHECK(!tbShapesApart(cy, shCyl(EX, v3(q(50), q(50), q(50)), q(1)))); CHECK(!tbShapesApart(cy, shCyl(v3(tiny, q(0), q(1)), v3(q(50), q(50), q(0)), q(1)))); }  // (axes not parallel: not decided here)
  { // three: the unit cylinder about the z axis and two planes along it
    const TbShape cy = shCyl(EZ, v3(q(0), q(0), q(3)), q(1));
    CHECK(tbShapesApart(cy, shPlane(EX, q(1, 2)), shPlane(EY, q(1, 2)))); CHECK(!tbShapesApart(cy, shPlane(EX, q(3, 5)), shPlane(EY, q(4, 5)))); CHECK(tbShapesApart(shPlane(EX, q(3, 5)), cy, shPlane(EY, q(4, 5) + tiny))); CHECK(tbShapesApart(shPlane(EX, q(3, 5)), shPlane(EY, q(4, 5) - tiny), cy));
    CHECK(!tbShapesApart(cy, shPlane(EX, q(3, 5)), shPlane(v3(q(0), q(1), q(1)), q(4, 5))));  // (a plane across the axis: not decided here)
    // two cylinders and a plane: the circles meet in x = 1/2; three cylinders through the line x = 3/5, y = 4/5
    const TbShape c2 = shCyl(EZ, v3(q(1), q(0), q(-8)), q(1));
    CHECK(tbShapesApart(cy, c2, shPlane(EY, q(0)))); CHECK(!tbShapesApart(cy, c2, shPlane(EX, q(1, 2)))); CHECK(tbShapesApart(cy, c2, shPlane(EX, q(1, 2) + tiny)));
    const TbShape c3 = shCyl(EZ, v3(q(6, 5), q(0), q(11)), q(1));
    CHECK(!tbShapesApart(cy, c3, shCyl(EZ * q(2), v3(q(3, 5), q(2), q(-5)), q(36, 25)))); CHECK(tbShapesApart(cy, c3, shCyl(EZ, v3(q(3, 5), q(2), q(-5)), q(36, 25) + tiny))); CHECK(tbShapesApart(cy, shCyl(EZ, v3(q(3, 5), q(2), q(-5)), q(36, 25) - tiny), c3)); }
  { // what the patches of a solid lie on
    const TbSolid C = tbCylinder(v3(q(1), q(2), q(0)), 2, q(3, 2), q(-1), q(4)); int planes = 0, cyls = 0;
    for (const auto& S : C.surfaces) for (const BezierPatch& P : S) { const TbShape s = tbb_detail::tbShapeOf(P);
      if (s.kind == 1) { ++planes; CHECK(isZero(cross(s.n, EZ))); }
      if (s.kind == 2) { ++cyls; CHECK(isZero(cross(s.a, EZ))); CHECK(s.r2 == q(9, 4)); CHECK(isZero(cross(s.c - v3(q(1), q(2), q(0)), EZ))); } }
    CHECK(planes >= 2); CHECK(cyls >= 1);
    CHECK(tbb_detail::tbShapeOf(bumpPatch()).kind == 0); }
  // ---- 13b. random, against the same question asked in the plane across the direction, in doubles: lines and circles
  // there, half of the triples through one common point of whole-number coordinates over 5 or 13
  { std::mt19937 rng(77); auto ri = [&](int lo, int hi) { return (int)(rng() % (unsigned)(hi - lo + 1)) + lo; };
    const V3 a0 = v3(q(1, 3), q(2, 3), q(2, 3)), e1 = v3(q(2, 3), q(1, 3), q(-2, 3)), e2 = v3(q(2, 3), q(-2, 3), q(1, 3));
    struct Flat { int kind; double nx, ny, d, cx, cy, r; };
    int n = 0, apartN = 0, meetN = 0, skipped = 0, wrong = 0;
    for (int it = 0; it < 4000; ++it) {
      const bool through = it % 2 == 0; const Q px = q(ri(-6, 6), it % 4 == 0 ? 5 : 13), py = q(ri(-6, 6), 5);
      TbShape sh[3]; Flat fl[3];
      for (int k = 0; k < 3; ++k) {
        if (ri(0, 1) == 0) { Q nx = q(ri(-3, 3)), ny = q(ri(-3, 3)); if (nx.sign() == 0 && ny.sign() == 0) nx = q(1); const Q d = through ? nx * px + ny * py : q(ri(-8, 8), 3);
          sh[k] = shPlane(e1 * nx + e2 * ny, d); fl[k] = Flat{1, nx.toDouble(), ny.toDouble(), d.toDouble(), 0, 0, 0}; }
        else { const Q cx = q(ri(-6, 6), 2), cy = q(ri(-6, 6), 3); Q r2 = through ? (px - cx) * (px - cx) + (py - cy) * (py - cy) : q(ri(1, 30), 4); if (r2.sign() == 0) r2 = q(1);
          sh[k] = shCyl(a0 * q(ri(1, 3) * (ri(0, 1) ? 1 : -1)), e1 * cx + e2 * cy + a0 * q(ri(-9, 9), 2), r2); fl[k] = Flat{2, 0, 0, 0, cx.toDouble(), cy.toDouble(), std::sqrt(r2.toDouble())}; } }
      // the referee: the points of two of them (a line and a line, a line and a circle, two circles), each asked of the third
      auto on = [&](const Flat& f, double x, double y) { return f.kind == 1 ? std::fabs(f.nx * x + f.ny * y - f.d) / std::hypot(f.nx, f.ny) : std::fabs(std::hypot(x - f.cx, y - f.cy) - f.r); };
      auto asLine = [&](const Flat& f, const Flat& g, double L[3]) { if (f.kind == 1) { L[0] = f.nx; L[1] = f.ny; L[2] = f.d; return true; } if (g.kind != 2) return false;
        L[0] = 2 * (g.cx - f.cx); L[1] = 2 * (g.cy - f.cy); L[2] = g.cx * g.cx + g.cy * g.cy - f.cx * f.cx - f.cy * f.cy - g.r * g.r + f.r * f.r; return std::hypot(L[0], L[1]) > 1e-12; };
      int verdict = -1; double margin = 1e300;  // 1: a common point, 0: none
      for (int i = 0; i < 3 && verdict != 1; ++i) for (int j = 0; j < 3 && verdict != 1; ++j) { if (i == j) continue; const int k = 3 - i - j; double L[3];
        if (fl[j].kind != 2 || !asLine(fl[i], fl[j], L)) continue;  // (the line of i - its own, or the common line of the circles i and j - against the circle j)
        const double ll = std::hypot(L[0], L[1]), h = (L[0] * fl[j].cx + L[1] * fl[j].cy - L[2]) / ll, disc = fl[j].r * fl[j].r - h * h; margin = std::min(margin, std::fabs(disc));
        if (disc < 0) { verdict = 0; continue; }
        const double fx = fl[j].cx - h * L[0] / ll, fy = fl[j].cy - h * L[1] / ll, s = std::sqrt(disc); bool any = false;
        for (int sg : {-1, 1}) { const double x = fx + sg * s * (-L[1] / ll), y = fy + sg * s * (L[0] / ll); const double e = std::max(on(fl[i], x, y), on(fl[k], x, y)); if (e < 1e-7) any = true; else margin = std::min(margin, e); }
        verdict = any ? 1 : 0; }
      if (verdict < 0 || (verdict == 0 && margin < 1e-6)) { ++skipped; continue; }  // (three planes, or too near to call in doubles)
      const bool apart = tbShapesApart(sh[0], sh[1], sh[2]); ++n; if (apart) ++apartN; else ++meetN;
      if (apart != (verdict == 0)) { ++wrong; if (wrong < 5) std::printf("    triple %d: apart %d, the referee %d (kinds %d %d %d, through %d)\n", it, (int)apart, verdict, fl[0].kind, fl[1].kind, fl[2].kind, (int)through); } }
    std::printf("  %d triples of planes and cylinders along one direction: %d without a common point, %d with one, %d wrong (%d not asked)\n", n, apartN, meetN, wrong, skipped);
    CHECK(wrong == 0); CHECK(apartN > 500); CHECK(meetN > 500); }
  // ---- 13c. solids: with the question answered beforehand and without it (GEONEL_TB_NOSHAPES is read once per operation)
  { // a box with a hole and a pin beside the hole, and a plate over both: parallel planes with a cylinder, parallel cylinders
    const TbSolid plate = box(q(-3), q(-2), q(0), q(3), q(2), q(1));
    const TbSolid holed = tbBoolean(plate, tbCylinder(v3(q(-1), q(0), q(0)), 2, q(1, 2), q(-1), q(2)), Op::Difference);
    const TbSolid pin = tbCylinder(v3(q(1), q(1, 4), q(0)), 2, q(1, 3), q(1, 2), q(3));
    const double vh = 24 - PI / 4, vp = PI / 9 * 2.5;
    judge("a plate with a hole and a pin beside the hole", holed, pin, PI / 9 * 0.5);
    CHECK(near(vol(holed), vh)); CHECK(near(vol(pin), vp)); }
  std::printf("  (%.1f s)\n", now() - t0);
}

// ---------------------------------------------------------------- 14. a face or an edge of the other solid along a tangent edge (tb_flush.hpp: the six sectors round the line)
// A box with one rounded edge: the plane y = y0, the fillet (a cylinder of radius r round the line x = x0 + r,
// y = y0 + r) and the tangent edge between them at x = x0 + r, y = y0. The auxiliary plane of that edge is x = x0 + r.
// The other solid has a face in that plane, an edge along the line, or a tangent edge of its own there.
// The referees: formulas, the identities, and boolean() of mixed.hpp where it answers.
static MixedSolid roundedAt(Q x0, Q y0, Q z0, Q x1, Q y1, Q z1, Q r, bool top = false) {  // (top: the edge x = x0, y = y1 instead - the fillet below the plane y = y1)
  const MixedSolid B = mBox(x0, y0, z0, x1, y1, z1); const double ye = (top ? y1 : y0).toDouble();
  return filletEdge(B, mVertexAt(B, x0.toDouble(), ye, z0.toDouble()), mVertexAt(B, x0.toDouble(), ye, z1.toDouble()), r);
}
struct AlongTally { int solved = 0, refusedN = 0, referee = 0; double worst = 0; std::map<std::string, int> why; };
// the three operations: each the volume `e[k]`, or refused (never another volume); the referee where it answers
static int alongCase(const char* name, const TbSolid& A, const TbSolid& B, const MixedSolid& mA, const MixedSolid& mB, double eu, double en, double ed, AlongTally* t = nullptr, bool quiet = false) {
  const Op ops[3] = {Op::Union, Op::Intersection, Op::Difference}; const double e[3] = {eu, en, ed}; const double scale = std::max(vol(A), vol(B)), t0 = now(); int solved = 0;
  if (!quiet) std::printf("  %-66s", name);
  for (int k = 0; k < 3; ++k) {
    TbSolid R; try { R = tbBoolean(A, B, ops[k]); }
    catch (const BoolError& x) { const bool ok = x.stage == "unsupported"; CHECK(ok); std::string w = x.what(); const size_t c = w.rfind("trimmed B-rep"); if (c != std::string::npos) w = w.substr(c); if (t) { ++t->refusedN; ++t->why[w]; } if (!quiet || !ok) std::printf(" %c refused (%s)", "und"[k], w.substr(0, 110).c_str()); continue; }
    const double v = vol(R); ++solved; if (t) ++t->solved;
    const bool okV = std::fabs(v - e[k]) < 1e-9 * scale; CHECK(okV); if (t) t->worst = std::max(t->worst, std::fabs(v - e[k]) / scale);
    if (!quiet || !okV) std::printf(" %c %.10g (%d faces%s)", "und"[k], v, R.faces.empty() ? 0 : (int)tbCounts(R).faces, okV ? "" : " WRONG");
    if (!okV) std::printf(" [should be %.12g]", e[k]);
    if (!R.faces.empty()) { CHECK(tbVolume(R).spread() < 1e-8 * std::max(1.0, scale)); try { tbCheck(R); } catch (const std::exception& x) { CHECK(false); std::printf(" [%s]", x.what()); } }
    double ref = -1; try { ref = volume(boolean(mA, mB, ops[k])); } catch (const std::exception&) {}
    if (ref >= 0) { if (t) ++t->referee; const bool okR = std::fabs(v - ref) < 1e-9 * scale; CHECK(okR); if (!okR) std::printf(" [the referee %.12g]", ref); }
  }
  if (!quiet) std::printf("  (%.1f s)\n", now() - t0);
  std::fflush(stdout);
  return solved;
}
static void testAlong() {
  std::printf("[a face, an edge or a tangent edge of the other solid along a tangent edge: formulas, the identities, boolean() as the referee]\n");
  double t0 = now();
  const double F = 1 - PI / 4;  // (what a fillet of radius 1 takes from a unit of length of the edge)
  const MixedSolid mA = roundedAt(q(0), q(0), q(0), q(4), q(3), q(2), q(1)); const TbSolid A = readTangent(mA); const double vA = 24 - 2 * F;
  CHECK(near(vol(A), vA));
  auto bx = [&](Q x0, Q y0, Q z0, Q x1, Q y1, Q z1) { return std::make_pair(box(x0, y0, z0, x1, y1, z1), mBox(x0, y0, z0, x1, y1, z1)); };
  // ---- 14a. known volumes: a box with a face in the auxiliary plane x = 1
  { const auto B = bx(q(1), q(-2), q(1, 2), q(3), q(0), q(3, 2));  // below y = 0, from the tangent edge on: the fillet runs into the side of the box
    CHECK(alongCase("a box below the plane, a side in the plane through the axis", A, B.first, mA, B.second, vA + 4, 0, vA) == 3); }
  { const auto B = bx(q(1), q(-1), q(1, 2), q(3), q(1), q(3, 2));  // through y = 0
    CHECK(alongCase("a box through the plane, a side in the plane through the axis", A, B.first, mA, B.second, vA + 2, 2, vA - 2) == 3); }
  { const auto B = bx(q(-1), q(-1), q(1, 2), q(1), q(1), q(3, 2));  // over the fillet: what is left of the solid starts at x = 1
    CHECK(alongCase("a box over the fillet, a side in the plane through the axis", A, B.first, mA, B.second, vA + 4 - PI / 4, PI / 4, vA - PI / 4) == 3); }
  { const auto B = bx(q(-1), q(-2), q(1, 2), q(1), q(0), q(3, 2));  // below the fillet: its top and the fillet touch along the line (a cusp in the union)
    CHECK(alongCase("a box below the fillet, its top in y = 0 (a cusp in the union)", A, B.first, mA, B.second, vA + 4, 0, vA) >= 2); }
  { const auto B = bx(q(1), q(0), q(1, 2), q(3), q(1), q(3, 2));  // inside, an edge along the tangent edge
    CHECK(alongCase("a box inside, an edge along the tangent edge", A, B.first, mA, B.second, vA, 2, vA - 2) >= 2); }
  // ---- 14b. a tangent edge of each solid on one line
  { const MixedSolid mB = roundedAt(q(0), q(0), q(1), q(4), q(3), q(3), q(1)); const TbSolid B = readTangent(mB);  // the same rounded box, one higher
    CHECK(alongCase("the same rounded box one higher (the tangent edges on one line)", A, B, mA, mB, 1.5 * vA, 0.5 * vA, 0.5 * vA) == 3); }
  { const MixedSolid mB = roundedAt(q(0), q(0), q(-1), q(5), q(4), q(1), q(1)); const TbSolid B = readTangent(mB);  // a wider one, one lower
    CHECK(alongCase("a wider rounded box one lower", A, B, mA, mB, vA + (40 - 2 * F) - 0.5 * vA, 0.5 * vA, 0.5 * vA) == 3); }
  { const MixedSolid mB = roundedAt(q(0), q(-3), q(0), q(4), q(0), q(2), q(1), true); const TbSolid B = readTangent(mB);  // the mirror image below y = 0: the two fillets touch along the line
    alongCase("the mirror image below the plane (two fillets touch along the line)", A, B, mA, mB, 2 * vA, 0, vA); }  // (two cylinders on one line of contact: refused - not yet)
  { const MixedSolid mB = roundedAt(q(0), q(-3), q(1, 2), q(4), q(0), q(3, 2), q(1), true); const TbSolid B = readTangent(mB);  // the same, shorter
    alongCase("the mirror image, shorter", A, B, mA, mB, 1.5 * vA, 0, vA); }
  std::printf("  (known volumes: %.1f s)\n", now() - t0); t0 = now();
  // ---- 14c. degenerate neighbours: refused, or the right volume
  { const auto B = bx(q(1), q(-2), q(-1), q(3), q(0), q(3));  // longer than the tangent edge
    alongCase("a box below the plane, longer than the tangent edge", A, B.first, mA, B.second, vA + 8, 0, vA); }
  { const auto B = bx(q(1), q(-2), q(0), q(3), q(0), q(2));  // the ends in the planes of the ends too
    alongCase("a box below the plane, as long as the tangent edge", A, B.first, mA, B.second, vA + 8, 0, vA); }
  { const auto B = bx(q(1), q(-2), q(1), q(3), q(0), q(3));  // one end in the solid, one outside
    alongCase("a box below the plane, half along the tangent edge", A, B.first, mA, B.second, vA + 8, 0, vA); }
  { const MixedSolid mB = roundedAt(q(0), q(0), q(1), q(4), q(3), q(3), q(1, 2)); const TbSolid B = readTangent(mB);  // a smaller fillet: the tangent edge of the one in the plane of the other
    const double vB = 24 - 2 * F / 4, n = 12 - F;
    alongCase("a rounded box with a smaller fillet one higher", A, B, mA, mB, vA + vB - n, n, vA - n); }
  { const MixedSolid mB = toMixed(makePrism({{{q(1), q(0)}, {q(3), q(-2)}, {q(3), q(0)}}}, q(1, 2), q(3, 2))); const TbSolid B = tbOf(mB);  // a wedge: an edge along the line, no face in the plane through the axis
    alongCase("a wedge below the plane, its edge along the tangent edge", A, B, mA, mB, vA + 2, 0, vA); }
  { const MixedSolid mB = toMixed(makePrism({{{q(1), q(0)}, {q(0), q(-2)}, {q(2), q(-2)}}}, q(1, 2), q(3, 2))); const TbSolid B = tbOf(mB);  // a wedge that stands on the line
    alongCase("a wedge that stands on the tangent edge", A, B, mA, mB, vA + 2, 0, vA); }
  std::printf("  (degenerate neighbours: %.1f s)\n", now() - t0); t0 = now();
  // ---- 14d. random: rounded boxes of random sizes, a box with a side in the plane through the axis, or the same fillet again
  { std::mt19937 rng(20261210); auto ri = [&](int lo, int hi) { return (int)(rng() % (unsigned)(hi - lo + 1)) + lo; };
    AlongTally t; char what[200];
    for (int it = 0; it < RANDOM_N; ++it) {
      const Q r = q(ri(3, 9), 7), a = r + q(ri(8, 30), 11), b = r + q(ri(8, 30), 13), h = q(ri(10, 30), 9);
      const MixedSolid mR = roundedAt(q(0), q(0), q(0), a, b, h, r); const TbSolid R = readTangent(mR); const double vR = vol(R);
      const int kind = it % 3;
      const Q z0 = q(ri(1, 4), 9) * h * q(1, 10), z1 = h - q(ri(1, 4), 7) * h * q(1, 10);
      MixedSolid mB; TbSolid B;
      if (kind == 2) { const Q zz = h * q(ri(2, 7), 9); mB = roundedAt(q(0), q(0), zz, a + q(ri(0, 5), 3), b + q(ri(0, 5), 4), zz + h, r); B = readTangent(mB); }
      else { const bool right = ri(0, 1) == 1; const Q w = q(ri(4, 20), 17), y0 = kind == 0 ? q(-ri(3, 20), 19) : q(-ri(3, 20), 19), y1 = kind == 0 ? q(0) : b * q(ri(2, 7), 9);
        const Q x0 = right ? r : r - w, x1 = right ? r + std::min(w, a - r - q(1, 100)) : r;
        mB = mBox(x0, y0, z0, x1, y1, z1); B = box(x0, y0, z0, x1, y1, z1); }
      // (the volumes: by the referee - boolean() -, which must answer; the identities are checked on what is solved)
      double ref[3]; bool have = true; const Op ops[3] = {Op::Union, Op::Intersection, Op::Difference};
      for (int k = 0; k < 3 && have; ++k) { try { ref[k] = volume(boolean(mR, mB, ops[k])); } catch (const std::exception&) { have = false; } }
      if (!have) { ref[1] = -1; }
      std::snprintf(what, sizeof what, "random %d (kind %d)", it, kind);
      if (have) { CHECK(std::fabs(ref[0] + ref[1] - vR - vol(B)) < 1e-9 * vR); alongCase(what, R, B, mR, mB, ref[0], ref[1], ref[2], &t, true); }
      else std::printf("    (%s: the referee does not answer)\n", what);
    }
    std::printf("  random: %d operations solved (the worst difference to the referee %.1e), %d refused  (%.1f s)\n", t.solved, t.worst, t.refusedN, now() - t0);
    for (const auto& kv : t.why) std::printf("      refused x%d: %s\n", kv.second, kv.first.substr(0, 200).c_str());
    CHECK(t.solved >= 2 * RANDOM_N);
  }
}

// ---------------------------------------------------------------- 16. patches of one height (the far corner of a patch)
// A box as tbBox makes it, but the patches of its four walls are rectangles of a GIVEN height pz0..pz1 - as a reader
// makes them that sizes the patches of every solid of a file from one box. The curve of a wall of one such box and a
// wall of another then ends where a side of the one patch crosses a side of the other (z = pz0 and z = pz1 on both).
// A piece of such a curve that crosses no edge of a face is placed by a line across the patch; the part of the patch
// beyond the line has that far corner too, and a node there says nothing about the line (tb_detail::onLowSide).
static TbSolid tallBox(const V3& lo, const V3& hi, const Q& pz0, const Q& pz1, int salt = 0) {
  TbSpec sp; const V3 ax[3] = {EX, EY, EZ};
  const V3 mid = lo + V3((hi[0] - lo[0]) * q(263, 512), (hi[1] - lo[1]) * q(249, 512), (hi[2] - lo[2]) * q(267, 512));
  double l[3], h[3]; for (int k = 0; k < 3; ++k) { l[k] = lo[k].toDouble(); h[k] = hi[k].toDouble(); }
  const double reach = (h[0] - l[0]) + (h[1] - l[1]) + (h[2] - l[2]); sp.tol = 1e-9 * reach;
  for (int k = 0; k < 3; ++k) for (int up = 0; up < 2; ++up) {
    const Q d = up ? hi[k] : lo[k];
    if (k == 2) sp.surfaces.push_back({tbPlane(ax[k], d, mid, reach, 11 + 2 * k + up + salt)});
    else {  // (x = d: u along y, v along z; y = d: u along z, v along x - X_u x X_v along the axis)
      const int o = 1 - k; const Q m0 = (hi[o] - lo[o]) * q(41 + 2 * k + up + salt, 37), m1 = (hi[o] - lo[o]) * q(53 + 3 * k + up + salt, 43), a0 = lo[o] - m0, a1 = hi[o] + m1;
      auto P = [&](const Q& a, const Q& z) { V3 x = O; x[k] = d; x[o] = a; x[2] = z; return toH(x, q(1)); };
      BezierPatch B; B.du = B.dv = 1; B.u0 = B.v0 = q(0); B.u1 = B.v1 = q(1);
      if (k == 0) B.h = {P(a0, pz0), P(a0, pz1), P(a1, pz0), P(a1, pz1)}; else B.h = {P(a0, pz0), P(a1, pz0), P(a0, pz1), P(a1, pz1)};
      sp.surfaces.push_back({B}); }
    sp.faces.push_back({2 * k + up, up ? 1 : -1}); }
  for (int v = 0; v < 8; ++v) sp.verts.push_back({(v & 1) ? h[0] : l[0], (v & 2) ? h[1] : l[1], (v & 4) ? h[2] : l[2]});
  for (int A = 0; A < 3; ++A) for (int B = A + 1; B < 3; ++B) for (int ha = 0; ha < 2; ++ha) for (int hb = 0; hb < 2; ++hb) {
    const int Cc = 3 - A - B; TbSpecEdge e; e.f0 = 2 * A + ha; e.f1 = 2 * B + hb; e.side0 = hb ? -1 : 1; e.side1 = ha ? -1 : 1;
    e.v0 = (ha << A) | (hb << B); e.v1 = e.v0 | (1 << Cc);
    for (int i = 0; i <= 4; ++i) { std::array<double, 3> x; for (size_t k = 0; k < 3; ++k) x[k] = sp.verts[(size_t)e.v0][k] + (sp.verts[(size_t)e.v1][k] - sp.verts[(size_t)e.v0][k]) * i / 4.0; e.guide.push_back(x); }
    sp.edges.push_back(e);
  }
  return tbBuild(sp);
}
static SsiNode sideNode(int coord, int side, int coord2 = -1, int side2 = 0) { SsiNode n; n.kind = 0; n.coord = coord; n.side = side; n.coord2 = coord2; n.side2 = side2; return n; }
static SsiNode exactNode(int onP, int onQ) { SsiNode n; n.kind = 0; n.exact = true; n.onP = onP; n.onQ = onQ; return n; }
static bool lowRefused(const SsiNode& n, bool first, int ax) { try { (void)tb_detail::onLowSide(n, first, ax); } catch (const BoolError& e) { return e.stage == "unsupported"; } return false; }
static void testPatchSides() {
  std::printf("16. patches of one height: a curve that ends where a side of one patch crosses a side of the other\n");
  // 16a. known answers: the wall x = 2 of A and the wall y = -1 of B meet in a line outside the face of A; it crosses the
  // edges of B only. Whether its pieces are in the face of A is asked of a line across the patch of A.
  { const TbSolid A = tallBox(v3(q(0), q(0), q(0)), v3(q(2), q(2), q(1)), q(-1), q(2)), B = tallBox(v3(q(1), q(-1), q(1, 4)), v3(q(3), q(1), q(3, 4)), q(-1), q(2), 5);
    judge("two boxes, walls of one height", A, B, 0.5);
    Tally t; against(t, A, B, mBox(q(0), q(0), q(0), q(2), q(2), q(1)), mBox(q(1), q(-1), q(1, 4), q(3), q(1), q(3, 4)), "two boxes, walls of one height"); CHECK(t.solved == 3);
    // (the box through the other: a bar through a plate - four curves that cross no edge of the plate's walls)
    const TbSolid P = tallBox(v3(q(0), q(0), q(0)), v3(q(4), q(4), q(1)), q(-2), q(3)), R = tallBox(v3(q(1), q(1), q(-1)), v3(q(2), q(3), q(2)), q(-2), q(3), 3);
    judge("a bar through a plate, walls of one height", P, R, 2.0);
    Tally t2; against(t2, P, R, mBox(q(0), q(0), q(0), q(4), q(4), q(1)), mBox(q(1), q(1), q(-1), q(2), q(3), q(2)), "a bar through a plate"); CHECK(t2.solved == 3);
    // (a pin beside the plate, within its height: nothing in common)
    const TbSolid Pin = tallBox(v3(q(5), q(1), q(1, 4)), v3(q(6), q(2), q(3, 4)), q(-2), q(3), 7);
    judge("a pin beside a plate, walls of one height", P, Pin, 0.0); }
  // 16b. the rule itself, on every kind of node. The line is the low side of the part beyond it: u = 0 (side 3) or v = 0 (side 0).
  { const int n0 = g_checks;
    for (int first = 0; first < 2; ++first) for (int ax = 0; ax < 2; ++ax) {
      const int fx = (first ? 0 : 2) + ax, other = (first ? 2 : 0), low = ax ? 0 : 3; const bool f = first != 0;
      CHECK(tb_detail::onLowSide(sideNode(fx, 0), f, ax));                                   // a plain crossing of the line
      CHECK(!tb_detail::onLowSide(sideNode(fx, 1), f, ax));                                  // the far side of the same coordinate
      CHECK(!tb_detail::onLowSide(sideNode(fx ^ 1, 0), f, ax)); CHECK(!tb_detail::onLowSide(sideNode(fx ^ 1, 1), f, ax));  // the other sides of the part
      for (int c = 0; c < 2; ++c) for (int sd = 0; sd < 2; ++sd) {
        CHECK(!tb_detail::onLowSide(sideNode(other + c, sd), f, ax));                        // a side of the other patch
        CHECK(!tb_detail::onLowSide(sideNode(fx, 1, other + c, sd), f, ax)); CHECK(!tb_detail::onLowSide(sideNode(fx ^ 1, sd, other + c, sd), f, ax));  // a far corner: not on the line
        CHECK(!tb_detail::onLowSide(sideNode(other + c, sd, fx, 1), f, ax));
        CHECK(lowRefused(sideNode(fx, 0, other + c, sd), f, ax)); CHECK(lowRefused(sideNode(other + c, sd, fx, 0), f, ax)); }  // the line through a side of the other patch
      CHECK(lowRefused(sideNode(fx, 0, fx ^ 1, 0), f, ax)); CHECK(lowRefused(sideNode(fx ^ 1, 1, fx, 0), f, ax));  // an end of the line
      { SsiNode s = sideNode(fx, 0); s.seam = 1; CHECK(lowRefused(s, f, ax)); s.seam = 0; s.seamEnd = true; CHECK(lowRefused(s, f, ax)); s = sideNode(fx, 1); s.seam = 1; CHECK(lowRefused(s, f, ax)); s.seam = 0; s.seamEnd = true; CHECK(lowRefused(s, f, ax)); }  // a curve along a side: wherever it is
      for (int mine = 0; mine <= 8; ++mine) for (int oth = 0; oth <= 8; ++oth) {
        const SsiNode e = f ? exactNode(mine, oth) : exactNode(oth, mine); const bool on = mine == low || mine == 4 + low || mine == 4 + (low + 1) % 4;
        if (!on) CHECK(!tb_detail::onLowSide(e, f, ax)); else if (mine == low && oth == 8) CHECK(tb_detail::onLowSide(e, f, ax)); else CHECK(lowRefused(e, f, ax)); } }
    std::printf("  the rule on every kind of node: %d checks\n", g_checks - n0); }
  // 16c. random: two boxes with rational corners, the patches of all eight walls of one height; the referee is boolean()
  { std::mt19937 rng(20261210); auto rnd = [&](int a, int b) { return a + (int)(rng() % (unsigned)(b - a + 1)); }; Tally t; const double t0 = now(); int made = 0;
    for (int it = 0; it < 4 * RANDOM_N; ++it) {
      Q lo[2][3], hi[2][3];
      for (int s = 0; s < 2; ++s) for (int k = 0; k < 3; ++k) { const int a = rnd(-24, 24), w = rnd(5, 30); lo[s][k] = q(2 * a + s, 16); hi[s][k] = q(2 * (a + w) + s, 16); }  // (even and odd sixteenths: no two walls in one plane)
      const Q pz0 = q(-rnd(8, 12)), pz1 = q(rnd(8, 12));
      const TbSolid A = tallBox(v3(lo[0][0], lo[0][1], lo[0][2]), v3(hi[0][0], hi[0][1], hi[0][2]), pz0, pz1, it % 7), B = tallBox(v3(lo[1][0], lo[1][1], lo[1][2]), v3(hi[1][0], hi[1][1], hi[1][2]), pz0, pz1, 3 + it % 5);
      ++made; against(t, A, B, mBox(lo[0][0], lo[0][1], lo[0][2], hi[0][0], hi[0][1], hi[0][2]), mBox(lo[1][0], lo[1][1], lo[1][2], hi[1][0], hi[1][1], hi[1][2]), "random boxes, walls of one height"); }
    report("random boxes, walls of one height", t, now() - t0); CHECK(t.refereeRefused == 0); CHECK(t.solved + 3 * t.refusedN == 3 * made); CHECK(t.solved > 2 * made); }
}
// ---------------------------------------------------------------- the shortcuts of "a point and a solid": the same answers
// tbPointInSolid finds the points of a line on a patch by the search for the common points of three patches, the line
// being two planes. With the shortcuts (tb_boolean.hpp, pointAlong: a line that misses the hull of the patch has no
// point there - exact; the planes are cut down to the box of the patch before the search) and without them
// (tbShortcuts() off: the search as it was), for the same solid and the same point:
//   - where both answer, the answers are the same;
//   - where the way as it was answers, the way with the shortcuts answers too (nothing is lost);
//   - a point on the boundary is refused by both.
// Points of a grid, and the degenerate ones: on a face, on an edge, in a vertex, on a tangent edge, and points from
// which the first line asked (direction 97, 31, 13) runs through a vertex, through an edge or through a point where
// two patches of a cylinder meet - the line is then given up for the next one, by both ways.
static int askPoint(const TbSolid& T, const V3& p, bool shortcuts, double& sec) {
  const bool was = tbShortcuts(); tbShortcuts() = shortcuts; int r = -1; const double t0 = now();
  try { r = tbPointInSolid(T, p); } catch (const BoolError& e) { if (e.stage == "internal") { tbShortcuts() = was; throw; } } catch (...) { tbShortcuts() = was; throw; }
  sec += now() - t0; tbShortcuts() = was; return r;
}
struct FasterTally { int both = 0, differ = 0, lost = 0, gained = 0, neither = 0; double fast = 0, slow = 0; };
static void fasterPoint(FasterTally& t, const TbSolid& T, const V3& p, int expect = -2) {  // expect: 1 / 0 (known), -1 (must be refused by both), -2 (not known)
  const int a = askPoint(T, p, true, t.fast), b = askPoint(T, p, false, t.slow);
  if (a >= 0 && b >= 0) { ++t.both; if (a != b) { ++t.differ; std::printf("    DIFFERENT at (%g, %g, %g): %d with the shortcuts, %d without\n", p[0].toDouble(), p[1].toDouble(), p[2].toDouble(), a, b); } }
  else if (b >= 0) { ++t.lost; std::printf("    LOST at (%g, %g, %g): refused with the shortcuts, %d without\n", p[0].toDouble(), p[1].toDouble(), p[2].toDouble(), b); }
  else if (a >= 0) ++t.gained; else ++t.neither;
  if (expect == -1) CHECK(a < 0 && b < 0);
  if (expect >= 0) { CHECK(a < 0 || a == expect); CHECK(b < 0 || b == expect); }
}
static void fasterGrid(const char* name, const TbSolid& T, const double lo[3], const double hi[3], int n, const std::vector<std::pair<V3, int>>& special) {
  FasterTally t;
  for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) for (int k = 0; k < n; ++k)
    fasterPoint(t, T, v3(Q::fromDouble(lo[0]) + (Q::fromDouble(hi[0]) - Q::fromDouble(lo[0])) * q(97 * i + 13, 97 * n), Q::fromDouble(lo[1]) + (Q::fromDouble(hi[1]) - Q::fromDouble(lo[1])) * q(89 * j + 31, 89 * n), Q::fromDouble(lo[2]) + (Q::fromDouble(hi[2]) - Q::fromDouble(lo[2])) * q(83 * k + 29, 83 * n)));
  const int grid = t.both;
  for (const auto& sp : special) fasterPoint(t, T, sp.first, sp.second);
  std::printf("  %-34s %d points answered by both (%d of the grid), %d different, %d lost, %d answered with the shortcuts only, %d by neither;  %.2f s with, %.2f s without\n", name, t.both, grid, t.differ, t.lost, t.gained, t.neither, t.fast, t.slow);
  CHECK(t.differ == 0); CHECK(t.lost == 0); CHECK(grid > 0);
}
static void testFaster() {
  std::printf("[a point and a solid: with the shortcuts and without, the same answers]\n");
  const V3 d0 = v3(q(97), q(31), q(13));  // (the first direction tbPointInSolid asks along)
  auto back = [&](const V3& x, const Q& t) { return x - d0 * t; };  // (a point from which the first line runs through x)
  { const TbSolid T = box(q(0), q(0), q(0), q(2), q(3), q(5)); const double lo[3] = {-1, -1, -1}, hi[3] = {3, 4, 6};
    fasterGrid("box", T, lo, hi, 3, {
      {v3(q(2), q(1), q(1)), -1}, {v3(q(2), q(3), q(1)), -1}, {v3(q(0), q(0), q(0)), -1},             // on a face, on an edge, in a vertex
      {back(v3(q(2), q(3), q(5)), q(1, 100)), 1}, {back(v3(q(0), q(0), q(0)), q(1, 100)), 0},         // the first line through a vertex: from inside, from outside
      {back(v3(q(2), q(3), q(1)), q(1, 200)), 1}, {back(v3(q(0), q(3, 2), q(0)), q(1, 200)), 0},      // through an edge
      {v3(q(2) - q(1, 1000000), q(1), q(1)), 1}, {v3(q(2) + q(1, 1000000), q(1), q(1)), 0}}); }      // next to a face
  { const TbSolid T = tbCylinder(O, 2, q(1), q(0), q(2)); const double lo[3] = {-1.5, -1.5, -0.5}, hi[3] = {1.5, 1.5, 2.5};
    fasterGrid("cylinder", T, lo, hi, 3, {
      {v3(q(3, 5), q(4, 5), q(1)), -1}, {v3(q(3, 5), q(4, 5), q(2)), -1}, {v3(q(1, 2), q(1, 3), q(0)), -1},  // on the wall, on the rim, on the bottom
      {v3(q(0), q(0), q(1)), 1},                                                                              // on the axis
      {back(v3(q(1), q(0), q(1)), q(1, 200)), 1}, {back(v3(q(0), q(1), q(1)), q(1, 200)), 1}, {back(v3(q(-1), q(0), q(1)), q(1, 200)), 0},  // the first line through points where patches of the wall may meet
      {back(v3(q(3, 5), q(4, 5), q(2)), q(1, 300)), 1},                                                      // through the rim
      {v3(q(3, 5) - q(1, 1000000), q(4, 5), q(1)), 1}, {v3(q(3, 5) + q(1, 1000000), q(4, 5), q(1)), 0}}); }
  { const TbSolid T = tbBall(v3(q(1, 3), q(0), q(1, 5)), q(1)); const double lo[3] = {-1, -1.3, -1}, hi[3] = {1.6, 1.3, 1.4};
    fasterGrid("ball", T, lo, hi, 2, {{v3(q(1, 3), q(0), q(6, 5)), -1}, {v3(q(1, 3), q(0), q(1, 5)), 1}, {back(v3(q(1, 3), q(0), q(6, 5)), q(1, 300)), -2}}); }  // (a pole; the centre; the first line through a pole)
  { const TbSolid T = tbTorusSector(); const double lo[3] = {0.5, 0.5, -0.7}, hi[3] = {2.6, 2.6, 0.7};
    fasterGrid("piece of a torus", T, lo, hi, 2, {}); }
  { // a small rounding on a large block: the patch of the cylinder is small beside the planes of the line (where the way before is slow)
    const TbSolid T = readTangent(roundedEdge(q(4), q(3), q(2), q(1, 4))); const double lo[3] = {-0.25, -0.25, -0.5}, hi[3] = {1, 1, 2.5};
    const Q c = q(1, 4), h = q(1, 4) - q(1, 4) * q(3, 5), g = q(1, 4) - q(1, 4) * q(4, 5);  // (the axis of the rounding is x = y = 1/4; (h, g, z) is a point of it: 1/4 - (3/5, 4/5) / 4)
    fasterGrid("block with a small rounded edge", T, lo, hi, 3, {
      {v3(h, g, q(1)), -1}, {v3(q(0), c, q(1)), -1}, {v3(c, q(0), q(1)), -1}, {v3(q(0), c, q(0)), -1},   // on the rounding, on its two tangent edges, where one ends
      {v3(h + q(1, 1000000), g + q(1, 1000000), q(1)), 1}, {v3(h - q(1, 1000000), g - q(1, 1000000), q(1)), 0},
      {v3(q(1, 100), q(1, 100), q(1)), 0}, {v3(q(1, 10), q(1, 10), q(1)), 1},                         // between the rounding and the corner it took away; inside
      {back(v3(q(0), c, q(1)), q(1, 500)), 0}, {back(v3(h, g, q(1)), q(1, 500)), 0}}); }              // the first line through a tangent edge, and through the rounding, from outside
}

// ---------------------------------------------------------------- the size of the patch of a plane that is put together
// A plane that carries a face of both solids (tb_flush.hpp: commonSurfaces), or two faces of one (tbMergePlanes), gets
// one new patch. It is put round the faces of the solids (tbb_detail::tbFacesBox) - until 2026-12-11 round the patches
// the plane had, each several times larger than what it held, so that the planes of a result that is an operand again
// grew with every operation, and the searches on them were slower every time. Here: results as operands, six deep.
// the longest diagonal of a flat patch that carries a face
static double widestPlane(const TbSolid& T) {
  double w = 0; std::vector<char> face(T.surfaces.size(), 0); for (const TbFace& F : T.faces) face[(size_t)F.surf] = 1;
  for (size_t s = 0; s < T.surfaces.size(); ++s) { if (!face[s] || T.surfaces[s].size() != 1 || !nbool_detail::flatPatch(T.surfaces[s][0]).flat) continue;
    const BezierPatch& P = T.surfaces[s][0]; if (P.du != 1 || P.dv != 1) continue; const P3 c[4] = {d3(fromH(P.h[0])), d3(fromH(P.h[1])), d3(fromH(P.h[2])), d3(fromH(P.h[3]))};
    auto dist = [](const P3& a, const P3& b) { return std::sqrt((a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]) + (a[2] - b[2]) * (a[2] - b[2])); };
    w = std::max(w, std::max(dist(c[0], c[3]), dist(c[1], c[2]))); }
  return w;
}
// A patch of tbPlane reaches at most 2 x 29/16 x 81/41 < 7.17 times `reach` to either side: its diagonal is below
// 20.3 `reach`. Put round the faces of solids of diagonal D (reach D / 2) it is below 10.2 D; the planes of a box as
// tbBox makes them (reach: the sum of its sides, at most sqrt 3 D) are below 35.2 D. Before, six steps deep, a plane
// was at least 1.87^6 = 43 times the patch it began as.
static const double PLANE_SPAN = 35.2;
static void testPlaneSize() {
  std::printf("[the patch of a plane put together from two: round the faces of the solids, not round the patches it had]\n");
  double t0 = now(); char what[200];
  auto diagOf = [](double x, double y, double z) { return std::sqrt(x * x + y * y + z * z); };
  // ---- a. known volumes: results as operands, six deep; the planes stay within PLANE_SPAN of the size of all the solids
  { // boxes side by side: [0, 2 + k] x [0, 2] x [0, 2] (four planes in common every time, and the two that lie against each other)
    TbSolid R = box(q(0), q(0), q(0), q(2), q(2), q(2)); double widest = 0; bool ok = true;
    for (int k = 1; k <= 6 && ok; ++k) {
      try { R = tbBoolean(R, box(q(1 + k), q(0), q(0), q(2 + k), q(2), q(2)), Op::Union); } catch (const BoolError& e) { CHECK(false); std::printf("    boxes side by side, step %d: %s\n", k, e.what()); ok = false; break; }
      CHECK(near(vol(R), 4.0 * (2 + k))); CHECK(tbCounts(R).faces == 6); const double w = widestPlane(R) / diagOf(2 + k, 2, 2); widest = std::max(widest, w); CHECK(w < PLANE_SPAN); }
    std::printf("  %-58s volume %.10g, the widest plane %.1f times the solid  (%.1f s)\n", "six boxes side by side, one after another", vol(R), widest, now() - t0); t0 = now(); }
  { // a long box, slabs taken off its end: [0, 8 - k] x [0, 2] x [0, 2]
    TbSolid R = box(q(0), q(0), q(0), q(8), q(2), q(2)); double widest = 0; bool ok = true;
    for (int k = 1; k <= 6 && ok; ++k) {
      try { R = tbBoolean(R, box(q(8 - k), q(0), q(0), q(9), q(2), q(2)), Op::Difference); } catch (const BoolError& e) { CHECK(false); std::printf("    slabs off a box, step %d: %s\n", k, e.what()); ok = false; break; }
      CHECK(near(vol(R), 4.0 * (8 - k))); CHECK(tbCounts(R).faces == 6); const double w = widestPlane(R) / diagOf(9, 2, 2); widest = std::max(widest, w); CHECK(w < PLANE_SPAN); }
    std::printf("  %-58s volume %.10g, the widest plane %.1f times the first solid  (%.1f s)\n", "six slabs off the end of a box, one after another", vol(R), widest, now() - t0); t0 = now(); }
  { // an L, boxes put in its notch (the faces of the two solids in one plane and next to each other become one face)
    const std::vector<std::array<Q, 2>> P = {{q(0), q(0)}, {q(4), q(0)}, {q(4), q(2)}, {q(2), q(2)}, {q(2), q(4)}, {q(0), q(4)}}; TbSolid R = tbPrism(P, q(0), q(1)); double widest = 0; bool ok = true;
    for (int k = 1; k <= 4 && ok; ++k) {  // the notch [2, 4]^2 filled from the corner (2, 2) outwards: [2, 2 + k/2]^2
      try { R = tbBoolean(R, box(q(2), q(2), q(0), q(2) + q(k, 2), q(2) + q(k, 2), q(1)), Op::Union); } catch (const BoolError& e) { CHECK(false); std::printf("    an L, step %d: %s\n", k, e.what()); ok = false; break; }
      CHECK(near(vol(R), 12 + 0.25 * k * k)); const double w = widestPlane(R) / diagOf(4, 4, 1); widest = std::max(widest, w); CHECK(w < PLANE_SPAN); }
    if (ok) CHECK(tbCounts(R).faces == 6);  // (the notch is full: the box [0, 4]^2 x [0, 1])
    std::printf("  %-58s volume %.10g, the widest plane %.1f times the solid  (%.1f s)\n", "an L, its notch filled in four steps", vol(R), widest, now() - t0); t0 = now(); }
  // ---- b. degenerate: the same solid again and again; a plate a thousand times wider than thick; a rounded edge and boxes on its planes
  { const TbSolid cube = box(q(0), q(0), q(0), q(2), q(2), q(2)); TbSolid R = cube; double widest = 0; bool ok = true;
    for (int k = 1; k <= 5 && ok; ++k) {
      try { R = tbBoolean(R, cube, k % 2 ? Op::Union : Op::Intersection); } catch (const BoolError& e) { CHECK(false); std::printf("    the same box, step %d: %s\n", k, e.what()); ok = false; break; }
      CHECK(near(vol(R), 8)); CHECK(tbCounts(R).faces == 6); const double w = widestPlane(R) / diagOf(2, 2, 2); widest = std::max(widest, w); CHECK(w < PLANE_SPAN); }
    if (ok) { TbSolid E; try { E = tbBoolean(R, cube, Op::Difference); CHECK(E.faces.empty()); } catch (const BoolError& e) { CHECK(false); std::printf("    the same box, the difference: %s\n", e.what()); } }
    std::printf("  %-58s volume %.10g, the widest plane %.1f times the solid  (%.1f s)\n", "the same box five times (union, intersection, ...)", vol(R), widest, now() - t0); t0 = now(); }
  { // layers 1/1000 thick on a plate 4 x 3: the box of the faces is all but flat
    TbSolid R = box(q(0), q(0), q(0), q(4), q(3), q(1, 1000)); double widest = 0; bool ok = true;
    for (int k = 1; k <= 5 && ok; ++k) {
      try { R = tbBoolean(R, box(q(0), q(0), q(k, 1000), q(4), q(3), q(k + 1, 1000)), Op::Union); } catch (const BoolError& e) { CHECK(false); std::printf("    thin layers, step %d: %s\n", k, e.what()); ok = false; break; }
      CHECK(std::fabs(vol(R) - 12 * (k + 1) / 1000.0) < 1e-12); CHECK(tbCounts(R).faces == 6); const double w = widestPlane(R) / diagOf(4, 3, (k + 1) / 1000.0); widest = std::max(widest, w); CHECK(w < PLANE_SPAN); }
    std::printf("  %-58s volume %.10g, the widest plane %.1f times the solid  (%.1f s)\n", "five layers 1/1000 thick on a plate 4 x 3", vol(R), widest, now() - t0); t0 = now(); }
  { // a box with a rounded edge (tangent edges: their auxiliary planes are surfaces too), boxes against its side x = 4 one after another; the kernel's other engine as the referee
    const MixedSolid mE = roundedEdge(q(4), q(3), q(2), q(1)); TbSolid R = readTangent(mE); MixedSolid mR = mE; const double v0 = vol(R); double widest = 0, worst = 0; int solved = 0, refusedN = 0; std::string why;
    for (int k = 1; k <= 3; ++k) {
      const TbSolid B = box(q(3 + k), q(0), q(0), q(4 + k), q(3), q(2)); const MixedSolid mB = mBox(q(3 + k), q(0), q(0), q(4 + k), q(3), q(2));
      try { R = tbBoolean(R, B, Op::Union); } catch (const BoolError& e) { const bool fine = e.stage == "unsupported"; CHECK(fine); ++refusedN; why = e.what(); break; }
      ++solved; CHECK(std::fabs(vol(R) - (v0 + 6.0 * k)) < 1e-9 * (v0 + 6.0 * k)); CHECK(twinsOf(R) == 2);
      try { mR = boolean(mR, mB, Op::Union); const double d = std::fabs(vol(R) - volume(mR)) / volume(mR); worst = std::max(worst, d); CHECK(d < 1e-9); } catch (const std::exception&) {}
      const double w = widestPlane(R) / diagOf(4 + k, 3, 2); widest = std::max(widest, w); CHECK(w < PLANE_SPAN); }
    CHECK(solved >= 1);
    std::printf("  %-58s %d steps solved, %d refused; against the referee %.1e; the widest plane %.1f times the solid  (%.1f s)\n", "a rounded edge, three boxes against its side", solved, refusedN, worst, widest, now() - t0);
    if (refusedN) std::printf("      refused: %.200s\n", why.c_str());
    t0 = now(); }
  // ---- c. random: a box, then three boxes with planes of the first in common, one operation after another; the kernel's
  //         other engine (boolean() of mixed.hpp, the same chain) as the referee of every step
  { std::mt19937 rng(20261211); auto ri = [&](int lo, int hi) { return (int)(rng() % (unsigned)(hi - lo + 1)) + lo; };
    int solved = 0, refusedN = 0, refereeRefused = 0, chains = 0; double worst = 0, widest = 0; std::map<std::string, int> whyN; const Op ops[3] = {Op::Union, Op::Difference, Op::Intersection};
    for (int it = 0; it < 2 * RANDOM_N; ++it) {
      Q a[6]; for (int k = 0; k < 3; ++k) { a[k] = q(ri(-60, 20), 97); a[k + 3] = a[k] + q(ri(80, 160), 89); }
      TbSolid R = box(a[0], a[1], a[2], a[3], a[4], a[5]); MixedSolid mR = mBox(a[0], a[1], a[2], a[3], a[4], a[5]); bool referee = true;
      double lo[3], hi[3]; for (int k = 0; k < 3; ++k) { lo[k] = a[k].toDouble(); hi[k] = a[k + 3].toDouble(); }
      int step = 0;
      for (; step < 3; ++step) {
        Q b[6]; int flush = 0;
        for (int k = 0; k < 3; ++k) { const Q len = a[k + 3] - a[k], f = q(ri(10, 80), 97), g = q(ri(10, 90), 89); const int m = (k == (it + step) % 3) ? ri(1, 2) : ri(0, 4);  // (one axis at least: a plane of the first box)
          switch (m) { case 1: b[k] = a[k]; b[k + 3] = a[k] + len * f; ++flush; break; case 2: b[k + 3] = a[k + 3]; b[k] = a[k + 3] - len * g; ++flush; break; case 3: b[k] = a[k]; b[k + 3] = a[k + 3]; ++flush; break;
            case 4: b[k] = a[k] + len * f * q(1, 2); b[k + 3] = b[k] + len * g * q(1, 3); break; default: b[k] = a[k] + len * f; b[k + 3] = a[k + 3] + len * g; } }
        for (int k = 0; k < 3; ++k) { lo[k] = std::min(lo[k], b[k].toDouble()); hi[k] = std::max(hi[k], b[k + 3].toDouble()); }
        const Op op = ops[step == 2 ? ri(0, 2) : ri(0, 1)]; std::snprintf(what, sizeof what, "chain %d, step %d, operation %d", it, step, (int)op);
        const TbSolid B = box(b[0], b[1], b[2], b[3], b[4], b[5]); const MixedSolid mB = mBox(b[0], b[1], b[2], b[3], b[4], b[5]);
        const TbSolid R0 = R;
        try { R = tbBoolean(R, B, op); } catch (const BoolError& e) { if (e.stage == "internal") { CHECK(false); std::printf("    %s: %s\n", what, e.what()); } ++refusedN; ++whyN[e.what()]; break; }
        if (referee) { try { mR = boolean(mR, mB, op); } catch (const std::exception&) { referee = false; ++refereeRefused; } }
        if (referee) { const double ref = volume(mR), d = std::fabs(vol(R) - ref) / std::max(vol(B), std::max(ref, 1e-300)); worst = std::max(worst, d); ++solved; CHECK(d < 1e-9); if (!(d < 1e-9)) std::printf("    %s: here %.15g, the referee %.15g\n", what, vol(R), ref); }
        if (!referee) byPoints1(R0, B, R, op, what);  // (the referee gave up earlier in the chain: by points)
        if (R.faces.empty()) { ++step; break; }
        const double w = widestPlane(R) / diagOf(hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]); widest = std::max(widest, w); CHECK(w < PLANE_SPAN); if (!(w < PLANE_SPAN)) std::printf("    %s: a plane %.1f times the size of all the solids\n", what, w);
      }
      if (step == 3) ++chains;
    }
    std::printf("  %-34s %d steps solved by both, %d refused here, %d by the referee, %d chains of three to the end; the worst difference to the referee %.1e; the widest plane %.1f times the solids  (%.1f s)\n", "a box and three more, in a chain", solved, refusedN, refereeRefused, chains, worst, widest, now() - t0);
    for (const auto& kv : whyN) std::printf("      refused x%d: %.160s\n", kv.second, kv.first.c_str());
    CHECK(solved >= 3 * RANDOM_N);
  }
}

// ---------------------------------------------------------------- 20. a plane of one solid that touches a cylinder of the other along a line
// (tb_boolean.hpp: tbTouchLine, Mix::touchTriple, Mix::touchPair, Mix::touchRule; tb_flush.hpp the same for flush faces;
//  docs/DECISIONS.md 2026-12-11 "別々の立体の平面と円柱が線で接する配置".)
// The area of the disc of radius r round (cx, cy) in the rectangle [x0, x1] x [y0, y1]: by the corner function
// F(x, y) = the area of the disc round the origin in {X <= x, Y <= y}, integrated in the angle (X = r sin t), in
// pieces between the angles where the integrand has a corner. A formula of its own; nothing of the kernel is in it.
static double discCorner(double r, double x, double y) {
  if (x <= -r || y <= -r) return 0;
  const double t1 = x >= r ? PI / 2 : std::asin(x / r);
  std::vector<double> cut{-PI / 2, t1};
  if (std::fabs(y) < r) for (double t : {-std::acos(std::fabs(y) / r), std::acos(std::fabs(y) / r)}) if (t > -PI / 2 && t < t1) cut.push_back(t);
  std::sort(cut.begin(), cut.end());
  auto f = [&](double t) { const double s = r * std::cos(t); return std::max(0.0, std::min(y, s) + s) * s; };
  double a = 0; for (size_t k = 0; k + 1 < cut.size(); ++k) a += simpson(f, cut[k], cut[k + 1], 4000);
  return a;
}
static double discInRect(double cx, double cy, double r, double x0, double x1, double y0, double y1) {
  return discCorner(r, x1 - cx, y1 - cy) - discCorner(r, x0 - cx, y1 - cy) - discCorner(r, x1 - cx, y0 - cy) + discCorner(r, x0 - cx, y0 - cy);
}
struct TouchLineTally { int right = 0, refusedN = 0, byReferee = 0, identities = 0; double worst = 0, worstRef = 0, worstId = 0; std::map<std::string, int> why; };
static std::string touchWhy(const std::string& w0) { std::string w = w0; const size_t c = w.rfind("trimmed B-rep: "); if (c != std::string::npos) w = w.substr(c + 15); return w.substr(0, 110); }
// One placement, three operations. e[k] >= 0: the volume a formula gives - the operation must give it or be refused,
// and must give it where must[k] is set; e[k] < 0: the result is not a solid (it touches itself) - it must be refused.
// Where all three are solved, the identities; where mA and mB are given, boolean() of mixed.hpp as a second referee.
static void touchLineCase(const char* name, TouchLineTally& t, const TbSolid& A, const TbSolid& B, const double e[3], const bool must[3], const MixedSolid* mA = nullptr, const MixedSolid* mB = nullptr, bool quiet = false) {
  const Op ops[3] = {Op::Union, Op::Intersection, Op::Difference}; double v[3] = {0, 0, 0}; bool ok[3] = {false, false, false}; std::string why[3];
  const double scale = std::max(1e-300, std::max(vol(A), vol(B)));
  for (int k = 0; k < 3; ++k) {
    try { v[k] = vol(tbBoolean(A, B, ops[k])); ok[k] = true; }
    catch (const BoolError& er) { why[k] = er.what(); const bool fine = er.stage == "unsupported"; CHECK(fine); if (!fine) std::printf("    %s, operation %d: %s\n", name, k, er.what()); ++t.refusedN; ++t.why[touchWhy(why[k])]; }
    if (ok[k]) {
      if (e[k] < 0) { CHECK(false); std::printf("    %s, operation %d: solved (volume %.12g), but the result is not a solid: it must be refused\n", name, k, v[k]); continue; }
      const double d = std::fabs(v[k] - e[k]) / scale; t.worst = std::max(t.worst, d); CHECK(d < 1e-9); if (!(d < 1e-9)) std::printf("    %s, operation %d: %.15g, the formula %.15g\n", name, k, v[k], e[k]); else ++t.right;
      if (mA && mB) { try { const double ref = volume(boolean(*mA, *mB, ops[k])); const double dr = std::fabs(v[k] - ref) / scale; t.worstRef = std::max(t.worstRef, dr); ++t.byReferee; CHECK(dr < 1e-9); if (!(dr < 1e-9)) std::printf("    %s, operation %d: %.15g, boolean() %.15g\n", name, k, v[k], ref); } catch (const std::exception&) {} }
    } else if (must[k]) { CHECK(false); std::printf("    %s, operation %d: refused, but it must be solved: %s\n", name, k, why[k].c_str()); }
  }
  if (ok[0] && ok[1] && ok[2]) { const double id1 = std::fabs(v[0] + v[1] - vol(A) - vol(B)) / scale, id2 = std::fabs(v[2] + v[1] - vol(A)) / scale; t.worstId = std::max(t.worstId, std::max(id1, id2)); ++t.identities; CHECK(id1 < 1e-9 && id2 < 1e-9); }
  if (!quiet) { std::printf("  %-46s", name); for (int k = 0; k < 3; ++k) { if (ok[k]) std::printf(" %c %.9g", "und"[k], v[k]); else std::printf(" %c refused", "und"[k]); } std::printf("%c", 10);
    for (int k = 0; k < 3; ++k) if (!ok[k]) std::printf("      %c: %s\n", "und"[k], touchWhy(why[k]).c_str()); }
}
// the box [x0, x1] x [y0, y1] x [z0, z1] and the cylinder round the vertical line through (cx, cy), radius r, from h0 to h1:
// the three volumes by the formula above. `bad`: which operations give something that is not a solid (bit k).
static void boxCylinder(const char* name, TouchLineTally& t, const Q bx[6], const Q& cx, const Q& cy, const Q& r, const Q& h0, const Q& h1, int bad, int mustBits, bool swap = false, bool quiet = false, bool referee = true) {
  const TbSolid A = box(bx[0], bx[1], bx[2], bx[3], bx[4], bx[5]), B = tbCylinder(v3(cx, cy, q(0)), 2, r, h0, h1);
  const double va = vol(A), vb = vol(B), height = overlap(bx[2].toDouble(), bx[5].toDouble(), h0.toDouble(), h1.toDouble());
  const double vn = discInRect(cx.toDouble(), cy.toDouble(), r.toDouble(), bx[0].toDouble(), bx[3].toDouble(), bx[1].toDouble(), bx[4].toDouble()) * height;
  double e[3] = {va + vb - vn, vn, std::max(0.0, (swap ? vb : va) - vn)}; bool must[3]; for (int k = 0; k < 3; ++k) { if (bad & (1 << k)) e[k] = -1; must[k] = (mustBits & (1 << k)) != 0; }
  const MixedSolid mA = mBox(bx[0], bx[1], bx[2], bx[3], bx[4], bx[5]), mB = mCylZ(cx, cy, r, h0, h1);
  if (swap) touchLineCase(name, t, B, A, e, must, referee ? &mB : nullptr, referee ? &mA : nullptr, quiet); else touchLineCase(name, t, A, B, e, must, referee ? &mA : nullptr, referee ? &mB : nullptr, quiet);
}
static void testTouchLine() {
  std::printf("[a plane of one solid touches a cylinder of the other along a line: no cut there; a result that keeps both sides is refused]\n");
  const double t0 = now();
  // ---- the exact test itself
  { const TbShape P = shPlane(v3(q(3), q(0), q(0)), q(6)), C = shCyl(EZ, v3(q(3, 2), q(1), q(0)), q(1, 4)); V3 p0, a;
    CHECK(tbTouchLine(P, C, &p0, &a)); CHECK(tbTouchLine(C, P)); CHECK(isZero(p0 - v3(q(2), q(1), q(0))) && isZero(cross(a, EZ)));
    CHECK(!tbTouchLine(P, shCyl(EZ, v3(q(3, 2) + q(1, 1000000007), q(1), q(0)), q(1, 4))));   // (nearly: through it)
    CHECK(!tbTouchLine(P, shCyl(EZ, v3(q(3, 2) - q(1, 1000000007), q(1), q(0)), q(1, 4))));   // (nearly: apart)
    CHECK(!tbTouchLine(P, shCyl(v3(q(1, 1000000007), q(0), q(1)), v3(q(3, 2), q(1), q(0)), q(1, 4))));  // (the axis not along the plane)
    CHECK(!tbTouchLine(P, P) && !tbTouchLine(C, C));
    CHECK(tbb_detail::tbLineIn(shPlane(EY, q(1)), p0, a) == 1 && tbb_detail::tbLineIn(shPlane(EY, q(2)), p0, a) == 0 && tbb_detail::tbLineIn(shPlane(EZ, q(0)), p0, a) == 0);
    CHECK(tbb_detail::tbLineIn(shCyl(EZ, v3(q(5, 2), q(1), q(0)), q(1, 4)), p0, a) == 1 && tbb_detail::tbLineIn(shCyl(EZ, v3(q(5, 2), q(1), q(0)), q(1, 5)), p0, a) == 0 && tbb_detail::tbLineIn(shCyl(EX, O, q(5)), p0, a) == 0);
    TbShape other; CHECK(tbb_detail::tbLineIn(other, p0, a) == -1); }
  // ---- known placements (the volumes by the formula; which operations are not solids by the picture)
  // (M: which operations must be solved - what is solved today, so that nothing of it is lost; bit k = operation k)
  static const int M[32] = {3, 7, 6, 6, 2, 6, 2, 6, 6, 3, 0, 3, 6, 6, 3, 7, 2, 7, 7, 0, 6, 6};
  TouchLineTally known; const Q B2[6] = {q(0), q(0), q(0), q(2), q(2), q(2)}, half = q(1, 2);
  // a rod inside a box, against its wall x = 2: the box with the rod bored out has a wall of no thickness along the line
  boxCylinder("rod inside, against a wall", known, B2, q(3, 2), q(1), half, half, q(3, 2), 4, M[0]);
  boxCylinder("  the same, the rod first", known, B2, q(3, 2), q(1), half, half, q(3, 2), 0, M[1], true);
  // a rod outside, lying against the wall: the two together touch along the line only
  boxCylinder("rod outside, against a wall", known, B2, q(5, 2), q(1), half, half, q(3, 2), 1, M[2]);
  boxCylinder("  the same, the rod first", known, B2, q(5, 2), q(1), half, half, q(3, 2), 1, M[3], true);
  // the rod inside the wall and out through the top: its rim on the top touches the box's edge in a point
  // (the two together are a solid whose top face narrows to a point there: right or refused)
  boxCylinder("rod inside the wall, through the top", known, B2, q(3, 2), q(1), half, q(1), q(3), 4, M[4]);
  boxCylinder("  the same, the rod first", known, B2, q(3, 2), q(1), half, q(1), q(3), 0, M[5], true);
  boxCylinder("rod inside the wall, through top and bottom", known, B2, q(3, 2), q(1), half, q(-1), q(3), 4, M[6]);
  boxCylinder("  the same, the rod first", known, B2, q(3, 2), q(1), half, q(-1), q(3), 0, M[7], true);
  // as high as the box: the ends of the rod in the planes of the top and the bottom of the box (flush faces: tb_flush.hpp)
  boxCylinder("rod inside, against a wall, as high as the box", known, B2, q(3, 2), q(1), half, q(0), q(2), 4, M[11]);
  boxCylinder("rod outside, against a wall, as high", known, B2, q(5, 2), q(1), half, q(0), q(2), 1, M[12]);
  boxCylinder("  the same, the rod first", known, B2, q(5, 2), q(1), half, q(0), q(2), 1, M[13], true);
  // outside, longer than the wall: the box's edges touch the rod
  boxCylinder("rod outside, longer than the wall", known, B2, q(5, 2), q(1), half, q(-1), q(3), 1, M[8]);
  // in the corner: against two walls
  boxCylinder("rod inside, against two walls", known, B2, q(3, 2), q(3, 2), half, half, q(3, 2), 4, M[9]);
  // a box with a hole bored through it, and a block in the hole whose face touches the hole's wall from within
  { const TbSolid plate = box(q(0), q(0), q(0), q(2), q(2), q(1)), rod = tbCylinder(v3(q(1), q(1), q(0)), 2, half, q(-1), q(2)); const TbSolid H = tbBoolean(plate, rod, Op::Difference);
    const MixedSolid mH = boolean(mBox(q(0), q(0), q(0), q(2), q(2), q(1)), mCylZ(q(1), q(1), half, q(-1), q(2)), Op::Difference);
    const double vh = 4 - PI / 4; CHECK(near(vol(H), vh));
    { const TbSolid D = box(q(1), half, q(-1), q(3, 2), q(3, 2), q(2)); const MixedSolid mD = mBox(q(1), half, q(-1), q(3, 2), q(3, 2), q(2));  // (its corners are in the plate: with the hole's wall it leaves two wedges with a cusp)
      const double vd = 1.5, vn = 0.5 - PI / 8; const double e[3] = {vh + vd - vn, -1, vh - vn}; const bool must[3] = {false, false, false};  // (the two others are solids, and are refused: the wall of the hole and the face of the block are both kept, far from each other - where they are is not looked at)
      touchLineCase("plate with a hole, a block in the hole", known, H, D, e, must, &mH, &mD);
      const double e2[3] = {vh + vd - vn, -1, vd - vn}; touchLineCase("  the same, the block first", known, D, H, e2, must, &mD, &mH); }
    { const TbSolid D = box(q(3, 2), half, q(1, 4), q(7, 4), q(3, 2), q(3, 4)); const MixedSolid mD = mBox(q(3, 2), half, q(1, 4), q(7, 4), q(3, 2), q(3, 4));  // (a block inside the plate, against the hole's wall from the far side)
      const double vd = 0.125; const double e[3] = {vh, vd, -1}; const bool must[3] = {(M[14] & 1) != 0, (M[14] & 2) != 0, false};
      touchLineCase("plate with a hole, a block in the plate", known, H, D, e, must, &mH, &mD);
      const double e2[3] = {vh, vd, 0}; const bool must2[3] = {(M[15] & 1) != 0, (M[15] & 2) != 0, (M[15] & 4) != 0}; touchLineCase("  the same, the block first", known, D, H, e2, must2, &mD, &mH); }
    { const TbSolid D = box(q(3, 2), half, q(-1), q(7, 4), q(3, 2), q(2)); const MixedSolid mD = mBox(q(3, 2), half, q(-1), q(7, 4), q(3, 2), q(2));  // (the same block, longer than the plate is thick: its face comes out where the hole's rim touches it)
      const double vd = 0.75, vn = 0.25; const double e[3] = {vh + vd - vn, vn, -1}; const bool must[3] = {false, (M[16] & 2) != 0, false};
      touchLineCase("plate with a hole, a block through the plate", known, H, D, e, must, &mH, &mD); } }
  std::printf("  known: %d operations right (worst %.1e), %d refused; boolean() agreed on %d (worst %.1e); identities on %d placements (worst %.1e)\n", known.right, known.worst, known.refusedN, known.byReferee, known.worstRef, known.identities, known.worstId);
  // ---- degenerate placements: next to touching, and where the line of touching meets an edge or a vertex
  TouchLineTally deg; const Q tiny = q(1, 1000000000);
  // nearly touching: apart by 1e-9 (no common point: exact), and through the wall by 1e-9 (a thin slice - right or refused, never the answer of the touching placement)
  boxCylinder("inside, 1e-9 short of the wall", deg, B2, q(3, 2) - tiny, q(1), half, half, q(3, 2), 0, M[17]);
  boxCylinder("inside, 1e-9 through the wall", deg, B2, q(3, 2) + tiny, q(1), half, half, q(3, 2), 0, 0, false, false, false);
  boxCylinder("outside, 1e-9 off the wall", deg, B2, q(5, 2) + tiny, q(1), half, half, q(3, 2), 0, M[18]);
  boxCylinder("outside, 1e-9 into the wall", deg, B2, q(5, 2) - tiny, q(1), half, half, q(3, 2), 0, 0, false, false, false);
  // the line of touching along an edge of the box (the rod outside the wall x = 2, its line the edge x = 2, y = 2)
  boxCylinder("the line of touching is an edge of the box", deg, B2, q(5, 2), q(2), half, q(-1), q(3), 1, 0);
  boxCylinder("  the same, the rod as long as the box is high", deg, B2, q(5, 2), q(2), half, half, q(3, 2), 1, 0);
  // the rod's rim touches the wall in a point of an edge of the box (the rod ends in the box's top: flush faces - the other way)
  boxCylinder("the rod ends in the top of the box", deg, B2, q(3, 2), q(1), half, q(1), q(2), 4, 0);
  boxCylinder("the rod stands on the top, in the plane of the wall", deg, B2, q(3, 2), q(1), half, q(2), q(3), 0, 0);  // (its rim touches the edge of the box in a point: the two together are a solid whose top face narrows to a point)
  // the rod's rim touches the wall where a second box has a vertex: the point of touching is a vertex of the other solid
  { const TbSolid A = box(q(0), q(0), q(0), q(2), q(2), q(2)), B = tbCylinder(v3(q(5, 2), q(2), q(0)), 2, half, q(-1), q(2));  // (the line of touching is the edge x = 2, y = 2; the rod ends at the vertex (2, 2, 2))
    const double e[3] = {-1, 0, 8}; const bool must[3] = {false, false, false}; touchLineCase("the rod's rim through a vertex of the box", deg, A, B, e, must); }
  // a rod through the wall next to one that touches it (the cut next to the contact is found as before)
  boxCylinder("rod through the wall (no touching)", deg, B2, q(9, 5), q(1), half, half, q(3, 2), 0, M[19]);
  // a turned block whose face touches the rod: exact rational normals (3-4-5), the face at 5 n . x = 5 r off the axis
  { const V3 U = v3(q(4, 5), q(3, 5), q(0)), V = v3(q(-3, 5), q(4, 5), q(0)); const TbSolid rod = tbCylinder(O, 2, half, q(-1), q(1));
    const TbSolid blk = tbBlock(U * half + V * q(-1) + EZ * q(-2), U, V * q(2), EZ * q(4));   // (its face n = U at U . x = 1/2: against the rod from outside, longer than the rod)
    const double e[3] = {-1, 0, PI / 2}; const bool must[3] = {false, (M[20] & 2) != 0, (M[20] & 4) != 0}; touchLineCase("a turned block against the rod", deg, rod, blk, e, must);
    const TbSolid in = tbBlock(U * q(-3, 2) + V * q(-1) + EZ * q(-1, 2), U * q(2), V * q(2), EZ);            // (the rod through a turned block, inside its wall U . x = 1/2)
    const double e2[3] = {PI / 2 + 4 - PI / 4, PI / 4, PI / 4}; const bool must2[3] = {false, (M[21] & 2) != 0, (M[21] & 4) != 0}; touchLineCase("a rod through a turned block, in its wall", deg, rod, in, e2, must2);
    // a block whose face against the rod is a diamond: the line of touching runs through two of its vertices, and one of them lies on the rod
    const TbSolid dia = tbBlock(v3(half, q(0), q(-1, 2)), EX, v3(q(0), q(1), q(1)), v3(q(0), q(-1), q(1)));
    const double e3[3] = {-1, 0, PI / 2}; const bool must3[3] = {false, false, false}; touchLineCase("a vertex of the block on the rod, on the line", deg, rod, dia, e3, must3); }
  std::printf("  degenerate: %d operations right (worst %.1e), %d refused; boolean() agreed on %d (worst %.1e)\n", deg.right, deg.worst, deg.refusedN, deg.byReferee, deg.worstRef);
  for (const auto& kv : deg.why) std::printf("      refused x%d: %s\n", kv.second, kv.first.c_str());
  // ---- random placements: a box and a rod against one of its walls, inside or outside, anywhere along the wall and at any height
  TouchLineTally rnd; std::mt19937 rng(20261211); auto ri = [&](int lo, int hi) { return (int)(rng() % (unsigned)(hi - lo + 1)) + lo; };
  const int N = 4 * RANDOM_N; int solvedAll = 0, skipped = 0, contacts = 0;
  for (int k = 0; k < N; ++k) {
    const Q bx[6] = {q(0), q(0), q(0), q(ri(24, 48), 16), q(ri(24, 48), 16), q(ri(24, 48), 16)}; const Q r = q(ri(3, 11), 16);
    const int wall = ri(0, 3), inside = ri(0, 1); const Q off = inside ? -r : r;
    Q cx, cy; const Q along = q(ri(-8, 56), 17);  // (anywhere along the wall, also beyond its ends)
    if (wall == 0) { cx = bx[3] + off; cy = along; } else if (wall == 1) { cx = -off; cy = along; } else if (wall == 2) { cy = bx[4] + off; cx = along; } else { cy = -off; cx = along; }
    const Q h0 = q(ri(-16, 40), 19), h1 = h0 + q(ri(5, 40), 19);
    char name[96]; std::snprintf(name, sizeof name, "random %d (wall %d, %s)", k, wall, inside ? "inside" : "outside");
    const bool swap = (k % 2) != 0;
    // (the placements where the line of touching is an edge of the box, or an end of the rod is in the plane of the top or the bottom, are among the degenerate ones above)
    const Q len = wall < 2 ? bx[4] : bx[3]; if (along == q(0) || along == len || h0 == q(0) || h1 == q(0) || h0 == bx[5] || h1 == bx[5]) { ++skipped; continue; }
    // which operations do not give a solid: the line of touching runs in the wall (not beyond its ends) over a height of the rod and the box both -
    // outside, the two together touch along it; inside, the box with the rod bored out has a wall of no thickness there
    const bool contact = along > q(0) && along < len && h0 < bx[5] && h1 > q(0);
    const int bad = !contact ? 0 : inside ? (swap ? 0 : 4) : 1; if (contact) ++contacts;
    const int before = rnd.identities;
    boxCylinder(name, rnd, bx, cx, cy, r, h0, h1, bad, 0, swap, true, k % SLOW_EVERY == 0);
    if (rnd.identities > before) ++solvedAll;
  }
  std::printf("  random: %d placements (%d where the two touch along a line; %d degenerate ones left out), %d operations right by the formula (worst %.1e), %d refused; boolean() agreed on %d (worst %.1e); all three solved on %d placements (identities, worst %.1e)\n", N - skipped, contacts, skipped, rnd.right, rnd.worst, rnd.refusedN, rnd.byReferee, rnd.worstRef, solvedAll, rnd.worstId);
  CHECK(contacts >= (N - skipped) / 4);
  for (const auto& kv : rnd.why) std::printf("      refused x%d: %s\n", kv.second, kv.first.c_str());
  CHECK(rnd.right >= N / 2);  // (the family is not refused wholesale)
  std::printf("    (%.1f s)\n", now() - t0);
}

// ---- 2026-12-12: a plane of one solid touches a cylinder of the other, and the FACES on the two are apart along the
// line in which the surfaces touch (the contact is of parts of the surfaces that are not faces of both): solved.
// (tb_boolean.hpp: faceLineSpan, faceBox, lineInBox, tbSameShape, Mix::touchApart, Mix::touchRule;
//  docs/DECISIONS.md 2026-12-12 "接する平面と円柱の面が離れている配置".)
static int bothKept(const TouchLineTally& t) { int n = 0; for (const auto& kv : t.why) if (kv.first.rfind("a plane touches a cylinder along a line (one of each solid), and the result keeps a face on both", 0) == 0) n += kv.second; return n; }
static void testTouchApart() {
  std::printf("[a plane touches a cylinder of the other solid, and their faces are apart along the line: solved]\n");
  const double t0 = now(); const Q half = q(1, 2), tiny = q(1, 1000000000);
  // ---- the piece of a line in a face, by its edges (exact: the ends are where the line is cut by the planes of the edges)
  { const TbSolid A = box(q(0), q(0), q(0), q(2), q(3), q(5)), R = tbCylinder(v3(q(5, 2), q(1), q(0)), 2, half, q(1), q(4));
    tb_detail::Ctx CA(A), CR(R); const V3 p0 = v3(q(2), q(1), q(0)); int nP = 0, nC = 0; Q l0, l1;
    for (const TbFace& F : A.faces) { if (!tbb_detail::tbSameShape(tbb_detail::tbShapeOf(A.surfaces[(size_t)F.surf][0]), shPlane(EX, q(2)))) continue; ++nP;
      CHECK(tbb_detail::faceLineSpan(CA, F, p0, EZ, l0, l1) == 1 && l0 == q(0) && l1 == q(5));                           // (up the wall x = 2)
      CHECK(tbb_detail::faceLineSpan(CA, F, v3(q(2), q(7, 2), q(0)), EZ, l0, l1) == 0);                                  // (in its plane, beside the face)
      CHECK(tbb_detail::faceLineSpan(CA, F, v3(q(2), q(3), q(0)), EZ, l0, l1) == 1 && l0 <= q(0) && l0 > q(-1, 1000) && l1 >= q(5) && l1 < q(5001, 1000));  // (along an edge of it: the piece of the line in the edge's box)
      CHECK(tbb_detail::faceLineSpan(CA, F, v3(q(2), q(0), q(1)), EY, l0, l1) == 1 && l0 == q(0) && l1 == q(3));         // (across it)
      CHECK(tbb_detail::faceLineSpan(CA, F, v3(q(2), q(0), q(0)), v3(q(0), q(1), q(1)), l0, l1) == 1 && l0 == q(0) && l1 == q(3));  // (from a corner, at 45 degrees)
      CHECK(tbb_detail::faceLineSpan(CA, F, v3(q(2), q(-1), q(6)), v3(q(0), q(1), q(1)), l0, l1) == 0);                  // (past a corner, outside)
      double lo[3], hi[3]; CHECK(tbb_detail::faceBox(CA, F, lo, hi) && lo[0] <= 2 && hi[0] >= 2 && lo[1] <= 0 && hi[1] >= 3 && lo[2] <= 0 && hi[2] >= 5 && hi[1] < 3.001 && hi[2] < 5.001 && hi[0] < 2.001);
      CHECK(tbb_detail::lineInBox(p0, EZ, lo, hi, l0, l1) && l0 <= q(0) && l1 >= q(5) && l1 < q(5001, 1000));
      CHECK(!tbb_detail::lineInBox(v3(q(2), q(4), q(0)), EZ, lo, hi, l0, l1)); }
    for (const TbFace& F : R.faces) { if (tbb_detail::tbShapeOf(R.surfaces[(size_t)F.surf][0]).kind != 2) continue; ++nC;
      CHECK(tbb_detail::faceLineSpan(CR, F, p0, EZ, l0, l1) == 1 && l0 == q(1) && l1 == q(4));                           // (a line of the cylinder: between the planes of its two rims)
      CHECK(tbb_detail::faceLineSpan(CR, F, p0, EZ * q(-2), l0, l1) == 1 && l0 == q(-2) && l1 == q(-1, 2)); }
    CHECK(nP == 1 && nC == 1);
    CHECK(tbb_detail::tbSameShape(shPlane(EX, q(2)), shPlane(EX * q(-3), q(-6))) && !tbb_detail::tbSameShape(shPlane(EX, q(2)), shPlane(EX, q(2) + tiny)) && !tbb_detail::tbSameShape(shPlane(EX, q(2)), shPlane(v3(q(1), tiny, q(0)), q(2))));
    CHECK(tbb_detail::tbSameShape(shCyl(EZ, v3(q(1), q(2), q(0)), q(1, 4)), shCyl(EZ * q(-5), v3(q(1), q(2), q(7)), q(1, 4))) && !tbb_detail::tbSameShape(shCyl(EZ, v3(q(1), q(2), q(0)), q(1, 4)), shCyl(EZ, v3(q(1), q(2), q(0)), q(1, 4) + tiny))
          && !tbb_detail::tbSameShape(shCyl(EZ, v3(q(1), q(2), q(0)), q(1, 4)), shCyl(EZ, v3(q(1) + tiny, q(2), q(0)), q(1, 4))) && !tbb_detail::tbSameShape(shCyl(EZ, O, q(1)), shPlane(EZ, q(0)))); }
  // ---- known placements: the surfaces touch, the faces do not - every operation is a solid, by the formula of testTouchLine
  TouchLineTally known; const Q B2[6] = {q(0), q(0), q(0), q(2), q(2), q(2)};
  // the rod beside the box, against the plane of its wall x = 2 beyond the wall's end (y < 0): the two have no common point
  boxCylinder("outside, beside the wall's end", known, B2, q(5, 2), q(-1), half, half, q(3, 2), 0, 7);
  boxCylinder("  the same, the rod first", known, B2, q(5, 2), q(-1), half, half, q(3, 2), 0, 7, true);
  // the rod above the box, against the plane of the wall from outside and from inside
  boxCylinder("outside, above the wall", known, B2, q(5, 2), q(1), half, q(5, 2), q(7, 2), 0, 7);
  boxCylinder("inside the wall's plane, above the box", known, B2, q(3, 2), q(1), half, q(5, 2), q(7, 2), 0, 7, true);
  // the rod through the next wall (y = 0), against the plane of the wall x = 2 beyond its end: a real cut, and a contact of the surfaces only
  // (what is solved today must stay solved; the rest is refused for other reasons - a point on a side of a patch of the rod, or, in the
  //  check of the result, the rod's rim in a plane of the box that touches the LINE of an edge of the box beyond the edge's end)
  boxCylinder("through the next wall, against the plane beyond", known, B2, q(3, 2), q(-1, 4), half, half, q(3, 2), 0, 0);
  boxCylinder("  the same, the rod first", known, B2, q(3, 2), q(-1, 4), half, half, q(3, 2), 0, 0, true);
  boxCylinder("  the same, as high as the box (flush faces)", known, B2, q(3, 2), q(-1, 4), half, q(0), q(2), 0, 2);
  boxCylinder("  the same, through top and bottom", known, B2, q(3, 2), q(-1, 4), half, q(-1), q(3), 0, 6, true);
  // a plate with a hole, and a block whose face is in a plane that touches the hole's wall - the face ends before the line
  { const TbSolid plate = box(q(0), q(0), q(0), q(2), q(2), q(1)), rod = tbCylinder(v3(q(1), q(1), q(0)), 2, half, q(-1), q(2)); const TbSolid H = tbBoolean(plate, rod, Op::Difference);
    const MixedSolid mH = boolean(mBox(q(0), q(0), q(0), q(2), q(2), q(1)), mCylZ(q(1), q(1), half, q(-1), q(2)), Op::Difference);
    const double vh = 4 - PI / 4; CHECK(near(vol(H), vh));
    const TbSolid D = box(q(3, 2), q(-1), q(-1), q(7, 4), q(1, 4), q(2)); const MixedSolid mD = mBox(q(3, 2), q(-1), q(-1), q(7, 4), q(1, 4), q(2));  // (its face x = 3/2 reaches y = 1/4; the hole's wall touches that plane at y = 1)
    const double vd = 0.25 * 1.25 * 3, vn = 0.25 * 0.25 * 1; const bool must[3] = {true, true, true}, mustN[3] = {false, true, false}, mustND[3] = {false, true, true};
    // (the block goes through the plate: in the plate's bottom and top the hole's rim touches the line of the block's edge beyond its end - the check of the result refuses the faces there)
    const double e[3] = {vh + vd - vn, vn, vh - vn}; touchLineCase("plate with a hole, a block beside the hole", known, H, D, e, mustN, &mH, &mD);
    const double e2[3] = {vh + vd - vn, vn, vd - vn}; touchLineCase("  the same, the block first", known, D, H, e2, mustND, &mD, &mH);
    const TbSolid U = box(q(3, 2), half, q(3, 2), q(7, 4), q(3, 2), q(5, 2)); const MixedSolid mU = mBox(q(3, 2), half, q(3, 2), q(7, 4), q(3, 2), q(5, 2));    // (above the plate: its face passes over the line, half a unit higher than the wall ends)
    const double e3[3] = {vh + 0.25, 0, vh}; touchLineCase("plate with a hole, a block above the hole's wall", known, H, U, e3, must, &mH, &mU); }
  std::printf("  known: %d operations right (worst %.1e), %d refused; boolean() agreed on %d (worst %.1e); identities on %d placements (worst %.1e)\n", known.right, known.worst, known.refusedN, known.byReferee, known.worstRef, known.identities, known.worstId);
  CHECK(known.right >= 21);
  // ---- degenerate: the faces end in ONE point of the line (not apart: the two solids touch in a point - not a solid together), and next to that
  TouchLineTally deg;
  boxCylinder("outside, standing at the height of the top (one point)", deg, B2, q(5, 2), q(1), half, q(2), q(3), 1, 0);
  boxCylinder("  the same, the rod first", deg, B2, q(5, 2), q(1), half, q(2), q(3), 1, 0, true);
  boxCylinder("outside, 1e-9 above the height of the top", deg, B2, q(5, 2), q(1), half, q(2) + tiny, q(3), 0, 7);
  boxCylinder("outside, 1e-9 into the height of the wall", deg, B2, q(5, 2), q(1), half, q(2) - tiny, q(3), 1, 0);
  boxCylinder("outside, the line 1e-9 beyond the wall's end", deg, B2, q(5, 2), -tiny, half, half, q(3, 2), 0, 0);  // (right or refused: today refused, for a point on a side of a patch)
  boxCylinder("outside, the line 1e-9 before the wall's end", deg, B2, q(5, 2), tiny, half, half, q(3, 2), 1, 0);
  // a block turned by 3-4-5 beside the rod: its face in the plane that touches the rod, ending before the line (exact rational normals)
  { const V3 U = v3(q(4, 5), q(3, 5), q(0)), V = v3(q(-3, 5), q(4, 5), q(0)); const TbSolid rod = tbCylinder(O, 2, half, q(-1), q(1));
    const TbSolid blk = tbBlock(U * half + V * q(1, 4) + EZ * q(-2), U, V * q(2), EZ * q(4));   // (its face U . x = 1/2 from V . x = 1/4 on: the line is at V . x = 0)
    const double e[3] = {PI / 2 + 8, 0, PI / 2}; const bool must[3] = {true, true, true}; touchLineCase("a turned block beside the rod, in the plane that touches it", deg, rod, blk, e, must);
    const TbSolid on = tbBlock(U * half + EZ * q(-2), U, V * q(2), EZ * q(4));                    // (from V . x = 0 on: its edge IS the line)
    const double e2[3] = {-1, 0, PI / 2}; const bool must2[3] = {false, false, false}; touchLineCase("  the same, its edge on the line", deg, rod, on, e2, must2); }
  std::printf("  degenerate: %d operations right (worst %.1e), %d refused\n", deg.right, deg.worst, deg.refusedN);
  for (const auto& kv : deg.why) std::printf("      refused x%d: %s\n", kv.second, kv.first.c_str());
  // ---- random placements: a box and a rod against the PLANE of one of its walls, the faces apart along the line
  // (beyond the wall's end, or above or below the box). No operation may be refused for the contact.
  TouchLineTally rnd; std::mt19937 rng(20261212); auto ri = [&](int lo, int hi) { return (int)(rng() % (unsigned)(hi - lo + 1)) + lo; };
  const int N = 4 * RANDOM_N; int solvedAll = 0, cuts = 0;
  for (int k = 0; k < N; ++k) {
    const Q bx[6] = {q(0), q(0), q(0), q(ri(24, 48), 16), q(ri(24, 48), 16), q(ri(24, 48), 16)}; const Q r = q(ri(3, 11), 16);
    const int wall = ri(0, 3), inside = ri(0, 1), how = ri(0, 2); const Q off = inside ? -r : r; const Q len = wall < 2 ? bx[4] : bx[3];
    Q along, h0, h1;
    if (how == 0) { const int far = inside ? ri(1, 5) : ri(1, 14); along = ri(0, 1) ? q(-far, 17) : len + q(far, 17); h0 = q(ri(-16, 40), 19); h1 = h0 + q(ri(5, 40), 19); }      // (beyond an end of the wall, at any height)
    else if (how == 1) { along = q(ri(1, 23), 17); h0 = bx[5] + q(ri(1, 20), 19); h1 = h0 + q(ri(5, 40), 19); }                               // (above the box)
    else { along = q(ri(1, 23), 17); h1 = q(-ri(1, 20), 19); h0 = h1 - q(ri(5, 40), 19); }                                                     // (below it)
    Q cx, cy; if (wall == 0) { cx = bx[3] + off; cy = along; } else if (wall == 1) { cx = -off; cy = along; } else if (wall == 2) { cy = bx[4] + off; cx = along; } else { cy = -off; cx = along; }
    // (left out: an end of the rod in the plane of the top or the bottom with the rod over the box - other contacts, of testTouchLine and testFlush)
    if (how == 0 && (h0 == q(0) || h1 == q(0) || h0 == bx[5] || h1 == bx[5])) { h0 = h0 + q(1, 38); h1 = h1 + q(1, 38); }
    // (the rod must not touch a second wall's plane along a line in that wall: beyond the end by exactly its radius, inside)
    if (how == 0 && inside && (along == -r || along == len + r)) along = along + q(1, 34);
    char name[96]; std::snprintf(name, sizeof name, "random %d (wall %d, %s, %s)", k, wall, inside ? "inside" : "outside", how == 0 ? "beyond the end" : how == 1 ? "above" : "below");
    const double vn = discInRect(cx.toDouble(), cy.toDouble(), r.toDouble(), 0, bx[3].toDouble(), 0, bx[4].toDouble()) * overlap(0, bx[5].toDouble(), h0.toDouble(), h1.toDouble()); if (vn > 1e-12) ++cuts;
    const int before = rnd.identities;
    boxCylinder(name, rnd, bx, cx, cy, r, h0, h1, 0, 0, (k % 2) != 0, true, k % SLOW_EVERY == 0);
    if (rnd.identities > before) ++solvedAll;
  }
  std::printf("  random: %d placements (%d with a common part), %d operations right by the formula (worst %.1e), %d refused (%d of them for the contact); boolean() agreed on %d (worst %.1e); all three solved on %d placements (identities, worst %.1e)\n", N, cuts, rnd.right, rnd.worst, rnd.refusedN, bothKept(rnd), rnd.byReferee, rnd.worstRef, solvedAll, rnd.worstId);
  for (const auto& kv : rnd.why) std::printf("      refused x%d: %s\n", kv.second, kv.first.c_str());
  CHECK(bothKept(rnd) == 0); CHECK(bothKept(known) == 0); CHECK(cuts >= N / 12); CHECK(rnd.right >= 2 * N);
  std::printf("    (%.1f s)\n", now() - t0);
}

// ---------------------------------------------------------------- 19. cusp edges (tb.hpp, tbCuspAllowed; tb_flush.hpp: the six sectors round the line)
// A box with one rounded edge (roundedAt: the plane y = 0, the fillet of radius r round the line x = y = r, the tangent
// line x = r, y = 0) and a box below the plane y = 0 that reaches under the fillet: the union has a GROOVE of angle
// zero between the fillet and the top of the box - two faces that touch along the line, on one side of the plane
// x = r through the axis. The box without the rounded box (the corner the fillet took away) has two BLADES.
// The referees: closed formulas (areas of the cross-section, written out below - nothing of the kernel), the
// identities, and boolean() of mixed.hpp where it answers.
// The area of ([0, a] x [0, b] without the corner the fillet of radius r takes at the origin) within [x0, x1] x [y0, y1]
static double roundedArea(double a, double b, double r, double x0, double x1, double y0, double y1) {
  x0 = std::max(x0, 0.0); x1 = std::min(x1, a); y0 = std::max(y0, 0.0); y1 = std::min(y1, b); if (!(x0 < x1) || !(y0 < y1)) return 0;
  // (the lower border: y = r - sqrt(r^2 - (x - r)^2) for x < r, 0 beyond; x where it is at the height y)
  auto xOf = [&](double y) { return y >= r ? 0.0 : r - std::sqrt(std::max(0.0, r * r - (y - r) * (y - r))); };
  auto prim = [&](double x) { const double t = std::min(r, std::max(-r, x - r)); return 0.5 * (t * std::sqrt(std::max(0.0, r * r - t * t)) + r * r * std::asin(t / r)); };  // (of sqrt(r^2 - (x - r)^2))
  const double xa = xOf(y1), xb = xOf(y0); double s = 0;
  { const double l = std::max(x0, xa), h = std::min(x1, xb); if (l < h) s += (y1 - r) * (h - l) + prim(h) - prim(l); }
  { const double l = std::max(x0, xb); if (l < x1) s += (y1 - y0) * (x1 - l); }
  return s;
}
static double rectArea(double ax0, double ax1, double ay0, double ay1, double x0, double x1, double y0, double y1) { const double w = std::min(ax1, x1) - std::max(ax0, x0), h = std::min(ay1, y1) - std::max(ay0, y0); return w > 0 && h > 0 ? w * h : 0; }
static double overlap1(double a0, double a1, double b0, double b1) { return std::max(0.0, std::min(a1, b1) - std::max(a0, b0)); }
struct CuspTally { int solved = 0, refusedN = 0, referee = 0, wrong = 0; double worst = 0, worstRef = 0; std::map<std::string, int> why; };
// one operation: the volume `want`, or refused (never another volume); tbCheck, the spread of the three volumes, the referee where it answers
static bool cuspOp(const char* name, const TbSolid& A, const TbSolid& B, Op op, double want, CuspTally& t, TbSolid* out = nullptr, const MixedSolid* mA = nullptr, const MixedSolid* mB = nullptr, bool quiet = false) {
  const double scale = std::max(1e-300, std::max(vol(A), vol(B))); TbSolid R;
  try { R = tbBoolean(A, B, op); }
  catch (const BoolError& x) { const bool ok = x.stage == "unsupported"; CHECK(ok); std::string w = x.what(); const size_t c = w.rfind("trimmed B-rep"); if (c != std::string::npos) w = w.substr(c); ++t.refusedN; ++t.why[w.substr(0, 150)]; if (!quiet || !ok) std::printf("    %-58s %c refused (%s)\n", name, "und"[(int)op], w.substr(0, 120).c_str()); return false; }
  const double v = vol(R); ++t.solved; const bool okV = std::fabs(v - want) < 1e-9 * scale; CHECK(okV); if (!okV) ++t.wrong; t.worst = std::max(t.worst, std::fabs(v - want) / scale);
  if (!R.faces.empty()) { CHECK(tbVolume(R).spread() < 1e-8 * std::max(1.0, scale)); try { tbCheck(R); } catch (const std::exception& x) { CHECK(false); std::printf("    %s: the result does not pass the check: %s\n", name, x.what()); } }
  double ref = -1; if (mA && mB) { try { ref = volume(boolean(*mA, *mB, op)); } catch (const std::exception&) {} }
  if (ref >= 0) { ++t.referee; const bool okR = std::fabs(v - ref) < 1e-9 * scale; CHECK(okR); t.worstRef = std::max(t.worstRef, std::fabs(v - ref) / scale); if (!okR) std::printf("    %s: the referee says %.12g\n", name, ref); }
  if (!quiet || !okV) std::printf("    %-58s %c %.12g%s (%d faces, %d tangent edges, %d of them cusps%s)\n", name, "und"[(int)op], v, okV ? "" : " WRONG", R.faces.empty() ? 0 : (int)tbCounts(R).faces, (int)twinsOf(R), tbCusps(R), ref >= 0 ? ", the referee agrees" : "");
  if (!okV) std::printf("      [should be %.12g]\n", want);
  if (out) *out = R;
  return true;
}
static void testCusp() {
  std::printf("[cusp edges: a rounded box on a box (a groove of angle zero), the corner a fillet takes away (two blades); formulas, the identities, boolean() as the referee]\n");
  double t0 = now(); const double F = 1 - PI / 4; std::string why;
  const Q a = q(4), b = q(3), h = q(2), r = q(1);
  const MixedSolid mR = roundedAt(q(0), q(0), q(0), a, b, h, r); const TbSolid R = readTangent(mR); const double vR = 24 - 2 * F;
  CHECK(near(vol(R), vR)); CHECK(tbCusps(R) == 0 && twinsOf(R) == 2);
  auto bx = [&](Q x0, Q y0, Q z0, Q x1, Q y1, Q z1) { return std::make_pair(box(x0, y0, z0, x1, y1, z1), mBox(x0, y0, z0, x1, y1, z1)); };
  // ---- 19a. known volumes: the groove
  CuspTally known; TbSolid U, Ulong, Uflush;
  { const auto B = bx(q(-1), q(-2), q(1, 2), q(3), q(0), q(3, 2));  // under the fillet and beyond it, shorter than the edge: the top y = 0 touches the fillet along (1, 0, z), 1/2 < z < 3/2
    CHECK(cuspOp("a box under the fillet, shorter than the edge", R, B.first, Op::Union, vR + 8, known, &U, &mR, &B.second));
    CHECK(cuspOp("... n", R, B.first, Op::Intersection, 0, known, nullptr, &mR, &B.second)); CHECK(cuspOp("... d", R, B.first, Op::Difference, vR, known, nullptr, &mR, &B.second));
    TbSolid U2; CHECK(cuspOp("... the box first", B.first, R, Op::Union, vR + 8, known, &U2, &B.second, &mR)); CHECK(cuspOp("... the box without the rounded box", B.first, R, Op::Difference, 8, known, nullptr, &B.second, &mR));
    CHECK(tbCusps(U) == 1 && tbCusps(U2) == 1); CHECK(twinsOf(U) == 4);  // (the tangent edge (1, 0, z): a smooth piece below the box's end, the cusp, a smooth piece above; and the other tangent edge (0, 1, z))
  }
  { const auto B = bx(q(-1), q(-2), q(-1), q(3), q(0), q(3));  // longer than the edge: the cusp runs from end to end of the rounded box
    CHECK(cuspOp("a box under the fillet, longer than the edge", R, B.first, Op::Union, vR + 32, known, &Ulong, &mR, &B.second)); CHECK(tbCusps(Ulong) == 1 && twinsOf(Ulong) == 2);
    CHECK(cuspOp("... n", R, B.first, Op::Intersection, 0, known)); CHECK(cuspOp("... d", R, B.first, Op::Difference, vR, known)); }
  { const auto B = bx(q(-1), q(-2), q(0), q(3), q(0), q(2));  // as long as the edge: the ends in one plane - the cusp ends in a corner of the end faces
    if (cuspOp("a box under the fillet, as long as the edge", R, B.first, Op::Union, vR + 16, known, &Uflush, &mR, &B.second)) CHECK(tbCusps(Uflush) == 1);
    cuspOp("... n", R, B.first, Op::Intersection, 0, known); cuspOp("... d", R, B.first, Op::Difference, vR, known); }
  { const auto B = bx(q(-1), q(-2), q(1), q(3), q(0), q(3));  // one end under the rounded box, one beyond it
    TbSolid V; if (cuspOp("a box under the fillet, half along the edge", R, B.first, Op::Union, vR + 16, known, &V, &mR, &B.second)) CHECK(tbCusps(V) == 1); }
  { const auto B = bx(q(-2), q(-1), q(1, 2), q(0), q(2), q(3, 2));  // the other tangent line (0, 1, z): against x = 0 from outside
    TbSolid V; CHECK(cuspOp("a box against the face x = 0, over the other tangent line", R, B.first, Op::Union, vR + 6, known, &V, &mR, &B.second)); CHECK(tbCusps(V) == 1);
    // (both grooves: the first union and this box; the two boxes have [-1, 0] x [-1, 0] x [1/2, 3/2] in common)
    TbSolid W; if (cuspOp("... and the union with the box under the fillet too", U, B.first, Op::Union, vR + 8 + 6 - 1, known, &W)) CHECK(tbCusps(W) == 2); }
  std::printf("  the groove: %d operations solved (the worst difference to the formula %.1e, to boolean() %.1e in %d), %d refused  (%.1f s)\n", known.solved, known.worst, known.worstRef, known.referee, known.refusedN, now() - t0); t0 = now();
  CHECK(known.wrong == 0 && known.solved >= 12);
  // ---- 19b. the books: a cusp edge is two halves on ONE side of the auxiliary plane, the outsides against each other; a reader's check refuses it
  { int n = 0;
    for (int e = 0; e < (int)U.edges.size(); ++e) { const int tw = tbTwin(U, e); if (tw < e || !tbCusp(U, e)) continue; ++n; int sd[2] = {0, 0}, sg[2] = {0, 0};
      for (const TbFace& Fc : U.faces) for (const TbUse& u : Fc.uses) for (int k = 0; k < 2; ++k) if (u.edge == (k ? tw : e)) { sd[k] = u.side; sg[k] = Fc.sign; }
      const auto tc = U.touch.find({std::min(U.edges[(size_t)e].si, U.edges[(size_t)tw].si), std::max(U.edges[(size_t)e].si, U.edges[(size_t)tw].si)});
      CHECK(tc != U.touch.end() && sd[0] == sd[1] && sd[0] != 0 && sg[0] * sg[1] * tc->second.nn == -1); }
    CHECK(n == 1);
    { const TbNoCusp guard; CHECK(refused([&] { tbCheck(U); }, "a cusp edge while cusps are not allowed", &why)); CHECK(why.find("a cusp: not a tangent edge of a smooth boundary") != std::string::npos); }
    try { tbCheck(U); } catch (const std::exception& e) { CHECK(false); std::printf("    %s\n", e.what()); }
  }
  // ---- 19c. a point and a solid with a cusp edge: in the groove, in the fillet, in the box
  { auto sdU = [](double x, double y, double z) {  // (< 0 inside the union of the rounded box and [-1, 3] x [-2, 0] x [1/2, 3/2])
      double m = std::min(std::min(std::min(x, 4 - x), std::min(y, 3 - y)), std::min(z, 2 - z)); if (x < 1 && y < 1) m = std::min(m, 1 - std::sqrt((x - 1) * (x - 1) + (y - 1) * (y - 1)));
      const double mb = std::min(std::min(std::min(x + 1, 3 - x), std::min(y + 2, -y)), std::min(z - 0.5, 1.5 - z)); return -std::max(m, mb); };
    const double lo[3] = {-1.3, -2.3, -0.3}, hi[3] = {4.3, 3.3, 2.3}; grid("a groove, points", U, lo, hi, 5, sdU, RANDOM_N < 12 ? 3 : 1);
    const double lo2[3] = {0.2, -0.3, 0.3}, hi2[3] = {1.4, 0.5, 1.7}; grid("a groove, points near the cusp", U, lo2, hi2, 5, sdU, RANDOM_N < 12 ? 3 : 1);
    // (in the groove next to the line (1, 0, z): outside, however near; just under the top of the box and just inside the fillet: inside)
    int in = 0, out = 0, no = 0;
    for (int k = 0; k < 6; ++k) { const Q z = q(4 + k, 7), dx = q(1, 10 + 30 * k), x = q(1) - dx;  // (the fillet is at y = 1 - sqrt(1 - dx^2), between dx^2 / 2 and dx^2 / 2 + dx^4 / 4 there)
      const Q yGroove = dx * dx * q(1, 4), yFillet = dx * dx * q(3, 4), yBox = q(-1, 100000);
      for (int w = 0; w < 3; ++w) { const Q y = w == 0 ? yGroove : w == 1 ? yFillet : yBox; int got = -1; try { got = tbPointInSolid(U, v3(x, y, z)); } catch (const BoolError& e) { if (e.stage == "internal") CHECK(false); ++no; continue; }
        const bool inside = sdU(x.toDouble(), y.toDouble(), z.toDouble()) < 0; CHECK(got == (inside ? 1 : 0)); CHECK(inside == (w != 0)); ++(got ? in : out); } }
    std::printf("  points next to the cusp: %d inside, %d outside, %d not decided\n", in, out, no); CHECK(in >= 6 && out >= 3);
  }
  std::printf("  (the books and points: %.1f s)\n", now() - t0); t0 = now();
  // ---- 19d. the solid with a cusp edge as an operand: boxes across the cusp, along it, filling the groove; a cut; a mesh; a file
  { CuspTally st; MixedSolid mU; bool haveU = false; try { mU = boolean(mR, mBox(q(-1), q(-2), q(1, 2), q(3), q(0), q(3, 2)), Op::Union); haveU = true; } catch (const std::exception&) {}
    const double vU = vR + 8;
    auto volIn = [&](double x0, double y0, double z0, double x1, double y1, double z1) {  // (of the union within a box: the formula)
      return roundedArea(4, 3, 1, x0, x1, y0, y1) * overlap1(0, 2, z0, z1) + rectArea(-1, 3, -2, 0, x0, x1, y0, y1) * overlap1(0.5, 1.5, z0, z1); };
    struct K { const char* name; Q x0, y0, z0, x1, y1, z1; };
    const std::vector<K> ks = {
      {"a box across the cusp", q(1, 3), q(-1, 2), q(3, 4), q(7, 4), q(1, 2), q(5, 4)},
      {"a box across the cusp and one end of it", q(1, 3), q(-1, 2), q(1, 4), q(7, 4), q(1, 2), q(1)},
      {"a box that holds the cusp", q(1, 3), q(-1, 2), q(1, 4), q(7, 4), q(1, 2), q(7, 4)},
      {"a box away from the cusp", q(9, 4), q(-1), q(3, 4), q(7, 2), q(5, 4), q(5, 4)},
      {"a box in the groove's mouth, across the fillet and the top", q(-1, 2), q(-1, 3), q(3, 4), q(1, 2), q(2, 3), q(5, 4)},
      {"a box with a side in the plane through the axis", q(1), q(-1, 2), q(3, 4), q(2), q(1, 2), q(5, 4)},
      {"a box with a side in the plane through the axis, the other way", q(0), q(-1, 2), q(3, 4), q(1), q(1, 2), q(5, 4)},
      {"a box on the top of the lower box, in the groove's mouth", q(-1, 2), q(0), q(3, 4), q(1, 4), q(1, 2), q(5, 4)},
      {"a box with an edge along the cusp, in the fillet", q(1), q(0), q(3, 4), q(2), q(1, 2), q(5, 4)},
    };
    for (const K& k : ks) { const TbSolid Kb = box(k.x0, k.y0, k.z0, k.x1, k.y1, k.z1); const MixedSolid mK = mBox(k.x0, k.y0, k.z0, k.x1, k.y1, k.z1);
      const double vK = vol(Kb), vn = volIn(k.x0.toDouble(), k.y0.toDouble(), k.z0.toDouble(), k.x1.toDouble(), k.y1.toDouble(), k.z1.toDouble());
      const double want[3] = {vU + vK - vn, vn, vU - vn}; const Op ops[3] = {Op::Union, Op::Intersection, Op::Difference};
      for (int o = 0; o < 3; ++o) cuspOp(k.name, U, Kb, ops[o], want[o], st, nullptr, haveU ? &mU : nullptr, haveU ? &mK : nullptr);
      cuspOp("  ... the box without the solid", Kb, U, Op::Difference, vK - vn, st, nullptr, haveU ? &mK : nullptr, haveU ? &mU : nullptr); }
    std::printf("  a solid with a cusp edge and a box: %d operations solved (the worst difference to the formula %.1e, to boolean() %.1e in %d), %d refused  (%.1f s)\n", st.solved, st.worst, st.worstRef, st.referee, st.refusedN, now() - t0); t0 = now();
    for (const auto& kv : st.why) std::printf("      refused x%d: %s\n", kv.second, kv.first.c_str());
    CHECK(st.wrong == 0 && st.solved >= 28);
    // a cut: across the cusp (z = c), along the groove (x = c, y = c), through the line itself (refused, or the right halves)
    struct Cut { V3 n; Q d; double below; };
    const std::vector<Cut> cuts = {{EZ, q(1), volIn(-9, -9, -9, 9, 9, 1)}, {EZ, q(6, 5), volIn(-9, -9, -9, 9, 9, 1.2)}, {EX, q(1, 2), volIn(-9, -9, -9, 0.5, 9, 9)}, {EY, q(1, 3), volIn(-9, -9, -9, 9, 1.0 / 3, 9)},
                                   {EX, q(1), volIn(-9, -9, -9, 1, 9, 9)}, {EY, q(0), volIn(-9, -9, -9, 9, 0, 9)}, {v3(q(1), q(1), q(0)), q(1), -1}};
    int cutOk = 0, cutNo = 0;
    for (const Cut& c : cuts) { try { const std::array<TbSolid, 2> two = tbCut(U, c.n, c.d); const double v0 = vol(two[0]), v1 = vol(two[1]);
        CHECK(near(v0 + v1, vU)); if (c.below >= 0) CHECK(near(std::min(std::fabs(v0 - c.below), std::fabs(v1 - c.below)), 0)); ++cutOk;
        for (const TbSolid& Tc : two) if (!Tc.faces.empty()) { try { tbCheck(Tc); } catch (const std::exception& e) { CHECK(false); std::printf("    a half of a cut: %s\n", e.what()); } } }
      catch (const BoolError& e) { CHECK(e.stage == "unsupported"); ++cutNo; std::printf("    a cut refused: %s\n", std::string(e.what()).substr(0, 160).c_str()); } }
    std::printf("  cuts of a solid with a cusp edge: %d with the right volumes, %d refused\n", cutOk, cutNo); CHECK(cutOk >= 4);
    // a mesh: closed, of the same volume; a file: written, and read back - refused for its cusp (a file with a cusp edge is not read), or the same volume
    try { const TbMesh M = tbMesh(U, 4); const TbMeshCheck c = tbMeshCheck(M); CHECK(c.closed); CHECK(std::fabs(c.volume - vU) < 2e-2 * vU); std::printf("  the mesh: closed %d, volume %.6g (%.6g)\n", (int)c.closed, c.volume, vU); }
    catch (const BoolError& e) { CHECK(e.stage == "unsupported"); std::printf("  the mesh: refused: %s\n", e.what()); }
    try { TbStepReport rep; const std::string text = tbWriteStep(U, "cusp", &rep); CHECK(!text.empty()); int n = 0, okN = 0; double vb = 0; std::string w;
      for (const TbRead& rd : tbSolidsOfStepAny(text)) { ++n; if (rd.ok) { ++okN; vb += vol(rd.solid); } else w = rd.tb.why + " | " + rd.tb.whyTangent; }
      CHECK(n == 1); if (okN) CHECK(near(vb, vU)); else CHECK(w.find("cusp") != std::string::npos);
      std::printf("  the file: written (%zu characters); read back: %s\n", text.size(), okN ? "read, the same volume" : w.substr(0, 300).c_str()); }
    catch (const BoolError& e) { CHECK(e.stage == "unsupported"); std::printf("  the file: not written: %s\n", e.what()); }
    std::printf("  (%.1f s)\n", now() - t0); t0 = now();
  }
  // ---- 19e. the blades: the box without the rounded box is the corner the fillet took away; with the rounded box again it is the box
  { CuspTally bl; const auto B = bx(q(0), q(0), q(0), a, b, h); TbSolid L, L2;
    CHECK(cuspOp("the box without the rounded box (two blades)", B.first, R, Op::Difference, 2 * F, bl, &L, &B.second, &mR)); CHECK(tbCusps(L) == 2 && tbCounts(L).faces == 5);
    const auto B2 = bx(q(-1), q(-1), q(1, 2), q(2), q(2), q(3, 2));  // a box round the corner, shorter: [-1, 2]^2 without [0, 2]^2 less the corner
    CHECK(cuspOp("a box round the corner without the rounded box", B2.first, R, Op::Difference, 9 - (4 - F), bl, &L2, &B2.second, &mR)); CHECK(tbCusps(L2) == 0);
    if (!L.faces.empty()) {
      TbSolid back; if (cuspOp("the blades and the rounded box: the box again", L, R, Op::Union, 24, bl, &back)) CHECK(tbCusps(back) == 0);
      cuspOp("the blades n the rounded box", L, R, Op::Intersection, 0, bl); cuspOp("the blades without the rounded box", L, R, Op::Difference, 2 * F, bl);
      { TbSolid back2; CHECK(cuspOp("the box without the blades: the rounded box", B.first, L, Op::Difference, vR, bl, &back2)); CHECK(tbCusps(back2) == 0 && twinsOf(back2) == 2 && tbCounts(back2).faces == 7); } cuspOp("the box n the blades", B.first, L, Op::Intersection, 2 * F, bl);
      { const TbSolid Kb = box(q(-1), q(-1), q(1, 2), q(1, 3), q(1, 3), q(3, 2)); const double part = 1.0 / 9 - roundedArea(4, 3, 1, 0, 1.0 / 3, 0, 1.0 / 3);
        cuspOp("the blades n a box across the corner", L, Kb, Op::Intersection, part, bl); cuspOp("the blades without a box across the corner", L, Kb, Op::Difference, 2 * F - part, bl); }
      { const TbSolid Kb = box(q(1, 2), q(-1), q(1, 2), q(3, 2), q(1), q(3, 2));  // across one blade: x from 1/2 to 3/2
        const double part = 0.5 * 1 - roundedArea(4, 3, 1, 0.5, 1, 0, 1); cuspOp("the blades n a box across one blade", L, Kb, Op::Intersection, part, bl); cuspOp("the blades without a box across one blade", L, Kb, Op::Difference, 2 * F - part, bl); }
      auto sdL = [](double x, double y, double z) { const double m = std::min(std::min(std::min(x, 1 - x), std::min(y, 1 - y)), std::min(z, 2 - z)); return -std::min(m, std::sqrt((x - 1) * (x - 1) + (y - 1) * (y - 1)) - 1); };
      const double lo[3] = {-0.2, -0.2, -0.3}, hi[3] = {1.2, 1.2, 2.3}; grid("the blades, points", L, lo, hi, 6, sdL, RANDOM_N < 12 ? 3 : 1);
      try { const std::array<TbSolid, 2> two = tbCut(L, EZ, q(3, 4)); CHECK(near(vol(two[0]) + vol(two[1]), 2 * F)); CHECK(near(std::min(vol(two[0]), vol(two[1])), 0.75 * F)); CHECK(tbCusps(two[0]) == 2 && tbCusps(two[1]) == 2); } catch (const BoolError& e) { CHECK(e.stage == "unsupported"); std::printf("    a cut of the blades refused: %s\n", e.what()); }
    }
    std::printf("  the blades: %d operations solved (the worst difference to the formula %.1e, to boolean() %.1e in %d), %d refused  (%.1f s)\n", bl.solved, bl.worst, bl.worstRef, bl.referee, bl.refusedN, now() - t0); t0 = now();
    for (const auto& kv : bl.why) std::printf("      refused x%d: %s\n", kv.second, kv.first.c_str());
    CHECK(bl.wrong == 0 && bl.solved >= 11);
  }
  // ---- 19f. the neighbours of a cusp: what is not a solid stays refused; what is all but a cusp is solved rightly or refused
  { CuspTally nb;
    auto mustRefuse = [&](const char* name, const TbSolid& A, const TbSolid& B, Op op, const char* words) { std::string w; const bool ok = refused([&] { tbBoolean(A, B, op); }, name, &w); CHECK(ok); if (ok && words) CHECK(w.find(words) != std::string::npos); std::printf("    %-58s %s\n", name, w.substr(0, 170).c_str()); };
    // (a whole cylinder lying on a box: the two touch along a line with faces on both sides of it - four faces at one edge, not a solid)
    mustRefuse("a cylinder lying on a box (four faces at the line)", box(q(-2), q(-2), q(0), q(4), q(0), q(2)), tbCylinder(v3(q(1), q(1), q(0)), 2, q(1), q(1, 2), q(3, 2)), Op::Union, nullptr);
    // (the box ends at the tangent line: its top and its side x = 1 both end there, with the fillet and the face y = 0 - four faces at one edge)
    mustRefuse("a box under the fillet that ends at the tangent line", R, box(q(-1), q(-2), q(1, 2), q(1), q(0), q(3, 2)), Op::Union, "two parts of the result touch along an edge");
    // (the mirror image below the plane: two fillets back to back - again four faces at the line)
    { const MixedSolid mB = roundedAt(q(0), q(-3), q(0), q(4), q(0), q(2), q(1), true); const TbSolid Bm = readTangent(mB); mustRefuse("the mirror image below the plane (two fillets at one line)", R, Bm, Op::Union, nullptr); }
    // the box 1e-9 below the plane (apart), 1e-9 into the rounded box, and with its top tilted about the tangent line by 1 in 1000000007
    const Q tiny = q(1, 1000000000);
    { const auto B = bx(q(-1), q(-2), q(1, 2), q(3), q(0) - tiny, q(3, 2)); const double vB = 4 * (2 - 1e-9);
      cuspOp("the box 1e-9 below the plane", R, B.first, Op::Intersection, 0, nb, nullptr, &mR, &B.second); cuspOp("... d", R, B.first, Op::Difference, vR, nb, nullptr, &mR, &B.second);
      TbSolid V; try { V = tbBoolean(R, B.first, Op::Union); CHECK(near(vol(V), vR + vB)); CHECK(tbCusps(V) == 0); ++nb.solved; std::printf("    %-58s u %.12g, %d cusps\n", "the box 1e-9 below the plane", vol(V), tbCusps(V)); }
      catch (const BoolError& e) { CHECK(e.stage == "unsupported"); ++nb.refusedN; std::printf("    %-58s u refused (%s)\n", "the box 1e-9 below the plane", std::string(e.what()).substr(0, 120).c_str()); } }
    { const auto B = bx(q(-1), q(-2), q(1, 2), q(3), tiny, q(3, 2));  // (1e-9 into it)
      const Op ops[3] = {Op::Union, Op::Intersection, Op::Difference}; const double vn = roundedArea(4, 3, 1, -1, 3, 0, 1e-9), vB = 4 * (2 + 1e-9), want[3] = {vR + vB - vn, vn, vR - vn};
      for (int o = 0; o < 3; ++o) { TbSolid V; if (cuspOp("the box 1e-9 into the rounded box", R, B.first, ops[o], want[o], nb, &V, &mR, &B.second)) CHECK(tbCusps(V) == 0); } }
    { const Q e = q(1, 1000000007);  // the top through the tangent line, rising towards x = 3: y = e (x - 1)
      const MixedSolid mB = mPrism({{q(-1), q(-2)}, {q(3), q(-2)}, {q(3), q(2) * e}, {q(-1), q(-2) * e}}, q(1, 2), q(3, 2)); const TbSolid Bt = tbOf(mB);
      const Op ops[3] = {Op::Union, Op::Intersection, Op::Difference};
      // (without the referee: the prism is 8, and its part in the rounded box is the triangle over 1 < x < 3 below y = e (x - 1), one long)
      for (int o = 0; o < 3; ++o) { double ref = -1; try { ref = volume(boolean(mR, mB, ops[o])); } catch (const std::exception&) {}
        if (ref < 0) { TbSolid V; try { V = tbBoolean(R, Bt, ops[o]); std::printf("    %-58s %c %.12g (no referee)\n", "the top tilted about the tangent line", "und"[o], vol(V)); const double vn = 2.0 / 1000000007, wantT[3] = {vR + 8 - vn, vn, vR - vn}; CHECK(std::fabs(vol(V) - wantT[o]) < 1e-9 * vR); CHECK(tbCusps(V) == 0); ++nb.solved; } catch (const BoolError& x) { CHECK(x.stage == "unsupported"); ++nb.refusedN; std::printf("    %-58s %c refused (%s)\n", "the top tilted about the tangent line", "und"[o], std::string(x.what()).substr(0, 120).c_str()); } }
        else { TbSolid V; if (cuspOp("the top tilted about the tangent line", R, Bt, ops[o], ref, nb, &V)) CHECK(tbCusps(V) == 0); } } }
    std::printf("  the neighbours: %d operations solved (the worst difference %.1e), %d refused  (%.1f s)\n", nb.solved, nb.worst, nb.refusedN, now() - t0); t0 = now();
    CHECK(nb.wrong == 0);
  }
  // ---- 19g. random: rounded boxes of random sizes, a random box under the fillet (or against the other face), then a random box with the union
  { std::mt19937 rng(20261212); auto ri = [&](int lo, int hi) { return (int)(rng() % (unsigned)(hi - lo + 1)) + lo; };
    CuspTally t1, t2; int cusps = 0, idOk = 0; char what[200];
    for (int it = 0; it < RANDOM_N; ++it) {
      const Q rr = q(ri(3, 9), 7), aa = rr + q(ri(8, 30), 11), bb = rr + q(ri(8, 30), 13), hh = q(ri(10, 30), 9);
      const MixedSolid mA = roundedAt(q(0), q(0), q(0), aa, bb, hh, rr); const TbSolid A = readTangent(mA);
      const double ad = aa.toDouble(), bd = bb.toDouble(), hd = hh.toDouble(), rd = rr.toDouble(), vA = (ad * bd - rd * rd * F) * hd; CHECK(near(vol(A), vA));
      // the box: under y = 0 across the line x = r (kind 0), or against x = 0 across the line y = r (kind 1); its ends inside, at, or beyond the ends of the edge
      const int kind = it % 2, ends = ri(0, 3); const Q lo1 = rr * q(ri(-9, 6), 7), hi1 = rr + (kind == 0 ? aa - rr : bb - rr) * q(ri(1, 12), 9), dep = q(ri(2, 15), 8);
      const Q z0 = ends == 1 ? q(0) : ends == 2 ? q(-ri(1, 5), 6) : hh * q(ri(1, 4), 11), z1 = ends == 1 ? hh : ends == 3 ? hh + q(ri(1, 5), 6) : hh * q(ri(6, 10), 11);
      const Q X0 = kind == 0 ? lo1 : q(0) - dep, X1 = kind == 0 ? hi1 : q(0), Y0 = kind == 0 ? q(0) - dep : lo1, Y1 = kind == 0 ? q(0) : hi1;
      const TbSolid B = box(X0, Y0, z0, X1, Y1, z1); const MixedSolid mB = mBox(X0, Y0, z0, X1, Y1, z1); const double vB = vol(B);
      const double bx0 = X0.toDouble(), bx1 = X1.toDouble(), by0 = Y0.toDouble(), by1 = Y1.toDouble(), bz0 = z0.toDouble(), bz1 = z1.toDouble();
      std::snprintf(what, sizeof what, "random %d (kind %d, ends %d)", it, kind, ends);
      TbSolid Un; const bool su = cuspOp(what, A, B, Op::Union, vA + vB, t1, &Un, &mA, &mB, true), sn = cuspOp(what, A, B, Op::Intersection, 0, t1, nullptr, &mA, &mB, true), sd = cuspOp(what, A, B, Op::Difference, vA, t1, nullptr, &mA, &mB, true);
      cuspOp(what, B, A, Op::Difference, vB, t1, nullptr, &mB, &mA, true);
      if (su && sn && sd) ++idOk;
      if (!su) continue;
      CHECK(tbCusps(Un) == 1); cusps += tbCusps(Un);
      // the second operation: a random box, with the union
      MixedSolid mU; bool haveU = false; try { mU = boolean(mA, mB, Op::Union); haveU = true; } catch (const std::exception&) {}
      for (int rep = 0; rep < 2; ++rep) {
        const double lo[3] = {std::min(0.0, bx0), std::min(0.0, by0), std::min(0.0, bz0)}, hi[3] = {std::max(ad, bx1), std::max(bd, by1), std::max(hd, bz1)}; Q k0[3], k1[3];
        for (int c = 0; c < 3; ++c) { const Q l = Q::fromDouble(lo[c]), w = Q::fromDouble(hi[c]) - l; const int u0 = ri(-2, 60), u1 = ri(u0 + 12, u0 + 70); k0[c] = l + w * q(u0, 97); k1[c] = l + w * q(u1, 101); }
        const TbSolid Kb = box(k0[0], k0[1], k0[2], k1[0], k1[1], k1[2]); const MixedSolid mK = mBox(k0[0], k0[1], k0[2], k1[0], k1[1], k1[2]); const double vK = vol(Kb);
        const double x0 = k0[0].toDouble(), x1 = k1[0].toDouble(), y0 = k0[1].toDouble(), y1 = k1[1].toDouble(), zz0 = k0[2].toDouble(), zz1 = k1[2].toDouble();
        const double vn = roundedArea(ad, bd, rd, x0, x1, y0, y1) * overlap1(0, hd, zz0, zz1) + rectArea(bx0, bx1, by0, by1, x0, x1, y0, y1) * overlap1(bz0, bz1, zz0, zz1);
        const double vU = vA + vB, want[3] = {vU + vK - vn, vn, vU - vn}; const Op ops[3] = {Op::Union, Op::Intersection, Op::Difference};
        std::snprintf(what, sizeof what, "random %d, then box %d", it, rep);
        for (int o = 0; o < 3; ++o) cuspOp(what, Un, Kb, ops[o], want[o], t2, nullptr, haveU ? &mU : nullptr, haveU ? &mK : nullptr, true);
      }
    }
    std::printf("  random, a box under a fillet: %d operations solved (the worst difference to the formula %.1e, to boolean() %.1e in %d), %d refused; %d unions with a cusp edge; all three solved in %d placements\n", t1.solved, t1.worst, t1.worstRef, t1.referee, t1.refusedN, cusps, idOk);
    for (const auto& kv : t1.why) std::printf("      refused x%d: %s\n", kv.second, kv.first.c_str());
    std::printf("  random, the union and another box: %d operations solved (the worst difference to the formula %.1e, to boolean() %.1e in %d), %d refused  (%.1f s)\n", t2.solved, t2.worst, t2.worstRef, t2.referee, t2.refusedN, now() - t0);
    for (const auto& kv : t2.why) std::printf("      refused x%d: %s\n", kv.second, kv.first.c_str());
    CHECK(t1.wrong == 0 && t2.wrong == 0); CHECK(cusps >= RANDOM_N / 2); CHECK(t2.solved >= RANDOM_N);
  }
}

// ---- an edge through a point where a seam of one surface crosses a seam of the other (tb.hpp, faceLines).
// A ball of this file has its seams in the planes x = c.x and y = c.y through its centre (meridians) and z = c.z (the
// equator); a cylinder along an axis has four straight seams, round its axis at right angles; the torus round the z
// axis has its seams in the planes x = 0 and y = 0 and four circles round the axis. Where the centre of the one lies
// in a plane of seams of the other, the curve of the two surfaces crosses a seam of each in ONE point - the placement
// of solids drawn on one grid, and the one that was refused ("... a seam of one surface crosses a seam of the other").
// Judged by closed formulas, by boolean() of mixed.hpp, by booleanMany of nurbs_csg.hpp, by the identities, and by
// points (a signed distance); GEONEL_TB_NOSEAMX gives the refusal as it was, which says that the placements are of this kind.
static void envSet(const char* k, const char* v) {
#ifdef _WIN32
  _putenv_s(k, v ? v : "");
#else
  if (v) setenv(k, v, 1); else unsetenv(k);
#endif
}
struct SeamTally { int solved = 0, refusedN = 0, was = 0, wasOther = 0, wasSolved = 0, byReferee = 0, refereeRefused = 0, identities = 0, mesh = 0, meshNo = 0, step = 0, stepNo = 0, cut = 0, cutNo = 0, again = 0, againNo = 0; double worst = 0, worstRef = 0, worstId = 0; std::map<std::string, int> why; };
static std::string seamWhy(const std::string& w0) { std::string w = w0; const size_t c = w.rfind("trimmed B-rep: "); if (c != std::string::npos) w = w.substr(c + 15); return w.substr(0, 120); }
// expectN < 0: no formula. mA / mB: the same two solids for boolean(); nA / nB: for booleanMany. `handOn`: the results as operands and as files.
static void seamCase(const char* name, SeamTally& t, const TbSolid& A, const TbSolid& B, double expectN, const MixedSolid* mA = nullptr, const MixedSolid* mB = nullptr, const NurbsSolid* nA = nullptr, const NurbsSolid* nB = nullptr, bool handOn = false, bool quiet = false) {
  const Op ops[3] = {Op::Union, Op::Intersection, Op::Difference}; const double va = vol(A), vb = vol(B), sc = std::max(va, vb);
  double v[3] = {-1, -1, -1}, was[3] = {-1, -1, -1}; TbSolid R[3]; std::string why; const int by0 = t.byReferee;
  envSet("GEONEL_TB_NOSEAMX", "1");
  for (int k = 0; k < 3; ++k) { try { was[k] = vol(tbBoolean(A, B, ops[k])); ++t.wasSolved; } catch (const BoolError& e) { if (e.stage == "internal") { CHECK(false); std::printf("    %s (as it was), operation %d: %s\n", name, k, e.what()); } if (std::string(e.what()).find("a seam of one surface crosses a seam of the other") != std::string::npos) ++t.was; else ++t.wasOther; } }
  envSet("GEONEL_TB_NOSEAMX", nullptr);
  for (int k = 0; k < 3; ++k) { try { R[k] = tbBoolean(A, B, ops[k]); v[k] = vol(R[k]); ++t.solved; } catch (const BoolError& e) { if (e.stage == "internal") { CHECK(false); std::printf("    %s, operation %d: %s\n", name, k, e.what()); } ++t.refusedN; why = seamWhy(e.what()); ++t.why[why]; } }
  for (int k = 0; k < 3; ++k) if (was[k] >= 0) { CHECK(v[k] == was[k]); if (v[k] != was[k]) std::printf("    %s, operation %d: %.17g, and %.17g as it was\n", name, k, v[k], was[k]); }  // (what was solved is solved the same)
  if (v[0] >= 0 && v[1] >= 0 && v[2] >= 0) { const double i1 = std::fabs(v[0] + v[1] - va - vb) / sc, i2 = std::fabs(v[2] + v[1] - va) / sc; t.worstId = std::max(t.worstId, std::max(i1, i2)); ++t.identities; CHECK(i1 < 1e-9 && i2 < 1e-9); if (!(i1 < 1e-9 && i2 < 1e-9)) std::printf("    %s: the identities are off by %.3g %.3g\n", name, i1, i2); }
  if (expectN >= 0) { const double e[3] = {va + vb - expectN, expectN, va - expectN}; for (int k = 0; k < 3; ++k) if (v[k] >= 0) { const double d = std::fabs(v[k] - e[k]) / sc; t.worst = std::max(t.worst, d); CHECK(d < 1e-9); if (!(d < 1e-9)) std::printf("    %s, operation %d: %.15g, the formula %.15g\n", name, k, v[k], e[k]); } }
  if (mA && mB) for (int k = 0; k < 3; ++k) if (v[k] >= 0) { double ref; try { ref = volume(boolean(*mA, *mB, ops[k])); } catch (const std::exception&) { ++t.refereeRefused; continue; }
    const double d = std::fabs(v[k] - ref) / sc; t.worstRef = std::max(t.worstRef, d); ++t.byReferee; CHECK(d < 1e-9); if (!(d < 1e-9)) std::printf("    %s, operation %d: %.15g, boolean() %.15g\n", name, k, v[k], ref); }
  if (nA && nB && (v[0] >= 0 || v[1] >= 0 || v[2] >= 0)) { const std::vector<std::function<bool(unsigned)>> fs{[](unsigned b) { return b != 0; }, [](unsigned b) { return b == 3; }, [](unsigned b) { return b == 1; }};
    std::vector<NurbsCsg> N; bool ok = true; try { N = booleanMany({*nA, *nB}, fs); } catch (const std::exception&) { ok = false; ++t.refereeRefused; }
    if (ok) for (int k = 0; k < 3; ++k) if (v[k] >= 0) { const double d = std::fabs(v[k] - N[(size_t)k].volume) / sc; t.worstRef = std::max(t.worstRef, d); ++t.byReferee; CHECK(d < 1e-6); if (!(d < 1e-6)) std::printf("    %s, operation %d: %.15g, booleanMany %.15g\n", name, k, v[k], N[(size_t)k].volume); } }
  if (expectN < 0 && t.byReferee - by0 < (v[0] >= 0) + (v[1] >= 0) + (v[2] >= 0)) byPoints(A, B, v[0] >= 0 ? &R[0] : nullptr, v[1] >= 0 ? &R[1] : nullptr, v[2] >= 0 ? &R[2] : nullptr, name);  // (no formula, and a referee that did not answer for every operation)
  if (handOn) for (int k = 0; k < 3; ++k) if (v[k] > 0) {
    // the display mesh: closed, the same volume to its accuracy - or refused
    try { const TbMesh M = tbMesh(R[k], 8); const TbMeshCheck c = tbMeshCheck(M); if (c.closed && std::fabs(c.volume - v[k]) < 0.05 * sc) ++t.mesh; else { ++t.meshNo; std::printf("    %s, operation %d: the mesh: closed %d (open sides %d), volume %.9g against %.9g\n", name, k, (int)c.closed, (int)c.open, c.volume, v[k]); } }
    catch (const BoolError& e) { if (e.stage == "internal") { CHECK(false); std::printf("    %s, mesh: %s\n", name, e.what()); } ++t.meshNo; ++t.why["mesh: " + seamWhy(e.what())]; }
    // the STEP file read back: the same volume - or refused
    try { TbStepReport rep; const std::string text = tbWriteStep(R[k], "seam", &rep); double vr = 0; int n = 0; std::string wr;
      for (const TbRead& r : tbSolidsOfStepAny(text)) { ++n; if (r.ok) vr += tbVolume(r.solid).mean(); else wr = r.tb.why + " | " + r.tb.whyTangent; }
      if (!wr.empty()) { ++t.stepNo; ++t.why["step, read back: " + wr.substr(0, 110)]; } else { CHECK(std::fabs(vr - v[k]) < 1e-9 * sc); if (std::fabs(vr - v[k]) < 1e-9 * sc) ++t.step; else std::printf("    %s, operation %d: the file read back: %.15g against %.15g (%d solids)\n", name, k, vr, v[k], n); } }
    catch (const BoolError& e) { if (e.stage == "internal") { CHECK(false); std::printf("    %s, step: %s\n", name, e.what()); } ++t.stepNo; ++t.why["step: " + seamWhy(e.what())]; }
    // a cut by a plane in general position: the two parts add up - or refused
    try { const std::array<TbSolid, 2> two = tbCut(R[k], v3(q(3), q(1), q(7)), q(2, 11)); const double s = vol(two[0]) + vol(two[1]); CHECK(std::fabs(s - v[k]) < 1e-9 * sc); if (std::fabs(s - v[k]) < 1e-9 * sc) ++t.cut; else std::printf("    %s, operation %d: the two parts of a cut %.15g against %.15g\n", name, k, s, v[k]); }
    catch (const BoolError& e) { if (e.stage == "internal") { CHECK(false); std::printf("    %s, cut: %s\n", name, e.what()); } ++t.cutNo; ++t.why["cut: " + seamWhy(e.what())]; }
    // the result as an operand: with a box in general position, the identities
    try { const TbSolid C = box(q(-1, 7), q(-2, 9), q(-3, 11), q(40), q(41), q(42)); const double vc = vol(C); const TbSolid cu = tbBoolean(R[k], C, Op::Union), cn = tbBoolean(R[k], C, Op::Intersection), cd = tbBoolean(R[k], C, Op::Difference); const double u = vol(cu), n = vol(cn), d = vol(cd); byPoints(R[k], C, &cu, &cn, &cd, name, 4, 8);
      const bool ok = std::fabs(u + n - v[k] - vc) < 1e-9 * vc && std::fabs(d + n - v[k]) < 1e-9 * vc; CHECK(ok); if (ok) ++t.again; else std::printf("    %s, operation %d, with a box: %.15g %.15g %.15g against %.15g and %.15g\n", name, k, u, n, d, v[k], vc); }
    catch (const BoolError& e) { if (e.stage == "internal") { CHECK(false); std::printf("    %s, again: %s\n", name, e.what()); } ++t.againNo; ++t.why["again: " + seamWhy(e.what())]; }
  }
  if (!quiet) std::printf("  %-52s u %.12g  n %.12g  d %.12g%s%s\n", name, v[0], v[1], v[2], why.empty() ? "" : "  refused: ", why.c_str());
}
static void seamReport(const char* name, const SeamTally& t, double sec) {
  std::printf("  %-30s %d operations solved, %d refused; as it was (GEONEL_TB_NOSEAMX): %d refused for the seams, %d for another reason, %d solved; a formula %.1e, a referee x%d %.1e (%d not answered), the identities x%d %.1e  (%.1f s)\n", name, t.solved, t.refusedN, t.was, t.wasOther, t.wasSolved, t.worst, t.byReferee, t.worstRef, t.refereeRefused, t.identities, t.worstId, sec);
  if (t.mesh + t.meshNo + t.step + t.stepNo + t.cut + t.cutNo + t.again + t.againNo) std::printf("      handed on: the mesh %d (not %d), the file read back %d (not %d), a cut %d (not %d), three operations with a box %d (not %d)\n", t.mesh, t.meshNo, t.step, t.stepNo, t.cut, t.cutNo, t.again, t.againNo);
  for (const auto& kv : t.why) std::printf("      x%d: %s\n", kv.second, kv.first.c_str());
  std::fflush(stdout);
}
static TbSolid tbTorus(const Q& R, const Q& r) {
  TbSpec sp; sp.surfaces.push_back(revolve(circleAt(v3(R, q(0), q(0)), EX, EZ, r), O, EZ).patches());
  const tb_detail::PatchD D(sp.surfaces[0][0]); double X[3]; D.eval(0.4, 0.6, X); const double rho = std::hypot(X[0], X[1]), Rd = R.toDouble();
  sp.faces = {{0, signFrom(sp.surfaces[0], {Rd * X[0] / rho, Rd * X[1] / rho, 0})}}; return tbBuild(sp);
}
static void testSeamCross() {
  std::printf("[an edge through a point where a seam of one surface crosses a seam of the other]\n");
  const V3 E[3] = {EX, EY, EZ}; double t0 = now(); char what[200];
  { // known solutions
    SeamTally t;
    { // a cylinder of radius r through the centre of a ball of radius R: 4 pi / 3 (R^3 - (R^2 - r^2)^(3/2)); its four seams in the planes of the seams of the ball
      const TbSolid A = tbBall(O, q(5)); const MixedSolid mA = toMixed(BallSolid{Sphere{O, q(25)}});
      for (int ax = 0; ax < 2; ++ax) { const TbSolid B = tbCylinder(O, ax, q(3), q(-6), q(6)); const MixedSolid mB = toMixed(CylinderSolid{Cylinder{O, E[ax], q(9)}, q(-6), q(6)});
        std::snprintf(what, sizeof what, "ball 5, cylinder 3 through its centre (axis %d)", ax); seamCase(what, t, A, B, 4 * PI / 3 * 61, &mA, &mB, nullptr, nullptr, true); }
      const TbSolid A2 = tbBall(O, q(2)), B2 = tbCylinder(O, 0, q(1), q(-3), q(3)); const MixedSolid mA2 = toMixed(BallSolid{Sphere{O, q(4)}}), mB2 = toMixed(CylinderSolid{Cylinder{O, EX, q(1)}, q(-3), q(3)});
      seamCase("ball 2, cylinder 1 (the circles at x = +-sqrt 3)", t, A2, B2, 4 * PI / 3 * (8 - 3 * std::sqrt(3.0)), &mA2, &mB2);
    }
    { // two balls with their centres on the x axis, 6 apart: the lens pi (R + r - d)^2 (d^2 + 2 d (R + r) - 3 (R - r)^2) / (12 d)
      const V3 c = v3(q(6), q(0), q(0)); const TbSolid A = tbBall(O, q(5)), B = tbBall(c, q(4)); const MixedSolid mA = toMixed(BallSolid{Sphere{O, q(25)}}), mB = toMixed(BallSolid{Sphere{c, q(16)}});
      seamCase("balls 5 and 4, centres 6 apart along x", t, A, B, PI * 9 * 141 / 72, &mA, &mB, nullptr, nullptr, true);
      const V3 c2 = v3(q(0), q(6), q(0)); const TbSolid B2 = tbBall(c2, q(4)); const MixedSolid mB2 = toMixed(BallSolid{Sphere{c2, q(16)}});
      seamCase("balls 5 and 4, centres 6 apart along y", t, A, B2, PI * 9 * 141 / 72, &mA, &mB2);
    }
    { // the torus (2, 1/2) round z and a ball with its centre on the circle of the centres of the torus, in the plane y = 0: |n| by booleanMany; points by the signed distances
      const TbSolid A = tbTorus(q(2), q(1, 2)); const V3 c = v3(q(2), q(0), q(0)); const TbSolid B = tbBall(c, q(3, 4));
      const NurbsSolid nA = solidOfRevolution(circleAt(v3(q(2), q(0), q(0)), EX, EZ, q(1, 2)), O, EZ), nB = nBall(c, q(3, 4));
      seamCase("torus (2, 1/2), ball 3/4 at (2, 0, 0)", t, A, B, -1, nullptr, nullptr, &nA, &nB, true);
      auto sdT = [](double x, double y, double z) { return std::hypot(std::hypot(x, y) - 2, z) - 0.5; }; auto sdB = [](double x, double y, double z) { return std::sqrt((x - 2) * (x - 2) + y * y + z * z) - 0.75; };
      const double lo[3] = {1.1, -0.9, -0.85}, hi[3] = {2.9, 0.9, 0.85};
      try { const Three r = three(A, B);
        grid("  torus n ball: points", r.n, lo, hi, 4, [&](double x, double y, double z) { return std::max(sdT(x, y, z), sdB(x, y, z)); }, 1);  // (every point also in the short run: one in SLOW_EVERY leaves none inside)
        grid("  torus u ball: points", r.u, lo, hi, 3, [&](double x, double y, double z) { return std::min(sdT(x, y, z), sdB(x, y, z)); }, 1);  // (every point also in the short run: one in SLOW_EVERY leaves none inside)
        grid("  torus - ball: points", r.d, lo, hi, 3, [&](double x, double y, double z) { return std::max(sdT(x, y, z), -sdB(x, y, z)); }, 1);  // (every point also in the short run: one in SLOW_EVERY leaves none inside)
      } catch (const BoolError& e) { CHECK(false); std::printf("    torus and ball: %s\n", e.what()); }
    }
    seamReport("known solutions", t, now() - t0); CHECK(t.solved == 3 * 6 && t.refusedN == 0); CHECK(t.was == 3 * 6); CHECK(t.mesh == 12 && t.meshNo == 0 && t.step == 12 && t.stepNo == 0);  // (the results handed on: every one meshed - closed, the right volume - and written and read back; tb_mesh.hpp takes the end of an arc at a crossing of two sides) t0 = now();  // (every one of them was refused for the seams)
  }
  { // degenerate placements: right or refused, never another answer
    SeamTally t; const TbSolid A = tbBall(O, q(5)); const MixedSolid mA = toMixed(BallSolid{Sphere{O, q(25)}});
    auto cyl = [&](const char* name, const V3& c, int ax, const Q& r, const Q& h0, const Q& h1) { const TbSolid B = tbCylinder(c, ax, r, h0, h1); const MixedSolid mB = toMixed(CylinderSolid{Cylinder{c, E[ax], r * r}, h0, h1}); seamCase(name, t, A, B, -1, &mA, &mB); };
    const Q e9 = q(1, 1000000000);
    cyl("the cylinder 1e-9 off in y (the seams 1e-9 apart)", v3(q(0), e9, q(0)), 0, q(3), q(-6), q(6));
    cyl("the cylinder 1e-9 off in z", v3(q(0), q(0), e9), 0, q(3), q(-6), q(6));
    cyl("the cylinder 1e-9 off in y and z", v3(q(0), e9, e9 * q(-1)), 0, q(3), q(-6), q(6));
    cyl("the cylinder 1/7 off in z (two of its seams in y = 0)", v3(q(0), q(0), q(1, 7)), 0, q(3), q(-6), q(6));
    cyl("the cylinder along z, 1/3 off in x (seams in y = 0)", v3(q(1, 3), q(0), q(0)), 2, q(3), q(-6), q(6));
    cyl("a curve through a corner of a patch of the ball", v3(q(2), q(4), q(0)), 2, q(5), q(-6), q(6));  // (the cylinder passes through (5, 0, 0), where the seams y = 0 and z = 0 of the ball meet)
    cyl("a cylinder through a pole of the ball", v3(q(3), q(0), q(0)), 2, q(3), q(-6), q(6));
    cyl("a seam of the cylinder touches the ball", v3(q(2), q(0), q(0)), 2, q(3), q(-6), q(6));  // (the seam x = 5, y = 0 of the cylinder touches the ball in (5, 0, 0))
    cyl("the cylinder ends in the plane of the equator", O, 2, q(3), q(0), q(6));  // (its rim on the seam z = 0 of the ball)
    { const V3 c = v3(q(5), q(4), q(0)); const TbSolid B = tbBall(c, q(4)); const MixedSolid mB = toMixed(BallSolid{Sphere{c, q(16)}}); seamCase("two balls, the circle through a corner of both", t, A, B, -1, &mA, &mB); }
    { const V3 c = v3(q(6), e9, q(0)); const TbSolid B = tbBall(c, q(4)); const MixedSolid mB = toMixed(BallSolid{Sphere{c, q(16)}}); seamCase("two balls 6 apart, the second 1e-9 off in y", t, A, B, -1, &mA, &mB); }
    seamReport("degenerate placements", t, now() - t0); CHECK(t.solved >= 9); t0 = now();
  }
  { // random placements: a ball and a cylinder or a second ball with centres in a plane of seams of the first; the torus and a ball
    SeamTally tc, tb, tt; std::mt19937 rng(20261212); auto ri = [&](int lo, int hi) { return (int)(rng() % (unsigned)(hi - lo + 1)) + lo; }; auto rq = [&](int lo, int hi, int den) { return q(ri(lo, hi), den); };
    for (int it = 0; it < RANDOM_N; ++it) {
      const V3 c = v3(rq(-30, 30, 97), rq(-30, 30, 89), rq(-30, 30, 83)); const Q r = rq(50, 110, 79); const TbSolid A = tbBall(c, r); const MixedSolid mA = toMixed(BallSolid{Sphere{c, r * r}});
      // a cylinder along x or y: its axis in the plane z = c.z of the equator, or in the plane of a meridian, or through the centre
      { const int ax = ri(0, 1), mode = it % 3; V3 c2 = c + v3(rq(-40, 40, 83), rq(-40, 40, 79), rq(-40, 40, 73)); const int o = ax == 0 ? 1 : 0;
        if (mode == 0) c2[2] = c[2]; else if (mode == 1) c2[o] = c[o]; else { c2[2] = c[2]; c2[o] = c[o]; }
        const Q r2 = rq(20, 60, 71), h0 = rq(-180, -130, 67), h1 = rq(130, 180, 61); const TbSolid B = tbCylinder(c2, ax, r2, h0, h1); const MixedSolid mB = toMixed(CylinderSolid{Cylinder{c2, E[ax], r2 * r2}, h0, h1});
        std::snprintf(what, sizeof what, "ball and cylinder %d (axis %d, mode %d)", it, ax, mode); seamCase(what, tc, A, B, -1, &mA, &mB, nullptr, nullptr, false, true); }
      // a second ball with its centre in one or two of the planes of seams of the first
      { V3 c3 = c + v3(rq(-60, 60, 73), rq(-60, 60, 71), rq(-60, 60, 67)); const int k = it % 3; c3[k] = c[k]; if (it % 2) c3[(k + 1) % 3] = c[(k + 1) % 3]; const Q r3 = rq(40, 100, 61);
        const TbSolid B = tbBall(c3, r3); const MixedSolid mB = toMixed(BallSolid{Sphere{c3, r3 * r3}});
        std::snprintf(what, sizeof what, "two balls %d", it); seamCase(what, tb, A, B, -1, &mA, &mB, nullptr, nullptr, false, true); }
    }
    seamReport("ball, cylinder", tc, now() - t0); t0 = now(); seamReport("ball, ball", tb, 0);
    CHECK(tc.was + tb.was >= 3 * RANDOM_N);  // (the placements are of the kind that was refused)
    CHECK(tc.solved + tb.solved >= 3 * RANDOM_N); CHECK(tc.byReferee + tb.byReferee >= 3 * RANDOM_N);
    const TbSolid T = tbTorus(q(2), q(1, 2)); const NurbsSolid nT = solidOfRevolution(circleAt(v3(q(2), q(0), q(0)), EX, EZ, q(1, 2)), O, EZ);
    for (int it = 0; it < (RANDOM_N + 1) / 2; ++it) {
      V3 c = v3(q(2) + rq(-30, 30, 97), rq(-40, 40, 89), rq(-30, 30, 83)); if (it % 2 == 0) c[1] = q(0); else c[2] = q(0); if (it % 4 == 3) c[1] = q(0);
      const Q r = rq(40, 80, 79); const TbSolid B = tbBall(c, r); const NurbsSolid nB = nBall(c, r);
      std::snprintf(what, sizeof what, "torus and ball %d", it); seamCase(what, tt, T, B, -1, nullptr, nullptr, &nT, &nB, false, true); }
    seamReport("torus, ball", tt, now() - t0); CHECK(tt.was > 0); CHECK(tt.solved >= RANDOM_N / 2); t0 = now();
  }
}

// ---- (1) a pole of a patch of one solid - the apex of a cone, the pole of a sphere - on a plane of the other
// (tbBoolean, tbCutPoles): the two solids built again on their surfaces without the poles, where no face is at a pole.
// (2) a straight edge of one solid inside the other, cut by curved surfaces of the other where it has no face, with
// its ends in points of four planes: inside or outside by a rational point of the line between two of its vertices
// (tb_flush.hpp). Both only where the way as it was refuses (GEONEL_TB_NOPOLECUT, GEONEL_TB_NOLINEPT give that refusal).
// Judged by closed formulas, by boolean() of mixed.hpp, by the identities, and by points (a formula for inside).
// A frustum of the cone with its apex at c round the coordinate axis ax, of radius m t at the height t above the apex,
// between the heights t0 and t1. The surface of the cone is the whole cone from its apex (a pole of its patches) to
// beyond t1 (to 10 / 7 of it: a height at a dyadic part of the patch lies on the borders of the boxes of every search). 0 < t0: no face at the apex. t0 = 0: the tip - the face of the cone holds the apex.
static TbSolid tbFrustum(const V3& c, int ax, const Q& m, const Q& t0, const Q& t1, int salt = 0) {
  const V3 E[3] = {EX, EY, EZ}; const V3 a = E[ax], e1 = E[(ax + 1) % 3], e2 = E[(ax + 2) % 3]; TbSpec sp; const Q T = t1 * q(10, 7); const double rd = (m * t1).toDouble() + t1.toDouble();
  sp.surfaces.push_back(revolve(NurbsCurve::make(1, {q(0), q(0), q(1), q(1)}, {c, c + a * T + e1 * (m * T)}, {q(1), q(1)}), c, a).patches());
  const int sg = signFrom(sp.surfaces[0], d3(c + a * ((t0 + t1) * q(1, 2)))); sp.faces.push_back({0, sg}); sp.tol = 1e-7 * rd;
  if (t0.sign() > 0) { sp.surfaces.push_back({tbPlane(a, dot(a, c) + t0, c + a * t0, 3 * rd, 1 + salt)}); sp.faces.push_back({(int)sp.surfaces.size() - 1, -1});
    sp.edges.push_back(closedEdge(0, (int)sp.surfaces.size() - 1, 1, -sg, circlePts(d3(c + a * t0), d3(e1), d3(e2), (m * t0).toDouble()))); }
  sp.surfaces.push_back({tbPlane(a, dot(a, c) + t1, c + a * t1, 3 * rd, 2 + salt)}); sp.faces.push_back({(int)sp.surfaces.size() - 1, 1});
  sp.edges.push_back(closedEdge(0, (int)sp.surfaces.size() - 1, -1, -sg, circlePts(d3(c + a * t1), d3(e1), d3(e2), (m * t1).toDouble())));
  return tbBuild(sp);
}
static MixedSolid mFrustum(const V3& c, int ax, const Q& m, const Q& t0, const Q& t1) { const V3 E[3] = {EX, EY, EZ}; return toMixed(ConeSolid{Cone{c, E[ax], m * m}, t0, t1}); }
// the part of the ball of radius r round c between the planes z = c.z + h0 and z = c.z + h1 (-r < h0 < h1 < r): the face of the sphere holds neither pole
static TbSolid tbZone(const V3& c, const Q& r, const Q& h0, const Q& h1) {
  TbSpec sp; const double rd = r.toDouble(); sp.surfaces.push_back(revolve(halfCircle(c, r), c, EZ).patches());
  sp.surfaces.push_back({tbPlane(EZ, c[2] + h0, c + EZ * h0, 3 * rd, 1)}); sp.surfaces.push_back({tbPlane(EZ, c[2] + h1, c + EZ * h1, 3 * rd, 2)});
  const int sg = signFrom(sp.surfaces[0], d3(c)); sp.faces = {{0, sg}, {1, -1}, {2, 1}}; sp.tol = 1e-7 * rd;
  sp.edges.push_back(closedEdge(0, 1, 1, -sg, circlePts(d3(c + EZ * h0), d3(EX), d3(EY), std::sqrt((r * r - h0 * h0).toDouble()))));
  sp.edges.push_back(closedEdge(0, 2, -1, -sg, circlePts(d3(c + EZ * h1), d3(EX), d3(EY), std::sqrt((r * r - h1 * h1).toDouble()))));
  return tbBuild(sp);
}
struct StagedTally { int solved = 0, refusedN = 0, was = 0, wasOther = 0, wasSolved = 0, byReferee = 0, refereeRefused = 0, identities = 0, mesh = 0, meshNo = 0, step = 0, stepNo = 0, cut = 0, cutNo = 0, again = 0, againNo = 0; double worst = 0, worstRef = 0, worstId = 0; std::map<std::string, int> why; };
// A op B three ways, as it was (the switch `env` set: refused with `needle` in the reason, where the placement is of the kind) and as it is.
// expectN < 0: no formula. mA / mB: the same two solids for boolean(). `handOn`: the results as operands and as files. vOut: the three volumes (-1: refused).
static void stagedCase(const char* env, const char* needle, const char* name, StagedTally& t, const TbSolid& A, const TbSolid& B, double expectN, const MixedSolid* mA = nullptr, const MixedSolid* mB = nullptr, bool handOn = false, bool quiet = false, double* vOut = nullptr, TbSolid* rOut = nullptr) {
  const Op ops[3] = {Op::Union, Op::Intersection, Op::Difference}; const double va = vol(A), vb = vol(B), sc = std::max(va, vb);
  double v[3] = {-1, -1, -1}, was[3] = {-1, -1, -1}; TbSolid R[3]; std::string why; const int by0 = t.byReferee;
  envSet(env, "1"); const bool proofWas = tbApartProof(); tbApartProof() = false;  // (as it was: without the proof of two solids apart too, 2026-12-21 - it answers some of these refusals, by other faces)
  for (int k = 0; k < 3; ++k) { try { was[k] = vol(tbBoolean(A, B, ops[k])); ++t.wasSolved; } catch (const BoolError& e) { if (e.stage == "internal") { CHECK(false); std::printf("    %s (as it was), operation %d: %s\n", name, k, e.what()); } if (std::string(e.what()).find(needle) != std::string::npos) ++t.was; else ++t.wasOther; } }
  envSet(env, nullptr); tbApartProof() = proofWas;
  for (int k = 0; k < 3; ++k) { try { R[k] = tbBoolean(A, B, ops[k]); v[k] = vol(R[k]); ++t.solved; } catch (const BoolError& e) { if (e.stage == "internal") { CHECK(false); std::printf("    %s, operation %d: %s\n", name, k, e.what()); } ++t.refusedN; why = seamWhy(e.what()); ++t.why[why]; } }
  for (int k = 0; k < 3; ++k) if (was[k] >= 0) { CHECK(v[k] == was[k]); if (v[k] != was[k]) std::printf("    %s, operation %d: %.17g, and %.17g as it was\n", name, k, v[k], was[k]); }  // (what was solved is solved the same)
  if (v[0] >= 0 && v[1] >= 0 && v[2] >= 0) { const double i1 = std::fabs(v[0] + v[1] - va - vb) / sc, i2 = std::fabs(v[2] + v[1] - va) / sc; t.worstId = std::max(t.worstId, std::max(i1, i2)); ++t.identities; CHECK(i1 < 1e-9 && i2 < 1e-9); if (!(i1 < 1e-9 && i2 < 1e-9)) std::printf("    %s: the identities are off by %.3g %.3g\n", name, i1, i2); }
  if (expectN >= 0) { const double e[3] = {va + vb - expectN, expectN, va - expectN}; for (int k = 0; k < 3; ++k) if (v[k] >= 0) { const double d = std::fabs(v[k] - e[k]) / sc; t.worst = std::max(t.worst, d); CHECK(d < 1e-9); if (!(d < 1e-9)) std::printf("    %s, operation %d: %.15g, the formula %.15g\n", name, k, v[k], e[k]); } }
  if (mA && mB) for (int k = 0; k < 3; ++k) if (v[k] >= 0) { double ref; try { ref = volume(boolean(*mA, *mB, ops[k])); } catch (const std::exception&) { ++t.refereeRefused; continue; }
    const double d = std::fabs(v[k] - ref) / sc; t.worstRef = std::max(t.worstRef, d); ++t.byReferee; CHECK(d < 1e-9); if (!(d < 1e-9)) std::printf("    %s, operation %d: %.15g, boolean() %.15g\n", name, k, v[k], ref); }
  if (expectN < 0 && t.byReferee - by0 < (v[0] >= 0) + (v[1] >= 0) + (v[2] >= 0)) byPoints(A, B, v[0] >= 0 ? &R[0] : nullptr, v[1] >= 0 ? &R[1] : nullptr, v[2] >= 0 ? &R[2] : nullptr, name);  // (no formula, and a referee that did not answer for every operation)
  if (handOn) for (int k = 0; k < 3; ++k) if (v[k] > 0) {
    // the display mesh: closed, the same volume to its accuracy - or refused
    try { const TbMesh M = tbMesh(R[k], 8); const TbMeshCheck c = tbMeshCheck(M); if (c.closed && std::fabs(c.volume - v[k]) < 0.05 * sc) ++t.mesh; else { ++t.meshNo; std::printf("    %s, operation %d: the mesh: closed %d (open sides %d), volume %.9g against %.9g\n", name, k, (int)c.closed, (int)c.open, c.volume, v[k]); } }
    catch (const BoolError& e) { if (e.stage == "internal") { CHECK(false); std::printf("    %s, mesh: %s\n", name, e.what()); } ++t.meshNo; ++t.why["mesh: " + seamWhy(e.what())]; }
    // the STEP file read back: the same volume - or refused
    try { TbStepReport rep; const std::string text = tbWriteStep(R[k], "staged", &rep); double vr = 0; int n = 0; std::string wr;
      for (const TbRead& r : tbSolidsOfStepAny(text)) { ++n; if (r.ok) vr += tbVolume(r.solid).mean(); else wr = r.tb.why + " | " + r.tb.whyTangent; }
      if (!wr.empty()) { ++t.stepNo; ++t.why["step, read back: " + wr.substr(0, 110)]; } else { CHECK(std::fabs(vr - v[k]) < 1e-9 * sc); if (std::fabs(vr - v[k]) < 1e-9 * sc) ++t.step; else std::printf("    %s, operation %d: the file read back: %.15g against %.15g (%d solids)\n", name, k, vr, v[k], n); } }
    catch (const BoolError& e) { if (e.stage == "internal") { CHECK(false); std::printf("    %s, step: %s\n", name, e.what()); } ++t.stepNo; ++t.why["step: " + seamWhy(e.what())]; }
    // a cut by a plane in general position: the two parts add up - or refused
    try { const std::array<TbSolid, 2> two = tbCut(R[k], v3(q(3), q(1), q(7)), q(2, 11)); const double s2 = vol(two[0]) + vol(two[1]); CHECK(std::fabs(s2 - v[k]) < 1e-9 * sc); if (std::fabs(s2 - v[k]) < 1e-9 * sc) ++t.cut; else std::printf("    %s, operation %d: the two parts of a cut %.15g against %.15g\n", name, k, s2, v[k]); }
    catch (const BoolError& e) { if (e.stage == "internal") { CHECK(false); std::printf("    %s, cut: %s\n", name, e.what()); } ++t.cutNo; ++t.why["cut: " + seamWhy(e.what())]; }
    // the result as an operand: with a box in general position, the identities
    try { const TbSolid C = box(q(-1, 7), q(-2, 9), q(-3, 11), q(40), q(41), q(42)); const double vc = vol(C); const TbSolid cu = tbBoolean(R[k], C, Op::Union), cn = tbBoolean(R[k], C, Op::Intersection), cd = tbBoolean(R[k], C, Op::Difference); const double u = vol(cu), n = vol(cn), d = vol(cd); byPoints(R[k], C, &cu, &cn, &cd, name, 4, 8);
      const bool ok = std::fabs(u + n - v[k] - vc) < 1e-9 * vc && std::fabs(d + n - v[k]) < 1e-9 * vc; CHECK(ok); if (ok) ++t.again; else std::printf("    %s, operation %d, with a box: %.15g %.15g %.15g against %.15g and %.15g\n", name, k, u, n, d, v[k], vc); }
    catch (const BoolError& e) { if (e.stage == "internal") { CHECK(false); std::printf("    %s, again: %s\n", name, e.what()); } ++t.againNo; ++t.why["again: " + seamWhy(e.what())]; }
  }
  if (vOut) for (int k = 0; k < 3; ++k) vOut[k] = v[k];
  if (rOut) for (int k = 0; k < 3; ++k) rOut[k] = R[k];
  if (!quiet) std::printf("  %-64s u %.12g  n %.12g  d %.12g%s%s\n", name, v[0], v[1], v[2], why.empty() ? "" : "  refused: ", why.c_str());
}
static void stagedReport(const char* env, const char* name, const StagedTally& t, double sec) {
  std::printf("  %-30s %d operations solved, %d refused; as it was (%s): %d refused for this, %d for another reason, %d solved; a formula %.1e, a referee x%d %.1e (%d not answered), the identities x%d %.1e  (%.1f s)\n", name, t.solved, t.refusedN, env, t.was, t.wasOther, t.wasSolved, t.worst, t.byReferee, t.worstRef, t.refereeRefused, t.identities, t.worstId, sec);
  if (t.mesh + t.meshNo + t.step + t.stepNo + t.cut + t.cutNo + t.again + t.againNo) std::printf("      handed on: the mesh %d (not %d), the file read back %d (not %d), a cut %d (not %d), three operations with a box %d (not %d)\n", t.mesh, t.meshNo, t.step, t.stepNo, t.cut, t.cutNo, t.again, t.againNo);
  for (const auto& kv : t.why) std::printf("      x%d: %s\n", kv.second, kv.first.c_str());
  std::fflush(stdout);
}
static void testPoles() {
  std::printf("[a pole of a patch of one solid on a plane of the other]\n");
  const char* ENV = "GEONEL_TB_NOPOLECUT"; const char* NEEDLE = "a pole of a patch (a side that is a single point";
  double t0 = now(); char what[200];
  // the frustum F: apex at the origin, round z, radius z / 2, between z = 1 and z = 3; volume pi / 4 * 26 / 3
  const TbSolid F = tbFrustum(O, 2, q(1, 2), q(1), q(3)); const MixedSolid mF = mFrustum(O, 2, q(1, 2), q(1), q(3)); const double VF = PI * 26 / 12;
  auto sdF = [](double x, double y, double z) { return std::max(std::hypot(x, y) - z / 2, std::max(1 - z, z - 3)); };
  CHECK(near(vol(F), VF, 1e-12));
  { // known solutions
    StagedTally t; double v[3]; TbSolid R[3];
    { const V3 o = v3(q(-4), q(-3), q(-1)), U = v3(q(8), q(6), q(0)), V = v3(q(6), q(-8), q(0)), W = v3(q(0), q(0), q(5));  // the plane 3 x = 4 y holds the axis: half of the frustum (the seams of the cone are in the planes x = 0 and y = 0)
      const TbSolid B = tbBlock(o, U, V, W); const MixedSolid mB = mBlock(o, U, V, W);
      stagedCase(ENV, NEEDLE, "frustum, block with the face 3 x = 4 y (through the axis)", t, F, B, VF / 2, &mF, &mB, true, false, v, R);
      if (v[0] >= 0 && v[1] >= 0 && v[2] >= 0) { const double lo[3] = {-1.7, -1.7, 0.6}, hi[3] = {1.7, 1.7, 3.4};
        auto sdB = [](double x, double y, double z) { (void)z; return -(3 * x - 4 * y) / 5; };  // (the block: 0 <= (3 x - 4 y) / 5 <= 10 across, and every point of the grid within its other four faces)
        grid("  frustum n box: points", R[1], lo, hi, 5, [&](double x, double y, double z) { return std::max(sdF(x, y, z), sdB(x, y, z)); }, 1);  // (every point also in the short run)
        grid("  frustum - box: points", R[2], lo, hi, 5, [&](double x, double y, double z) { return std::max(sdF(x, y, z), -sdB(x, y, z)); }, 1);
        grid("  frustum u box: points", R[0], lo, hi, 4, [&](double x, double y, double z) { return std::min(sdF(x, y, z), sdB(x, y, z)); }, 1); } }
    { const V3 o = v3(q(-4), q(-8), q(-1)), U = v3(q(8), q(16), q(0)), V = v3(q(6), q(-3), q(0)), W = v3(q(0), q(0), q(5));  // the plane 2 x = y holds the axis
      const TbSolid B = tbBlock(o, U, V, W); const MixedSolid mB = mBlock(o, U, V, W); stagedCase(ENV, NEEDLE, "frustum, block with the face 2 x = y (through the axis)", t, F, B, VF / 2, &mF, &mB); }
    { const V3 o = v3(q(-2), q(-3), q(-8)), U = v3(q(4), q(0), q(16)), V = v3(q(8), q(0), q(-2)), W = v3(q(0), q(6), q(0));  // the plane z = 4 x through the apex, not through the axis: two lines of the cone at irrational angles
      const TbSolid B = tbBlock(o, U, V, W); const MixedSolid mB = mBlock(o, U, V, W); stagedCase(ENV, NEEDLE, "frustum, block with the face z = 4 x (through the apex)", t, F, B, -1, &mF, &mB, true, false, v, R);
      if (v[1] >= 0) { const double lo[3] = {-1.7, -1.7, 0.6}, hi[3] = {1.7, 1.7, 3.4};
        // (the block: 0 <= 4 x - z <= 68 across, and wide along the plane: every point of the frustum is within its other four faces)
        grid("  frustum n block: points", R[1], lo, hi, 5, [&](double x, double y, double z) { return std::max(sdF(x, y, z), z - 4 * x); }, 1); } }
    { const V3 c = v3(q(1, 3), q(1, 5), q(-1, 7)); const TbSolid G = tbFrustum(c, 0, q(2, 3), q(1, 2), q(2)); const MixedSolid mG = mFrustum(c, 0, q(2, 3), q(1, 2), q(2));  // round x, apex at (1/3, 1/5, -1/7)
      const double VG = PI * 4 / 9 * (8 - 1.0 / 8) / 3;
      const V3 U = v3(q(8), q(0), q(0)), V = v3(q(0), q(2), q(-4)), W = v3(q(0), q(6), q(3)), o = c - U * q(1, 4) - W * q(1, 2);  // the plane y - 1/5 = 2 (z + 1/7) holds the axis
      const TbSolid B = tbBlock(o, U, V, W); const MixedSolid mB = mBlock(o, U, V, W);
      stagedCase(ENV, NEEDLE, "frustum round x, block with a face through the axis", t, G, B, VG / 2, &mG, &mB); }
    { // the part of a ball between two planes, and a block with a face through both poles: half of it, pi (r^2 (h1 - h0) - (h1^3 - h0^3) / 3) / 2
      const TbSolid Zn = tbZone(O, q(5), q(-3), q(3)); const MixedSolid mZ = boolean(toMixed(BallSolid{Sphere{O, q(25)}}), mBox(q(-6), q(-6), q(-3), q(6), q(6), q(3)), Op::Intersection);
      CHECK(near(vol(Zn), 132 * PI, 1e-12));
      // (the plane 7 y = x holds the axis and no seam of the ball)
      const V3 o = v3(q(-7), q(-1), q(-6)), U = v3(q(14), q(2), q(0)), V = v3(q(-1), q(7), q(0)), W = v3(q(0), q(0), q(12));
      const TbSolid B = tbBlock(o, U, V, W); const MixedSolid mB = mBlock(o, U, V, W); stagedCase(ENV, NEEDLE, "zone of a ball, block with the face 7 y = x (through the poles)", t, Zn, B, 66 * PI, &mZ, &mB, true); }
    stagedReport(ENV, "known solutions", t, now() - t0); CHECK(t.solved == 3 * 5 && t.refusedN == 0); CHECK(t.was == 3 * 5); CHECK(t.byReferee >= 9); t0 = now();
  }
  { // degenerate placements: right or refused, never another answer
    StagedTally t; double v0[3] = {-1, -1, -1}, v[3]; const Q e9 = q(1, 1000000000);
    const V3 o0 = v3(q(-4), q(-3), q(-1)), U0 = v3(q(8), q(6), q(0)), V0 = v3(q(6), q(-8), q(0)), W0 = v3(q(0), q(0), q(5));
    { const TbSolid B = tbBlock(o0, U0, V0, W0); StagedTally t1; stagedCase(ENV, NEEDLE, "frustum, the face 3 x = 4 y (once more)", t1, F, B, VF / 2, nullptr, nullptr, false, true, v0); }
    for (int sgn : {1, -1}) { const V3 o = o0 + v3(q(3, 5), q(-4, 5), q(0)) * (e9 * q(sgn)); const TbSolid B = tbBlock(o, U0, V0, W0); const MixedSolid mB = mBlock(o, U0, V0, W0);
      std::snprintf(what, sizeof what, "frustum, the face 3 x = 4 y moved by %s1e-9 (off the apex)", sgn > 0 ? "" : "-"); stagedCase(ENV, NEEDLE, what, t, F, B, -1, &mF, &mB, false, false, v);
      // (told apart from the face through the apex: the plane cuts the frustum in a trapezoid of area 4, so the intersection is smaller or larger by 4e-9)
      if (v[1] >= 0 && v0[1] >= 0) { const double d = (v0[1] - v[1]) * sgn; CHECK(std::fabs(d - 4e-9) < 4e-10); if (!(std::fabs(d - 4e-9) < 4e-10)) std::printf("    %s: the intersection differs by %.3g from that of the face through the apex (4e-9 expected)\n", what, d); } }
    { const TbSolid B = box(q(-5), q(0), q(-1), q(5), q(5), q(4)); const MixedSolid mB = mBox(q(-5), q(0), q(-1), q(5), q(5), q(4)); stagedCase(ENV, NEEDLE, "frustum, box with the face y = 0 (along two seams of the cone)", t, F, B, VF / 2, &mF, &mB); }
    { const TbSolid B = box(q(-2), q(-2), q(-3), q(2), q(2), q(0)); const MixedSolid mB = mBox(q(-2), q(-2), q(-3), q(2), q(2), q(0)); stagedCase(ENV, NEEDLE, "frustum, a box below with the face z = 0 (the apex alone)", t, F, B, 0, &mF, &mB); }
    { const TbSolid B = box(q(0), q(0), q(-1), q(5), q(5), q(4)); const MixedSolid mB = mBox(q(0), q(0), q(-1), q(5), q(5), q(4)); stagedCase(ENV, NEEDLE, "frustum, an edge of the box along the axis", t, F, B, VF / 4, &mF, &mB); }
    { const TbSolid B = box(q(0), q(0), q(0), q(5), q(5), q(4)); const MixedSolid mB = mBox(q(0), q(0), q(0), q(5), q(5), q(4)); stagedCase(ENV, NEEDLE, "frustum, a vertex of the box in the apex", t, F, B, VF / 4, &mF, &mB); }
    { const V3 o = v3(q(-2), q(-3), q(-4)), U = v3(q(4), q(0), q(8)), V = v3(q(8), q(0), q(-4)), W = v3(q(0), q(6), q(0));  // the plane z = 2 x touches the cone along a line
      const TbSolid B = tbBlock(o, U, V, W); const MixedSolid mB = mBlock(o, U, V, W); stagedCase(ENV, NEEDLE, "frustum, block with the face z = 2 x (touches along a line)", t, F, B, -1, &mF, &mB); }
    { // the tip of the cone: its face holds the apex, and nothing can be cut off - right or refused
      const TbSolid Tp = tbFrustum(O, 2, q(1, 2), q(0), q(3)); const MixedSolid mT = mFrustum(O, 2, q(1, 2), q(0), q(3)); CHECK(near(vol(Tp), PI * 27 / 12, 1e-12));
      const TbSolid B = box(q(-5), q(0), q(-1), q(5), q(5), q(4)); const MixedSolid mB = mBox(q(-5), q(0), q(-1), q(5), q(5), q(4)); stagedCase(ENV, NEEDLE, "the tip of a cone, the face y = 0 through its apex", t, Tp, B, PI * 27 / 24, &mT, &mB);
      const TbSolid B2 = box(q(-2), q(-2), q(-3), q(2), q(2), q(0)); const MixedSolid mB2 = mBox(q(-2), q(-2), q(-3), q(2), q(2), q(0)); stagedCase(ENV, NEEDLE, "the tip of a cone, a box below that touches the apex", t, Tp, B2, 0, &mT, &mB2);
      TbSolid cut; CHECK(!tbCutPoles(Tp, cut, SsiOptions())); }  // (a face over the pole: the solid is not built on the smaller surface)
    { // a whole ball has no edge: nothing is cut
      TbSolid cut; CHECK(!tbCutPoles(tbBall(O, q(5)), cut, SsiOptions())); }
    stagedReport(ENV, "degenerate placements", t, now() - t0); CHECK(t.solved >= 6); t0 = now();
  }
  { // what tbCutPoles gives: the same solid (volume, points) on smaller surfaces, with no pole left on a surface with a face
    TbSolid C; CHECK(tbCutPoles(F, C, SsiOptions()));
    if (!C.faces.empty()) { CHECK(near(vol(C), VF, 1e-12)); bool pole = false; for (const TbFace& f : C.faces) for (const BezierPatch& bp : C.surfaces[(size_t)f.surf]) for (int k = 0; k < 4; ++k) if (nsolid_detail::isPoint(nsolid_detail::side(bp, k))) pole = true; CHECK(!pole);
      const double lo[3] = {-1.7, -1.7, 0.6}, hi[3] = {1.7, 1.7, 3.4}; grid("the frustum without its pole", C, lo, hi, 5, sdF, 1); }
  }
  { // random placements: a frustum round an axis, and a block with one face through its apex
    StagedTally t; std::mt19937 rng(20261213); auto ri = [&](int lo, int hi) { return (int)(rng() % (unsigned)(hi - lo + 1)) + lo; }; auto rq = [&](int lo, int hi, int den) { return q(ri(lo, hi), den); };
    const V3 E[3] = {EX, EY, EZ}; int points = 0;
    for (int it = 0; it < 2 * RANDOM_N; ++it) {
      const int ax = ri(0, 2); const V3 c = v3(rq(-30, 30, 97), rq(-30, 30, 89), rq(-30, 30, 83)); const Q m = rq(20, 90, 61), ta = rq(30, 90, 59), tb = ta + rq(40, 120, 53);
      const TbSolid A = tbFrustum(c, ax, m, ta, tb, it); const MixedSolid mA = mFrustum(c, ax, m, ta, tb);
      V3 n = v3(q(ri(-3, 3)), q(ri(-3, 3)), q(ri(-3, 3))); if (it % 3 == 0) n[ax] = q(0); if (isZero(n)) n = E[(ax + 1) % 3];  // (every third: a plane through the axis)
      V3 U = cross(n, E[0]); if (isZero(U)) U = cross(n, E[1]); V3 W = cross(n, U);
      const double len = tb.toDouble() * (1 + m.toDouble()), lu = std::sqrt(dot(U, U).toDouble()), lw = std::sqrt(dot(W, W).toDouble()), ln = std::sqrt(dot(n, n).toDouble());
      U = U * Q::fromDouble(std::ldexp(std::round(std::ldexp((4 + ri(0, 3)) * len / lu, 6)), -6)); W = W * Q::fromDouble(std::ldexp(std::round(std::ldexp((4 + ri(0, 3)) * len / lw, 6)), -6));
      const V3 V = n * (q(ri(0, 1) ? 1 : -1) * Q::fromDouble(std::ldexp(std::round(std::ldexp((2 + ri(0, 2)) * len / ln, 6)), -6)));
      const V3 o = c - U * rq(30, 70, 101) - W * rq(30, 70, 103);  // (the apex inside the face of the block spanned by U and W)
      const TbSolid B = tbBlock(o, U, V, W); const MixedSolid mB = mBlock(o, U, V, W); double v[3]; TbSolid R[3];
      std::snprintf(what, sizeof what, "frustum and block %d (axis %d)", it, ax); stagedCase(ENV, NEEDLE, what, t, A, B, -1, &mA, &mB, it < 2, true, v, R);
      // points, by the formula: the union over the box of the frustum (the frustum is a good part of it)
      if (v[0] >= 0 && points < 3) { ++points; const double cd[3] = {c[0].toDouble(), c[1].toDouble(), c[2].toDouble()}, md = m.toDouble(), a0 = ta.toDouble(), a1 = tb.toDouble(); const P3 od = d3(o), Ud = d3(U), Vd = d3(V), Wd = d3(W);
        auto sdA = [&](double x, double y, double z) { const double p[3] = {x - cd[0], y - cd[1], z - cd[2]}; const double h = p[ax], rr = std::hypot(p[(ax + 1) % 3], p[(ax + 2) % 3]); return std::max(rr - md * h, std::max(a0 - h, h - a1)); };
        // (the block: o + a U + b V + c W with a, b, c in [0, 1]; U, V, W at right angles)
        auto sdBk = [&](double x, double y, double z) { const double p[3] = {x - od[0], y - od[1], z - od[2]}; double s = -1e300; for (const P3* e : {&Ud, &Vd, &Wd}) { const double ee = (*e)[0] * (*e)[0] + (*e)[1] * (*e)[1] + (*e)[2] * (*e)[2], a = (p[0] * (*e)[0] + p[1] * (*e)[1] + p[2] * (*e)[2]) / ee; s = std::max(s, std::max(-a, a - 1) * std::sqrt(ee)); } return s; };
        double lo[3], hi[3]; for (int k = 0; k < 3; ++k) { const double rad = md * a1 * 1.1; lo[k] = cd[k] + (k == ax ? a0 - 0.2 : -rad); hi[k] = cd[k] + (k == ax ? a1 + 0.2 : rad); }
        std::snprintf(what, sizeof what, "  frustum u block %d: points", it); grid(what, R[0], lo, hi, 5, [&](double x, double y, double z) { return std::min(sdA(x, y, z), sdBk(x, y, z)); }, 1); }
    }
    stagedReport(ENV, "frustum, block", t, now() - t0); CHECK(t.was >= 3 * RANDOM_N);  // (the placements are of the kind that was refused)
    CHECK(t.solved >= 3 * RANDOM_N); CHECK(t.byReferee + t.identities >= RANDOM_N); CHECK(points >= 1); t0 = now();
  }
}
// The box [0, a] x [0, b] x [0, h] with its edge x = y = 0 rounded (radius r), and a prism with a side in the plane
// x / a + y / b = 1 - through the edges x = a, y = 0 and x = 0, y = b of the box - up to z = zc inside the box: the
// upper edge of that side runs through the box from one of those edges to the other, both ends points of four planes,
// and is cut twice between by the cylinder of the rounding, beyond where the rounding has its face.
static void linePair(const Q& a, const Q& b, const Q& h, const Q& r, const Q& zc, int far_, const Q& shift, TbSolid& A, TbSolid& B, MixedSolid& mA, MixedSolid& mB) {
  mA = roundedEdge(a, b, h, r); A = readTangent(mA); const Q s = q(1, 2);
  const std::array<Q, 2> P1{{a + a * s + shift, b * s * q(-1)}}, P2{{a * s * q(-1) + shift, b + b * s}}, P3 = far_ ? std::array<Q, 2>{{a + a * s + shift, b + b * s}} : std::array<Q, 2>{{a * s * q(-1) + shift, b * s * q(-1)}};
  const std::vector<std::array<Q, 2>> P = far_ ? std::vector<std::array<Q, 2>>{P1, P3, P2} : std::vector<std::array<Q, 2>>{P1, P2, P3};
  B = tbPrism(P, q(-1), zc); mB = mPrism(P, q(-1), zc);
}
static void testLinePoint() {
  std::printf("[a straight edge inside the other solid, cut by its curved surfaces, between two points of four planes]\n");
  const char* ENV = "GEONEL_TB_NOLINEPT"; const char* NEEDLE = "inside it or outside is not decided";
  double t0 = now(); char what[200]; TbSolid A, B; MixedSolid mA, mB;
  { // known solutions: the box 4 x 4 x 2, radius 3, the prism up to z = 1. Beyond the plane x + y = 4: the triangle of area 8. On this side: 8 less the corner 9 (1 - pi / 4)
    StagedTally t; double v[3]; TbSolid R[3];
    linePair(q(4), q(4), q(2), q(3), q(1), 1, q(0), A, B, mA, mB); stagedCase(ENV, NEEDLE, "rounded box, prism beyond x + y = 4", t, A, B, 8, &mA, &mB, true, false, v, R);
    if (v[1] >= 0) { const double lo[3] = {0.1, 0.1, -0.4}, hi[3] = {3.9, 3.9, 1.4}; grid("  n: points", R[1], lo, hi, 5, [](double x, double y, double z) { return std::max(std::max(4 - x - y, std::max(x - 4, y - 4)), std::max(-z, z - 1)); }, 1); }
    linePair(q(4), q(4), q(2), q(3), q(1), 0, q(0), A, B, mA, mB); stagedCase(ENV, NEEDLE, "rounded box, prism on this side of x + y = 4", t, A, B, 8 - 9 * (1 - PI / 4), &mA, &mB, true, false, v, R);
    if (v[1] >= 0) { const double lo[3] = {0.1, 0.1, -0.4}, hi[3] = {3.9, 3.9, 1.4};
      grid("  n: points", R[1], lo, hi, 5, [](double x, double y, double z) { const double corner = x < 3 && y < 3 ? 3 - std::hypot(x - 3, y - 3) : 1; return std::max(std::max(std::max(x + y - 4, std::max(-x, -y)), -corner), std::max(-z, z - 1)); }, 1); }
    linePair(q(5), q(3), q(2), q(5, 2), q(3, 2), 1, q(0), A, B, mA, mB); stagedCase(ENV, NEEDLE, "rounded box 5 x 3, prism beyond x / 5 + y / 3 = 1", t, A, B, 7.5 * 1.5, &mA, &mB);
    stagedReport(ENV, "known solutions", t, now() - t0); CHECK(t.solved == 9 && t.refusedN == 0); CHECK(t.was >= 3); CHECK(t.byReferee >= 3); t0 = now();
  }
  { // degenerate placements: right or refused, never another answer
    StagedTally t; double v0[3] = {-1, -1, -1}, v[3]; const Q e9 = q(1, 1000000000);
    { StagedTally t1; linePair(q(4), q(4), q(2), q(3), q(1), 1, q(0), A, B, mA, mB); stagedCase(ENV, NEEDLE, "(once more)", t1, A, B, 8, nullptr, nullptr, false, true, v0); }
    for (int sgn : {1, -1}) { linePair(q(4), q(4), q(2), q(3), q(1), 1, e9 * q(sgn), A, B, mA, mB);
      std::snprintf(what, sizeof what, "the prism %s1e-9 off in x (past the edges of the box)", sgn > 0 ? "" : "-"); stagedCase(ENV, NEEDLE, what, t, A, B, -1, &mA, &mB, false, false, v);
      // (told apart: the side of the prism crosses the box along 4 sqrt 2, moved by 1e-9 / sqrt 2 across: the intersection differs by 4e-9)
      if (v[1] >= 0 && v0[1] >= 0) { const double d = (v0[1] - v[1]) * sgn; CHECK(std::fabs(d - 4e-9) < 4e-10); if (!(std::fabs(d - 4e-9) < 4e-10)) std::printf("    %s: the intersection differs by %.3g (4e-9 expected)\n", what, d); } }
    linePair(q(4), q(4), q(2), q(3), q(2), 1, q(0), A, B, mA, mB); stagedCase(ENV, NEEDLE, "the prism up to the top of the box (z = 2)", t, A, B, 16, &mA, &mB);
    linePair(q(4), q(4), q(2), q(1, 2), q(1), 1, q(0), A, B, mA, mB); stagedCase(ENV, NEEDLE, "radius 1/2: the cylinder does not reach the edge", t, A, B, 8, &mA, &mB);
    linePair(q(4), q(4), q(2), q(1, 2), q(1), 0, q(0), A, B, mA, mB); stagedCase(ENV, NEEDLE, "radius 1/2, on this side", t, A, B, 8 - (1 - PI / 4) / 4, &mA, &mB);
    stagedReport(ENV, "degenerate placements", t, now() - t0); CHECK(t.solved >= 6); t0 = now();
  }
  { // random placements
    StagedTally t; std::mt19937 rng(20261214); auto ri = [&](int lo, int hi) { return (int)(rng() % (unsigned)(hi - lo + 1)) + lo; }; auto rq = [&](int lo, int hi, int den) { return q(ri(lo, hi), den); };
    for (int it = 0; it < RANDOM_N; ++it) {
      const Q a = rq(60, 120, 23), b = rq(60, 120, 19), h = rq(30, 60, 17); const Q mn = a < b ? a : b; const Q r = mn * rq(55, 90, 100), zc = h * rq(20, 80, 100);
      linePair(a, b, h, r, zc, it % 2, q(0), A, B, mA, mB); std::snprintf(what, sizeof what, "rounded box and prism %d", it); stagedCase(ENV, NEEDLE, what, t, A, B, -1, &mA, &mB, false, true); }
    stagedReport(ENV, "rounded box, prism", t, now() - t0); CHECK(t.was >= RANDOM_N); CHECK(t.solved >= 2 * RANDOM_N); CHECK(t.byReferee >= 2 * RANDOM_N); t0 = now();
  }
}
// ---------------------------------------------------------------- 29. two solids that almost touch (docs/DECISIONS.md, 2026-12-13)
// What is asked only after a search gave up: spheres without a common point with a plane, a cylinder or a sphere
// (tbSpheresApart), two planes whose line misses a cylinder or a sphere (tbLineApart), three surfaces round one axis
// (tbRoundApart), and the line of two planes that meets the third only where no edge is (Mix::lineTriple).
// The referees: placements whose answer is known by how they are made (through one point or one circle, then one of
// them moved by 2^-40 or 1/10^15), the same question in doubles where it is far from touching, formulas for the
// volumes, the identities, and boolean() of mixed.hpp where it answers.
static TbShape shSph(const V3& c, const Q& r2) { TbShape s; s.kind = 3; s.c = c; s.r2 = r2; return s; }
static double shapeAt(const TbShape& s, const double X[3]) {  // (the distance of a point from the surface, in doubles)
  if (s.kind == 1) { const double n[3] = {s.n[0].toDouble(), s.n[1].toDouble(), s.n[2].toDouble()}; return std::fabs(n[0] * X[0] + n[1] * X[1] + n[2] * X[2] - s.d.toDouble()) / std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]); }
  double m[3]; for (int k = 0; k < 3; ++k) m[k] = X[k] - s.c[k].toDouble();
  if (s.kind == 3) return std::fabs(std::sqrt(m[0] * m[0] + m[1] * m[1] + m[2] * m[2]) - std::sqrt(s.r2.toDouble()));
  const double a[3] = {s.a[0].toDouble(), s.a[1].toDouble(), s.a[2].toDouble()}; const double aa = a[0] * a[0] + a[1] * a[1] + a[2] * a[2], al = (m[0] * a[0] + m[1] * a[1] + m[2] * a[2]) / aa;
  double q2 = 0; for (int k = 0; k < 3; ++k) q2 += (m[k] - al * a[k]) * (m[k] - al * a[k]); return std::fabs(std::sqrt(q2) - std::sqrt(s.r2.toDouble()));
}
static void testNearRules() {
  using tbb_detail::tbSpheresApart; using tbb_detail::tbShapesApartMore;
  const Q tiny = q(1, 1LL << 40), tiny15 = q(1, 1000000000000000LL);
  // ---- 29a. known, and 2^-40 to either side of touching
  { const V3 c = v3(q(1), q(2), q(3)); const TbShape S = shSph(c, q(4));
    CHECK(!tbSpheresApart(shPlane(EZ, q(5)), S)); CHECK(tbSpheresApart(S, shPlane(EZ, q(5) + tiny))); CHECK(!tbSpheresApart(shPlane(EZ, q(5) - tiny), S)); CHECK(tbSpheresApart(shPlane(EZ * q(-2), q(-2) + tiny), S)); CHECK(!tbSpheresApart(shPlane(EZ * q(-2), q(-2)), S));
    CHECK(!tbSpheresApart(shPlane(v3(q(0), q(3), q(4)), q(28)), S)); CHECK(tbSpheresApart(shPlane(v3(q(0), q(3), q(4)), q(28) + tiny), S)); CHECK(!tbSpheresApart(shPlane(v3(q(0), q(3), q(4)), q(28) - tiny), S));
    const V3 c2 = v3(q(4), q(6), q(3));  // (5 away)
    CHECK(!tbSpheresApart(S, shSph(c2, q(9)))); CHECK(tbSpheresApart(S, shSph(c2, (q(3) - tiny) * (q(3) - tiny)))); CHECK(!tbSpheresApart(shSph(c2, (q(3) + tiny) * (q(3) + tiny)), S));
    CHECK(!tbSpheresApart(S, shSph(c2, q(49)))); CHECK(tbSpheresApart(S, shSph(c2, (q(7) + tiny) * (q(7) + tiny)))); CHECK(!tbSpheresApart(S, shSph(c2, (q(7) - tiny) * (q(7) - tiny))));  // (the first inside the second)
    CHECK(tbSpheresApart(S, shSph(c, q(1)))); CHECK(!tbSpheresApart(S, shSph(c, q(4))));  // (one centre: other radii, the same sphere)
    // a cylinder along z whose axis is 5 from the centre; one round the centre
    const V3 ax = v3(q(4), q(6), q(-20));
    CHECK(!tbSpheresApart(S, shCyl(EZ, ax, q(9)))); CHECK(tbSpheresApart(shCyl(EZ * q(3), ax, (q(3) - tiny) * (q(3) - tiny)), S)); CHECK(!tbSpheresApart(S, shCyl(EZ, ax, (q(3) + tiny) * (q(3) + tiny))));
    CHECK(!tbSpheresApart(S, shCyl(EZ, ax, q(49)))); CHECK(tbSpheresApart(S, shCyl(EZ, ax, (q(7) + tiny) * (q(7) + tiny)))); CHECK(!tbSpheresApart(S, shCyl(EZ, ax, (q(7) - tiny) * (q(7) - tiny))));  // (the sphere inside the cylinder)
    CHECK(tbSpheresApart(S, shCyl(EZ, v3(q(1), q(2), q(40)), q(9)))); CHECK(!tbSpheresApart(S, shCyl(EZ, v3(q(1), q(2), q(40)), q(4)))); CHECK(!tbSpheresApart(S, shCyl(EZ, v3(q(1), q(2), q(40)), q(1))));  // (round the centre: wider, the same radius - a circle in common -, and thinner: it comes out of the sphere)
    CHECK(!tbSpheresApart(S, shCyl(EZ, v3(q(3, 2), q(2), q(0)), q(1))));  // (a thin cylinder through the sphere, off its centre)
    CHECK(!tbSpheresApart(shPlane(EZ, q(0)), shPlane(EZ, q(1)))); CHECK(!tbSpheresApart(shCyl(EZ, O, q(1)), shCyl(EZ, v3(q(9), q(0), q(0)), q(1)))); CHECK(!tbSpheresApart(TbShape(), S));  // (not a question for this rule)
    CHECK(!tbShapesApart(S, shPlane(EZ, q(50)))); CHECK(!tbShapesApart(S, shPlane(EZ, q(50)), shPlane(EX, q(0))));  // (the rules asked BEFORE a search know no sphere: the way of what was solved before is the same)
    CHECK(tbShapesApartMore(S, shPlane(EZ, q(50)), TbShape())); CHECK(tbShapesApartMore(TbShape(), shPlane(EZ, q(0)), shPlane(EZ, q(1)))); CHECK(!tbShapesApartMore(TbShape(), shPlane(EZ, q(0)), shPlane(EX, q(1)))); }
  { // the line of two planes against the unit sphere and the unit cylinders round z and round x
    const TbShape S = shSph(O, q(1)), cz = shCyl(EZ, v3(q(0), q(0), q(3)), q(1)), cx = shCyl(EX * q(-2), v3(q(5), q(0), q(0)), q(1));
    CHECK(!tbShapesApartMore(S, shPlane(EX, q(3, 5)), shPlane(EY, q(4, 5)))); CHECK(tbShapesApartMore(shPlane(EX, q(3, 5)), S, shPlane(EY, q(4, 5) + tiny))); CHECK(!tbShapesApartMore(shPlane(EX, q(3, 5)), shPlane(EY, q(4, 5) - tiny), S));
    CHECK(!tbShapesApartMore(cz, shPlane(EX, q(3, 5)), shPlane(EY, q(4, 5)))); CHECK(tbShapesApartMore(cz, shPlane(EX, q(3, 5)), shPlane(EY, q(4, 5) + tiny))); CHECK(tbShapesApartMore(cz, shPlane(EX, q(3, 5)), shPlane(EY, q(4, 5) - tiny)));  // (along the axis: on the cylinder, outside it, inside it)
    CHECK(!tbShapesApartMore(cx, shPlane(EX, q(0)), shPlane(EZ, q(1)))); CHECK(tbShapesApartMore(shPlane(EX, q(0)), cx, shPlane(EZ, q(1) + tiny))); CHECK(!tbShapesApartMore(shPlane(EX, q(0)), shPlane(EZ, q(1) - tiny), cx));  // (across the axis: it touches, misses, cuts)
    CHECK(tbShapesApartMore(cx, shPlane(EZ * q(3), q(3) + tiny), shPlane(EY, q(0)))); CHECK(!tbShapesApartMore(cx, shPlane(v3(tiny, q(0), q(1)), q(1) + tiny), shPlane(EY, q(0))));  // (y = 0, z = 1 + tiny: along the axis, outside; z = 1 + tiny - tiny x: 2^-40 off the direction of the axis - it comes into the cylinder at x = 1)
    CHECK(!tbShapesApartMore(cz, shPlane(EX, q(3, 5)), shPlane(EX, q(3, 5)))); CHECK(!tbShapesApartMore(shPlane(EX, q(0)), shPlane(EY, q(0)), shPlane(EZ, q(0)))); }
  { // round the z axis: the circle of radius 4 at the height 3
    const TbShape pl = shPlane(EZ * q(2), q(6)), cy = shCyl(EZ * q(-3), v3(q(0), q(0), q(7)), q(16)), s0 = shSph(O, q(25)), s6 = shSph(v3(q(0), q(0), q(6)), q(25)), s3 = shSph(v3(q(0), q(0), q(3)), q(16));
    CHECK(!tbShapesApartMore(pl, cy, s0)); CHECK(!tbShapesApartMore(s6, pl, cy)); CHECK(tbShapesApartMore(pl, cy, shSph(O, q(25) + tiny))); CHECK(tbShapesApartMore(shSph(O, q(25) - tiny), cy, pl)); CHECK(tbShapesApartMore(shPlane(EZ * q(2), q(6) + tiny), cy, s0));
    CHECK(!tbShapesApartMore(pl, s0, s6)); CHECK(tbShapesApartMore(pl, s0, shSph(v3(q(0), q(0), q(6)), q(25) + tiny))); CHECK(tbShapesApartMore(shPlane(EZ, q(3) - tiny), s0, s6));
    CHECK(!tbShapesApartMore(cy, s0, s6)); CHECK(tbShapesApartMore(s0, shCyl(EZ, O, q(16) + tiny), s6)); CHECK(tbShapesApartMore(s0, s6, shCyl(EZ, O, q(16) - tiny)));
    CHECK(!tbShapesApartMore(s0, s6, s3)); CHECK(tbShapesApartMore(s0, s6, shSph(v3(q(0), q(0), q(3)), q(16) + tiny))); CHECK(tbShapesApartMore(s3, shSph(O, q(25) - tiny), s6));
    CHECK(!tbShapesApartMore(pl, cy, shSph(v3(tiny, q(0), q(0)), q(25) + tiny))); CHECK(!tbShapesApartMore(shPlane(v3(tiny, q(0), q(1)), q(3)), cy, shSph(O, q(25) + tiny)));  // (not round one axis: not decided here)
    CHECK(!tbShapesApartMore(pl, s0, shSph(O, q(25)))); }  // (one sphere twice: not asked)
  { // what the patches of a ball lie on
    const V3 c = v3(q(1, 2), q(-2), q(3)); const TbSolid Bl = tbBall(c, q(3, 4)); int n = 0;
    for (const auto& S : Bl.surfaces) for (const BezierPatch& P : S) { const TbShape s = tbb_detail::tbShapeOf(P); CHECK(s.kind == 3); if (s.kind == 3) { ++n; CHECK(isZero(s.c - c)); CHECK(s.r2 == q(9, 16)); } }
    CHECK(n >= 1); CHECK(tbb_detail::tbShapeOf(paraboloid(q(1), q(0), q(1))).kind == 0); }
  // ---- 29b. random. A frame of whole thirds; lengths that are rational.
  std::mt19937 rng(311); auto ri = [&](int lo, int hi) { return (int)(rng() % (unsigned)(hi - lo + 1)) + lo; };
  const V3 F[3] = {v3(q(1, 3), q(2, 3), q(2, 3)), v3(q(2, 3), q(1, 3), q(-2, 3)), v3(q(2, 3), q(-2, 3), q(1, 3))};
  auto rq = [&](int lo, int hi, int den) { return q(ri(lo, hi), den); };
  auto off = [&](int it) { const int m = it % 7; return m == 0 ? q(0) : m == 1 ? tiny : m == 2 ? q(0) - tiny : m == 3 ? tiny15 : m == 4 ? q(0) - tiny15 : rq(-40, 40, 7); };
  { // pairs with a sphere, made at a known distance: the answer is the comparison of the distance with the radii
    int n = 0, apartN = 0, wrong = 0;
    for (int it = 0; it < 6000; ++it) { const int kind = it % 3; const V3 u = F[ri(0, 2)] * q(ri(0, 1) ? 1 : -1);
      const V3 c = v3(rq(-9, 9, 2), rq(-9, 9, 2), rq(-9, 9, 2)); const Q R = rq(1, 9, 2), d = off(it / 3); bool expect; TbShape x, y = shSph(c, R * R);
      if (kind == 0) { const Q dist = R + d, k = rq(1, 5, 3); x = shPlane(u * k, dot(u * k, c) + k * dist); expect = dist > R || dist < q(0) - R; }  // (|u| = 1: the plane is `dist` from the centre)
      else if (kind == 1) { const Q D = rq(0, 12, 2); const int how = ri(0, 2); Q R2 = how == 0 ? D - R + d : how == 1 ? D + R + d : R - D + d; if (R2.sign() <= 0) R2 = rq(1, 9, 2);
        x = shSph(c + u * D, R2 * R2); expect = R + R2 < D || (R2 < R ? D < R - R2 : D < R2 - R); }
      else { const Q D = rq(0, 12, 2); const int how = ri(0, 2); Q Rc = how == 0 ? D - R + d : how == 1 ? D + R + d : R - D + d; if (Rc.sign() <= 0) Rc = rq(1, 9, 2);
        const V3 a = F[0], side = F[1 + ri(0, 1)]; x = shCyl(a * rq(1, 4, 1) * q(ri(0, 1) ? 1 : -1), c + side * D + a * rq(-9, 9, 2), Rc * Rc); expect = R + Rc < D || D < Rc - R; }
      const bool got = ri(0, 1) ? tbSpheresApart(x, y) : tbSpheresApart(y, x); ++n; if (got) ++apartN;
      if (got != expect) { ++wrong; if (wrong < 5) std::printf("    pair %d (kind %d): apart %d, made so that %d\n", it, kind, (int)got, (int)expect); }
      if (got != tbShapesApartMore(x, y, TbShape())) ++wrong; }
    std::printf("  %d pairs with a sphere at a known distance: %d without a common point, %d with one, %d wrong\n", n, apartN, n - apartN, wrong);
    CHECK(wrong == 0); CHECK(apartN > 1000); CHECK(n - apartN > 1000); }
  { // two planes and a sphere or a cylinder: (1) the line touches the third in a point by the way it is made, and the
    // radius moves; (2) the three through one point; (3) anyhow - against the line and the third in doubles
    int n = 0, apartN = 0, wrong = 0, skipped = 0, made = 0;
    for (int it = 0; it < 6000; ++it) { const int mode = it % 3;
      V3 n1 = v3(rq(-4, 4, 1), rq(-4, 4, 1), rq(-4, 4, 1)), n2 = v3(rq(-4, 4, 1), rq(-4, 4, 1), rq(-4, 4, 1)); if (isZero(cross(n1, n2))) { ++skipped; continue; }
      const V3 P = v3(rq(-9, 9, 2), rq(-9, 9, 3), rq(-9, 9, 5)), dir = cross(n1, n2); const TbShape p1 = shPlane(n1, dot(n1, P)), p2 = shPlane(n2, dot(n2, P)); TbShape t; int expect = -1;
      const bool sph = ri(0, 1) == 0; V3 a = v3(rq(-3, 3, 1), rq(-3, 3, 1), rq(-3, 3, 1)); if (isZero(a)) a = EX;
      if (mode == 0) { const Q d = off(it / 3) * q(1, 64); V3 m = sph ? cross(dir, v3(rq(-3, 3, 1), rq(-3, 3, 1), rq(1, 3, 1))) : cross(dir, a); if (isZero(m)) { ++skipped; continue; }
        m = m * rq(1, 4, 4); const Q r2 = dot(m, m) + d; if (r2.sign() <= 0) { ++skipped; continue; }  // (the line is |m| from the centre, or from the axis: m is across the line, and across the axis)
        t = sph ? shSph(P + m, r2) : shCyl(a, P + m + a * rq(-5, 5, 2), r2); expect = d.sign() < 0 ? 1 : 0; ++made; }
      else if (mode == 1) { const V3 c = P + v3(rq(-6, 6, 2), rq(-6, 6, 2), rq(1, 6, 2)); const V3 m = P - c; const Q r2 = sph ? dot(m, m) : dot(m, m) - dot(m, a) * dot(m, a) / dot(a, a); if (r2.sign() <= 0) { ++skipped; continue; }
        t = sph ? shSph(c, r2) : shCyl(a, c + a * rq(-5, 5, 2), r2); expect = 0; ++made; }
      else { const V3 c = P + v3(rq(-9, 9, 2), rq(-9, 9, 2), rq(-9, 9, 2)); t = sph ? shSph(c, rq(1, 60, 4)) : shCyl(a, c, rq(1, 60, 4));
        // the referee: the distance of the points of the line from the third's surface (in doubles), 0.01 apart, 500 to either side
        const double D[3] = {dir[0].toDouble(), dir[1].toDouble(), dir[2].toDouble()}, P0[3] = {P[0].toDouble(), P[1].toDouble(), P[2].toDouble()}; const double dl = std::sqrt(D[0] * D[0] + D[1] * D[1] + D[2] * D[2]);
        const double R = std::sqrt(t.r2.toDouble()); double lo = 1e300; bool crosses = false; int was = 0;
        if (!sph) { const V3 cr = cross(dir, a); const double sn = std::sqrt(dot(cr, cr).toDouble() / (dot(dir, dir).toDouble() * dot(a, a).toDouble())); if (sn > 0 && sn < 0.05) { ++skipped; continue; } }  // (nearly along the axis: it meets the cylinder farther away than the referee looks)
        for (int i = 0; i <= 100000; ++i) { const double l = -500 + i * 0.01; double X[3]; for (int k = 0; k < 3; ++k) X[k] = P0[k] + l * D[k] / dl;
          double m[3], q2 = 0; for (int k = 0; k < 3; ++k) m[k] = X[k] - t.c[k].toDouble();
          if (sph) q2 = m[0] * m[0] + m[1] * m[1] + m[2] * m[2];
          else { const double av[3] = {a[0].toDouble(), a[1].toDouble(), a[2].toDouble()}; const double aa = av[0] * av[0] + av[1] * av[1] + av[2] * av[2], al = (m[0] * av[0] + m[1] * av[1] + m[2] * av[2]) / aa; for (int k = 0; k < 3; ++k) q2 += (m[k] - al * av[k]) * (m[k] - al * av[k]); }
          const double v = std::sqrt(q2) - R; lo = std::min(lo, std::fabs(v)); const int sg = v < 0 ? -1 : 1; if (was && sg != was) crosses = true; was = sg; }
        if (crosses) expect = 0; else if (lo > 1e-3) expect = 1; else { ++skipped; continue; } }
      const TbShape* sh[3] = {&p1, &p2, &t}; const int r = ri(0, 2); const bool got = tbShapesApartMore(*sh[r], *sh[(r + 1) % 3], *sh[(r + 2) % 3]); ++n; if (got) ++apartN;
      if (got != (expect == 1)) { ++wrong; if (wrong < 5) std::printf("    line %d (mode %d, %s): apart %d, expected %d\n", it, mode, sph ? "sphere" : "cylinder", (int)got, expect); } }
    std::printf("  %d times two planes and a sphere or a cylinder (%d made to touch or to share a point): %d without a common point, %d with one, %d wrong (%d not asked)\n", n, made, apartN, n - apartN, wrong, skipped);
    CHECK(wrong == 0); CHECK(apartN > 800); CHECK(n - apartN > 800); }
  { // three round one axis: through one circle (the height t and the square s of its radius), then one of them moved;
    // and anyhow - against the circles of two of them, a point of each asked of all three in space, in doubles
    int n = 0, apartN = 0, wrong = 0, skipped = 0;
    for (int it = 0; it < 6000; ++it) { const V3 a = F[0] * rq(1, 3, 1), c0 = v3(rq(-5, 5, 2), rq(-5, 5, 2), rq(-5, 5, 2)); const Q aa = dot(a, a);
      const bool through = it % 2 == 0; const Q tp = rq(-8, 8, 3), s = rq(1, 40, 4); const int combo = ri(0, 3);  // 0: plane cylinder sphere, 1: plane sphere sphere, 2: cylinder sphere sphere, 3: three spheres
      auto planeAt = [&](const Q& t) { const Q k = rq(1, 4, 2) * q(ri(0, 1) ? 1 : -1); return shPlane(a * k, k * (t + dot(a, c0))); };  // (a . (x - c0) = t)
      auto sphereAt = [&](const Q& ts, const Q& r2) { return shSph(c0 + a * (ts / aa), r2); };
      auto sphereThrough = [&](const Q& ts) { return sphereAt(ts, s + (tp - ts) * (tp - ts) / aa); };
      std::vector<TbShape> sh; std::set<int> used; auto freshT = [&]() { int v; do v = ri(-12, 12); while (!used.insert(v).second); return q(v, 2); };
      if (combo <= 1) sh.push_back(planeAt(tp)); if (combo == 0 || combo == 2) sh.push_back(shCyl(a * q(ri(0, 1) ? 1 : -1), c0 + a * rq(-4, 4, 1), s));
      while (sh.size() < 3) { const Q ts = freshT(); sh.push_back(through ? sphereThrough(ts) : sphereAt(ts, rq(1, 60, 4))); }
      int expect = -1;
      if (through) { const Q d = off(it / 2) * q(1, 64); if (d.sign() == 0) expect = 0; else { TbShape& t = sh[(size_t)ri(0, 2)];
          if (t.kind == 1) { int c = 0; while (t.n[c].sign() == 0) ++c; t.d = t.d + d * t.n[c] * t.n[c]; } else { if ((t.r2 + d).sign() <= 0) { ++skipped; continue; } t.r2 = t.r2 + d; } expect = 1; } }
      else { // the circles of each two, in doubles: heights and radii; a point of each asked of the three
        const double av[3] = {a[0].toDouble(), a[1].toDouble(), a[2].toDouble()}, al = std::sqrt(aa.toDouble()), e1[3] = {F[1][0].toDouble(), F[1][1].toDouble(), F[1][2].toDouble()}, o[3] = {c0[0].toDouble(), c0[1].toDouble(), c0[2].toDouble()};
        auto hOf = [&](const TbShape& t) { return ((t.c[0].toDouble() - o[0]) * av[0] + (t.c[1].toDouble() - o[1]) * av[1] + (t.c[2].toDouble() - o[2]) * av[2]) / al; };  // (the height of a centre above c0, a length)
        const double hp = tp.toDouble() / al; double worst = 1e300; bool common = false, unsure = false;
        for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) { if (i == j) continue; const TbShape &x = sh[(size_t)i], &y = sh[(size_t)j], &z = sh[(size_t)(3 - i - j)]; std::vector<std::array<double, 2>> circ;  // (height, radius)
          if (x.kind == 1 && y.kind == 2) circ.push_back({hp, std::sqrt(y.r2.toDouble())});
          else if (x.kind == 1 && y.kind == 3) { const double h = hp - hOf(y), r2 = y.r2.toDouble() - h * h; if (std::fabs(r2) < 1e-6) unsure = true; else if (r2 > 0) circ.push_back({hp, std::sqrt(r2)}); }
          else if (x.kind == 2 && y.kind == 3) { const double h2 = y.r2.toDouble() - x.r2.toDouble(); if (std::fabs(h2) < 1e-6) unsure = true; else if (h2 > 0) { circ.push_back({hOf(y) + std::sqrt(h2), std::sqrt(x.r2.toDouble())}); circ.push_back({hOf(y) - std::sqrt(h2), std::sqrt(x.r2.toDouble())}); } }
          else if (x.kind == 3 && y.kind == 3 && i < j) { const double dd = hOf(y) - hOf(x), along = (dd * dd + x.r2.toDouble() - y.r2.toDouble()) / (2 * dd), r2 = x.r2.toDouble() - along * along; if (std::fabs(r2) < 1e-6) unsure = true; else if (r2 > 0) circ.push_back({hOf(x) + along, std::sqrt(r2)}); }
          else continue;
          for (const auto& cr : circ) { double X[3]; for (int k = 0; k < 3; ++k) X[k] = o[k] + cr[0] * av[k] / al + cr[1] * e1[k];
            if (shapeAt(x, X) > 1e-7 || shapeAt(y, X) > 1e-7) { CHECK(false); continue; }  // (the referee's own circle is on its two surfaces)
            const double e = shapeAt(z, X); if (e < 1e-9) common = true; else worst = std::min(worst, e); } }
        if (common) expect = 0; else if (!unsure && worst > 1e-5) expect = 1; else { ++skipped; continue; } }
      const int r = ri(0, 2); const bool got = tbShapesApartMore(sh[(size_t)r], sh[(size_t)((r + 1) % 3)], sh[(size_t)((r + 2) % 3)]); ++n; if (got) ++apartN;
      if (got != (expect == 1)) { ++wrong; if (wrong < 5) std::printf("    round %d (combo %d, through %d): apart %d, expected %d\n", it, combo, (int)through, (int)got, expect); } }
    std::printf("  %d times three surfaces round one axis: %d without a common point, %d with one, %d wrong (%d not asked)\n", n, apartN, n - apartN, wrong, skipped);
    CHECK(wrong == 0); CHECK(apartN > 800); CHECK(n - apartN > 300); }
}
// One placement, three operations (as touchLineCase: e[k] the volume a formula gives - right or refused, and right
// where must[k]; the identities where all three are solved; boolean() of mixed.hpp where it answers), and, with
// `old`, every operation once more with GEONEL_TB_NONEAR - the kernel as it was: what it solved then is solved now with
// the same volume to the last digit (the new rules are asked only after a search gave up), and what it refused then
// and solves now is counted.
struct NearTally { TouchLineTally t; int cases = 0, gained = 0, both = 0, neither = 0, lost = 0, notBuilt = 0; };
static void nearCase(const char* name, NearTally& nt, const TbSolid& A, const TbSolid& B, const double e[3], const bool must[3], const MixedSolid* mA = nullptr, const MixedSolid* mB = nullptr, bool quiet = false, bool old = true) {
  const Op ops[3] = {Op::Union, Op::Intersection, Op::Difference}; double v[3] = {0, 0, 0}; bool ok[3] = {false, false, false}; std::string why[3]; TouchLineTally& t = nt.t; ++nt.cases; int g = 0; const double t0 = now();
  const double scale = std::max(1e-300, std::max(vol(A), vol(B)));
  for (int k = 0; k < 3; ++k) {
    try { v[k] = vol(tbBoolean(A, B, ops[k])); ok[k] = true; }
    catch (const BoolError& er) { why[k] = er.what(); const bool fine = er.stage == "unsupported"; CHECK(fine); if (!fine) std::printf("    %s, operation %d: %s\n", name, k, er.what()); ++t.refusedN; ++t.why[touchWhy(why[k])]; }
    if (ok[k]) {
      const double d = std::fabs(v[k] - e[k]) / scale; t.worst = std::max(t.worst, d); CHECK(d < 1e-9); if (!(d < 1e-9)) std::printf("    %s, operation %d: %.15g, the formula %.15g\n", name, k, v[k], e[k]); else ++t.right;
      if (mA && mB) { try { const double ref = volume(boolean(*mA, *mB, ops[k])); const double dr = std::fabs(v[k] - ref) / scale; t.worstRef = std::max(t.worstRef, dr); ++t.byReferee; CHECK(dr < 1e-9); if (!(dr < 1e-9)) std::printf("    %s, operation %d: %.15g, boolean() %.15g\n", name, k, v[k], ref); } catch (const std::exception&) {} }
    } else if (must[k]) { CHECK(false); std::printf("    %s, operation %d: refused, but it must be solved: %s\n", name, k, why[k].c_str()); }
    if (!old) continue;
    double vOld = -1; envSet("GEONEL_TB_NONEAR", "1"); try { vOld = vol(tbBoolean(A, B, ops[k])); } catch (const BoolError&) {} catch (...) { envSet("GEONEL_TB_NONEAR", nullptr); throw; } envSet("GEONEL_TB_NONEAR", nullptr);
    if (vOld >= 0 && ok[k]) { ++nt.both; CHECK(v[k] == vOld); } else if (ok[k]) { ++nt.gained; ++g; } else if (vOld >= 0) { ++nt.lost; CHECK(false); std::printf("    %s, operation %d: solved without the new rules, refused with them\n", name, k); } else ++nt.neither;
  }
  if (ok[0] && ok[1] && ok[2]) { const double id1 = std::fabs(v[0] + v[1] - vol(A) - vol(B)) / scale, id2 = std::fabs(v[2] + v[1] - vol(A)) / scale; t.worstId = std::max(t.worstId, std::max(id1, id2)); ++t.identities; CHECK(id1 < 1e-9 && id2 < 1e-9); }
  if (!quiet) { std::printf("  %-50s", name); for (int k = 0; k < 3; ++k) { if (ok[k]) std::printf(" %c %.9g", "und"[k], v[k]); else std::printf(" %c refused", "und"[k]); }
    if (old) std::printf("  [%d refused without the new rules]", g); std::printf("  (%.0f s)%c", now() - t0, 10);
    for (int k = 0; k < 3; ++k) if (!ok[k]) std::printf("      %c: %s\n", "und"[k], touchWhy(why[k]).c_str()); }
}
static void nearReport(const char* name, const NearTally& nt) {
  std::printf("  %s: %d placements; operations: %d right (worst %.1e of the larger volume; %d also against boolean(), worst %.1e; identities on %d, worst %.1e), %d refused; without the new rules %d of them were refused (%d solved both ways, the same volume; %d lost)\n",
              name, nt.cases, nt.t.right, nt.t.worst, nt.t.byReferee, nt.t.worstRef, nt.t.identities, nt.t.worstId, nt.t.refusedN, nt.gained, nt.both, nt.lost);
  for (const auto& kv : nt.t.why) std::printf("      %4d  %s\n", kv.second, kv.first.c_str());
}
static const int NEAR_MUST_UP = 2, NEAR_MUST_DOWN = 5, NEAR_MUST_EDGE = 7;  // (measured: which of union 1, intersection 2, difference 4 are solved)
static const Q NEAR_GAPS[3] = {q(1, 1000000000), q(1, 1000000000000LL), q(1, 1000000000000000LL)};  // 1e-9, 1e-12, 1e-15 (exact)
// ---- 29c. three round one axis. A knob - the ball of radius R round c and the cylinder of radius r along the axis ax
// from the centre to the height H, united: their faces meet in the circle at the height z0 = sqrt(R^2 - r^2) (R, r, z0
// a whole triple over a common denominator) - and a box whose lower face is at the height z0 + g.
// g > 0: the box cuts the cylinder only. g < 0: it cuts the ball too. g = 0: its plane goes through the circle.
static double knobVolume(double R, double r, double z0, double H) { const double h = R - z0; return 4 * PI * R * R * R / 3 + PI * r * r * (H - z0) - PI * h * h * (3 * R - h) / 3; }
static double knobAbove(double R, double r, double z0, double H, double z) {  // (the part of the knob above the height z, for z near z0)
  if (z >= z0) return PI * r * r * (H - z);
  return PI * r * r * (H - z0) + PI * ((R * R * z0 - z0 * z0 * z0 / 3) - (R * R * z - z * z * z / 3));
}
static void knobCase(const char* name, NearTally& nt, const V3& c, int ax, const Q& R, const Q& r, const Q& z0, const Q& H, const Q& g, int mustBits, bool quiet = false, bool old = true) {
  const V3 E[3] = {EX, EY, EZ}; const V3 a = E[ax];
  TbSolid knob; try { knob = tbBoolean(tbCylinder(c, ax, r, q(0), H), tbBall(c, R), Op::Union); } catch (const BoolError& er) { CHECK(er.stage == "unsupported"); ++nt.notBuilt; if (!quiet) std::printf("  %s: the knob itself is refused: %s\n", name, touchWhy(er.what()).c_str()); return; }
  const Q w = R * q(2); V3 lo = c - E[(ax + 1) % 3] * w - E[(ax + 2) % 3] * w + a * (z0 + g), hi = c + E[(ax + 1) % 3] * w + E[(ax + 2) % 3] * w + a * (H + R);
  const TbSolid B = tbBox(lo, hi);
  const double va = knobVolume(R.toDouble(), r.toDouble(), z0.toDouble(), H.toDouble()), vb = vol(B), vn = knobAbove(R.toDouble(), r.toDouble(), z0.toDouble(), H.toDouble(), (z0 + g).toDouble());
  CHECK(near(vol(knob), va));
  const double e[3] = {va + vb - vn, vn, va - vn}; bool must[3]; for (int k = 0; k < 3; ++k) must[k] = (mustBits & (1 << k)) != 0;
  MixedSolid mK, mB; bool ref = false;
  try { mK = boolean(toMixed(CylinderSolid{Cylinder{c, a, r * r}, q(0), H}), toMixed(BallSolid{Sphere{c, R * R}}), Op::Union); mB = mBox(lo[0], lo[1], lo[2], hi[0], hi[1], hi[2]); ref = true; } catch (const std::exception&) {}
  nearCase(name, nt, knob, B, e, must, ref ? &mK : nullptr, ref ? &mB : nullptr, quiet, old);
}
// ---- 29d. a sphere and a plane, a sphere, a cylinder without a common point (the faces of two solids).
// The ball of radius R round the origin and: a box whose wall is at the distance R + g; a ball of radius R2 at the
// distance R + R2 + g; a rod (radius rc, along z) whose axis is at the distance R + rc + g; and the ball INSIDE a box,
// a ball, a rod, g from its wall. g > 0: nothing in common (or the one inside the other). g < 0: a cap, a lens - a
// formula; or, beside the rod, a sliver smaller than g^2 (asked only with |g| <= 1e-9: nothing, as far as volumes tell).
static double capVolume(double R, double h) { return h <= 0 ? 0 : PI * h * h * (3 * R - h) / 3; }
static double lensVolume(double R1, double R2, double d) { if (d >= R1 + R2) return 0; const double s = R1 + R2 - d; return PI * s * s * (d * d + 2 * d * (R1 + R2) - 3 * (R1 - R2) * (R1 - R2)) / (12 * d); }
static void ballCase(const char* name, NearTally& nt, int kind, bool inside, const V3& dir, const Q& R, const Q& R2, const Q& g, int mustBits, bool quiet = false, bool old = true) {
  // dir: a unit vector with rational coordinates along an axis (the wall's normal, the line of the centres)
  const TbSolid A = tbBall(O, R); const MixedSolid mA = toMixed(BallSolid{Sphere{O, R * R}}); const double Rd = R.toDouble(), R2d = R2.toDouble(), gd = g.toDouble(), va = 4 * PI * Rd * Rd * Rd / 3;
  TbSolid B; MixedSolid mB; double vb = 0, vn = 0; int ax = 0; while (dir[ax].sign() == 0) ++ax; const Q sg = q(dir[ax].sign());
  if (kind == 0) { const Q w = R * q(3); V3 lo = v3(q(0) - w, q(0) - w, q(0) - w), hi = v3(w, w, w);  // a box: one wall near the ball
    if (!inside) { if (sg.sign() > 0) { lo[ax] = R + g; hi[ax] = R * q(4); } else { hi[ax] = q(0) - R - g; lo[ax] = q(0) - R * q(4); } }
    else { if (sg.sign() > 0) hi[ax] = R + g; else lo[ax] = q(0) - R - g; }
    B = tbBox(lo, hi); mB = mBox(lo[0], lo[1], lo[2], hi[0], hi[1], hi[2]); vb = vol(B); vn = inside ? va - capVolume(Rd, -gd) : capVolume(Rd, -gd); }
  else if (kind == 1) { const Q D = inside ? R2 - R - g : R + R2 + g; const V3 c2 = dir * D; B = tbBall(c2, R2); mB = toMixed(BallSolid{Sphere{c2, R2 * R2}}); vb = 4 * PI * R2d * R2d * R2d / 3;
    vn = inside ? (gd >= 0 ? va : lensVolume(Rd, R2d, D.toDouble())) : lensVolume(Rd, R2d, D.toDouble()); }
  else { const Q D = inside ? R2 - R - g : R + R2 + g; const V3 E[3] = {EX, EY, EZ}; const int az = (ax + 1) % 3; const V3 c2 = dir * D; const Q h = R * q(3);  // a rod along the next axis
    B = tbCylinder(c2, az, R2, q(0) - h, h); mB = toMixed(CylinderSolid{Cylinder{c2, E[az], R2 * R2}, q(0) - h, h}); vb = PI * R2d * R2d * 2 * h.toDouble(); vn = inside ? va : 0; }
  const double e[3] = {va + vb - vn, vn, va - vn}; bool must[3]; for (int k = 0; k < 3; ++k) must[k] = (mustBits & (1 << k)) != 0;
  nearCase(name, nt, A, B, e, must, &mA, &mB, quiet, old);
}
// ---- 29e. the line of two planes beside a cylinder. The cylinder of radius 5 round the z axis between z = -1 and 1,
// and a block with one edge from the point o = (3, 4, -8) (1 + e in x and y) along (0, t, 1) up to z = 8 (longer than
// the cylinder and its patches: no corner of the block is near them): that edge is 5 e outside the cylinder at o
// (e > 0) and leaves it at the slope 4 t / 5 - with t = 1e-11 it stays within 2e-10 of the cylinder all along. The
// line of the edge's two planes does meet the cylinder: at 6.25 e / t below o, where no edge is. The block stands
// away from the cylinder (it is the region x >= o.x, y >= o.y + t (z - o.z)). `inside`: the mirrored block, in the
// cylinder (e from the wall). e < 0: the edge is through the wall - a sliver thinner than 5 |e|.
static void edgeCase(const char* name, NearTally& nt, int px, int py, bool inside, const Q& e, const Q& t, int mustBits, bool quiet = false, bool old = true, bool referee = true) {
  const Q one = inside ? q(1) - e : q(1) + e, sgn = q(inside ? -1 : 1), sx = q(px < 0 ? -1 : 1), sy = q(py < 0 ? -1 : 1);
  const V3 o = v3(q(px) * one, q(py) * one, q(-8)), U = v3(sx * sgn * q(2), q(0), q(0)), V = v3(q(0), sy * sgn * q(2), q(0)), W = v3(q(0), sy * sgn * t * q(16), q(16));
  const TbSolid A = tbCylinder(O, 2, q(5), q(-1), q(1)), B = tbBlock(o, U, V, W); const MixedSolid mA = mCylZ(q(0), q(0), q(5), q(-1), q(1)), mB = mBlock(o, U, V, W);
  const double va = 50 * PI, vb = 64, vn = inside ? 8 : 0;  // (inside: the part of the block between z = -1 and 1. The sliver of e < 0: less than 25 e^2 - nothing, as far as volumes tell, for |e| <= 1e-9)
  const double ev[3] = {va + vb - vn, vn, va - vn}; bool must[3]; for (int k = 0; k < 3; ++k) must[k] = (mustBits & (1 << k)) != 0;
  CHECK(near(vol(B), vb));
  nearCase(name, nt, A, B, ev, must, referee ? &mA : nullptr, referee ? &mB : nullptr, quiet, old);
}
static void testNear() {
  std::printf("[two solids that almost touch: what is asked after a search gave up - spheres, the line of two planes, three round one axis]\n");
  const double t0 = now(); const bool all = RANDOM_N >= 12;  // (a short run: the placements under `all` are left out, and nothing is asked a second time without the new rules - each is minutes of searches that give up)
  testNearRules();
  std::mt19937 rng(929); auto ri = [&](int lo, int hi) { return (int)(rng() % (unsigned)(hi - lo + 1)) + lo; };
  const Q g9 = NEAR_GAPS[0], g12 = NEAR_GAPS[1], g15 = NEAR_GAPS[2], m9 = q(0) - g9, m12 = q(0) - g12;
  tbb_detail::TbNearStats& st = tbb_detail::tbNearStats(); st = tbb_detail::TbNearStats();
  { // ---- 29c
    NearTally nt; const Q R = q(1), r = q(3, 5), z0 = q(4, 5), H = q(2);
    knobCase("a knob, a box 1e-9 above the circle", nt, O, 2, R, r, z0, H, g9, NEAR_MUST_UP, false, all);
    knobCase("a knob, a box through the circle", nt, O, 2, R, r, z0, H, q(0), 0, false, false);
    if (all) { knobCase("a knob, a box 1e-9 below the circle", nt, O, 2, R, r, z0, H, m9, NEAR_MUST_DOWN);
      knobCase("a knob, a box 1e-3 above the circle", nt, O, 2, R, r, z0, H, q(1, 1000), 7, false, false); knobCase("a knob, a box 1e-3 below the circle", nt, O, 2, R, r, z0, H, q(-1, 1000), 7, false, false);
      knobCase("a knob, a box 1e-12 above the circle", nt, O, 2, R, r, z0, H, g12, 0, false, false); knobCase("a knob, a box 1e-12 below the circle", nt, O, 2, R, r, z0, H, m12, 0, false, false); knobCase("a knob, a box 1e-15 above the circle", nt, O, 2, R, r, z0, H, g15, 0, false, false); }
    nearReport("29c known", nt); CHECK(nt.notBuilt == 0); if (all) CHECK(nt.gained >= 3);
    NearTally rt; const int TR[4][3] = {{3, 4, 5}, {5, 12, 13}, {8, 15, 17}, {7, 24, 25}};
    for (int it = 0; it < (all ? 3 : 0); ++it) { const int* T = TR[ri(0, 3)]; const bool wide = ri(0, 1) == 1; const Q k = q(ri(2, 9), 4 * T[2]); const Q Rr = k * q(T[2]), rr = k * q(wide ? T[1] : T[0]), zz = k * q(wide ? T[0] : T[1]);
      const V3 c = v3(q(ri(-5, 5), 7), q(ri(-5, 5), 7), q(ri(-5, 5), 7)); const Q g = g9 * q(ri(0, 1) ? 1 : -1) * q(ri(4, 12), 4);
      char nm[96]; std::snprintf(nm, sizeof nm, "random knob %d (R %.3g, r %.3g, gap %.2e)", it, Rr.toDouble(), rr.toDouble(), g.toDouble()); knobCase(nm, rt, c, 2, Rr, rr, zz, Rr * q(2), g, 0, false, false); }
    if (all) { nearReport("29c random", rt); CHECK(rt.t.right > 0); }
    std::printf("  29c: a search gave up and the three surfaces were proved to have no common point %d times\n", st.apart); CHECK(st.apart > 0); }
  { // ---- 29d
    NearTally nt; const V3 dz = EZ, dx = EX * q(-1), dt = v3(q(2, 3), q(-2, 3), q(1, 3));
    ballCase("a ball 1e-9 beside a ball", nt, 1, false, dt, q(1), q(3, 4), g9, 7, false, all);
    ballCase("a ball 1e-12 beside a box", nt, 0, false, dz, q(1), q(1), g12, 7, false, false);
    ballCase("a ball 1e-12 through the wall of a box", nt, 0, false, dz, q(1), q(1), m12, 0, false, false);
    ballCase("a ball that touches a wall", nt, 0, false, dz, q(1), q(1), q(0), 0, false, false);
    if (all) { ballCase("a ball 1e-9 in a ball", nt, 1, true, dt, q(1), q(5, 2), g9, 0); ballCase("a ball 1e-9 beside a rod", nt, 2, false, dx, q(1), q(3, 4), g9, 0); ballCase("a ball 1e-9 in a rod", nt, 2, true, dx, q(1), q(5, 2), g9, 0, false, false);
      ballCase("a ball 1e-12 beside a ball", nt, 1, false, dt, q(1), q(3, 4), g12, 0, false, false); ballCase("a ball 1e-9 through a ball", nt, 1, false, dt, q(1), q(3, 4), m9, 0, false, false);
      ballCase("a ball 1e-3 beside a box", nt, 0, false, dz, q(1), q(1), q(1, 1000), 7, false, false); ballCase("a ball 1e-3 through the wall of a box", nt, 0, false, dz, q(1), q(1), q(-1, 1000), 7, false, false); ballCase("a ball 1e-12 in a box", nt, 0, true, dz, q(1), q(1), g12, 7, false, false);
      ballCase("a ball that touches a ball", nt, 1, false, dt, q(1), q(3, 4), q(0), 0, false, false); }  // (a ball that touches a rod: refused too, after 10 minutes of searching - left out)
    nearReport("29d known", nt); if (all) CHECK(nt.gained >= 3);
    NearTally rt; const V3 dirs[5] = {EX, EY * q(-1), EZ, v3(q(1, 3), q(2, 3), q(2, 3)), v3(q(-2, 3), q(1, 3), q(2, 3))};
    for (int it = 0; it < (all ? 4 : 1); ++it) { const int kind = it % 3; const bool inside = ri(0, 1) == 1; const Q R = q(ri(2, 9), 4), R2 = inside ? R + q(ri(2, 9), 4) : q(ri(2, 9), 4); const Q g = (kind == 0 ? g12 : g9) * q(ri(4, 12), 4);
      const V3 dir = kind == 1 ? dirs[ri(0, 4)] : dirs[ri(0, 2)];
      char nm[96]; std::snprintf(nm, sizeof nm, "random ball %d (%s a %s, gap %.2e)", it, inside ? "in" : "beside", kind == 0 ? "box" : kind == 1 ? "ball" : "rod", g.toDouble()); ballCase(nm, rt, kind, inside, dir, R, R2, g, 0, false, false); }
    nearReport("29d random", rt); CHECK(rt.t.right > 0);
    std::printf("  29d: a search for the curve of two surfaces gave up and the two were proved to have no common point %d times\n", st.pair); CHECK(st.pair > 0);
    // the union of two solids apart is one TbSolid of two shells: every point asked of it and of the two formulas
    { const TbSolid U2 = tbBoolean(tbBall(O, q(1)), box(q(-3), q(-3), q(1) + g12, q(3), q(3), q(4)), Op::Union); CHECK(tbCounts(U2).faces == 7);
      const double lo[3] = {-3.3, -3.3, -1.3}, hi[3] = {3.3, 3.3, 4.3};
      grid("a ball and a box 1e-12 apart, united", U2, lo, hi, 6, [](double x, double y, double z) { const double b = std::max(std::max(std::fabs(x), std::fabs(y)) - 3, std::max(1 - z, z - 4)); return std::min(std::sqrt(x * x + y * y + z * z) - 1, b); }, all ? 1 : 3); } }
  { // ---- 29e
    NearTally nt; const Q t11 = q(1, 100000000000LL);
    edgeCase("a block's edge 5e-12 off a cylinder, outside", nt, 3, 4, false, g12, t11, NEAR_MUST_EDGE);
    edgeCase("a block's edge 5e-12 off a cylinder, inside", nt, 3, 4, true, g12, t11, NEAR_MUST_EDGE);
    edgeCase("a block's edge 5e-12 through a cylinder", nt, 3, 4, false, m12, t11, 0, false, false);
    edgeCase("a block's edge that ends on the cylinder's surface", nt, 3, 4, false, q(0), t11, 0, false, false);  // (at o, 7 below the cylinder itself: the two solids are apart)
    if (all) { edgeCase("a block's edge 5e-9 off a cylinder, outside", nt, 3, 4, false, g9, t11, 0); edgeCase("a block's edge 5e-15 off a cylinder, outside", nt, 3, 4, false, g15, t11, 0);
      // (boolean() of mixed.hpp is asked here again. Its result was right all along and volume() was not: 8.00000033096 for a
      //  common part that is 8 less a sliver below 5e-17 - the arc on the long ellipse of the leaning plane, counted from
      //  the ellipse's centre 4e11 away. Put right 2026-12-13: tests_ops, docs/DECISIONS.md.)
      edgeCase("a block's edge 5e-9 through a cylinder, inside", nt, 3, 4, true, m9, t11, 0, false, false); }
    nearReport("29e known", nt);
    NearTally rt; const int PT[4][2] = {{3, 4}, {4, 3}, {-3, 4}, {4, -3}};
    for (int it = 0; it < (all ? 6 : 2); ++it) { const int* P = PT[ri(0, 3)]; const Q e = NEAR_GAPS[ri(0, 1)] * q(ri(4, 12), 4), t = q(ri(1, 9), 1) * q(1, ri(0, 1) ? 100000000000LL : 10000000000LL);
      char nm[96]; std::snprintf(nm, sizeof nm, "random edge %d (%d %d, e %.2e, t %.1e)", it, P[0], P[1], e.toDouble(), t.toDouble()); edgeCase(nm, rt, P[0], P[1], it % 2 == 1, e, t, 0, false, all); }
    nearReport("29e random", rt);
    std::printf("  29e: a search gave up and the line of two planes was proved to meet the third only where no edge is %d times\n", st.line); CHECK(st.line > 0); }
  std::printf("  (%.1f s)\n", now() - t0);
}

// ---- faces whose edges cross sides of the patches of their surface: the sides say one thing everywhere, and every
// ring that crosses none has the face on the side they say (tbCheck: tb_detail::sidesAgree, innerRings; 2026-12-19) ----
// The solids are made by the kernel (a cylinder with grooves round it and notches in its wall; a ring cut by boxes),
// and the rings of the faces of the curved surface are then given to faces - rightly or wrongly. The edges, their
// sides and the volume are the same either way. The referee for a way to give them is made from the numbers the
// solid was built from (which circle bounds which band, which notch lies in which band), not from the kernel.
struct CurvedRings { TbSolid T; size_t f = 0; std::vector<std::vector<size_t>> rings; std::vector<P3> at; std::vector<bool> closed; };
// all faces of the surface `surf` made ONE face (the first of them), its rings, and the mean of the points of every ring
static CurvedRings curvedRings(const TbSolid& T0, int surf) {
  CurvedRings c; c.T = T0; bool first = true; std::vector<TbFace> keep;
  for (const TbFace& F : T0.faces) { if (F.surf != surf) { keep.push_back(F); continue; } if (first) { c.f = keep.size(); keep.push_back(F); first = false; } else keep[c.f].uses.insert(keep[c.f].uses.end(), F.uses.begin(), F.uses.end()); }
  c.T.faces = keep; const TbFace& F = c.T.faces[c.f]; c.rings = tb_detail::ringsOfFace(c.T, F); tb_detail::Ctx C(c.T);
  for (const auto& ring : c.rings) { P3 m{0, 0, 0}; int n = 0; bool cl = false;
    for (size_t k : ring) { const TbEdge& e = c.T.edges[(size_t)F.uses[k].edge]; const TbPair& pr = C.pair(e.si, e.sj); cl = e.closed;
      for (const TbStep& st : e.steps) { const tb_detail::PatchD D(c.T.surfaces[(size_t)e.si][(size_t)pr.pa[(size_t)st.a]]);
        for (const auto& sm : tb_detail::arcSamples(pr.I.pairs[(size_t)st.a][(size_t)st.b], C.A(e.si, e.sj, st.a, st.b), st.n0, st.n1)) { double X[3]; D.eval(sm[0], sm[1], X); for (int x = 0; x < 3; ++x) m[x] += X[x]; ++n; } } }
    for (int x = 0; x < 3; ++x) m[x] /= std::max(1, n); c.at.push_back(m); c.closed.push_back(cl); }
  return c;
}
// the ring r given to the face number g[r] (the faces in the order of their numbers; the first takes the place of the one face)
static TbSolid regroupCurved(const CurvedRings& c, const std::vector<int>& g) {
  TbSolid T = c.T; const TbFace all = c.T.faces[c.f]; std::map<int, TbFace> by;
  for (size_t r = 0; r < c.rings.size(); ++r) { TbFace& G = by[g[r]]; G.surf = all.surf; G.sign = all.sign; for (size_t k : c.rings[r]) G.uses.push_back(all.uses[k]); }
  bool first = true; for (auto& kv : by) { if (first) T.faces[c.f] = kv.second; else T.faces.push_back(kv.second); first = false; }
  return T;
}
static std::string curvedWhy(const TbSolid& T, bool side, bool ring) {
  const bool s0 = tbSideProof(), r0 = tbRingProof(); tbSideProof() = side; tbRingProof() = ring; std::string w;
  try { tbCheck(T); } catch (const BoolError& e) { w = e.stage == "internal" ? std::string("INTERNAL ") + e.what() : e.what(); } catch (const std::exception& e) { w = std::string("INTERNAL ") + e.what(); }
  tbSideProof() = s0; tbRingProof() = r0; return w;
}
static bool refusedRightly(const std::string& w) { return !w.empty() && w.find("INTERNAL") == std::string::npos; }
// A cylinder of radius 2 round the z axis from zs.front() to zs.back(), with a groove (down to the radius 3/2) between
// zs[1] and zs[2], zs[3] and zs[4], ...: its wall is the bands [zs[0], zs[1]], [zs[2], zs[3]], ... And notches: the
// box [1, 3] x [y0, y1] x [z0, z1] (sx > 0; its mirror image in x otherwise) taken out of the wall, |y| <= 3/2.
struct WallNotch { int sx; Q y0, y1, z0, z1; };
struct WallCase { std::vector<Q> zs; std::vector<WallNotch> ns; };
static TbSolid wallSolid(const WallCase& c) {
  TbSolid R = tbCylinder(O, 2, q(2), c.zs.front(), c.zs.back());
  for (size_t k = 1; k + 1 < c.zs.size(); k += 2) R = tbBoolean(R, tbBoolean(box(q(-4), q(-4), c.zs[k], q(4), q(4), c.zs[k + 1]), tbCylinder(O, 2, q(3, 2), c.zs[k] - q(1, 3), c.zs[k + 1] + q(1, 3), 20 + (int)k), Op::Difference), Op::Difference);
  for (const WallNotch& n : c.ns) R = tbBoolean(R, box(n.sx > 0 ? q(1) : q(-3), n.y0, n.z0, n.sx > 0 ? q(3) : q(-1), n.y1, n.z1), Op::Difference);
  return R;
}
static double wallVolume(const WallCase& c) {
  auto F = [](double y) { return 0.5 * y * std::sqrt(4 - y * y) + 2 * std::asin(y / 2) - y; };
  double v = 4 * PI * (c.zs.back() - c.zs.front()).toDouble();
  for (size_t k = 1; k + 1 < c.zs.size(); k += 2) v -= PI * (4 - 2.25) * (c.zs[k + 1] - c.zs[k]).toDouble();
  for (const WallNotch& n : c.ns) v -= (n.z1 - n.z0).toDouble() * (F(n.y1.toDouble()) - F(n.y0.toDouble()));
  return v;
}
// what every ring of the wall is, from where it lies: the circle number k (at zs[k]), or the notch number -1 - k
static bool wallNames(const WallCase& c, const CurvedRings& cr, std::vector<int>& name) {
  name.assign(cr.rings.size(), 1000); std::set<int> seen;
  for (size_t r = 0; r < cr.rings.size(); ++r) { const P3& m = cr.at[r];
    if (cr.closed[r] && cr.rings[r].size() == 1) {  // (a whole circle: one closed edge; the mean of its samples is at its height, not on the axis - the samples are not spread evenly)
      for (size_t k = 0; k < c.zs.size(); ++k) if (std::fabs(m[2] - c.zs[k].toDouble()) < 1e-6) name[r] = (int)k; }
    else for (size_t k = 0; k < c.ns.size(); ++k) { const WallNotch& n = c.ns[k]; if ((m[0] > 0) == (n.sx > 0) && m[1] > n.y0.toDouble() && m[1] < n.y1.toDouble() && m[2] > n.z0.toDouble() && m[2] < n.z1.toDouble()) name[r] = -1 - (int)k; }
    if (name[r] == 1000 || !seen.insert(name[r]).second) { if (std::getenv("TB_RINGS_DBG")) std::printf("      ring %zu: %zu edges, closed %d, at %.6f %.6f %.6f: name %d\n", r, cr.rings[r].size(), (int)cr.closed[r], m[0], m[1], m[2], name[r]); return false; } }
  return seen.size() == c.zs.size() + c.ns.size();
}
// the referee: every face is whole bands (the circle 2k with the circle 2k + 1), each notch with the band it lies in
static bool wallRight(const WallCase& c, const std::vector<int>& name, const std::vector<int>& g) {
  std::map<int, int> faceOfCircle; for (size_t r = 0; r < name.size(); ++r) if (name[r] >= 0) faceOfCircle[name[r]] = g[r];
  for (size_t k = 0; k + 1 < c.zs.size(); k += 2) if (faceOfCircle[(int)k] != faceOfCircle[(int)k + 1]) return false;
  for (size_t r = 0; r < name.size(); ++r) if (name[r] < 0) { const WallNotch& n = c.ns[(size_t)(-1 - name[r])]; int band = -1; for (size_t k = 0; k + 1 < c.zs.size(); k += 2) if (c.zs[k] < n.z0 && n.z1 < c.zs[k + 1]) band = (int)k; if (band < 0 || faceOfCircle[band] != g[r]) return false; }
  return true;
}
static std::vector<int> wallGroups(const WallCase& c, const std::vector<int>& name) {  // every band a face of its own, each notch in its band
  std::vector<int> g(name.size(), 0);
  for (size_t r = 0; r < name.size(); ++r) { if (name[r] >= 0) { g[r] = name[r] / 2; continue; } const WallNotch& n = c.ns[(size_t)(-1 - name[r])]; for (size_t k = 0; k + 1 < c.zs.size(); k += 2) if (c.zs[k] < n.z0 && n.z1 < c.zs[k + 1]) g[r] = (int)k / 2; }
  return g;
}
// The ring of the radii 3 and 1 with boxes taken out that cut its tube through: box k = 0..3 lies along +x, +y, -x,
// -y, between the planes c - w and c + w across (|c| + w <= 17/10: one cut through the tube). The pieces of tube
// that are left: each between the far plane of one box and the near plane of the next one round the ring.
struct TubeCut { int dir; Q lo, hi; };
static TbSolid tubeSolid(const std::vector<TubeCut>& cuts) {
  TbSolid R = tbTorus(q(3), q(1));
  for (const TubeCut& t : cuts) { const bool x = t.dir % 2 == 0, plus = t.dir < 2; const Q a0 = plus ? q(1) : q(-5), a1 = plus ? q(5) : q(-1);
    R = tbBoolean(R, x ? box(a0, t.lo, q(-2), a1, t.hi, q(2)) : box(t.lo, a0, q(-2), t.hi, a1, q(2)), Op::Difference); }
  return R;
}
// every ring of the tube: (the angle round the z axis at which its plane meets the middle circle of the tube); the pieces from them
static bool tubePieces(const std::vector<TubeCut>& cuts, const CurvedRings& cr, std::vector<int>& piece) {
  struct End { double ang; int ring; bool opens; }; std::vector<End> ends; piece.assign(cr.rings.size(), -1); if (cr.rings.size() != 2 * cuts.size()) return false;
  for (size_t r = 0; r < cr.rings.size(); ++r) { const P3& m = cr.at[r]; int found = 0;
    for (const TubeCut& t : cuts) for (int side = 0; side < 2; ++side) { const bool x = t.dir % 2 == 0, plus = t.dir < 2; const double c = (side ? t.hi : t.lo).toDouble(), across = x ? m[1] : m[0], along = x ? m[0] : m[1];
      if (std::fabs(across - c) > 1e-6 || (along > 0) != plus) continue; ++found;
      // (going round counter-clockwise: along +x the plane y = hi is where a piece of tube starts; along +y the plane x = lo; along -x the plane y = lo; along -y the plane x = hi)
      const bool opens = t.dir == 0 ? side == 1 : t.dir == 1 ? side == 0 : t.dir == 2 ? side == 0 : side == 1;
      ends.push_back(End{std::atan2(m[1], m[0]), (int)r, opens}); }
    if (found != 1) return false; }
  std::sort(ends.begin(), ends.end(), [](const End& a, const End& b) { return a.ang < b.ang; });
  size_t first = 0; while (first < ends.size() && !ends[first].opens) ++first; if (first == ends.size()) return false;
  for (size_t k = 0; k < ends.size(); k += 2) { const End &a = ends[(first + k) % ends.size()], &b = ends[(first + k + 1) % ends.size()]; if (!a.opens || b.opens) return false; piece[(size_t)a.ring] = piece[(size_t)b.ring] = (int)(k / 2); }
  return true;
}
static void testCurvedRings() {
  std::printf("[faces whose edges cross sides of their patches: the sides say one thing everywhere, every other ring on the side they say (the rings given to faces rightly and wrongly)]\n"); const double t0 = now();
  // (These are the two questions of 2026-12-18, asked where a face may be SEVERAL parts of its surface - "as the kernel
  //  holds it: both bands one face" was right then, and the referees below say so. They are asked as they were: the
  //  operations without their last step, the check without the question for one part. What that step and that
  //  question add - with these same solids, and a referee that wants one band, one face - is testRegions below.)
  const NoSplit asItWas(false, false);
  auto Rq = [](long long a, long long b = 1) { return q(a, b); };
  // ---- known ----
  { // (1) a cylinder with one groove and a notch in the lower band
    const WallCase c{{Rq(0), Rq(3), Rq(4), Rq(6)}, {{1, Rq(1), Rq(7, 5), Rq(1), Rq(2)}}}; const TbSolid R = wallSolid(c); int wall = -1; for (const TbFace& F : R.faces) if (R.surfaces[(size_t)F.surf].size() > 1 && tb_detail::ringsOfFace(R, F).size() >= 5) wall = F.surf;
    CHECK(wall >= 0); CHECK(near(vol(R), wallVolume(c))); const CurvedRings cr = curvedRings(R, wall); std::vector<int> name; CHECK(wallNames(c, cr, name)); CHECK(cr.rings.size() == 5);
    const long long a0 = tbSideAsked()[0], i0 = tbSideAsked()[2]; CHECK(curvedWhy(cr.T, true, true).empty()); CHECK(tbSideAsked()[0] > a0 && tbSideAsked()[2] > i0);  // (as the kernel holds it: both bands one face)
    const std::vector<int> g = wallGroups(c, name); CHECK(wallRight(c, name, g)); const TbSolid T = regroupCurved(cr, g); CHECK(curvedWhy(T, true, true).empty()); CHECK(T.faces.size() == cr.T.faces.size() + 1); CHECK(near(vol(T), wallVolume(c)));
    std::vector<int> w = g, own = g, mixed = g; for (size_t r = 0; r < name.size(); ++r) { if (name[r] < 0) { w[r] = 1; own[r] = 2; } if (name[r] == 1) mixed[r] = 1; if (name[r] == 2) mixed[r] = 0; }
    const TbSolid W = regroupCurved(cr, w); const std::string now1 = curvedWhy(W, true, true), noRing = curvedWhy(W, true, false), noSide = curvedWhy(W, false, true);
    CHECK(!wallRight(c, name, w)); CHECK(refusedRightly(now1)); CHECK(noRing.empty()); CHECK(refusedRightly(noSide)); CHECK(near(vol(W), wallVolume(c)));  // (the volume does not see it; without the question about the rings it passes)
    std::printf("  a cylinder with a groove and a notch: the notch given to the other band: %.150s\n      (without the question: %s)\n", now1.empty() ? "PASSES" : now1.c_str(), noRing.empty() ? "passes" : noRing.substr(0, 100).c_str());
    CHECK(!wallRight(c, name, own)); CHECK(refusedRightly(curvedWhy(regroupCurved(cr, own), true, true))); CHECK(!wallRight(c, name, mixed)); CHECK(refusedRightly(curvedWhy(regroupCurved(cr, mixed), true, true))); }
  { // (2) a band and an island of the wall in one face (the cylinder cut down to a slab and a box): a ring that crosses no side with the face INSIDE it
    const TbSolid A = tbCylinder(O, 2, q(2), q(0), q(6)), K = tbBoolean(box(q(-4), q(-4), q(0), q(4), q(4), q(1)), box(q(1), q(1), q(3), q(3), q(7, 5), q(4)), Op::Union), R = tbBoolean(A, K, Op::Intersection);
    int wall = -1; size_t most = 0; for (const TbFace& F : R.faces) if (R.surfaces[(size_t)F.surf].size() > 1) { wall = F.surf; most = std::max(most, tb_detail::ringsOfFace(R, F).size()); }
    CHECK(wall >= 0 && most == 3); const CurvedRings cr = curvedRings(R, wall); CHECK(cr.rings.size() == 3); const long long i0 = tbSideAsked()[2]; CHECK(curvedWhy(cr.T, true, true).empty()); CHECK(tbSideAsked()[2] > i0);
    std::vector<int> g(3, 0); for (size_t r = 0; r < 3; ++r) if (!cr.closed[r]) g[r] = 1; CHECK(curvedWhy(regroupCurved(cr, g), true, true).empty());  // (the island a face of its own: right too)
    std::printf("  a band and an island of a cylinder's wall in one face: passes, and with the island a face of its own\n"); }
  { // (3) most of a ring: the two ends of its tube each a face of its own - one circle round the tube bounds no part of a torus
    const std::vector<TubeCut> cuts{{0, Rq(-1, 2), Rq(1, 2)}}; const TbSolid R = tubeSolid(cuts); const CurvedRings cr = curvedRings(R, 0); std::vector<int> piece; CHECK(tubePieces(cuts, cr, piece)); CHECK(cr.rings.size() == 2);
    CHECK(curvedWhy(cr.T, true, true).empty()); const TbSolid W = regroupCurved(cr, {0, 1}); const std::string now1 = curvedWhy(W, true, true), noSide = curvedWhy(W, false, true);
    CHECK(refusedRightly(now1)); CHECK(noSide.empty()); double vw = -1; try { vw = vol(W); } catch (const std::exception&) {}
    std::printf("      (the volume the wrong faces give: %.6f, the right ones: %.6f - the volume does not tell a face that is no part of its surface as it does on a cylinder)\n", vw, vol(R));
    std::printf("  most of a ring, each end of its tube a face of its own: %.150s\n      (without the question: %s)\n", now1.empty() ? "PASSES" : now1.c_str(), noSide.empty() ? "passes" : noSide.substr(0, 100).c_str());
    // half a ring: refused before too (the two faces lie in one another, by the way the sides were read)
    const std::vector<TubeCut> half{{3, Rq(-17, 10), Rq(17, 10)}}; const TbSolid H = tubeSolid(half); const CurvedRings ch = curvedRings(H, 0); CHECK(ch.rings.size() == 2); CHECK(curvedWhy(ch.T, true, true).empty()); CHECK(refusedRightly(curvedWhy(regroupCurved(ch, {0, 1}), true, true))); }
  // ---- degenerate: where the lines are hard to draw, and rings next to seams ----
  { struct Case { const char* name; WallCase c; };
    const std::vector<Case> cases = {
      {"a notch 1/1024 from a seam", {{Rq(0), Rq(3), Rq(4), Rq(6)}, {{1, Rq(1, 1024), Rq(1, 2), Rq(1), Rq(2)}}}},
      {"a notch of 1/1024", {{Rq(0), Rq(3), Rq(4), Rq(6)}, {{1, Rq(1), Rq(1025, 1024), Rq(1), Rq(1025, 1024)}}}},
      {"a notch 1/1024 below the groove", {{Rq(0), Rq(3), Rq(4), Rq(6)}, {{-1, Rq(-1), Rq(-1, 2), Rq(1), Rq(3071, 1024)}}}},
      {"two notches one above the other, two side by side", {{Rq(0), Rq(3), Rq(4), Rq(7)}, {{1, Rq(1, 2), Rq(1), Rq(1, 2), Rq(1)}, {1, Rq(1, 2), Rq(1), Rq(3, 2), Rq(2)}, {1, Rq(5, 4), Rq(3, 2), Rq(3, 2), Rq(2)}, {-1, Rq(1, 2), Rq(1), Rq(5), Rq(6)}}}},
      {"a notch across a seam", {{Rq(0), Rq(3), Rq(4), Rq(6)}, {{1, Rq(-1, 3), Rq(1, 2), Rq(1), Rq(2)}}}},
      {"three bands, a notch in the middle one", {{Rq(0), Rq(1), Rq(2), Rq(4), Rq(5), Rq(6)}, {{-1, Rq(-1), Rq(1, 3), Rq(5, 2), Rq(7, 2)}}}},
    };
    for (const Case& cs : cases) { TbSolid R; try { R = wallSolid(cs.c); } catch (const BoolError& e) { CHECK(false); std::printf("  %s: not made: %.120s\n", cs.name, e.what()); continue; }
      const CurvedRings cr = curvedRings(R, 0); std::vector<int> name; if (!wallNames(cs.c, cr, name)) { CHECK(false); std::printf("  %s: the rings are not told\n", cs.name); continue; }
      const std::vector<int> g = wallGroups(cs.c, name); const long long l0 = tbSideAsked()[3]; const std::string right = curvedWhy(regroupCurved(cr, g), true, true); CHECK(right.empty()); CHECK(curvedWhy(cr.T, true, true).empty()); CHECK(near(vol(R), wallVolume(cs.c)));
      int wrong = 0, refusedNow = 0;
      for (size_t r = 0; r < name.size(); ++r) if (name[r] < 0) { std::vector<int> w = g; w[r] = g[r] == 0 ? 1 : 0; if (wallRight(cs.c, name, w)) continue; ++wrong; const std::string n = curvedWhy(regroupCurved(cr, w), true, true); if (refusedRightly(n)) ++refusedNow; else std::printf("    %s: a notch given to another band: %.120s\n", cs.name, n.empty() ? "PASSES" : n.c_str()); }
      CHECK(wrong > 0 && refusedNow == wrong);
      std::printf("  %s: %s (lines drawn %lld); each notch given to another band: %d of %d refused\n", cs.name, right.empty() ? "passes" : right.substr(0, 120).c_str(), tbSideAsked()[3] - l0, refusedNow, wrong); }
    // a cut of the ring 1/1024 from a seam of the torus (the plane y = 1/1024)
    const std::vector<TubeCut> cuts{{0, Rq(1, 1024), Rq(1, 2)}, {2, Rq(-1, 3), Rq(1, 3)}}; const TbSolid R = tubeSolid(cuts); const CurvedRings cr = curvedRings(R, 0); std::vector<int> piece;
    if (!tubePieces(cuts, cr, piece)) { CHECK(false); std::printf("  a ring cut 1/1024 from a seam: the rings are not told\n"); }
    else { CHECK(curvedWhy(cr.T, true, true).empty()); CHECK(curvedWhy(regroupCurved(cr, piece), true, true).empty()); int wrong = 0, refusedNow = 0;
      for (size_t r = 0; r < piece.size(); ++r) { std::vector<int> w = piece; w[r] = 1 - piece[r]; ++wrong; if (refusedRightly(curvedWhy(regroupCurved(cr, w), true, true))) ++refusedNow; }
      CHECK(refusedNow == wrong); std::printf("  a ring cut in two pieces, one cut 1/1024 from a seam: passes; an end of a piece given to the other piece: %d of %d refused\n", refusedNow, wrong); } }
  // ---- random: cylinders with grooves and notches, rings cut by boxes; the rings given to faces at random ----
  { std::mt19937 rng(20261219); auto rnd = [&](int lo, int hi) { return lo + (int)(rng() % (unsigned)(hi - lo + 1)); };
    int made = 0, rightN = 0, rightPass = 0, wrongN = 0, wrongRefused = 0, wrongPassedBefore = 0, notMade = 0; double worst = 0;
    const int nWall = std::max(6, RANDOM_N);
    for (int it = 0; it < nWall; ++it) { WallCase c; const int bands = rnd(1, 3); Q z = q(0);
      for (int b = 0; b < bands; ++b) { c.zs.push_back(z); const Q h = q(rnd(8, 16), 4); c.zs.push_back(z + h); z = z + h + q(rnd(2, 6), 4); }
      std::set<std::array<int, 3>> used; const int notches = rnd(1, 3);
      for (int k = 0; k < notches; ++k) { const int b = rnd(0, bands - 1), sx = rnd(0, 1) ? 1 : -1, slot = rnd(0, 2); if (!used.insert({b, sx, slot}).second) continue;
        const Q yl = slot == 0 ? q(-3, 2) : slot == 1 ? q(-3, 8) : q(1, 2), yh = slot == 0 ? q(-1, 2) : slot == 1 ? q(3, 8) : q(3, 2); const int a = rnd(0, 5), d = rnd(1, 8 - a);  // (the slot in eighths: [a, a + d] of 8; the middle slot holds the seam y = 0 or lies beside it)
        WallNotch n; n.sx = sx; n.y0 = yl + (yh - yl) * q(a, 8); n.y1 = yl + (yh - yl) * q(a + d, 8); if (n.y0.sign() == 0 || n.y1.sign() == 0) n.y1 = n.y1 + q(1, 64), n.y0 = n.y0 + q(1, 64);  // (no side of a notch in the plane of a seam)
        const Q b0 = c.zs[(size_t)(2 * b)], b1 = c.zs[(size_t)(2 * b + 1)]; const int za = rnd(1, 4), zd = rnd(1, 7 - za); n.z0 = b0 + (b1 - b0) * q(za, 8); n.z1 = b0 + (b1 - b0) * q(za + zd, 8); c.ns.push_back(n); }
      TbSolid R; try { R = wallSolid(c); } catch (const BoolError& e) { ++notMade; std::printf("    a cylinder not made: %.120s\n", e.what()); continue; }
      const CurvedRings cr = curvedRings(R, 0); std::vector<int> name; if (!wallNames(c, cr, name)) { ++notMade; std::printf("    a cylinder whose rings are not told (%zu rings for %zu circles and %zu notches)\n", cr.rings.size(), c.zs.size(), c.ns.size()); continue; }
      ++made; worst = std::max(worst, std::fabs(vol(R) - wallVolume(c)) / wallVolume(c));
      const std::vector<int> g = wallGroups(c, name); const int nG = (int)c.zs.size() / 2;
      for (int k = 0; k < 6; ++k) { std::vector<int> w = g;
        if (k == 1) std::fill(w.begin(), w.end(), 0);  // (as the kernel holds it)
        if (k >= 2) { const size_t r = (size_t)rnd(0, (int)w.size() - 1); w[r] = rnd(0, nG); if (k >= 4) { const size_t r2 = (size_t)rnd(0, (int)w.size() - 1); w[r2] = rnd(0, nG); } }  // (one or two rings to another face, or to a new one)
        if (k == 5 && nG > 1) for (int& x : w) if (x <= 1) x = 0;  // (and the first two bands one face)
        const bool right = wallRight(c, name, w); const std::string n = curvedWhy(regroupCurved(cr, w), true, true);
        if (right) { ++rightN; if (n.empty()) ++rightPass; else std::printf("    a right one refused: %.150s\n", n.c_str()); }
        else { ++wrongN; if (refusedRightly(n)) ++wrongRefused; else std::printf("    a wrong one: %.150s\n", n.empty() ? "PASSES" : n.c_str()); if (curvedWhy(regroupCurved(cr, w), false, false).empty()) ++wrongPassedBefore; } } }
    CHECK(made >= nWall / 2); CHECK(rightN > 0 && rightPass == rightN); CHECK(wrongN > 0 && wrongRefused == wrongN); CHECK(worst < 1e-9);
    std::printf("  random cylinders with grooves and notches: %d made (%d not), volume off the formula by at most %.1e; %d right ways to give the rings (all %d pass), %d wrong ways (%d refused; %d of them passed without the two questions)\n", made, notMade, worst, rightN, rightPass, wrongN, wrongRefused, wrongPassedBefore);
    int tubes = 0, tRight = 0, tRightPass = 0, tWrong = 0, tWrongRefused = 0, tBefore = 0; notMade = 0; const int nTube = std::max(3, RANDOM_N / 2);
    for (int it = 0; it < nTube; ++it) { std::vector<TubeCut> cuts; for (int dir = 0; dir < 4; ++dir) if (rnd(0, 1) || (dir == 3 && cuts.empty())) { const int a = rnd(-16, 10), d = rnd(2, 6); TubeCut t; t.dir = dir; t.lo = q(2 * a + 1, 20); t.hi = t.lo + q(d, 10); if (q(17, 10) < t.hi) t.hi = q(17, 10); cuts.push_back(t); }
      TbSolid R; try { R = tubeSolid(cuts); } catch (const BoolError& e) { ++notMade; std::printf("    a ring not made: %.120s\n", e.what()); continue; }
      const CurvedRings cr = curvedRings(R, 0); std::vector<int> piece; if (!tubePieces(cuts, cr, piece)) { ++notMade; std::printf("    a ring whose pieces are not told (%zu rings for %zu cuts)\n", cr.rings.size(), cuts.size()); continue; }
      ++tubes; const int nP = (int)cuts.size();
      for (int k = 0; k < 5; ++k) { std::vector<int> w = piece;
        if (k == 1) std::fill(w.begin(), w.end(), 0);
        if (k >= 2) { const size_t r = (size_t)rnd(0, (int)w.size() - 1); w[r] = rnd(0, nP); if (k == 4) for (int& x : w) if (x <= 1) x = 0; }
        bool right = true; { std::map<int, int> of; for (size_t r = 0; r < w.size(); ++r) { const auto itp = of.emplace(piece[r], w[r]).first; if (itp->second != w[r]) right = false; } }  // (the referee: the two ends of every piece in one face)
        const std::string n = curvedWhy(regroupCurved(cr, w), true, true);
        if (right) { ++tRight; if (n.empty()) ++tRightPass; else std::printf("    a right one refused: %.150s\n", n.c_str()); }
        else { ++tWrong; if (refusedRightly(n)) ++tWrongRefused; else std::printf("    a wrong one: %.150s\n", n.empty() ? "PASSES" : n.c_str()); if (curvedWhy(regroupCurved(cr, w), false, false).empty()) ++tBefore; } } }
    CHECK(tubes >= nTube / 2); CHECK(tRight > 0 && tRightPass == tRight); CHECK(tWrong > 0 && tWrongRefused == tWrong);
    std::printf("  random rings cut by boxes: %d made (%d not); %d right ways to give the ends of the pieces of tube (all %d pass), %d wrong ways (%d refused; %d of them passed without the two questions)\n", tubes, notMade, tRight, tRightPass, tWrong, tWrongRefused, tBefore); }
  std::printf("  faces asked about their sides %lld (refused %lld), faces with rings that cross no side %lld (lines drawn %lld, refused %lld)  (%.1f s)\n", tbSideAsked()[0], tbSideAsked()[1], tbSideAsked()[2], tbSideAsked()[3], tbSideAsked()[4], now() - t0);
}
// ---------------------------------------------------------------- the curve of two faces along a side of a patch
// (2026-12-19) A plane of one solid in the plane of a circle where patches of a surface of the other meet (the equator
// of a whole ball, the circles of a whole torus): the curve of the two surfaces runs along sides of patches. It was
// left out of the chains of the curve (arcsOf of tb.hpp), a face without edges was then "crossed by no curve" and was
// placed whole by one point: WRONG solids were returned (box z <= 0 and a ball: the "union" was the box alone, the
// "intersection" the whole ball). The identities |A u B| + |A n B| = |A| + |B| hold for those wrong answers, so the
// judges here are closed formulas and points asked of the two solids and of the result (tbPointInSolid).
// GEONEL_TB_NOSEAMRUN=1 gives the behaviour as it was: this test then fails (run by hand; the numbers are in DECISIONS).
static NurbsCurve halfEllipse(const Q& a, const Q& c) {  // in the plane y = 0, from (0, 0, -c) to (0, 0, c)
  const long long X[5] = {0, 1, 1, 1, 0}, Z[5] = {-1, -1, 0, 1, 1}, W[5] = {1, 1, 2, 2, 4};
  std::vector<V3> p; std::vector<Q> w; for (int i = 0; i < 5; ++i) { p.push_back(v3(a * q(X[i]), q(0), c * q(Z[i]))); w.push_back(q(W[i])); }
  std::vector<Q> k; for (int x : {0, 0, 0, 1, 1, 2, 2, 2}) k.push_back(q(x));
  return NurbsCurve::make(2, k, p, w);
}
static TbSolid wholeOf(const NurbsCurve& profile) {  // a solid of revolution of a profile from the z axis to the z axis: one face without edges
  TbSpec sp; sp.surfaces.push_back(revolve(profile, v3(q(0), q(0), q(0)), EZ).patches()); sp.faces = {{0, signFrom(sp.surfaces[0], {0, 0, 0})}}; return tbBuild(sp);
}
// (a barrel whose profile is a spline with a knot at z = 0: its two rows of patches are NOT one analytic surface - the seam cannot be moved)
static TbSolid tbBarrel() { return wholeOf(NurbsCurve::make(2, {q(0), q(0), q(0), q(1), q(2), q(2), q(2)}, {v3(q(0), q(0), q(-1)), v3(q(1), q(0), q(-1)), v3(q(1), q(0), q(1)), v3(q(0), q(0), q(1))})); }
struct SeamRunTally { int solved = 0, refusedN = 0, points = 0, told = 0, wrongPts = 0, wrongVol = 0; double worst = 0, sec = 0, secPts = 0; std::map<std::string, int> why; };
// n points (half in the box lo..hi, a quarter each just under and just over the plane z = zc - where a wrong half shows): the result is the operation at every one
static void seamPoints(SeamRunTally& t, const TbSolid& A, const TbSolid& B, const TbSolid& R, Op op, const double lo[3], const double hi[3], int n, std::mt19937& rng, const char* what) {
  const double t0 = now();
  for (int i = 0; i < n; ++i) { Q c[3]; for (int k = 0; k < 3; ++k) c[k] = Q::fromDouble(lo[k]) + (Q::fromDouble(hi[k]) - Q::fromDouble(lo[k])) * q((long long)(rng() % 4095u) + 1, 4096);
    ++t.points;
    try { const V3 pt = v3(c[0], c[1], c[2]); const int a = tbPointInSolid(A, pt), b = tbPointInSolid(B, pt), r = R.faces.empty() ? 0 : tbPointInSolid(R, pt); ++t.told;
      const int want = op == Op::Union ? (a | b) : op == Op::Intersection ? (a & b) : (a & (1 - b)); CHECK(r == want);
      if (r != want) { ++t.wrongPts; std::printf("    %s, operation %d: the point (%.6f, %.6f, %.6f) is %s the result (in the first %d, in the second %d)%c", what, (int)op, c[0].toDouble(), c[1].toDouble(), c[2].toDouble(), r ? "in" : "not in", a, b, 10); } }
    catch (const BoolError& e) { if (e.stage == "internal") { CHECK(false); std::printf("    %s: a point: %s%c", what, e.what(), 10); } } }
  t.secPts += now() - t0;
}
// the three operations against the three volumes `e` (and against points); must: a refusal is a failure
static int seamRunCase(const char* what, SeamRunTally& t, const TbSolid& A, const TbSolid& B, const double e[3], const double lo[3], const double hi[3], int nPts, std::mt19937& rng, bool must) {
  const Op ops[3] = {Op::Union, Op::Intersection, Op::Difference}; int solved = 0; const double scale = std::max(1.0, std::max(vol(A), vol(B)));
  for (int k = 0; k < 3; ++k) { const double t0 = now();
    try { const TbSolid R = tbBoolean(A, B, ops[k]); t.sec += now() - t0; const double v = vol(R), d = std::fabs(v - e[k]) / scale; t.worst = std::max(t.worst, d); ++t.solved; ++solved;
      CHECK(d < 1e-9); if (!(d < 1e-9)) { ++t.wrongVol; std::printf("    %s, operation %d: %.12g, should be %.12g%c", what, k, v, e[k], 10); }
      seamPoints(t, A, B, R, ops[k], lo, hi, nPts, rng, what); }
    catch (const BoolError& er) { t.sec += now() - t0; const bool ok = !must && (er.stage == "unsupported" || er.stage == "input"); CHECK(ok); if (!ok) std::printf("    %s, operation %d: %s%c", what, k, er.what(), 10);
      ++t.refusedN; ++t.why[seamWhy(er.what())]; } }
  return solved;
}
static void seamRunReport(const char* name, const SeamRunTally& t) {
  std::printf("  %-44s %d operations solved (the worst difference to the formula %.1e), %d refused; %d of %d points told, %d wrong  (%.1f s the operations, %.1f s the points)%c", name, t.solved, t.worst, t.refusedN, t.told, t.points, t.wrongPts, t.sec, t.secPts, 10);
  for (const auto& kv : t.why) std::printf("      refused x%d: %s%c", kv.second, kv.first.c_str(), 10);
  std::fflush(stdout);
}
static void testSeamRuns() {
  std::printf("[the curve of two faces along a side of a patch: the plane of a face in the plane of the equator of a whole ball, of a circle of a whole torus]\n");
  std::mt19937 rng(20261219); auto ri = [&](int lo, int hi) { return (int)(rng() % (unsigned)(hi - lo + 1)) + lo; };
  const Q h = q(1, 2); const double vb = 4.0 / 3 * PI * 0.125, vr = 2 * PI * PI * 0.0625;
  const TbSolid ball = tbBall(v3(q(0), q(0), q(0)), h), ring = tbTorus(q(1), q(1, 4)), under = box(q(-2), q(-2), q(-1), q(2), q(2), q(0));
  const double lb[3] = {-0.6, -0.6, -0.6}, hb[3] = {0.6, 0.6, 0.6}, lr[3] = {-1.4, -1.4, -0.4}, hr[3] = {1.4, 1.4, 0.4};
  { // ---- (1) known answers: the two placements that gave wrong solids, by their formulas, and what must be on the result
    SeamRunTally t;
    { const double e[3] = {16 + vb / 2, vb / 2, 16 - vb / 2}; CHECK(seamRunCase("box to z = 0, ball", t, under, ball, e, lb, hb, 24, rng, true) == 3); }
    { const double e[3] = {16 + vb / 2, vb / 2, vb / 2}; CHECK(seamRunCase("ball, box to z = 0", t, ball, under, e, lb, hb, 24, rng, true) == 3); }
    { const double e[3] = {16 + vr / 2, vr / 2, 16 - vr / 2}; CHECK(seamRunCase("box to z = 0, torus", t, under, ring, e, lr, hr, 24, rng, true) == 3); }
    { const double e[3] = {16 + vr / 2, vr / 2, vr / 2}; CHECK(seamRunCase("torus, box to z = 0", t, ring, under, e, lr, hr, 24, rng, true) == 3); }
    try { const TbSolid R = tbBoolean(under, ball, Op::Intersection); CHECK(R.faces.size() == 2); tbCheck(R);  // (half a ball: a part of the sphere and a disc, one circle)
      size_t closed = 0; for (const TbEdge& e : R.edges) if (e.closed) ++closed; CHECK(closed == R.edges.size() && !R.edges.empty());
      const TbSolid U = tbBoolean(under, ball, Op::Union); CHECK(U.faces.size() == 7); } catch (const BoolError& e) { CHECK(false); std::printf("    half a ball: %s%c", e.what(), 10); }
    // (the refusal alone - GEONEL_TB_NOSEAMAWAY: what is returned where the surface cannot be given other patches)
    envSet("GEONEL_TB_NOSEAMAWAY", "1");
    for (const TbSolid* S : {&ball, &ring}) for (const Op op : {Op::Union, Op::Intersection, Op::Difference}) {
      try { tbBoolean(under, *S, op); CHECK(false); std::printf("    without other patches: not refused%c", 10); }
      catch (const BoolError& e) { const bool ok = e.stage == "unsupported" && std::string(e.what()).find(tb_detail::tbSeamRefusal()) != std::string::npos; CHECK(ok); if (!ok) std::printf("    without other patches: %s: %s%c", e.stage.c_str(), e.what(), 10); } }
    envSet("GEONEL_TB_NOSEAMAWAY", nullptr);
    seamRunReport("known answers (ball, torus; both orders)", t);
  }
  { // ---- (2) degenerate placements: right, or refused - never another volume
    SeamRunTally t; const V3 O0 = v3(q(0), q(0), q(0));
    for (int sgn = -1; sgn <= 1; sgn += 2) { const double z = sgn * 0.01, cap = PI * (0.5 + z) * (0.5 + z) * (3 * 0.5 - (0.5 + z)) / 3;  // (just beside the equator: the curve is inside the patches)
      const double e[3] = {4 * 4 * (1 + z) + vb - cap, cap, 4 * 4 * (1 + z) - cap}; CHECK(seamRunCase("box to z = +-1/100, ball", t, box(q(-2), q(-2), q(-1), q(2), q(2), q(sgn, 100)), ball, e, lb, hb, 8, rng, true) == 3); }
    { const double e[3] = {16 + vr / 2, vr / 2, 16 - vr / 2}; seamRunCase("box to x = 0, torus (circles of the tube)", t, box(q(-2), q(-2), q(-1), q(0), q(2), q(1)), ring, e, lr, hr, 12, rng, false); }
    { const double e[3] = {4 + vr / 4, vr / 4, 4 - vr / 4}; seamRunCase("box to x = 0 and to z = 0, torus (both ways at once)", t, box(q(-2), q(-2), q(-1), q(0), q(2), q(0)), ring, e, lr, hr, 12, rng, false); }
    { const double e[3] = {16 + vb / 2, vb / 2, 16 - vb / 2}; seamRunCase("box to x = 0, ball (meridians, the poles)", t, box(q(-2), q(-2), q(-2), q(0), q(2), q(2)), ball, e, lb, hb, 12, rng, false); }
    { const double e[3] = {8 + vb / 4, vb / 4, 8 - vb / 4}; seamRunCase("box to x = 0 and to z = 0, ball", t, box(q(-2), q(-2), q(-1), q(0), q(2), q(0)), ball, e, lb, hb, 12, rng, false); }
    { const double cap = PI * 0.25 * 0.25 * (1.5 - 0.25) / 3, e[3] = {4 + vb / 2 - cap / 2, cap / 2, 4 - cap / 2};  // (the plane x = 1/4 cuts the ball inside its patches, the plane z = 0 along the equator: a face with edges and the curve along a side)
      seamRunCase("box from x = 1/4 and to z = 0, ball", t, box(q(1, 4), q(-2), q(-1), q(5, 4), q(2), q(0)), ball, e, lb, hb, 12, rng, false); }
    { const double e[3] = {PI + vb / 2, vb / 2, PI - vb / 2}; seamRunCase("cylinder to z = 0, ball", t, tbCylinder(O0, 2, q(1), q(-1), q(0)), ball, e, lb, hb, 12, rng, false); }
    { const double e[3] = {32 + PI / 6, PI / 6, 32 - PI / 6}; const double le[3] = {-0.6, -0.6, -1.1}, he[3] = {0.6, 0.6, 1.1};  // (an ellipsoid of revolution: a free-form surface here; its rows of patches are one analytic surface)
      CHECK(seamRunCase("box to z = 0, ellipsoid", t, box(q(-2), q(-2), q(-2), q(2), q(2), q(0)), wholeOf(halfEllipse(h, q(1))), e, le, he, 12, rng, true) == 3); }
    { const double half = 11 * PI / 15, e[3] = {32 + half, half, 32 - half}; const double le[3] = {-1.1, -1.1, -1.1}, he[3] = {1.1, 1.1, 1.1};  // (the barrel: the seam cannot be moved - refused, or right)
      seamRunCase("box to z = 0, barrel (two surfaces)", t, box(q(-2), q(-2), q(-2), q(2), q(2), q(0)), tbBarrel(), e, le, he, 12, rng, false); }
    try { const TbSolid two = tbBoolean(ball, box(q(2), q(-2), q(-1), q(3), q(2), q(0)), Op::Union);  // (the other way of the Boolean: flush faces)
      const double e[3] = {20 + vb / 2, vb / 2, 16 - vb / 2}; seamRunCase("box to z = 0, ball and a box with a flush top", t, under, two, e, lb, hb, 12, rng, false); } catch (const BoolError& e) { CHECK(e.stage != "internal"); }
    try { const std::vector<TbRead> rd = tbSolidsOfStepAny(tbWriteStep(ball, "ball")); CHECK(rd.size() == 1 && rd[0].ok);  // (the ball as a file gives it: the reader's patches)
      if (rd.size() == 1 && rd[0].ok) { const double e[3] = {16 + vb / 2, vb / 2, 16 - vb / 2}; seamRunCase("box to z = 0, ball read from STEP", t, under, rd[0].solid, e, lb, hb, 12, rng, false);
        seamRunCase("box to x = 0, ball read from STEP", t, box(q(-2), q(-2), q(-1), q(0), q(2), q(1)), rd[0].solid, e, lb, hb, 12, rng, false); } } catch (const BoolError& e) { CHECK(e.stage != "internal"); }
    try { const TbSolid half = tbBoolean(under, ball, Op::Intersection);  // (half a ball and the whole one: the same sphere on other patches)
      const double e[3] = {vb, vb / 2, 0}; seamRunCase("half a ball, the ball", t, half, ball, e, lb, hb, 12, rng, false);
      const double e2[3] = {16, vb / 2, 0}; seamRunCase("half a ball, the box", t, half, under, e2, lb, hb, 12, rng, false); } catch (const BoolError& e) { CHECK(false); std::printf("    half a ball: %s%c", e.what(), 10); }
    // (a solid given with an edge ALONG the equator - a zone of the ball from z = 0: no edge of a TbSolid runs along a side of a patch; the build refuses it, or what is built is right)
    try { const TbSolid zone = tbZone(O0, h, q(0), q(1, 4)); const double vz = PI * (0.25 * 0.25 - 0.25 * 0.25 * 0.25 / 3), e[3] = {16 + vz, 0, 16}; CHECK(std::fabs(vol(zone) - vz) < 1e-9);
      seamRunCase("box to z = 0, a zone of the ball from z = 0", t, under, zone, e, lb, hb, 12, rng, false); }
    catch (const BoolError& e) { const bool ok = e.stage == "unsupported" || e.stage == "input"; CHECK(ok); if (!ok) std::printf("    a zone from the equator: %s%c", e.what(), 10); ++t.refusedN; ++t.why[std::string("(the build) ") + seamWhy(e.what())]; }
    // (the cut by a plane - tbCut: the halves, or refused)
    for (const TbSolid* S : {&ball, &ring}) { const double want = S == &ball ? vb / 2 : vr / 2;
      try { const std::array<TbSolid, 2> c = tbCut(*S, EZ, q(0)); for (int k = 0; k < 2; ++k) { const bool ok = std::fabs(vol(c[(size_t)k]) - want) < 1e-9; CHECK(ok); if (!ok) std::printf("    a cut along the equator: %.12g, should be %.12g%c", vol(c[(size_t)k]), want, 10); } ++t.solved; }
      catch (const BoolError& e) { CHECK(e.stage == "unsupported"); ++t.refusedN; ++t.why[seamWhy(e.what())]; } }
    seamRunReport("degenerate placements", t);
  }
  { // ---- (3) random placements with the plane of a face exactly in the plane of the circle; judged by formulas and by points
    SeamRunTally tb, tc, tt, te; char what[200]; const int nPts = 10;
    for (int it = 0; it < RANDOM_N; ++it) {  // a ball with a rational centre and radius; a slanted block whose top is in the plane of the equator
      const V3 c = v3(q(ri(-40, 40), 37), q(ri(-40, 40), 41), q(ri(-40, 40), 43)); const Q r = q(ri(20, 90), 61); const int up = it % 2 ? 1 : -1;
      const Q L = r * q(6), s1 = r * q(ri(-30, 30), 97), s2 = r * q(ri(-30, 30), 89), s3 = r * q(ri(-30, 30), 83), s4 = r * q(ri(-30, 30), 79), H = r * q(ri(200, 400), 100);
      const V3 U = v3(L, s1, q(0)), V = v3(s2, L, q(0)), W = v3(s3, s4, H * q(up));
      const TbSolid A = tbBlock(c - (U + V) * q(1, 2), U, V, W), B = tbBall(c, r); const double rd = r.toDouble(), half = 2.0 / 3 * PI * rd * rd * rd, va = ((L * L - s1 * s2) * H).toDouble();
      const double e[3] = {va + half, half, va - half}; double lo[3], hi[3]; for (int k = 0; k < 3; ++k) { lo[k] = c[k].toDouble() - 1.2 * rd; hi[k] = c[k].toDouble() + 1.2 * rd; }
      std::snprintf(what, sizeof what, "ball %d (r %s, the block %s)", it, r.str().c_str(), up > 0 ? "over" : "under"); seamRunCase(what, tb, A, B, e, lo, hi, nPts, rng, false);
    }
    seamRunReport("random: a ball, a slanted block to its equator", tb);
    for (int it = 0; it < RANDOM_N; ++it) {  // the box also cuts the ball by a plane x = cx + a inside the patches: half a cap
      const V3 c = v3(q(ri(-40, 40), 37), q(ri(-40, 40), 41), q(ri(-40, 40), 43)); const Q r = q(ri(20, 90), 61), a = r * q(ri(-80, 80), 101); const int up = it % 2 ? 1 : -1;
      const Q z0 = up > 0 ? c[2] : c[2] - r * q(3), z1 = up > 0 ? c[2] + r * q(3) : c[2];
      const TbSolid A = box(c[0] + a, c[1] - r * q(3), z0, c[0] + r * q(3), c[1] + r * q(3), z1), B = tbBall(c, r); const double rd = r.toDouble(), hd = rd - a.toDouble(), cap = PI * hd * hd * (3 * rd - hd) / 3, va = vol(A), vB = 4.0 / 3 * PI * rd * rd * rd;
      const double e[3] = {va + vB - cap / 2, cap / 2, va - cap / 2}; double lo[3], hi[3]; for (int k = 0; k < 3; ++k) { lo[k] = c[k].toDouble() - 1.2 * rd; hi[k] = c[k].toDouble() + 1.2 * rd; }
      std::snprintf(what, sizeof what, "ball and two planes %d (r %s, a %s)", it, r.str().c_str(), a.str().c_str()); seamRunCase(what, tc, A, B, e, lo, hi, nPts, rng, false);
    }
    seamRunReport("random: a ball, a box to its equator and through it", tc);
    for (int it = 0; it < RANDOM_N; ++it) {  // a torus round the z axis; a slanted block whose top (or bottom) is the plane z = 0
      const Q R = q(ri(60, 140), 71), r = R * q(ri(15, 60), 100); const int up = it % 2 ? 1 : -1;
      const Q L = (R + r) * q(4), s1 = r * q(ri(-30, 30), 97), s2 = r * q(ri(-30, 30), 89), s3 = r * q(ri(-30, 30), 83), s4 = r * q(ri(-30, 30), 79), H = r * q(ri(200, 400), 100);
      const V3 U = v3(L, s1, q(0)), V = v3(s2, L, q(0)), W = v3(s3, s4, H * q(up));
      const TbSolid A = tbBlock(v3(q(0), q(0), q(0)) - (U + V) * q(1, 2), U, V, W), B = tbTorus(R, r); const double Rd = R.toDouble(), rd = r.toDouble(), half = PI * PI * Rd * rd * rd, va = ((L * L - s1 * s2) * H).toDouble();
      const double e[3] = {va + half, half, va - half}; const double lo[3] = {-1.1 * (Rd + rd), -1.1 * (Rd + rd), -1.2 * rd}, hi[3] = {1.1 * (Rd + rd), 1.1 * (Rd + rd), 1.2 * rd};
      std::snprintf(what, sizeof what, "torus %d (R %s, r %s)", it, R.str().c_str(), r.str().c_str()); seamRunCase(what, tt, A, B, e, lo, hi, nPts, rng, false);
    }
    seamRunReport("random: a torus, a slanted block to z = 0", tt);
    for (int it = 0; it < RANDOM_N; ++it) {  // an ellipsoid of revolution (a free-form surface here)
      const Q a = q(ri(20, 90), 61), cz = q(ri(20, 90), 53); const int up = it % 2 ? 1 : -1; const Q m = a * q(3);
      const TbSolid A = box(q(0) - m, q(0) - m, up > 0 ? q(0) : q(0) - cz * q(2), m, m, up > 0 ? cz * q(2) : q(0)), B = wholeOf(halfEllipse(a, cz)); const double ad = a.toDouble(), cd = cz.toDouble(), half = 2.0 / 3 * PI * ad * ad * cd, va = vol(A);
      const double e[3] = {va + half, half, va - half}; const double lo[3] = {-1.2 * ad, -1.2 * ad, -1.2 * cd}, hi[3] = {1.2 * ad, 1.2 * ad, 1.2 * cd};
      std::snprintf(what, sizeof what, "ellipsoid %d (a %s, c %s)", it, a.str().c_str(), cz.str().c_str()); seamRunCase(what, te, A, B, e, lo, hi, nPts, rng, false);
    }
    seamRunReport("random: an ellipsoid, a box to its equator", te);
    CHECK(tb.solved + tc.solved + tt.solved + te.solved > 0);
  }
}
// ---------------------------------------------------------------- searches that did not end (2026-12-20)
// Placements found by tools/tb/tb_attack37.cpp for which a Boolean, or the question of a point, did not come back
// (docs/DECISIONS.md, 2026-12-20 "終わらない配置"). None of them was answered wrongly; two searches had no end in sight:
//  (a) nssi_detail::seamRun, step 2 - a side of a patch that TOUCHES the other patch in a point of that patch's own
//      side (two balls that touch in a point of both equators, a ball in a tube of its radius): every exact point tried
//      was a miss that decided nothing, up to 2^20 of them for one call;
//  (b) edgeCrossings - the crossing of two sides of patches, asked again for every point asked of a solid with an edge
//      through such a crossing (a lens of two balls on different patches): every call 200 bits slower than the last.
// What is tested: the operations come back, and what comes back is the formula's volume and the right side of every
// point asked - or a refusal. (No time is checked: a search without an end shows as a suite that does not end.)
static TbSolid tbBallX(const V3& c, const Q& r) {  // the same ball on other patches: its poles on the line through c along x
  const long long X[5] = {0, 1, 1, 1, 0}, Z[5] = {-1, -1, 0, 1, 1}, W[5] = {1, 1, 2, 2, 4};
  std::vector<V3> p; std::vector<Q> w; for (int i = 0; i < 5; ++i) { p.push_back(c + EY * (r * q(X[i])) + EX * (r * q(Z[i]))); w.push_back(q(W[i])); }
  std::vector<Q> k; for (int x : {0, 0, 0, 1, 1, 2, 2, 2}) k.push_back(q(x));
  TbSpec sp; sp.surfaces.push_back(revolve(NurbsCurve::make(2, k, p, w), c, EX).patches()); sp.faces = {{0, signFrom(sp.surfaces[0], d3(c))}}; return tbBuild(sp);
}
static double ballVolume(double r) { return 4.0 / 3 * PI * r * r * r; }
static void testNoEnd() {
  std::printf("[searches that did not end: a side of a patch that touches the other patch in a point of its side; the crossing of two sides asked again and again]\n");
  std::mt19937 rng(20261220); auto ri = [&](int lo, int hi) { return (int)(rng() % (unsigned)(hi - lo + 1)) + lo; };
  const Q h = q(1, 2); const double vb = ballVolume(0.5);
  { // ---- (1) known answers: the lens of two balls on different patches - its edge passes through four crossings of two sides
    SeamRunTally t; const TbSolid A = tbBall(O, h), B = tbBallX(v3(q(0), q(0), h), h); const double L = lensVolume(0.5, 0.5, 0.5);
    const double lo[3] = {-0.6, -0.6, -0.6}, hi[3] = {0.6, 0.6, 1.1};
    { const double e[3] = {2 * vb - L, L, vb - L}; CHECK(near(L, 5 * PI / 96)); CHECK(seamRunCase("ball, ball on other patches (a lens)", t, A, B, e, lo, hi, 24, rng, true) == 3);
      CHECK(seamRunCase("the same, the second first", t, B, A, e, lo, hi, 24, rng, true) == 3); }
    // (the lens itself, asked many points: each asks the crossings of the same sides again)
    try { const TbSolid N = tbBoolean(A, B, Op::Intersection); CHECK(N.faces.size() == 2); int in = 0, out = 0, wrong = 0, notTold = 0;
      for (int i = 0; i < 60; ++i) { const V3 pt = v3(q(ri(-600, 600), 1009), q(ri(-600, 600), 1013), q(ri(-100, 600), 1019)); const double x = pt[0].toDouble(), y = pt[1].toDouble(), z = pt[2].toDouble();
        const double sa = std::sqrt(x * x + y * y + z * z) - 0.5, sb = std::sqrt(x * x + y * y + (z - 0.5) * (z - 0.5)) - 0.5; if (std::fabs(sa) < 1e-6 || std::fabs(sb) < 1e-6) continue;
        int got = -1; try { got = tbPointInSolid(N, pt); } catch (const BoolError& e) { CHECK(e.stage != "internal"); ++notTold; continue; }
        if (got != (sa < 0 && sb < 0 ? 1 : 0)) ++wrong; ++(got ? in : out); }
      CHECK(wrong == 0); CHECK(in > 0 && out > 0); CHECK(notTold * 4 <= in + out);
      std::printf("  the lens, 60 points by their distances to the two centres: %d inside, %d outside, %d wrong, %d not told%c", in, out, wrong, notTold, 10); }
    catch (const BoolError& e) { CHECK(false); std::printf("    the lens: %s%c", e.what(), 10); }
    seamRunReport("known answers (the lens, both orders)", t);
  }
  { // ---- (2) degenerate placements: the two solids touch in a point of a side of patches of both, or along one: right, or refused - and back
    SeamRunTally t; const double l1[3] = {-1.1, -1.1, -1.1}, h1[3] = {1.1, 1.1, 1.1}, V1 = ballVolume(1);
    const TbSolid big = tbBall(O, q(1)), ball = tbBall(O, h);
    { const TbSolid tube = tbCylinder(O, 2, h, q(-1), q(1)); const double e[3] = {PI / 2, vb, PI / 2 - vb}, e2[3] = {PI / 2, vb, 0};
      seamRunCase("cylinder of radius 1/2, the ball in it (they touch along its equator)", t, tube, ball, e, l1, h1, 8, rng, false);
      seamRunCase("the ball, the cylinder round it", t, ball, tube, e2, l1, h1, 8, rng, false); }
    { const TbSolid can = tbCylinder(O, 2, h, q(-1, 2), h); const double e[3] = {PI / 4, vb, PI / 4 - vb}, e2[3] = {PI / 4, vb, 0};
      seamRunCase("cylinder of radius 1/2 and height 1, the ball in it (tube and caps)", t, can, ball, e, l1, h1, 8, rng, false);
      seamRunCase("the ball, the cylinder that fits it", t, ball, can, e2, l1, h1, 8, rng, false); }
    { const double e[3] = {V1, vb, V1 - vb}, e2[3] = {V1, vb, 0};
      const V3 at[4] = {v3(h, q(0), q(0)), v3(q(0), h, q(0)), v3(q(-1, 2), q(0), q(0)), v3(q(0), q(-1, 2), q(0))};  // (the four points where two rows and two columns of patches meet)
      for (int k = 0; k < 4; ++k) { char what[120]; std::snprintf(what, sizeof what, "ball of radius 1, a ball of radius 1/2 that touches it in a point of both equators (%d)", k);
        seamRunCase(what, t, big, tbBall(at[k], h), e, l1, h1, 8, rng, false); if (k == 0) seamRunCase("the same, the small ball first", t, tbBall(at[k], h), big, e2, l1, h1, 8, rng, false); }
      seamRunCase("ball of radius 1, a ball on other patches that touches it in its pole", t, big, tbBallX(v3(q(0), q(0), h), h), e, l1, h1, 8, rng, false);
      seamRunCase("ball of radius 1, a ball on other patches that touches it in a point of both equators", t, big, tbBallX(v3(q(0), h, q(0)), h), e, l1, h1, 8, rng, false); }
    { const double e[3] = {2 * vb, 0, vb}; const double l2[3] = {-0.6, -0.6, -0.6}, h2[3] = {1.6, 0.6, 0.6};  // (from outside)
      seamRunCase("two balls of radius 1/2 that touch from outside in a point of both equators", t, ball, tbBall(v3(q(1), q(0), q(0)), h), e, l2, h2, 8, rng, false); }
    { const double L = lensVolume(1, 1, 1), e[3] = {2 * V1 - L, L, V1 - L}; const double l2[3] = {-1.1, -1.1, -1.1}, h2[3] = {1.1, 1.1, 2.1};  // (the same patches: the edge crosses the meridians of both where they cross)
      seamRunCase("two balls of radius 1 on the same patches, one a radius higher (a lens)", t, big, tbBall(v3(q(0), q(0), q(1)), q(1)), e, l2, h2, 8, rng, false); }
    seamRunReport("degenerate placements", t);
  }
  { // ---- (3) random placements, judged by formulas and by points
    SeamRunTally tl, tt, tc; char what[200]; const int n = std::max(2, RANDOM_N / 3);
    for (int it = 0; it < n; ++it) {  // a lens of two balls on different patches, the second straight above the first: the edge through four crossings of two sides
      const Q r1 = q(ri(30, 90), 61), r2 = q(ri(30, 90), 59); const double a = r1.toDouble(), b = r2.toDouble(); Q d = q(ri(10, 90), 100) * (r1 + r2); if (d.toDouble() <= std::fabs(a - b) * 1.05) d = (r1 + r2) * q(3, 4); const double dd = d.toDouble();
      const TbSolid A = tbBall(O, r1), B = tbBallX(v3(q(0), q(0), d), r2); const double L = lensVolume(a, b, dd), e[3] = {ballVolume(a) + ballVolume(b) - L, L, ballVolume(a) - L};
      const double lo[3] = {-1.1 * std::max(a, b), -1.1 * std::max(a, b), -1.1 * a}, hi[3] = {1.1 * std::max(a, b), 1.1 * std::max(a, b), dd + 1.1 * b};
      std::snprintf(what, sizeof what, "lens %d (radii %s and %s, %s apart)", it, r1.str().c_str(), r2.str().c_str(), d.str().c_str()); seamRunCase(what, tl, A, B, e, lo, hi, 10, rng, false);
    }
    seamRunReport("random: a lens of two balls on different patches", tl);
    for (int it = 0; it < n; ++it) {  // a ball inside a larger one, touching it in one of the four points of its equator where patches meet
      const Q r1 = q(ri(60, 120), 61), r2 = r1 * q(ri(20, 80), 100); const int k = it % 4; const V3 dir = k == 0 ? EX : k == 1 ? EY : k == 2 ? EX * q(-1) : EY * q(-1);
      const TbSolid A = tbBall(O, r1), B = tbBall(dir * (r1 - r2), r2); const double a = r1.toDouble(), e[3] = {ballVolume(a), ballVolume(r2.toDouble()), ballVolume(a) - ballVolume(r2.toDouble())};
      const double lo[3] = {-1.1 * a, -1.1 * a, -1.1 * a}, hi[3] = {1.1 * a, 1.1 * a, 1.1 * a};
      std::snprintf(what, sizeof what, "ball in ball %d (radii %s and %s)", it, r1.str().c_str(), r2.str().c_str()); seamRunCase(what, tt, A, B, e, lo, hi, 6, rng, false);
    }
    seamRunReport("random: a ball that touches a larger one from inside on its equator", tt);
    for (int it = 0; it < n; ++it) {  // a ball in a tube of its radius, somewhere along it
      const Q r = q(ri(30, 90), 61), z0 = q(0) - r * q(ri(120, 300), 100), z1 = r * q(ri(120, 300), 100); const double a = r.toDouble(), vc = PI * a * a * (z1 - z0).toDouble();
      const TbSolid A = tbCylinder(O, 2, r, z0, z1, it), B = tbBall(O, r); const double e[3] = {vc, ballVolume(a), vc - ballVolume(a)};
      const double lo[3] = {-1.1 * a, -1.1 * a, 1.1 * z0.toDouble()}, hi[3] = {1.1 * a, 1.1 * a, 1.1 * z1.toDouble()};
      std::snprintf(what, sizeof what, "ball in tube %d (radius %s)", it, r.str().c_str()); seamRunCase(what, tc, A, B, e, lo, hi, 6, rng, false);
    }
    seamRunReport("random: a ball in a tube of its radius", tc);
    CHECK(tl.solved > 0);
  }
}
// ---- one face, one connected part of its surface (tbSplitRegions at the end of the cut and of the Booleans, tbRingOne
// in tbCheck; 2026-12-19) ----
// The referee is the numbers the solids are made from: how many legs a comb has, how many bands a wall, how many
// pieces a ring - never what the kernel says of its own faces.
static size_t facesOn(const TbSolid& T, int surf) { size_t n = 0; for (const TbFace& F : T.faces) if (F.surf == surf) ++n; return n; }
static size_t mostRings(const TbSolid& T) { size_t n = 0; for (const TbFace& F : T.faces) n = std::max(n, tb_detail::ringsOfFace(T, F).size()); return n; }
// the surface of T that is the plane n . x = d (-1: none), and the faces of T on it
static int planeOf(const TbSolid& T, const V3& n, const Q& d) {
  for (const TbFace& F : T.faces) { const auto& S = T.surfaces[(size_t)F.surf]; if (S.size() != 1) continue; const nbool_detail::FlatPatch fl = nbool_detail::flatPatch(S[0]); if (!fl.flat || !isZero(cross(fl.n, n))) continue;
    int k = 0; while (fl.n[k].sign() == 0) ++k; if (fl.d * n[k] == d * fl.n[k]) return F.surf; }
  return -1;
}
// every face of T is one part: tbSplitRegions finds nothing more to do, and tbCheck passes with tbRingOne
static bool oneEach(const TbSolid& T) { TbSolid C = T; const long long n0 = tbSplitAsked()[3]; if (tbSplitRegions(C) != 0 || tbSplitAsked()[3] != n0) return false; const NoSplit on(true, true); try { tbCheck(T); } catch (const BoolError&) { return false; } return true; }
// the same faces put together again (TbFace::whole) are refused where one part is asked for, and pass where it is not
static bool joinedRefused(const TbSolid& T) { TbSolid J; if (!tbJoinRegions(T, J)) return false; bool refusedOne = false; { const NoSplit on(true, true); try { tbCheck(J); } catch (const BoolError& e) { refusedOne = e.stage == "unsupported" && std::string(e.what()).find("do not bound one region") != std::string::npos; } }
  bool passes = false; { const NoSplit off(true, false); try { tbCheck(J); passes = true; } catch (const BoolError&) {} } return refusedOne && passes && vol(J) == vol(T); }  // (the volume: the same sum in the same order - to the last bit)
// the faces of A are the faces of B: the same surfaces, signs and edges, in the same order
static bool sameFaces(const TbSolid& A, const TbSolid& B) { if (A.faces.size() != B.faces.size()) return false;
  for (size_t f = 0; f < A.faces.size(); ++f) { const TbFace &x = A.faces[f], &y = B.faces[f]; if (x.surf != y.surf || x.sign != y.sign || x.uses.size() != y.uses.size()) return false; for (size_t k = 0; k < x.uses.size(); ++k) if (x.uses[k].edge != y.uses[k].edge || x.uses[k].side != y.uses[k].side) return false; }
  return true; }
// T as an operation made it before 2026-12-19 (Q0, made without the last step) is T's faces put together again, edge for edge
static bool joinsTo(const TbSolid& T, const TbSolid& Q0) { TbSolid J; return sameFaces(tbJoinRegions(T, J) ? J : T, Q0) && tbCounts(T).edges == tbCounts(Q0).edges && vol(T) == vol(Q0); }
// a block [0, w] x [0, 2] x [0, 3] with slots [a, b] x [-1, 3] x [1, 4] cut into its top: a comb with slots + 1 teeth
static TbSolid comb(const Q& w, const std::vector<std::array<Q, 2>>& slots) { TbSolid R = box(q(0), q(0), q(0), w, q(2), q(3)); for (const auto& s : slots) R = tbBoolean(R, box(s[0], q(-1), q(1), s[1], q(3), q(4)), Op::Difference); return R; }
static void testRegions() {
  std::printf("[one face, one connected part of its surface: the cut and the Booleans give every part a face of its own]\n"); const double t0 = now();
  long long was[4]; for (int k = 0; k < 4; ++k) was[k] = tbSplitAsked()[k];
  auto Rq = [](long long a, long long b = 1) { return q(a, b); };
  // ---- known ----
  { // (1) a comb of two teeth (a U), cut through both: the cap is two rectangles
    const TbSolid U = comb(q(6), {{q(2), q(4)}}); CHECK(near(vol(U), 36 - 8)); CHECK(tbCounts(U).faces == 10);  // (bottom, 4 sides, 3 of the slot, and the top in TWO faces: 9 before)
    CHECK(facesOn(U, planeOf(U, EZ, q(3))) == 2); CHECK(mostRings(U) == 1); CHECK(oneEach(U)); CHECK(joinedRefused(U));
    const std::array<TbSolid, 2> P = tbCut(U, EZ, q(2)); CHECK(near(vol(P[0]), 12 + 8) && near(vol(P[1]), 8));
    CHECK(tbCounts(P[0]).faces == 10); CHECK(facesOn(P[0], planeOf(P[0], EZ, q(2))) == 2);  // (the lower part: a U of height 2, its cap the two rectangles)
    CHECK(tbCounts(P[1]).faces == 12); CHECK(facesOn(P[1], planeOf(P[1], EZ, q(2))) == 2); CHECK(facesOn(P[1], planeOf(P[1], EY, q(0))) == 2);  // (the upper part: two boxes)
    CHECK(mostRings(P[0]) == 1 && mostRings(P[1]) == 1); CHECK(oneEach(P[0]) && oneEach(P[1])); CHECK(joinedRefused(P[0]) && joinedRefused(P[1]));
    // without the last step: the cap is one face of two parts - refused where one part is asked for, the same solid where it is not
    std::string why; { const NoSplit off(false, true); CHECK(refused([&] { (void)tbCut(U, EZ, q(2)); }, "the cut of a U, its cap one face", &why)); CHECK(why.find("do not bound one region") != std::string::npos); }
    { const NoSplit off(false, false); const std::array<TbSolid, 2> Q0 = tbCut(U, EZ, q(2)); CHECK(tbCounts(Q0[0]).faces == 9 && tbCounts(Q0[1]).faces == 8); CHECK(vol(Q0[0]) == vol(P[0]) && vol(Q0[1]) == vol(P[1])); CHECK(joinsTo(P[0], Q0[0]) && joinsTo(P[1], Q0[1]));
      CHECK(tbCounts(Q0[0]).edges == tbCounts(P[0]).edges && tbCounts(Q0[0]).rings == tbCounts(P[0]).rings && tbCounts(Q0[1]).vertices == tbCounts(P[1]).vertices); }
    std::printf("  a U cut through both legs: 10 and 12 faces (9 and 8 with the cap one face); without the last step, where one part is asked for: %.110s\n", why.c_str());
    // what the next operation makes of the parts: the same as of the one face (the two tops of the U against a box over both)
    const TbSolid lid = box(q(-1), q(-1), q(5, 2), q(7), q(3), q(4)); const TbSolid N = tbBoolean(U, lid, Op::Intersection), D = tbBoolean(U, lid, Op::Difference);
    CHECK(near(vol(N), 4) && near(vol(D), 24)); CHECK(tbCounts(N).faces == 12 && tbCounts(D).faces == 10); CHECK(oneEach(N) && oneEach(D)); }
  { // (2) a plate with a hole, a block in the hole, a hole in the block and a pin in that: the top is three parts, nested
    const TbSolid frame = tbBoolean(box(q(0), q(0), q(0), q(10), q(10), q(1)), box(q(2), q(2), q(-1), q(8), q(8), q(2)), Op::Difference);
    const TbSolid block = tbBoolean(box(q(3), q(3), q(0), q(7), q(7), q(1)), box(q(4), q(4), q(-1), q(6), q(6), q(2)), Op::Difference), pin = box(q(9, 2), q(9, 2), q(0), q(11, 2), q(11, 2), q(1));
    CHECK(tbCounts(frame).faces == 10 && mostRings(frame) == 2 && oneEach(frame));
    TbSolid R; std::string why; bool made = false; try { R = tbBoolean(tbBoolean(frame, block, Op::Union), pin, Op::Union); made = true; } catch (const BoolError& e) { why = e.what(); }
    if (made) { CHECK(near(vol(R), 100 - 36 + 16 - 4 + 1)); CHECK(tbCounts(R).faces == 26);  // (10 + 10 + 6: three solids side by side; 16 with the top and the bottom one face each)
      const int top = planeOf(R, EZ, q(1)), bottom = planeOf(R, EZ, q(0)); CHECK(top >= 0 && facesOn(R, top) == 3 && bottom >= 0 && facesOn(R, bottom) == 3);
      size_t two = 0, one = 0; for (const TbFace& F : R.faces) if (F.surf == top) { const size_t n = tb_detail::ringsOfFace(R, F).size(); if (n == 2) ++two; if (n == 1) ++one; } CHECK(two == 2 && one == 1);  // (the frame's top and the block's: an outer ring and a hole each; the pin's: one ring)
      CHECK(oneEach(R)); CHECK(joinedRefused(R));
      const std::array<TbSolid, 2> P = tbCut(R, EZ, q(1, 2)); CHECK(tbCounts(P[0]).faces == 26 && tbCounts(P[1]).faces == 26 && oneEach(P[0]) && oneEach(P[1])); CHECK(near(vol(P[0]) + vol(P[1]), vol(R))); }
    std::printf("  a frame, a block with a hole in the frame's hole, a pin in the block's hole: %s%.120s\n", made ? "26 faces, the top and the bottom three faces each" : "refused: ", made ? "" : why.c_str()); CHECK(made); }
  { // (3) the wall of a cylinder with a groove round it: two bands, each round all the seams; a notch in the lower one
    const WallCase c{{Rq(0), Rq(3), Rq(4), Rq(6)}, {{1, Rq(1), Rq(7, 5), Rq(1), Rq(2)}}}; const TbSolid R = wallSolid(c); CHECK(near(vol(R), wallVolume(c)));
    CHECK(R.surfaces[0].size() > 1 && facesOn(R, 0) == 2); CHECK(tbCounts(R).faces == 12);  // (two ends, two bands, three of the groove, five of the notch)
    size_t r3 = 0, r2 = 0; for (const TbFace& F : R.faces) if (F.surf == 0) { const size_t n = tb_detail::ringsOfFace(R, F).size(); if (n == 3) ++r3; if (n == 2) ++r2; } CHECK(r3 == 1 && r2 == 1);  // (the lower band: two circles and the notch)
    CHECK(oneEach(R)); CHECK(joinedRefused(R));
    std::string why; { const NoSplit off(false, true); CHECK(refused([&] { (void)wallSolid(c); }, "a grooved cylinder, its wall one face", &why)); CHECK(why.find("do not bound one region") != std::string::npos); }
    std::printf("  a cylinder with a groove and a notch: the wall two faces (two circles and the notch; two circles); without the last step: %.110s\n", why.c_str()); }
  { // (4) a band and an island of a cylinder's wall (a ring that crosses no side, the face inside it)
    const TbSolid A = tbCylinder(O, 2, q(2), q(0), q(6)), K = tbBoolean(box(q(-4), q(-4), q(0), q(4), q(4), q(1)), box(q(1), q(1), q(3), q(3), q(7, 5), q(4)), Op::Union), R = tbBoolean(A, K, Op::Intersection);
    int wall = -1; for (const TbFace& F : R.faces) if (R.surfaces[(size_t)F.surf].size() > 1) wall = F.surf;
    CHECK(wall >= 0 && facesOn(R, wall) == 2); CHECK(mostRings(R) == 2); CHECK(oneEach(R)); CHECK(joinedRefused(R)); CHECK(tbCounts(R).faces == 3 + 6);  // (a disc: 3; the piece of the box inside the cylinder: 5 flat faces and the island)
    std::printf("  a band and an island of a cylinder's wall: two faces\n"); }
  { // (5) a ring cut through by one box: ONE piece of tube, whose two end circles are joined by the sides of the patches only; by two boxes: two pieces
    const TbSolid R1 = tubeSolid({{0, Rq(-1, 2), Rq(1, 2)}}); CHECK(facesOn(R1, 0) == 1 && tb_detail::ringsOfFace(R1, R1.faces[0]).size() == 2); CHECK(oneEach(R1)); CHECK(tbCounts(R1).faces == 3);
    const TbSolid R2 = tubeSolid({{0, Rq(-1, 2), Rq(1, 2)}, {2, Rq(-1, 3), Rq(1, 3)}}); CHECK(facesOn(R2, 0) == 2); CHECK(tbCounts(R2).faces == 6); CHECK(oneEach(R2)); CHECK(joinedRefused(R2));
    for (const TbFace& F : R2.faces) if (F.surf == 0) CHECK(tb_detail::ringsOfFace(R2, F).size() == 2);
    std::printf("  a ring cut through once: its tube one face of two rings; twice: two faces of two rings\n"); }
  // ---- degenerate ----
  { // an island 1/1024 inside its hole, a hole 1/1024 inside its outer ring, a tooth 1/1024 wide
    const Q e = q(1, 1024);
    const TbSolid frame = tbBoolean(box(q(0), q(0), q(0), q(10), q(10), q(1)), box(e, e, q(-1), q(8), q(8), q(2)), Op::Difference), isl = box(e + e, e + e, q(0), q(8) - e, q(8) - e, q(1));
    TbSolid R; std::string why; bool made = false; try { R = tbBoolean(frame, isl, Op::Union); made = true; } catch (const BoolError& e) { why = e.what(); }
    if (made) { const int top = planeOf(R, EZ, q(1)); CHECK(tbCounts(R).faces == 16 && facesOn(R, top) == 2 && oneEach(R) && joinedRefused(R)); }
    std::printf("  an island 1/1024 inside a hole 1/1024 inside the plate: %s%.120s\n", made ? "16 faces, two in the top" : "refused: ", made ? "" : why.c_str()); CHECK(made);
    const TbSolid C = comb(q(6), {{q(2), q(4)}, {q(4) + e, q(5)}}); CHECK(tbCounts(C).faces == 14 && facesOn(C, planeOf(C, EZ, q(3))) == 3 && oneEach(C));  // (three teeth, the middle one 1/1024 wide)
    const std::array<TbSolid, 2> P = tbCut(C, EZ, q(2)); CHECK(facesOn(P[0], planeOf(P[0], EZ, q(2))) == 3 && tbCounts(P[1]).faces == 18 && oneEach(P[0]) && oneEach(P[1]));
    std::printf("  a comb with a tooth 1/1024 wide, cut through its teeth: three faces in the cap, 18 faces above\n"); }
  { struct Case { const char* name; WallCase c; size_t bands; };  // (the bands of a wall, each round the seams; notches at and across the seams)
    const std::vector<Case> cases = {
      {"a notch across a seam", {{Rq(0), Rq(3), Rq(4), Rq(6)}, {{1, Rq(-1, 3), Rq(1, 2), Rq(1), Rq(2)}}}, 2},
      {"a notch 1/1024 from a seam", {{Rq(0), Rq(3), Rq(4), Rq(6)}, {{1, Rq(1, 1024), Rq(1, 2), Rq(1), Rq(2)}}}, 2},
      {"a notch 1/1024 below the groove", {{Rq(0), Rq(3), Rq(4), Rq(6)}, {{-1, Rq(-1), Rq(-1, 2), Rq(1), Rq(3071, 1024)}}}, 2},
      {"three bands, a notch in the middle one", {{Rq(0), Rq(1), Rq(2), Rq(4), Rq(5), Rq(6)}, {{-1, Rq(-1), Rq(1, 3), Rq(5, 2), Rq(7, 2)}}}, 3},
      {"a groove 1/1024 wide", {{Rq(0), Rq(3), Rq(3073, 1024), Rq(6)}, {}}, 2},
    };
    for (const Case& cs : cases) { TbSolid R; try { R = wallSolid(cs.c); } catch (const BoolError& e) { CHECK(false); std::printf("  %s: not made: %.120s\n", cs.name, e.what()); continue; }
      const CurvedRings cr = curvedRings(R, 0); std::vector<int> name; const bool told = wallNames(cs.c, cr, name); CHECK(told); if (!told) continue;
      // which face of the wall every ring is in, as the kernel made it; the referee: wallRight (whole bands, each notch in its band)
      std::vector<int> g(cr.rings.size(), -1); int fn = 0; for (const TbFace& F : R.faces) { if (F.surf != 0) continue; for (const TbUse& u : F.uses) for (size_t r = 0; r < cr.rings.size(); ++r) for (size_t k : cr.rings[r]) if (cr.T.faces[cr.f].uses[k].edge == u.edge) g[r] = fn; ++fn; }
      CHECK(facesOn(R, 0) == cs.bands); CHECK(wallRight(cs.c, name, g)); CHECK(oneEach(R)); CHECK(near(vol(R), wallVolume(cs.c)));
      std::printf("  %s: the wall %zu faces (%zu bands)\n", cs.name, facesOn(R, 0), cs.bands); } }
  // ---- random ----
  { std::mt19937 rng(20261220); auto rnd = [&](int lo, int hi) { return lo + (int)(rng() % (unsigned)(hi - lo + 1)); };
    int combs = 0, notMade = 0; double worst = 0; long long capFaces = 0; const int nComb = std::max(6, RANDOM_N);
    for (int it = 0; it < nComb; ++it) { const int slots = rnd(1, 3); std::vector<std::array<Q, 2>> sl; int x = 0; double cutW = 0;
      for (int k = 0; k < slots; ++k) { x += rnd(1, 6); const int w = rnd(1, 6); sl.push_back({q(x, 4), q(x + w, 4)}); x += w; cutW += w / 4.0; }
      const Q W = q(x + rnd(1, 6), 4), h = q(rnd(5, 11), 4);  // (the plane of the cut: between the floor of the slots, z = 1, and the top, z = 3)
      try { const TbSolid C = comb(W, sl); const std::array<TbSolid, 2> P = tbCut(C, EZ, h); const double Wd = W.toDouble(), hd = h.toDouble(), v0 = 2 * (Wd * hd - cutW * (hd - 1)), v1 = 2 * (Wd - cutW) * (3 - hd);
        ++combs; worst = std::max(worst, std::max(std::fabs(vol(P[0]) - v0) / v0, std::fabs(vol(P[1]) - v1) / v1));
        CHECK(facesOn(C, planeOf(C, EZ, q(3))) == (size_t)slots + 1); CHECK(facesOn(P[0], planeOf(P[0], EZ, h)) == (size_t)slots + 1); CHECK(tbCounts(P[1]).faces == 6 * ((size_t)slots + 1)); CHECK(tbCounts(P[0]).faces == 6 + 4 * (size_t)slots);
        CHECK(mostRings(P[0]) == 1 && mostRings(P[1]) == 1); CHECK(oneEach(P[0]) && oneEach(P[1])); capFaces += slots + 1;
        // the same cut without the last step: the same volume, the same edges, fewer faces
        const NoSplit off(false, false); const std::array<TbSolid, 2> Q0 = tbCut(C, EZ, h); CHECK(vol(Q0[0]) == vol(P[0]) && vol(Q0[1]) == vol(P[1])); CHECK(joinsTo(P[0], Q0[0]) && joinsTo(P[1], Q0[1]));
        CHECK(tbCounts(Q0[0]).edges == tbCounts(P[0]).edges && tbCounts(Q0[1]).edges == tbCounts(P[1]).edges && tbCounts(Q0[0]).rings == tbCounts(P[0]).rings && tbCounts(Q0[1]).rings == tbCounts(P[1]).rings); CHECK(tbCounts(Q0[1]).faces < tbCounts(P[1]).faces); }
      catch (const BoolError& e) { ++notMade; std::printf("    a comb not made or not cut: %.120s\n", e.what()); } }
    CHECK(combs >= nComb / 2); CHECK(worst < 1e-9);
    std::printf("  random combs cut through their teeth: %d (%d not made), %lld faces in the caps as the teeth are counted, volume off the formula by at most %.1e\n", combs, notMade, capFaces, worst);
    int walls = 0; notMade = 0; worst = 0; const int nWall = std::max(4, RANDOM_N / 2);
    for (int it = 0; it < nWall; ++it) { WallCase c; const int bands = rnd(1, 3); Q z = q(0);
      for (int b = 0; b < bands; ++b) { c.zs.push_back(z); const Q h = q(rnd(8, 16), 4); c.zs.push_back(z + h); z = z + h + q(rnd(2, 6), 4); }
      std::set<std::array<int, 3>> used; const int notches = rnd(0, 2);
      for (int k = 0; k < notches; ++k) { const int b = rnd(0, bands - 1), sx = rnd(0, 1) ? 1 : -1, slot = rnd(0, 2); if (!used.insert({b, sx, slot}).second) continue;
        const Q yl = slot == 0 ? q(-3, 2) : slot == 1 ? q(-3, 8) : q(1, 2), yh = slot == 0 ? q(-1, 2) : slot == 1 ? q(3, 8) : q(3, 2); const int a = rnd(0, 5), d = rnd(1, 8 - a);
        WallNotch n; n.sx = sx; n.y0 = yl + (yh - yl) * q(a, 8); n.y1 = yl + (yh - yl) * q(a + d, 8); if (n.y0.sign() == 0 || n.y1.sign() == 0) n.y1 = n.y1 + q(1, 64), n.y0 = n.y0 + q(1, 64);
        const Q b0 = c.zs[(size_t)(2 * b)], b1 = c.zs[(size_t)(2 * b + 1)]; const int za = rnd(1, 4), zd = rnd(1, 7 - za); n.z0 = b0 + (b1 - b0) * q(za, 8); n.z1 = b0 + (b1 - b0) * q(za + zd, 8); c.ns.push_back(n); }
      TbSolid R; try { R = wallSolid(c); } catch (const BoolError& e) { ++notMade; std::printf("    a cylinder not made: %.120s\n", e.what()); continue; }
      const CurvedRings cr = curvedRings(R, 0); std::vector<int> name; if (!wallNames(c, cr, name)) { ++notMade; continue; }
      std::vector<int> g(cr.rings.size(), -1); int fn = 0; for (const TbFace& F : R.faces) { if (F.surf != 0) continue; for (const TbUse& u : F.uses) for (size_t r = 0; r < cr.rings.size(); ++r) for (size_t k : cr.rings[r]) if (cr.T.faces[cr.f].uses[k].edge == u.edge) g[r] = fn; ++fn; }
      ++walls; worst = std::max(worst, std::fabs(vol(R) - wallVolume(c)) / wallVolume(c)); CHECK(facesOn(R, 0) == (size_t)bands); CHECK(wallRight(c, name, g)); CHECK(oneEach(R)); if (bands > 1) CHECK(joinedRefused(R));
      { const NoSplit off(false, false); const TbSolid Q0 = wallSolid(c); CHECK(facesOn(Q0, 0) == 1); CHECK(vol(Q0) == vol(R)); CHECK(joinsTo(R, Q0)); } }
    CHECK(walls >= nWall / 2); CHECK(worst < 1e-9);
    std::printf("  random cylinders with grooves and notches: %d (%d not made): the wall one face for every band, each notch in the face of its band; volume off the formula by at most %.1e\n", walls, notMade, worst);
    int tubes = 0; notMade = 0; const int nTube = std::max(3, RANDOM_N / 3);
    for (int it = 0; it < nTube; ++it) { std::vector<TubeCut> cuts; for (int dir = 0; dir < 4; ++dir) if (rnd(0, 1) || (dir == 3 && cuts.empty())) { const int a = rnd(-16, 10), d = rnd(2, 6); TubeCut t; t.dir = dir; t.lo = q(2 * a + 1, 20); t.hi = t.lo + q(d, 10); if (q(17, 10) < t.hi) t.hi = q(17, 10); cuts.push_back(t); }
      TbSolid R; try { R = tubeSolid(cuts); } catch (const BoolError& e) { ++notMade; std::printf("    a ring not made: %.120s\n", e.what()); continue; }
      const CurvedRings cr = curvedRings(R, 0); std::vector<int> piece; if (!tubePieces(cuts, cr, piece)) { ++notMade; continue; }
      std::vector<int> g(cr.rings.size(), -1); int fn = 0; for (const TbFace& F : R.faces) { if (F.surf != 0) continue; for (const TbUse& u : F.uses) for (size_t r = 0; r < cr.rings.size(); ++r) for (size_t k : cr.rings[r]) if (cr.T.faces[cr.f].uses[k].edge == u.edge) g[r] = fn; ++fn; }
      bool right = true; { std::map<int, int> of, back; for (size_t r = 0; r < g.size(); ++r) { const auto a = of.emplace(piece[r], g[r]).first; const auto b = back.emplace(g[r], piece[r]).first; if (a->second != g[r] || b->second != piece[r]) right = false; } }  // (the referee: a face for every piece of tube, its two ends in it)
      ++tubes; CHECK(facesOn(R, 0) == cuts.size()); CHECK(right); CHECK(oneEach(R)); if (cuts.size() > 1) CHECK(joinedRefused(R));
      { const NoSplit off(false, false); const TbSolid Q0 = tubeSolid(cuts); CHECK(facesOn(Q0, 0) == 1); CHECK(vol(Q0) == vol(R)); CHECK(joinsTo(R, Q0)); } }
    CHECK(tubes >= nTube / 2);
    std::printf("  random rings cut by boxes: %d (%d not made): the tube one face for every piece, the two ends of a piece in its face\n", tubes, notMade); }
  std::printf("  here: faces of two or more rings asked %lld, held as several faces %lld (%lld faces), not told %lld  (%.1f s)\n", tbSplitAsked()[0] - was[0], tbSplitAsked()[1] - was[1], tbSplitAsked()[2] - was[2], tbSplitAsked()[3] - was[3], now() - t0);
  CHECK(tbSplitAsked()[1] > was[1] && tbSplitAsked()[3] == was[3]);
}
// ---------------------------------------------------------------- 2026-12-21: two solids proved apart (tbSolidsApart)
// What a refused Boolean is asked last (tbBoolean): have the two solids no common point - proved from the covers of
// their faces and one point of every connected part of their boundaries? Then the union is the faces of both, the
// common part is empty, the difference is A. docs/DESIGN.md, "離れた 2 立体の証明".
struct ApartOff { bool was; ApartOff() : was(tbApartProof()) { tbApartProof() = false; } ~ApartOff() { tbApartProof() = was; } ApartOff(const ApartOff&) = delete; ApartOff& operator=(const ApartOff&) = delete; };
struct ApartRun { int apart = 0; bool refusedOff[3] = {false, false, false}, refusedOn[3] = {false, false, false}; std::string whyOff[3], whyOn[3]; double vOff[3] = {0, 0, 0}, vOn[3] = {0, 0, 0}; };
// expect: 1 the proof must be found, 0 it must not be found (the solids meet, or one holds the other), -1 either
// which: the operations asked (1 the union, 2 the common part, 4 the difference)
static ApartRun apartCase(const char* name, const TbSolid& A, const TbSolid& B, int expect, bool points = true, int which = 7) {
  const double t0 = now(); ApartRun r; const double va = vol(A), vb = vol(B); const Op ops[3] = {Op::Union, Op::Intersection, Op::Difference};
  std::string whyNot; r.apart = tbSolidsApart(A, B, SsiOptions(), &whyNot) ? 1 : 0;
  if (expect >= 0) CHECK(r.apart == expect);
  CHECK(tbSolidsApart(B, A) == (r.apart == 1));  // (the question does not depend on the order)
  TbSolid on[3], off[3];
  { const ApartOff sw; for (int k = 0; k < 3; ++k) { if (!(which >> k & 1)) continue; try { off[k] = tbBoolean(A, B, ops[k]); r.vOff[k] = vol(off[k]); } catch (const BoolError& e) { CHECK(e.stage != "internal"); r.refusedOff[k] = true; r.whyOff[k] = e.what(); } } }
  const long long given = tbApartAsked()[3];
  for (int k = 0; k < 3; ++k) { if (!(which >> k & 1)) continue; try { on[k] = tbBoolean(A, B, ops[k]); r.vOn[k] = vol(on[k]); } catch (const BoolError& e) { CHECK(e.stage != "internal"); r.refusedOn[k] = true; r.whyOn[k] = e.what(); } }
  int nOff = 0; for (int k = 0; k < 3; ++k) nOff += r.refusedOff[k] ? 1 : 0;
  if (r.apart) {
    // proved apart: every operation has its answer, by a formula - |A| + |B|, 0, |A| - and by points
    for (int k = 0; k < 3; ++k) CHECK(!r.refusedOn[k]);
    if (which & 1) CHECK(near(r.vOn[0], va + vb, 1e-11)); CHECK(on[1].faces.empty()); if (which & 4) CHECK(near(r.vOn[2], va, 1e-11));
    CHECK(tbApartAsked()[3] - given == nOff);  // (asked only where the Boolean was refused)
    for (int k = 0; k < 3; ++k) if (!r.refusedOff[k]) CHECK(r.vOn[k] == r.vOff[k]);  // (what was solved without it is solved as it was, to the last digit)
    // the union made the short way, whether it was asked for or not
    try { const TbSolid U = tbUnionOfApart(A, B, SsiOptions()); CHECK(near(vol(U), va + vb, 1e-11)); CHECK(tbCounts(U).faces == tbCounts(A).faces + tbCounts(B).faces);
      if (points) { const TbSolid none; byPoints(A, B, &U, &none, &A, name, 16, 24); } }
    catch (const BoolError& e) { CHECK(false); std::printf("    %s: the union of the two: %s\n", name, e.what()); }
    if (points && which == 7 && !r.refusedOn[0]) byPoints(A, B, &on[0], &on[1], &on[2], name, 8, 12);
  } else {
    // not proved: nothing changes - the same refusal in the same words, or the same solid
    CHECK(tbApartAsked()[3] == given);
    for (int k = 0; k < 3; ++k) { CHECK(r.refusedOn[k] == r.refusedOff[k]); if (r.refusedOn[k]) CHECK(r.whyOn[k] == r.whyOff[k]); else CHECK(r.vOn[k] == r.vOff[k]); }
  }
  std::printf("  %-44s apart %d%s; without the proof: refused %d of 3%s%.110s; volumes u %.9g n %.9g d %.9g (|A| %.9g |B| %.9g) (%.1f s)\n", name, r.apart, r.apart ? "" : (" (" + whyNot.substr(0, 60) + ")").c_str(), nOff, nOff ? ": " : "", nOff ? (r.refusedOff[0] ? r.whyOff[0] : r.refusedOff[1] ? r.whyOff[1] : r.whyOff[2]).c_str() + std::min<size_t>((r.refusedOff[0] ? r.whyOff[0] : r.refusedOff[1] ? r.whyOff[1] : r.whyOff[2]).size(), 13) : "", r.vOn[0], r.vOn[1], r.vOn[2], va, vb, now() - t0);
  return r;
}
// the part x <= c of the ball of radius r about the origin (one face on the sphere, one in the plane)
static TbSolid dBall(const Q& r, const Q& c) { return tbBoolean(tbBall(O, r), box(q(-4), q(-4), q(-4), c, q(4), q(4)), Op::Intersection); }
static void testSolidsApart() {
  std::printf("[two solids without a common point, proved where the Boolean is refused (tbSolidsApart)]\n"); const double t0 = now();
  long long was[4]; for (int k = 0; k < 4; ++k) was[k] = tbApartAsked()[k];
  const TbSolid D = dBall(q(1), q(1, 2));  // the unit ball without its cap x > 1/2: the point (1, 0, 0) of its sphere is no point of it
  CHECK(near(vol(D), 4 * PI / 3 - PI * (0.25) * (3 - 0.5) / 3, 1e-9));
  int hooked = 0;
  // (GEONEL_TB_NOSOLIDSAPART in the environment: the proof is not asked, and the refusal stands in its own words)
  if (std::getenv("GEONEL_TB_NOSOLIDSAPART")) { CHECK(!tbApartProof()); std::string why;
    CHECK(refused([&] { (void)tbBoolean(D, tbBall(v3(q(2), q(0), q(0)), q(1)), Op::Union); }, "D-ball u ball, the proof switched off", &why)); CHECK(why.find("the intersection of two patches") != std::string::npos);
    CHECK(tbApartAsked()[0] == was[0]); std::printf("  switched off in the environment: refused as before (%.90s)\n", why.c_str()); return; }
  CHECK(tbApartProof());
  auto allRefused = [](const ApartRun& r, const char* words) { bool all = true; for (int k = 0; k < 3; ++k) if (!r.refusedOff[k] || r.whyOff[k].find(words) == std::string::npos) all = false; return all; };
  // ---- known: the SURFACES touch (in a point, along a circle) where no face is; the solids are apart
  // (the limits of the proof are counts - TbApartBudget -, and a limit that is reached is "not proved": the refusal
  //  stands in its own words. What a proof used is within the limits.)
  { const TbSolid A1 = tbBall(O, q(1)), B1 = box(q(1) + q(1, 1LL << 12), q(-1), q(-1), q(2), q(1), q(1)); const TbApartBudget keep = tbApartBudget(); std::string why;  // (a ball 2^-12 from a face of a box)
    CHECK(tbSolidsApart(A1, B1, SsiOptions(), &why)); const TbApartUsed u = tbApartUsed();
    CHECK(u.cells <= keep.cells && u.cells2 <= keep.cells && u.lines <= keep.lines && u.points <= keep.points); CHECK(u.cells > 0 && u.covers > 0);
    std::printf("  a ball 2^-12 from a face of a box: the proof used %lld + %lld boxes, %lld lines, %lld points, %lld covers\n", u.cells, u.cells2, u.lines, u.points, u.covers);
    tbApartBudget().cells = (int)u.cells - 1; CHECK(!tbSolidsApart(A1, B1, SsiOptions(), &why)); CHECK(why.find("the boxes ran out") != std::string::npos);
    { std::string w1, w2; bool r1 = false, r2 = false;
      try { (void)tbBoolean(A1, B1, Op::Union); } catch (const BoolError& e) { r1 = true; w1 = e.what(); }
      { const ApartOff sw; try { (void)tbBoolean(A1, B1, Op::Union); } catch (const BoolError& e) { r2 = true; w2 = e.what(); } }
      CHECK(r1 == r2); CHECK(w1 == w2);  // (with the boxes run out: the answer of the Boolean without the proof, word for word)
      tbApartBudget() = keep; if (r2) { bool r3 = false; try { CHECK(near(vol(tbBoolean(A1, B1, Op::Union)), vol(A1) + vol(B1), 1e-11)); } catch (const BoolError&) { r3 = true; } CHECK(!r3); } }
    tbApartBudget() = keep;
    // (a ball in a box: the one point that must be asked of the box is not asked with no points left - not proved, and not "inside")
    const TbSolid in = tbBall(O, q(1)), bx = box(q(-2), q(-2), q(-2), q(2), q(2), q(2)); const long long nested = tbApartAsked()[2];
    tbApartBudget().points = 0; CHECK(!tbSolidsApart(in, bx, SsiOptions(), &why)); CHECK(why.find("ran out") != std::string::npos); CHECK(tbApartAsked()[2] == nested);
    tbApartBudget() = keep; CHECK(!tbSolidsApart(in, bx, SsiOptions(), &why)); CHECK(tbApartAsked()[2] == nested + 1); }
  { const ApartRun r = apartCase("D-ball, ball on its sphere at (1,0,0)", D, tbBall(v3(q(2), q(0), q(0)), q(1)), 1); if (r.refusedOff[0]) ++hooked;
    CHECK(allRefused(r, "the intersection of two patches: the surfaces touch")); }  // (without the proof: the refusal of the search, three times)
  { const ApartRun r = apartCase("D-ball, cylinder on its sphere at (1,0,0)", D, tbCylinder(v3(q(2), q(0), q(0)), 2, q(1), q(-1), q(1)), 1); if (r.refusedOff[0]) ++hooked; CHECK(allRefused(r, "the intersection of two patches")); }
  { const ApartRun r = apartCase("D-ball, the same on the other side", D, dBall(q(1), q(1, 2)), 0); (void)r; }  // (the same solid twice: not apart)
  { // the ball of the tube's radius about a point of the middle circle of a torus, outside the sector: the sphere touches the torus along a circle
    const TbSolid T = tbTorusSector(); const ApartRun r = apartCase("torus sector, ball in the rest of its tube", T, tbBall(v3(q(-2), q(0), q(0)), q(1, 2)), 1); if (r.refusedOff[0]) ++hooked; CHECK(allRefused(r, "the intersection of two patches")); }
  { const ApartRun r = apartCase("capsule, ball beside its tube", tbCapsule(), tbBall(v3(q(9, 4), q(0), q(0)), q(1)), 1); if (r.refusedOff[0]) ++hooked; }
  { const ApartRun r = apartCase("bump, ball above it", tbBump(), tbBall(v3(q(1), q(1), q(3)), q(1, 2)), 1); if (r.refusedOff[0]) ++hooked; }
  { // a box in the hollow of a box: apart, and no way out along an axis - a point is asked
    const TbSolid H = tbBoolean(box(q(-3), q(-3), q(-3), q(3), q(3), q(3)), box(q(-2), q(-2), q(-2), q(2), q(2), q(2)), Op::Difference);
    apartCase("a box in the hollow of a box", H, box(q(-1), q(-1, 2), q(-1, 3), q(1, 2), q(1), q(1)), 1);
    apartCase("a ball in the hollow of a box", H, tbBall(v3(q(1, 4), q(0), q(-1, 4)), q(3, 2)), 1);
    apartCase("a D-ball in the hollow of a box", H, D, 1); }
  apartCase("two boxes with faces in one plane", box(q(0), q(0), q(0), q(1), q(1), q(1)), box(q(2), q(0), q(0), q(3), q(1), q(1)), 1);
  // ---- degenerate: touching, all but touching, one in the other
  apartCase("ball on a face of a box (touching)", tbBall(O, q(1)), box(q(1), q(-1), q(-1), q(2), q(1), q(1)), 0);
  apartCase("ball 2^-40 from a face of a box", tbBall(O, q(1)), box(q(1) + q(1, 1LL << 40), q(-1), q(-1), q(2), q(1), q(1)), -1);
  apartCase("ball 2^-12 from a face of a box", tbBall(O, q(1)), box(q(1) + q(1, 1LL << 12), q(-1), q(-1), q(2), q(1), q(1)), -1);
  apartCase("D-ball, ball on its flat face (touching)", D, tbBall(v3(q(3, 2), q(0), q(0)), q(1)), 0);
  apartCase("D-ball, ball 2^-30 from its flat face", D, tbBall(v3(q(3, 2) + q(1, 1LL << 30), q(0), q(0)), q(1)), -1);
  apartCase("D-ball, ball 2^-30 into its flat face", D, tbBall(v3(q(3, 2) - q(1, 1LL << 30), q(0), q(0)), q(1)), 0);
  apartCase("two boxes, face on face", box(q(0), q(0), q(0), q(1), q(1), q(1)), box(q(1), q(0), q(0), q(2), q(1), q(1)), 0);
  apartCase("two boxes, edge on edge", box(q(0), q(0), q(0), q(1), q(1), q(1)), box(q(1), q(1), q(0), q(2), q(2), q(1)), 0);
  apartCase("two boxes, corner on corner", box(q(0), q(0), q(0), q(1), q(1), q(1)), box(q(1), q(1), q(1), q(2), q(2), q(2)), 0);
  apartCase("two boxes 2^-40 apart", box(q(0), q(0), q(0), q(1), q(1), q(1)), box(q(1) + q(1, 1LL << 40), q(0), q(0), q(2), q(1), q(1)), -1);
  { const long long in = tbApartAsked()[2];  // (the boundaries are apart, and a point of the one is proved INSIDE the other: not apart)
    apartCase("a ball in a box (nested)", tbBall(O, q(1)), box(q(-2), q(-2), q(-2), q(2), q(2), q(2)), 0); CHECK(tbApartAsked()[2] == in + 2);
    apartCase("a box in a ball (nested)", box(q(-1, 4), q(-1, 4), q(-1, 4), q(1, 4), q(1, 4), q(1, 4)), tbBall(O, q(1)), 0); CHECK(tbApartAsked()[2] == in + 4); }
  { // nested, and the two spheres touch from inside at (1, 0, 0), where no face is: the part x <= 1/4 of the ball of radius 1/2 about (1/2, 0, 0)
    const TbSolid small = tbBoolean(tbBall(v3(q(1, 2), q(0), q(0)), q(1, 2)), box(q(-4), q(-4), q(-4), q(1, 4), q(4), q(4)), Op::Intersection);
    const ApartRun r = apartCase("D-ball, a part of a ball inside it", D, small, 0); CHECK(allRefused(r, "the intersection of two patches")); }
  apartCase("capsule, ball through its tube", tbCapsule(), tbBall(v3(q(3, 2), q(0), q(0)), q(1)), 0);
  CHECK(hooked >= 3);
  std::printf("  known and degenerate: the proof asked %lld times, found %lld, one solid in the other %lld, results given after a refusal %lld (configurations refused without it: %d) (%.1f s)\n", tbApartAsked()[0] - was[0], tbApartAsked()[1] - was[1], tbApartAsked()[2] - was[2], tbApartAsked()[3] - was[3], hooked, now() - t0);
  // ---- random, where the Boolean is refused: the part x <= c of the unit ball, and a ball outside the unit ball that
  // touches its sphere in a point of the cap that the part does not have - (1, 0, 0), the centre (1 + rho, 0, 0); and
  // a few with that point elsewhere on the cap (the point n of the sphere by a rational chart, n_x > c; the centre
  // (1 + rho) n: there the search takes half a minute to refuse, so only the union is asked)
  { std::mt19937 rng(39u); int n = 0, onHook = 0;
    for (int it = 0; it < 2 * RANDOM_N; ++it) { const Q c = q((long long)(rng() % 13u) - 6, 8), rho = q((long long)(rng() % 12u) + 3, 8);
      char name[64]; std::snprintf(name, sizeof name, "part x <= %lld/8 of a ball, ball on its cap %d", (long long)std::lround(c.toDouble() * 8), it);
      TbSolid part; try { part = dBall(q(1), c); } catch (const BoolError& e) { CHECK(e.stage != "internal"); continue; }  // (the plane in a line between two rows of patches of the ball: the part may be refused)
      const ApartRun r = apartCase(name, part, tbBall(v3(q(1) + rho, q(0), q(0)), rho), 1, it % 3 == 0); ++n; if (r.refusedOff[0] && r.refusedOff[1] && r.refusedOff[2]) ++onHook; }
    for (int it = 0; it < std::max(1, RANDOM_N / 6); ++it) { const Q t = q((long long)(rng() % 9u) - 4, 16), u = q((long long)(rng() % 9u) - 4, 16), rho = q((long long)(rng() % 12u) + 3, 8), den = q(1) + t * t + u * u;
      const V3 nrm = v3((q(1) - t * t - u * u) / den, q(2) * t / den, q(2) * u / den); CHECK(q(1, 2) < nrm[0]);
      char name[64]; std::snprintf(name, sizeof name, "D-ball, ball elsewhere on its cap %d", it);
      const ApartRun r = apartCase(name, D, tbBall(nrm * (q(1) + rho), rho), 1, true, 1); ++n; if (r.refusedOff[0]) ++onHook; }
    CHECK(onHook > 0); std::printf("  random on the missing cap: %d pairs, refused without the proof %d\n", n, onHook); }
  // ---- random: two solids of a few kinds, one moved by a random rational vector; where the proof is found, the three
  // answers are judged by the formulas and by points, and held against the Boolean without the proof where that solves
  { std::mt19937 rng(20261221u); int n = 0, apartN = 0, offSolved = 0, offRefused = 0, notProved = 0;
    auto rq = [&](int lo, int hi, int den) { return q((long long)(rng() % (unsigned)(hi - lo + 1)) + lo, den); };
    for (int it = 0; it < 6 * RANDOM_N; ++it) {
      const V3 c = v3(rq(-40, 40, 16), rq(-40, 40, 16), rq(-40, 40, 16)); const Q rr = rq(4, 20, 16);
      TbSolid A, B; const int ka = it % 5, kb = (it / 5) % 4;
      try {
        A = ka == 0 ? D : ka == 1 ? tbCapsule() : ka == 2 ? tbTorusSector() : ka == 3 ? tbBump() : box(q(-1), q(-1), q(-1), q(1), q(1, 2), q(3, 4));
        B = kb == 0 ? tbBall(c, rr) : kb == 1 ? tbCylinder(c, it % 3, rr, q(-1), q(1, 2)) : kb == 2 ? box(c[0], c[1], c[2], c[0] + rr, c[1] + rr * q(2), c[2] + rr * q(3, 2)) : tbBoolean(tbBall(c, rr), box(c[0] - q(8), c[1] - q(8), c[2] - q(8), c[0] + rr * q(1, 3), c[1] + q(8), c[2] + q(8)), Op::Intersection);
      } catch (const BoolError& e) { CHECK(e.stage != "internal"); continue; }
      char name[64]; std::snprintf(name, sizeof name, "random %d (%d, %d)", it, ka, kb);
      const ApartRun r = apartCase(name, A, B, -1, it % 2 == 0); ++n;
      if (r.apart) ++apartN; else if (!r.refusedOff[1] && r.vOff[1] == 0 && !r.refusedOff[0] && near(r.vOff[0], vol(A) + vol(B), 1e-11)) ++notProved;
      if (r.refusedOff[0] || r.refusedOff[1] || r.refusedOff[2]) ++offRefused; else ++offSolved;
      // the referee of the proof itself: where the Boolean without it has a common part with a volume, the proof must not be found
      if (!r.refusedOff[1] && r.vOff[1] > 0) CHECK(!r.apart);
    }
    CHECK(n > 0); CHECK(apartN > 0);
    std::printf("  random: %d pairs, proved apart %d, apart by the Boolean but not proved %d; without the proof: solved %d, with a refusal %d\n", n, apartN, notProved, offSolved, offRefused); }
  std::printf("  the proof asked %lld times, found %lld, one solid in the other %lld, results given after a refusal %lld (%.1f s)\n", tbApartAsked()[0] - was[0], tbApartAsked()[1] - was[1], tbApartAsked()[2] - was[2], tbApartAsked()[3] - was[3], now() - t0);
}

int main() {
  setvbuf(stdout, nullptr, _IOLBF, 1 << 12);
  if (std::getenv("TB_ONLY_SOLIDSAPART")) { setvbuf(stdout, nullptr, _IONBF, 0); try { testSolidsApart(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); } judgeEnd(); std::printf("\n%d checks, %d failed\n", g_checks, g_fail); return g_fail ? 1 : 0; }
  if (std::getenv("TB_ONLY_NOEND")) { setvbuf(stdout, nullptr, _IONBF, 0); try { testNoEnd(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); } judgeEnd(); std::printf("\n%d checks, %d failed\n", g_checks, g_fail); return g_fail ? 1 : 0; }
  if (std::getenv("TB_ONLY_REGIONS")) { setvbuf(stdout, nullptr, _IONBF, 0); try { testRegions(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); } judgeEnd(); std::printf("\n%d checks, %d failed\n", g_checks, g_fail); return g_fail ? 1 : 0; }
  if (std::getenv("TB_ONLY_RINGS")) { setvbuf(stdout, nullptr, _IONBF, 0); try { testCurvedRings(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); } judgeEnd(); std::printf("\n%d checks, %d failed\n", g_checks, g_fail); return g_fail ? 1 : 0; }
  if (std::getenv("TB_ONLY_NEAR")) { setvbuf(stdout, nullptr, _IONBF, 0); try { testNear(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); } judgeEnd(); std::printf("\n%d checks, %d failed\n", g_checks, g_fail); return g_fail ? 1 : 0; }
  if (std::getenv("TB_ONLY_POLES")) { setvbuf(stdout, nullptr, _IONBF, 0); try { testPoles(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); } judgeEnd(); std::printf("\n%d checks, %d failed\n", g_checks, g_fail); return g_fail ? 1 : 0; }
  if (std::getenv("TB_ONLY_LINEPT")) { setvbuf(stdout, nullptr, _IONBF, 0); try { testLinePoint(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); } judgeEnd(); std::printf("\n%d checks, %d failed\n", g_checks, g_fail); return g_fail ? 1 : 0; }
  if (std::getenv("TB_ONLY_SEAMRUN")) { setvbuf(stdout, nullptr, _IONBF, 0); try { testSeamRuns(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); } judgeEnd(); std::printf("\n%d checks, %d failed\n", g_checks, g_fail); return g_fail ? 1 : 0; }
  if (std::getenv("TB_ONLY_SEAMX")) { setvbuf(stdout, nullptr, _IONBF, 0); try { testSeamCross(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); } judgeEnd(); std::printf("\n%d checks, %d failed\n", g_checks, g_fail); return g_fail ? 1 : 0; }
  if (std::getenv("TB_ONLY_CUSP")) { setvbuf(stdout, nullptr, _IONBF, 0); try { testCusp(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); } judgeEnd(); std::printf("\n%d checks, %d failed\n", g_checks, g_fail); return g_fail ? 1 : 0; }
  if (std::getenv("TB_ONLY_TOUCHAPART")) { setvbuf(stdout, nullptr, _IONBF, 0); try { testTouchApart(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); } judgeEnd(); std::printf("\n%d checks, %d failed\n", g_checks, g_fail); return g_fail ? 1 : 0; }
  if (std::getenv("TB_ONLY_TOUCH")) { setvbuf(stdout, nullptr, _IONBF, 0); try { testTouchLine(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); } judgeEnd(); std::printf("\n%d checks, %d failed\n", g_checks, g_fail); return g_fail ? 1 : 0; }
  if (std::getenv("TB_ONLY_PLANESIZE")) { setvbuf(stdout, nullptr, _IONBF, 0); try { testPlaneSize(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); } judgeEnd(); std::printf("\n%d checks, %d failed\n", g_checks, g_fail); return g_fail ? 1 : 0; }
  if (std::getenv("TB_ONLY_FASTER")) { setvbuf(stdout, nullptr, _IONBF, 0); try { testFaster(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); } judgeEnd(); std::printf("\n%d checks, %d failed\n", g_checks, g_fail); return g_fail ? 1 : 0; }
  if (std::getenv("TB_ONLY_ALONG")) { setvbuf(stdout, nullptr, _IONBF, 0); try { testAlong(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); } judgeEnd(); std::printf("\n%d checks, %d failed\n", g_checks, g_fail); return g_fail ? 1 : 0; }
  if (std::getenv("TB_ONLY_SIDES")) { setvbuf(stdout, nullptr, _IONBF, 0); try { testPatchSides(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); } judgeEnd(); std::printf("\n%d checks, %d failed\n", g_checks, g_fail); return g_fail ? 1 : 0; }
  if (std::getenv("TB_ONLY_TANGENT")) { setvbuf(stdout, nullptr, _IONBF, 0); try { testTangent(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); } judgeEnd(); std::printf("\n%d checks, %d failed\n", g_checks, g_fail); return g_fail ? 1 : 0; }
  if (std::getenv("TB_ONLY_THROUGH")) { setvbuf(stdout, nullptr, _IONBF, 0); try { testThrough(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); } judgeEnd(); std::printf("\n%d checks, %d failed\n", g_checks, g_fail); return g_fail ? 1 : 0; }
  if (std::getenv("TB_ONLY_LINES")) { setvbuf(stdout, nullptr, _IONBF, 0); try { testLines(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); } judgeEnd(); std::printf("\n%d checks, %d failed\n", g_checks, g_fail); return g_fail ? 1 : 0; }
  if (std::getenv("TB_ONLY_NARROW")) { setvbuf(stdout, nullptr, _IONBF, 0); try { testNarrow(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); } judgeEnd(); std::printf("\n%d checks, %d failed\n", g_checks, g_fail); return g_fail ? 1 : 0; }
  if (std::getenv("TB_ONLY_APART")) { setvbuf(stdout, nullptr, _IONBF, 0); try { testApart(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); } judgeEnd(); std::printf("\n%d checks, %d failed\n", g_checks, g_fail); return g_fail ? 1 : 0; }
  if (std::getenv("TB_ONLY_UNITS")) { setvbuf(stdout, nullptr, _IONBF, 0); try { testUnits(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); } judgeEnd(); std::printf("\n%d checks, %d failed\n", g_checks, g_fail); return g_fail ? 1 : 0; }
  if (std::getenv("TB_ONLY_CORNERS")) { setvbuf(stdout, nullptr, _IONBF, 0); try { testCorners(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); } judgeEnd(); std::printf("\n%d checks, %d failed\n", g_checks, g_fail); return g_fail ? 1 : 0; }
  if (std::getenv("TB_ONLY_CURVED")) { setvbuf(stdout, nullptr, _IONBF, 0); try { testCurved(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); } judgeEnd(); std::printf("\n%d checks, %d failed\n", g_checks, g_fail); return g_fail ? 1 : 0; }
  try { testKnown(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testPoints(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testDegenerate(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testReferees(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testPlanes(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testTangent(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testSmall(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testFlush(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testCurved(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testCorners(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testUnits(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testThrough(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testLines(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testNarrow(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testApart(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testAlong(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testPatchSides(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testFaster(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testPlaneSize(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testTouchLine(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testTouchApart(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testCusp(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testSeamCross(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testSeamRuns(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testPoles(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testLinePoint(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testNear(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testCurvedRings(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testRegions(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testNoEnd(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testSolidsApart(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  // (the last step of every cut and Boolean of this suite: how often a face was in parts, and how often the lines did not tell - with the words)
  std::printf("[the whole suite] faces of two or more rings asked %lld, held as several faces %lld (%lld faces), not told %lld\n", tbSplitAsked()[0], tbSplitAsked()[1], tbSplitAsked()[2], tbSplitAsked()[3]);
  for (const auto& kv : tbSplitWhy()) std::printf("    not told x%lld: %.170s\n", kv.second, kv.first.c_str());
  judgeEnd(); std::printf("\n%d checks, %d failed\n", g_checks, g_fail);
  return g_fail ? 1 : 0;
}
