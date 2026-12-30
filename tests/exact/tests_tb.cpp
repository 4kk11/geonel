// tests_tb.cpp — B-reps of trimmed faces built directly (tb.hpp): every face a surface and its rings, every edge the
// exact intersection curve of two surfaces, every vertex the exact point of three; and such a B-rep cut by a plane.
// Judged by (1) closed formulas for the volumes of the solids and of their parts; (2) what must be refused (edges
// where the faces touch, rings that do not close, wrong sides, planes through a vertex, along an edge, in a face);
// (3) independent referees for families and random planes: the kernel's other ways for the same shapes - the cut of
// a whole NURBS solid (nurbs_cut.hpp) and the Boolean of whole solids (nurbs_csg.hpp) -, the closed formula for a
// box and a half-space, and identities between the volumes of different cuts.
#include "geonel/exact/tb.hpp"
#include "geonel/exact/nurbs_csg.hpp"
#include "geonel/exact/nurbs_cut.hpp"
#include <chrono>
#include <cstdio>
#include <random>
using namespace geonel::exact;
#ifndef RANDOM_N
#define RANDOM_N 12  // how many random planes per solid (the suite's own measure; `make test-fast` and `make sanitize` give a smaller one)
#endif

static int g_fail = 0, g_checks = 0;
#define CHECK(cond) do { ++g_checks; if (!(cond)) { ++g_fail; std::printf("  FAIL %s:%d  %s\n", __FILE__, __LINE__, #cond); } } while (0)
// (2026-12-20) the referee by points (tb_judge.hpp) where a cut or an operation is judged by nothing but sums of the kernel's own volumes
#include "tb_judge.hpp"
static geonel::exact::TbJudgeSuite g_pts;
static Q q(long long a, long long b = 1) { return Q(BigInt(a), BigInt(b)); }
static V3 v3(Q x, Q y, Q z) { return V3(x, y, z); }
static bool near(double a, double b, double eps = 1e-9) { return std::fabs(a - b) <= eps * std::max(1.0, std::fabs(b)); }
static const double PI = std::acos(-1.0);
static const V3 O = v3(q(0), q(0), q(0)), EX = v3(q(1), q(0), q(0)), EY = v3(q(0), q(1), q(0)), EZ = v3(q(0), q(0), q(1));
static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
typedef std::array<double, 3> P3;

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

// ---------------------------------------------------------------- the solids, as they are described to tbBuild
// a cylinder of radius r round the z axis, between z = z0 and z = z1 (the tube is longer than that)
static TbSpec cylinderSpec(const Q& r, const Q& z0, const Q& z1) {
  TbSpec sp; const double rd = r.toDouble();
  sp.surfaces.push_back(extrude(circleAt(v3(q(0), q(0), z0 - q(1)), EX, EY, r), EZ * (z1 - z0 + q(2))).patches());
  sp.surfaces.push_back({tbPlane(EZ, z0, O, 3 * rd + 3, 1)}); sp.surfaces.push_back({tbPlane(EZ, z1, O, 3 * rd + 3, 2)});
  sp.faces = {{0, 1}, {1, -1}, {2, 1}};
  sp.edges.push_back(closedEdge(0, 1, 1, -1, circlePts({0, 0, z0.toDouble()}, {1, 0, 0}, {0, 1, 0}, rd)));
  sp.edges.push_back(closedEdge(0, 2, -1, -1, circlePts({0, 0, z1.toDouble()}, {1, 0, 0}, {0, 1, 0}, rd)));
  return sp;
}
// the box [0, a] x [0, b] x [0, c]: six planes, twelve edges, eight vertices
static TbSpec boxSpec(const Q& a, const Q& b, const Q& c) {
  TbSpec sp; const Q len[3] = {a, b, c}; const V3 ax[3] = {EX, EY, EZ}; const V3 mid(a * q(1, 2), b * q(1, 2), c * q(1, 2));
  const double reach = a.toDouble() + b.toDouble() + c.toDouble();
  for (int k = 0; k < 3; ++k) for (int hi = 0; hi < 2; ++hi) { sp.surfaces.push_back({tbPlane(ax[k], hi ? len[k] : q(0), mid, reach, 2 * k + hi)}); sp.faces.push_back({2 * k + hi, hi ? 1 : -1}); }
  for (int v = 0; v < 8; ++v) sp.verts.push_back({(v & 1) ? a.toDouble() : 0.0, (v & 2) ? b.toDouble() : 0.0, (v & 4) ? c.toDouble() : 0.0});
  for (int A = 0; A < 3; ++A) for (int B = A + 1; B < 3; ++B) for (int ha = 0; ha < 2; ++ha) for (int hb = 0; hb < 2; ++hb) {
    const int C = 3 - A - B; TbSpecEdge e; e.f0 = 2 * A + ha; e.f1 = 2 * B + hb; e.side0 = hb ? -1 : 1; e.side1 = ha ? -1 : 1;
    e.v0 = (ha << A) | (hb << B); e.v1 = e.v0 | (1 << C);
    for (int i = 0; i <= 4; ++i) { P3 x; for (size_t k = 0; k < 3; ++k) x[k] = sp.verts[(size_t)e.v0][k] + (sp.verts[(size_t)e.v1][k] - sp.verts[(size_t)e.v0][k]) * i / 4.0; e.guide.push_back(x); }
    sp.edges.push_back(e);
  }
  return sp;
}
// the graph z = h0 + k (x^2 + y^2) over the square [-L, L]^2, as one patch of degree 2 x 2 (its normal looks up)
static BezierPatch paraboloid(const Q& L, const Q& h0, const Q& k) {
  BezierPatch P; P.du = P.dv = 2; P.u0 = P.v0 = q(0); P.u1 = P.v1 = q(1); const Q xs[3] = {-L, q(0), L}, c2[3] = {q(1), q(-1), q(1)};
  for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) P.h.push_back(toH(v3(xs[i], xs[j], h0 + k * L * L * (c2[i] + c2[j])), q(1)));
  return P;
}
// a tube of radius 1 round the z axis, closed by two domes: z = 2 - (x^2 + y^2) / 2 above, z = -2 + (x^2 + y^2) / 2 below
// (each dome one patch: its rim crosses no side of that patch). The volume is 7 pi / 2.
static TbSpec capsuleSpec() {
  TbSpec sp;
  sp.surfaces.push_back(extrude(circleAt(v3(q(0), q(0), q(-3)), EX, EY, q(1)), EZ * q(6)).patches());
  sp.surfaces.push_back({paraboloid(q(3, 2), q(2), q(-1, 2))}); sp.surfaces.push_back({paraboloid(q(3, 2), q(-2), q(1, 2))});
  sp.faces = {{0, 1}, {1, 1}, {2, -1}};
  sp.edges.push_back(closedEdge(0, 1, -1, -1, circlePts({0, 0, 1.5}, {1, 0, 0}, {0, 1, 0}, 1)));
  sp.edges.push_back(closedEdge(0, 2, 1, -1, circlePts({0, 0, -1.5}, {1, 0, 0}, {0, 1, 0}, 1)));
  return sp;
}
// the part of the ball of radius 1 round the origin above the plane z = h
static TbSpec sphereCapSpec(const Q& h) {
  TbSpec sp; const double hd = h.toDouble();
  sp.surfaces.push_back(revolve(halfCircle(O, q(1)), O, EZ).patches()); sp.surfaces.push_back({tbPlane(EZ, h, O, 4, 1)});
  const int sg = signFrom(sp.surfaces[0], {0, 0, 0});
  sp.faces = {{0, sg}, {1, -1}};
  sp.edges.push_back(closedEdge(0, 1, 1, -sg, circlePts({0, 0, hd}, {1, 0, 0}, {0, 1, 0}, std::sqrt(1 - hd * hd))));
  return sp;
}
// the part of the torus (R = 2, r = 1/2, round the z axis) between the half planes through the axis along (2, 1, 0)
// and along (1, 2, 0): two discs and the piece of the tube between them. Each of the two planes meets the torus in a
// second circle, on the far side of the axis - a branch of the intersection that is no edge.
static const double TORUS_ANGLE = std::atan2(3.0, 4.0);  // atan 2 - atan 1/2
static TbSpec torusSectorSpec() {
  TbSpec sp; const double s5 = std::sqrt(5.0);
  sp.surfaces.push_back(revolve(circleAt(v3(q(2), q(0), q(0)), EX, EZ, q(1, 2)), O, EZ).patches());
  sp.surfaces.push_back({tbPlane(v3(q(1), q(-2), q(0)), q(0), O, 4, 1)}); sp.surfaces.push_back({tbPlane(v3(q(2), q(-1), q(0)), q(0), O, 4, 2)});
  int sg; { const tb_detail::PatchD D(sp.surfaces[0][0]); double X[3]; D.eval(0.4, 0.6, X); const double rho = std::hypot(X[0], X[1]); sg = signFrom(sp.surfaces[0], {2 * X[0] / rho, 2 * X[1] / rho, 0}); }  // (from the middle of the tube)
  sp.faces = {{0, sg}, {1, 1}, {2, -1}};
  sp.edges.push_back(closedEdge(0, 1, -1, -sg, circlePts({4 / s5, 2 / s5, 0}, {2 / s5, 1 / s5, 0}, {0, 0, 1}, 0.5)));
  sp.edges.push_back(closedEdge(0, 2, 1, -sg, circlePts({2 / s5, 4 / s5, 0}, {1 / s5, 2 / s5, 0}, {0, 0, 1}, 0.5)));
  return sp;
}
// the cylinder of radius 1/2 round the z axis inside the ball of radius 1 round (cx, cy, 0): a piece of the tube and two
// pieces of the sphere (two faces of one surface), two closed edges that lie in no plane
static TbSpec ballCylinderSpec(const Q& cx, const Q& cy) {
  TbSpec sp; const V3 c = v3(cx, cy, q(0)); const double xd = cx.toDouble(), yd = cy.toDouble();
  sp.surfaces.push_back(extrude(circleAt(v3(q(0), q(0), q(-2)), EX, EY, q(1, 2)), EZ * q(4)).patches());
  sp.surfaces.push_back(revolve(halfCircle(c, q(1)), c, EZ).patches());
  const int sg = signFrom(sp.surfaces[1], {xd, yd, 0});
  sp.faces = {{0, 1}, {1, sg}, {1, sg}};
  for (int top = 0; top < 2; ++top) {
    std::vector<P3> g; for (int i = 0; i < 96; ++i) { const double t = 2 * PI * i / 96, x = 0.5 * std::cos(t), y = 0.5 * std::sin(t); g.push_back({x, y, (top ? 1 : -1) * std::sqrt(1 - (x - xd) * (x - xd) - (y - yd) * (y - yd))}); }
    sp.edges.push_back(closedEdge(0, 1 + (1 - top), -sg, -1, g));
  }
  return sp;
}

static bool refused(const std::function<void()>& f, const char* what, std::string* why = nullptr) {
  try { f(); } catch (const BoolError& e) { if (why) *why = e.what(); if (e.stage == "internal") std::printf("    %s: %s\n", what, e.what()); return e.stage == "unsupported" || e.stage == "input"; }
  std::printf("    %s: not refused\n", what); return false;
}
static void show(const char* name, const TbSolid& T, double expect) {
  const TbCounts c = tbCounts(T); const TbVolume v = tbVolume(T);
  std::printf("  %-34s faces %zu edges %zu vertices %zu  volume %.12g  (three ways within %.1e; formula %.12g, off by %.1e)\n", name, c.faces, c.edges, c.vertices, v.mean(), v.spread(), expect, v.mean() - expect);
}
static double vol(const TbSolid& T) { return T.faces.empty() ? 0 : tbVolume(T).mean(); }
// the area of the part z < h of a disc of radius r round z = 0
static double discBelow(double r, double h) { return PI * r * r - (r * r * std::acos(h / r) - h * std::sqrt(r * r - h * h)); }

// ---------------------------------------------------------------- 1. known solutions
static void testKnown() {
  std::printf("[known solutions: the solids and their parts against closed formulas]\n");
  double t0 = now();
  { // the cylinder
    const TbSolid T = tbBuild(cylinderSpec(q(1), q(0), q(2))); const TbCounts c = tbCounts(T); const TbVolume v = tbVolume(T);
    show("cylinder", T, 2 * PI); CHECK(c.faces == 3 && c.edges == 2 && c.vertices == 0); CHECK(near(v.mean(), 2 * PI)); CHECK(v.spread() < 1e-10);
    const auto a = tbCut(T, v3(q(1), q(0), q(2)), q(2));  // x + 2 z = 2: between the two caps
    show("  cut aslant, below", a[0], PI); show("  cut aslant, above", a[1], PI);
    CHECK(near(vol(a[0]), PI) && near(vol(a[1]), PI)); CHECK(tbCounts(a[0]).faces == 3 && tbCounts(a[0]).edges == 2 && tbCounts(a[0]).vertices == 0);
    const auto b = tbCut(T, EX, q(1, 3));  // through both caps
    const double seg = std::acos(1.0 / 3) - (1.0 / 3) * std::sqrt(1 - 1.0 / 9);
    show("  cut by x = 1/3, x < 1/3", b[0], 2 * (PI - seg)); show("  cut by x = 1/3, x > 1/3", b[1], 2 * seg);
    CHECK(near(vol(b[0]), 2 * (PI - seg)) && near(vol(b[1]), 2 * seg)); CHECK(tbCounts(b[1]).faces == 4 && tbCounts(b[1]).edges == 6 && tbCounts(b[1]).vertices == 4);
    const auto m = tbCut(T, EZ, q(5));  // misses
    CHECK(m[1].faces.empty() && near(vol(m[0]), 2 * PI));
    const auto b2 = tbCut(b[1], EZ, q(1, 2));  // a part cut again: through its flat face in the plane x = 1/3
    show("    and that by z = 1/2, below", b2[0], seg / 2); CHECK(near(vol(b2[0]), seg / 2) && near(vol(b2[1]), 3 * seg / 2)); CHECK(tbCounts(b2[0]).faces == 4 && tbCounts(b2[0]).vertices == 4);
  }
  { // the box
    const TbSolid T = tbBuild(boxSpec(q(2), q(3), q(5))); const TbCounts c = tbCounts(T);
    show("box", T, 30); CHECK(c.faces == 6 && c.edges == 12 && c.vertices == 8); CHECK(near(vol(T), 30));
    const auto a = tbCut(T, v3(q(1), q(1), q(1)), q(1));  // a corner
    show("  a corner cut off", a[0], 1.0 / 6); CHECK(near(vol(a[0]), 1.0 / 6) && near(vol(a[1]), 30 - 1.0 / 6)); CHECK(tbCounts(a[0]).faces == 4 && tbCounts(a[0]).edges == 6 && tbCounts(a[0]).vertices == 4); CHECK(tbCounts(a[1]).faces == 7 && tbCounts(a[1]).edges == 15 && tbCounts(a[1]).vertices == 10);
    const auto b = tbCut(T, v3(q(1), q(0), q(1)), q(3));  // a prism: the triangle x + z > 3 in [0, 2] x [0, 5] has no points... x + z < 3
    const double tri = 2 * 5 - 0.5 * 2 * 2 - 2 * 2;  // the part x + z < 3 of the rectangle [0, 2] x [0, 5]: the trapezium below the line
    show("  cut by x + z = 3, below", b[0], 3 * tri); CHECK(near(vol(b[0]), 3 * tri) && near(vol(b[0]) + vol(b[1]), 30));
  }
  { // the tube with two domes
    const TbSolid T = tbBuild(capsuleSpec()); const TbCounts c = tbCounts(T); const TbVolume v = tbVolume(T);
    show("tube with two domes", T, 3.5 * PI); CHECK(c.faces == 3 && c.edges == 2); CHECK(near(v.mean(), 3.5 * PI)); CHECK(v.spread() < 1e-10);
    const auto a = tbCut(T, EZ, q(7, 4));  // through the upper dome only: a closed curve inside one patch
    show("  cut by z = 7/4, above", a[1], PI / 16); CHECK(near(vol(a[1]), PI / 16) && near(vol(a[0]), 3.5 * PI - PI / 16)); CHECK(tbCounts(a[1]).faces == 2 && tbCounts(a[1]).edges == 1); CHECK(tbCounts(a[0]).faces == 4 && tbCounts(a[0]).edges == 3);
    const auto b = tbCut(T, EX, q(1, 3));  // through the tube and both domes
    double ref = 0; { const int n = 4000; const double te = std::acos(1.0 / 3); auto f = [](double t) { const double cs = std::cos(t), sn = std::sin(t); return 2 * (2 * sn * (2 - 0.5 * cs * cs) - sn * sn * sn / 3) * sn; };
      for (int i = 0; i <= n; ++i) ref += f(te * i / n) * (i == 0 || i == n ? 1 : i % 2 ? 4 : 2); ref *= te / n / 3; }
    show("  cut by x = 1/3, x > 1/3", b[1], ref); CHECK(near(vol(b[1]), ref) && near(vol(b[0]), 3.5 * PI - ref)); CHECK(tbCounts(b[1]).faces == 4 && tbCounts(b[1]).vertices == 4);
  }
  { // the cap of a ball
    const TbSolid T = tbBuild(sphereCapSpec(q(1, 3))); const double V = PI * (2.0 / 3) * (2.0 / 3) * (2 + 1.0 / 3) / 3;
    show("cap of a ball (z > 1/3)", T, V); CHECK(tbCounts(T).faces == 2 && tbCounts(T).edges == 1); CHECK(near(vol(T), V));
    const auto a = tbCut(T, EZ, q(2, 3)); const double V2 = PI * (1.0 / 3) * (1.0 / 3) * (2 + 2.0 / 3) / 3;
    show("  cut by z = 2/3, above", a[1], V2); CHECK(near(vol(a[1]), V2) && near(vol(a[0]), V - V2));
    // (aslant, through the flat face: here only that the two parts make the whole, and what they are made of)
    const auto b = tbCut(T, v3(q(1), q(0), q(2)), q(6, 5));
    show("  cut by x + 2 z = 6/5, both parts", b[0], V - vol(b[1])); CHECK(near(vol(b[0]) + vol(b[1]), V)); CHECK(g_pts.cut(T, v3(q(1), q(0), q(2)), q(6, 5), b, "a cap of a ball cut aslant")); CHECK(tbCounts(b[0]).faces == 3 && tbCounts(b[0]).vertices == 2 && tbCounts(b[1]).faces == 3);
  }
  { // the piece of a torus
    const TbSolid T = tbBuild(torusSectorSpec()); const double V = TORUS_ANGLE * PI * 2 * 0.25;
    show("piece of a torus", T, V); CHECK(tbCounts(T).faces == 3 && tbCounts(T).edges == 2); CHECK(near(vol(T), V));
    const auto a = tbCut(T, EZ, q(1, 8)); const double Vb = TORUS_ANGLE * 2 * discBelow(0.5, 0.125);
    show("  cut by z = 1/8, below", a[0], Vb); CHECK(near(vol(a[0]), Vb) && near(vol(a[1]), V - Vb)); CHECK(tbCounts(a[0]).faces == 4 && tbCounts(a[0]).vertices == 4);
    const auto b = tbCut(T, v3(q(1), q(-1), q(0)), q(0));  // the plane through the axis that halves the piece
    show("  cut in two halves", b[0], V / 2); CHECK(near(vol(b[0]), V / 2) && near(vol(b[1]), V / 2));
  }
  std::printf("  (%.1f s)\n", now() - t0);
}

// ---------------------------------------------------------------- 2. what must be refused
static void testRefused() {
  std::printf("[refused: touching faces, rings that do not close, wrong sides, planes through a vertex or along a face]\n");
  std::string why;
  { // a plane that touches the tube along a line, given as an edge
    TbSpec sp = cylinderSpec(q(1), q(0), q(2)); sp.surfaces.push_back({tbPlane(EX, q(1), O, 6, 3)}); sp.faces.push_back({3, 1});
    TbSpecEdge e; e.f0 = 0; e.f1 = 3; e.side0 = -1; e.side1 = -1; for (int i = 0; i <= 8; ++i) e.guide.push_back({1, 0, 0.25 * i}); e.v0 = e.v1 = -1; sp.edges.push_back(e);
    CHECK(refused([&] { tbBuild(sp); }, "a tangent edge", &why)); std::printf("  a tangent edge: %s\n", why.c_str());
  }
  { TbSpec sp = boxSpec(q(2), q(3), q(5)); sp.edges.pop_back(); CHECK(refused([&] { tbBuild(sp); }, "a ring that does not close", &why)); std::printf("  an edge left out: %s\n", why.c_str()); }
  { TbSpec sp = boxSpec(q(2), q(3), q(5)); sp.edges[3].side0 = -sp.edges[3].side0; CHECK(refused([&] { tbBuild(sp); }, "a wrong side", &why)); std::printf("  a face on the wrong side of an edge: %s\n", why.c_str()); }
  { TbSpec sp = cylinderSpec(q(1), q(0), q(2)); for (auto& f : sp.faces) f.second = -f.second; CHECK(refused([&] { tbBuild(sp); }, "inside out", &why)); std::printf("  inside out: %s\n", why.c_str()); }
  { TbSpec sp = cylinderSpec(q(1), q(0), q(2)); for (auto& g : sp.edges[1].guide) g[2] += 0.01; CHECK(refused([&] { tbBuild(sp); }, "points off the curve", &why)); std::printf("  the points of an edge off the curve: %s\n", why.c_str()); }
  { TbSpec sp = cylinderSpec(q(1), q(0), q(2)); sp.edges[1].guide = sp.edges[0].guide; sp.edges[1].f1 = 1; sp.faces.pop_back(); CHECK(refused([&] { tbBuild(sp); }, "two edges on one curve", &why)); std::printf("  two edges on one curve: %s\n", why.c_str()); }
  { TbSpec sp = boxSpec(q(2), q(3), q(5)); sp.verts[5][0] += 0.01; CHECK(refused([&] { tbBuild(sp); }, "a vertex off the point", &why)); std::printf("  a vertex off the point of its three surfaces: %s\n", why.c_str()); }
  { TbSpec sp = capsuleSpec(); sp.surfaces[1] = {paraboloid(q(3, 2), q(-1), q(1))};  // z = -1 + x^2 + y^2 meets the tube at z = 0, not where the points of the edge are
    CHECK(refused([&] { tbBuild(sp); }, "no curve where the edge is", &why)); std::printf("  no curve where the edge is said to be: %s\n", why.c_str()); }
  const TbSolid box = tbBuild(boxSpec(q(2), q(3), q(5))), cyl = tbBuild(cylinderSpec(q(1), q(0), q(2)));
  CHECK(refused([&] { tbCut(box, v3(q(1), q(-1), q(-1)), q(2)); }, "a plane through a vertex", &why)); std::printf("  a plane through a vertex: %s\n", why.c_str());
  CHECK(refused([&] { tbCut(box, v3(q(0), q(1), q(-1)), q(0)); }, "a plane along an edge", &why)); std::printf("  a plane along an edge: %s\n", why.c_str());
  CHECK(refused([&] { tbCut(box, EX, q(0)); }, "a plane of a face", &why)); std::printf("  the plane of a face: %s\n", why.c_str());
  CHECK(refused([&] { tbCut(box, v3(q(1), q(1), q(0)), q(2)); }, "a plane through two vertices of the top", &why));
  CHECK(refused([&] { tbCut(cyl, EX, q(1)); }, "a plane that touches the tube", &why)); std::printf("  a plane that touches the tube: %s\n", why.c_str());
  CHECK(refused([&] { tbCut(cyl, O, q(1)); }, "no normal"));
  { const TbSolid cap = tbBuild(sphereCapSpec(q(1, 3))); CHECK(refused([&] { tbCut(cap, v3(q(3), q(1), q(0)), q(0)); }, "a plane through a pole", &why)); std::printf("  a plane through the pole of a sphere: %s\n", why.c_str()); }
  // (and what is refused is refused before anything is returned: the solids are as they were)
  CHECK(near(vol(box), 30) && near(vol(cyl), 2 * PI));
}

// ---------------------------------------------------------------- 3. independent referees
// the volume of the part n . x < d of the box [0, a] x [0, b] x [0, c] (all components of n non-zero): the closed formula
static double boxBelow(const double len[3], double n[3], double d) {
  for (int k = 0; k < 3; ++k) if (n[k] < 0) { d -= n[k] * len[k]; n[k] = -n[k]; }  // (mirror the axis)
  double s = 0;
  for (int v = 0; v < 8; ++v) { double t = d; int bits = 0; for (int k = 0; k < 3; ++k) if (v >> k & 1) { t -= n[k] * len[k]; ++bits; } if (t > 0) s += (bits % 2 ? -1 : 1) * t * t * t; }
  return s / (6 * n[0] * n[1] * n[2]);
}
struct Tally { int cut = 0, refusedN = 0; double worst = 0; std::map<std::string, int> why; };
static void report(const char* name, const Tally& t) {
  std::printf("  %-28s %d cuts solved, %d refused; the worst difference %.1e\n", name, t.cut, t.refusedN, t.worst);
  for (const auto& kv : t.why) std::printf("      refused x%d: %s\n", kv.second, kv.first.c_str());
}
static void testReferees() {
  std::printf("[independent referees: other ways of the kernel for the same shapes, a closed formula, identities]\n");
  std::mt19937 rng(20261208); auto ri = [&](int lo, int hi) { return (int)(rng() % (unsigned)(hi - lo + 1)) + lo; };
  double t0 = now();
  { // the cylinder against the cut of the whole NURBS solid (nurbs_cut.hpp: another representation, another classification)
    const TbSolid T = tbBuild(cylinderSpec(q(1), q(0), q(2))); const NurbsSolid S = extrusionSolid(circleAt(O, EX, EY, q(1)), EZ * q(2)); Tally t;
    for (int it = 0; it < 2 * RANDOM_N; ++it) {
      const V3 n = v3(q(ri(-5, 5)), q(ri(-5, 5)), q(ri(1, 5))); const Q d = dot(n, v3(q(ri(-60, 60), 97), q(ri(-60, 60), 97), q(ri(20, 170), 97)));
      std::array<TbSolid, 2> p; try { p = tbCut(T, n, d); } catch (const BoolError& e) { if (e.stage == "internal") { CHECK(false); std::printf("    %s\n", e.what()); } ++t.refusedN; ++t.why[e.what()]; continue; }
      PlaneSplit sp; try { sp = splitByPlane(S, n, d); } catch (const std::exception&) { continue; }
      ++t.cut; const double e0 = std::fabs(vol(p[0]) - sp.volumeBelow), e1 = std::fabs(vol(p[1]) - sp.volumeAbove); t.worst = std::max(t.worst, std::max(e0, e1));
      CHECK(e0 < 1e-6 && e1 < 1e-6); CHECK(near(vol(p[0]) + vol(p[1]), 2 * PI));
    }
    report("cylinder, random planes", t); CHECK(t.cut >= RANDOM_N); std::printf("  (%.1f s)\n", now() - t0); t0 = now();
  }
  { // the box against the closed formula for a box and a half-space
    const double len[3] = {2, 3, 5}; const TbSolid T = tbBuild(boxSpec(q(2), q(3), q(5))); Tally t;
    for (int it = 0; it < 3 * RANDOM_N; ++it) {
      int c[3]; for (int k = 0; k < 3; ++k) { c[k] = ri(1, 7); if (rng() & 1) c[k] = -c[k]; }
      const V3 n = v3(q(c[0]), q(c[1]), q(c[2])); const Q d = dot(n, v3(q(ri(10, 180), 97), q(ri(10, 280), 97), q(ri(10, 470), 97)));
      std::array<TbSolid, 2> p; try { p = tbCut(T, n, d); } catch (const BoolError& e) {
        // (refused only for a reason: the plane passes through a vertex of the box - exactly)
        bool through = false; for (int v = 0; v < 8; ++v) if (dot(n, v3(q(v & 1 ? 2 : 0), q(v & 2 ? 3 : 0), q(v & 4 ? 5 : 0))) == d) through = true;
        CHECK(e.stage == "unsupported" && through); if (!through) std::printf("    %s\n", e.what()); ++t.refusedN; ++t.why[e.what()]; continue; }
      double nd[3] = {(double)c[0], (double)c[1], (double)c[2]}; const double ref = boxBelow(len, nd, d.toDouble());
      ++t.cut; const double e0 = std::fabs(vol(p[0]) - ref), e1 = std::fabs(vol(p[1]) - (30 - ref)); t.worst = std::max(t.worst, std::max(e0, e1)); CHECK(e0 < 1e-9 && e1 < 1e-9);
    }
    report("box, random planes", t); CHECK(t.cut >= 2 * RANDOM_N); std::printf("  (%.1f s)\n", now() - t0); t0 = now();
  }
  { // the cylinder in a ball: against the Boolean of the two whole solids (nurbs_csg.hpp), for a family of balls
    const NurbsSolid cylS = extrusionSolid(circleAt(v3(q(0), q(0), q(-2)), EX, EY, q(1, 2)), EZ * q(4)); double worst = 0; int n = 0;
    const Q cs[4][2] = {{q(1, 5), q(1, 7)}, {q(-1, 4), q(1, 9)}, {q(1, 11), q(-2, 5)}, {q(3, 10), q(1, 3)}};
    for (const auto& c : cs) {
      const TbSolid T = tbBuild(ballCylinderSpec(c[0], c[1])); const TbCounts tc = tbCounts(T); const TbVolume v = tbVolume(T);
      const NurbsCsg R = booleanMany({solidOfRevolution(halfCircle(v3(c[0], c[1], q(0)), q(1)), v3(c[0], c[1], q(0)), EZ), cylS}, [](unsigned b) { return b == 3; });
      std::set<int> of; for (const CsgFace& f : R.faces) of.insert(f.solid);
      worst = std::max(worst, std::fabs(v.mean() - R.volume)); ++n;
      CHECK(tc.faces == 3 && tc.edges == 2 && tc.vertices == 0); CHECK(v.spread() < 1e-9); CHECK(R.closed && R.genus == 0 && of.size() == 2); CHECK(std::fabs(v.mean() - R.volume) < 2e-6);
      // (and a cut of it: the two parts make the whole; the lower part cut again at the same height from the other side is nothing)
      const auto p = tbCut(T, v3(q(1), q(2), q(7)), q(1, 3)); CHECK(near(vol(p[0]) + vol(p[1]), v.mean())); CHECK(g_pts.cut(T, v3(q(1), q(2), q(7)), q(1, 3), p, "a cylinder in a ball, cut", 4, 8));
    }
    std::printf("  cylinder in a ball, %d balls: the worst difference to the Boolean of the two whole solids %.1e\n", n, worst); std::printf("  (%.1f s)\n", now() - t0); t0 = now();
  }
  { // identities: a part cut again by a parallel plane is the part of the whole below the lower plane; random planes on the curved solids
    struct S { const char* name; TbSolid T; double V; };
    std::vector<S> ss; ss.push_back({"tube with two domes", tbBuild(capsuleSpec()), 3.5 * PI}); ss.push_back({"piece of a torus", tbBuild(torusSectorSpec()), TORUS_ANGLE * PI * 0.5}); ss.push_back({"cap of a ball", tbBuild(sphereCapSpec(q(1, 3))), PI * (4.0 / 9) * (7.0 / 3) / 3});
    const V3 at[3] = {O, v3(q(13, 10), q(13, 10), q(0)), v3(q(0), q(0), q(3, 5))};
    for (size_t si = 0; si < ss.size(); ++si) {
      Tally t;
      for (int it = 0; it < RANDOM_N; ++it) {
        const V3 n = v3(q(ri(-4, 4)), q(ri(-4, 4)), q(ri(1, 4))); const V3 x = at[si] + v3(q(ri(-30, 30), 97), q(ri(-30, 30), 97), q(ri(-30, 30), 97)); const Q d = dot(n, x), d2 = d - dot(n, n) * q(ri(3, 9), 100);
        try {
          const auto p = tbCut(ss[si].T, n, d); const auto lower = tbCut(ss[si].T, n, d2);
          ++t.cut; t.worst = std::max(t.worst, std::fabs(vol(p[0]) + vol(p[1]) - ss[si].V)); CHECK(near(vol(p[0]) + vol(p[1]), ss[si].V)); CHECK(vol(lower[0]) < vol(p[0]) + 1e-12); CHECK(g_pts.cut(ss[si].T, n, d, p, ss[si].name, 4, 8));
          if (p[0].faces.empty()) continue;
          const auto again = tbCut(p[0], n, d2);
          t.worst = std::max(t.worst, std::fabs(vol(again[0]) - vol(lower[0]))); CHECK(near(vol(again[0]), vol(lower[0]))); CHECK(near(vol(again[0]) + vol(again[1]), vol(p[0]))); if (it % 3 == 0) CHECK(g_pts.cut(p[0], n, d2, again, ss[si].name, 3, 6));
        } catch (const BoolError& e) { if (e.stage == "internal") { CHECK(false); std::printf("    %s\n", e.what()); } ++t.refusedN; ++t.why[e.what()]; }
      }
      report(ss[si].name, t); CHECK(2 * t.cut >= RANDOM_N); std::printf("  (%.1f s)\n", now() - t0); t0 = now();
    }
  }
}

// ---------------------------------------------------------------- vertices of four or more surfaces (corners)
// A solid of flat faces as the old planar engine has it (brep.hpp: exact vertices, loops round the faces), as a
// description for tbBuild: one plane per face, one edge for every side that two faces share. The referees of this
// part are that engine's exact volume() and its exact Boolean with a block - another implementation altogether.
static Solid hullOf(const std::vector<Plane>& hs) {  // the convex solid of the half-spaces n . x <= d (exact)
  Solid S; std::vector<std::set<int>> on; const size_t n = hs.size();
  for (size_t a = 0; a < n; ++a) for (size_t b = a + 1; b < n; ++b) for (size_t c = b + 1; c < n; ++c) {
    const Q det = dot(hs[a].n, cross(hs[b].n, hs[c].n)); if (det.sign() == 0) continue;
    const V3 X = (cross(hs[b].n, hs[c].n) * hs[a].d + cross(hs[c].n, hs[a].n) * hs[b].d + cross(hs[a].n, hs[b].n) * hs[c].d) * (q(1) / det);
    bool in = true; for (const Plane& p : hs) if (p.d < dot(p.n, X)) in = false; if (!in) continue;
    bool known = false; for (const V3& y : S.verts) if (isZero(y - X)) known = true; if (known) continue;
    S.verts.push_back(X); }
  for (const Plane& p : hs) {
    std::vector<int> vs; for (size_t v = 0; v < S.verts.size(); ++v) if (dot(p.n, S.verts[v]) == p.d) vs.push_back((int)v);
    if (vs.size() < 3) continue;
    double c[3] = {0, 0, 0}; for (int v : vs) for (int k = 0; k < 3; ++k) c[k] += S.verts[(size_t)v][k].toDouble() / (double)vs.size();
    const double nd[3] = {p.n[0].toDouble(), p.n[1].toDouble(), p.n[2].toDouble()}; int ax = 0; for (int k = 1; k < 3; ++k) if (std::fabs(nd[k]) < std::fabs(nd[ax])) ax = k;
    double e[3] = {0, 0, 0}; e[ax] = 1; const double e1[3] = {nd[1] * e[2] - nd[2] * e[1], nd[2] * e[0] - nd[0] * e[2], nd[0] * e[1] - nd[1] * e[0]}, e2[3] = {nd[1] * e1[2] - nd[2] * e1[1], nd[2] * e1[0] - nd[0] * e1[2], nd[0] * e1[1] - nd[1] * e1[0]};
    auto ang = [&](int v) { double x = 0, y = 0; for (int k = 0; k < 3; ++k) { const double w = S.verts[(size_t)v][k].toDouble() - c[k]; x += w * e1[k]; y += w * e2[k]; } return std::atan2(y, x); };
    std::sort(vs.begin(), vs.end(), [&](int a, int b) { return ang(a) < ang(b); });
    addFace(S, {vs}); if (dot(S.faces.back().pl.n, p.n).sign() < 0) { S.faces.pop_back(); std::reverse(vs.begin(), vs.end()); addFace(S, {vs}); }
  }
  return S;
}
static TbSpec specOfSolid(const Solid& S) {
  TbSpec sp; double lo[3] = {1e300, 1e300, 1e300}, hi[3] = {-1e300, -1e300, -1e300};
  for (const V3& x : S.verts) { sp.verts.push_back({x[0].toDouble(), x[1].toDouble(), x[2].toDouble()}); for (int k = 0; k < 3; ++k) { lo[k] = std::min(lo[k], x[k].toDouble()); hi[k] = std::max(hi[k], x[k].toDouble()); } }
  const V3 mid(Q::fromDouble(0.5 * (lo[0] + hi[0])), Q::fromDouble(0.5 * (lo[1] + hi[1])), Q::fromDouble(0.5 * (lo[2] + hi[2]))); const double reach = hi[0] - lo[0] + hi[1] - lo[1] + hi[2] - lo[2];
  std::map<std::pair<int, int>, int> faceOf;
  for (size_t f = 0; f < S.faces.size(); ++f) { sp.surfaces.push_back({tbPlane(S.faces[f].pl.n, S.faces[f].pl.d, mid, reach, (int)f)}); sp.faces.push_back({(int)f, 1});
    for (const Loop& l : S.faces[f].loops) for (size_t k = 0; k < l.v.size(); ++k) faceOf[{l.v[k], l.v[(k + 1) % l.v.size()]}] = (int)f; }
  for (const auto& kv : faceOf) {
    const int a = kv.first.first, b = kv.first.second, f = kv.second; if (a > b) continue; const int g = faceOf.at({b, a});
    TbSpecEdge e; e.f0 = f; e.f1 = g; e.v0 = a; e.v1 = b; const V3 dir = S.verts[(size_t)b] - S.verts[(size_t)a];
    e.side0 = dot(S.faces[(size_t)g].pl.n, cross(S.faces[(size_t)f].pl.n, dir)).sign(); e.side1 = dot(S.faces[(size_t)f].pl.n, cross(S.faces[(size_t)g].pl.n, dir * q(-1))).sign();
    for (int i = 0; i <= 4; ++i) { P3 x; for (size_t k = 0; k < 3; ++k) x[k] = sp.verts[(size_t)a][k] + (sp.verts[(size_t)b][k] - sp.verts[(size_t)a][k]) * i / 4.0; e.guide.push_back(x); }
    sp.edges.push_back(e);
  }
  return sp;
}
// the part n . x <= d of a solid of flat faces, by the old engine: its exact Boolean with a block (a slab of the half-space)
static Q belowExact(const Solid& S, const V3& n, const Q& d) {
  std::vector<Plane> hs{{n, d}}; const V3 ax[3] = {EX, EY, EZ};
  for (int k = 0; k < 3; ++k) { hs.push_back({ax[k], q(1000003 + 7 * k, 1000)}); hs.push_back({ax[k] * q(-1), q(1000033 + 11 * k, 1000)}); }
  return volume(boolean(S, hullOf(hs), Op::Intersection));
}
static size_t cornersOf(const Solid& S, size_t* most = nullptr) {  // how many vertices of four or more faces
  std::vector<std::set<int>> at(S.verts.size()); for (size_t f = 0; f < S.faces.size(); ++f) for (const Loop& l : S.faces[f].loops) for (int v : l.v) at[(size_t)v].insert((int)f);
  size_t n = 0; if (most) *most = 0; for (const auto& s : at) { if (s.size() >= 4) ++n; if (most) *most = std::max(*most, s.size()); } return n;
}
static Solid pyramidOver(const std::vector<std::pair<Q, Q>>& base, const V3& apex) {  // the base in z = 0 (counterclockwise seen from above), the apex above it
  Solid S; for (const auto& p : base) S.verts.push_back(v3(p.first, p.second, q(0))); S.verts.push_back(apex); const int n = (int)base.size();
  std::vector<int> b; for (int i = n - 1; i >= 0; --i) b.push_back(i); addFace(S, {b});
  for (int i = 0; i < n; ++i) addFace(S, {{i, (i + 1) % n, n}});
  return S;
}
// A solid that is not convex: a wedge whose slope changes half way along it. Along the x axis the bottom z = 0 meets
// the slope z = y for x < 0 and the slope z = 2 y for x > 0: three planes round one line. At the origin they and the
// step x = 0 between the two slopes meet - four planes, and the bottom face runs straight on through that corner.
static Solid twoSlopes() {
  Solid S; const long long c[12][3] = {{-1, 0, 0}, {0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {-1, 1, 0}, {-1, 1, 1}, {0, 1, 1}, {0, 1, 2}, {1, 1, 2}, {0, 1, 0}, {0, 0, 0}, {0, 0, 0}};
  for (int i = 0; i < 9; ++i) S.verts.push_back(v3(q(c[i][0]), q(c[i][1]), q(c[i][2])));
  addFace(S, {{0, 4, 3, 2, 1}});     // z = 0 (looks down)
  addFace(S, {{0, 1, 6, 5}});        // z = y, x < 0
  addFace(S, {{1, 2, 8, 7}});        // z = 2 y, x > 0
  addFace(S, {{1, 7, 6}});           // x = 0 (looks to -x)
  addFace(S, {{4, 5, 6, 7, 8, 3}});  // y = 1
  addFace(S, {{0, 5, 4}});           // x = -1
  addFace(S, {{2, 3, 8}});           // x = 1
  return S;
}
static void testCorners() {
  std::printf("[vertices of four or more surfaces: pyramids, an octahedron, a cube cut through three corners, a bipyramid, a face that runs straight on through a corner]\n");
  double t0 = now();
  const V3 ax[3] = {EX, EY, EZ};
  struct K { const char* name; Solid S; double V; size_t corners, most; };
  std::vector<K> ks;
  ks.push_back({"square pyramid", hullOf({{EZ * q(-1), q(0)}, {v3(q(1), q(0), q(1)), q(1)}, {v3(q(-1), q(0), q(1)), q(1)}, {v3(q(0), q(1), q(1)), q(1)}, {v3(q(0), q(-1), q(1)), q(1)}}), 4.0 / 3, 1, 4});
  { std::vector<Plane> hs; for (int s = 0; s < 8; ++s) hs.push_back({v3(q(s & 1 ? 1 : -1), q(s & 2 ? 1 : -1), q(s & 4 ? 1 : -1)), q(1)}); ks.push_back({"octahedron", hullOf(hs), 4.0 / 3, 6, 4}); }
  { std::vector<Plane> hs; for (int k = 0; k < 3; ++k) { hs.push_back({ax[k], q(1)}); hs.push_back({ax[k] * q(-1), q(0)}); } hs.push_back({v3(q(1), q(1), q(1)), q(2)}); ks.push_back({"cube cut through three corners", hullOf(hs), 5.0 / 6, 3, 4}); }
  { const long long d5[5][2] = {{3, 0}, {1, 3}, {-2, 2}, {-3, -1}, {1, -3}}; std::vector<Plane> hs{{EZ * q(-1), q(0)}}; for (const auto& d : d5) hs.push_back({v3(q(d[0], 7), q(d[1], 7), q(1)), q(1)});
    const Solid S = hullOf(hs); ks.push_back({"pyramid of five sides", S, volume(S).toDouble(), 1, 5}); }
  { const long long d6[6][2] = {{4, 0}, {2, 3}, {-2, 3}, {-4, 1}, {-2, -3}, {2, -4}}; std::vector<Plane> hs; for (const auto& d : d6) for (int s : {1, -1}) hs.push_back({v3(q(d[0], 5), q(d[1], 5), q(s)), q(1)});
    const Solid S = hullOf(hs); ks.push_back({"bipyramid of six sides", S, volume(S).toDouble(), 8, 6}); }
  ks.push_back({"wedge of two slopes (not convex)", twoSlopes(), 1.5, 1, 4});
  for (const K& k : ks) {
    size_t most = 0; CHECK(cornersOf(k.S, &most) == k.corners && most == k.most); CHECK(near(volume(k.S).toDouble(), k.V, 1e-12));
    TbSolid T; try { T = tbBuild(specOfSolid(k.S)); } catch (const std::exception& e) { CHECK(false); std::printf("  %s: %s\n", k.name, e.what()); continue; }
    const TbCounts c = tbCounts(T); const TbVolume v = tbVolume(T); const Topo tp = analyze(k.S);
    std::printf("  %-34s faces %zu edges %zu vertices %zu, corners %zu (of up to %zu planes), volume %.12f (exact %.12f, spread %.1e)\n", k.name, c.faces, c.edges, c.vertices, T.corners.size(), most, v.mean(), k.V, v.spread());
    CHECK(c.faces == k.S.faces.size() && c.vertices == k.S.verts.size() && c.edges == tp.edges.size() && c.rings == c.faces); CHECK(T.corners.size() == k.corners); CHECK(near(v.mean(), k.V, 1e-10) && v.spread() < 1e-10);
    // every corner: the exact point is a vertex of the solid, and all its planes pass through it
    for (const TbCorner& cn : T.corners) { bool isVertex = false; for (const V3& x : k.S.verts) if (isZero(x - cn.X)) isVertex = true; CHECK(isVertex); CHECK(cn.surfaces.size() >= 4 && cn.surfaces.size() <= most);
      for (int s : cn.surfaces) { const nbool_detail::FlatPatch fl = nbool_detail::flatPatch(T.surfaces[(size_t)s][0]); CHECK(fl.flat && dot(fl.n, cn.X) == fl.d); } }
    // cuts: against the old engine's exact Boolean; the two parts make the whole; a plane through a corner is refused, one next to it is not
    const V3 ns[4] = {v3(q(1), q(2), q(3)), v3(q(-2), q(1), q(5)), v3(q(3), q(-1), q(1)), EZ}; int cut = 0;
    for (const V3& n : ns) for (const Q& f : {q(2, 7), q(3, 5)}) {
      Q dl = dot(n, k.S.verts[0]), dh = dl; for (const V3& x : k.S.verts) { const Q t = dot(n, x); if (t < dl) dl = t; if (dh < t) dh = t; }
      const Q d = dl + (dh - dl) * f; bool through = false; for (const V3& x : k.S.verts) if (dot(n, x) == d) through = true;
      std::array<TbSolid, 2> p; try { p = tbCut(T, n, d); } catch (const BoolError& e) { CHECK(e.stage == "unsupported" && through); if (!through) std::printf("    %s: %s\n", k.name, e.what()); continue; }
      const double ref = belowExact(k.S, n, d).toDouble(); ++cut;
      CHECK(near(vol(p[0]), ref, 1e-11) && near(vol(p[1]), k.V - ref, 1e-11)); CHECK(p[0].corners.size() + p[1].corners.size() == T.corners.size());
      if (!p[0].faces.empty() && !p[1].faces.empty()) { // (and the lower part cut again, across)
        const V3 m = cross(n, v3(q(1), q(1), q(-2))); const Q dm = dot(m, v3(q(1, 9), q(1, 11), q(1, 13)));
        try { const auto pp = tbCut(p[0], m, dm); CHECK(near(vol(pp[0]) + vol(pp[1]), vol(p[0]), 1e-11)); } catch (const BoolError& e) { CHECK(e.stage == "unsupported"); } }
    }
    CHECK(cut >= 6);
    for (const TbCorner& cn : T.corners) {
      const V3 n = v3(q(2), q(-3), q(7));
      std::string why; CHECK(refused([&] { tbCut(T, n, dot(n, cn.X)); }, "a plane through a vertex of four or more surfaces", &why)); CHECK(why.find("passes through a vertex of four or more surfaces") != std::string::npos);
      for (const Q& off : {q(1, 1000), q(-1, 1000)}) { const Q d = dot(n, cn.X) + off;
        try { const auto p = tbCut(T, n, d); const double ref = belowExact(k.S, n, d).toDouble(); CHECK(near(vol(p[0]), ref, 1e-11) && near(vol(p[1]), k.V - ref, 1e-11)); }
        catch (const BoolError& e) { bool through = false; for (const V3& x : k.S.verts) if (dot(n, x) == d) through = true; CHECK(e.stage == "unsupported" && through); if (!through) std::printf("    %s, next to a corner: %s\n", k.name, e.what()); } }
    }
  }
  std::printf("  (%.1f s)\n", now() - t0); t0 = now();

  std::printf("[vertices of four or more surfaces: what must be refused]\n");
  { // the fourth plane of the apex of a pyramid off by less than the tolerance of the description (1e-6): NOT put right - refused
    // (tbBuild moves no surface. The planes as they are meet in two points of three planes each, 1e-9 apart, with an
    //  edge between them that the description does not have: reading that solid would be reading another topology than
    //  the one described. Decided: refuse, and say by how much the planes miss one point.)
    const Solid S = hullOf({{EZ * q(-1), q(0)}, {v3(q(1), q(0), q(1)), q(1)}, {v3(q(-1), q(0), q(1)), q(1)}, {v3(q(0), q(1), q(1)), q(1)}, {v3(q(0), q(-1), q(1)), q(1)}});
    for (const Q& off : {q(1, 1000000000), q(-1, 100000000), q(1, 100000)}) {
      TbSpec sp = specOfSolid(S); int which = -1; for (size_t f = 0; f < S.faces.size(); ++f) if (isZero(cross(S.faces[f].pl.n, v3(q(0), q(1), q(1))))) which = (int)f;
      CHECK(which >= 0); const Plane& pl = S.faces[(size_t)which].pl; sp.surfaces[(size_t)which] = {tbPlane(pl.n, pl.d + off * dot(pl.n, pl.n), v3(q(0), q(0), q(1, 2)), 6, which)};
      std::string why; CHECK(refused([&] { tbBuild(sp); }, "the apex of a pyramid, one plane off", &why)); CHECK(why.find("surfaces meet") != std::string::npos || why.find("no common point") != std::string::npos);
      std::printf("  one plane of the apex off by %.0e: %s\n", off.toDouble() * std::sqrt(2.0), why.c_str());
    }
    // the books of a solid that was built, changed afterwards: the point of the corner moved, a vertex of it taken out of the class, a surface added
    const TbSolid T = tbBuild(specOfSolid(S)); CHECK(T.corners.size() == 1); tbCheck(T);
    { TbSolid B = T; B.corners[0].X = B.corners[0].X + v3(q(0), q(0), q(1, 1000000000000LL)); CHECK(refused([&] { tbCheck(B); }, "the point of a corner moved")); }
    { TbSolid B = T; B.same.clear(); CHECK(refused([&] { tbCheck(B); }, "the vertices of a corner not one point in the books")); }
    { TbSolid B = T; B.corners[0].surfaces.push_back(0); CHECK(B.corners[0].surfaces.size() == 5); B.corners[0].surfaces.back() = 0; bool threw = false; try { B.corners[0].surfaces = {0, 1, 2, 3, 4}; tbCheck(B); } catch (const BoolError&) { threw = true; } CHECK(threw); }  // (the base does not pass through the apex)
    { TbSolid B = T; B.corners.clear(); tbCheck(B); CHECK(true); }  // (without the corner's record the books of `same` are all that is left: tbCheck keeps them, as for the ends of tangent edges)
    // an edge given twice at the corner; a face with one edge there
    { TbSpec sp = specOfSolid(S); sp.edges.pop_back(); CHECK(refused([&] { tbBuild(sp); }, "an edge of a pyramid left out")); }
  }
  std::printf("  (%.1f s)\n", now() - t0); t0 = now();

  std::printf("[vertices of four or more surfaces: random pyramids and bipyramids, turned, against the old engine (exact volume, exact Boolean with a block)]\n");
  { std::mt19937 rng(20261208); auto ri = [&](int a, int b) { return (int)(rng() % (unsigned)(b - a + 1)) + a; };
    int built = 0, cuts = 0, refusedN = 0; double worst = 0, worstCut = 0; std::map<std::string, int> whyN;
    for (int it = 0; it < 2 * RANDOM_N; ++it) {
      // a convex polygon round the origin: the points of rising angles on a circle of rational points, pushed in and out a little
      const int n = ri(4, 7); std::vector<std::pair<Q, Q>> base; std::vector<double> ang; for (int i = 0; i < n; ++i) ang.push_back((i + 0.15 + 0.7 * (rng() % 1000) / 1000.0) * 2 * PI / n);
      for (double a : ang) { const Q t = q((long long)std::llround(std::tan(a / 2) * 12), 12); const Q den = q(1) + t * t; base.push_back({(q(1) - t * t) / den * q(2), q(2) * t / den * q(2)}); }
      const V3 apex = v3(q(ri(-20, 20), 90), q(ri(-20, 20), 90), q(ri(60, 140), 90));
      Solid S = pyramidOver(base, apex);
      if (it % 2) { // a bipyramid: the same sides below, through a second apex
        std::vector<Plane> hs; for (const Face& f : S.faces) if (!isZero(cross(f.pl.n, EZ))) hs.push_back(f.pl);
        const V3 below = v3(q(ri(-20, 20), 90), q(ri(-20, 20), 90), q(-ri(60, 140), 90));
        for (int i = 0; i < n; ++i) { const V3 a = v3(base[(size_t)i].first, base[(size_t)i].second, q(0)), b = v3(base[(size_t)((i + 1) % n)].first, base[(size_t)((i + 1) % n)].second, q(0)); const V3 nn = cross(below - a, b - a); hs.push_back({nn, dot(nn, a)}); }
        S = hullOf(hs); }
      if (it % 3) S = transformed(S, rotation(it % 3 - 1, q(ri(1, 9), 10)) * rotation(2, q(ri(1, 9), 13)) * translation(q(ri(-9, 9), 7), q(ri(-9, 9), 7), q(ri(-9, 9), 7)));
      const double V = volume(S).toDouble(); size_t most = 0; const size_t nc = cornersOf(S, &most); CHECK(nc >= 1 && V > 0);
      TbSolid T; try { T = tbBuild(specOfSolid(S)); } catch (const BoolError& e) { CHECK(false); std::printf("    solid %d (%d sides): %s\n", it, n, e.what()); continue; }
      ++built; worst = std::max(worst, std::fabs(vol(T) - V) / V); CHECK(near(vol(T), V, 1e-11)); CHECK(T.corners.size() == nc); CHECK(tbCounts(T).vertices == S.verts.size());
      for (int c = 0; c < 3; ++c) {
        const V3 nn = v3(q(ri(-5, 5)), q(ri(-5, 5)), q(ri(1, 5))); Q dl = dot(nn, S.verts[0]), dh = dl; for (const V3& x : S.verts) { const Q t = dot(nn, x); if (t < dl) dl = t; if (dh < t) dh = t; }
        const Q d = dl + (dh - dl) * q(ri(15, 85), 100); bool through = false; for (const V3& x : S.verts) if (dot(nn, x) == d) through = true;
        std::array<TbSolid, 2> p; try { p = tbCut(T, nn, d); } catch (const BoolError& e) { CHECK(e.stage == "unsupported"); ++refusedN; ++whyN[e.what()]; if (!through) std::printf("    solid %d, a cut refused: %s\n", it, e.what()); continue; }
        const double ref = belowExact(S, nn, d).toDouble(); ++cuts; worstCut = std::max(worstCut, std::max(std::fabs(vol(p[0]) - ref), std::fabs(vol(p[1]) - (V - ref))) / V);
        CHECK(near(vol(p[0]), ref, 1e-10) && near(vol(p[1]), V - ref, 1e-10));
      }
    }
    std::printf("  %d solids built (worst volume against the exact one %.1e), %d cuts (worst against the old engine %.1e), %d refused\n", built, worst, cuts, worstCut, refusedN);
    for (const auto& kv : whyN) std::printf("    %d x %s\n", kv.second, kv.first.c_str());
    CHECK(built == 2 * RANDOM_N); CHECK(cuts >= 5 * RANDOM_N);
  }
  std::printf("  (%.1f s)\n", now() - t0);
}

// ---------------------------------------------------------------- curves that touch in a vertex (TbSpec::kiss)
// A block with a countersink whose rim touches its sides (the top of a nut: step files have it often): the box
// [-a, a]^2 x [0, c] (moved to `at`) less the cone with its tip at (0, 0, c - h) and the radius a in the top z = c.
// In the top the rim - a circle - touches the four lines of the sides, each in one point; the top is left as four
// faces, the corners between the rim and two sides, and every one of them has two corners where its two edges meet
// without crossing. The top, the cone and a side have that one point in common and no other: no point of three
// surfaces in general position. The vertices there are the points of the top, the plane through the axis and the
// point, and the side (where the two halves of the side's upper edge end) or the cone (where two arcs of the rim end).
// Whoever writes this down knows why the three surfaces have no other common point (x^2 + y^2 = a^2 and x = a in the
// plane z = c: y = 0) - TbSpec::kiss says it, as TbSpec::touch says that two surfaces touch.
struct Sunk { TbSpec sp; double V = 0; Q a, c, h; V3 at; };
static Sunk countersunkBlock(const Q& a, const Q& c, const Q& h, const V3& at, int tell = 1, const Q& rim = q(1)) {  // tell 0: the kiss is not said; 2: said of the wrong vertex; rim: the radius of the cone in the top, by a
  Sunk K; K.a = a; K.c = c; K.h = h; K.at = at; TbSpec& sp = K.sp; const V3 tip = at + EZ * (c - h), mid = at + EZ * (c * q(1, 2));
  const double ad = a.toDouble(), cd = c.toDouble(), reach = 4 * ad + 2 * cd; const P3 o{at[0].toDouble(), at[1].toDouble(), at[2].toDouble()};
  const V3 sn[4] = {EX, EY, EX * q(-1), EY * q(-1)};
  // surfaces: 0 the bottom; 1..4 the sides x = a, y = a, x = -a, y = -a; 5 the top; 6 the cone; 7, 8 the planes y = 0 and x = 0 through the axis (no faces)
  sp.surfaces.push_back({tbPlane(EZ * q(-1), q(0) - dot(EZ, at), mid, reach, 0)});
  for (int i = 0; i < 4; ++i) sp.surfaces.push_back({tbPlane(sn[i], dot(sn[i], at) + a, mid, reach, 1 + i)});
  sp.surfaces.push_back({tbPlane(EZ, dot(EZ, at) + c, mid, reach, 5)});
  { // the cone from its tip to half as high again as the top (the rim inside its patches); the ruling it is turned from lies along (3, 4) / 5: no seam through a point where the rim touches
    const V3 e1 = v3(q(3, 5), q(4, 5), q(0)); const Q k = q(3, 2);
    sp.surfaces.push_back(revolve(NurbsCurve::make(1, {q(0), q(0), q(1), q(1)}, {tip, tip + EZ * (h * k) + e1 * (a * rim * k)}), tip, EZ).patches()); }
  sp.surfaces.push_back({tbPlane(EY, dot(EY, at), mid, reach, 7)}); sp.surfaces.push_back({tbPlane(EX, dot(EX, at), mid, reach, 8)});
  // (which way the cone's patches look: the outside of the solid is towards the axis)
  int s = 0; { const tb_detail::PatchD D(sp.surfaces[6][0]); double X[3], Xu[3], Xv[3]; D.eval(0.5, 0.5, X, Xu, Xv);
    const double n[3] = {Xu[1] * Xv[2] - Xu[2] * Xv[1], Xu[2] * Xv[0] - Xu[0] * Xv[2], Xu[0] * Xv[1] - Xu[1] * Xv[0]}; s = n[0] * (X[0] - o[0]) + n[1] * (X[1] - o[1]) < 0 ? 1 : -1; }
  // faces: 0 the bottom; 1..4 the sides; 5..8 the corners of the top (5 + j: between the sides j and j + 1); 9 the cone
  sp.faces = {{0, 1}, {1, 1}, {2, 1}, {3, 1}, {4, 1}, {5, 1}, {5, 1}, {5, 1}, {5, 1}, {6, s}};
  // vertices: 0..3 the corners below, 4..7 above (corner j between the sides j and j + 1); 8 + i: where the rim touches the side i, as the end of the halves of that side's upper edge; 12 + i: the same point, as the end of two arcs of the rim
  const double cx[4] = {1, -1, -1, 1}, cy[4] = {1, 1, -1, -1}, tx[4] = {1, 0, -1, 0}, ty[4] = {0, 1, 0, -1};
  for (int j = 0; j < 4; ++j) sp.verts.push_back(P3{o[0] + ad * cx[j], o[1] + ad * cy[j], o[2]});
  for (int j = 0; j < 4; ++j) sp.verts.push_back(P3{o[0] + ad * cx[j], o[1] + ad * cy[j], o[2] + cd});
  for (int r = 0; r < 2; ++r) for (int i = 0; i < 4; ++i) sp.verts.push_back(P3{o[0] + ad * tx[i], o[1] + ad * ty[i], o[2] + cd});
  sp.triples.assign(16, std::array<int, 3>{-1, -1, -1}); for (size_t v = 0; v < 16; ++v) sp.same.push_back((int)v);
  for (int i = 0; i < 4; ++i) { sp.triples[(size_t)(8 + i)] = {5, 1 + i, 7 + i % 2}; sp.triples[(size_t)(12 + i)] = {5, 6, 7 + i % 2}; sp.same[(size_t)(12 + i)] = 8 + i; }
  auto line = [&](int f0, int f1, int v0, int v1) { TbSpecEdge e; e.f0 = f0; e.f1 = f1; e.side0 = e.side1 = -1; e.v0 = v0; e.v1 = v1;
    for (int t = 0; t <= 4; ++t) { P3 x; for (size_t k = 0; k < 3; ++k) x[k] = sp.verts[(size_t)v0][k] + (sp.verts[(size_t)v1][k] - sp.verts[(size_t)v0][k]) * t / 4.0; e.guide.push_back(x); } sp.edges.push_back(e); };
  for (int i = 0; i < 4; ++i) {
    line(0, 1 + i, (i + 3) % 4, i);              // the bottom and the side i
    line(1 + i, 1 + (i + 1) % 4, i, 4 + i);      // the sides i and i + 1
    line(1 + i, 5 + (i + 3) % 4, 4 + (i + 3) % 4, 8 + i);  // the side i and the two corners of the top it bounds: up to the point where the rim touches, and on from it
    line(1 + i, 5 + i, 8 + i, 4 + i);
    // the arc of the rim in the corner i: from where it touches the side i to where it touches the side i + 1
    TbSpecEdge e; e.f0 = 5 + i; e.f1 = 9; e.side0 = -s; e.side1 = -1; e.v0 = 12 + i; e.v1 = 12 + (i + 1) % 4;
    for (int t = 0; t <= 8; ++t) { const double w = (i + t / 8.0) * PI / 2; e.guide.push_back(P3{o[0] + ad * std::cos(w), o[1] + ad * std::sin(w), o[2] + cd}); }
    sp.edges.push_back(e);
    if (tell) { const int v = tell == 2 ? 8 + (i + 1) % 4 : 8 + i; sp.kiss[{5, 6, 1 + i}] = v; sp.points[v] = at + v3(a * q((long long)tx[v - 8]), a * q((long long)ty[v - 8]), c); }
  }
  K.V = 4 * ad * ad * cd - PI * ad * ad * h.toDouble() / 3;
  return K;
}
// the part n . x < d of such a block: the box by the old engine's exact Boolean; less the part of the cone, the areas of
// the pieces of its discs added up along the axis (Simpson)
static double sunkBelow(const Sunk& K, const V3& n, const Q& d) {
  std::vector<Plane> hs{{EZ * q(-1), q(0) - dot(EZ, K.at)}, {EZ, dot(EZ, K.at) + K.c}}; const V3 sn[4] = {EX, EY, EX * q(-1), EY * q(-1)}; for (const V3& m : sn) hs.push_back({m, dot(m, K.at) + K.a});
  const double box = belowExact(hullOf(hs), n, d).toDouble();
  const double nx = n[0].toDouble(), ny = n[1].toDouble(), nz = n[2].toDouble(), L = std::hypot(nx, ny), dd = d.toDouble() - nx * K.at[0].toDouble() - ny * K.at[1].toDouble();
  const double z0 = K.at[2].toDouble() + (K.c - K.h).toDouble(), H = K.h.toDouble(), a = K.a.toDouble();
  if (L == 0) { const double t = std::min(H, std::max(0.0, dd / nz - z0)), low = PI * a * a * t * t * t / (3 * H * H); return box - (nz > 0 ? low : PI * a * a * H / 3 - low); }  // (a level plane: the cone below it, closed)
  auto area = [&](double z) { const double r = a * (z - z0) / H; if (!(r > 0)) return 0.0;
    const double c = (dd - nz * z) / L; return c >= r ? PI * r * r : c <= -r ? 0.0 : discBelow(r, c); };
  const int N = 200000; double sum = area(z0) + area(z0 + H); for (int i = 1; i < N; ++i) sum += (i % 2 ? 4 : 2) * area(z0 + H * i / N);
  return box - sum * H / N / 3;
}
static void testKiss() {
  std::printf("[curves that touch in a vertex: a block with a countersink whose rim touches its sides (TbSpec::kiss)]\n");
  double t0 = now();
  { const Sunk K = countersunkBlock(q(1), q(2), q(1), O);
    // (what the description says, checked here from what the surfaces are: the top holds the circle x^2 + y^2 = a^2 of the cone and the lines x = +-a, y = +-a of the sides)
    // (x^2 + y^2 = a^2 and x = a in the plane z = c leave y = 0: one point - and so for the other three sides)
    for (int i = 0; i < 4; ++i) { const P3& x = K.sp.verts[(size_t)(8 + i)]; CHECK(x[2] == 2 && x[0] * x[0] + x[1] * x[1] == 1 && (std::fabs(x[0]) == 1) != (std::fabs(x[1]) == 1)); }
    CHECK(near(K.V, 8 - PI / 3, 1e-14));
    TbSolid T; try { T = tbBuild(K.sp); } catch (const std::exception& e) { CHECK(false); std::printf("  the block: %s\n", e.what()); return; }
    show("block with a countersink to its sides", T, K.V); const TbCounts c = tbCounts(T);
    CHECK(c.faces == 10 && c.edges == 20 && T.kiss.size() == 4 && T.corners.empty()); CHECK(near(vol(T), K.V, 1e-10) && tbVolume(T).spread() < 1e-9);
    // the points where the rim touches: two vertices each, one point
    int pairs = 0; for (size_t v = 0; v < T.vertices.size(); ++v) if (tbSame(T, (int)v) != (int)v) ++pairs; CHECK(pairs == 4);
    // cuts: level (closed formula), and others (the box by the old engine, the cone by adding up)
    for (const Q& z : {q(1, 2), q(5, 4), q(7, 4)}) { const auto p = tbCut(T, EZ, z); const double zz = z.toDouble(), want = 4 * zz - (zz > 1 ? PI * (zz - 1) * (zz - 1) * (zz - 1) / 3 : 0);
      CHECK(near(vol(p[0]), want, 1e-9) && near(vol(p[1]), K.V - want, 1e-9)); CHECK(near(sunkBelow(K, EZ, z), want, 1e-9)); }
    int cut = 0;
    for (const V3& n : {v3(q(1), q(2), q(3)), v3(q(3), q(-1), q(2)), v3(q(1), q(0), q(0)), v3(q(2), q(5), q(-1)), v3(q(-1), q(1), q(4))}) for (const Q& f : {q(2, 7), q(3, 5), q(6, 7)}) {
      const Q lo = q(0) - (n[0].sign() < 0 ? q(0) - n[0] : n[0]) - (n[1].sign() < 0 ? q(0) - n[1] : n[1]) + (n[2].sign() < 0 ? n[2] * q(2) : q(0)), hi = (n[0].sign() < 0 ? q(0) - n[0] : n[0]) + (n[1].sign() < 0 ? q(0) - n[1] : n[1]) + (n[2].sign() > 0 ? n[2] * q(2) : q(0));
      const Q d = lo + (hi - lo) * f;
      try { const auto p = tbCut(T, n, d); const double want = sunkBelow(K, n, d); ++cut; CHECK(near(vol(p[0]), want, 1e-8) && near(vol(p[1]), K.V - want, 1e-8));
        if (!near(vol(p[0]), want, 1e-8)) std::printf("    cut (%g %g %g) . x = %g: below %.12g, wanted %.12g\n", n[0].toDouble(), n[1].toDouble(), n[2].toDouble(), d.toDouble(), vol(p[0]), want); }
      catch (const BoolError& e) { CHECK(e.stage == "unsupported"); std::printf("    cut (%g %g %g) . x = %g: %s\n", n[0].toDouble(), n[1].toDouble(), n[2].toDouble(), d.toDouble(), std::string(e.what()).substr(0, 220).c_str()); }
    }
    CHECK(cut >= 12);
    // a plane through a point where the rim touches: refused
    CHECK(refused([&] { tbCut(T, v3(q(1), q(0), q(1)), q(3)); }, "a plane through a point where the rim touches a side"));
    CHECK(refused([&] { tbCut(T, v3(q(0), q(1), q(0)), q(0)); }, "the plane through the axis and two such points"));
  }
  std::printf("  (%.1f s)\n", now() - t0); t0 = now();
  std::printf("[curves that touch in a vertex: what must be refused]\n");
  { std::string why;
    CHECK(refused([&] { tbBuild(countersunkBlock(q(1), q(2), q(1), O, 0).sp); }, "the kiss not said", &why)); std::printf("  not said that the three surfaces have one common point: %s\n", why.substr(0, 200).c_str());
    CHECK(refused([&] { tbBuild(countersunkBlock(q(1), q(2), q(1), O, 2).sp); }, "the kiss said of another vertex", &why)); std::printf("  said of another vertex: %s\n", why.substr(0, 200).c_str());
    // the rim not as large as the block, or larger: the description is not this solid's (the rim does not touch: it stays inside, or crosses the sides)
    CHECK(refused([&] { tbBuild(countersunkBlock(q(1), q(2), q(1), O, 1, q(999, 1000)).sp); }, "the rim smaller by a thousandth", &why)); std::printf("  the rim smaller by a thousandth: %s\n", why.substr(0, 200).c_str());
    CHECK(refused([&] { tbBuild(countersunkBlock(q(1), q(2), q(1), O, 1, q(1001, 1000)).sp); }, "the rim larger by a thousandth", &why)); std::printf("  the rim larger by a thousandth: %s\n", why.substr(0, 200).c_str());
    CHECK(refused([&] { tbBuild(countersunkBlock(q(1), q(2), q(1), O, 1, q(1000000001, 1000000000)).sp); }, "the rim larger by 1e-9", &why)); std::printf("  the rim larger by 1e-9 (inside the tolerance of the description): %s\n", why.substr(0, 200).c_str());
    CHECK(refused([&] { tbBuild(countersunkBlock(q(1), q(2), q(1), O, 1, q(999999999999LL, 1000000000000LL)).sp); }, "the rim smaller by 1e-12", &why)); std::printf("  the rim smaller by 1e-12: %s\n", why.substr(0, 200).c_str());
    // the point not given; the books of a solid that was built, changed: the point moved
    { TbSpec sp = countersunkBlock(q(1), q(2), q(1), O).sp; sp.points.clear(); bool threw = false; try { tbBuild(sp); } catch (const BoolError& e) { threw = e.stage == "input"; } CHECK(threw); }
    { TbSolid B = tbBuild(countersunkBlock(q(1), q(2), q(1), O).sp); B.kiss.begin()->second.X = B.kiss.begin()->second.X + v3(q(0), q(1, 1000000000000LL), q(0)); CHECK(refused([&] { tbCheck(B); }, "the point of a kiss moved")); }
  }
  std::printf("  (%.1f s)\n", now() - t0); t0 = now();
  std::printf("[curves that touch in a vertex: random blocks, countersinks and planes, against the box of the old engine less the cone added up]\n");
  { std::mt19937 rng(20261209); auto ri = [&](int a, int b) { return (int)(rng() % (unsigned)(b - a + 1)) + a; };
    int built = 0, cuts = 0, refusedN = 0; double worst = 0; std::map<std::string, int> whyN;
    for (int it = 0; it < RANDOM_N; ++it) {
      const Q a = q(ri(4, 20), 8), c = q(ri(8, 24), 8), h = c * q(ri(2, 9), 10); const V3 at = v3(q(ri(-9, 9), 7), q(ri(-9, 9), 7), q(ri(-9, 9), 7));
      const Sunk K = countersunkBlock(a, c, h, at); TbSolid T;
      try { T = tbBuild(K.sp); } catch (const BoolError& e) { CHECK(false); std::printf("    block %d: %s\n", it, std::string(e.what()).substr(0, 200).c_str()); continue; }
      ++built; CHECK(near(vol(T), K.V, 1e-9));
      for (int k = 0; k < 3; ++k) {
        V3 n = v3(q(ri(-5, 5)), q(ri(-5, 5)), q(ri(-5, 5))); if (isZero(n)) n = EZ;
        const V3 p = at + v3(a * q(ri(-80, 80), 100), a * q(ri(-80, 80), 100), c * q(ri(10, 90), 100)) + v3(q(1, 977), q(1, 983), q(1, 991)); const Q d = dot(n, p);
        std::array<TbSolid, 2> parts; try { parts = tbCut(T, n, d); } catch (const BoolError& e) { CHECK(e.stage == "unsupported"); ++refusedN; ++whyN[std::string(e.what()).substr(0, 160)]; continue; }
        const double want = sunkBelow(K, n, d); ++cuts; worst = std::max(worst, std::max(std::fabs(vol(parts[0]) - want), std::fabs(vol(parts[1]) - (K.V - want))) / K.V);
        CHECK(std::fabs(vol(parts[0]) - want) <= 1e-8 * K.V && std::fabs(vol(parts[1]) - (K.V - want)) <= 1e-8 * K.V);
      }
    }
    std::printf("  %d blocks built, %d cuts (worst against the referee %.1e of the volume), %d refused\n", built, cuts, worst, refusedN);
    for (const auto& kv : whyN) std::printf("    %d x %s\n", kv.second, kv.first.c_str());
    CHECK(built == RANDOM_N); CHECK(cuts * 3 >= 2 * 3 * RANDOM_N);
  }
  std::printf("  (%.1f s)\n", now() - t0);
}

// ---------------------------------------------------------------- 6. the shortcuts of building and checking
// tbShortcuts (docs/DESIGN.md, "TB の読み込みを速くする"): with them a solid is built sooner - what one step has found is
// given to the next, cheap questions are asked first - and it must be the same solid bit for bit: the same boxes of
// the vertices, the same arcs, the same numbers of the edges, the same volume to the last digit; and what is refused
// is refused either way.
static bool sameIv(const Iv& a, const Iv& b) { return a.lo == b.lo && a.hi == b.hi; }
static bool sameSolid(const TbSolid& A, const TbSolid& B) {
  if (A.surfaces.size() != B.surfaces.size() || A.vertices.size() != B.vertices.size() || A.edges.size() != B.edges.size() || A.faces.size() != B.faces.size()) return false;
  if (A.twin != B.twin || A.same != B.same || A.corners.size() != B.corners.size() || A.kiss.size() != B.kiss.size() || A.pairs.size() != B.pairs.size() || A.touch.size() != B.touch.size()) return false;
  for (size_t v = 0; v < A.vertices.size(); ++v) { const TbVertex &x = A.vertices[v], &y = B.vertices[v]; if (x.det != y.det) return false;
    for (int k = 0; k < 3; ++k) if (x.s[k] != y.s[k] || x.p[k] != y.p[k]) return false;
    for (int k = 0; k < 6; ++k) if (!sameIv(x.pt.x[k], y.pt.x[k]) || !sameIv(x.pt.unique[k], y.pt.unique[k])) return false; }
  for (size_t e = 0; e < A.edges.size(); ++e) { const TbEdge &x = A.edges[e], &y = B.edges[e]; if (x.si != y.si || x.sj != y.sj || x.closed != y.closed || x.v0 != y.v0 || x.v1 != y.v1 || x.steps.size() != y.steps.size()) return false;
    for (size_t k = 0; k < x.steps.size(); ++k) if (x.steps[k].a != y.steps[k].a || x.steps[k].b != y.steps[k].b || x.steps[k].n0 != y.steps[k].n0 || x.steps[k].n1 != y.steps[k].n1) return false; }
  for (size_t f = 0; f < A.faces.size(); ++f) { const TbFace &x = A.faces[f], &y = B.faces[f]; if (x.surf != y.surf || x.sign != y.sign || x.uses.size() != y.uses.size()) return false;
    for (size_t k = 0; k < x.uses.size(); ++k) if (x.uses[k].edge != y.uses[k].edge || x.uses[k].side != y.uses[k].side) return false; }
  for (size_t c = 0; c < A.corners.size(); ++c) if (!isZero(A.corners[c].X - B.corners[c].X) || A.corners[c].surfaces != B.corners[c].surfaces || A.corners[c].vertices != B.corners[c].vertices) return false;
  { auto x = A.kiss.begin(); auto y = B.kiss.begin(); for (; x != A.kiss.end(); ++x, ++y) if (x->first != y->first || x->second.v != y->second.v || !isZero(x->second.X - y->second.X)) return false; }
  auto x = A.pairs.begin(); auto y = B.pairs.begin();
  for (; x != A.pairs.end(); ++x, ++y) {
    if (x->first != y->first || x->second->pa != y->second->pa || x->second->pb != y->second->pb || x->second->I.pairs.size() != y->second->I.pairs.size()) return false;
    for (size_t a = 0; a < x->second->I.pairs.size(); ++a) { if (x->second->I.pairs[a].size() != y->second->I.pairs[a].size()) return false;
      for (size_t b = 0; b < x->second->I.pairs[a].size(); ++b) { const PatchIntersection &p = x->second->I.pairs[a][b], &r = y->second->I.pairs[a][b]; if (p.nodes.size() != r.nodes.size() || p.curves.size() != r.curves.size()) return false;
        for (size_t n = 0; n < p.nodes.size(); ++n) { if (p.nodes[n].kind != r.nodes[n].kind || p.nodes[n].coord != r.nodes[n].coord || p.nodes[n].side != r.nodes[n].side) return false; for (int k = 0; k < 4; ++k) if (!sameIv(p.nodes[n].x[k], r.nodes[n].x[k])) return false; } } }
  }
  return true;
}
struct Built { bool ok = false; TbSolid T; TbVolume v; std::string why, stage; double seconds = 0; };
static Built buildWith(const TbSpec& sp, bool shortcuts) {
  Built b; const bool was = tbShortcuts(); tbShortcuts() = shortcuts; const double t0 = now();
  try { b.T = tbBuild(sp, SsiOptions(), nullptr, &b.v); b.ok = true; } catch (const BoolError& e) { b.why = e.what(); b.stage = e.stage; }
  b.seconds = now() - t0; tbShortcuts() = was; return b;
}
static double g_secWith = 0, g_secWithout = 0;
// built with the shortcuts and without: the same solid (expect 1), or refused both times (0: with the same words; -1: the words may differ)
static bool bothWays(const char* name, const TbSpec& sp, int expect, std::string* why = nullptr) {
  const Built a = buildWith(sp, true), b = buildWith(sp, false); g_secWith += a.seconds; g_secWithout += b.seconds; bool good = a.ok == b.ok && a.ok == (expect == 1);
  if (a.ok && b.ok) {
    good = good && sameSolid(a.T, b.T); const TbVolume va = tbVolume(a.T), vb = tbVolume(b.T);
    for (int k = 0; k < 3; ++k) good = good && va.v[k] == vb.v[k] && a.v.v[k] == va.v[k] && b.v.v[k] == vb.v[k];  // (and the volume tbBuild hands out is tbVolume's)
    // (checked again, each way, by the check alone: it passes)
    for (bool on : {true, false}) { const bool was = tbShortcuts(); tbShortcuts() = on; try { tbCheck(a.T); } catch (const BoolError&) { good = false; } tbShortcuts() = was; }
  } else if (!a.ok && !b.ok) { good = good && a.stage == b.stage && a.stage != "internal" && (expect < 0 || a.why == b.why); if (why) *why = a.why; }
  if (!good) std::printf("    %s: with the shortcuts %s, without %s\n", name, a.ok ? "built" : a.why.c_str(), b.ok ? "built" : b.why.c_str());
  return good;
}
// the check alone, with the shortcuts and without, on a solid that was tampered with: the same answer in the same words
static bool checkBothWays(const char* name, const TbSolid& T, bool expectOk, std::string* why = nullptr) {
  std::string w[2]; bool ok[2] = {true, true};
  for (int on = 0; on < 2; ++on) { const bool was = tbShortcuts(); tbShortcuts() = on != 0; try { tbCheck(T); } catch (const BoolError& e) { ok[on] = false; w[on] = e.what(); } tbShortcuts() = was; }
  const bool good = ok[0] == ok[1] && w[0] == w[1] && ok[0] == expectOk; if (why) *why = w[1];
  if (!good) std::printf("    %s: with the shortcuts %s, without %s\n", name, ok[1] ? "passes" : w[1].c_str(), ok[0] ? "passes" : w[0].c_str());
  return good;
}
// a block cut by planes (convex, every vertex of three planes in general position where the planes are)
static Solid cutBlock(std::mt19937& rng, int cuts) {
  auto ri = [&](int a, int b) { return (int)(rng() % (unsigned)(b - a + 1)) + a; };
  const V3 ax[3] = {EX, EY, EZ}; std::vector<Plane> hs; for (int k = 0; k < 3; ++k) { hs.push_back({ax[k], q(ri(30, 50), 10)}); hs.push_back({ax[k] * q(-1), q(ri(30, 50), 10)}); }
  for (int c = 0; c < cuts; ++c) { const V3 n = v3(q(ri(-9, 9)), q(ri(-9, 9)), q(ri(-9, 9))); if (isZero(n)) continue; const double len = std::sqrt(dot(n, n).toDouble()); hs.push_back({n, q((long long)std::llround(len * ri(250, 420)), 100)}); }
  return hullOf(hs);
}
static void testShortcuts() {
  std::printf("[the shortcuts of building and checking: the same solid bit for bit with them and without, and the same refusals]\n");
  double t0 = now(); std::string why;
  // ---- solids with a known answer
  CHECK(bothWays("cylinder", cylinderSpec(q(1), q(0), q(2)), 1)); CHECK(bothWays("box", boxSpec(q(2), q(3), q(5)), 1)); CHECK(bothWays("capsule", capsuleSpec(), 1));
  CHECK(bothWays("cap of a sphere", sphereCapSpec(q(1, 3)), 1)); CHECK(bothWays("sector of a torus", torusSectorSpec(), 1));
  CHECK(bothWays("cylinder in a ball", ballCylinderSpec(q(1, 5), q(1, 7)), 1)); CHECK(bothWays("cylinder in a ball", ballCylinderSpec(q(-1, 4), q(1, 9)), 1));
  { std::vector<Plane> hs; for (int s = 0; s < 8; ++s) hs.push_back({v3(q(s & 1 ? 1 : -1), q(s & 2 ? 1 : -1), q(s & 4 ? 1 : -1)), q(1)}); CHECK(bothWays("octahedron", specOfSolid(hullOf(hs)), 1)); }
  CHECK(bothWays("wedge of two slopes", specOfSolid(twoSlopes()), 1));
  CHECK(bothWays("countersunk block", countersunkBlock(q(1), q(2), q(1), O).sp, 1));
  { const TbSolid T = tbBuild(boxSpec(q(2), q(3), q(5))); TbVolume v; const TbSolid U = tbBuild(boxSpec(q(2), q(3), q(5)), SsiOptions(), nullptr, &v); CHECK(sameSolid(T, U) && near(v.mean(), 30) && v.mean() == tbVolume(T).mean()); }
  std::printf("  solids with a known answer: the same either way  (%.1f s)\n", now() - t0); t0 = now();
  // ---- refused: one reason (the same words either way)
  { TbSpec sp = boxSpec(q(2), q(3), q(5)); sp.edges.pop_back(); CHECK(bothWays("an edge left out", sp, 0)); }
  { TbSpec sp = boxSpec(q(2), q(3), q(5)); sp.edges[3].side0 = -sp.edges[3].side0; CHECK(bothWays("a wrong side", sp, 0)); }
  { TbSpec sp = cylinderSpec(q(1), q(0), q(2)); for (auto& f : sp.faces) f.second = -f.second; CHECK(bothWays("inside out", sp, 0, &why)); CHECK(why.find("volume is not positive") != std::string::npos); }
  { TbSpec sp = cylinderSpec(q(1), q(0), q(2)); for (auto& g : sp.edges[1].guide) g[2] += 0.01; CHECK(bothWays("points off the curve", sp, 0, &why)); CHECK(why.find("no branch") != std::string::npos); }
  { TbSpec sp = boxSpec(q(2), q(3), q(5)); sp.verts[5][0] += 0.01; CHECK(bothWays("a vertex off its point", sp, 0)); }
  { // the cheap pair of a solid is the one that fails: the costly curve of the ball and the cylinder is then not made (the same words; sooner)
    TbSpec sp = ballCylinderSpec(q(1, 5), q(1, 7)); sp.surfaces.push_back({tbPlane(EZ, q(0), O, 6, 0)}); sp.faces.push_back({2, 1});
    TbSpecEdge e = closedEdge(0, 3, 1, 1, circlePts({0, 0, 0.3}, {1, 0, 0}, {0, 1, 0}, 0.5)); sp.edges.push_back(e);  // (points of a circle that is not where the plane cuts the cylinder)
    const Built with = buildWith(sp, true), without = buildWith(sp, false);
    CHECK(!with.ok && !without.ok && with.why == without.why && with.why.find("no branch") != std::string::npos);
    std::printf("  an edge on no branch, on a cheap pair of a solid with a costly one: refused in %.2f s with the shortcuts, %.2f s without (%s)\n", with.seconds, without.seconds, with.why.substr(0, 60).c_str()); }
  // ---- refused for two reasons at once: refused either way (which reason is told may differ - the cheap question is asked first)
  { TbSpec sp = ballCylinderSpec(q(1, 5), q(1, 7)); for (auto& g : sp.edges[0].guide) g[2] += 0.01; sp.surfaces.push_back({tbPlane(EZ, q(0), O, 6, 0)}); sp.faces.push_back({2, 1});
    sp.edges.push_back(closedEdge(0, 3, 1, 1, circlePts({0, 0, 0.3}, {1, 0, 0}, {0, 1, 0}, 0.5))); CHECK(bothWays("two edges on no branch", sp, -1, &why)); CHECK(why.find("no branch") != std::string::npos); }
  { // a corner whose planes do not pass through one point, and an edge left out: the corner is told first with the shortcuts
    std::vector<Plane> hs{{EZ * q(-1), q(0)}, {v3(q(1), q(0), q(1)), q(1)}, {v3(q(-1), q(0), q(1)), q(1)}, {v3(q(0), q(1), q(1)), q(1)}, {v3(q(0), q(-1), q(1)), q(1)}};
    TbSpec sp = specOfSolid(hullOf(hs)); CHECK(bothWays("square pyramid", sp, 1));
    TbSpec moved = sp; { const nbool_detail::FlatPatch f = nbool_detail::flatPatch(sp.surfaces[1][0]); moved.surfaces[1] = {tbPlane(f.n, f.d + dot(f.n, f.n) * q(1, 1000000), O, 8, 1)}; }
    // (moved so far that the vertices are no longer where the description says: refused either way, but not in the same
    //  words - without the shortcuts the vertex is looked for first and not found; with them the corner is told first)
    CHECK(bothWays("a pyramid, one side moved by a millionth", moved, -1, &why)); CHECK(why.find("do not pass through one point") != std::string::npos);
    { const Built without = buildWith(moved, false); CHECK(!without.ok && without.why.find("a vertex") != std::string::npos); }
    // (moved so little that the vertices are found: the corner is the only reason, the same words)
    { TbSpec less = sp; const nbool_detail::FlatPatch f = nbool_detail::flatPatch(sp.surfaces[1][0]); less.surfaces[1] = {tbPlane(f.n, f.d + dot(f.n, f.n) * q(1, 1000000000000LL), O, 8, 1)};
      CHECK(bothWays("a pyramid, one side moved by 1e-12", less, 0, &why)); CHECK(why.find("do not pass through one point") != std::string::npos); }
    TbSpec two = moved; two.edges.pop_back(); CHECK(bothWays("the same, and an edge left out", two, -1)); }
  std::printf("  refused: the same either way  (%.1f s)\n", now() - t0); t0 = now();
  // ---- the check alone on solids that were tampered with (tbCheck: the exact point of three planes instead of the search)
  { const TbSolid box = tbBuild(boxSpec(q(2), q(3), q(5))); CHECK(checkBothWays("box", box, true));
    { TbSolid B = box; B.faces[0].uses[0].side = -B.faces[0].uses[0].side; CHECK(checkBothWays("a side turned", B, false)); }
    { TbSolid B = box; B.faces[1].uses.pop_back(); CHECK(checkBothWays("a use left out", B, false)); }
    { TbSolid B = box; B.vertices[0].det = -B.vertices[0].det; bool threw[2] = {false, false}; for (int on = 0; on < 2; ++on) { const bool was = tbShortcuts(); tbShortcuts() = on != 0; try { tbCheck(B); } catch (const BoolError& e) { threw[on] = e.stage == "internal"; } tbShortcuts() = was; } CHECK(threw[0] && threw[1]); }
    // (two edges of one face that cross: the top of a block, with the edges of two opposite sides exchanged between the faces of the sides - whatever the check says, it says it either way)
    std::mt19937 rng(20261209); int refusedN = 0, passed = 0; std::map<std::string, int> whyN;
    for (int it = 0; it < 4 * RANDOM_N; ++it) {
      Solid S = cutBlock(rng, 2 + it % 4); TbSolid T; try { T = tbBuild(specOfSolid(S)); } catch (const BoolError&) { continue; }
      TbSolid B = T; const size_t nf = B.faces.size(), f = rng() % nf, g = (f + 1 + rng() % (nf - 1)) % nf; if (B.faces[f].uses.empty() || B.faces[g].uses.empty()) continue;
      switch (it % 4) {
        case 0: std::swap(B.faces[f].uses[rng() % B.faces[f].uses.size()].side, B.faces[g].uses[rng() % B.faces[g].uses.size()].side); break;
        case 1: { const size_t e = rng() % B.edges.size(), e2 = (e + 1 + rng() % (B.edges.size() - 1)) % B.edges.size(); if (B.edges[e].si == B.edges[e2].si && B.edges[e].sj == B.edges[e2].sj) continue; std::swap(B.edges[e].v0, B.edges[e].v1); break; }
        case 2: B.faces[f].sign = -B.faces[f].sign; break;
        default: { const size_t a = rng() % B.faces[f].uses.size(); for (TbUse& u : B.faces[f].uses) if (&u != &B.faces[f].uses[a] && rng() % 2) u.side = -u.side; break; }
      }
      std::string w; bool same = true, ok[2] = {true, true}; std::string ww[2];
      for (int on = 0; on < 2; ++on) { const bool was = tbShortcuts(); tbShortcuts() = on != 0; try { tbCheck(B); } catch (const BoolError& e) { ok[on] = false; ww[on] = e.what(); } tbShortcuts() = was; }
      same = ok[0] == ok[1] && ww[0] == ww[1]; CHECK(same); if (!same) std::printf("    tampered solid %d: with %s | without %s\n", it, ww[1].c_str(), ww[0].c_str());
      if (ok[0]) ++passed; else { ++refusedN; ++whyN[ww[0].substr(0, 70)]; }
    }
    std::printf("  tampered solids: %d refused, %d passed, the same either way\n", refusedN, passed); for (const auto& kv : whyN) std::printf("      %3d  %s\n", kv.second, kv.first.c_str());
    CHECK(refusedN >= RANDOM_N); }
  std::printf("  (%.1f s)\n", now() - t0); t0 = now();
  // ---- random solids: blocks cut by planes (many triples of planes with a common point that is no vertex), pyramids
  //      and bipyramids (corners), a cylinder in a ball (a costly pair)
  { std::mt19937 rng(20261210); auto ri = [&](int a, int b) { return (int)(rng() % (unsigned)(b - a + 1)) + a; }; int n = 0, refusedN = 0; g_secWith = g_secWithout = 0;
    for (int it = 0; it < 3 * RANDOM_N; ++it) { const Solid S = cutBlock(rng, 3 + it % 6); const Built probe = buildWith(specOfSolid(S), true); CHECK(bothWays("a block cut by planes", specOfSolid(S), probe.ok ? 1 : 0)); if (probe.ok) { ++n; CHECK(near(probe.v.mean(), volume(S).toDouble(), 1e-10)); } else ++refusedN; }
    for (int it = 0; it < RANDOM_N; ++it) {
      const int m = ri(4, 7); std::vector<std::pair<Q, Q>> base; for (int i = 0; i < m; ++i) { const double a = (i + 0.15 + 0.7 * (rng() % 1000) / 1000.0) * 2 * PI / m; const Q t = q((long long)std::llround(std::tan(a / 2) * 12), 12); const Q den = q(1) + t * t; base.push_back({(q(1) - t * t) / den * q(2), q(2) * t / den * q(2)}); }
      const Solid S = pyramidOver(base, v3(q(ri(-20, 20), 90), q(ri(-20, 20), 90), q(ri(60, 140), 90))); const Built probe = buildWith(specOfSolid(S), true);
      CHECK(bothWays("a pyramid", specOfSolid(S), probe.ok ? 1 : 0)); if (probe.ok) { ++n; CHECK(near(probe.v.mean(), volume(S).toDouble(), 1e-10)); } else ++refusedN; }
    for (int it = 0; it < std::max(1, RANDOM_N / 4); ++it) { const TbSpec sp = ballCylinderSpec(q(ri(-30, 30), 100), q(ri(-30, 30), 100)); const Built probe = buildWith(sp, true); CHECK(bothWays("a cylinder in a ball", sp, probe.ok ? 1 : 0)); if (probe.ok) ++n; else ++refusedN; }
    std::printf("  random solids: %d built the same either way, %d refused the same either way; seconds with the shortcuts %.1f, without %.1f\n", n, refusedN, g_secWith, g_secWithout);
    CHECK(n >= 3 * RANDOM_N); }
  std::printf("  (%.1f s)\n", now() - t0); t0 = now();
  // ---- the old order (TbOldOrder: for whoever decides by the words of a refusal): the words of a build without any shortcut
  { std::vector<Plane> hs{{EZ * q(-1), q(0)}, {v3(q(1), q(0), q(1)), q(1)}, {v3(q(-1), q(0), q(1)), q(1)}, {v3(q(0), q(1), q(1)), q(1)}, {v3(q(0), q(-1), q(1)), q(1)}};
    TbSpec moved = specOfSolid(hullOf(hs)); { const nbool_detail::FlatPatch f = nbool_detail::flatPatch(moved.surfaces[1][0]); moved.surfaces[1] = {tbPlane(f.n, f.d + dot(f.n, f.n) * q(1, 1000000), O, 8, 1)}; }
    const Built plain = buildWith(moved, false), quick = buildWith(moved, true); Built kept; { const TbOldOrder keep; CHECK(!tbShortcutOrder()); kept = buildWith(moved, true); } CHECK(tbShortcutOrder());
    CHECK(!plain.ok && !quick.ok && !kept.ok && kept.why == plain.why && quick.why != plain.why);
    TbSpec sp = ballCylinderSpec(q(1, 5), q(1, 7)); sp.surfaces.push_back({tbPlane(EZ, q(0), O, 6, 0)}); sp.faces.push_back({2, 1}); sp.edges.push_back(closedEdge(0, 3, 1, 1, circlePts({0, 0, 0.3}, {1, 0, 0}, {0, 1, 0}, 0.5)));
    { const TbOldOrder keep; const Built a = buildWith(sp, true), b = buildWith(sp, false); CHECK(!a.ok && !b.ok && a.why == b.why); }
    { const TbOldOrder keep; CHECK(bothWays("capsule, the old order", capsuleSpec(), 1)); CHECK(bothWays("countersunk block, the old order", countersunkBlock(q(1), q(2), q(1), O).sp, 1)); } }
  // ---- two planes and one other patch: the line of the planes misses the hull of the patch (twoPlanesMissPatch)
  { using tb_detail::twoPlanesMissPatch;
    const BezierPatch cyl = cylinderSpec(q(1), q(0), q(2)).surfaces[0][0];  // (a patch of the cylinder of radius 1 round the z axis, 0 <= z <= 2)
    double lo[3] = {1e300, 1e300, 1e300}, hi[3] = {-1e300, -1e300, -1e300}; for (const H4& c : cyl.h) for (int k = 0; k < 3; ++k) { const double x = (c[k] / c[3]).toDouble(); lo[k] = std::min(lo[k], x); hi[k] = std::max(hi[k], x); }
    const V3 mid = v3(Q::fromDouble((lo[0] + hi[0]) / 2), Q::fromDouble((lo[1] + hi[1]) / 2), q(1));
    auto planes = [&](const V3& n1, const Q& d1, const V3& n2, const Q& d2) { return std::array<BezierPatch, 2>{tbPlane(n1, d1, mid, 8, 0), tbPlane(n2, d2, mid, 8, 1)}; };
    // known answers: a line far from the patch; a line through it; a line through a control point; the same planes twice
    { const auto pl = planes(EZ, q(5), EX, q(0)); CHECK(twoPlanesMissPatch(pl[0], pl[1], cyl)); CHECK(triplePoints(pl[0], pl[1], cyl).empty()); }  // (z = 5: above the patch)
    { const auto pl = planes(EX, q(7), EY, q(7)); CHECK(twoPlanesMissPatch(pl[0], pl[1], cyl)); }  // (the vertical line through (7, 7))
    { const V3 c = fromH(cyl.h[0]), a = fromH(cyl.h[cyl.h.size() - 1]), m = (c + a) * q(1, 2);  // (through the middle of two control points, across: the hull is met - nothing is said)
      const auto pl = planes(EZ, dot(EZ, m), cross(EZ, a - c), dot(cross(EZ, a - c), m)); if (!isZero(cross(EZ, a - c))) CHECK(!twoPlanesMissPatch(pl[0], pl[1], cyl)); }
    { const V3 c = fromH(cyl.h[0]); const auto pl = planes(EZ, dot(EZ, c), EX, dot(EX, c)); CHECK(!twoPlanesMissPatch(pl[0], pl[1], cyl)); }  // (through a control point: (0, 0) is one of the pairs)
    { const auto pl = planes(EZ, q(5), EZ, q(5)); CHECK(!twoPlanesMissPatch(pl[0], pl[1], cyl) || triplePoints(pl[0], pl[1], cyl).empty()); }
    // random planes against patches of a cylinder, a sphere, a torus and a paraboloid: where the sieve says "none", the search finds none; and the two ways of asking give the same points
    std::vector<BezierPatch> ps; for (const TbSpec& sp : {cylinderSpec(q(1), q(0), q(2)), ballCylinderSpec(q(1, 5), q(1, 7)), torusSectorSpec(), capsuleSpec()}) for (const auto& S : sp.surfaces) if (!(S.size() == 1 && tb_detail::flatParallelogram(S[0]))) ps.push_back(S[0]);
    std::mt19937 rng(20261211); auto ri = [&](int a, int b) { return (int)(rng() % (unsigned)(b - a + 1)) + a; }; int none = 0, some = 0, asked = 0, thrown = 0;
    for (int it = 0; it < 12 * RANDOM_N; ++it) {
      const BezierPatch& P = ps[(size_t)it % ps.size()]; const size_t i = rng() % P.h.size(); const V3 c = fromH(P.h[i]);
      V3 n1 = v3(q(ri(-5, 5)), q(ri(-5, 5)), q(ri(-5, 5))), n2 = v3(q(ri(-5, 5)), q(ri(-5, 5)), q(ri(-5, 5))); if (isZero(cross(n1, n2))) continue;
      const V3 at = c + v3(q(ri(-12, 12), 8), q(ri(-12, 12), 8), q(ri(-12, 12), 8));  // (a line near a control point)
      const BezierPatch A = tbPlane(n1, dot(n1, at), at, 12, 0), B = tbPlane(n2, dot(n2, at), at, 12, 1); ++asked;
      const bool miss = twoPlanesMissPatch(A, B, P); std::vector<TriplePoint> found; bool threw = false;
      try { found = triplePoints(A, B, P); } catch (const std::runtime_error&) { threw = true; ++thrown; }
      if (miss) { ++none; CHECK(threw || found.empty()); } else if (!threw && !found.empty()) ++some;
      // (the two ways: with the shortcuts triplePointsFor asks the sieve first)
      std::vector<TriplePoint> w[2]; bool t[2] = {false, false};
      for (int on = 0; on < 2; ++on) { const bool was = tbShortcuts(); tbShortcuts() = on != 0; try { w[on] = tb_detail::triplePointsFor(false, A, B, P, SsiOptions()); } catch (const std::runtime_error&) { t[on] = true; } tbShortcuts() = was; }
      bool sameAnswer = (t[0] && (t[1] || (miss && w[1].empty()))) || (!t[0] && !t[1] && w[0].size() == w[1].size());
      if (!t[0] && !t[1]) for (size_t k = 0; sameAnswer && k < w[0].size(); ++k) for (int a = 0; a < 6; ++a) if (!sameIv(w[0][k].x[a], w[1][k].x[a])) sameAnswer = false;
      CHECK(sameAnswer);
    }
    std::printf("  two planes and a patch, %d random lines near the patches: the sieve says none %d times (the search agrees every time), common points found %d times, the search gave up %d times  (%.1f s)\n", asked, none, some, thrown, now() - t0);
    CHECK(none >= asked / 10 && some >= asked / 20); }
  // ---- the sieve of two planes and a patch, in double intervals first (twoPlanesMissPatchZ): it says "none" only where
  //      the exact test says so, and the sieve gives the same answer with it (tbShortcuts() on) and without it (off: the
  //      rational numbers alone). Random lines near the patches; and the degenerate ones: a line through a control
  //      point, a line through two control points, a line along the axis of the cylinder (the control points of the
  //      patch then fall on each other in pairs, seen along the line: the intervals cannot tell, the exact test does).
  { t0 = now(); std::vector<BezierPatch> ps; for (const TbSpec& sp : {cylinderSpec(q(1), q(0), q(2)), ballCylinderSpec(q(1, 5), q(1, 7)), torusSectorSpec(), capsuleSpec()}) for (const auto& S : sp.surfaces) if (!(S.size() == 1 && tb_detail::flatParallelogram(S[0]))) ps.push_back(S[0]);
    int asked = 0, exactNone = 0, zNone = 0, onlyExact = 0; double secZ = 0, secQ = 0;
    auto one = [&](const BezierPatch& A, const BezierPatch& B, const BezierPatch& P, int expect) {  // expect: 1 none, 0 not said, -1 not known
      ++asked; const bool was = tbShortcuts();
      tbShortcuts() = false; double t1 = now(); const bool ex = tb_detail::twoPlanesMissPatch(A, B, P); secQ += now() - t1;
      tbShortcuts() = true; t1 = now(); const bool both = tb_detail::twoPlanesMissPatch(A, B, P); secZ += now() - t1; tbShortcuts() = was;
      const bool z = tb_detail::twoPlanesMissPatchZ(A, B, P);
      CHECK(both == ex); CHECK(!z || ex); if (expect >= 0) CHECK(ex == (expect == 1));
      if (ex) ++exactNone; if (z) ++zNone; if (ex && !z) ++onlyExact; return z; };
    const BezierPatch cyl = ps[0]; const V3 c0 = fromH(cyl.h[0]), c1 = fromH(cyl.h[cyl.h.size() - 1]);
    auto pl = [&](const V3& n1, const V3& n2, const V3& at) { return std::array<BezierPatch, 2>{tbPlane(n1, dot(n1, at), at, 12, 0), tbPlane(n2, dot(n2, at), at, 12, 1)}; };
    { const auto p = pl(EZ, EX, v3(q(0), q(0), q(5))); CHECK(one(p[0], p[1], cyl, 1)); }                        // far above the patch: the intervals say it
    { const auto p = pl(EX, EY, v3(q(7), q(7), q(0))); CHECK(one(p[0], p[1], cyl, 1)); }                        // along the axis, far away: all the control points on one side of a plane
    { const auto p = pl(EX, EY, c0); CHECK(!one(p[0], p[1], cyl, 0)); }                                         // along the axis, through a control point
    { const auto p = pl(EZ, EX, c0); CHECK(!one(p[0], p[1], cyl, 0)); }                                         // through a control point
    { const V3 d = c1 - c0; V3 n1 = cross(d, EX); if (isZero(n1)) n1 = cross(d, EY); const auto p = pl(n1, cross(d, n1), c0); CHECK(!one(p[0], p[1], cyl, 0)); }  // through two control points
    { const auto p = pl(EZ, EZ, v3(q(0), q(0), q(5))); one(p[0], p[1], cyl, -1); }                              // the same plane twice
    std::mt19937 rng(20261213); auto ri = [&](int a, int b) { return (int)(rng() % (unsigned)(b - a + 1)) + a; };
    for (int it = 0; it < 40 * RANDOM_N; ++it) {
      const BezierPatch& P = ps[(size_t)it % ps.size()]; const V3 c = fromH(P.h[rng() % P.h.size()]);
      V3 n1 = v3(q(ri(-5, 5)), q(ri(-5, 5)), q(ri(-5, 5))), n2 = v3(q(ri(-5, 5)), q(ri(-5, 5)), q(ri(-5, 5))); if (isZero(cross(n1, n2))) continue;
      // (near a control point; one time in four THROUGH it, and one in four through it and another control point)
      V3 at = c + v3(q(ri(-12, 12), 8), q(ri(-12, 12), 8), q(ri(-12, 12), 8));
      if (it % 4 == 1) at = c;
      if (it % 4 == 2) { const V3 d = fromH(P.h[rng() % P.h.size()]) - c; if (isZero(d)) continue; n1 = cross(d, n1); if (isZero(n1)) continue; n2 = cross(d, n1); at = c; }
      const auto p = pl(n1, n2, at); one(p[0], p[1], P, -1);
    }
    // (lines along the axis of the cylinder, close to the patch, between planes that are turned: the control points fall
    //  on each other in pairs seen along the line, so no pair is alone furthest round, and where no one of the four lines
    //  tried has them all on one side the intervals say nothing - the exact test alone tells)
    for (int it = 0; it < 60 * RANDOM_N; ++it) {
      const V3 c = fromH(cyl.h[rng() % cyl.h.size()]); V3 n1 = v3(q(ri(-5, 5)), q(ri(-5, 5)), q(0)), n2 = v3(q(ri(-5, 5)), q(ri(-5, 5)), q(0)); if (isZero(cross(n1, n2))) continue;
      const auto p = pl(n1, n2, c + v3(q(ri(-6, 6), 16), q(ri(-6, 6), 16), q(0))); one(p[0], p[1], cyl, -1); }
    std::printf("  the sieve in intervals first: %d lines, none by the exact test %d times, of those by the intervals already %d and by the exact test alone %d; the same answer with and without every time  (%.3f s with the intervals, %.3f s without)\n", asked, exactNone, zNone, onlyExact, secZ, secQ);
    CHECK(zNone > 0 && onlyExact > 0 && zNone * 2 >= exactNone && exactNone * 8 >= asked && (asked - exactNone) * 8 >= asked); (void)t0; }
  // ---- where the edges of a face cross a line across a patch (lineAcross), asked of the one side of the part of the
  //      patch (lineAcrossIn quick: sidePoints) and of the whole of intersectPatches, as it was until 2026-12-11: where
  //      both tell, the same crossings in the same order with the same sides (each a proved point: the boxes meet);
  //      never one telling and the other refusing the solid; and lineAcross with the shortcuts tells wherever it tells
  //      without them. Lines at plain places, the line u = 0 (the side of the patch itself: seams and rims lie on it)
  //      and lines through the vertices of the face (the double nearest to the vertex's own coordinate).
  { t0 = now(); int lines = 0, both = 0, onlyQuick = 0, onlyWhole = 0, neither = 0, crossings = 0, sameBits = 0, degenerate = 0, degenerateTold = 0; double sq = 0, sw = 0;
    using tb_detail::LineNode;
    std::vector<TbSpec> sps{cylinderSpec(q(1), q(0), q(2)), boxSpec(q(2), q(3), q(5)), capsuleSpec(), sphereCapSpec(q(1, 3)), torusSectorSpec(), ballCylinderSpec(q(1, 5), q(1, 7)), countersunkBlock(q(1), q(2), q(1), O).sp, specOfSolid(twoSlopes())};
    for (const TbSpec& sp : sps) {
      TbSolid T; try { T = tbBuild(sp); } catch (const BoolError&) { CHECK(false); continue; }
      tb_detail::Ctx C(T);
      for (const TbFace& F : T.faces) for (int p = 0; p < (int)T.surfaces[(size_t)F.surf].size(); ++p) {
        std::vector<std::pair<double, bool>> cs; for (int g : {0, 700, 1365, 2048, 2900, 3584}) cs.push_back({(double)g / 4096, g == 0});
        for (const TbUse& u : F.uses) { const TbEdge& e = T.edges[(size_t)u.edge]; for (int v : {e.v0, e.v1}) { if (v < 0) continue; const TbVertex& V = T.vertices[(size_t)v];
          for (int k = 0; k < 3; ++k) if (V.s[k] == F.surf && V.p[k] == p && V.pt.x[2 * k].lo > 0 && V.pt.x[2 * k].lo < 1 && cs.size() < 9) cs.push_back({V.pt.x[2 * k].lo, true}); } }
        for (const auto& cd : cs) {
          std::vector<LineNode> v[2], pub[2]; int r[2] = {0, 0}; std::string why[2];
          for (int quick = 0; quick < 2; ++quick) { const double t1 = now();
            try { r[quick] = tb_detail::lineAcrossIn(C, F, p, cd.first, v[quick], why[quick], quick != 0) ? 1 : 0; } catch (const BoolError& e) { r[quick] = 2; why[quick] = e.what(); CHECK(e.stage != "internal"); }
            (quick ? sq : sw) += now() - t1; }
          ++lines; if (cd.second) ++degenerate;
          CHECK(!(r[0] == 2 && r[1] == 1)); CHECK(!(r[1] == 2 && r[0] == 1));
          if (r[0] == 1 && r[1] == 1) { ++both; if (cd.second) ++degenerateTold; bool same = v[0].size() == v[1].size(), bits = same;
            for (size_t k = 0; same && k < v[0].size(); ++k) { same = v[0][k].up == v[1][k].up && v[0][k].r.lo <= v[1][k].r.hi && v[1][k].r.lo <= v[0][k].r.hi; bits = bits && sameIv(v[0][k].r, v[1][k].r); }
            CHECK(same); if (same && bits) ++sameBits; crossings += (int)v[0].size(); }
          else if (r[1] == 1) ++onlyQuick; else if (r[0] == 1) ++onlyWhole; else ++neither;
          // (lineAcross itself, with the shortcuts and without)
          int rp[2] = {0, 0}; std::string wp[2];
          for (int on = 0; on < 2; ++on) { const bool was = tbShortcuts(); tbShortcuts() = on != 0; try { rp[on] = tb_detail::lineAcross(C, F, p, cd.first, pub[on], wp[on]) ? 1 : 0; } catch (const BoolError& e) { rp[on] = 2; wp[on] = e.what(); } tbShortcuts() = was; }
          CHECK(rp[0] == r[0]); CHECK(rp[0] != 1 || rp[1] == 1); CHECK(rp[0] != 2 || rp[1] == 2); CHECK((rp[1] == 1) == (r[0] == 1 || r[1] == 1));
          if (rp[0] == 1 && rp[1] == 1) { bool same = pub[0].size() == pub[1].size(); for (size_t k = 0; same && k < pub[0].size(); ++k) same = pub[0][k].up == pub[1][k].up && pub[0][k].r.lo <= pub[1][k].r.hi && pub[1][k].r.lo <= pub[0][k].r.hi; CHECK(same); }
        }
      }
    }
    std::printf("  lines across the patches of %zu solids: %d lines (%d through a vertex or along a side of the patch, %d of those told both ways): both ways tell %d (%d crossings; %d lines with the same boxes to the last bit), the side alone tells and the whole way does not %d, the whole way alone %d, neither %d  (%.2f s by the side alone, %.2f s the whole way)\n",
                sps.size(), lines, degenerate, degenerateTold, both, crossings, sameBits, onlyQuick, onlyWhole, neither, sq, sw);
    CHECK(both >= 100); CHECK(crossings >= 60); CHECK(degenerate >= 40); }
  // ---- a search over three whole patches that runs out of its budget (a small budget, here): the points near the vertex
  //      are taken instead, and the next vertex on the same three patches does not search the whole patches again
  { t0 = now(); int built = 0, refusedN = 0, spentN = 0; const bool profWas = tbProf().on; tbProf().on = true;
    for (const int budget : {8, 16, 32, 64, 128, 256, 1024}) for (const TbSpec& sp : {cylinderSpec(q(1), q(0), q(2)), capsuleSpec(), sphereCapSpec(q(1, 3)), ballCylinderSpec(q(1, 5), q(1, 7)), countersunkBlock(q(1), q(2), q(1), O).sp, specOfSolid(twoSlopes())}) {
      SsiOptions opt; opt.maxBoxes = budget; Built b[2];
      for (int on = 0; on < 2; ++on) { const bool was = tbShortcuts(); tbShortcuts() = on != 0; const long long before = tbProf().t["build.vertex.spent"].second;
        try { b[on].T = tbBuild(sp, opt, nullptr, &b[on].v); b[on].ok = true; } catch (const BoolError& e) { b[on].why = e.what(); b[on].stage = e.stage; }
        if (on) spentN += (int)(tbProf().t["build.vertex.spent"].second - before); tbShortcuts() = was; }
      bool good = b[0].ok == b[1].ok && b[0].stage != "internal" && b[1].stage != "internal";
      if (b[0].ok && b[1].ok) { ++built; good = good && sameSolid(b[0].T, b[1].T); for (int k = 0; k < 3; ++k) good = good && b[0].v.v[k] == b[1].v.v[k]; } else ++refusedN;
      CHECK(good); if (!good) std::printf("    budget %d: with the shortcuts %s, without %s\n", budget, b[1].ok ? "built" : b[1].why.c_str(), b[0].ok ? "built" : b[0].why.c_str());
    }
    tbProf().on = profWas;
    std::printf("  small budgets of the search: %d solids built the same either way, %d refused either way; a search that had run out was not made again %d times  (%.1f s)\n", built, refusedN, spentN, now() - t0); }
}

// ---------------------------------------------------------------- the books of a tangent edge: smooth, a cusp, or no boundary
// The plane y = 0 (N_a = +y) and the cylinder x^2 + (y - 1)^2 = 1 touch along the z axis; the auxiliary plane is x = 0
// (N_M = +x). Every way of saying which way the two faces look (sign), on which side of the auxiliary plane they lie
// (side), and whether the two normals agree (nn: N_b = nn N_a on the line): twinCheck against plain vectors. A face
// that looks along o and lies towards i from its edge runs the edge along i x o (seen from outside, the face is on the
// left). The boundary is closed there when the two run against each other; it is smooth when the two look the same
// way, and a cusp when they look against each other - then, and only then, the two lie on one side of the plane.
static void testTwinBooks() {
  std::printf("[the books of a tangent edge: 32 ways of two faces at one line, against vectors]\n");
  int closedN = 0, smoothN = 0, cuspN = 0;
  auto crossI = [](const int a[3], const int b[3], int c[3]) { c[0] = a[1] * b[2] - a[2] * b[1]; c[1] = a[2] * b[0] - a[0] * b[2]; c[2] = a[0] * b[1] - a[1] * b[0]; };
  for (int m = 0; m < 32; ++m) {
    const int sa = m & 1 ? 1 : -1, sb = m & 2 ? 1 : -1, ta = m & 4 ? 1 : -1, tb = m & 8 ? 1 : -1, nn = m & 16 ? 1 : -1;
    // the vectors
    const int Na[3] = {0, 1, 0}, Nb[3] = {0, nn, 0}, NM[3] = {1, 0, 0};
    const int oa[3] = {0, sa, 0}, ob[3] = {0, sb * nn, 0}, ia[3] = {ta, 0, 0}, ib[3] = {tb, 0, 0}; int ra[3], rb[3], da[3], db[3];
    crossI(ia, oa, ra); crossI(ib, ob, rb); crossI(NM, Na, da); crossI(NM, Nb, db);  // (the way each face runs the line; the direction of each half, N_sj x N_si)
    const bool closed = ra[2] == -rb[2], smooth = oa[1] == ob[1];
    // the books
    TbSolid T; T.edges.resize(2); T.edges[0].si = 0; T.edges[0].sj = 2; T.edges[1].si = 1; T.edges[1].sj = 2;
    T.edges[0].v0 = 0; T.edges[0].v1 = 1; T.edges[1].v0 = nn > 0 ? 0 : 1; T.edges[1].v1 = nn > 0 ? 1 : 0;  // (the same two points, each half from its first to its second along its own direction)
    T.twin = {1, 0}; T.faces.resize(2); T.faces[0].surf = 0; T.faces[0].sign = sa; T.faces[0].uses.push_back(TbUse{0, ta}); T.faces[1].surf = 1; T.faces[1].sign = sb; T.faces[1].uses.push_back(TbUse{1, tb});
    TbTouch tc; tc.aux = 2; tc.nn = nn; T.touch[{0, 1}] = tc;
    std::vector<std::vector<std::pair<int, int>>> usesOf(2);
    for (int f = 0; f < 2; ++f) usesOf[(size_t)f].push_back({f, tb_detail::runs(T, T.faces[(size_t)f], T.faces[(size_t)f].uses[0])});
    CHECK(usesOf[0][0].second == ra[2] * da[2] && usesOf[1][0].second == rb[2] * db[2]);  // (runs: along the half's own direction or against it)
    auto accepted = [&]() { try { tb_detail::twinCheck(T, 0, usesOf); tb_detail::twinCheck(T, 1, usesOf); return 1; } catch (const BoolError& e) { return e.stage == "unsupported" ? 0 : -1; } };
    const int with = accepted(); int without; { const TbNoCusp guard; without = accepted(); }
    CHECK(with == (closed ? 1 : 0)); CHECK(without == (closed && smooth ? 1 : 0));
    CHECK(tbCusp(T, 0) == !smooth && tbCusp(T, 1) == !smooth); CHECK(tbCusps(T) == (smooth ? 0 : 1));
    if (closed) { CHECK((ta == tb) == !smooth); ++closedN; ++(smooth ? smoothN : cuspN); }  // (a closed boundary: one side of the auxiliary plane exactly when it is a cusp)
    // (the halves must end in the same points: the second half turned round is refused)
    if (closed) { std::swap(T.edges[1].v0, T.edges[1].v1); CHECK(accepted() == 0); }
  }
  std::printf("  %d of 32 are a closed boundary: %d smooth, %d cusps (refused while TbNoCusp lives)\n", closedN, smoothN, cuspN);
  CHECK(closedN == 16 && smoothN == 8 && cuspN == 8);
  // (an edge that is no half of a tangent edge, and a ridge - TbTouch::cross -, are no cusps)
  { TbSolid T; T.edges.resize(2); T.edges[0].sj = T.edges[1].sj = 2; T.edges[1].si = 1; T.faces.resize(2); T.faces[0].sign = 1; T.faces[1].surf = 1; T.faces[1].sign = 1; T.faces[0].uses.push_back(TbUse{0, 1}); T.faces[1].uses.push_back(TbUse{1, 1});
    CHECK(!tbCusp(T, 0) && tbCusps(T) == 0); T.twin = {1, 0}; TbTouch tc; tc.aux = 2; tc.nn = -1; tc.cross = true; T.touch[{0, 1}] = tc; CHECK(!tbCusp(T, 0) && tbCusps(T) == 0); T.touch[{0, 1}].cross = false; CHECK(tbCusp(T, 0) && tbCusps(T) == 1); }
}
// (2026-12-17) A face that crosses itself in a point of the list of vertices. tbCheck, where it asks whether two
// edges of a face cross, looked for the common points of the three surfaces and passed over every point that it found
// in the list of the vertices of the solid ("a vertex: known") - whether or not the two edges END there. The list of a
// solid that an operation has made holds points in which no edge ends (docs/DESIGN.md, "頂点の表にあって..."), and a
// vertex of the solid may be the end of other edges than the two asked about.
// The solid: the prism over a quadrilateral whose sides P2P1 and P4P3 cross (a bow-tie; the larger lobe runs the right
// way round, so that the volume by the faces is positive: 4 h). Its top and its bottom cross themselves in one point
// each; tbBuild refuses it. The books are made by tbBuildParts (not a solid: no check), and tbCheck is asked
//  - as they are: refused where the two edges of the top are asked about;
//  - with the two crossing points put into the list of the vertices (the points of the top or the bottom and the two
//    sides, as triplePointsFor gives them): refused all the same - until 2026-12-17 this PASSED all of tbCheck.
static Solid bowTie(const Q& h, const std::vector<std::array<Q, 2>>& poly) {
  Solid S; const int n = (int)poly.size(); for (int z = 0; z < 2; ++z) for (const auto& pq : poly) S.verts.push_back(v3(pq[0], pq[1], z ? h : q(0)));
  Face top; top.pl = Plane{EZ, h}; top.loops.push_back(Loop()); for (int i = 0; i < n; ++i) top.loops[0].v.push_back(n + i);
  Face bot; bot.pl = Plane{EZ * q(-1), q(0)}; bot.loops.push_back(Loop()); for (int i = n - 1; i >= 0; --i) bot.loops[0].v.push_back(i);
  S.faces.push_back(top); S.faces.push_back(bot);
  for (int i = 0; i < n; ++i) { const int j = (i + 1) % n; const V3 nn = v3(poly[(size_t)j][1] - poly[(size_t)i][1], poly[(size_t)i][0] - poly[(size_t)j][0], q(0));
    Face f; f.pl = Plane{nn, dot(nn, S.verts[(size_t)i])}; f.loops.push_back(Loop()); f.loops[0].v = {i, j, n + j, n + i}; S.faces.push_back(f); }
  return S;
}
static std::string checkWhy(const TbSolid& T) { std::string a, b; for (int on = 0; on < 2; ++on) { const bool was = tbShortcuts(); tbShortcuts() = on != 0; try { tbCheck(T); } catch (const BoolError& e) { (on ? a : b) = std::string(e.stage == "internal" ? "INTERNAL: " : "") + e.what(); } tbShortcuts() = was; }
  if ((a.empty()) != (b.empty())) return "DIFFERENT with and without the shortcuts: [" + a + "] [" + b + "]"; return a; }
static void testListedCrossing() {
  std::printf("[a face that crosses itself in a point of the list of vertices (tbCheck: two edges of a face)]\n"); const double t0 = now();
  auto listPoint = [](TbSolid& T, int s0, int s1, int s2) {  // the common point of three surfaces of one patch each, put into the list of vertices: no edge ends in it
    tb_detail::Ctx C(T); int s[3] = {s0, s1, s2}; std::sort(s, s + 3);
    const std::vector<TriplePoint> tp = tb_detail::triplePointsFor(false, T.surfaces[(size_t)s[0]][0], T.surfaces[(size_t)s[1]][0], T.surfaces[(size_t)s[2]][0], SsiOptions());
    if (tp.size() != 1) return false; TbVertex V; for (int k = 0; k < 3; ++k) { V.s[k] = s[k]; V.p[k] = 0; } V.pt = tp[0]; V.det = tb_detail::vertexDet(C, V); T.vertices.push_back(V); return true; };
  struct Case { const char* name; std::vector<std::array<Q, 2>> poly; Q h; bool crosses; double vol; int sideA, sideB; };  // sideA, sideB: the sides (faces 2 + i) that cross
  const std::vector<Case> cases{
    {"a quadrilateral (no crossing)", {{q(0), q(0)}, {q(4), q(0)}, {q(4), q(4)}, {q(0), q(2)}}, q(1), false, 12, 0, 2},
    {"a bow-tie", {{q(0), q(0)}, {q(0), q(2)}, {q(4), q(0)}, {q(4), q(4)}}, q(1), true, 4, 1, 3},
    {"the bow-tie sheared (x + y/3 + 1/7, 5y/4 + x/9), height 3/2", {{q(1, 7), q(0)}, {q(2, 3) + q(1, 7), q(5, 2)}, {q(4) + q(1, 7), q(4, 9)}, {q(4) + q(4, 3) + q(1, 7), q(5) + q(4, 9)}}, q(3, 2), true, 131.0 / 18, 1, 3}};
  for (const Case& cs : cases) {
    const TbSpec sp = specOfSolid(bowTie(cs.h, cs.poly)); const Built bt = buildWith(sp, true);
    tb_detail::TbTriples triples; TbSolid T; bool made = true; std::string why;
    try { T = tb_detail::tbBuildParts(sp, SsiOptions(), nullptr, triples); } catch (const BoolError& e) { made = false; why = e.what(); }
    CHECK(made); if (!made) { std::printf("  %s: the books are not made: %s\n", cs.name, why.c_str()); continue; }
    const std::string plain = checkWhy(T); TbSolid L = T; const size_t n0 = L.vertices.size();
    const bool put = listPoint(L, 0, 2 + cs.sideA, 2 + cs.sideB) && listPoint(L, 1, 2 + cs.sideA, 2 + cs.sideB); CHECK(put || !cs.crosses);
    const std::string listed = put ? checkWhy(L) : std::string("(no point)"); double vol = 0; try { vol = tbVolume(L).mean(); } catch (const BoolError&) {}
    std::printf("  %s: tbBuild %s; tbCheck of the books: %s; with the %d crossing points in the list of vertices: %s; volume by the faces %.9g\n", cs.name, bt.ok ? "builds it" : "refuses", plain.empty() ? "passes" : plain.substr(0, 110).c_str(), (int)(L.vertices.size() - n0), listed.empty() ? "PASSES" : listed.substr(0, 110).c_str(), vol);
    // (the sheared one is refused before its edges are asked about - by the sides of its edges one of its flat faces is the rest of its plane -, listed points or not)
    if (cs.crosses) { CHECK(!bt.ok); CHECK(near(vol, cs.vol)); CHECK(!plain.empty()); CHECK(!listed.empty()); CHECK(listed.find("INTERNAL") == std::string::npos && listed.find("DIFFERENT") == std::string::npos); }
    else { CHECK(bt.ok); CHECK(plain.empty()); CHECK(listed.empty()); CHECK(near(vol, cs.vol)); }  // (points of the list in which no edge ends, away from the edges: they change nothing)
  }
  { const Case& cs = cases[1]; const TbSpec sp = specOfSolid(bowTie(cs.h, cs.poly)); tb_detail::TbTriples triples; const TbSolid T = tb_detail::tbBuildParts(sp, SsiOptions(), nullptr, triples);
    CHECK(checkWhy(T).find("two edges of one face cross away from their vertices") != std::string::npos);  // (this one is refused by nothing else)
    TbSolid L = T; CHECK(listPoint(L, 0, 3, 5) && listPoint(L, 1, 3, 5)); CHECK(checkWhy(L).find("two edges of one face cross") != std::string::npos);
    TbSolid L1 = T; CHECK(listPoint(L1, 0, 3, 5)); CHECK(!checkWhy(L1).empty()); }  // (one of the two points listed: the other face is still asked)
  // random bow-ties (0, 0) (0, c) (w, 0) (w, d), d > c: the sides (0, c)-(w, 0) and (w, d)-(0, 0) cross; volume (the larger lobe less the smaller) h w (d - c) / 2 ... by the faces
  { std::mt19937 rng(20261217); auto u = [&](int lo, int hi) { return q((long long)(lo * 16 + (int)(rng() % (unsigned)((hi - lo) * 16 + 1))), 16); };
    int n = 0, plainCross = 0, plainOther = 0, listedRefused = 0, listedPassed = 0, simpleOk = 0, simpleN = 0;
    for (int it = 0; it < 4 * RANDOM_N; ++it) { const Q c = u(1, 3), w = u(3, 5), d = c + u(1, 3), h = u(1, 2);
      const std::vector<std::array<Q, 2>> poly{{q(0), q(0)}, {q(0), c}, {w, q(0)}, {w, d}};
      const TbSpec sp = specOfSolid(bowTie(h, poly)); tb_detail::TbTriples triples; TbSolid T; try { T = tb_detail::tbBuildParts(sp, SsiOptions(), nullptr, triples); } catch (const BoolError&) { continue; }
      ++n; const std::string plain = checkWhy(T); if (plain.find("cross away from their vertices") != std::string::npos) ++plainCross; else if (!plain.empty()) ++plainOther;
      TbSolid L = T; if (!listPoint(L, 0, 3, 5) || !listPoint(L, 1, 3, 5)) continue; const std::string listed = checkWhy(L); if (listed.empty()) { ++listedPassed; std::printf("    a bow-tie with its crossing points listed PASSES: c %.4f w %.4f d %.4f\n", c.toDouble(), w.toDouble(), d.toDouble()); } else ++listedRefused;
      CHECK(listed.find("INTERNAL") == std::string::npos && listed.find("DIFFERENT") == std::string::npos);
      // the same four lines round a quadrilateral that does not cross itself, the two other points of the four lines listed: built, and passed with them
      const std::vector<std::array<Q, 2>> simple{{q(0), q(0)}, {w, q(0)}, {w, d}, {q(0), c}}; ++simpleN;
      try { TbSolid S = tbBuild(specOfSolid(bowTie(h, simple))); if (listPoint(S, 0, 2, 4) && listPoint(S, 1, 2, 4) && checkWhy(S).empty() && near(tbVolume(S).mean(), (h * w * (c + d) * q(1, 2)).toDouble())) ++simpleOk; } catch (const BoolError&) {}
    }
    std::printf("  %d random bow-ties: tbCheck of the books refuses %d for the two edges that cross, %d for another reason; with the crossing points listed: %d refused, %d PASSED. %d quadrilaterals of the same lines with the two other points listed: %d pass with their volume\n", n, plainCross, plainOther, listedRefused, listedPassed, simpleN, simpleOk);
    CHECK(n > 0 && plainCross + plainOther == n && listedPassed == 0 && listedRefused == n && plainCross > 0); CHECK(simpleOk == simpleN); }
  std::printf("  points of the list asked about by tbCheck (two edges of a face) so far: %lld the common end of the two, %lld on no arc of one of them, %lld asked like any other point  (%.1f s)\n", tbDeepListed()[0], tbDeepListed()[1], tbDeepListed()[2], now() - t0);
}

// (2026-12-18) The three places where tbCheck meets a point of the list of vertices on the curve of an edge, each with
// books made by hand (tbBuildParts, then the list and the curves changed as an operation leaves them):
//  (1) touchApart, `strays`: a point of the auxiliary surface in the MIDDLE of an edge, held in the list as a vertex
//      in which an arc of the edge ends. Until 2026-12-17 it was passed over ("a vertex: known").
//  (2) tbCheck, two edges of a face: the point where they cross is NOT in the list, but a vertex of another three
//      surfaces is there, in the middle of one of the two edges. Until 2026-12-17: "the edge does not reach it".
//  (3) the same with that vertex on the curve of the edge and on NO arc of it (the lines of two sides of a face that
//      meet outside the face): the edge does not reach the point - since 2026-12-18 proved by tracing the curve with
//      the node put where the point is, not by the meeting of two boxes. Passed before and now.
// The solids: a prism over a polygon (bowTie); surface 0 the top, 1 the bottom, 2 + i the side P_i P_i+1.
static int addPlane(TbSolid& T, const V3& n, const Q& d, const V3& mid, double reach) { T.surfaces.push_back({tbPlane(n, d, mid, reach, 40 + (int)T.surfaces.size())}); return (int)T.surfaces.size() - 1; }
static int listVertex(TbSolid& T, int s0, int s1, int s2) {  // the common point of three surfaces of one patch each, put into the list of vertices: no edge ends in it. -1: there is not one such point
  tb_detail::Ctx C(T); int s[3] = {s0, s1, s2}; std::sort(s, s + 3);
  const std::vector<TriplePoint> tp = tb_detail::triplePointsFor(false, T.surfaces[(size_t)s[0]][0], T.surfaces[(size_t)s[1]][0], T.surfaces[(size_t)s[2]][0], SsiOptions());
  if (tp.size() != 1) return -1; TbVertex V; for (int k = 0; k < 3; ++k) { V.s[k] = s[k]; V.p[k] = 0; } V.pt = tp[0]; V.det = tb_detail::vertexDet(C, V); T.vertices.push_back(V); if (!T.same.empty()) T.same.push_back((int)T.vertices.size() - 1); return (int)T.vertices.size() - 1; }
// the vertex v put on the curve of the surfaces i < j (one patch each) as a node, the arcs of the edges there cut by it - what an operation does with a point on an edge
static int putOnCurve(TbSolid& T, int v, int i, int j) {
  const auto it = T.pairs.find({i, j}); if (it == T.pairs.end()) return -1; auto pr = std::make_shared<TbPair>(*it->second);
  std::vector<SsiNode>& ex = pr->extras[{0, 0}]; ex.push_back(tb_detail::vertexNode(T.vertices[(size_t)v], v, i, j));
  PatchIntersection now = tb_detail::retrace(T, i, j, *pr, 0, 0, ex, SsiOptions()); const tb_detail::Arcs A = tb_detail::arcsOf(now); int cut = 0;
  for (TbEdge& e : T.edges) { if (e.si != i || e.sj != j) continue; std::vector<TbStep> steps; for (const TbStep& st : e.steps) { const std::vector<TbStep> r = tb_detail::remap(A, now, st); if (r.size() > 1) ++cut; steps.insert(steps.end(), r.begin(), r.end()); } e.steps = steps; }
  pr->I.pairs[0][0] = std::move(now); it->second = pr; return cut; }
static int edgeOn(const TbSolid& T, int i, int j) { for (size_t e = 0; e < T.edges.size(); ++e) if (T.edges[e].si == std::min(i, j) && T.edges[e].sj == std::max(i, j)) return (int)e; return -1; }
static void testListedProofs() {
  std::printf("[points of the list of vertices on the curve of an edge: in the middle of it, and on no arc of it (touchApart; tbCheck, two edges of a face)]\n"); const double t0 = now();
  // ---- (1) touchApart: the square [0, 4]^2 x [0, 1]; the top's edges on the sides y = 0 (surface 2) and y = 4 (surface 4), said to be on
  // surfaces that touch, with the auxiliary plane x = 2 (through the middle of both edges) or x = 0 (through an end of both: the side 5)
  { const std::vector<std::array<Q, 2>> sq{{q(0), q(0)}, {q(4), q(0)}, {q(4), q(4)}, {q(0), q(4)}}; tb_detail::TbTriples triples;
    TbSolid T = tb_detail::tbBuildParts(specOfSolid(bowTie(q(1), sq)), SsiOptions(), nullptr, triples); CHECK(checkWhy(T).empty());
    const int Z = addPlane(T, v3(q(1), q(0), q(0)), q(2), v3(q(2), q(2), q(1, 2)), 9), eX = edgeOn(T, 0, 2), eY = edgeOn(T, 0, 4); CHECK(Z == 6 && eX >= 0 && eY >= 0);
    auto apart = [&](const TbSolid& S, int aux, bool only) -> std::string { tb_detail::Ctx C(S); TbTouch tc; tc.aux = aux; tc.nn = 1; tc.only = only; std::map<std::array<int, 6>, std::vector<TriplePoint>> found;
      try { tb_detail::touchApart(C, S.faces[0], eX, 0, 0, eY, 0, 0, tc, found, SsiOptions()); } catch (const BoolError& e) { return std::string(e.stage == "unsupported" ? "" : "INTERNAL: ") + e.what(); } return ""; };
    if (eX >= 0 && eY >= 0) {
      const std::string plain = apart(T, Z, true), ends = apart(T, 5, true);
      CHECK(plain.find("both pass through the surface of the touching curve") != std::string::npos);  // (the two points are in no list: found by tracing)
      CHECK(ends.empty());                                                                          // (the plane x = 0 meets both edges in their ends: vertices of these very three surfaces)
      TbSolid L = T; const int vX = listVertex(L, 0, 2, Z), vY = listVertex(L, 0, 4, Z); CHECK(vX >= 0 && vY >= 0);
      const std::string listedOnly = vX >= 0 && vY >= 0 ? apart(L, Z, true) : "?";
      CHECK(listedOnly.find("both pass through") != std::string::npos);                               // (in the list, on no curve yet: as before)
      const int cX = putOnCurve(L, vX, 0, 2), cY = putOnCurve(L, vY, 0, 4); CHECK(cX == 1 && cY == 1); CHECK(L.edges[(size_t)eX].steps.size() == T.edges[(size_t)eX].steps.size() + 1);
      const std::string onArc = apart(L, Z, true), onArcMore = apart(L, Z, false);
      CHECK(onArc.find("both pass through") != std::string::npos);      // (until 2026-12-17: passed - "a vertex on this curve")
      CHECK(onArcMore.empty());  // (surfaces that may meet elsewhere too: these two edges are apart by their boxes, before anything is asked of the auxiliary plane)
      // one of the two only: with surfaces that meet nowhere else one edge that stays off the auxiliary surface is enough
      TbSolid L1 = T; const int v1 = listVertex(L1, 0, 2, Z); CHECK(v1 >= 0 && putOnCurve(L1, v1, 0, 2) == 1); CHECK(apart(L1, Z, true).find("both pass through") != std::string::npos);  // (the other is found by tracing)
      // a point of the auxiliary plane in an END of the edge, held as a vertex of OTHER three surfaces (the plane x = y through the corners (0, 0) and (4, 4)): that
      // it is the end is taken from the meeting of the boxes of the two ("a vertex on this curve": not proved - recorded, 2026-12-18)
      { TbSolid D = T; const int Zd = addPlane(D, v3(q(1), q(-1), q(0)), q(0), v3(q(2), q(2), q(1, 2)), 9); const std::string diag = apart(D, Zd, true);
        std::printf("  touchApart: the auxiliary plane through the middle of both edges: %s; through an end of both (the side's own plane): %s; the two points listed and on the arcs: %s; the plane x = y through an end of both, vertices of other surfaces there: %s\n",
          plain.empty() ? "PASSES" : "refused", ends.empty() ? "passes" : "REFUSED", onArc.empty() ? "PASSES" : "refused", diag.empty() ? "passes (taken for the end)" : "REFUSED");
        CHECK(diag.empty()); }  // (passes: the point meets the node of the end vertex - that it IS that vertex is not proved, tb.hpp)
    } }
  // ---- (2) the bow-tie (0, 0) (0, 2) (4, 0) (4, 4): the sides 3 and 5 cross in (4/3, 4/3). The crossing points of the top and of the bottom are not
  // listed; the points of the top (the bottom), the side 3 and the plane x = 4/3 ARE, and lie on the curves of the side 3 as nodes in the middle of its edges
  { const std::vector<std::array<Q, 2>> bt{{q(0), q(0)}, {q(0), q(2)}, {q(4), q(0)}, {q(4), q(4)}}; tb_detail::TbTriples triples;
    const TbSolid T = tb_detail::tbBuildParts(specOfSolid(bowTie(q(1), bt)), SsiOptions(), nullptr, triples);
    CHECK(checkWhy(T).find("two edges of one face cross away from their vertices") != std::string::npos);
    TbSolid L = T; const int Z = addPlane(L, v3(q(1), q(0), q(0)), q(4, 3), v3(q(2), q(2), q(1, 2)), 9);
    const int w0 = listVertex(L, 0, 3, Z), w1 = listVertex(L, 1, 3, Z); CHECK(w0 >= 0 && w1 >= 0);
    if (w0 >= 0 && w1 >= 0) { const long long before3 = tbDeepListed()[3];
      CHECK(putOnCurve(L, w0, 0, 3) == 1 && putOnCurve(L, w1, 1, 3) == 1);
      const std::string why = checkWhy(L); std::printf("  the bow-tie, a vertex of other surfaces in the crossing point, in the middle of one of the two edges: %s\n", why.empty() ? "PASSES" : why.substr(0, 110).c_str());
      CHECK(why.find("two edges of one face cross") != std::string::npos);  // (until 2026-12-17: PASSED all of tbCheck)
      CHECK(tbDeepListed()[3] > before3); } }
  // ---- (3) a trapezium (0, 0) (4, 0) (3, 2) (1, 2): the lines of the sides 3 and 5 meet in (2, 4), outside the face. The points of the top (the bottom),
  // the side 3 and the plane y = 4 are listed and lie on the curves of the side 3 - beyond the ends of its edges: on no arc of them
  { const std::vector<std::array<Q, 2>> tz{{q(0), q(0)}, {q(4), q(0)}, {q(3), q(2)}, {q(1), q(2)}}; tb_detail::TbTriples triples;
    const TbSolid T = tb_detail::tbBuildParts(specOfSolid(bowTie(q(1), tz)), SsiOptions(), nullptr, triples); CHECK(checkWhy(T).empty());
    TbSolid L = T; const int Z = addPlane(L, v3(q(0), q(1), q(0)), q(4), v3(q(2), q(2), q(1, 2)), 9);
    const int w0 = listVertex(L, 0, 3, Z), w1 = listVertex(L, 1, 3, Z); CHECK(w0 >= 0 && w1 >= 0);
    if (w0 >= 0 && w1 >= 0) { const long long before4 = tbDeepListed()[4];
      CHECK(putOnCurve(L, w0, 0, 3) == 0 && putOnCurve(L, w1, 1, 3) == 0);
      const std::string why = checkWhy(L); std::printf("  the trapezium, a vertex of other surfaces where the lines of two sides meet, on no arc of an edge: %s (asked %lld times)\n", why.empty() ? "passes" : why.substr(0, 110).c_str(), tbDeepListed()[4] - before4);
      CHECK(why.empty()); CHECK(tbDeepListed()[4] > before4); CHECK(near(tbVolume(L).mean(), 6)); } }
  // ---- at random: bow-ties and trapezia, the plane through the point at a random angle (the referee: the polygon crosses itself or not - by its corners)
  { std::mt19937 rng(20261218); auto u = [&](int lo, int hi) { return q((long long)(lo * 16 + (int)(rng() % (unsigned)((hi - lo) * 16 + 1))), 16); };
    int n = 0, bowRefused = 0, bowPassed = 0, trapPassed = 0, trapRefused = 0, skipped = 0;
    for (int it = 0; it < 4 * RANDOM_N; ++it) { const Q c = u(1, 3), w = u(3, 5), d = c + u(1, 3), h = u(1, 2), m = u(1, 3);
      for (int kind = 0; kind < 2; ++kind) {
        // the bow-tie (0, 0) (0, c) (w, 0) (w, d): the sides 3 and 5 cross in x = w c / (c + d), y = d x / w. The quadrilateral (0, 0) (w, 0) (w, d) (0, c) of the same four lines: the sides 3 (x = w) and 5 (x = 0) are parallel - so the trapezium is (0, 0) (w, 0) (w - 1, m) (1, m), whose sides 3 and 5 meet in (w / 2, m w / 2)
        const std::vector<std::array<Q, 2>> poly = kind == 0 ? std::vector<std::array<Q, 2>>{{q(0), q(0)}, {q(0), c}, {w, q(0)}, {w, d}} : std::vector<std::array<Q, 2>>{{q(0), q(0)}, {w, q(0)}, {w - q(1), m}, {q(1), m}};
        const Q px = kind == 0 ? w * c / (c + d) : w / q(2), py = kind == 0 ? d * c / (c + d) : m * w / q(2);
        tb_detail::TbTriples triples; TbSolid L; try { L = tb_detail::tbBuildParts(specOfSolid(bowTie(h, poly)), SsiOptions(), nullptr, triples); } catch (const BoolError&) { ++skipped; continue; }
        const Q a = u(-2, 2); const V3 nz = v3(q(1), a, q(0)); const int Z = addPlane(L, nz, px + a * py, v3(w / q(2), d / q(2), h / q(2)), 30);  // (a plane through the vertical line over the point, not along a side: sides 3 are x + (w / c) y = w and x = w + (1 - ...) - a slope the random angle does not hit; where it does, the point is not one point and the case is skipped)
        const int w0 = listVertex(L, 0, 3, Z), w1 = listVertex(L, 1, 3, Z); if (w0 < 0 || w1 < 0) { ++skipped; continue; }
        int c0 = -1, c1 = -1; try { c0 = putOnCurve(L, w0, 0, 3); c1 = putOnCurve(L, w1, 1, 3); } catch (const BoolError&) { ++skipped; continue; }
        ++n; const std::string why = checkWhy(L); CHECK(why.find("INTERNAL") == std::string::npos && why.find("DIFFERENT") == std::string::npos);
        if (kind == 0) { CHECK(c0 == 1 && c1 == 1); if (why.empty()) { ++bowPassed; std::printf("    a bow-tie PASSES: c %.4f w %.4f d %.4f a %.4f\n", c.toDouble(), w.toDouble(), d.toDouble(), a.toDouble()); } else ++bowRefused; }
        else { CHECK(c0 == 0 && c1 == 0); if (why.empty() && near(tbVolume(L).mean(), (h * m * (w + w - q(2)) / q(2)).toDouble())) ++trapPassed; else { ++trapRefused; std::printf("    a trapezium is refused: w %.4f m %.4f a %.4f: %.110s\n", w.toDouble(), m.toDouble(), a.toDouble(), why.c_str()); } } } }
    std::printf("  at random: %d solids (%d skipped); bow-ties with a vertex of other surfaces in the crossing point: %d refused, %d PASSED; trapezia with one where two sides' lines meet: %d pass with their volume, %d refused\n", n, skipped, bowRefused, bowPassed, trapPassed, trapRefused);
    CHECK(n > 0 && bowPassed == 0 && bowRefused > 0 && trapRefused == 0 && trapPassed > 0); }
  std::printf("  (%.1f s)\n", now() - t0);
}

// ---- touchApart: a point of an edge's two surfaces and the auxiliary surface that meets the node of a vertex on the edge's curve (2026-12-19) ----
// That such a point is not a point INSIDE the edge was taken from the meeting of the two boxes. Now: a vertex that is no
// end of the edge - the curve is traced again with that node put where the point is (as tbCheck does it of two edges of
// a face); an END of the edge - the point is that end when a vertex of the end's class names the auxiliary surface and
// lies in the box in which the point is the only common point of the three patches. Where the books do not say that the
// end lies on the auxiliary surface, nothing is proved (tbTouchProof 1: taken as before; 2: the point counts as on the edge).
// The solids: prisms over a quadrilateral, the top's edges on two sides said to lie on surfaces that touch, the auxiliary
// plane upright through a point of each of the two edges. The referee: where on its edge each of the two points lies.
static void testTouchProofs() {
  std::printf("[touchApart: a point that meets the node of a vertex on the edge's curve - proved to be an end of the edge, or off the edge, or neither]\n"); const double t0 = now();
  struct Told { std::string why; long long n[4]; };
  auto apart = [](const TbSolid& S, int eX, int eY, int aux, int mode) { Told r; const int was = tbTouchProof(); tbTouchProof() = mode; long long b[4]; for (int k = 0; k < 4; ++k) b[k] = tbTouchAsked()[k];
    { tb_detail::Ctx C(S); TbTouch tc; tc.aux = aux; tc.nn = 1; tc.only = true; std::map<std::array<int, 6>, std::vector<TriplePoint>> found;
      try { tb_detail::touchApart(C, S.faces[0], eX, 0, 0, eY, 0, 0, tc, found, SsiOptions()); } catch (const BoolError& e) { r.why = std::string(e.stage == "unsupported" ? "" : "INTERNAL: ") + e.what(); } }
    tbTouchProof() = was; for (int k = 0; k < 4; ++k) r.n[k] = tbTouchAsked()[k] - b[k]; return r; };
  // the vertex v said to be the same point as the end of the edge e that lies at (x, y) (the books: TbSolid::same)
  auto sameAsEnd = [](TbSolid& T, int v, int e, double x, double y) { if (T.same.size() < T.vertices.size()) { const size_t had = T.same.size(); T.same.resize(T.vertices.size()); for (size_t k = had; k < T.same.size(); ++k) T.same[k] = (int)k; }
    tb_detail::Ctx C(T); for (int w : {T.edges[(size_t)e].v0, T.edges[(size_t)e].v1}) { const std::array<double, 3> X = tb_detail::pointOf(C, T.vertices[(size_t)w]); if (std::fabs(X[0] - x) < 1e-9 && std::fabs(X[1] - y) < 1e-9) { T.same[(size_t)v] = tbSame(T, w); return true; } } return false; };
  auto prism = [](const std::vector<std::array<Q, 2>>& poly, const Q& h) { tb_detail::TbTriples triples; return tb_detail::tbBuildParts(specOfSolid(bowTie(h, poly)), SsiOptions(), nullptr, triples); };
  // the upright plane through (ax, ay) and (bx, by)
  auto through = [](TbSolid& T, const Q& ax, const Q& ay, const Q& bx, const Q& by, const V3& mid) { const V3 n = v3(by - ay, ax - bx, q(0)); return addPlane(T, n, n[0] * ax + n[1] * ay, mid, 30); };
  const auto refused = [](const std::string& w) { return w.find("both pass through the surface of the touching curve") != std::string::npos; };
  // ---- known: the square [0, 4]^2 x [0, 1], the edges of the top on y = 0 (surface 2) and y = 4 (surface 4)
  { const std::vector<std::array<Q, 2>> sq{{q(0), q(0)}, {q(4), q(0)}, {q(4), q(4)}, {q(0), q(4)}}; const TbSolid T = prism(sq, q(1)); const int eX = edgeOn(T, 0, 2), eY = edgeOn(T, 0, 4); CHECK(eX >= 0 && eY >= 0);
    // (1) the plane of the side x = 0: the ends are vertices of these very three surfaces - proved, in every mode
    const Told own1 = apart(T, eX, eY, 5, 1), own2 = apart(T, eX, eY, 5, 2), own0 = apart(T, eX, eY, 5, 0);
    CHECK(own1.why.empty() && own2.why.empty() && own0.why.empty()); CHECK(own1.n[0] == 1 && own1.n[1] == 0); CHECK(own2.n[0] == 1 && own2.n[1] == 0);  // (the first edge stays off the plane but for its end: the second is not asked)
    CHECK(own0.n[0] == 0 && own0.n[1] == 0);  // (mode 0: nothing is asked)
    // (2) the plane x = y through the corners (0, 0) and (4, 4): the ends are vertices of OTHER three surfaces, and the books do not say that they lie on the plane
    TbSolid D = T; const int Zd = through(D, q(0), q(0), q(4), q(4), v3(q(2), q(2), q(1, 2)));
    const Told d1 = apart(D, eX, eY, Zd, 1), d2 = apart(D, eX, eY, Zd, 2);
    CHECK(d1.why.empty() && d1.n[0] == 0 && d1.n[1] == 1); CHECK(refused(d2.why) && d2.n[1] == 2);  // (not proved: taken for the end as before; refused where a proof is asked for)
    // ... and with the books saying it: a vertex of the top, the side and the plane, held as the same point as the end
    TbSolid B = D; const int uX = listVertex(B, 0, 2, Zd), uY = listVertex(B, 0, 4, Zd); CHECK(uX >= 0 && uY >= 0 && sameAsEnd(B, uX, eX, 0, 0) && sameAsEnd(B, uY, eY, 4, 4));
    const Told b1 = apart(B, eX, eY, Zd, 1), b2 = apart(B, eX, eY, Zd, 2);
    CHECK(b1.why.empty() && b1.n[0] == 1 && b1.n[1] == 0); CHECK(b2.why.empty() && b2.n[1] == 0);
    // ... and with the books saying it of the OTHER end of each edge (a vertex of the class of (4, 0), of (0, 4)): no proof for the end that is met
    TbSolid Wr = D; const int wX = listVertex(Wr, 0, 2, Zd), wY = listVertex(Wr, 0, 4, Zd); CHECK(wX >= 0 && wY >= 0 && sameAsEnd(Wr, wX, eX, 4, 0) && sameAsEnd(Wr, wY, eY, 0, 4));
    const Told w1 = apart(Wr, eX, eY, Zd, 1), w2 = apart(Wr, eX, eY, Zd, 2); CHECK(w1.why.empty() && w1.n[0] == 0 && w1.n[1] == 1); CHECK(refused(w2.why));
    std::printf("  the auxiliary plane through an end of both edges: the side's own plane: proved %lld of 1 asked; another plane: proved %lld, not proved %lld (where a proof is asked for: %s); with a vertex of the end's class on that plane: proved %lld; with one of the other end's class: proved %lld\n",
      own1.n[0], d1.n[0], d1.n[1], refused(d2.why) ? "refused" : "PASSES", b1.n[0], w1.n[0]); }
  // (3) a vertex that is no end: the trapezium (0, 0) (4, 0) (3, 2) (1, 2), the lines of its slanted sides 3 and 5 meet in (2, 4); the plane y = 4, its point with the top and the side 3 listed and on the curve - beyond the edge
  { const std::vector<std::array<Q, 2>> tz{{q(0), q(0)}, {q(4), q(0)}, {q(3), q(2)}, {q(1), q(2)}}; TbSolid L = prism(tz, q(1)); const int eX = edgeOn(L, 0, 3), eY = edgeOn(L, 0, 5); CHECK(eX >= 0 && eY >= 0);
    const int Z = addPlane(L, v3(q(0), q(1), q(0)), q(4), v3(q(2), q(2), q(1, 2)), 9); const int w0 = listVertex(L, 0, 3, Z); CHECK(w0 >= 0 && putOnCurve(L, w0, 0, 3) == 0);
    const Told a1 = apart(L, eX, eY, Z, 1), a0 = apart(L, eX, eY, Z, 0); CHECK(a1.why.empty() && a1.n[2] == 1 && a1.n[3] == 0); CHECK(a0.why.empty() && a0.n[2] == 0);
    std::printf("  a vertex of the list on the curve beyond the edge, met by the point: proved off the edge by tracing again %lld time(s)\n", a1.n[2]); }
  // ---- degenerate: the plane 2^-k from an end of both edges - a point INSIDE each edge, however near the end. Where a proof is asked for (2): refused, every one.
  // As it is used (1): refused while the boxes of the point and of the end are apart; nearer (2^-40, measured), the point is taken for the end - WRONGLY
  { const std::vector<std::array<Q, 2>> sq{{q(0), q(0)}, {q(4), q(0)}, {q(4), q(4)}, {q(0), q(4)}}; const TbSolid T = prism(sq, q(1)); const int eX = edgeOn(T, 0, 2), eY = edgeOn(T, 0, 4); int n = 0, refusedN = 0, taken = 0;
    for (int k : {4, 10, 20, 30, 40, 50}) { TbSolid D = T; const Q x = Q(BigInt(1), BigInt(1LL << k)); int Z = -1; try { Z = addPlane(D, v3(q(1), q(0), q(0)), x, v3(q(2), q(2), q(1, 2)), 9); } catch (const BoolError&) { continue; }
      const Told r1 = apart(D, eX, eY, Z, 1), r2 = apart(D, eX, eY, Z, 2); ++n; CHECK(r1.why.find("INTERNAL") == std::string::npos); CHECK(!r2.why.empty());
      if (!r1.why.empty()) ++refusedN; else { ++taken; std::printf("    the plane x = 2^-%d: PASSES (the point is taken for the end: met %lld, not proved %lld)\n", k, r1.n[0] + r1.n[1], r1.n[1]); } }
    CHECK(n > 0 && refusedN + taken == n && refusedN >= 3);  // (as it is used the nearest are TAKEN FOR THE END - the hole that is left, recorded: docs/DESIGN.md; with a proof asked for (2) all are refused, above)
    std::printf("  the auxiliary plane 2^-4 ... 2^-50 from an end of both edges: %d of %d refused (%d taken for the end)\n", refusedN, n, taken); }
  // ---- at random: trapezia (0, 0) (w, 0) (w - 1, m) (1, m); the edges of the top on y = 0 (2) and y = m (4); the plane through a point of each
  { std::mt19937 rng(20261219); auto u = [&](int lo, int hi) { return q((long long)(lo * 16 + (int)(rng() % (unsigned)((hi - lo) * 16 + 1))), 16); };
    int n = 0, right = 0, skipped = 0; long long proved = 0, notProved = 0;
    for (int it = 0; it < 3 * RANDOM_N; ++it) { const Q w = u(3, 6), m = u(1, 3), h = u(1, 2); const std::vector<std::array<Q, 2>> tz{{q(0), q(0)}, {w, q(0)}, {w - q(1), m}, {q(1), m}};
      TbSolid T; try { T = prism(tz, h); } catch (const BoolError&) { ++skipped; continue; } const int eX = edgeOn(T, 0, 2), eY = edgeOn(T, 0, 4); if (eX < 0 || eY < 0) { ++skipped; continue; }
      // where the plane meets the two edges: an end (0: the first corner, 2: the last) or inside (1), at random; not the two ends of one slanted side (that plane is the side's own)
      const int kx = (int)(rng() % 3), ky = (int)(rng() % 3); if ((kx == 0 && ky == 0) || (kx == 2 && ky == 2)) { ++skipped; continue; }
      const Q ax = kx == 0 ? q(0) : kx == 2 ? w : w * u(1, 3) / q(4), bx = ky == 0 ? q(1) : ky == 2 ? w - q(1) : q(1) + (w - q(2)) * u(1, 3) / q(4);
      TbSolid D = T; int Z = -1; try { Z = through(D, ax, q(0), bx, m, v3(w / q(2), m / q(2), h / q(2))); } catch (const BoolError&) { ++skipped; continue; }
      const bool link = rng() % 2 == 0; TbSolid B = D;
      if (link) { bool ok = true; if (kx != 1) { const int v = listVertex(B, 0, 2, Z); ok = ok && v >= 0 && sameAsEnd(B, v, eX, ax.toDouble(), 0); } if (ky != 1) { const int v = listVertex(B, 0, 4, Z); ok = ok && v >= 0 && sameAsEnd(B, v, eY, bx.toDouble(), m.toDouble()); } if (!ok) { ++skipped; continue; } }
      const Told r1 = apart(B, eX, eY, Z, 1), r2 = apart(B, eX, eY, Z, 2); ++n; proved += r1.n[0]; notProved += r1.n[1];
      // the referee. Both inside: refused. An end of one at least: passes as it is used; where a proof is asked for, passes only if every end met is proved (the books say it) - an end not proved counts as a point of the edge, and with the other edge's point inside or not proved either, both pass through
      // (the second edge is asked only when the first has a point of the plane that is not its end)
      const int ends = (kx != 1) + (ky != 1), asked = ends ? 1 : 0; const bool want1 = ends == 0, want2 = ends == 0 || !link;
      const bool ok = refused(r1.why) == want1 && r1.why.empty() != want1 && refused(r2.why) == want2 && r2.why.empty() != want2 && r1.n[0] == (link ? asked : 0) && r1.n[1] == (link ? 0 : asked);
      if (ok) ++right; else std::printf("    w %.4f m %.4f, the plane through %d and %d, books %d: as used: %.60s (proved %lld, not %lld); proof asked: %.60s\n", w.toDouble(), m.toDouble(), kx, ky, (int)link, r1.why.empty() ? "passes" : r1.why.c_str(), r1.n[0], r1.n[1], r2.why.empty() ? "passes" : r2.why.c_str()); }
    CHECK(n > 0 && right == n); CHECK(proved > 0 && notProved > 0);
    std::printf("  at random: %d trapezia (%d skipped), the plane through an end or the inside of each of two edges: %d as the referee says; ends met: proved %lld, not proved %lld\n", n, skipped, right, proved, notProved); }
  std::printf("  (%.1f s)\n", now() - t0);
}
// ---- every face by itself: one outer ring and its holes (tbCheck, tb_detail::faceRings, 2026-12-18) ----
// Blocks between z = 0 and z = h with upright holes, and pillars in the holes: rectangles, each a ring of the top
// and of the bottom. The books are made with ALL rings of the top in one face (tbBuildParts: no check), and the rings
// are then given to faces - rightly (every outer ring with the holes that lie in it and in no smaller one: decided
// here from the rectangles) or wrongly. The edges, their sides and the volume are the same either way.
struct RectRing { Q x0, y0, x1, y1; bool hole; };
static Solid ringBlocks(const Q& h, const std::vector<RectRing>& rs) {
  Solid S; Face top, bot; top.pl = Plane{EZ, h}; bot.pl = Plane{EZ * q(-1), q(0)}; std::vector<Face> sides;
  for (size_t r = 0; r < rs.size(); ++r) { const RectRing& R = rs[r]; const int base = (int)S.verts.size();
    std::array<std::array<Q, 2>, 4> c = {{{{R.x0, R.y0}}, {{R.x1, R.y0}}, {{R.x1, R.y1}}, {{R.x0, R.y1}}}}; if (R.hole) std::swap(c[1], c[3]);  // (an outer ring counterclockwise seen from above, a hole clockwise)
    for (int z = 0; z < 2; ++z) for (const auto& pq : c) S.verts.push_back(v3(pq[0], pq[1], z ? h : q(0)));
    Loop lt, lb; for (int i = 0; i < 4; ++i) { lt.v.push_back(base + 4 + i); lb.v.push_back(base + 3 - i); } top.loops.push_back(lt); bot.loops.push_back(lb);
    for (int i = 0; i < 4; ++i) { const int j = (i + 1) % 4; const V3 nn = v3(c[(size_t)j][1] - c[(size_t)i][1], c[(size_t)i][0] - c[(size_t)j][0], q(0));
      Face f; f.pl = Plane{nn, dot(nn, S.verts[(size_t)(base + i)])}; f.loops.push_back(Loop()); f.loops[0].v = {base + i, base + j, base + 4 + j, base + 4 + i}; sides.push_back(f); } }
  S.faces.push_back(top); S.faces.push_back(bot); for (const Face& f : sides) S.faces.push_back(f);  // (the side i of the ring r: the face 2 + 4 r + i)
  return S;
}
static std::vector<int> rightGroups(const std::vector<RectRing>& rs) {  // for every ring the outer ring of its face: itself, or for a hole the smallest outer ring it lies in
  std::vector<int> g(rs.size(), -1);
  for (size_t r = 0; r < rs.size(); ++r) { if (!rs[r].hole) { g[r] = (int)r; continue; }
    for (size_t o = 0; o < rs.size(); ++o) if (!rs[o].hole && rs[o].x0 < rs[r].x0 && rs[r].x1 < rs[o].x1 && rs[o].y0 < rs[r].y0 && rs[r].y1 < rs[o].y1 && (g[r] < 0 || rs[(size_t)g[r]].x0 < rs[o].x0)) g[r] = (int)o; }
  return g;
}
static TbSolid regroup(const TbSolid& T0, const std::vector<int>& g) {  // the rings of the faces 0 and 1 (top and bottom) given to faces: one for every number in g
  TbSolid T = T0;
  for (int f = 0; f < 2; ++f) { const TbFace all = T0.faces[(size_t)f]; std::map<int, TbFace> by;
    for (const TbUse& u : all.uses) { const TbEdge& e = T0.edges[(size_t)u.edge]; const int so = e.si == all.surf ? e.sj : e.si; TbFace& G = by[g[(size_t)((so - 2) / 4)]]; G.surf = all.surf; G.sign = all.sign; G.uses.push_back(u); }
    bool first = true; for (auto& kv : by) { if (first) T.faces[(size_t)f] = kv.second; else T.faces.push_back(kv.second); first = false; } }
  return T;
}
static std::string ringWhy(const TbSolid& T, bool proof, bool one = false) { const bool was = tbRingProof(), was1 = tbRingOne(); tbRingProof() = proof; tbRingOne() = one; const std::string w = checkWhy(T); tbRingProof() = was; tbRingOne() = was1; return w; }
// the referee for a way to give the rings to faces: in every face, an outer ring lies inside an even number of the face's other rings and a hole inside an odd number (from the rectangles)
static bool ringsSayTheirSides(const std::vector<RectRing>& rs, const std::vector<int>& g) {
  for (size_t r = 0; r < rs.size(); ++r) { int depth = 0; for (size_t o = 0; o < rs.size(); ++o) if (o != r && g[o] == g[r] && rs[o].x0 < rs[r].x0 && rs[r].x1 < rs[o].x1 && rs[o].y0 < rs[r].y0 && rs[r].y1 < rs[o].y1) ++depth;
    if ((depth % 2 == 1) != rs[r].hole) return false; }
  return true;
}
static double ringVolume(const Q& h, const std::vector<RectRing>& rs) { Q a = q(0); for (const RectRing& R : rs) a = a + (R.x1 - R.x0) * (R.y1 - R.y0) * (R.hole ? q(-1) : q(1)); return (a * h).toDouble(); }
static void testFaceRings() {
  std::printf("[every face by itself: every ring has the face on the side it says (blocks with holes and pillars; the rings given to faces rightly and wrongly)]\n"); const double t0 = now();
  auto booksOf = [](const Q& h, const std::vector<RectRing>& rs) { const TbSpec sp = specOfSolid(ringBlocks(h, rs)); tb_detail::TbTriples triples; return tb_detail::tbBuildParts(sp, SsiOptions(), nullptr, triples); };
  auto R = [](long long x0, long long y0, long long x1, long long y1, bool hole, long long den = 1) { return RectRing{q(x0, den), q(y0, den), q(x1, den), q(y1, den), hole}; };
  // ---- known ----
  { // (1) a block with two holes: one face of three rings
    const std::vector<RectRing> rs = {R(0, 0, 8, 8, false), R(1, 1, 3, 3, true), R(5, 4, 7, 7, true)}; const TbSolid T0 = booksOf(q(1), rs);
    CHECK(T0.faces[0].surf == 0 && T0.faces[1].surf == 1 && tb_detail::ringsOfFace(T0, T0.faces[0]).size() == 3);
    const long long a0 = tbRingAsked()[0], l0 = tbRingAsked()[1]; const TbSolid T = regroup(T0, rightGroups(rs)); const std::string why = ringWhy(T, true);
    CHECK(why.empty()); CHECK(T.faces.size() == T0.faces.size()); CHECK(tbRingAsked()[0] == a0 + 4); CHECK(near(vol(T), ringVolume(q(1), rs)));  // (top and bottom, with and without the shortcuts)
    std::printf("  a block with two holes: %s; faces of two or more rings asked %lld, lines drawn %lld\n", why.empty() ? "passes" : why.substr(0, 120).c_str(), tbRingAsked()[0] - a0, tbRingAsked()[1] - l0);
    // a hole a face of its own: refused before too (a face alone that is the rest of its plane)
    const TbSolid W = regroup(T0, {0, 0, 2}); const std::string o = ringWhy(W, false), n = ringWhy(W, true); CHECK(!o.empty() && !n.empty() && n.find("INTERNAL") == std::string::npos); }
  { // (2) two blocks side by side, one with a hole: their tops one face (two outer rings); the hole given to the other block
    const std::vector<RectRing> rs = {R(0, 0, 3, 3, false), R(5, 0, 8, 3, false), R(1, 1, 2, 2, true)}; const TbSolid T0 = booksOf(q(1), rs);
    const TbSolid T = regroup(T0, rightGroups(rs)); const std::string why = ringWhy(T, true); CHECK(why.empty()); CHECK(T.faces.size() == T0.faces.size() + 2); CHECK(near(vol(T), ringVolume(q(1), rs)));
    // (the tops of the two blocks one face: right as the kernel held faces until 2026-12-19 - the cap of a cut was one face of all its parts -
    //  and it passes the question about the rings by itself. Refused where one region is asked for, tbRingOne: since that day the default,
    //  so the check as it is called refuses it.)
    const TbSolid two = regroup(T0, {0, 0, 0}); const std::string o2 = ringWhy(two, false), n2 = ringWhy(two, true), s2 = ringWhy(two, true, true);
    CHECK(o2.empty()); CHECK(n2.empty()); CHECK(s2.find("2 outer rings") != std::string::npos); CHECK(near(vol(two), ringVolume(q(1), rs)));
    CHECK(tbRingOne() && checkWhy(two).find("2 outer rings") != std::string::npos);  // (the default)
    std::printf("  the tops of two blocks held as one face: %s; where one region is asked for (tbRingOne): %.110s\n", n2.empty() ? "passes" : n2.substr(0, 80).c_str(), s2.empty() ? "PASSES" : s2.c_str());
    const TbSolid away = regroup(T0, {0, 1, 1}); const std::string o3 = ringWhy(away, false), n3 = ringWhy(away, true);
    CHECK(!n3.empty() && n3.find("INTERNAL") == std::string::npos); CHECK(near(vol(away), ringVolume(q(1), rs)));
    std::printf("  the hole of a block given to the top of the other block: without the check %s; with it: %.110s\n", o3.empty() ? "passes" : o3.substr(0, 80).c_str(), n3.empty() ? "PASSES" : n3.c_str()); }
  { // (3) a pillar in a hole: its top given to the face around the hole (two outer rings, one inside the hole)
    const std::vector<RectRing> rs = {R(0, 0, 8, 8, false), R(2, 2, 6, 6, true), R(3, 3, 5, 5, false)}; const TbSolid T0 = booksOf(q(1), rs);
    const TbSolid T = regroup(T0, rightGroups(rs)); const std::string why = ringWhy(T, true); CHECK(why.empty()); CHECK(near(vol(T), ringVolume(q(1), rs)));
    const TbSolid in = regroup(T0, {0, 0, 0}); const std::string o = ringWhy(in, false), n = ringWhy(in, true), s1 = ringWhy(in, true, true); CHECK(o.empty()); CHECK(n.empty()); CHECK(s1.find("2 outer rings") != std::string::npos);
    std::printf("  the top of a pillar in a hole given to the face around the hole (two parts in one face): %s; where one region is asked for: %.110s\n", n.empty() ? "passes" : n.substr(0, 80).c_str(), s1.empty() ? "PASSES" : s1.c_str());
    const TbSolid sw = regroup(T0, {0, 2, 2}); const std::string ns = ringWhy(sw, true); CHECK(!ns.empty() && ns.find("INTERNAL") == std::string::npos);  // (the hole given to the pillar's top: a hole in no outer ring of its face)
    std::printf("  the hole given to the top of the pillar inside it: %.110s\n", ns.empty() ? "PASSES" : ns.c_str()); }
  // ---- degenerate: where the lines are hard to draw ----
  { // a hole smaller than the grid of lines; holes in rows and columns (a line meets several); a hole next to the outer ring and to another hole
    struct Case { const char* name; std::vector<RectRing> rs; };
    std::vector<Case> cases = {
      {"a hole of 1/1024", {R(0, 0, 8, 8, false), R(4096, 4096, 4097, 4097, true, 1024)}},
      {"two holes of 1/1024, 1/1024 apart", {R(0, 0, 8, 8, false), R(4096, 4096, 4097, 4097, true, 1024), R(4098, 4096, 4099, 4097, true, 1024)}},
      {"nine holes in rows and columns", {R(0, 0, 8, 8, false), R(1, 1, 2, 2, true), R(3, 1, 4, 2, true), R(5, 1, 6, 2, true), R(1, 3, 2, 4, true), R(3, 3, 4, 4, true), R(5, 3, 6, 4, true), R(1, 5, 2, 6, true), R(3, 5, 4, 6, true), R(5, 5, 6, 6, true)}},
      {"a hole 1/1024 from the outer ring and from another hole", {R(0, 0, 8, 8, false), R(1, 1024, 2048, 2048, true, 1024), R(2049, 1024, 4096, 2048, true, 1024)}},
      {"a pillar 1/1024 inside its hole", {R(0, 0, 8, 8, false), R(2048, 2048, 4096, 4096, true, 1024), R(2049, 2049, 4095, 4095, false, 1024)}},
    };
    for (const Case& cs : cases) { const TbSolid T0 = booksOf(q(1), cs.rs); const std::vector<int> g = rightGroups(cs.rs); const long long l0 = tbRingAsked()[1];
      const TbSolid T = regroup(T0, g); const std::string why = ringWhy(T, true); CHECK(why.empty()); CHECK(near(vol(T), ringVolume(q(1), cs.rs)));
      std::vector<int> w = g; const size_t nr = cs.rs.size(); if (cs.rs.back().hole) w.back() = (int)nr - 1; else w[nr - 2] = (int)nr - 1;  // (the last hole a face of its own; before a pillar, the hole given to the pillar's top)
      CHECK(!ringsSayTheirSides(cs.rs, w)); const std::string n = ringWhy(regroup(T0, w), true); CHECK(!n.empty() && n.find("INTERNAL") == std::string::npos);
      std::printf("  %s: %s (lines drawn %lld); its last hole given wrongly: %.90s\n", cs.name, why.empty() ? "passes" : why.substr(0, 120).c_str(), tbRingAsked()[1] - l0, n.empty() ? "PASSES" : n.c_str()); } }
  // ---- random: blocks in a row with holes and pillars at random; every other way to give the rings to faces is wrong ----
  { std::mt19937 rng(20261218); int made = 0, right = 0, wrong = 0, refusedNow = 0, passedBefore = 0, unproved = 0, sides = 0, sidesRight = 0, parts = 0; double worst = 0;
    auto rnd = [&](int lo, int hi) { return lo + (int)(rng() % (unsigned)(hi - lo + 1)); };
    for (int it = 0; it < std::max(24, 2 * RANDOM_N); ++it) { std::vector<RectRing> rs; const int blocks = rnd(1, 3);  // (24 at least: both kinds of another way must come up)
      for (int b = 0; b < blocks; ++b) { const int X = 40 * b, w = rnd(16, 32), d = rnd(16, 32); rs.push_back(R(X, 0, X + w, d, false, 4));
        const int holes = rnd(0, 2); int x = X + 1;
        for (int k = 0; k < holes && x + 5 < X + w; ++k) { const int hw = rnd(4, std::min(10, X + w - 1 - x)), y0 = rnd(1, d - 6), hd = rnd(4, d - 1 - y0); rs.push_back(R(x, y0, x + hw, y0 + hd, true, 4));
          if (hw >= 4 && hd >= 4 && rnd(0, 2) == 0) rs.push_back(R(x + 1, y0 + 1, x + hw - 1, y0 + hd - 1, false, 4));  // (a pillar in the hole)
          x += hw + rnd(1, 3); } }
      if (rs.size() < 2) continue;
      TbSolid T0; try { T0 = booksOf(q(1), rs); } catch (const BoolError&) { continue; } ++made;
      const std::vector<int> g = rightGroups(rs); const TbSolid T = regroup(T0, g); const std::string why = ringWhy(T, true); const double v = ringVolume(q(1), rs);
      if (why.empty()) { ++right; worst = std::max(worst, std::fabs(vol(T) - v) / v); } else { ++unproved; std::printf("    a right one refused: %.150s\n", why.c_str()); }
      for (int k = 0; k < 2; ++k) { std::vector<int> w = g; const size_t r = (size_t)rnd(0, (int)rs.size() - 1); const int to = rnd(0, (int)rs.size()) ; w[r] = to == (int)rs.size() ? 1000 : g[(size_t)to];  // (a ring given to the face of another ring, or made a face of its own)
        if (w[r] == g[r] || (w[r] == 1000 && !rs[r].hole && std::count(g.begin(), g.end(), g[r]) == 1)) continue;
        if (!rs[r].hole) { bool alone = true; for (size_t o = 0; o < rs.size(); ++o) if (o != r && g[o] == g[r]) alone = false; if (!alone) { for (size_t o = 0; o < rs.size(); ++o) if (o != r && g[o] == (int)r) w[o] = 2000; } }  // (an outer ring taken from its holes: the holes stay one face, wrong too)
        ++wrong; const TbSolid W = regroup(T0, w); const std::string o = ringWhy(W, false), n = ringWhy(W, true), one = ringWhy(W, true, true); const bool says = ringsSayTheirSides(rs, w);
        auto refusedBy = [](const std::string& x) { return !x.empty() && x.find("INTERNAL") == std::string::npos && x.find("DIFFERENT") == std::string::npos; };
        if (refusedBy(one)) ++refusedNow; else std::printf("    another way to give the rings, one region asked for: %.150s\n", one.empty() ? "PASSES" : one.c_str());
        if (says) { ++parts; if (n.empty()) ++sidesRight; else std::printf("    several parts in one face, every ring on its side: %.150s\n", n.c_str()); }
        else { ++sides; if (refusedBy(n)) ++sidesRight; else std::printf("    a ring that says the wrong side: %.150s\n", n.empty() ? "PASSES" : n.c_str()); if (o.empty()) ++passedBefore; } } }
    CHECK(made > 0 && right == made && unproved == 0); CHECK(wrong > 0 && refusedNow == wrong); CHECK(sides > 0 && parts > 0 && sidesRight == wrong); CHECK(worst < 1e-9);
    std::printf("  random blocks with holes and pillars: %d made, %d pass with their rings given rightly (volume off the formula by at most %.1e); %d given in another way: %d with a ring on the wrong side of its face (all refused; %d of them passed without the check), %d of several parts in one face (all pass; all %d refused where one region is asked for)\n", made, right, worst, wrong, sides, passedBefore, parts, refusedNow); }
  std::printf("  faces of two or more rings asked %lld, lines drawn %lld, faces of a group asked by themselves %lld, refused %lld  (%.1f s)\n", tbRingAsked()[0], tbRingAsked()[1], tbRingAsked()[2], tbRingAsked()[3], now() - t0);
}
int main(int argc, char** argv) {
  if (argc > 1 && std::string(argv[1]) == "rings") { try { testFaceRings(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); } std::printf("\n%d checks, %d failed\n", g_checks, g_fail); return g_fail ? 1 : 0; }
  if (argc > 1 && std::string(argv[1]) == "listed") { try { testListedCrossing(); testListedProofs(); testTouchProofs(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); } std::printf("\n%d checks, %d failed\n", g_checks, g_fail); return g_fail ? 1 : 0; }
  try { testListedCrossing(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testListedProofs(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testTouchProofs(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testFaceRings(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testKnown(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testRefused(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testReferees(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testCorners(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testKiss(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testTwinBooks(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testShortcuts(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  g_pts.end(); std::printf("\n%d checks, %d failed\n", g_checks, g_fail);
  return g_fail ? 1 : 0;
}
