// tb_ref36_repro — small arrangements of boxes, cylinders, balls and tori that give the refusals met most often in the
// pairs of solids of real parts (the survey of 2026-12-19, docs/DECISIONS.md "作り直した一覧の断り 147・時間切れ 23 の分類").
// An experiment, not a test: it prints what tbBoolean answers (the volume, or the reason of the refusal) and what the
// answer should be by a closed formula. Nothing is judged.
//   pin-through, pin-flush, pin-inside, pin-half   a pin in a hole of its own radius: solved (the same cylinder alone is not the reason)
//   plug-in, plug-out      three surfaces through one circle (cylinder of both, a sphere, a plane): refused as 00000490 1-2
//   ring-groove            the same torus in both solids, an edge of one on it: refused as 00000108 7-9
//   inscribed              a cylinder that touches four faces of a cube from inside: refused as 00000195 1-2 (the same words)
//   inscribed-wide, lying  a plane that touches a cylinder along a line (the refusal of the 27th measurement)
//   cylinder-seam          a plane of the box along two sides of the patches of a cylinder: refused ("one lies on an edge of a patch")
//   torus-equator, ball-equator   A WRONG ANSWER (found here, 2026-12-19): a plane of the box in the plane of the circle(s)
//                          in which the patches of a WHOLE torus or ball meet. tbBoolean returns the union as both solids
//                          side by side (torus) or the ball as wholly inside the box; the formulas and tbPointInSolid of
//                          the operands say otherwise. With the plane 1/100 higher or lower the answers are right.
//
//   tb_ref36_repro [name ...]      without names: every arrangement
//   TB_REPRO_STEP=<dir>: the two solids of every arrangement are also written as <dir>/<name>_a.step and _b.step
//
// build (Windows, llvm-mingw):
//   clang++ -std=c++17 -O2 -Iinclude tools/tb/tb_ref36_repro.cpp -o build/tb_ref36_repro.exe -Wl,--stack,8388608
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

static bool want(int argc, char** argv, const char* name) { if (argc < 2) return true; for (int i = 1; i < argc; ++i) if (!std::strcmp(argv[i], name)) return true; return false; }
// the three Booleans of A and B; `should`: the volumes by a formula (union, intersection, difference), < 0: not a solid / not told
static void three(const char* name, const char* what, const TbSolid& A, const TbSolid& B, const double should[3]) {
  std::printf("== %s: %s%c   |A| = %.12g, |B| = %.12g%c", name, what, 10, tbVolume(A).mean(), tbVolume(B).mean(), 10);
  if (const char* dir = std::getenv("TB_REPRO_STEP")) {  // (the two solids as STEP files, for another system to judge: <dir>/<name>_a.step, _b.step)
    for (int i = 0; i < 2; ++i) { const std::string path = std::string(dir) + "/" + name + (i ? "_b.step" : "_a.step");
      try { std::ofstream(path, std::ios::binary) << tbWriteStep(i ? B : A, i ? "b" : "a"); std::printf("   written %s%c", path.c_str(), 10); } catch (const std::exception& e) { std::printf("   NOT written %s: %s%c", path.c_str(), e.what(), 10); } } }
  static const char* ops[3] = {"union       ", "intersection", "difference  "};
  for (int o = 0; o < 3; ++o) { const double t0 = now();
    try { const TbSolid R = tbBoolean(A, B, o == 0 ? Op::Union : o == 1 ? Op::Intersection : Op::Difference);
      std::printf("   %s solved: volume %.12g, faces %zu (formula %.12g) %.1f s%c", ops[o], R.faces.empty() ? 0.0 : tbVolume(R).mean(), R.faces.size(), should[o], now() - t0, 10); }
    catch (const BoolError& e) { std::printf("   %s %s [%s] (formula %.12g) %.1f s: %s%c", ops[o], e.stage == "internal" ? "ERROR" : "refused", e.stage.c_str(), should[o], now() - t0, e.what(), 10); }
    catch (const std::exception& e) { std::printf("   %s EXCEPTION: %s%c", ops[o], e.what(), 10); }
    std::fflush(stdout); }
}
int main(int argc, char** argv) {
  geonel::exact::tbProfFromEnv();  // (GEONEL_TBPROF=1 GEONEL_TBPROF_TREE=1: where the time goes, on stderr)
  const Q h = q(1, 2); const double disc = PI / 4;  // (a cylinder of radius 1/2: the area of its section)
  try {
    // ---- a pin in a hole of its own radius: the cylinder is a surface of both solids (00000253: 1-3, 2-3, 2-5, 2-10; 00000056 0-2)
    const TbSolid plate = tbBoolean(box(q(-2), q(-2), q(0), q(2), q(2), q(1)), tbCylinder(v3(q(0), q(0), q(0)), 2, h, q(-1), q(2)), Op::Difference);
    const double vp = 16 - disc;
    if (want(argc, argv, "pin-through")) { const double s[3] = {16 + 2 * disc, 0, vp}; three("pin-through", "a plate with a hole of radius 1/2 and a pin of radius 1/2 through it, longer on both sides", plate, tbCylinder(v3(q(0), q(0), q(0)), 2, h, q(-1), q(2), 10), s); }
    if (want(argc, argv, "pin-flush")) { const double s[3] = {16, 0, vp}; three("pin-flush", "the same, the pin as long as the plate is thick (its two caps in the planes of the plate)", plate, tbCylinder(v3(q(0), q(0), q(0)), 2, h, q(0), q(1), 10), s); }
    if (want(argc, argv, "pin-inside")) { const double s[3] = {vp + disc / 2, 0, vp}; three("pin-inside", "the same, the pin from 1/4 to 3/4 (its two circles inside the wall of the hole)", plate, tbCylinder(v3(q(0), q(0), q(0)), 2, h, q(1, 4), q(3, 4), 10), s); }
    if (want(argc, argv, "pin-half")) { const double s[3] = {vp + 1.5 * disc, 0, vp}; three("pin-half", "the same, the pin from -1 to 1/2 (one circle inside the wall of the hole)", plate, tbCylinder(v3(q(0), q(0), q(0)), 2, h, q(-1), q(1, 2), 10), s); }
    // ---- a plug with round ends at the shoulder of a stepped hole: its circle (cylinder and sphere) IS the circle of the
    //      shoulder (the same cylinder and a plane) - three surfaces through one circle (00000490 1-2)
    if (want(argc, argv, "plug-in") || want(argc, argv, "plug-out")) {
      // (the ball of radius 5/8 round (0, 0, 7/8) meets the cylinder of radius 1/2 in the circles z = 1/2 and z = 5/4)
      const TbSolid plug = tbBoolean(tbCylinder(v3(q(0), q(0), q(0)), 2, h, q(-1), q(2), 10), tbBall(v3(q(0), q(0), q(7, 8)), q(5, 8)), Op::Intersection);
      const double vplug = tbVolume(plug).mean(), wide = PI * (1 - 0.25) / 2;  // (the ring between the radii 1/2 and 1, 1/2 high)
      if (want(argc, argv, "plug-in")) { const TbSolid stepped = tbBoolean(plate, tbCylinder(v3(q(0), q(0), q(0)), 2, q(1), q(-1), h, 20), Op::Difference);
        const double s[3] = {vp - wide + vplug, 0, vp - wide}; three("plug-in", "a plate with a stepped hole (radius 1 below z = 1/2, 1/2 above) and a plug of radius 1/2 with round ends, its lower circle at the shoulder: the wall of the plug lies against the wall of the narrow hole (the union is a solid)", stepped, plug, s); }
      if (want(argc, argv, "plug-out")) { const TbSolid stepped = tbBoolean(plate, tbCylinder(v3(q(0), q(0), q(0)), 2, q(1), h, q(2), 20), Op::Difference);
        const double s[3] = {-1, 0, vp - wide}; three("plug-out", "the same with the hole wide above z = 1/2: the plug stands on the rim of the narrow hole and touches the plate along that circle only (the union is not a solid)", stepped, plug, s); }
    }
    // ---- a ring in its own groove: the torus is a surface of both solids (00000108 / 00000571 / 00000594: 7-9, 8-9).
    //      (The plate reaches up to z = 1/100: with its top in the plane z = 0 the groove is not cut at all - see torus-equator.)
    if (want(argc, argv, "ring-groove")) { const TbSolid ring = tbTorus(q(1), q(1, 4)); const double vr = 2 * PI * PI * 1 * 0.0625;
      const double t = 0.01, below = 2 * PI * (0.0625 * std::acos(-t / 0.25) + t * std::sqrt(0.0625 - t * t));  // (the part of the torus below z = 1/100)
      const TbSolid grooved = tbBoolean(box(q(-2), q(-2), q(-1), q(2), q(2), q(1, 100)), ring, Op::Difference);
      const double s[3] = {16.16 + vr - below, 0, 16.16 - below}; three("ring-groove", "a plate with a groove (the part of a torus below z = 1/100 cut out of its top) and the whole torus lying in it", grooved, tbTorus(q(1), q(1, 4)), s); }
    // ---- a box whose top plane is the plane of the middle circle of a whole torus (it cuts the torus in the circles of
    //      radius R - r and R + r, which are edges of the patches of the torus as revolve() makes them), and the same
    //      with the torus lifted or the plane lowered a little. Points asked of the operands (tbPointInSolid) tell what
    //      the intersection must hold.
    if (want(argc, argv, "torus-equator")) {
      const TbSolid ring = tbTorus(q(1), q(1, 4)); const double vr = 2 * PI * PI * 1 * 0.0625;
      const V3 in = v3(q(1), q(0), q(-1, 8)), out = v3(q(1), q(0), q(1, 8));
      for (int k = 0; k < 3; ++k) { const Q top = k == 0 ? q(0) : k == 1 ? q(1, 100) : q(-1, 100); const TbSolid B = box(q(-2), q(-2), q(-1), q(2), q(2), top);
        std::printf("== torus-equator %d: a box up to z = %s and a whole torus (R 1, r 1/4) round the z axis in the plane z = 0%c", k, k == 0 ? "0" : k == 1 ? "1/100" : "-1/100", 10);
        std::printf("   the point (1, 0, -1/8): in the box %d, in the torus %d; the point (1, 0, 1/8): in the box %d, in the torus %d   (1 inside, 0 on, -1 outside)%c", tbPointInSolid(B, in), tbPointInSolid(ring, in), tbPointInSolid(B, out), tbPointInSolid(ring, out), 10);
        const double t = top.toDouble(), half = vr / 2;  // (the part of the torus below z = t: by the area of the segment of the circle of radius r, times 2 pi R)
        const double seg = 0.0625 * std::acos(-t / 0.25) + t * std::sqrt(0.0625 - t * t), below = 2 * PI * 1 * seg; (void)half;
        const double s[3] = {16 + 16 * t + vr - below, below, 16 + 16 * t - below}; three("torus-equator", "box, torus", B, ring, s); }
    }
    // ---- the same question for a cylinder and a ball: a plane of the box along sides of the patches of the curved surface
    if (want(argc, argv, "cylinder-seam")) {  // (the cylinder of tbCylinder round z: its patches meet in the lines through (+-1/2, 0) and (0, +-1/2))
      const TbSolid cyl = tbCylinder(v3(q(0), q(0), q(0)), 2, h, q(-1), q(2));
      { const double s[3] = {8 + 3 * disc - disc / 2, disc / 2, 8 - disc / 2}; three("cylinder-seam", "a box up to y = 0 (z from 0 to 1) and a cylinder of radius 1/2 round the z axis, longer on both sides: the plane y = 0 holds two sides of its patches", box(q(-2), q(-2), q(0), q(2), q(0), q(1)), cyl, s); }
      { const double s[3] = {-1, -1, -1}; three("cylinder-seam-off", "the same with the box up to y = 1/100 (no formula here: compare with the identities)", box(q(-2), q(-2), q(0), q(2), q(1, 100), q(1)), cyl, s); }
    }
    if (want(argc, argv, "ball-equator")) {  // (the ball of tbBall: its patches meet in the circle z = the height of its centre)
      const double vb = 4 * PI / 3 / 8; const double s[3] = {16 + vb / 2, vb / 2, 16 - vb / 2};
      three("ball-equator", "a box up to z = 0 and a ball of radius 1/2 round the origin: the plane z = 0 holds the circle in which its patches meet", box(q(-2), q(-2), q(-1), q(2), q(2), q(0)), tbBall(v3(q(0), q(0), q(0)), h), s); }
    // ---- a cylinder that touches the planes of a box from inside, and edges of the box through the lines of contact (00000232: 4-8, 4-10)
    if (want(argc, argv, "inscribed")) { const double s[3] = {1 + 2 * disc, disc, 1 - disc}; three("inscribed", "the unit cube and a cylinder of radius 1/2 round its middle line, longer on both sides (it touches four faces; four edges of the cube pass through the lines of contact; the difference is four separate corners)", box(q(0), q(0), q(0), q(1), q(1), q(1)), tbCylinder(v3(h, h, q(0)), 2, h, q(-1), q(2)), s); }
    if (want(argc, argv, "inscribed-wide")) { const double s[3] = {4 + 2 * disc, disc, 4 - disc}; three("inscribed-wide", "a box 1 x 4 x 1 and the same cylinder (it touches two faces from inside; the difference is two parts)", box(q(0), q(-3, 2), q(0), q(1), q(5, 2), q(1)), tbCylinder(v3(h, h, q(0)), 2, h, q(-1), q(2)), s); }
    // ---- a cylinder lying on a face of a box (it touches from outside): the union is not a solid along the line
    if (want(argc, argv, "lying")) { const double s[3] = {-1, 0, 1}; three("lying", "the unit cube and a cylinder of radius 1/2 lying on its top face, longer than the cube (touching from outside)", box(q(0), q(0), q(0), q(1), q(1), q(1)), tbCylinder(v3(h, q(0), q(3, 2)), 1, h, q(-1), q(2)), s); }
  } catch (const std::exception& e) { std::printf("EXCEPTION while making the solids: %s%c", e.what(), 10); return 1; }
  return 0;
}
