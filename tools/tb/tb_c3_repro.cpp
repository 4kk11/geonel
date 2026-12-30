// tb_c3_repro — the smallest arrangements for the refusal "two vertices on one edge cannot be told apart (four
// surfaces through one point: a plane through a vertex)" of the pairs of solids of real parts (C3 of the survey of
// 2026-12-19, docs/DECISIONS.md; abc 00000253 solids 1-3, 00000557 step_008 solids 4-11): ONE solid with a vertex of a
// cone or a sphere and three planes (five edges end there), and another solid with a face in a plane of the first, so
// that the operation goes the way of faces in one plane (tb_flush.hpp). Until 2026-12-20 the first solid, built again
// on the common planes, had two of the corner's vertices on one curve there and every operation was refused.
// An experiment, not a test (the tests: tests/exact/tests_tb_step.cpp, "testCornerBool"): it prints what tbBoolean answers
// and what a closed formula says. The solid is the plate with a countersunk (cone) or dimpled (sphere) hole of
// tests/exact/tests_tb_sink.inc and tests/exact/tests_tb_dimple.inc, read from the text of a STEP file.
//   side      a box against a side of the plate (one plane in common; nothing of it near the corners)
//   over      a box across the edge of the plate (top and bottom planes in common)
//   lid       a box on the top plane, over the hole (the corners lie in the plane of its bottom face)
//   plug      a box that fills the hole (its top corners ARE the corners: three planes of both solids there)
//   halfplug  the same, the upper half of the hole only;  tall: longer than the plate above
//   tilt      a block with a tilted side through one corner (a fifth surface through the corner); no formula
// each with the cone (sink-...) and the sphere (dimple-...).
//   tb_c3_repro [name ...]         without names: every arrangement
//   GEONEL_TB_NOCURVEDCORNER=1         the way before 2026-12-20 (refused)
// build (Windows, llvm-mingw):
//   clang++ -std=c++17 -O2 -Iinclude tools/tb/tb_c3_repro.cpp -o build/tb_c3_repro.exe -Wl,--stack,8388608
#include "geonel/exact/step_tb.hpp"
#include "geonel/exact/tb_boolean.hpp"
#include "../../tests/exact/tb_judge.hpp"
#include <chrono>
#include <cstdio>
#include <cstring>
using namespace geonel::exact;
static Q q(long long a, long long b = 1) { return Q(BigInt(a), BigInt(b)); }
static const double PI = std::acos(-1.0);
static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
typedef std::array<double, 3> P3;
static P3 sub3(const P3& a, const P3& b) { return P3{a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
static double dotP(const P3& a, const P3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
static P3 crossP(const P3& a, const P3& b) { return P3{a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]}; }
static double lenP(const P3& a) { return std::sqrt(dotP(a, a)); }
static std::string num(double v) { char buf[64]; std::snprintf(buf, sizeof buf, "%.17g", v); std::string s = buf; if (s.find_first_of(".eEn") == std::string::npos) s += "."; else if (s.find('.') == std::string::npos) { const size_t e = s.find_first_of("eE"); if (e != std::string::npos) s.insert(e, "."); } return s; }
struct Sf {
  std::string out = "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('hand.step','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));\nENDSEC;\nDATA;\n";
  int next = 1; bool flipAll = false;
  typedef std::vector<std::pair<int, bool>> Loop;
  int add(const std::string& s) { out += "#" + std::to_string(next) + "=" + s + ";\n"; return next++; }
  static std::string ref(int i) { return "#" + std::to_string(i); }
  int pt(const P3& x) { return add("CARTESIAN_POINT('',(" + num(x[0]) + "," + num(x[1]) + "," + num(x[2]) + "))"); }
  int dr(const P3& x) { const double l = lenP(x); return add("DIRECTION('',(" + num(x[0] / l) + "," + num(x[1] / l) + "," + num(x[2] / l) + "))"); }
  int axis(const P3& o, const P3& z, const P3& x) { const int a = pt(o), b = dr(z), c = dr(x); return add("AXIS2_PLACEMENT_3D(''," + ref(a) + "," + ref(b) + "," + ref(c) + ")"); }
  int axis(const P3& o, const P3& z) { P3 x = crossP(z, P3{0, 0, 1}); if (lenP(x) < 1e-6 * lenP(z)) x = P3{1, 0, 0}; return axis(o, z, x); }
  int vertex(const P3& p) { return add("VERTEX_POINT(''," + ref(pt(p)) + ")"); }
  int edge(int v0, int v1, int curve, bool same = true) { return add("EDGE_CURVE(''," + ref(v0) + "," + ref(v1) + "," + ref(curve) + (same ? ",.T.)" : ",.F.)")); }
  int line(const P3& a, const P3& b) { const int p = pt(a), d = dr(sub3(b, a)), v = add("VECTOR(''," + ref(d) + ",1.)"); return add("LINE(''," + ref(p) + "," + ref(v) + ")"); }
  int circle(const P3& o, const P3& z, const P3& x, double r) { return add("CIRCLE(''," + ref(axis(o, z, x)) + "," + num(r) + ")"); }
  int ellipse(const P3& o, const P3& z, const P3& x, double r1, double r2) { return add("ELLIPSE(''," + ref(axis(o, z, x)) + "," + num(r1) + "," + num(r2) + ")"); }
  int bezier(const std::vector<P3>& c) { std::string p; for (const P3& x : c) p += (p.empty() ? "" : ",") + ref(pt(x)); const std::string m = std::to_string(c.size());
    return add("B_SPLINE_CURVE_WITH_KNOTS(''," + std::to_string(c.size() - 1) + ",(" + p + "),.UNSPECIFIED.,.F.,.F.,(" + m + "," + m + "),(0.,1.),.UNSPECIFIED.)"); }
  int plane(const P3& o, const P3& n) { return add("PLANE(''," + ref(axis(o, n)) + ")"); }
  int cylinder(const P3& o, const P3& z, double r) { return add("CYLINDRICAL_SURFACE(''," + ref(axis(o, z)) + "," + num(r) + ")"); }
  int cone(const P3& o, const P3& z, double r, double angle) { return add("CONICAL_SURFACE(''," + ref(axis(o, z)) + "," + num(r) + "," + num(angle) + ")"); }
  int sphere(const P3& o, double r) { return add("SPHERICAL_SURFACE(''," + ref(axis(o, P3{0, 0, 1})) + "," + num(r) + ")"); }
  int torus(const P3& o, const P3& z, double R, double r) { return add("TOROIDAL_SURFACE(''," + ref(axis(o, z)) + "," + num(R) + "," + num(r) + ")"); }
  // z = c + sign (x^2 + y^2) / 2 over [-2, 2]^2, as one patch of degree 2 x 2 (its normal X_u x X_v looks to +z)
  int paraboloid(double c, double sign) { const double X[3] = {-2, 0, 2}, S[3] = {4, -4, 4}; std::string rows;
    for (int i = 0; i < 3; ++i) { std::string row; for (int j = 0; j < 3; ++j) row += (row.empty() ? "" : ",") + ref(pt(P3{X[i], X[j], c + sign * (S[i] + S[j]) / 2})); rows += (rows.empty() ? "(" : ",(") + row + ")"; }
    return add("B_SPLINE_SURFACE_WITH_KNOTS('',2,2,(" + rows + "),.UNSPECIFIED.,.F.,.F.,.F.,(3,3),(3,3),(0.,1.),(0.,1.),.UNSPECIFIED.)"); }
  int face(int surf, bool same, const std::vector<Loop>& loops) { std::string bounds;
    for (size_t l = 0; l < loops.size(); ++l) { std::string es; for (const auto& u : loops[l]) es += (es.empty() ? "" : ",") + ref(add("ORIENTED_EDGE('',*,*," + ref(u.first) + (u.second ? ",.T.)" : ",.F.)")));
      const int el = add("EDGE_LOOP('',(" + es + "))"); bounds += (bounds.empty() ? "" : ",") + ref(add(std::string(l == 0 ? "FACE_OUTER_BOUND" : "FACE_BOUND") + "(''," + ref(el) + ",.T.)")); }
    return add("ADVANCED_FACE('',(" + bounds + ")," + ref(surf) + ((same != flipAll) ? ",.T.)" : ",.F.)")); }
  int wholeFace(int surf, bool same, const P3& p) { const int vl = add("VERTEX_LOOP(''," + ref(vertex(p)) + ")"), fb = add("FACE_BOUND(''," + ref(vl) + ",.T.)"); return add("ADVANCED_FACE('',(" + ref(fb) + ")," + ref(surf) + ((same != flipAll) ? ",.T.)" : ",.F.)")); }
  int shell(const std::vector<int>& faces) { std::string fs; for (int f : faces) fs += (fs.empty() ? "" : ",") + ref(f); return add("CLOSED_SHELL('',(" + fs + "))"); }
  int degrees() { const int rad = add("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))"), m = add("PLANE_ANGLE_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(0.0174532925199433)," + ref(rad) + ")"), dim = add("DIMENSIONAL_EXPONENTS(0.,0.,0.,0.,0.,0.,0.)");
    return add("(CONVERSION_BASED_UNIT('DEGREE'," + ref(m) + ")NAMED_UNIT(" + ref(dim) + ")PLANE_ANGLE_UNIT())"); }
  std::string solid(const std::vector<int>& faces, const std::vector<std::vector<int>>& voids = {}, bool voidsTurned = true) {
    const int sh = shell(faces);
    if (voids.empty()) add("MANIFOLD_SOLID_BREP('hand'," + ref(sh) + ")");
    else { std::string vs; for (const auto& v : voids) vs += (vs.empty() ? "" : ",") + ref(add("ORIENTED_CLOSED_SHELL('',*," + ref(shell(v)) + (voidsTurned ? ",.F.)" : ",.T.)"))); add("BREP_WITH_VOIDS('hand'," + ref(sh) + ",(" + vs + "))"); }
    return out + "ENDSEC;\nEND-ISO-10303-21;\n";
  }
};

#include "../../tests/exact/tests_tb_dimple.inc"
#include "../../tests/exact/tests_tb_sink.inc"
static bool readOne(const std::string& text, TbSolid& T, std::string& why) {
  const std::vector<LooseBrep> bs = readStep(text); if (bs.empty()) { why = "no solid"; return false; }
  double lo[3], hi[3]; if (!tbBoxOfBrep(bs[0], lo, hi)) { why = "nothing to measure"; return false; }
  const double diag = std::sqrt((hi[0] - lo[0]) * (hi[0] - lo[0]) + (hi[1] - lo[1]) * (hi[1] - lo[1]) + (hi[2] - lo[2]) * (hi[2] - lo[2]));
  try { return tbSolidOfBrep(bs[0], 1e-5 * diag, T, why); } catch (const BoolError& e) { why = e.what(); return false; }
}
static int g_wrong = 0;
static void three(const std::string& name, const char* what, const TbSolid& A, const TbSolid& B, const double should[3]) {
  std::printf("== %s: %s%c   |A| = %.12g (%zu corners), |B| = %.12g%c", name.c_str(), what, 10, tbVolume(A).mean(), A.corners.size(), tbVolume(B).mean(), 10);
  static const char* ops[3] = {"union       ", "intersection", "difference  "}; TbSolid R[3]; bool have[3] = {false, false, false};
  for (int o = 0; o < 3; ++o) { const double t0 = now();
    try { R[o] = tbBoolean(A, B, o == 0 ? Op::Union : o == 1 ? Op::Intersection : Op::Difference); have[o] = true;
      const double v = R[o].faces.empty() ? 0.0 : tbVolume(R[o]).mean(); const bool ok = should[o] < 0 || std::fabs(v - should[o]) <= 1e-7 * (1 + std::fabs(should[o])); if (!ok) ++g_wrong;
      std::printf("   %s solved: volume %.12g, faces %zu, corners %zu (formula %.12g)%s %.1f s%c", ops[o], v, R[o].faces.size(), R[o].corners.size(), should[o], ok ? "" : "  *** NOT THE FORMULA ***", now() - t0, 10); }
    catch (const BoolError& e) { std::printf("   %s %s [%s] (formula %.12g) %.1f s: %s%c", ops[o], e.stage == "internal" ? "ERROR" : "refused", e.stage.c_str(), should[o], now() - t0, e.what(), 10); if (e.stage == "internal") ++g_wrong; }
    catch (const std::exception& e) { std::printf("   %s EXCEPTION: %s%c", ops[o], e.what(), 10); ++g_wrong; }
    std::fflush(stdout); }
  if (have[0] || have[1] || have[2]) { TbJudge j; tbJudgeOps(j, A, B, have[0] ? &R[0] : nullptr, have[1] ? &R[1] : nullptr, have[2] ? &R[2] : nullptr, 60, 120, 20261220u, name.c_str()); tbJudgeReport("   points", j); g_wrong += j.wrong; }
}
static bool want(int argc, char** argv, const std::string& name) { if (argc < 2) return true; for (int i = 1; i < argc; ++i) if (name == argv[i]) return true; return false; }
static TbSolid boxQ(const Q& x0, const Q& y0, const Q& z0, const Q& x1, const Q& y1, const Q& z1) { return tbBox(V3(x0, y0, z0), V3(x1, y1, z1)); }
int main(int argc, char** argv) {
  // the hole: a rectangle with its corners at (+-3/4, +-1) - on the circle of radius 5/4 -, the plate [-3, 3]^2 x [0, 2]
  for (int kind = 0; kind < 2; ++kind) {
    const std::string pre = kind ? "dimple-" : "sink-"; TbSolid A; std::string why; double VA = 0, lunes = 0;
    const double phi = std::atan2(1.0, 0.75), R = 1.25, L = 3, H = 2, hole = 1.5 * 2 * H;
    if (kind == 0) { Sink d = sinkRectangle(phi); d.R = R; d.t = 0.75; VA = sinkVolume(d); if (!readOne(sinkFile(d), A, why)) { std::printf("the plate with a countersink is not read: %s%c", why.c_str(), 10); return 1; } }
    else { Dimple d; d.n = 4; d.rho = R; d.phi0 = PI / 4; d.zc = 2.5; VA = dimpleVolume(d); if (!readOne(dimpleFile(d), A, why)) { std::printf("the plate with a dimple is not read: %s%c", why.c_str(), 10); return 1; } }
    lunes = 4 * L * L * H - (kind ? 2 * R * R * H : hole) - VA;
    // (the exact corners, as the solid holds them: the box of the hole)
    Q lo[3], hi[3]; bool first = true; for (const TbCorner& K : A.corners) for (int k = 0; k < 3; ++k) { if (first || K.X[k] < lo[k]) lo[k] = K.X[k]; if (first || hi[k] < K.X[k]) hi[k] = K.X[k]; if (k == 2) first = false; }
    if (A.corners.size() != 4) { std::printf("%s: %zu corners (4 expected)%c", pre.c_str(), A.corners.size(), 10); return 1; }
    const Q top = hi[2];
    if (want(argc, argv, pre + "side")) { const double s[3] = {VA + 4, 0, VA}; three(pre + "side", "a box against the side x = 3 of the plate", A, boxQ(q(3), q(-1, 2), q(0), q(5), q(1, 2), q(2)), s); }
    if (want(argc, argv, pre + "over")) { const double s[3] = {VA + 4, 2, VA - 2}; three(pre + "over", "a box across the edge of the plate, top and bottom in its planes", A, boxQ(q(2), q(-1, 2), q(0), q(5), q(1, 2), top), s); }
    if (want(argc, argv, pre + "lid")) { const double s[3] = {VA + 36, 0, VA}; three(pre + "lid", "a box on the top of the plate, over the hole", A, boxQ(q(-3), q(-3), top, q(3), q(3), top + q(1)), s); }
    if (want(argc, argv, pre + "plug")) { const double vb = ((hi[0] - lo[0]) * (hi[1] - lo[1])).toDouble() * top.toDouble(); const double s[3] = {VA + vb, 0, VA}; three(pre + "plug", "a box that fills the hole: its top corners are the corners of the plate", A, boxQ(lo[0], lo[1], q(0), hi[0], hi[1], top), s); }
    if (want(argc, argv, pre + "halfplug")) { const double vb = ((hi[0] - lo[0]) * (hi[1] - lo[1])).toDouble(); const double s[3] = {VA + vb, 0, VA}; three(pre + "halfplug", "a box that fills the upper half of the hole", A, boxQ(lo[0], lo[1], top - q(1), hi[0], hi[1], top), s); }
    if (want(argc, argv, pre + "tall")) { const double vb = ((hi[0] - lo[0]) * (hi[1] - lo[1])).toDouble(); const double s[3] = {VA + vb * 3 , 0, VA}; three(pre + "tall", "a box through the hole, longer than the plate above (its sides pass through the corners; with the lunes it has common volume)", A, boxQ(lo[0], lo[1], q(0), hi[0], hi[1], top + q(1)), s); }
    if (want(argc, argv, pre + "tilt")) { const V3 c0(hi[0], hi[1], top), n(q(2), q(1), q(1)); const double s[3] = {-1, -1, -1}; three(pre + "tilt", "a block with a tilted side through one corner (a fifth surface there), down through the plate; no formula", A, tbCut(boxQ(q(-3), q(-9, 4), q(1), q(3), q(9, 4), top + q(1)), n, dot(n, c0))[0], s); }
    (void)lunes;
  }
  std::printf("%s%c", g_wrong ? "SOMETHING IS NOT AS THE FORMULA OR THE POINTS SAY" : "nothing wrong", 10);
  return g_wrong ? 1 : 0;
}
