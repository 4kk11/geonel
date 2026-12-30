// tests_cells.cpp - trimmed solids: whole carriers and, of their boundaries, the cells that are faces
// (nurbs_trim.hpp: CsgGroup, pickWithGroups; step_cells.hpp: thickSheetAlong, cellsOfFile; docs/DESIGN.md
// "切り取られた自由曲面の面" the second step; docs/DECISIONS.md 2026-12-08).
//
// 1. Known solutions, without a file: two balls as the carriers of a trimmed solid whose tables say "the lens", "both",
//    "the first less the second" - against the closed formula of the lens, and face by face against the same solid as a
//    formula in whole solids (booleanMany as it always was: it shares the arrangement, not the choice of the faces).
// 2. Trimmed solids as operands: with a third ball, through evaluate() and through combine(); against the formula in
//    three whole solids. A ball away from everything (outside the carriers' box: taken), and one inside the box that
//    meets no face (refused: nothing proves its side).
// 3. Tables that must be refused: faces that cross (three of the four cells along a curve), faces that do not close up.
// 4. Files: a tube with an elliptic section under an arch - an open B-spline sheet whose normals lean to no coordinate
//    axis once the part is turned, so that no way of the formula reader closes it up (thickSheet refuses). Against the
//    closed formula; unturned, where the formula reader takes it, against that reader.
// 5. Files that must be refused: the edge of the arch not where the surfaces meet; the loop of the arch turned round.
// 6. A family at random (sections, arches, placements), against the closed formula; and as operands: cut by a plane
//    (the two parts add up; one part against the formula), and with a box (union + intersection = solid + box).
// 7. Two feet on one plane (nurbs_solid.hpp: two loops of open edges in one plane, side by side, are two caps): a tube
//    bent round half a turn against Pappus, cut and with a box; one loop round the other still refused; a family at random.
#include "geonel/exact/display.hpp"
#include "geonel/exact/generic.hpp"
#include "geonel/exact/ops.hpp"
#include "geonel/exact/step.hpp"
#include "geonel/exact/step_trimmed.hpp"
#include <cstdio>
#include <functional>
#include <random>
using namespace geonel::exact;

static int g_fail = 0, g_checks = 0;
#define CHECK(c) do { ++g_checks; if (!(c)) { ++g_fail; std::printf("    FAILED %s:%d: %s\n", __FILE__, __LINE__, #c); } } while (0)
static Q q(long long a, long long b = 1) { return Q(BigInt(a), BigInt(b)); }
static V3 v3(Q x, Q y, Q z) { return V3(x, y, z); }
static const double PI = std::acos(-1.0);
static bool relNear(double a, double b, double eps) { return std::fabs(a - b) <= eps * std::fabs(b); }
using P3 = std::array<double, 3>;
static P3 operator+(const P3& a, const P3& b) { return {a[0] + b[0], a[1] + b[1], a[2] + b[2]}; }
static P3 operator-(const P3& a, const P3& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
static P3 operator*(const P3& a, double s) { return {a[0] * s, a[1] * s, a[2] * s}; }
static double dot3(const P3& a, const P3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
static P3 cross3(const P3& a, const P3& b) { return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]}; }
static double len3(const P3& a) { return std::sqrt(dot3(a, a)); }

// ---------------------------------------------------------------- balls
static NurbsSolid ball(const V3& c, const Q& r) {
  const long long X[5] = {0, 1, 1, 1, 0}, Z[5] = {-1, -1, 0, 1, 1}, W[5] = {1, 1, 2, 2, 4};
  std::vector<V3> p; std::vector<Q> w; for (int i = 0; i < 5; ++i) { p.push_back(c + v3(r * q(X[i]), q(0), r * q(Z[i]))); w.push_back(q(W[i])); }
  std::vector<Q> k; for (int x : {0, 0, 0, 1, 1, 2, 2, 2}) k.push_back(q(x));
  return solidOfRevolution(NurbsCurve::make(2, k, p, w), c, v3(q(0), q(0), q(1)));
}
static double ballV(double r) { return 4 * PI * r * r * r / 3; }
static double lensV(double r1, double r2, double d) { return PI * (r1 + r2 - d) * (r1 + r2 - d) * (d * d + 2 * d * (r1 + r2) - 3 * (r1 - r2) * (r1 - r2)) / (12 * d); }
// the trimmed solid of two carriers (solids 0 and 1 of the arrangement) that is their op
static CsgGroup groupOf(Op op) {
  CsgGroup g; g.solids = {0, 1}; g.keep.resize(2);
  if (op == Op::Intersection) { g.keep[0][cellKey(2u)] = 1; g.keep[1][cellKey(1u)] = 1; }
  if (op == Op::Union) { g.keep[0][cellKey(0u)] = 1; g.keep[1][cellKey(0u)] = 1; }
  if (op == Op::Difference) { g.keep[0][cellKey(0u)] = 1; g.keep[1][cellKey(1u)] = -1; }
  return g;
}
static std::function<bool(unsigned)> formulaOf(Op op) {
  return [op](unsigned b) { const bool x = b & 1u, y = b & 2u; return op == Op::Intersection ? x && y : op == Op::Union ? x || y : x && !y; };
}
static bool sameShape(const NurbsCsg& a, const NurbsCsg& b, double eps) {
  return a.closed && b.closed && a.F == b.F && a.E == b.E && a.V == b.V && a.S == b.S && a.genus == b.genus && relNear(a.volume, b.volume, eps);
}

static void testKnown() {
  std::printf("[two balls as carriers: the tables of the lens, of both, of the first less the second]\n");
  const NurbsSolid A = ball(v3(q(0), q(0), q(0)), q(1)), B = ball(v3(q(5, 4), q(1, 7), q(1, 5)), q(3, 4));
  const double d = std::sqrt(25.0 / 16 + 1.0 / 49 + 1.0 / 25), lens = lensV(1, 0.75, d);
  for (Op op : {Op::Intersection, Op::Union, Op::Difference}) {
    try {
      NurbsExpr e; e.solids = {A, B}; e.formula = [](unsigned b) { return (b & 1u) != 0; }; e.groups = {groupOf(op)};
      const NurbsCsg T = evaluate(e), W = booleanMany(std::vector<NurbsSolid>{A, B}, formulaOf(op));
      const double want = op == Op::Intersection ? lens : op == Op::Union ? ballV(1) + ballV(0.75) - lens : ballV(1) - lens;
      CHECK(sameShape(T, W, 1e-12)); CHECK(relNear(T.volume, want, 1e-6));
      std::printf("  %s: %zu faces, the volume %.1e from the closed formula, the same faces as the formula in whole solids\n", op == Op::Intersection ? "the lens" : op == Op::Union ? "both" : "the first less the second", T.F, std::fabs(T.volume - want) / want);
    } catch (const std::exception& x) { std::printf("    %s\n", x.what()); CHECK(false); }
  }
}

// a trimmed solid (two balls, op1) with a third ball (op2): through evaluate, through combine, and as a formula in three whole solids
static bool withThird(const NurbsSolid& A, const NurbsSolid& B, const NurbsSolid& C, Op op1, Op op2, double* vol = nullptr) {
  const auto f1 = formulaOf(op1);
  auto f3 = [f1, op2](unsigned b) { const bool t = f1(b & 3u), c = b & 4u; return op2 == Op::Intersection ? t && c : op2 == Op::Union ? t || c : t && !c; };
  const NurbsCsg W = booleanMany(std::vector<NurbsSolid>{A, B, C}, f3);
  NurbsExpr t; t.solids = {A, B}; t.formula = [](unsigned b) { return (b & 1u) != 0; }; t.groups = {groupOf(op1)};
  const NurbsExpr e = combine(t, exprOf(C), op2); const NurbsCsg T = evaluate(e);
  // (and the other way round, where the order does not matter: the carriers are then solids 1 and 2)
  // (the solids in another order: the curves are sampled from other ends, and the volume - a number in doubles, for checking - differs in the ninth digit)
  bool other = true; auto show = [](const char* name, const NurbsCsg& r) { std::printf("    %s: closed %d, %zu faces, %zu edges, %zu vertices, %zu shells, genus %lld, volume %.12g%s", name, (int)r.closed, r.F, r.E, r.V, r.S, r.genus, r.volume, "\n"); };
  if (op2 != Op::Difference) { const NurbsCsg T2 = evaluate(combine(exprOf(C), t, op2)); other = sameShape(T2, W, 1e-8); if (!other) { show("the third ball first", T2); show("whole solids", W); } }
  if (vol) *vol = T.volume;
  const bool same = sameShape(T, W, 1e-12); if (!same) { show("trimmed", T); show("whole solids", W); }
  return e.groups.size() == 1 && same && other;
}

static void testOperands() {
  std::printf("[a trimmed solid and a third ball]\n");
  const NurbsSolid A = ball(v3(q(0), q(0), q(0)), q(1)), B = ball(v3(q(5, 4), q(1, 7), q(1, 5)), q(3, 4));
  const NurbsSolid C = ball(v3(q(2, 5), q(-3, 4), q(1, 3)), q(4, 5));  // through both
  for (Op op1 : {Op::Difference, Op::Union, Op::Intersection}) for (Op op2 : {Op::Intersection, Op::Union, Op::Difference}) {
    try { double v = 0; const bool ok = withThird(A, B, C, op1, op2, &v); CHECK(ok); std::printf("  (%d) then (%d) with a ball through both: volume %.9g, as the formula in three whole solids: %s\n", (int)op1, (int)op2, v, ok ? "yes" : "NO"); }
    catch (const std::exception& x) { std::printf("    %s\n", x.what()); CHECK(false); }
  }
  // a ball through the part of the second carrier that is no face (inside the first less the second: the cut-away side)
  { const NurbsSolid D = ball(v3(q(7, 4), q(1, 6), q(1, 4)), q(1, 5));  // inside B, outside A: meets no face of A - B, and none of its boundary is in A - B
    try { NurbsExpr t; t.solids = {A, B}; t.formula = [](unsigned b) { return (b & 1u) != 0; }; t.groups = {groupOf(Op::Difference)};
      const NurbsCsg T = evaluate(combine(t, exprOf(D), Op::Union)); CHECK(false); std::printf("    a ball inside the carriers' box that meets no face was taken: volume %.9g\n", T.volume); }
    catch (const ncut_detail::Unsupported& x) { CHECK(std::string(x.what()).find("no corner outside the box") != std::string::npos); std::printf("  a ball inside the carriers' box that meets no face: refused (%.60s...)\n", x.what()); }
    catch (const std::exception& x) { std::printf("    %s\n", x.what()); CHECK(false); } }
  { const NurbsSolid Far = ball(v3(q(9), q(1, 3), q(-2)), q(1, 2));
    try { NurbsExpr t; t.solids = {A, B}; t.formula = [](unsigned b) { return (b & 1u) != 0; }; t.groups = {groupOf(Op::Difference)};
      const NurbsCsg U = evaluate(combine(t, exprOf(Far), Op::Union)), I = evaluate(combine(exprOf(Far), t, Op::Difference)), T = evaluate(t);
      CHECK(U.closed && U.S == 2 && relNear(U.volume, T.volume + ballV(0.5), 1e-9)); CHECK(I.closed && relNear(I.volume, ballV(0.5), 1e-6));
      std::printf("  a ball away from everything: the union has two shells and the sum of the volumes to %.1e\n", std::fabs(U.volume - T.volume - ballV(0.5)) / U.volume); }
    catch (const std::exception& x) { std::printf("    %s\n", x.what()); CHECK(false); } }
}

static void testBadTables() {
  std::printf("[tables that must be refused]\n");
  const NurbsSolid A = ball(v3(q(0), q(0), q(0)), q(1)), B = ball(v3(q(5, 4), q(1, 7), q(1, 5)), q(3, 4));
  { NurbsExpr e; e.solids = {A, B}; e.formula = [](unsigned b) { return (b & 1u) != 0; }; CsgGroup g = groupOf(Op::Union); g.keep[0][cellKey(2u)] = 1; e.groups = {g};  // all of A, and B outside A: three cells along the curve
    try { const NurbsCsg T = evaluate(e); CHECK(false); std::printf("    faces that cross were taken (closed %d)\n", (int)T.closed); }
    catch (const ncut_detail::Unsupported& x) { CHECK(std::string(x.what()).find("cross each other") != std::string::npos); std::printf("  faces that cross each other: refused\n"); }
    catch (const std::exception& x) { std::printf("    %s\n", x.what()); CHECK(false); } }
  { NurbsExpr e; e.solids = {A, B}; e.formula = [](unsigned b) { return (b & 1u) != 0; }; CsgGroup g = groupOf(Op::Intersection); g.keep[1].clear(); e.groups = {g};  // the cap of A inside B alone
    try { const NurbsCsg T = evaluate(e); CHECK(!T.closed); std::printf("  faces that do not close up: %s\n", T.closed ? "TAKEN AS CLOSED" : "not closed"); }
    catch (const std::exception& x) { CHECK(true); std::printf("  faces that do not close up: refused (%.50s...)\n", x.what()); } }
  // (one solid that is whole in one operand and a carrier in the other)
  { NurbsExpr t; t.solids = {A, B}; t.formula = [](unsigned b) { return (b & 1u) != 0; }; t.groups = {groupOf(Op::Difference)};
    try { const NurbsExpr e = combine(t, exprOf(B), Op::Union); CHECK(false); (void)e; }
    catch (const BoolError& x) { CHECK(std::string(x.stage) == "unsupported"); std::printf("  a carrier that is a whole solid of the other operand: refused\n"); } }
}

static void testRandomBalls() {
  std::printf("[balls at random: a trimmed solid of two, with a third]\n");
  std::mt19937 rng(20261208); int done = 0, refused = 0;
  auto pick = [&](int lo, int hi) { return (long long)std::uniform_int_distribution<int>(lo, hi)(rng); };
  for (int it = 0; it < 6; ++it) {
    const NurbsSolid A = ball(v3(q(pick(-3, 3), 23), q(pick(-3, 3), 29), q(pick(-3, 3), 31)), q(pick(28, 34), 32));
    const NurbsSolid B = ball(v3(q(pick(26, 34), 29), q(pick(-5, 5), 23), q(pick(-5, 5), 31)), q(pick(24, 30), 32));
    const NurbsSolid C = ball(v3(q(pick(10, 16), 31), q(pick(-28, -20), 29), q(pick(4, 12), 23)), q(pick(24, 30), 32));
    const Op ops[3] = {Op::Intersection, Op::Union, Op::Difference}; const Op op1 = ops[pick(0, 2)], op2 = ops[pick(0, 2)];
    try { double v = 0; const bool ok = withThird(A, B, C, op1, op2, &v); CHECK(ok); ++done; if (!ok) std::printf("    case %d (%d, %d): differs from the formula in whole solids\n", it, (int)op1, (int)op2); }
    catch (const ncut_detail::Unsupported& x) { ++refused; std::printf("    case %d refused: %.80s\n", it, x.what()); }
    catch (const std::exception& x) { std::printf("    case %d: %s\n", it, x.what()); CHECK(false); }
  }
  CHECK(done >= 5); std::printf("  %d cases as the formula in three whole solids (faces, edges, vertices, shells, genus, volume), %d refused\n", done, refused);
}

// ---------------------------------------------------------------- the file
struct Placing { double R[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}, t[3] = {0, 0, 0}, s = 1; };
static Placing turned(int which, double s = 1) {  // rigid placements with rational directions, and a scale
  Placing P; P.s = s;
  if (which == 1) { const double R[3][3] = {{2, -1, 2}, {2, 2, -1}, {-1, 2, 2}}; for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) P.R[i][j] = R[i][j] / 3; P.t[0] = 7.25 * s; P.t[1] = -3.5 * s; P.t[2] = 11 * s; }
  if (which == 2) { const double R[3][3] = {{6, 2, 3}, {-3, 6, 2}, {-2, -3, 6}}; for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) P.R[i][j] = R[i][j] / 7; P.t[0] = -2 * s; P.t[1] = 0.125 * s; P.t[2] = 4 * s; }
  if (which == 3) { const double R[3][3] = {{3, 0, 4}, {0, 5, 0}, {-4, 0, 3}}; for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) P.R[i][j] = R[i][j] / 5; P.t[0] = 0.3 * s; P.t[1] = 0.7 * s; P.t[2] = -1.9 * s; }
  return P;
}
static const double CX[9] = {1, 1, 0, -1, -1, -1, 0, 1, 1}, CY[9] = {0, 1, 1, 1, 0, -1, -1, -1, 0};
struct StepFile {
  std::string out = "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('part.step','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));\nENDSEC;\nDATA;\n";
  int next = 1; Placing P;
  explicit StepFile(const Placing& p) : P(p) {}
  int add(const std::string& s) { out += "#" + std::to_string(next) + "=" + s + ";\n"; return next++; }
  static std::string num(double v) { char buf[64]; std::snprintf(buf, sizeof buf, "%.17g", v); std::string s = buf; if (s.find_first_of(".eEn") == std::string::npos) s += "."; else if (s.find('.') == std::string::npos) { const size_t e = s.find_first_of("eE"); s.insert(e, "."); } return s; }
  static std::string ref(int i) { return "#" + std::to_string(i); }
  int pt(const P3& x) { double q3[3]; for (int k = 0; k < 3; ++k) q3[k] = P.s * (P.R[k][0] * x[0] + P.R[k][1] * x[1] + P.R[k][2] * x[2]) + P.t[k]; return add("CARTESIAN_POINT('',(" + num(q3[0]) + "," + num(q3[1]) + "," + num(q3[2]) + "))"); }
  int dr(const P3& x) { const double l = len3(x); double q3[3]; for (int k = 0; k < 3; ++k) q3[k] = (P.R[k][0] * x[0] + P.R[k][1] * x[1] + P.R[k][2] * x[2]) / l; return add("DIRECTION('',(" + num(q3[0]) + "," + num(q3[1]) + "," + num(q3[2]) + "))"); }
  int axis(const P3& o3, const P3& z) { P3 x = cross3(z, P3{0, 0, 1}); if (len3(x) < 1e-6 * len3(z)) x = P3{1, 0, 0}; const int a = pt(o3), b = dr(z), c = dr(x); return add("AXIS2_PLACEMENT_3D(''," + ref(a) + "," + ref(b) + "," + ref(c) + ")"); }
  static std::vector<P3> controls(const std::vector<P3>& Qs) { const size_t n = Qs.size(); std::vector<P3> C = Qs; for (int it = 0; it < 80; ++it) for (size_t i = 0; i < n; ++i) C[i] = (Qs[i] * 6 - C[(i + n - 1) % n] - C[(i + 1) % n]) * 0.25; return C; }
  int closedEdge(const std::vector<P3>& C) {
    const size_t n = C.size(); std::string pts, mu, kn;
    for (size_t i = 0; i < n + 3; ++i) pts += (i ? "," : "") + ref(pt(C[i % n]));
    for (size_t i = 0; i < n + 7; ++i) { mu += i ? ",1" : "1"; kn += (i ? "," : "") + num((double)i); }
    const P3 first = (C[0] + C[1] * 4 + C[2]) * (1.0 / 6);
    const int v = add("VERTEX_POINT(''," + ref(pt(first)) + ")"), c = add("B_SPLINE_CURVE_WITH_KNOTS('',3,(" + pts + "),.UNSPECIFIED.,.T.,.F.,(" + mu + "),(" + kn + "),.UNSPECIFIED.)");
    return add("EDGE_CURVE(''," + ref(v) + "," + ref(v) + "," + ref(c) + ",.T.)");
  }
  // a loop of one closed edge for a face: the edge runs from p0 towards p1 when taken forward; n is the normal out of
  // the solid there and `into` points from the edge into the face. The face is on the left of its loop, seen from outside.
  std::string bound(int e, const P3& p0, const P3& p1, const P3& n, const P3& into, bool outer, bool turn = false) {
    const bool fwd = (dot3(cross3(n, p1 - p0), into) > 0) != turn;
    const int oe = add("ORIENTED_EDGE('',*,*," + ref(e) + (fwd ? ",.T.)" : ",.F.)")), loop = add("EDGE_LOOP('',(" + ref(oe) + "))");
    return ref(add(std::string(outer ? "FACE_OUTER_BOUND" : "FACE_BOUND") + "(''," + ref(loop) + ",.T.)"));
  }
  int face(const std::string& bounds, int surf, bool same) { return add("ADVANCED_FACE('',(" + bounds + ")," + ref(surf) + (same ? ",.T.)" : ",.F.)")); }
  int plane(const P3& o3, const P3& n) { return add("PLANE(''," + ref(axis(o3, n)) + ")"); }
  // the tube with the elliptic section x^2 / a^2 + y^2 / b^2 = 1 from z = 0 to z = L: a rational B-spline surface of degree (2, 1); its own normal points out
  int ellipticTube(double a, double b, double L) {
    std::string cps, ws;
    for (int i = 0; i < 9; ++i) { cps += std::string(i ? "," : "") + "(" + ref(pt(P3{a * CX[i], b * CY[i], 0})) + "," + ref(pt(P3{a * CX[i], b * CY[i], L})) + ")"; const double w = i % 2 ? std::sqrt(0.5) : 1.0; ws += std::string(i ? "," : "") + "(" + num(w) + "," + num(w) + ")"; }
    return add("(BOUNDED_SURFACE() B_SPLINE_SURFACE(2,1,(" + cps + "),.UNSPECIFIED.,.F.,.F.,.F.) B_SPLINE_SURFACE_WITH_KNOTS((3,2,2,2,3),(2,2),(0.,1.,2.,3.,4.),(0.,1.),.UNSPECIFIED.) GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE((" + ws + ")) REPRESENTATION_ITEM('') SURFACE())");
  }
  // the arch z = H + h (1 - (x / X)^2) over -X <= x <= X, -Y <= y <= Y: a B-spline surface of degree (2, 1), one patch; its own normal points up
  int arch(double X, double Y, double H, double h) {
    std::string cps; const double xs[3] = {-X, 0, X}, zs[3] = {H, H + 2 * h, H};
    for (int i = 0; i < 3; ++i) cps += std::string(i ? "," : "") + "(" + ref(pt(P3{xs[i], -Y, zs[i]})) + "," + ref(pt(P3{xs[i], Y, zs[i]})) + ")";
    return add("B_SPLINE_SURFACE_WITH_KNOTS('',2,1,(" + cps + "),.UNSPECIFIED.,.F.,.F.,.F.,(3,3),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.)");
  }
  std::string finish(const std::vector<int>& faces) {
    std::string fl; for (size_t i = 0; i < faces.size(); ++i) fl += (i ? "," : "") + ref(faces[i]);
    add("MANIFOLD_SOLID_BREP('part'," + ref(add("CLOSED_SHELL('',(" + fl + "))")) + ")");
    return out + "ENDSEC;\nEND-ISO-10303-21;\n";
  }
};

// the tube x^2 / a^2 + y^2 / b^2 <= 1 from z = 0 up to the arch z = H + h (1 - (x / X)^2)
struct Arched { double a = 1, b = 0.8, H = 1.5, h = 3.6, X = 1.3; };
struct ArchedOpt { double edgeScale = 1; bool turnLoop = false; int samples = 96; };
static double archedVolume(const Arched& p) { return PI * p.a * p.b * (p.H + p.h) - p.h / (p.X * p.X) * PI * p.a * p.a * p.a * p.b / 4; }
// (the part with x <= c, |c| < a: the integral of the height over the part of the ellipse, by the midpoint rule along x)
static double archedBelowX(const Arched& p, double c) {
  const int n = 200000; double s = 0;
  for (int i = 0; i < n; ++i) { const double x = -p.a + (c + p.a) * (i + 0.5) / n; s += 2 * p.b * std::sqrt(std::max(0.0, 1 - x * x / (p.a * p.a))) * (p.H + p.h * (1 - x * x / (p.X * p.X))); }
  return s * (c + p.a) / n;
}
static std::string writeArched(const Arched& p, const Placing& P = Placing(), const ArchedOpt& o = ArchedOpt()) {
  StepFile F(P);
  auto zOf = [&](double x) { return p.H + p.h * (1 - x * x / (p.X * p.X)); };
  std::vector<P3> rim, sec;
  for (int k = 0; k < o.samples; ++k) { const double f = 2 * PI * k / o.samples, x = p.a * std::cos(f), y = p.b * std::sin(f); rim.push_back(P3{x, y, 0}); sec.push_back(P3{x, y, zOf(x)}); }
  { P3 mid{0, 0, 0}; for (const P3& x : sec) mid = mid + x * (1.0 / sec.size()); for (P3& x : sec) x = mid + (x - mid) * o.edgeScale; }
  const int eRim = F.closedEdge(StepFile::controls(rim)), eSec = F.closedEdge(StepFile::controls(sec));
  const int tube = F.ellipticTube(p.a, p.b, p.H + p.h + 1), top = F.arch(p.X, 1.5 * p.b, p.H, p.h);
  const P3 r0 = rim[0], r1 = rim[1], s0 = sec[0], s1 = sec[1], out0{1, 0, 0};  // (at the angle 0 the tube's normal is +x)
  std::vector<int> faces;
  faces.push_back(F.face(F.bound(eRim, r0, r1, P3{0, 0, -1}, P3{-1, 0, 0}, true), F.plane(P3{0, 0, 0}, P3{0, 0, -1}), true));
  faces.push_back(F.face(F.bound(eRim, r0, r1, out0, P3{0, 0, 1}, true) + "," + F.bound(eSec, s0, s1, out0, P3{0, 0, -1}, false), tube, true));
  { const double sl = -2 * p.h * s0[0] / (p.X * p.X); const P3 n = P3{-sl, 0, 1} * (1 / std::sqrt(1 + sl * sl)), into = P3{-1, 0, -sl};  // (the arch's normal at the edge's start, and the way up the arch from there)
    faces.push_back(F.face(F.bound(eSec, s0, s1, n, into, true, o.turnLoop), top, true)); }
  return F.finish(faces);
}
// the volume of the one solid of the file: read by the whole reader (way 0), or by the cells alone (way 1); < 0: not read
static double readVolume(const std::string& txt, double tol, std::string& why, MixedSolid* keep = nullptr, int way = 0) {
  std::vector<LooseBrep> bs; try { bs = readStep(txt); } catch (const BoolError& e) { why = std::string("readStep: ") + e.what(); return -1; }
  if (bs.size() != 1) { why = "not one solid in the file"; return -1; }
  MixedSolid m;
  try { if (way == 0 ? !trimmedSolidOfBrep(bs[0], tol, m, why) : !steptrim_detail::trimmedSolidOfBrepWith(bs[0], tol, m, why, false, false, true, true, true)) return -1; }
  catch (const std::exception& e) { why = std::string("thrown: ") + e.what(); return -3; }
  const MTopo t = analyze(m); if (!t.closed || t.S != 1 || !m.freeform) { why = "read, but not one closed solid with what it is made of"; return -2; }
  if (keep) *keep = m; return volume(m);
}

static void testArchKnown() {
  std::printf("[a tube under an arch: an open sheet whose normals lean to no axis]\n");
  const Arched p; const double want = archedVolume(p);
  for (int which = 0; which < 4; ++which) {
    std::string why; MixedSolid m; const double v = readVolume(writeArched(p, turned(which)), 1e-6, why, &m);
    CHECK(v > 0 && relNear(v, want, 1e-6));
    if (!(v > 0)) { std::printf("    placing %d: %s\n", which, why.c_str()); continue; }
    const bool cells = m.freeform && !m.freeform->groups.empty();
    CHECK(which == 0 || cells);  // (turned, no way of the formula reader closes the arch up)
    std::printf("  placing %d: read %s, %zu faces, the volume %.1e from the closed formula\n", which, cells ? "as whole solids and the cells the file's loops bound" : "as whole solids and a formula", m.faces.size(), std::fabs(v - want) / want);
    if (which == 0) {  // both ways read it: the same solid
      std::string why2; MixedSolid m2; const double v2 = readVolume(writeArched(p, turned(which)), 1e-6, why2, &m2, 1);
      CHECK(v2 > 0 && relNear(v2, v, 1e-9) && m2.faces.size() == m.faces.size() && m2.freeform && !m2.freeform->groups.empty());
      if (v2 > 0) std::printf("    and by the cells alone: the same faces, the volume to %.1e\n", std::fabs(v2 - v) / v); else std::printf("    by the cells alone: %s\n", why2.c_str());
    }
  }
}

static void testArchRefused() {
  std::printf("[files that must be refused]\n");
  const Arched p;
  { ArchedOpt o; o.edgeScale = 1.02; std::string why; const double v = readVolume(writeArched(p, turned(1), o), 1e-6, why);
    CHECK(v < 0); std::printf("  the arch's edge 2 %% off the surfaces: %s\n", v < 0 ? "refused" : "READ"); if (v < 0) std::printf("    (%.150s)\n", why.c_str()); }
  { ArchedOpt o; o.turnLoop = true; std::string why; const double v = readVolume(writeArched(p, turned(1), o), 1e-6, why);
    CHECK(v < 0); std::printf("  the arch's loop turned round: %s\n", v < 0 ? "refused" : "READ"); if (v < 0) std::printf("    (%.150s)\n", why.c_str()); }
  { ArchedOpt o; o.edgeScale = 1 + 1e-7; std::string why; const double v = readVolume(writeArched(p, turned(1), o), 1e-6, why);
    CHECK(v > 0 && relNear(v, archedVolume(p), 1e-6)); std::printf("  the arch's edge 1e-7 off (within the tolerance): %s\n", v > 0 ? "read" : why.c_str()); }
}

static void testArchRandom() {
  std::printf("[tubes under arches at random, and as operands]\n");
  std::mt19937 rng(20261209); std::uniform_real_distribution<double> U(0, 1); int read = 0;
  for (int it = 0; it < 5; ++it) {
    Arched p; p.a = 0.8 + 0.5 * U(rng); p.b = 0.6 + 0.4 * U(rng); p.H = 1 + U(rng); p.X = p.a * (1.2 + 0.3 * U(rng)); p.h = p.X * (2.2 + 0.7 * U(rng));
    const int which = 1 + it % 3; const double s = it == 3 ? 25.4 : 1; const Placing P = turned(which, s); const double want = archedVolume(p) * s * s * s;
    std::string why; MixedSolid m; const double v = readVolume(writeArched(p, P), 1e-6 * s, why, &m);
    CHECK(v > 0 && relNear(v, want, 1e-6));
    if (!(v > 0)) { std::printf("    case %d: %s\n", it, why.c_str()); continue; }
    ++read; std::printf("  case %d (placing %d, scale %.1f): the volume %.1e from the closed formula", it, which, s, std::fabs(v - want) / want);
    if (it >= 3) { std::printf("\n"); continue; }
    // the plane x = c of the part's own frame: n = R e_x, n . X = s c + n . t
    try {
      const double c = 0.25 * p.a; const long long den = which == 1 ? 3 : which == 2 ? 7 : 5; V3 n(Q::fromDouble(std::round(P.R[0][0] * den)), Q::fromDouble(std::round(P.R[1][0] * den)), Q::fromDouble(std::round(P.R[2][0] * den)));
      const Q dq = Q::fromDouble(std::round((s * c * den + den * (P.R[0][0] * P.t[0] + P.R[1][0] * P.t[1] + P.R[2][0] * P.t[2])) * 4096) / 4096);
      const double cc = (dq.toDouble() / den - (P.R[0][0] * P.t[0] + P.R[1][0] * P.t[1] + P.R[2][0] * P.t[2])) / s;  // (the plane as it was rounded)
      const SolidSplit sp = splitByPlane(m, Plane{n, dq}); const double below = archedBelowX(p, cc) * s * s * s, vb = volume(sp.below), va = volume(sp.above);
      CHECK(analyze(sp.below).closed && analyze(sp.above).closed && relNear(vb + va, v, 1e-8) && relNear(vb, below, 1e-5));
      std::printf("; cut by a plane: the parts add up to %.1e, one part %.1e from the integral", std::fabs(vb + va - v) / v, std::fabs(vb - below) / below);
    } catch (const BoolError& e) { std::printf("\n    the cut: %s", e.what()); CHECK(false); }
    try {
      // a box in the part's frame would be turned: one along the axes, round the middle of the tube's lower half
      const double cx = P.t[0] + s * P.R[0][2] * 0.5 * p.H, cy = P.t[1] + s * P.R[1][2] * 0.5 * p.H, cz = P.t[2] + s * P.R[2][2] * 0.5 * p.H; auto g = [](double x) { return Q::fromDouble(std::round(x * 64) / 64); };
      const MixedSolid B = toMixed(makeBox(g(cx - 0.6 * s), g(cy - 0.45 * s), g(cz - 0.5 * s), g(cx + 2.1 * s), g(cy + 1.9 * s), g(cz + 2.3 * s)));
      const double vbx = volume(B), vu = volume(boolean(m, B, Op::Union)), vi = volume(boolean(m, B, Op::Intersection)), vd = volume(boolean(m, B, Op::Difference));
      CHECK(vi > 0 && relNear(vu + vi, v + vbx, 1e-8) && relNear(vd + vi, v, 1e-8));
      std::printf("; with a box: union + intersection = solid + box to %.1e, difference + intersection = solid to %.1e\n", std::fabs(vu + vi - v - vbx) / (v + vbx), std::fabs(vd + vi - v) / v);
    } catch (const BoolError& e) { std::printf("\n    the box: %s\n", e.what()); CHECK(false); }
  }
  CHECK(read == 5);
}

// ---------------------------------------------------------------- two feet on one plane (nurbs_solid.hpp: solidFrom)
// A tube bent round half a turn: both its open ends lie in one plane, side by side. solidFrom took two loops in one
// plane for a cap with a hole and refused; now, where the control points of the two loops are apart along a
// coordinate axis, they are two caps. (The real-model corpus: 00000086 and 00000087, a bent tube standing on a plane.)
// The surface: the circle of radius r about (R, 0, 0) in the plane y = 0, turned round the z axis by `stations` quarter
// turns (2: half a turn; 4: all the way round - closed, no cap). Exact: rational weights, as circleAt in tests_nurbs_csg.
static NurbsSurface pipeAround(const Q& R, const Q& r, int quarters, bool upperHalfOnly = false) {
  const long long X[9] = {1, 1, 0, -1, -1, -1, 0, 1, 1}, Y[9] = {0, 1, 1, 1, 0, -1, -1, -1, 0}, W[9] = {1, 1, 2, 2, 4, 4, 8, 8, 16};
  const int nu = upperHalfOnly ? 5 : 9, nv = 2 * quarters + 1;
  std::vector<V3> p; std::vector<Q> w, ku, kv;
  for (int i = 0; i < nu; ++i) for (int j = 0; j < nv; ++j) {
    const Q x = R + r * q(X[i]), z = r * q(Y[i]);
    p.push_back(v3(x * q(X[j]), x * q(Y[j]), z)); w.push_back(q(W[i] * W[j]));
  }
  ku = {q(0), q(0), q(0)}; for (int s = 1; s < (nu - 1) / 2; ++s) { ku.push_back(q(s)); ku.push_back(q(s)); } for (int k = 0; k < 3; ++k) ku.push_back(q((nu - 1) / 2));
  kv = {q(0), q(0), q(0)}; for (int s = 1; s < quarters; ++s) { kv.push_back(q(s)); kv.push_back(q(s)); } for (int k = 0; k < 3; ++k) kv.push_back(q(quarters));
  return NurbsSurface::make(2, 2, ku, kv, p, w);
}

static void testTwoFeet() {
  std::printf("[a tube bent round half a turn: two open ends in one plane, side by side]\n");
  // known: Pappus - the area of the section times the way of its centre
  { const double R = 3, r = 0.75, want = PI * r * r * PI * R;
    try { const NurbsSolid s = solidFrom({pipeAround(q(3), q(3, 4), 2)}); const MixedSolid m = toMixed(s); const MTopo t = analyze(m);
      CHECK(s.caps.size() == 2 && t.closed && t.S == 1 && t.genus == 0 && relNear(volume(m), want, 1e-9));
      std::printf("  two caps, closed, the volume %.1e from Pappus\n", std::fabs(volume(m) - want) / want);
      // cut by a plane through the axis at the angle atan(4/3): sectors of the torus
      const SolidSplit sp = splitByPlane(m, Plane{V3(q(4), q(-3), q(0)), q(0)}); const double th = std::atan2(4.0, 3.0), far = PI * r * r * R * (PI - th), nearV = PI * r * r * R * th;
      CHECK(analyze(sp.below).closed && analyze(sp.above).closed && relNear(volume(sp.below), far, 1e-6) && relNear(volume(sp.above), nearV, 1e-6));
      std::printf("  cut through the axis: the sectors to %.1e and %.1e\n", std::fabs(volume(sp.below) - far) / far, std::fabs(volume(sp.above) - nearV) / nearV);
      // a box over one foot, through the plane of the feet
      const MixedSolid B = toMixed(makeBox(q(2), q(-1, 3), q(-2), q(9, 2), q(5, 4), q(2)));
      const double vb = volume(B), vu = volume(boolean(m, B, Op::Union)), vi = volume(boolean(m, B, Op::Intersection)), vd = volume(boolean(m, B, Op::Difference));
      CHECK(vi > 0 && relNear(vu + vi, want + vb, 1e-8) && relNear(vd + vi, want, 1e-8));
      std::printf("  with a box over one foot: union + intersection = solid + box to %.1e, difference + intersection = solid to %.1e\n", std::fabs(vu + vi - want - vb) / (want + vb), std::fabs(vd + vi - want) / want);
    } catch (const std::exception& x) { std::printf("    %s\n", x.what()); CHECK(false); } }
  // must be refused, as before: two loops in one plane, one round the other (the upper half of a ring: a cap with a hole)
  { try { const NurbsSolid s = solidFrom({pipeAround(q(3), q(3, 4), 4, true)}); CHECK(false); std::printf("    the upper half of a ring was closed with %zu caps\n", s.caps.size()); }
    catch (const BoolError& x) { CHECK(std::string(x.what()).find("a cap with a hole") != std::string::npos); std::printf("  the upper half of a ring (one loop round the other): refused (%s)\n", x.what()); } }
  // (feet close to each other, the boxes of their control points still apart)
  { try { const NurbsSolid s = solidFrom({pipeAround(q(1), q(7, 8), 2)}); CHECK(s.caps.size() == 2); std::printf("  feet 1/4 apart: two caps\n"); }  // [1/8, 15/8] and [-15/8, -1/8]
    catch (const BoolError& x) { std::printf("    feet 1/4 apart: %s\n", x.what()); CHECK(false); }
  }
  // a family at random, against Pappus
  { std::mt19937 rng(20261210); int ok = 0; double worst = 0;
    for (int it = 0; it < 6; ++it) {
      const long long rn = std::uniform_int_distribution<int>(8, 30)(rng), Rn = std::uniform_int_distribution<int>(40, 90)(rng); const Q r = q(rn, 37), R = q(Rn, 29); const double want = PI * r.toDouble() * r.toDouble() * PI * R.toDouble();
      try { const MixedSolid m = toMixed(solidFrom({pipeAround(R, r, 2)})); const double v = volume(m); const bool good = analyze(m).closed && relNear(v, want, 1e-9); CHECK(good); if (good) ++ok; worst = std::max(worst, std::fabs(v - want) / want); }
      catch (const std::exception& x) { std::printf("    case %d: %s\n", it, x.what()); CHECK(false); }
    }
    std::printf("  %d tubes at random: closed, the volume to %.1e from Pappus\n", ok, worst); }
}

int main() {
  std::setvbuf(stdout, nullptr, _IONBF, 0);  // (a suite that is stopped has printed what it did until then)
  cellReading() = true;  // (off by default: step_trimmed.hpp)
  testKnown();
  testOperands();
  testBadTables();
  testRandomBalls();
  testArchKnown();
  testArchRefused();
  testArchRandom();
  testTwoFeet();
  std::printf("\n%d checks, %d failed\n", g_checks, g_fail);
  return g_fail ? 1 : 0;
}
