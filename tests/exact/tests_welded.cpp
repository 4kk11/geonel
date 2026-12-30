// tests_welded.cpp - STEP solids whose curved faces are whole B-spline surfaces and whole bands of cylinders or cones
// between them, welded into ONE whole NURBS solid (step_welded.hpp: weldedSolidOfBrep; docs/DESIGN.md
// "接する面をまとめる"; docs/DECISIONS.md 2026-12-08). The first solid of the real-model corpus taken in this way is
// 00000547, solid 0: a bent pipe that goes on, smoothly, as a straight cylinder.
// The files are written here by hand: "bottles" - a neck (a CYLINDRICAL_SURFACE or CONICAL_SURFACE, a whole band
// between two CIRCLE edges) under a body (a rational B-spline surface whose sections across z are circles that move
// sideways and change their radius: no surface of revolution, no cone of the file's kinds), closed by two planes.
// The judge shares nothing with the reader: every section across z is a circle, so the volume is the integral of
// pi rho(z)^2 - closed forms (Cavalieri).
#include "geonel/exact/display.hpp"
#include "geonel/exact/ops.hpp"
#include "geonel/exact/step.hpp"
#include "geonel/exact/step_trimmed.hpp"
#include <cstdio>
#include <random>
using namespace geonel::exact;

static int g_fail = 0, g_checks = 0;
#define CHECK(cond) do { ++g_checks; if (!(cond)) { ++g_fail; std::printf("  FAIL %s:%d  %s\n", __FILE__, __LINE__, #cond); } } while (0)
static Q q(long long a, long long b = 1) { return Q(BigInt(a), BigInt(b)); }
static const double PI = std::acos(-1.0);
using P3 = std::array<double, 3>;
static P3 operator+(const P3& a, const P3& b) { return {a[0] + b[0], a[1] + b[1], a[2] + b[2]}; }
static P3 operator-(const P3& a, const P3& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
static double dot3(const P3& a, const P3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
static P3 cross3(const P3& a, const P3& b) { return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]}; }
static double len3(const P3& a) { return std::sqrt(dot3(a, a)); }
static bool relNear(double a, double b, double eps) { return std::fabs(a - b) <= eps * std::fabs(b); }

// ---------------------------------------------------------------- the file
struct Placing { double R[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}, t[3] = {0, 0, 0}, s = 1; };
static Placing turned(int which, double s = 1) {  // rigid placements with rational directions, and a scale
  Placing P; P.s = s;
  if (which == 1) { const double R[3][3] = {{2, -1, 2}, {2, 2, -1}, {-1, 2, 2}}; for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) P.R[i][j] = R[i][j] / 3; P.t[0] = 7.25 * s; P.t[1] = -3.5 * s; P.t[2] = 11 * s; }
  if (which == 2) { const double R[3][3] = {{0, 0, 1}, {1, 0, 0}, {0, 1, 0}}; for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) P.R[i][j] = R[i][j]; P.t[0] = -2 * s; P.t[1] = 0.125 * s; P.t[2] = 4 * s; }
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
  // a whole circle round +z through c, from the point `start` on it (it runs counter-clockwise seen from +z)
  int circleEdge(const P3& c, const P3& start) {
    const int v = add("VERTEX_POINT(''," + ref(pt(start)) + ")"), cv = add("CIRCLE(''," + ref(axis(c, P3{0, 0, 1})) + "," + num(P.s * len3(start - c)) + ")");
    return add("EDGE_CURVE(''," + ref(v) + "," + ref(v) + "," + ref(cv) + ",.T.)");
  }
  // a loop of one such edge for a face whose normal out of the solid, at the edge's start (the angle 0, where the edge runs along +y), is n, the face lying towards `into` from there
  std::string bound(int e, const P3& n, const P3& into, bool outer) {
    const bool fwd = dot3(cross3(n, P3{0, 1, 0}), into) > 0;
    const int oe = add("ORIENTED_EDGE('',*,*," + ref(e) + (fwd ? ",.T.)" : ",.F.)")), loop = add("EDGE_LOOP('',(" + ref(oe) + "))");
    return ref(add(std::string(outer ? "FACE_OUTER_BOUND" : "FACE_BOUND") + "(''," + ref(loop) + ",.T.)"));
  }
  int face(const std::string& bounds, int surf, bool same) { return add("ADVANCED_FACE('',(" + bounds + ")," + ref(surf) + (same ? ",.T.)" : ",.F.)")); }
  int plane(const P3& o3, const P3& n) { return add("PLANE(''," + ref(axis(o3, n)) + ")"); }
  // the body: circles (centre, radius, height) as the columns of a rational B-spline surface, degree 2 round and (number of circles - 1) along; its own normal points out
  int body(const std::vector<std::array<double, 4>>& rings) {
    std::string cps, ws; const size_t m = rings.size();
    for (int i = 0; i < 9; ++i) { cps += std::string(i ? ",(" : "("); ws += std::string(i ? ",(" : "(");
      for (size_t j = 0; j < m; ++j) { cps += (j ? "," : "") + ref(pt(P3{rings[j][0] + rings[j][2] * CX[i], rings[j][1] + rings[j][2] * CY[i], rings[j][3]})); ws += (j ? "," : "") + num(i % 2 ? std::sqrt(0.5) : 1.0); }
      cps += ")"; ws += ")"; }
    const std::string mm = std::to_string(m);
    return add("(BOUNDED_SURFACE() B_SPLINE_SURFACE(2," + std::to_string(m - 1) + ",(" + cps + "),.UNSPECIFIED.,.F.,.F.,.F.) B_SPLINE_SURFACE_WITH_KNOTS((3,2,2,2,3),(" + mm + "," + mm + "),(0.,1.,2.,3.,4.),(0.,1.),.UNSPECIFIED.) GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE((" + ws + ")) REPRESENTATION_ITEM('') SURFACE())");
  }
  std::string finish(const std::vector<int>& faces) {
    std::string fl; for (size_t i = 0; i < faces.size(); ++i) fl += (i ? "," : "") + ref(faces[i]);
    add("MANIFOLD_SOLID_BREP('part'," + ref(add("CLOSED_SHELL('',(" + fl + "))")) + ")");
    return out + "ENDSEC;\nEND-ISO-10303-21;\n";
  }
};

// A bottle. The body from z = 0 (a circle of radius r round the z axis) to z = L (a circle of radius r2 round (sx, sy)):
// straight in between (degree 1), or leaving z = 0 along z (degree 2: it touches the neck's cylinder all round).
// The neck below, from z = 0 down to z = -H: a cylinder, or a cone that narrows to the radius r3; under it, when
// H2 > 0, a second band: a cylinder of the radius the first band ends with, down to z = -H - H2.
struct Bottle {
  double r = 1, r2 = 0.7, sx = 0.35, sy = 0.2, L = 2, H = 1.2, r3 = 0, H2 = 0; bool smooth = true;
  bool twoBodies = false;  // the neck between two bodies: the second one the first, mirrored, below the neck
  // what a file can have wrong
  double neckInFile = 1;   // the radius the file states for the neck's surface, as a part of the right one
  double bodyAtNeck = 1;   // the body's first circle, as a part of the neck's
  double planeDrop = 0;    // the bottom plane lower than the neck's lower circle
  bool neckInside = false; // the neck goes UP from z = 0, inside the body, to z = H (the body must cross it: sx, sy)
};
static double ringsVolume(double r, const Bottle& b) {  // a body that starts with the radius r: pi L times the integral of rho(v)^2 over 0..1
  const double d = b.r2 - r;
  return b.smooth ? PI * b.L * (r * r + 2 * r * d / 3 + d * d / 5) : PI * b.L * (r * r + r * b.r2 + b.r2 * b.r2) / 3;
}
static double bottleVolume(const Bottle& b) {
  const double r = b.r * b.bodyAtNeck, e = b.r3 > 0 ? r * b.r3 / b.r : r;  // (the bands are made from the body's own circle)
  return ringsVolume(r, b) + (b.twoBodies ? ringsVolume(e, b) : 0) + PI * b.H * (r * r + r * e + e * e) / 3 + PI * b.H2 * e * e;
}
static std::string writeBottle(const Bottle& b, const Placing& P = Placing()) {
  StepFile F(P); std::vector<int> faces; const double rb = b.r * b.bodyAtNeck, e = b.r3 > 0 ? b.r3 : b.r, zn = b.neckInside ? b.H : -b.H, dir = b.neckInside ? 1 : -1;
  auto rings = [&](double sgn, double z0, double r0) { std::vector<std::array<double, 4>> g; g.push_back({0, 0, r0, z0}); if (b.smooth) g.push_back({0, 0, r0, z0 + sgn * b.L / 2}); g.push_back({b.sx, b.sy, b.r2, z0 + sgn * b.L}); return g; };
  const int eJ = F.circleEdge(P3{0, 0, 0}, P3{b.r, 0, 0}), eN = F.circleEdge(P3{0, 0, zn}, P3{e, 0, zn}), eT = F.circleEdge(P3{b.sx, b.sy, b.L}, P3{b.sx + b.r2, b.sy, b.L});
  const P3 out{1, 0, 0}, up{0, 0, 1}, down{0, 0, -1}, in{-1, 0, 0};
  faces.push_back(F.face(F.bound(eJ, out, up, true) + "," + F.bound(eT, out, down, false), F.body(rings(1, 0, rb)), true));
  faces.push_back(F.face(F.bound(eT, up, in, true), F.plane(P3{b.sx, b.sy, b.L}, up), true));
  // the neck: CYLINDRICAL_SURFACE(position, radius); CONICAL_SURFACE(position, radius there, half angle), the radius growing along the axis
  { const int surf = b.r3 > 0 ? F.add("CONICAL_SURFACE(''," + StepFile::ref(F.axis(P3{0, 0, zn}, P3{0, 0, -dir})) + "," + StepFile::num(P.s * e * b.neckInFile) + "," + StepFile::num(std::atan((b.r - e) / b.H)) + ")")
                              : F.add("CYLINDRICAL_SURFACE(''," + StepFile::ref(F.axis(P3{0, 0, 0}, up)) + "," + StepFile::num(P.s * b.r * b.neckInFile) + ")");
    faces.push_back(F.face(F.bound(eJ, out, P3{0, 0, dir}, true) + "," + F.bound(eN, out, P3{0, 0, -dir}, false), surf, true)); }
  int eEnd = eN; double zEnd = zn;
  if (b.H2 > 0) {  // the second band
    zEnd = zn + dir * b.H2; eEnd = F.circleEdge(P3{0, 0, zEnd}, P3{e, 0, zEnd});
    faces.push_back(F.face(F.bound(eN, out, P3{0, 0, dir}, true) + "," + F.bound(eEnd, out, P3{0, 0, -dir}, false), F.add("CYLINDRICAL_SURFACE(''," + StepFile::ref(F.axis(P3{0, 0, 0}, up)) + "," + StepFile::num(P.s * e) + ")"), true));
  }
  if (b.twoBodies) {  // the second body, below: the first one mirrored in the plane half way down the neck
    const int eB = F.circleEdge(P3{b.sx, b.sy, zEnd - b.L}, P3{b.sx + b.r2, b.sy, zEnd - b.L});
    faces.push_back(F.face(F.bound(eEnd, out, down, true) + "," + F.bound(eB, out, up, false), F.body(rings(-1, zEnd, e * b.bodyAtNeck)), false));
    faces.push_back(F.face(F.bound(eB, down, in, true), F.plane(P3{b.sx, b.sy, zEnd - b.L}, down), true));
  } else faces.push_back(F.face(F.bound(eEnd, P3{0, 0, dir}, in, true), F.plane(P3{0, 0, zEnd + dir * b.planeDrop}, P3{0, 0, dir}), true));
  return F.finish(faces);
}

// the one solid of the text through the welding reader alone; < 0: refused (why says it)
static double readWelded(const std::string& txt, double tol, std::string& why, MixedSolid* keep = nullptr) {
  std::vector<LooseBrep> bs; try { bs = readStep(txt); } catch (const BoolError& e) { why = std::string("readStep: ") + e.what(); return -1; }
  if (bs.size() != 1) { why = "not one solid in the file"; return -1; }
  NurbsSolid ns; if (!steptrim_detail::weldedSolidOfBrep(bs[0], tol, ns, why)) return -1;
  const NTopo t = analyze(ns); if (!t.closed || !t.oriented || t.S != 1 || t.genus != 0) { why = "read, but not one closed shell without a handle"; return -2; }
  if (keep) *keep = toMixed(ns); return volume(ns);
}

// ---------------------------------------------------------------- 1. known solutions
static void testKnown() {
  std::printf("[bottles: whole free-form bodies and whole bands of cylinders and cones, welded - known volumes]\n");
  double worst = 0; int read = 0, files = 0;
  auto one = [&](const char* what, const Bottle& b, const Placing& P, double tol) {
    std::string why; ++files; const double want = bottleVolume(b) * P.s * P.s * P.s, v = readWelded(writeBottle(b, P), tol, why); CHECK(v > 0);
    if (!(v > 0)) { std::printf("    %s: %s\n", what, why.substr(0, 300).c_str()); return; }
    ++read; worst = std::max(worst, std::fabs(v - want) / want); CHECK(relNear(v, want, 1e-9)); if (!relNear(v, want, 1e-9)) std::printf("    %s: %.3e from the formula\n", what, std::fabs(v - want) / want);
  };
  { Bottle b; one("a cylinder neck that the body leaves smoothly", b, Placing(), 1e-6); one("... turned", b, turned(1), 1e-6); one("... in millimetres, turned", b, turned(3, 0.001), 1e-9); }
  { Bottle b; b.smooth = false; one("a cylinder neck under a body with a crease between them", b, Placing(), 1e-6); one("... turned, in inches", b, turned(2, 0.0254), 2.54e-8); }
  { Bottle b; b.r3 = 0.6; one("a cone neck", b, Placing(), 1e-6); one("... turned", b, turned(3), 1e-6); }
  { Bottle b; b.r3 = 0.75; b.H2 = 0.8; one("a cone and then a cylinder (a band that only a band leads to)", b, turned(1), 1e-6); }
  { Bottle b; b.twoBodies = true; one("a cylinder between two bodies (both its rows given)", b, Placing(), 1e-6); one("... turned", b, turned(1), 1e-6); }
  { Bottle b; b.twoBodies = true; b.r3 = 0.8; b.H2 = 0.5; b.smooth = false; one("a cone and a cylinder between two bodies", b, turned(2), 1e-6); }
  // the degenerate member: a body round the axis - a solid of revolution. The reader of solids of revolution takes it first (the chain of readers, unchanged); this reader agrees with it
  { Bottle b; b.sx = b.sy = 0; const std::string txt = writeBottle(b); std::string why, w; const double v = readWelded(txt, 1e-6, why); MixedSolid m;
    const bool rev = revolvedSolidOfBrep(readStep(txt)[0], 1e-6, m, w); CHECK(v > 0 && relNear(v, bottleVolume(b), 1e-9)); CHECK(!rev || relNear(volume(m), v, 1e-9));
    std::printf("  a bottle round its axis: the reader of solids of revolution %s; welded, the formula to %.1e\n", rev ? "reads it too, the same volume" : "refuses it", std::fabs(v - bottleVolume(b)) / bottleVolume(b)); }
  // through the whole chain of readers (the older ways first: they must refuse, and this one read)
  { Bottle b; std::string why; MixedSolid m; const bool ok = trimmedSolidOfBrep(readStep(writeBottle(b, turned(1)))[0], 1e-6, m, why);
    CHECK(ok && steptrim_detail::weldedLast() && relNear(volume(m), bottleVolume(b), 1e-9) && analyze(m).closed);
    std::printf("  through trimmedSolidOfBrep: %s\n", ok ? (steptrim_detail::weldedLast() ? "the older ways refuse, the welded solid is read" : "read by an older way") : why.substr(0, 400).c_str()); }
  std::printf("  %d of %d files read: the formulas to %.1e\n", read, files, worst);
}

// ---------------------------------------------------------------- 2. files that must be refused (and files within the tolerance that must be read)
static void testRefused() {
  std::printf("[files that are not what they say, and kinds this reader does not take]\n");
  int refused = 0, read = 0;
  auto mustRefuse = [&](const char* what, const Bottle& b, const char* reason) { std::string why; const double v = readWelded(writeBottle(b), 1e-6, why); CHECK(v < 0 && why.find(reason) != std::string::npos); if (v < 0 && why.find(reason) != std::string::npos) ++refused; else std::printf("    %s: %s\n", what, v > 0 ? "read" : why.substr(0, 300).c_str()); };
  auto mustRead = [&](const char* what, const Bottle& b) { std::string why; const double v = readWelded(writeBottle(b), 1e-6, why); CHECK(v > 0 && relNear(v, bottleVolume(b), 1e-9)); if (v > 0) ++read; else std::printf("    %s: %s\n", what, why.substr(0, 300).c_str()); };
  { Bottle b; b.neckInFile = 1.03; mustRefuse("the file's cylinder 3% wider than the circle the body ends in", b, "further than the tolerance from the file's cylinder or cone"); }
  { Bottle b; b.r3 = 0.6; b.neckInFile = 0.95; mustRefuse("the file's cone 5% narrower than its circles", b, "further than the tolerance from the file's cylinder or cone"); }
  { Bottle b; b.bodyAtNeck = 1.0002; mustRefuse("the seam off by more than the tolerance: the body's end circle 0.02% larger than the edge", b, "ends away from the surface's corners"); }
  { Bottle b; b.planeDrop = 0.1; mustRefuse("a shell that does not close: the bottom plane 0.1 below the neck's circle", b, "is no planar face of the file"); }
  { Bottle b; b.neckInside = true; b.r2 = 1; b.sx = 0.6 * std::cos(PI / 6); b.sy = 0.6 * std::sin(PI / 6); b.H = 1.6; b.smooth = false; mustRefuse("a solid that crosses itself: the neck goes up inside a body that leans across it", b, "cross"); }
  // within the tolerance: read, and the solid is the body's own circle carried on (the judge knows that)
  { Bottle b; b.bodyAtNeck = 1 + 5e-7; mustRead("the body's end circle 5e-7 larger than the edge", b); }
  { Bottle b; b.neckInFile = 1 + 5e-7; mustRead("the file's cylinder 5e-7 wider", b); }
  // not this kind: refused at once, before anything is made
  { Bottle b; b.neckInside = true; b.r2 = 1.6; b.H = 1.2; std::string why; const double v = readWelded(writeBottle(b), 1e-6, why); CHECK(v > 0 || v == -1);  // (a neck inside a body that widens: a bell - no crossing; read, or refused, never a wrong solid)
    if (v > 0) { const double want = ringsVolume(b.r, b) - PI * b.H * b.r * b.r; CHECK(relNear(v, want, 1e-9)); std::printf("  a bell (the neck inside a body that widens, no crossing): read, the formula to %.1e\n", std::fabs(v - want) / want); }
    else std::printf("  a bell: refused (%s)\n", why.substr(0, 120).c_str()); }
  std::printf("  %d refused with their reasons, %d read\n", refused, read);
}

// ---------------------------------------------------------------- 3. bottles at random, against the formulas; and as operands
static void testRandom() {
  std::printf("[bottles at random]\n");
  std::mt19937 rng(20261208); std::uniform_real_distribution<double> un(-1, 1);
  int read = 0, files = 0, ops = 0; double worst = 0, worstId = 0, worstCut = 0;
  auto operand = [&](const MixedSolid& A, double v, double s, const Placing& P) {
    // a box over a part of the solid, and a plane: union + intersection = solid + box, difference + intersection = solid, the two parts of a cut = solid
    try {
      const P3 c{P.t[0] / s, P.t[1] / s, P.t[2] / s};
      const MixedSolid B = toMixed(makeBox(Q::fromDouble((c[0] - 0.31) * s), Q::fromDouble((c[1] - 0.43) * s), Q::fromDouble((c[2] - 0.57) * s), Q::fromDouble((c[0] + 2.52) * s), Q::fromDouble((c[1] + 2.9) * s), Q::fromDouble((c[2] + 3.3) * s)));
      const double vb = volume(B), vu = volume(boolean(A, B, Op::Union)), vi = volume(boolean(A, B, Op::Intersection)), vd = volume(boolean(A, B, Op::Difference));
      const double id = std::max(std::fabs(vu + vi - v - vb) / (v + vb), std::fabs(vd + vi - v) / v); worstId = std::max(worstId, id); CHECK(vi > 0 && vd > 0 && id < 1e-8);
      const SolidSplit sp = splitByPlane(A, Plane{V3(q(3), q(1), q(2)), Q::fromDouble((3 * c[0] + c[1] + 2 * c[2] + 0.37) * s)});
      const double cut = std::fabs(volume(sp.below) + volume(sp.above) - v) / v; worstCut = std::max(worstCut, cut); CHECK(analyze(sp.below).closed && analyze(sp.above).closed && volume(sp.below) > 0 && volume(sp.above) > 0 && cut < 1e-8);
      ++ops;
    } catch (const BoolError& e) { std::printf("    as an operand: %s\n", e.what()); CHECK(false); }
  };
  for (int it = 0; it < 12; ++it) {
    Bottle b; b.r = 1 + 0.2 * un(rng); b.r2 = b.r * (0.75 + 0.2 * un(rng)); b.sx = 0.4 * un(rng); b.sy = 0.4 * un(rng); b.L = 2 + 0.5 * un(rng); b.H = 1.2 + 0.4 * un(rng);
    b.smooth = it % 2 == 0; if (it % 3 == 1) b.r3 = b.r * (0.7 + 0.15 * un(rng)); if (it % 4 == 3) b.H2 = 0.6 + 0.2 * un(rng); b.twoBodies = it % 5 == 4;
    const double s = it % 3 == 2 ? 0.001 : 1; const Placing P = turned(it % 4, s); std::string why; MixedSolid A; ++files;
    const double want = bottleVolume(b) * s * s * s, v = readWelded(writeBottle(b, P), 1e-6 * s, why, &A); CHECK(v > 0);
    if (!(v > 0)) { std::printf("    bottle %d: %s\n", it, why.substr(0, 300).c_str()); continue; }
    ++read; worst = std::max(worst, std::fabs(v - want) / want); CHECK(relNear(v, want, s < 1 ? 2e-8 : 1e-9));  // (in millimetres the reader rounds a file's numbers to 1e-12 absolute, 1e-9 of the size: measured 2.8e-10 .. 1.4e-9, against 2e-13 .. 2e-12 in metres)
    if (it < 3) operand(A, v, s, P);
  }
  std::printf("  %d of %d read: the formulas to %.1e. %d as operands (a box, a plane): the identities to %.1e, the parts of a cut add up to %.1e\n", read, files, worst, ops, worstId, worstCut);
}

int main() {
  std::setvbuf(stdout, nullptr, _IONBF, 0);
  testKnown();
  testRefused();
  testRandom();
  std::printf("\n%d checks, %d failed\n", g_checks, g_fail);
  return g_fail ? 1 : 0;
}
