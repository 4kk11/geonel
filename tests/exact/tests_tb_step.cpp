// tests_tb_step.cpp — solids of STEP files read directly as B-reps of trimmed faces (step_tb.hpp: tbSolidOfBrep).
// Two sources of files: (a) solids of the kernel written by writeStep (step.hpp), and (b) files written here by hand,
// the way other systems write them (seams, ellipses in either order of their half axes, edges against their curves,
// whole spheres with a point as their only bound, B-spline surfaces and curves, cones to their tip, voids).
// Judged by (1) closed formulas and the kernel's own volume(); (2) cuts by planes (tbCut) against closed formulas and
// against the kernel's exact Boolean with a half-space (splitByPlane) - another implementation altogether; (3) the
// same file in other places (turned by rational and by irrational rotations, moved, in other units of length, the
// angle of a cone in degrees); (4) files that must be refused: an edge away from its surfaces by more than the
// tolerance, the half axes of an ellipse the wrong way round, a loop that does not close, a missing face, a face or
// all faces looking the wrong way, a void looking outward; (5) random solids in random places cut by random planes.
#include "geonel/exact/step_tb.hpp"
#include "geonel/exact/generic.hpp"
#include <chrono>
#include <cstdio>
#include <functional>
#include <random>
using namespace geonel::exact;
#ifndef RANDOM_N
#define RANDOM_N 8  // how many random solids (`make test-fast` and `make sanitize` give a smaller number)
#endif

static int g_fail = 0, g_checks = 0;
#define CHECK(cond) do { ++g_checks; if (!(cond)) { ++g_fail; std::printf("  FAIL %s:%d  %s\n", __FILE__, __LINE__, #cond); } } while (0)
// (2026-12-20) the referee by points (tb_judge.hpp) where a cut or an operation is judged by nothing but sums of the kernel's own volumes
#include "tb_judge.hpp"
static geonel::exact::TbJudgeSuite g_pts;
static Q q(long long a, long long b = 1) { return Q(BigInt(a), BigInt(b)); }
static const double PI = std::acos(-1.0);
static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
typedef std::array<double, 3> P3;
static P3 add3(const P3& a, const P3& b) { return P3{a[0] + b[0], a[1] + b[1], a[2] + b[2]}; }
static P3 sub3(const P3& a, const P3& b) { return P3{a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
static P3 mul3(const P3& a, double s) { return P3{a[0] * s, a[1] * s, a[2] * s}; }
static double dotP(const P3& a, const P3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
static P3 crossP(const P3& a, const P3& b) { return P3{a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]}; }
static double lenP(const P3& a) { return std::sqrt(dotP(a, a)); }
static bool relNear(double a, double b, double eps) { return std::fabs(a - b) <= eps * std::max(std::fabs(a), std::fabs(b)); }
static double g_worst = 0, g_worstCut = 0, g_worstSum = 0;  // the largest relative differences seen (printed at the end)
static int g_cuts = 0, g_cutsRefused = 0, g_specialCuts = 0, g_specialRefused = 0;

// ---------------------------------------------------------------- where a file is put
struct Placing { double R[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}, t[3] = {0, 0, 0}, s = 1; };
static Placing turnedBy(double w, double x, double y, double z, double tx, double ty, double tz, double s) {  // the rotation of a quaternion
  Placing P; const double N = w * w + x * x + y * y + z * z;
  const double R[3][3] = {{w * w + x * x - y * y - z * z, 2 * (x * y - w * z), 2 * (x * z + w * y)}, {2 * (x * y + w * z), w * w - x * x + y * y - z * z, 2 * (y * z - w * x)}, {2 * (x * z - w * y), 2 * (y * z + w * x), w * w - x * x - y * y + z * z}};
  for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) P.R[i][j] = R[i][j] / N;
  P.t[0] = tx; P.t[1] = ty; P.t[2] = tz; P.s = s; return P;
}
static Placing placing(int which) {
  switch (which) {
    case 1: return turnedBy(2, 1, 1, 1, 7.25, -3.5, 11, 1);                                    // a rational rotation, moved
    case 2: return turnedBy(std::cos(0.35), std::sin(0.35) / std::sqrt(14.0), 2 * std::sin(0.35) / std::sqrt(14.0), 3 * std::sin(0.35) / std::sqrt(14.0), std::sqrt(2.0), -PI, std::exp(1.0), 1);  // by 0.7 radians about (1, 2, 3)
    case 3: return turnedBy(3, 0, 1, 0, 1500, -200, 40, 1000);                                 // a thousand times as large
    case 4: return turnedBy(std::cos(1.1), 0.6 * std::sin(1.1), 0, 0.8 * std::sin(1.1), 0.003, 0.0007, -0.0019, 0.001);  // a thousandth, turned by 2.2 radians
    default: return Placing();
  }
}
static P3 pointAt(const Placing& P, const P3& x) { P3 y; for (int k = 0; k < 3; ++k) y[(size_t)k] = P.s * (P.R[k][0] * x[0] + P.R[k][1] * x[1] + P.R[k][2] * x[2]) + P.t[k]; return y; }
static P3 dirAt(const Placing& P, const P3& x) { P3 y; for (int k = 0; k < 3; ++k) y[(size_t)k] = P.R[k][0] * x[0] + P.R[k][1] * x[1] + P.R[k][2] * x[2]; return y; }
static std::string num(double v) { char buf[64]; std::snprintf(buf, sizeof buf, "%.17g", v); std::string s = buf; if (s.find_first_of(".eEn") == std::string::npos) s += "."; else if (s.find('.') == std::string::npos) { const size_t e = s.find_first_of("eE"); if (e != std::string::npos) s.insert(e, "."); } return s; }
// The text of a STEP file with every point, direction and length put elsewhere (the entities the files of this suite
// hold: points and directions of three numbers; the radii of circles, cylinders, spheres, cones and tori; the half
// axes of ellipses and hyperbolas; the focal distance of a parabola).
static std::string placeStep(const std::string& text, const Placing& P) {
  std::string out; size_t i = 0;
  auto split = [](const std::string& s) { std::vector<std::string> v; std::string cur; for (char c : s) { if (c == ',') { v.push_back(cur); cur.clear(); } else cur += c; } v.push_back(cur); return v; };
  while (i < text.size()) {
    size_t j = text.find('\n', i); if (j == std::string::npos) j = text.size(); std::string ln = text.substr(i, j - i); i = j + 1;
    const size_t eq = ln.find('='), op = ln.find('(');
    if (!ln.empty() && ln[0] == '#' && eq != std::string::npos && op != std::string::npos && op > eq + 1) {
      const std::string type = ln.substr(eq + 1, op - eq - 1);
      if (type == "CARTESIAN_POINT" || type == "DIRECTION") {
        const size_t a = ln.find('(', op + 1), b = a == std::string::npos ? a : ln.find(')', a);
        if (b != std::string::npos) { const std::vector<std::string> v = split(ln.substr(a + 1, b - a - 1));
          if (v.size() == 3) { const P3 x{std::atof(v[0].c_str()), std::atof(v[1].c_str()), std::atof(v[2].c_str())}, y = type == "DIRECTION" ? dirAt(P, x) : pointAt(P, x); ln = ln.substr(0, a + 1) + num(y[0]) + "," + num(y[1]) + "," + num(y[2]) + ln.substr(b); } }
      } else {
        const int n = type == "CIRCLE" || type == "CYLINDRICAL_SURFACE" || type == "SPHERICAL_SURFACE" || type == "CONICAL_SURFACE" || type == "PARABOLA" ? 1 : type == "ELLIPSE" || type == "TOROIDAL_SURFACE" || type == "HYPERBOLA" ? 2 : 0;
        const size_t cl = ln.rfind(')');
        if (n > 0 && cl != std::string::npos && cl > op) { std::vector<std::string> v = split(ln.substr(op + 1, cl - op - 1));
          if ((int)v.size() >= 2 + n) { for (int k = 0; k < n; ++k) v[(size_t)(2 + k)] = num(P.s * std::atof(v[(size_t)(2 + k)].c_str())); std::string a; for (size_t k = 0; k < v.size(); ++k) a += (k ? "," : "") + v[k]; ln = ln.substr(0, op + 1) + a + ln.substr(cl); } }
      }
    }
    out += ln + "\n";
  }
  return out;
}

// ---------------------------------------------------------------- reading
struct Got { bool ok = false; TbSolid T; std::string why; double tol = 0, diag = 0; };
static Got readTb(const std::string& text, double rel = 1e-5, size_t k = 0) {
  Got g; std::vector<LooseBrep> bs;
  try {
    bs = readStep(text); if (k >= bs.size()) { g.why = "no such solid in the file"; return g; }
    double lo[3], hi[3]; if (!tbBoxOfBrep(bs[k], lo, hi)) { g.why = "nothing to measure"; return g; }
    g.diag = std::sqrt((hi[0] - lo[0]) * (hi[0] - lo[0]) + (hi[1] - lo[1]) * (hi[1] - lo[1]) + (hi[2] - lo[2]) * (hi[2] - lo[2])); g.tol = rel * g.diag;
    g.ok = tbSolidOfBrep(bs[k], g.tol, g.T, g.why);
  } catch (const BoolError& e) { g.ok = false; g.why = std::string("THROWN (") + e.stage + "): " + e.what(); }
  return g;
}
// the plane n . x = d in the file's own place; below: the volume where n . x < d (negative: not known here - the sum
// is judged). special: a plane of a special kind for this solid (through its axis, its centre, a seam): tbCut may
// refuse it - but a result must be the right one. strict: a refusal is a failure (else it is counted, and the count
// judged at the end).
struct Cut { P3 n; double d, below; bool special = false, strict = true; };
// reads the file in the place P; the volume; the cuts
static bool judge(const std::string& name, const std::string& text0, const Placing& P, double vol0, const std::vector<Cut>& cuts, size_t faces = 0, double eps = 1e-8) {
  const double s3 = P.s * P.s * P.s, t0 = now(); const Got g = readTb(placeStep(text0, P));
  CHECK(g.ok); if (!g.ok) { std::printf("    %s: not read: %s\n", name.c_str(), g.why.substr(0, 300).c_str()); return false; }
  const TbVolume v = tbVolume(g.T); const double want = vol0 * s3;
  CHECK(relNear(v.mean(), want, eps) && v.spread() <= eps * want); g_worst = std::max(g_worst, std::fabs(v.mean() - want) / want);
  if (!relNear(v.mean(), want, eps)) std::printf("    %s: volume %.15g, wanted %.15g (spread %.3g)\n", name.c_str(), v.mean(), want, v.spread());
  if (faces) { CHECK(tbCounts(g.T).faces == faces); if (tbCounts(g.T).faces != faces) std::printf("    %s: %zu faces, wanted %zu\n", name.c_str(), tbCounts(g.T).faces, faces); }
  for (const Cut& c : cuts) {
    const P3 n = dirAt(P, c.n); const double d = P.s * c.d + n[0] * P.t[0] + n[1] * P.t[1] + n[2] * P.t[2];
    try {
      const std::array<TbSolid, 2> parts = tbCut(g.T, V3(Q::fromDouble(n[0]), Q::fromDouble(n[1]), Q::fromDouble(n[2])), Q::fromDouble(d));
      const double below = parts[0].faces.empty() ? 0 : tbVolume(parts[0]).mean(), above = parts[1].faces.empty() ? 0 : tbVolume(parts[1]).mean();
      CHECK(relNear(below + above, want, 1e-7)); g_worstSum = std::max(g_worstSum, std::fabs(below + above - want) / want);
      if (c.below >= 0) { CHECK(std::fabs(below - c.below * s3) <= 1e-7 * want); g_worstCut = std::max(g_worstCut, std::fabs(below - c.below * s3) / want);
        if (!(std::fabs(below - c.below * s3) <= 1e-7 * want)) std::printf("    %s: below the plane %.15g, wanted %.15g\n", name.c_str(), below, c.below * s3); }
      else CHECK(g_pts.cut(g.T, V3(Q::fromDouble(n[0]), Q::fromDouble(n[1]), Q::fromDouble(n[2])), Q::fromDouble(d), parts, name.c_str(), 3, 6));  // (no formula for this cut: points)
      ++(c.special ? g_specialCuts : g_cuts);
    } catch (const BoolError& e) {
      if (std::string(e.stage) == "internal") CHECK(false);
      if (c.special) { ++g_specialCuts; ++g_specialRefused; } else { ++g_cuts; ++g_cutsRefused; if (c.strict) CHECK(false); }
      if (!c.special) std::printf("    %s: the cut (%g, %g, %g) . x = %g: %s\n", name.c_str(), c.n[0], c.n[1], c.n[2], c.d, std::string(e.what()).substr(0, 300).c_str()); }
  }
  (void)t0; return true;
}
// in every place; the cuts in the file's own place and in one other
static void everywhere(const std::string& name, const std::string& text, double vol, const std::vector<Cut>& cuts, size_t faces = 0, int cutsAlsoIn = 1, int places = 5) {
  const double t0 = now(); int read = 0;
  for (int w = 0; w < places; ++w) if (judge(name + " (place " + std::to_string(w) + ")", text, placing(w), vol, w == 0 || w == cutsAlsoIn ? cuts : std::vector<Cut>(), faces)) ++read;
  std::printf("  %-58s read in %d of %d places, %zu cuts in 2 of them  (%.1f s)\n", name.c_str(), read, places, cuts.size(), now() - t0); std::fflush(stdout);
}
static void refused(const std::string& name, const std::string& text, const char* mustSay = nullptr) {
  const Got g = readTb(text); CHECK(!g.ok); CHECK(g.why.find("THROWN") == std::string::npos);
  if (mustSay) { CHECK(g.why.find(mustSay) != std::string::npos); }
  std::printf("  %-44s %s%s\n", name.c_str(), g.ok ? "READ (it must not be)" : "refused: ", g.ok ? "" : g.why.substr(0, 150).c_str()); std::fflush(stdout);
}

// ---------------------------------------------------------------- files written by hand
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
static Sf::Loop back(const Sf::Loop& l) { Sf::Loop r; for (size_t i = l.size(); i-- > 0;) r.push_back({l[i].first, !l[i].second}); return r; }
static Sf::Loop join(Sf::Loop a, const Sf::Loop& b) { a.insert(a.end(), b.begin(), b.end()); return a; }
// the area of the part of a disc of radius r with x < c
static double discBelow(double r, double c) { return r * r * (PI - std::acos(c / r)) + c * std::sqrt(r * r - c * c); }

enum Defect { NONE, OFF_SMALL, OFF_LARGE, SWAP_AXES, OPEN_LOOP, MISSING_FACE, FLIP_ONE, FLIP_ALL };
struct CylOpt {
  double k = 0;             // the top is the plane z = h + k x (k = 0: a circle; else an ELLIPSE)
  bool minorFirst = false;  // the ELLIPSE with its smaller half axis first (its first direction along y)
  bool against = false;     // the top edge runs against its curve (EDGE_CURVE ... .F.)
  bool split = false;       // the top edge in two halves (two vertices)
  bool seam = true;         // a seam edge on the cylinder (else its face has two bounds)
  Defect bad = NONE;
};
// the cylinder x^2 + y^2 <= r^2 between z = 0 and the plane z = h + k x: its volume is pi r^2 h
static std::string cylinderFile(double r, double h, const CylOpt& o = CylOpt()) {
  Sf F; F.flipAll = o.bad == FLIP_ALL; const double k = o.k, f = o.bad == OFF_SMALL ? 1 + 1e-6 : o.bad == OFF_LARGE ? 1 + 1e-4 : 1;
  const P3 A{r, 0, 0}, B{r, 0, h + k * r}, B2{-r, 0, h - k * r}, top{0, 0, h}, nTop{-k, 0, 1};
  const int vA = F.vertex(A), vB = F.vertex(B), e0 = F.edge(vA, vA, F.circle(P3{0, 0, 0}, P3{0, 0, 1}, P3{1, 0, 0}, r));
  int cTop;
  if (k == 0) cTop = F.circle(top, nTop, P3{1, 0, 0}, r * f);
  else { double ra = r * std::sqrt(1 + k * k) * f, rb = r * f; if (o.bad == SWAP_AXES) std::swap(ra, rb);
    cTop = o.minorFirst ? F.ellipse(top, nTop, P3{0, 1, 0}, rb, ra) : F.ellipse(top, nTop, P3{1, 0, k}, ra, rb); }
  Sf::Loop round;  // the top edge(s), counter-clockwise seen from above
  if (!o.split) round.push_back({o.against ? F.edge(vB, vB, cTop, false) : F.edge(vB, vB, cTop), !o.against});
  else { const int vB2 = F.vertex(B2);
    if (!o.against) { round.push_back({F.edge(vB, vB2, cTop), true}); round.push_back({F.edge(vB2, vB, cTop), true}); }
    else { round.push_back({F.edge(vB2, vB, cTop, false), false}); round.push_back({F.edge(vB, vB2, cTop, false), false}); } }
  const int cyl = F.cylinder(P3{0, 0, -1}, P3{0, 0, 1}, r); std::vector<int> faces;
  if (o.seam) { const int eS = F.edge(vA, vB, F.line(A, B)); Sf::Loop l{{e0, true}, {eS, true}}; if (o.bad != OPEN_LOOP) l = join(l, back(round)); l.push_back({eS, false}); faces.push_back(F.face(cyl, true, {l})); }
  else faces.push_back(F.face(cyl, true, {back(round), {{e0, true}}}));
  faces.push_back(F.face(F.plane(P3{0, 0, 0}, P3{0, 0, -1}), true, {{{e0, false}}}));
  if (o.bad != MISSING_FACE) faces.push_back(F.face(F.plane(top, nTop), o.bad != FLIP_ONE, {round}));
  return F.solid(faces);
}
static std::vector<Cut> cylinderCuts(double r, double h, double k) {
  const double c = 0.3 * r;  // below x = c: the integral of h + k x over the part of the disc
  return {{P3{1, 0, 0}, c, h * discBelow(r, c) - k * (2.0 / 3) * std::pow(r * r - c * c, 1.5)}, {P3{1, 2, 3}, 3 * 0.4 * h, -1}};
}
// the frustum of the cone of half angle atan(t) between the circles of radius r0 (z = 0) and r0 + h t (z = h); pointed:
// the cone from its tip (below) to the circle of radius r0
static std::string coneFile(double r0, double t, double h, bool pointed, bool inDegrees) {
  Sf F; const double ang = std::atan(t); if (inDegrees) F.degrees();
  const int cone = F.cone(P3{0, 0, 0}, P3{0, 0, 1}, r0, inDegrees ? ang * 180 / PI : ang);
  const P3 A{r0, 0, 0}; const int vA = F.vertex(A), e0 = F.edge(vA, vA, F.circle(P3{0, 0, 0}, P3{0, 0, 1}, P3{1, 0, 0}, r0));
  if (pointed) { const P3 T{0, 0, -r0 / t}; const int vT = F.vertex(T), eS = F.edge(vT, vA, F.line(T, A));
    return F.solid({F.face(cone, true, {{{eS, true}, {e0, false}, {eS, false}}}), F.face(F.plane(P3{0, 0, 0}, P3{0, 0, 1}), true, {{{e0, true}}})}); }
  const double r1 = r0 + h * t; const P3 B{r1, 0, h}; const int vB = F.vertex(B), e1 = F.edge(vB, vB, F.circle(P3{0, 0, h}, P3{0, 0, 1}, P3{1, 0, 0}, r1)), eS = F.edge(vA, vB, F.line(A, B));
  return F.solid({F.face(cone, true, {{{e0, true}, {eS, true}, {e1, false}, {eS, false}}}), F.face(F.plane(P3{0, 0, 0}, P3{0, 0, -1}), true, {{{e0, false}}}), F.face(F.plane(P3{0, 0, h}, P3{0, 0, 1}), true, {{{e1, true}}})});
}
static double frustumVolume(double r0, double r1, double h) { return PI * h * (r0 * r0 + r0 * r1 + r1 * r1) / 3; }
// the part of the ball of radius R above z = c
static std::string capFile(double R, double c) {
  Sf F; const double rho = std::sqrt(R * R - c * c); const int v = F.vertex(P3{rho, 0, c}), e = F.edge(v, v, F.circle(P3{0, 0, c}, P3{0, 0, 1}, P3{1, 0, 0}, rho));
  return F.solid({F.face(F.sphere(P3{0, 0, 0}, R), true, {{{e, true}}}), F.face(F.plane(P3{0, 0, c}, P3{0, 0, -1}), true, {{{e, false}}})});
}
// a whole ball; a whole ring: one face, a point as its only bound
static std::string ballFile(double R, bool looksOut = true) { Sf F; return F.solid({F.wholeFace(F.sphere(P3{1, 2, 3}, R), looksOut, P3{1, 2, 3 + R})}); }
static std::string ringFile(double R, double r) { Sf F; return F.solid({F.wholeFace(F.torus(P3{1, 2, 3}, P3{0, 0, 1}, R, r), true, P3{1 + R + r, 2, 3})}); }
// the half x >= 0 of the cylinder of radius 1 between z = 0 and z = h (arcs of circles between two vertices)
static std::string halfCylinderFile(double h, bool against) {
  Sf F; const P3 a0{0, -1, 0}, a1{0, 1, 0}, b0{0, -1, h}, b1{0, 1, h}; const int va0 = F.vertex(a0), va1 = F.vertex(a1), vb0 = F.vertex(b0), vb1 = F.vertex(b1);
  const int c0 = F.circle(P3{0, 0, 0}, P3{0, 0, 1}, P3{1, 0, 0}, 1), c1 = F.circle(P3{0, 0, h}, P3{0, 0, 1}, P3{0, 1, 0}, 1);
  const Sf::Loop arc0{{F.edge(va0, va1, c0), true}}, arc1 = against ? Sf::Loop{{F.edge(vb1, vb0, c1, false), false}} : Sf::Loop{{F.edge(vb0, vb1, c1), true}};  // from y = -1 to y = 1 through x = 1
  const int up0 = F.edge(va0, vb0, F.line(a0, b0)), up1 = F.edge(va1, vb1, F.line(a1, b1)), l0 = F.edge(va0, va1, F.line(a0, a1)), l1 = F.edge(vb0, vb1, F.line(b0, b1));
  return F.solid({F.face(F.cylinder(P3{0, 0, 0}, P3{0, 0, 1}, 1), true, {join(join(join(arc0, {{up1, true}}), back(arc1)), {{up0, false}})}),
                  F.face(F.plane(P3{0, 0, 0}, P3{-1, 0, 0}), true, {{{up0, true}, {l1, true}, {up1, false}, {l0, false}}}),
                  F.face(F.plane(P3{0, 0, 0}, P3{0, 0, -1}), true, {join(back(arc0), {{l0, true}})}), F.face(F.plane(P3{0, 0, h}, P3{0, 0, 1}), true, {join(arc1, {{l1, false}})})});
}
// the block [-1, 1]^2 from z = 0 up to the paraboloid z = 2 - (x^2 + y^2) / 2 (a B-spline surface; its four edges
// with the sides are parabolas, written as B-spline curves of degree 2): the volume is 8 - 4/3
static std::string paraboloidBlockFile() {
  Sf F; const double X[4] = {-1, 1, 1, -1}, Y[4] = {-1, -1, 1, 1}; int vb[4], vt[4], eb[4], et[4], ev[4]; P3 b[4], t[4];
  for (int i = 0; i < 4; ++i) { b[i] = P3{X[i], Y[i], 0}; t[i] = P3{X[i], Y[i], 1}; vb[i] = F.vertex(b[i]); vt[i] = F.vertex(t[i]); }
  for (int i = 0; i < 4; ++i) { const int j = (i + 1) % 4; eb[i] = F.edge(vb[i], vb[j], F.line(b[i], b[j])); ev[i] = F.edge(vb[i], vt[i], F.line(b[i], t[i]));
    et[i] = F.edge(vt[i], vt[j], F.bezier({t[i], P3{(X[i] + X[j]) / 2, (Y[i] + Y[j]) / 2, 2}, t[j]})); }
  std::vector<int> faces{F.face(F.plane(P3{0, 0, 0}, P3{0, 0, -1}), true, {{{eb[3], false}, {eb[2], false}, {eb[1], false}, {eb[0], false}}}), F.face(F.paraboloid(2, -1), true, {{{et[0], true}, {et[1], true}, {et[2], true}, {et[3], true}}})};
  for (int i = 0; i < 4; ++i) { const int j = (i + 1) % 4; const P3 n{(X[i] + X[j]) / 2, (Y[i] + Y[j]) / 2, 0}; faces.push_back(F.face(F.plane(b[i], n), true, {{{eb[i], true}, {ev[j], true}, {et[i], false}, {ev[i], false}}})); }
  return F.solid(faces);
}
// a cylinder of radius 1 from z = 0 to z = 3 with a dome of a paraboloid at either end (B-spline surfaces, the lower
// one looking into the solid: its face says so): the volume is 3 pi + 2 pi / 4
static std::string capsuleFile() {
  Sf F; const P3 A{1, 0, 0}, B{1, 0, 3}; const int vA = F.vertex(A), vB = F.vertex(B);
  const int e0 = F.edge(vA, vA, F.circle(P3{0, 0, 0}, P3{0, 0, 1}, P3{1, 0, 0}, 1)), e1 = F.edge(vB, vB, F.circle(P3{0, 0, 3}, P3{0, 0, 1}, P3{1, 0, 0}, 1)), eS = F.edge(vA, vB, F.line(A, B));
  return F.solid({F.face(F.cylinder(P3{0, 0, 0}, P3{0, 0, 1}, 1), true, {{{e0, true}, {eS, true}, {e1, false}, {eS, false}}}), F.face(F.paraboloid(3.5, -1), true, {{{e1, true}}}), F.face(F.paraboloid(-0.5, 1), false, {{{e0, false}}})});
}
// the box [0, 4]^3 with a ball of radius 1 taken out of its middle (a void: a whole sphere in a shell of its own)
static std::string boxWithVoidFile(bool voidTurned, bool ballLooksOut = true) {
  Sf F; const double X[4] = {0, 4, 4, 0}, Y[4] = {0, 0, 4, 4}; int vb[4], vt[4], eb[4], et[4], ev[4]; P3 b[4], t[4];
  for (int i = 0; i < 4; ++i) { b[i] = P3{X[i], Y[i], 0}; t[i] = P3{X[i], Y[i], 4}; vb[i] = F.vertex(b[i]); vt[i] = F.vertex(t[i]); }
  for (int i = 0; i < 4; ++i) { const int j = (i + 1) % 4; eb[i] = F.edge(vb[i], vb[j], F.line(b[i], b[j])); ev[i] = F.edge(vb[i], vt[i], F.line(b[i], t[i])); et[i] = F.edge(vt[i], vt[j], F.line(t[i], t[j])); }
  std::vector<int> faces{F.face(F.plane(P3{0, 0, 0}, P3{0, 0, -1}), true, {{{eb[3], false}, {eb[2], false}, {eb[1], false}, {eb[0], false}}}), F.face(F.plane(P3{0, 0, 4}, P3{0, 0, 1}), true, {{{et[0], true}, {et[1], true}, {et[2], true}, {et[3], true}}})};
  for (int i = 0; i < 4; ++i) { const int j = (i + 1) % 4; const P3 n{(X[i] + X[j]) / 2 - 2, (Y[i] + Y[j]) / 2 - 2, 0}; faces.push_back(F.face(F.plane(b[i], n), true, {{{eb[i], true}, {ev[j], true}, {et[i], false}, {ev[i], false}}})); }
  return F.solid(faces, {{F.wholeFace(F.sphere(P3{2, 2, 2}, 1), ballLooksOut, P3{2, 2, 3})}}, voidTurned);
}

static void testHand() {
  std::printf("[files written by hand: seams, ellipses, whole spheres, B-spline surfaces and curves, a void]\n");
  { const double r = 1.5, h = 2; everywhere("a cylinder, with a seam", cylinderFile(r, h), PI * r * r * h, cylinderCuts(r, h, 0), 3);
    CylOpt o; o.seam = false; everywhere("a cylinder, its face with two bounds", cylinderFile(r, h, o), PI * r * r * h, cylinderCuts(r, h, 0), 3, 2); }
  { const double r = 1.25, h = 3, k = 0.5; int n = 0;
    for (int minorFirst = 0; minorFirst < 2; ++minorFirst) for (int against = 0; against < 2; ++against) for (int split = 0; split < 2; ++split) {
      CylOpt o; o.k = k; o.minorFirst = minorFirst; o.against = against; o.split = split; o.seam = (n % 3) != 2;
      everywhere(std::string("a cylinder cut at a slant: ELLIPSE") + (minorFirst ? ", smaller half axis first" : "") + (against ? ", edge against its curve" : "") + (split ? ", in two halves" : ""), cylinderFile(r, h, o), PI * r * r * h, cylinderCuts(r, h, k), 3, 1 + n % 4); ++n; } }
  { CylOpt o; o.k = 0.5; o.bad = OFF_SMALL; std::string t = cylinderFile(1.25, 3, o);  // the file's curve off by 1e-6 of the radius: it only chooses the branch - the volume is the exact solid's
    judge("a cylinder cut at a slant, the file's ellipse larger by 1e-6", t, Placing(), PI * 1.25 * 1.25 * 3, cylinderCuts(1.25, 3, 0.5), 3);
    o.k = 0; t = cylinderFile(1.25, 3, o); judge("a cylinder, the file's top circle larger by 1e-6", t, placing(2), PI * 1.25 * 1.25 * 3, {}, 3);
    std::printf("  the file's curve off by 1e-6 of the radius (inside the tolerance): the exact solid, the same volume\n"); }
  everywhere("a frustum of a cone", coneFile(1, 0.5, 2, false, false), frustumVolume(1, 2, 2), {{P3{0, 0, 1}, 0.8, frustumVolume(1, 1.4, 0.8)}, {P3{1, 0, 0}, 0.25, -1}}, 3);
  everywhere("a frustum of a cone, the angle in degrees", coneFile(1, 0.75, 2, false, true), frustumVolume(1, 2.5, 2), {{P3{0, 0, 1}, 1.2, frustumVolume(1, 1.9, 1.2)}}, 3, 3);
  everywhere("a cone to its tip", coneFile(1, 0.5, 0, true, false), PI * 2 / 3, {{P3{0, 0, 1}, -1, PI * 0.25 * 1 / 3}, {P3{1, 0, 0}, 0.25, -1}, {P3{1, 0, 0}, 0, PI / 3, true}}, 2, 4);
  everywhere("a cap of a ball", capFile(1, 0.5), PI * 0.25 * 2.5 / 3, {{P3{1, 0, 0}, 0, PI * 0.25 * 2.5 / 6, true}, {P3{0, 0, 1}, 0.75, PI * 0.25 * 2.5 / 3 - PI * 0.0625 * 2.75 / 3}, {P3{1, 0, 0}, 0.2, -1}}, 2, 2);
  everywhere("a whole ball (a point as its only bound)", ballFile(1.5), 4 * PI * 1.5 * 1.5 * 1.5 / 3, {{P3{0, 0, 1}, 3, 2 * PI * 1.5 * 1.5 * 1.5 / 3, true}, {P3{0, 0, 1}, 3.4, 4 * PI * 3.375 / 3 - PI * 1.21 * 3.4 / 3}, {P3{1, 0, 0}, 1.5, 4 * PI * 3.375 / 3 - PI * 1 * 3.5 / 3}, {P3{1, 0, 0}, 1, 2 * PI * 3.375 / 3, true}}, 1, 3);
  everywhere("a whole ring (a point as its only bound)", ringFile(3, 1), 2 * PI * PI * 3, {{P3{0, 0, 1}, 3, PI * PI * 3, true}, {P3{1, 0, 0}, 1, PI * PI * 3, true}, {P3{0, 0, 1}, 3.5, 6 * PI * discBelow(1, 0.5)}, {P3{3, 1, 2}, 11.3, -1}}, 1, 4);
  everywhere("half a cylinder (arcs of circles)", halfCylinderFile(2, false), PI, {{P3{0, 0, 1}, 0.5, PI / 4}, {P3{1, 0, 0}, 0.5, 2 * (0.5 * std::sqrt(0.75) + std::asin(0.5))}}, 4);
  everywhere("half a cylinder, an arc against its circle", halfCylinderFile(2, true), PI, {{P3{0, 0, 1}, 0.5, PI / 4}, {P3{1, 0, 0}, 0.5, 2 * (0.5 * std::sqrt(0.75) + std::asin(0.5))}}, 4, 2);
  { const double c = 0.25; everywhere("a block under a paraboloid (B-spline surface and curves)", paraboloidBlockFile(), 20.0 / 3, {{P3{1, 0, 0}, c, 11.0 / 3 * (c + 1) - (c * c * c + 1) / 3}, {P3{1, 2, 3}, 1.5, -1, true}, {P3{2, 1, 3}, 1.7, -1}, {P3{1, 0, 0}, 0, 10.0 / 3, true}}, 6, 3); }
  everywhere("a capsule: a cylinder with two domes of paraboloids", capsuleFile(), 3.5 * PI, {{P3{0, 0, 1}, 1.5, 1.75 * PI, true}, {P3{1, 0, 0}, 0, 1.75 * PI, true}, {P3{0, 0, 1}, 1.3, 1.55 * PI}, {P3{0, 1, 0}, 0.3, -1}}, 3, 4);
  everywhere("a box with a void (a whole sphere in its own shell)", boxWithVoidFile(true), 64 - 4 * PI / 3, {{P3{0, 0, 1}, 2, 32 - 2 * PI / 3, true}, {P3{1, 0, 0}, 0.5, 8}, {P3{1, 0, 0}, 1.5, 24 - PI * 0.25 * 2.5 / 3}, {P3{0, 0, 1}, 2.3, 36.8 - 4 * PI / 3 + PI * 0.49 * 2.3 / 3}}, 7, 2);
}

static void testRefused() {
  std::printf("[files that must be refused]\n");
  { CylOpt o; o.bad = OFF_LARGE; refused("a circle away from its cylinder by 1e-4", cylinderFile(1.25, 3, o), "not on"); o.k = 0.5; refused("an ellipse away from its cylinder by 1e-4", cylinderFile(1.25, 3, o), "not on"); }
  { CylOpt o; o.k = 0.5; o.bad = SWAP_AXES; refused("an ellipse, its half axes the wrong way round", cylinderFile(1.25, 3, o), "not on"); o.minorFirst = true; o.split = true; refused("the same, the smaller first, in two halves", cylinderFile(1.25, 3, o)); }
  { CylOpt o; o.bad = OPEN_LOOP; refused("a loop that does not close", cylinderFile(1.25, 3, o)); o.k = 0.5; o.split = true; refused("a loop that does not close (slant, halves)", cylinderFile(1.25, 3, o)); }
  { CylOpt o; o.bad = MISSING_FACE; refused("a missing face", cylinderFile(1.25, 3, o)); o.seam = false; o.k = 0.5; refused("a missing face (slant, no seam)", cylinderFile(1.25, 3, o)); }
  { CylOpt o; o.bad = FLIP_ONE; refused("a face that looks the wrong way", cylinderFile(1.25, 3, o)); o.k = 0.5; o.against = true; refused("a face that looks the wrong way (slant)", cylinderFile(1.25, 3, o)); }
  { CylOpt o; o.bad = FLIP_ALL; refused("all faces look the wrong way", cylinderFile(1.25, 3, o)); o.k = 0.5; o.split = true; refused("all faces look the wrong way (slant, halves)", cylinderFile(1.25, 3, o)); }
  refused("a whole ball that looks inward", ballFile(1.5, false), "look in");
  refused("a void that looks outward (the shell not turned)", boxWithVoidFile(false), "void");
  refused("a void that looks outward (the sphere's face)", boxWithVoidFile(true, false), "void");
}

// ---------------------------------------------------------------- solids of the kernel
static MixedSolid box645() { return toMixed(makeBox(q(0), q(0), q(0), q(6), q(4), q(5))); }
static CylinderSolid cylZ(Q x, Q y, Q r, Q z0, Q z1) { return CylinderSolid{Cylinder{V3(x, y, q(0)), V3(q(0), q(0), q(1)), r * r}, z0, z1}; }
// the solid written by the kernel, read here; its volume against the kernel's; cut by the plane, against the kernel's
// Boolean with a half-space
static void kernelSolid(const std::string& name, const MixedSolid& m, const V3& n, const Q& d, int cutsAlsoIn = 1, int places = 5) {
  std::string text; double vol = 0; std::vector<Cut> cuts;
  try {
    text = writeStep(m); vol = volume(m);
    const SolidSplit sp = splitByPlane(m, Plane{n, d}); cuts.push_back({P3{n[0].toDouble(), n[1].toDouble(), n[2].toDouble()}, d.toDouble(), volume(sp.below), false, false});
  } catch (const BoolError& e) { CHECK(false); std::printf("  %s: the kernel: %s\n", name.c_str(), e.what()); return; }
  everywhere(name, text, vol, cuts, 0, cutsAlsoIn, places);
}
static void testKernel() {
  std::printf("[solids of the kernel, written by writeStep and read here; cut, against the kernel's splitByPlane]\n");
  const V3 n1(q(1), q(2), q(3)), n2(q(2), q(-1), q(1)), ez(q(0), q(0), q(1)); const MixedSolid b = box645();
  kernelSolid("a box", b, n1, q(10));
  kernelSolid("a box with a hole through it", boolean(b, toMixed(cylZ(q(3), q(2), q(1), q(-1), q(6))), Op::Difference), n1, q(13), 2);
  kernelSolid("a box with a round pocket", boolean(b, toMixed(BallSolid{Sphere{V3(q(3), q(2), q(5)), q(1)}}), Op::Difference), n2, q(7), 3);
  kernelSolid("a box with a boss", boolean(b, toMixed(cylZ(q(3), q(2), q(1), q(3), q(7))), Op::Union), n1, q(16), 4);
  kernelSolid("a box with a conical hole through it", boolean(b, toMixed(ConeSolid{Cone{V3(q(3), q(2), q(-2)), V3(q(0), q(0), q(1)), q(1, 16)}, q(1), q(8)}), Op::Difference), n2, q(6), 1);
  kernelSolid("a box with a countersink (the tip of a cone inside)", boolean(b, toMixed(ConeSolid{Cone{V3(q(3), q(2), q(1)), V3(q(0), q(0), q(1)), q(1, 9)}, q(0), q(5)}), Op::Difference), n1, q(11), 2);
  kernelSolid("a box with a void", boolean(b, toMixed(BallSolid{Sphere{V3(q(3), q(2), q(5, 2)), q(1)}}), Op::Difference), n1, q(12), 3);
  kernelSolid("a ball", toMixed(BallSolid{Sphere{V3(q(1), q(2), q(3)), q(4)}}), n1, q(15), 4);
  kernelSolid("a ring", toMixed(TorusSolid{Torus{V3(q(1), q(2), q(3)), V3(q(0), q(0), q(1)), q(3), q(1)}}), n2, q(4), 1);
  kernelSolid("a cylinder", toMixed(cylZ(q(1), q(2), q(3, 2), q(-1), q(4))), n1, q(9), 2);
  kernelSolid("a cone to its tip", toMixed(ConeSolid{Cone{V3(q(0), q(0), q(0)), V3(q(0), q(0), q(1)), q(1, 4)}, q(0), q(4)}), n2, q(3), 3);
  kernelSolid("a truncated cone", toMixed(ConeSolid{Cone{V3(q(1), q(0), q(0)), V3(q(0), q(0), q(1)), q(4, 9)}, q(1), q(3)}), n1, q(8), 4);
  kernelSolid("a shaft with a cone", boolean(toMixed(cylZ(q(0), q(0), q(1), q(0), q(4))), toMixed(ConeSolid{Cone{V3(q(0), q(0), q(6)), V3(q(0), q(0), q(-1)), q(1)}, q(0), q(3)}), Op::Intersection), n1, q(7), 1);
  kernelSolid("a ball cut by a box (three planes through a sphere)", boolean(toMixed(BallSolid{Sphere{V3(q(0), q(0), q(0)), q(9)}}), toMixed(makeBox(q(-1), q(-1), q(-1), q(5), q(5), q(5))), Op::Intersection), n1, q(5), 1, 2);
  // what is not read (said in the head of step_tb.hpp): an edge along which the two faces touch
  { const MixedSolid ballEnd = boolean(toMixed(cylZ(q(0), q(0), q(1), q(0), q(4))), toMixed(BallSolid{Sphere{V3(q(0), q(0), q(4)), q(1)}}), Op::Union);
    refused("a ball end (cylinder and sphere touch)", writeStep(ballEnd), "tangent"); }
  (void)ez;
}

// ---------------------------------------------------------------- random solids in random places, cut by random planes
static void testRandom() {
  std::printf("[random solids of the kernel in random places, cut by random planes: against volume() and splitByPlane]\n");
  std::mt19937 rng(20261208); auto ri = [&](int a, int b) { return a + (int)(rng() % (unsigned)(b - a + 1)); };
  int read = 0, cut = 0, skipped = 0; const double t0 = now(); const int refusedBefore = g_cutsRefused;
  for (int it = 0; it < RANDOM_N; ++it) {
    const int A = ri(4, 8), B = ri(4, 8), C = ri(3, 6); const Q x0 = q(ri(8, 4 * A - 8), 4), y0 = q(ri(8, 4 * B - 8), 4), r = q(ri(3, 7), 4);
    MixedSolid m; std::string what; V3 n(q(0), q(0), q(0)); Q d; double vol = 0, below = 0; std::string text;
    try {
      const MixedSolid b = toMixed(makeBox(q(0), q(0), q(0), q(A), q(B), q(C)));
      switch (it % 4) {
        case 0: what = "hole"; m = boolean(b, toMixed(cylZ(x0, y0, r, q(-1), q(C + 1))), Op::Difference); break;
        case 1: what = "pocket"; m = boolean(b, toMixed(BallSolid{Sphere{V3(x0, y0, q(C)), r * r}}), Op::Difference); break;
        case 2: what = "boss"; m = boolean(b, toMixed(cylZ(x0, y0, r, q(C - 1), q(C + 2))), Op::Union); break;
        default: what = "cone hole"; m = boolean(b, toMixed(ConeSolid{Cone{V3(x0, y0, q(-4)), V3(q(0), q(0), q(1)), q(1, 100) * r * r}, q(1), q(C + 6)}), Op::Difference); break;
      }
      do { n = V3(q(ri(-3, 3)), q(ri(-3, 3)), q(ri(-3, 3))); } while (isZero(n));
      d = n[0] * q(ri(4, 4 * A - 4), 4) + n[1] * q(ri(4, 4 * B - 4), 4) + n[2] * q(ri(2, 4 * C - 2), 4) + q(1, 97);
      text = writeStep(m); vol = volume(m); below = volume(splitByPlane(m, Plane{n, d}).below);
    } catch (const BoolError& e) { ++skipped; std::printf("    %d (%s): the kernel itself: %s\n", it, what.c_str(), std::string(e.what()).substr(0, 160).c_str()); continue; }
    int w, x, y, z; do { w = ri(-4, 4); x = ri(-4, 4); y = ri(-4, 4); z = ri(-4, 4); } while (w == 0 && x == 0 && y == 0 && z == 0);
    const double scales[4] = {1, 1000, 0.001, 25.4}, s = scales[rng() % 4]; std::uniform_real_distribution<double> un(-20, 20);
    const Placing P = turnedBy(w, x, y, z, s * un(rng), s * un(rng), s * un(rng), s);
    const int fails = g_fail;
    if (judge("random " + std::to_string(it) + " (" + what + ")", text, P, vol, {{P3{n[0].toDouble(), n[1].toDouble(), n[2].toDouble()}, d.toDouble(), below, false, false}})) ++read;
    if (g_fail == fails) ++cut;
  }
  cut -= g_cutsRefused - refusedBefore;
  std::printf("  %d solids: %d read, %d read and cut right, %d cuts refused, %d the kernel could not make  (%.1f s)\n", RANDOM_N, read, cut, g_cutsRefused - refusedBefore, skipped, now() - t0);
  CHECK(skipped * 4 <= RANDOM_N);
}

// ---------------------------------------------------------------- B-spline surfaces that end where their faces end
// Systems write a surface no larger than its face: a tube ends in the planes of its caps, a patch in the planes of the
// sides it is trimmed by. The curve of such a surface and the plane is a side of the surface's patches - the reader
// lets the surface go on beyond that end (step_tb.hpp: exact, the same polynomials).
// the block [-1, 1]^2 from z = 0 up to the paraboloid z = 2 - (x^2 + y^2) / 2, the paraboloid written over [-L, L]^2
// only (L = 1: it ends in the four sides; L < 1: it does not reach them)
static std::string paraboloidBlockFileOver(double L) {
  Sf F; const double X[4] = {-1, 1, 1, -1}, Y[4] = {-1, -1, 1, 1}; int vb[4], vt[4], eb[4], et[4], ev[4]; P3 b[4], t[4];
  for (int i = 0; i < 4; ++i) { b[i] = P3{X[i], Y[i], 0}; t[i] = P3{X[i], Y[i], 1}; vb[i] = F.vertex(b[i]); vt[i] = F.vertex(t[i]); }
  for (int i = 0; i < 4; ++i) { const int j = (i + 1) % 4; eb[i] = F.edge(vb[i], vb[j], F.line(b[i], b[j])); ev[i] = F.edge(vb[i], vt[i], F.line(b[i], t[i]));
    et[i] = F.edge(vt[i], vt[j], F.bezier({t[i], P3{(X[i] + X[j]) / 2, (Y[i] + Y[j]) / 2, 2}, t[j]})); }
  int top; { const double x[3] = {-L, 0, L}, s[3] = {L * L, -L * L, L * L}; std::string rows;
    for (int i = 0; i < 3; ++i) { std::string row; for (int j = 0; j < 3; ++j) row += (row.empty() ? "" : ",") + Sf::ref(F.pt(P3{x[i], x[j], 2 - (s[i] + s[j]) / 2})); rows += (rows.empty() ? "(" : ",(") + row + ")"; }
    top = F.add("B_SPLINE_SURFACE_WITH_KNOTS('',2,2,(" + rows + "),.UNSPECIFIED.,.F.,.F.,.F.,(3,3),(3,3),(0.,1.),(0.,1.),.UNSPECIFIED.)"); }
  std::vector<int> faces{F.face(F.plane(P3{0, 0, 0}, P3{0, 0, -1}), true, {{{eb[3], false}, {eb[2], false}, {eb[1], false}, {eb[0], false}}}), F.face(top, true, {{{et[0], true}, {et[1], true}, {et[2], true}, {et[3], true}}})};
  for (int i = 0; i < 4; ++i) { const int j = (i + 1) % 4; const P3 n{(X[i] + X[j]) / 2, (Y[i] + Y[j]) / 2, 0}; faces.push_back(F.face(F.plane(b[i], n), true, {{{eb[i], true}, {ev[j], true}, {et[i], false}, {ev[i], false}}})); }
  return F.solid(faces);
}
// a tube from z = 0 to z = h whose section is four arcs of parabolas through (+-1, 0) and (0, +-1) (their middle
// control points the corners of [-1, 1]^2: the area is 10/3), as ONE B-spline surface of degree 2 x 1, closed round
// the tube, that ends in the planes of the two caps; reach: how far the surface is written along z, by h
static std::string tubeFile(double h, double reach = 1) {
  Sf F; const double px[9] = {1, 1, 0, -1, -1, -1, 0, 1, 1}, py[9] = {0, 1, 1, 1, 0, -1, -1, -1, 0};
  auto ring = [&](double z) { std::string p; for (int i = 0; i < 9; ++i) p += (p.empty() ? "" : ",") + Sf::ref(F.pt(P3{px[i], py[i], z})); return F.add("B_SPLINE_CURVE_WITH_KNOTS('',2,(" + p + "),.UNSPECIFIED.,.F.,.F.,(3,2,2,2,3),(0.,1.,2.,3.,4.),.UNSPECIFIED.)"); };
  const P3 A{1, 0, 0}, B{1, 0, h}; const int vA = F.vertex(A), vB = F.vertex(B);
  const int e0 = F.edge(vA, vA, ring(0)), e1 = F.edge(vB, vB, ring(h)), eS = F.edge(vA, vB, F.line(A, B));
  std::string rows; for (int i = 0; i < 9; ++i) rows += (rows.empty() ? "(" : ",(") + Sf::ref(F.pt(P3{px[i], py[i], 0})) + "," + Sf::ref(F.pt(P3{px[i], py[i], h * reach})) + ")";
  const int tube = F.add("B_SPLINE_SURFACE_WITH_KNOTS('',2,1,(" + rows + "),.UNSPECIFIED.,.F.,.F.,.F.,(3,2,2,2,3),(2,2),(0.,1.,2.,3.,4.),(0.,1.),.UNSPECIFIED.)");
  return F.solid({F.face(tube, true, {{{e0, true}, {eS, true}, {e1, false}, {eS, false}}}), F.face(F.plane(P3{0, 0, 0}, P3{0, 0, -1}), true, {{{e0, false}}}), F.face(F.plane(B, P3{0, 0, 1}), true, {{{e1, true}}})});
}
static void testSurfaceEnds() {
  std::printf("[B-spline surfaces that end where their faces end: the reader lets them go on (the same polynomials)]\n");
  { const double c = 0.25; everywhere("a block under a paraboloid that ends in its four sides", paraboloidBlockFileOver(1), 20.0 / 3, {{P3{1, 0, 0}, c, 11.0 / 3 * (c + 1) - (c * c * c + 1) / 3}, {P3{2, 1, 3}, 1.7, -1}, {P3{0, 0, 1}, 0.5, 2}}, 6, 3); }
  { const double h = 1.5; everywhere("a tube of one B-spline surface that ends in its two caps", tubeFile(h), 10 * h / 3, {{P3{0, 0, 1}, 0.4, 10 * 0.4 / 3}, {P3{1, 2, 3}, 2.1, -1}, {P3{1, 0, 0}, 0, 5 * h / 3, true}}, 3, 2);
    // (the same solid, the surface written longer than the tube: read as before - and it is the same volume)
    judge("the same tube, its surface written a half longer", tubeFile(h, 1.5), Placing(), 10 * h / 3, {{P3{0, 0, 1}, 0.4, 10 * 0.4 / 3}}, 3); }
  // a surface that does not reach the planes its face is said to end in: not made longer to reach them - refused
  refused("a paraboloid that ends a thousandth short of the sides", paraboloidBlockFileOver(0.999), "not on");
  refused("a tube whose surface ends a hundredth short of its cap", tubeFile(1.5, 0.99), "not on");
}

// ---------------------------------------------------------------- vertices of four or more planes
// Solids of flat faces of the old planar engine (brep.hpp), written by writeStep. In the file's own place their planes
// pass through their vertices exactly; turned and scaled, every number of the file is rounded, and four planes of a
// vertex pass each other by a rounding (1e-16 of the size, and 1e-12 after the reader's snapQ): the reader has to put
// them through one point again (step_tb.hpp, "the planes of a vertex of four or more"), and must not do so where a
// plane is off by more than a rounding.
static Solid flatSolid(const std::vector<std::array<long long, 4>>& vs, const std::vector<std::vector<int>>& fs) {  // (x, y, z) / w
  Solid S; for (const auto& v : vs) S.verts.push_back(V3(q(v[0], v[3]), q(v[1], v[3]), q(v[2], v[3])));
  for (const auto& f : fs) addFace(S, {f});
  return S;
}
static Solid squarePyramid() { return flatSolid({{-1, -1, 0, 1}, {1, -1, 0, 1}, {1, 1, 0, 1}, {-1, 1, 0, 1}, {0, 0, 1, 1}}, {{3, 2, 1, 0}, {0, 1, 4}, {1, 2, 4}, {2, 3, 4}, {3, 0, 4}}); }  // volume 4/3
static Solid octahedron() { return flatSolid({{1, 0, 0, 1}, {0, 1, 0, 1}, {-1, 0, 0, 1}, {0, -1, 0, 1}, {0, 0, 1, 1}, {0, 0, -1, 1}}, {{0, 1, 4}, {1, 2, 4}, {2, 3, 4}, {3, 0, 4}, {1, 0, 5}, {2, 1, 5}, {3, 2, 5}, {0, 3, 5}}); }  // volume 4/3
// the cube [0, 1]^3 with its corner (1, 1, 1) cut off by the plane x + y + z = 2 through three of its corners: volume 5/6
static Solid chamferedCube() { return flatSolid({{0, 0, 0, 1}, {1, 0, 0, 1}, {1, 1, 0, 1}, {0, 1, 0, 1}, {0, 0, 1, 1}, {1, 0, 1, 1}, {0, 1, 1, 1}},
                                                {{0, 3, 2, 1}, {0, 1, 5, 4}, {0, 4, 6, 3}, {1, 2, 5}, {3, 6, 2}, {4, 5, 6}, {2, 6, 5}}); }
// a bipyramid over a hexagon: six planes at either apex, four at each of the six vertices round the middle (every plane
// passes through three vertices of four or more: nothing is free to be moved alone)
static Solid hexBipyramid() { return flatSolid({{4, 0, 0, 1}, {2, 3, 0, 1}, {-2, 3, 0, 1}, {-4, 0, 0, 1}, {-2, -3, 0, 1}, {2, -3, 0, 1}, {0, 0, 3, 1}, {1, 0, -5, 2}},
                                               {{0, 1, 6}, {1, 2, 6}, {2, 3, 6}, {3, 4, 6}, {4, 5, 6}, {5, 0, 6}, {1, 0, 7}, {2, 1, 7}, {3, 2, 7}, {4, 3, 7}, {5, 4, 7}, {0, 5, 7}}); }
// the n-th plane of a file moved along its normal by delta (its place: the point of its AXIS2_PLACEMENT_3D)
static std::string movePlane(const std::string& text, int nth, double delta) {
  auto lineOf = [&](const std::string& id) { const size_t a = text.find("\n" + id + "="); return a == std::string::npos ? std::string() : text.substr(a + 1, text.find('\n', a + 1) - a - 1); };
  auto refs = [](const std::string& ln) { std::vector<std::string> r; for (size_t i = ln.find('='); i < ln.size(); ++i) if (ln[i] == '#') { size_t j = i + 1; while (j < ln.size() && std::isdigit((unsigned char)ln[j])) ++j; r.push_back(ln.substr(i, j - i)); i = j - 1; } return r; };
  auto three = [](const std::string& ln) { P3 x{0, 0, 0}; const size_t a = ln.rfind('('); std::sscanf(ln.c_str() + a + 1, "%lf,%lf,%lf", &x[0], &x[1], &x[2]); return x; };
  size_t at = 0; for (int k = 0; k <= nth; ++k) { at = text.find("=PLANE(", at + 1); if (at == std::string::npos) return std::string(); }
  const size_t ls = text.rfind('\n', at) + 1; const std::vector<std::string> ax = refs(lineOf(refs(text.substr(ls, text.find('\n', ls) - ls))[0]));
  const std::string pl = lineOf(ax[0]); const P3 o = three(pl), n = three(lineOf(ax[1])), moved = add3(o, mul3(n, delta / lenP(n)));
  std::string out = text; const size_t a = out.find("\n" + ax[0] + "=") + 1; out.replace(a, pl.size(), ax[0] + "=CARTESIAN_POINT('',(" + num(moved[0]) + "," + num(moved[1]) + "," + num(moved[2]) + "));");
  return out;
}
static void testCorners() {
  std::printf("[vertices of four or more planes: solids of the old planar engine, written by writeStep; cut, against splitByPlane]\n");
  const V3 n1(q(1), q(2), q(3)), n2(q(2), q(-1), q(1)), n3(q(3), q(1), q(-2));
  struct K { const char* name; Solid S; Q V; };
  const std::vector<K> ks{{"a square pyramid", squarePyramid(), q(4, 3)}, {"an octahedron", octahedron(), q(4, 3)}, {"a cube cut through three corners", chamferedCube(), q(5, 6)}, {"a bipyramid over a hexagon", hexBipyramid(), q(66)}};
  int n = 0;
  for (const K& k : ks) {
    CHECK(volume(k.S) == k.V);  // (the old engine's exact volume: the formula)
    const MixedSolid m = toMixed(k.S); CHECK(relNear(volume(m), k.V.toDouble(), 1e-12));
    // two planes each, not through a vertex
    Q lo = dot(n1, k.S.verts[0]), hi = lo; for (const V3& x : k.S.verts) { const Q t = dot(n1, x); if (t < lo) lo = t; if (hi < t) hi = t; }
    kernelSolid(k.name, m, n1, lo + (hi - lo) * q(3, 7), 1 + n % 4); ++n;
    lo = hi = dot(n2, k.S.verts[0]); for (const V3& x : k.S.verts) { const Q t = dot(n2, x); if (t < lo) lo = t; if (hi < t) hi = t; }
    kernelSolid(std::string(k.name) + ", another plane", m, n2, lo + (hi - lo) * q(5, 11), 1 + n % 4, k.S.faces.size() > 8 ? 2 : 5); ++n;
    // a plane through a vertex of four or more planes: refused; next to it: solved (in the file's own place, where the vertex is the exact point)
    const Got g = readTb(writeStep(m)); CHECK(g.ok); if (!g.ok) continue; CHECK(!g.T.corners.empty());
    const double V = k.V.toDouble();
    for (const TbCorner& cn : g.T.corners) {
      bool threw = false; try { tbCut(g.T, n3, dot(n3, cn.X)); } catch (const BoolError& e) { threw = std::string(e.stage) == "unsupported" && std::string(e.what()).find("vertex of four or more") != std::string::npos; } CHECK(threw);
      const Q d = dot(n3, cn.X) + q(1, 512); bool through = false; for (const V3& x : k.S.verts) if (dot(n3, x) == d) through = true;
      try { const auto p = tbCut(g.T, n3, d); const double below = p[0].faces.empty() ? 0 : tbVolume(p[0]).mean(), above = p[1].faces.empty() ? 0 : tbVolume(p[1]).mean(), ref = volume(splitByPlane(m, Plane{n3, d}).below);
        CHECK(std::fabs(below - ref) <= 1e-9 * V && std::fabs(above - (V - ref)) <= 1e-9 * V); }
      catch (const BoolError& e) { CHECK(through); if (!through) std::printf("    %s, a plane next to a vertex: %s\n", k.name, std::string(e.what()).substr(0, 200).c_str()); }
    }
  }
  // one plane of a vertex of four moved: by a rounding (1e-12 of the size: put back, the solid read), by more (1e-7 and
  // 1e-6 of the size - inside the tolerance 1e-5 of the reading, where the file's points and curves still fit): NOT put
  // right, refused. (The planes as they stand meet in two points with a short edge between them, which the file does
  // not have: the solid of the file's surfaces is not the solid of the file's faces.)
  for (int which : {1, 2}) {
    const std::string text = placeStep(writeStep(toMixed(squarePyramid())), placing(which)); const Got g0 = readTb(text); CHECK(g0.ok); const double V = 4.0 / 3 * std::pow(placing(which).s, 3);
    for (int plane = 1; plane < 5; plane += 2) {
      { const std::string t = movePlane(text, plane, 1e-12 * g0.diag); CHECK(!t.empty() && t != text); const Got g = readTb(t); CHECK(g.ok); if (g.ok) CHECK(relNear(tbVolume(g.T).mean(), V, 1e-9)); else std::printf("    a plane of the apex off by 1e-12 of the size: %s\n", g.why.substr(0, 200).c_str()); }
      refused("a pyramid, a plane of its apex off by 1e-7 of the size", movePlane(text, plane, 1e-7 * g0.diag), "do not pass through one point");
      refused("a pyramid, a plane of its apex off by 1e-6 of the size", movePlane(text, plane, -1e-6 * g0.diag), "do not pass through one point");
    }
  }
}

// ---------------------------------------------------------------- the same file in other sizes
// Every solid in the sizes 2^-20 ... 2^20 (the numbers of the file times a power of two: exact in doubles, so the file
// is the same solid, larger or smaller), as it stands and turned: read every time, with the same faces, edges and
// vertices, and the same volume (by the cube of the size); the cut as well.
static void testSizes() {
  std::printf("[the same file in the sizes 2^-20 ... 2^20, as it stands and turned]\n");
  struct F { std::string name, text; double vol; Cut cut; size_t faces; };
  std::vector<F> fs;
  fs.push_back({"a cylinder", cylinderFile(1.5, 2), PI * 4.5, {P3{0, 0, 1}, 0.5, PI * 2.25 * 0.5}, 3});
  { CylOpt o; o.k = 0.5; fs.push_back({"a cylinder cut at a slant", cylinderFile(1.25, 3, o), PI * 1.25 * 1.25 * 3, cylinderCuts(1.25, 3, 0.5)[0], 3}); }
  fs.push_back({"a frustum of a cone", coneFile(1, 0.5, 2, false, false), frustumVolume(1, 2, 2), {P3{0, 0, 1}, 0.8, frustumVolume(1, 1.4, 0.8)}, 3});
  fs.push_back({"a cap of a ball", capFile(1, 0.5), PI * 0.25 * 2.5 / 3, {P3{1, 0, 0}, 0.2, -1}, 2});
  fs.push_back({"a whole ring", ringFile(3, 1), 2 * PI * PI * 3, {P3{0, 0, 1}, 3.5, 6 * PI * discBelow(1, 0.5)}, 1});
  fs.push_back({"a block under a paraboloid", paraboloidBlockFile(), 20.0 / 3, {P3{1, 0, 0}, 0.25, 11.0 / 3 * 1.25 - (0.25 * 0.25 * 0.25 + 1) / 3}, 6});
  { const MixedSolid b = box645(), m = boolean(b, toMixed(cylZ(q(3), q(2), q(1), q(-1), q(6))), Op::Difference); const V3 n(q(1), q(2), q(3));
    fs.push_back({"a box with a hole through it", writeStep(m), volume(m), {P3{1, 2, 3}, 13, volume(splitByPlane(m, Plane{n, q(13)}).below)}, 7}); }
  { const MixedSolid m = toMixed(octahedron()); const V3 n(q(1), q(2), q(3)); fs.push_back({"an octahedron (vertices of four planes)", writeStep(m), 4.0 / 3, {P3{1, 2, 3}, 0.5, volume(splitByPlane(m, Plane{n, q(1, 2)}).below)}, 8}); }
  for (const F& f : fs) {
    const double t0 = now(); int read = 0, all = 0; TbCounts c0{}; bool same = true; double vAt[2] = {0, 0}, drift = 0;
    for (int k : {0, -20, -10, -3, 7, 20}) for (int turned = 0; turned < 2; ++turned) {
      if (turned && (k == -3 || k == 7)) continue;
      Placing P = turned ? placing(2) : Placing(); P.s = std::ldexp(1.0, k); for (int a = 0; a < 3; ++a) P.t[a] *= P.s;
      ++all; if (judge(f.name + " (2^" + std::to_string(k) + (turned ? ", turned)" : ")"), f.text, P, f.vol, k == 0 || k == -20 || k == 20 ? std::vector<Cut>{f.cut} : std::vector<Cut>(), f.faces)) ++read;
      const Got g = readTb(placeStep(f.text, P)); if (!g.ok) continue; const TbCounts c = tbCounts(g.T); if (k == 0 && !turned) c0 = c;
      if (c.faces != c0.faces || c.edges != c0.edges || c.vertices != c0.vertices || c.rings != c0.rings) same = false;
      // (the volume by the cube of the size: that of the size 1 - the same solid exactly, so the same up to the rounding of the sums)
      const double v = tbVolume(g.T).mean() / (P.s * P.s * P.s); if (k == 0) vAt[turned] = v; else { drift = std::max(drift, std::fabs(v - vAt[turned]) / vAt[turned]); CHECK(relNear(v, vAt[turned], 1e-11)); }
    }
    CHECK(read == all); CHECK(same);
    std::printf("  %-58s read in %d of %d sizes and places%s; volume / size^3 against the size 1 within %.1e  (%.1f s)\n", f.name.c_str(), read, all, same ? ", the same faces, edges and vertices" : ", NOT the same faces, edges and vertices", drift, now() - t0); std::fflush(stdout);
  }
}

// ---------------------------------------------------------------- the shortcuts of building and checking
// tbShortcuts (tb.hpp; docs/DESIGN.md, "TB の読み込みを速くする"): a file is read sooner with them, and it must be the same
// reading: read or refused, the same faces, edges and vertices, the same boxes of the vertices, the same volume to the
// last digit - and a file that is refused for one reason is refused in the same words. (Here the whole reader is
// under the switch: its three layouts of the surfaces, each built again.)
static Got readWith(const std::string& text, bool shortcuts) { const bool was = tbShortcuts(); tbShortcuts() = shortcuts; const Got g = readTb(text); tbShortcuts() = was; return g; }
static double g_secWith = 0, g_secWithout = 0;
// expect 1: read; 0: refused, the same words; -1: refused (the words may differ: two reasons)
static bool sameReading(const std::string& name, const std::string& text, int expect, std::string* why = nullptr) {
  double t = now(); const Got a = readWith(text, true); g_secWith += now() - t; t = now(); const Got b = readWith(text, false); g_secWithout += now() - t;
  bool good = a.ok == b.ok && a.ok == (expect == 1);
  if (a.ok && b.ok) {
    const TbCounts ca = tbCounts(a.T), cb = tbCounts(b.T); good = good && ca.faces == cb.faces && ca.edges == cb.edges && ca.vertices == cb.vertices && ca.rings == cb.rings && ca.arcs == cb.arcs && ca.surfaces == cb.surfaces;
    good = good && a.T.twin == b.T.twin && a.T.same == b.T.same && a.T.corners.size() == b.T.corners.size() && a.T.vertices.size() == b.T.vertices.size() && a.T.edges.size() == b.T.edges.size();
    if (good) for (size_t v = 0; v < a.T.vertices.size(); ++v) for (int k = 0; k < 6; ++k) good = good && a.T.vertices[v].pt.x[k].lo == b.T.vertices[v].pt.x[k].lo && a.T.vertices[v].pt.x[k].hi == b.T.vertices[v].pt.x[k].hi;
    if (good) for (size_t e = 0; e < a.T.edges.size(); ++e) { const TbEdge &x = a.T.edges[e], &y = b.T.edges[e]; good = good && x.si == y.si && x.sj == y.sj && x.v0 == y.v0 && x.v1 == y.v1 && x.closed == y.closed && x.steps.size() == y.steps.size();
      for (size_t k = 0; good && k < x.steps.size(); ++k) good = x.steps[k].a == y.steps[k].a && x.steps[k].b == y.steps[k].b && x.steps[k].n0 == y.steps[k].n0 && x.steps[k].n1 == y.steps[k].n1; }
    const TbVolume va = tbVolume(a.T), vb = tbVolume(b.T); for (int k = 0; k < 3; ++k) good = good && va.v[k] == vb.v[k];
  } else if (!a.ok && !b.ok) { good = good && a.why.find("THROWN") == std::string::npos && b.why.find("THROWN") == std::string::npos && (expect < 0 || a.why == b.why); if (why) *why = a.why; }
  if (!good) std::printf("    %s: with the shortcuts %s | without %s\n", name.c_str(), a.ok ? "read" : a.why.substr(0, 200).c_str(), b.ok ? "read" : b.why.substr(0, 200).c_str());
  return good;
}
static void testShortcuts() {
  std::printf("[the shortcuts of building and checking: the same reading with them and without]\n");
  double t0 = now(); g_secWith = g_secWithout = 0; std::string why;
  // ---- files with a known answer, each as it stands and in one other place (the other places make the reader lay
  //      its surfaces out again: every layout is built with the shortcuts and without)
  struct F { const char* name; std::string text; };
  std::vector<F> fs;
  fs.push_back({"a cylinder", cylinderFile(1.5, 2)});
  { CylOpt o; o.seam = false; fs.push_back({"a cylinder, two bounds", cylinderFile(1.5, 2, o)}); }
  { CylOpt o; o.k = 0.5; o.split = true; fs.push_back({"a cylinder cut at a slant, in halves", cylinderFile(1.25, 3, o)}); }
  { CylOpt o; o.k = 0.5; o.minorFirst = true; o.against = true; fs.push_back({"a cylinder cut at a slant, against", cylinderFile(1.25, 3, o)}); }
  fs.push_back({"a frustum", coneFile(1, 0.5, 2, false, false)}); fs.push_back({"a cone to its tip", coneFile(1, 0.5, 0, true, false)});
  fs.push_back({"a cap of a ball", capFile(1, 0.5)}); fs.push_back({"a whole ball", ballFile(1.5)}); fs.push_back({"a whole ring", ringFile(3, 1)});
  fs.push_back({"half a cylinder", halfCylinderFile(2, false)}); fs.push_back({"a block under a paraboloid", paraboloidBlockFile()});
  fs.push_back({"a capsule", capsuleFile()}); fs.push_back({"a box with a void", boxWithVoidFile(true)});
  fs.push_back({"a paraboloid that ends in its sides", paraboloidBlockFileOver(1)}); fs.push_back({"a tube that ends in its caps", tubeFile(2)});
  fs.push_back({"a square pyramid", writeStep(toMixed(squarePyramid()))}); fs.push_back({"an octahedron", writeStep(toMixed(octahedron()))});
  fs.push_back({"a cube cut through three corners", writeStep(toMixed(chamferedCube()))}); fs.push_back({"a bipyramid over a hexagon", writeStep(toMixed(hexBipyramid()))});
  fs.push_back({"a box with a hole", writeStep(boolean(box645(), toMixed(cylZ(q(3), q(2), q(1), q(-1), q(6))), Op::Difference))});
  fs.push_back({"a box with a pocket of a ball", writeStep(boolean(box645(), toMixed(BallSolid{Sphere{V3(q(3), q(2), q(5)), q(9, 4)}}), Op::Difference))});
  int n = 0, places = 0;
  for (const F& f : fs) { for (int w : {0, 1 + n % 4}) { CHECK(sameReading(std::string(f.name) + " (place " + std::to_string(w) + ")", placeStep(f.text, placing(w)), 1)); ++places; } ++n; }
  std::printf("  %zu files in %d places: read the same either way; seconds with the shortcuts %.1f, without %.1f\n", fs.size(), places, g_secWith, g_secWithout); std::fflush(stdout);
  // ---- files that must be refused: for one reason, the same words
  { CylOpt o; o.bad = OFF_LARGE; CHECK(sameReading("a circle away from its cylinder", cylinderFile(1.25, 3, o), 0, &why)); CHECK(why.find("not on") != std::string::npos); }
  { CylOpt o; o.k = 0.5; o.bad = SWAP_AXES; CHECK(sameReading("an ellipse, its half axes the wrong way round", cylinderFile(1.25, 3, o), 0)); }
  { CylOpt o; o.bad = OPEN_LOOP; CHECK(sameReading("a loop that does not close", cylinderFile(1.25, 3, o), 0)); }
  { CylOpt o; o.bad = MISSING_FACE; CHECK(sameReading("a missing face", cylinderFile(1.25, 3, o), 0)); }
  { CylOpt o; o.bad = FLIP_ONE; o.k = 0.5; o.against = true; CHECK(sameReading("a face that looks the wrong way", cylinderFile(1.25, 3, o), 0)); }
  { CylOpt o; o.bad = FLIP_ALL; CHECK(sameReading("all faces look the wrong way", cylinderFile(1.25, 3, o), 0)); }
  CHECK(sameReading("a whole ball that looks inward", ballFile(1.5, false), 0)); CHECK(sameReading("a void that looks outward", boxWithVoidFile(false), 0));
  // (a corner whose planes do not pass through one point: with the shortcuts it is told before the vertices are searched for)
  for (int which : {0, 1, 2}) { const std::string text = placeStep(writeStep(toMixed(squarePyramid())), placing(which)); const Got g0 = readTb(text); CHECK(g0.ok);
    CHECK(sameReading("a pyramid, a plane of its apex off by 1e-12 of the size", movePlane(text, 1, 1e-12 * g0.diag), 1));
    CHECK(sameReading("a pyramid, a plane of its apex off by 1e-7 of the size", movePlane(text, 1, 1e-7 * g0.diag), 0, &why)); CHECK(why.find("do not pass through one point") != std::string::npos);
    CHECK(sameReading("a pyramid, a plane of its apex off by 1e-6 of the size", movePlane(text, 3, -1e-6 * g0.diag), 0, &why)); CHECK(why.find("do not pass through one point") != std::string::npos); }
  { const std::string text = writeStep(toMixed(hexBipyramid())); const Got g0 = readTb(text); CHECK(g0.ok); CHECK(sameReading("a bipyramid, a plane off by 1e-7 of the size", movePlane(text, 2, 1e-7 * g0.diag), 0)); }
  std::printf("  files that must be refused: refused in the same words either way  (%.1f s so far)\n", now() - t0); std::fflush(stdout);
  // ---- random solids of the kernel in random places
  std::mt19937 rng(20261209); auto ri = [&](int a, int b) { return a + (int)(rng() % (unsigned)(b - a + 1)); }; int read = 0, refusedN = 0, skipped = 0; g_secWith = g_secWithout = 0;
  for (int it = 0; it < RANDOM_N; ++it) {
    const int A = ri(4, 8), B = ri(4, 8), C = ri(3, 6); const Q x0 = q(ri(8, 4 * A - 8), 4), y0 = q(ri(8, 4 * B - 8), 4), r = q(ri(3, 7), 4); std::string text;
    try {
      const MixedSolid b = toMixed(makeBox(q(0), q(0), q(0), q(A), q(B), q(C)));
      switch (it % 4) {
        case 0: text = writeStep(boolean(b, toMixed(cylZ(x0, y0, r, q(-1), q(C + 1))), Op::Difference)); break;
        case 1: text = writeStep(boolean(b, toMixed(BallSolid{Sphere{V3(x0, y0, q(C)), r * r}}), Op::Difference)); break;
        case 2: text = writeStep(boolean(b, toMixed(cylZ(x0, y0, r, q(C - 1), q(C + 2))), Op::Union)); break;
        default: text = writeStep(boolean(b, toMixed(ConeSolid{Cone{V3(x0, y0, q(-4)), V3(q(0), q(0), q(1)), q(1, 100) * r * r}, q(1), q(C + 6)}), Op::Difference)); break;
      }
    } catch (const BoolError&) { ++skipped; continue; }
    int w, x, y, z; do { w = ri(-4, 4); x = ri(-4, 4); y = ri(-4, 4); z = ri(-4, 4); } while (w == 0 && x == 0 && y == 0 && z == 0);
    const double scales[4] = {1, 1000, 0.001, 25.4}, s = scales[rng() % 4]; std::uniform_real_distribution<double> un(-20, 20);
    const std::string placed = placeStep(text, turnedBy(w, x, y, z, s * un(rng), s * un(rng), s * un(rng), s)); const bool ok = readWith(placed, true).ok;
    CHECK(sameReading("random " + std::to_string(it), placed, ok ? 1 : 0)); if (ok) ++read; else ++refusedN;
  }
  std::printf("  %d random solids: %d read the same either way, %d refused the same either way, %d the kernel could not make; seconds with the shortcuts %.1f, without %.1f  (%.1f s)\n", RANDOM_N, read, refusedN, skipped, g_secWith, g_secWithout, now() - t0);
  CHECK(read * 2 >= RANDOM_N - skipped);
}

// ---------------------------------------------------------------- a sphere through vertices of planes (2026-12-12)
#include "tests_tb_dimple.inc"
static void testDimple() {
  std::printf("[a sphere through vertices of planes: a socket with a spherical dimple whose circle passes through the corners of the hole]\n");
  int corners = 0;
  // (1) known solids (the volume: the plate less the prism less the lunes, the lunes by an integral over z), in three places
  { Dimple d; const double A = 0.5 * d.n * d.rho * d.rho * std::sin(2 * PI / d.n);
    everywhere("a hexagon socket, the centre of the ball above the top", dimpleFile(d), dimpleVolume(d), {{P3{0, 0, 1}, 1.0, (4 * d.L * d.L - A) * 1.0}, {P3{1, 2, 3}, 1.2, -1, false, false}}, 6 + 2 * (size_t)d.n, 2, 3);
    const Got g = readTb(dimpleFile(d)); CHECK(g.ok); if (g.ok) { CHECK(g.T.corners.size() == (size_t)d.n); corners += (int)g.T.corners.size();
      // the plane of the top passes through the corners: refused, never a wrong result (tbCut: a vertex of four or more surfaces)
      bool refusedCut = false; try { tbCut(g.T, V3(q(0), q(0), q(1)), q(2)); } catch (const BoolError& e) { refusedCut = std::string(e.stage) != "internal"; } CHECK(refusedCut); } }
  for (int n : {3, 5, 8}) { Dimple d; d.n = n; d.rho = 0.8 + 0.1 * n; d.zc = d.H + 0.2 * n; d.L = 4; d.phi0 = 0.1 * n;
    if (judge("a socket of " + std::to_string(n) + " sides", dimpleFile(d), placing(n % 5), dimpleVolume(d), {}, 6 + 2 * (size_t)n)) std::printf("  a socket of %d sides: read, the volume right%c", n, 10); }
  // (the points themselves: sphereCornersInPlane - rational, on the sphere and in the plane exactly, next to where they were
  //  asked; the centre off the plane (the radius moves by a rounding) and in it (the radius stays))
  { using namespace steptb_detail; int okN = 0;
    for (int k = 0; k < 6; ++k) { const bool inPlane = k % 2 == 1; const V3 c(q(1 + k, 3), q(-2, 7), q(5, 4)), n = k < 2 ? V3(q(0), q(0), q(1)) : k < 4 ? V3(q(3, 5), q(0), q(4, 5)) : V3(q(1, 2), q(-866025404, 1000000000), q(1, 7));
      const double rD = 1.25 + 0.1 * k, nl = std::sqrt(dot(n, n).toDouble()); const Q d = dot(n, c) + (inPlane ? q(0) : Q::fromDouble(0.5 * nl)); Q r = Q::fromDouble(rD);
      const D3 cD{{c[0].toDouble(), c[1].toDouble(), c[2].toDouble()}}, nD{{n[0].toDouble() / nl, n[1].toDouble() / nl, n[2].toDouble() / nl}}; D3 u = steptrim_detail::unitD(steptrim_detail::crossD(nD, D3{{0.3, 0.5, 0.8}})); const D3 w = steptrim_detail::crossD(nD, u);
      const double h = inPlane ? 0 : 0.5, rho = std::sqrt(rD * rD - h * h); std::vector<D3> want; for (int i = 0; i < 7; ++i) { const double t = 0.4 + 0.9 * i; want.push_back(D3{{cD[0] + h * nD[0] + rho * (std::cos(t) * u[0] + std::sin(t) * w[0]), cD[1] + h * nD[1] + rho * (std::cos(t) * u[1] + std::sin(t) * w[1]), cD[2] + h * nD[2] + rho * (std::cos(t) * u[2] + std::sin(t) * w[2])}}); }
      std::vector<V3> X; const bool ok = sphereCornersInPlane(c, r, n, d, want, X);
      if (k == 5) { CHECK(!ok); continue; }  // (the centre in a plane without a rational vector of rational length found: no points - the solid is left as it is)
      CHECK(ok && X.size() == want.size()); if (!ok) continue; ++okN; CHECK(inPlane ? r == Q::fromDouble(rD) : std::fabs(r.toDouble() - rD) < 1e-11);
      for (size_t i = 0; i < X.size(); ++i) { CHECK(dot(X[i] - c, X[i] - c) == r * r); CHECK(dot(n, X[i]) == d); double far = 0; for (int a = 0; a < 3; ++a) far = std::max(far, std::fabs(X[i][a].toDouble() - want[i][(size_t)a])); CHECK(far < 1e-11); } }
    std::printf("  the points of a sphere in a plane: %d of 5 sets rational, exactly on both, within 1e-11 of where they were asked; the sixth refused%c", okN, 10); }
  // (the centre of the ball IN the top plane: the edges of the hole then TOUCH the sphere in the corners - another
  //  configuration, not read; it must be refused, in every place)
  { Dimple d; d.zc = d.H; d.rho = 1.25; refused("the centre of the ball in the top plane (the edges of the hole touch the sphere)", dimpleFile(d)); refused("the same, in another place", placeStep(dimpleFile(d), placing(3))); }
  // (2) files off by a rounding are the same solid; files off by more are refused (inside the tolerance of reading all the same)
  { Dimple d; const double V = dimpleVolume(d), diag = std::sqrt(8 * d.L * d.L + d.H * d.H);
    { Dimple x = d; x.dR = 2e-10 * diag; judge("the sphere's radius off by a rounding", dimpleFile(x), placing(1), V, {}, 18); x = d; x.dTop = -3e-10 * diag; judge("the top plane off by a rounding", dimpleFile(x), placing(2), V, {}, 18); std::printf("  the sphere's radius, the top plane off by a rounding (2e-10, 3e-10 of the size): the same solid%c", 10); }
    { Dimple x = d; x.dR = 1e-7 * diag; refused("the sphere's radius off by 1e-7 of the size", dimpleFile(x), "do not pass through one point"); x.dR = -1e-7 * diag; refused("the sphere's radius off by -1e-7 of the size", dimpleFile(x), "do not pass through one point"); }
    { Dimple x = d; x.dTop = 1e-7 * diag; refused("the top plane off by 1e-7 of the size", dimpleFile(x)); }
    { Dimple x = d; x.flipLune = true; refused("a lune of the sphere that looks into the solid", dimpleFile(x), "opens over another edge"); x.flipLune = false; x.flipLunes = true; refused("every lune of the sphere looks into the solid", dimpleFile(x), "opens over another edge");
      x = d; x.turnLune = true; refused("a lune of the sphere, its face and its bounds the other way round", dimpleFile(x)); }
    { Dimple x = d; x.flipAll = true; refused("every face looks the wrong way", dimpleFile(x)); } }
  // (3) random sizes, in random places: the volume against the integral, and one cut (the two parts add up)
  { std::mt19937 rng(20261212); auto uni = [&](double a, double b) { return a + (b - a) * (double)(rng() % 100000) / 100000.0; }; int readN = 0; const double t0 = now();
    for (int it = 0; it < RANDOM_N; ++it) { Dimple d; d.n = 3 + (int)(rng() % 6); d.rho = uni(0.6, 1.4); d.H = uni(1.5, 3); d.zc = d.H + uni(0.05, 1) * d.rho; d.phi0 = uni(0, 6.28); d.L = d.rho + dimpleR(d) + uni(0.5, 1.5);
      const double a = d.rho * std::cos(PI / d.n), zlo = d.zc - std::sqrt(dimpleR(d) * dimpleR(d) - a * a); if (zlo < 0.2) { d.H += 0.2 - zlo + 0.3; d.zc += 0.2 - zlo + 0.3; }
      if (judge("a random socket of " + std::to_string(d.n) + " sides", dimpleFile(d), placing(it % 5), dimpleVolume(d), {{P3{uni(-1, 1), uni(-1, 1), 1}, 0.45 * d.H, -1, false, false}}, 6 + 2 * (size_t)d.n)) ++readN; }
    std::printf("  %d random sockets: %d read with the right volume  (%.1f s)\n", RANDOM_N, readN, now() - t0); CHECK(readN == RANDOM_N); }
  CHECK(corners == 6);
}

// ---------------------------------------------------------------- a cone through vertices of planes (2026-12-16)
#include "tests_tb_sink.inc"
#include "geonel/exact/tb_step_out.hpp"
static void testSink() {
  std::printf("[a cone through vertices of planes: a socket with a countersink whose circle passes through the corners of the hole]\n");
  // (1) known solids (the volume: the plate less the prism less the lunes, the lunes by an integral over the radius)
  { Sink d = sinkRegular(6); double area = 0; for (size_t i = 0; i < 6; ++i) area += 0.5 * d.R * d.R * std::sin(PI / 3);
    everywhere("a hexagon socket with a countersink through its corners", sinkFile(d), sinkVolume(d), {{P3{0, 0, 1}, 1.0, (4 * d.L * d.L - area) * 1.0}, {P3{1, 2, 3}, 1.2, -1, false, false}}, sinkFaces(d), 2, 3);
    const Got g = readTb(sinkFile(d)); CHECK(g.ok); if (g.ok) { CHECK(g.T.corners.size() == 6);
      // written and read again: the same volume
      try { const std::string text2 = tbWriteStep(g.T, "sink"); const Got g2 = readTb(text2); CHECK(g2.ok); if (g2.ok) { CHECK(relNear(tbVolume(g2.T).mean(), tbVolume(g.T).mean(), 1e-9)); CHECK(g2.T.corners.size() == 6); std::printf("  written as a STEP file and read again: volume %.15g (before: %.15g)%c", tbVolume(g2.T).mean(), tbVolume(g.T).mean(), 10); } else std::printf("    written and NOT read again: %s%c", g2.why.substr(0, 300).c_str(), 10); }
      catch (const BoolError& e) { CHECK(false); std::printf("    not written: %s%c", e.what(), 10); }
      // the plane of the top passes through the corners: refused, never a wrong result
      bool refusedCut = false; try { tbCut(g.T, V3(q(0), q(0), q(1)), q(2)); } catch (const BoolError& e) { refusedCut = std::string(e.stage) != "internal"; } CHECK(refusedCut); }
    // without the second reading (GEONEL_TB_NOCONECORNER): refused, as until 2026-12-16
    { steptb_detail::tbNoConeCorners() = true; refused("the same, the vertices of a cone left as the file has them", sinkFile(d)); steptb_detail::tbNoConeCorners() = false; } }
  for (int n : {3, 5, 8}) { Sink d = sinkRegular(n, 0.1 * n); d.R = 0.8 + 0.1 * n; d.t = 0.5 + 0.25 * n; d.L = 4;
    if (judge("a socket of " + std::to_string(n) + " sides", sinkFile(d), placing(n % 5), sinkVolume(d), {}, sinkFaces(d))) std::printf("  a socket of %d sides: read, the volume right%c", n, 10); }
  { Sink d = sinkRectangle(0.5); d.R = 1.3; d.t = 0.7; everywhere("a rectangular hole, a cone through its four corners", sinkFile(d), sinkVolume(d), {{P3{0, 0, 1}, 0.6, -1}, {P3{1, 0, 0}, 0.25, -1, false, false}}, sinkFaces(d), 3, 4); }  // (the second cut runs along the axis of the cone: a hyperbola - tbCut may refuse it)
  { Sink d; d.ang = {0.2, 1.1, 2.9, 3.6, 5.0}; d.R = 1.2; d.t = 0.8; everywhere("a hole of five unequal sides", sinkFile(d), sinkVolume(d), {}, sinkFaces(d), 1, 2); }
  // (two countersinks round one axis, the lower one written with its axis the other way: every side passes through four points given)
  { Sink d = sinkRegular(6, 0.7); d.t2 = 1.5; judge("a hexagon socket countersunk at both ends", sinkFile(d), placing(0), sinkVolume(d), {{P3{0, 0, 1}, 1.0, -1}}, sinkFaces(d)); judge("a hexagon socket countersunk at both ends, turned", sinkFile(d), placing(4), sinkVolume(d), {}, sinkFaces(d));
    const Got g = readTb(sinkFile(d)); CHECK(g.ok && g.T.corners.size() == 12);
    Sink r = sinkRectangle(0.9); r.t2 = 0.6; r.t = 2; judge("a rectangular hole countersunk at both ends", sinkFile(r), placing(2), sinkVolume(r), {}, sinkFaces(r)); }
  // (the points themselves: rational, of length one, across the axis, mirror images of one another exactly)
  { using namespace steptb_detail; const V3 a(q(2, 3), q(-1, 3), q(2, 3)); ConeFrame f; acrossFrame(a, f.e1, f.e2); CHECK(dot(f.e1, f.e1) == q(1) && dot(f.e2, f.e2) == q(1) && dot(f.e1, f.e2).sign() == 0 && dot(f.e1, a).sign() == 0 && dot(f.e2, a).sign() == 0);
    const D3 e1{{f.e1[0].toDouble(), f.e1[1].toDouble(), f.e1[2].toDouble()}}, e2{{f.e2[0].toDouble(), f.e2[1].toDouble(), f.e2[2].toDouble()}}; std::vector<V3> us; int same = 0;
    for (int k = 0; k < 8; ++k) { const double c = (k & 1 ? -1 : 1) * std::cos(0.4 + (k >= 4 ? 1e-11 : 0)), s = (k & 2 ? -1 : 1) * std::sin(0.4 + (k >= 4 ? 1e-11 : 0)); const V3 u = coneDirNear(f, D3{{c * e1[0] + s * e2[0], c * e1[1] + s * e2[1], c * e1[2] + s * e2[2]}});
      CHECK(dot(u, u) == q(1) && dot(u, a).sign() == 0); CHECK(std::fabs(dot(u, f.e1).toDouble() - c) < 1e-11 && std::fabs(dot(u, f.e2).toDouble() - s) < 1e-11); us.push_back(u); }
    for (int k = 0; k < 8; ++k) { const Q c0 = dot(us[0], f.e1), s0 = dot(us[0], f.e2), c = dot(us[(size_t)k], f.e1), s = dot(us[(size_t)k], f.e2); if ((c == c0 || c == q(0) - c0) && (s == s0 || s == q(0) - s0)) ++same; }
    CHECK(same == 8); CHECK(f.cs.size() == 1);
    std::vector<ConeHeight> hs; auto snap = [](double v) { return Q::fromDouble(v); }; const Q h0 = coneHeightNear(hs, 3, 1.25, 1e-9, snap); CHECK(coneHeightNear(hs, 3, 1.25 + 5e-10, 1e-9, snap) == h0 && !(coneHeightNear(hs, 3, 1.25 + 5e-9, 1e-9, snap) == h0) && hs.size() == 2); CHECK(coneHeightNear(hs, 4, 1.25, 1e-9, snap) == h0 && hs.size() == 3);
    std::printf("  the directions of the points of a cone: 8 mirror images (two of each within 1e-11) on one pair of rational numbers, of length one exactly%c", 10); }
  // (2) files off by a rounding are the same solid; files off by more are refused (inside the tolerance of reading all the same)
  { Sink d = sinkRegular(6); const double V = sinkVolume(d), diag = std::sqrt(8 * d.L * d.L + d.H * d.H);
    { Sink x = d; x.dR = 2e-10 * diag; judge("the cone's radius off by a rounding", sinkFile(x), placing(1), V, {}, 18); x = d; x.dTop = -3e-10 * diag; judge("the top plane off by a rounding", sinkFile(x), placing(2), V, {}, 18);
      x = d; x.dR = 0.9e-9 * diag; judge("the cone's radius off by 0.9e-9 of the size", sinkFile(x), placing(0), V, {}, 18); x.dR = -0.9e-9 * diag; judge("the cone's radius off by -0.9e-9 of the size", sinkFile(x), placing(0), V, {}, 18);
      std::printf("  the cone's radius, the top plane off by a rounding (2e-10, 3e-10, 0.9e-9 of the size): the same solid%c", 10); }
    { Sink x = d; x.dR = 1.1e-9 * diag; refused("the cone's radius off by 1.1e-9 of the size", sinkFile(x), "do not pass through one point"); x.dR = -1.1e-9 * diag; refused("the cone's radius off by -1.1e-9 of the size", sinkFile(x), "do not pass through one point");
      x.dR = 1e-7 * diag; refused("the cone's radius off by 1e-7 of the size", sinkFile(x), "do not pass through one point"); }
    { Sink x = d; x.dTop = 1e-7 * diag; refused("the top plane off by 1e-7 of the size", sinkFile(x)); }
    { Sink x = d; x.flipLune = true; refused("a lune of the cone that looks into the solid", sinkFile(x)); x.flipLune = false; x.flipLunes = true; refused("every lune of the cone looks into the solid", sinkFile(x));
      x = d; x.turnLune = true; refused("a lune of the cone, its face and its bounds the other way round", sinkFile(x)); }
    { Sink x = d; x.flipAll = true; refused("every face looks the wrong way", sinkFile(x)); }
    // (the countersink reaches the lower edge of the hole: the hyperbola of a side touches the bottom plane in the
    //  middle of the side - read with the right volume, or refused; never another solid)
    { Sink x = d; x.t = (x.R - sinkSide(x, 0)) / x.H; const Got g = readTb(sinkFile(x)); CHECK(g.why.find("THROWN") == std::string::npos); if (g.ok) CHECK(relNear(tbVolume(g.T).mean(), sinkVolume(x), 1e-8));
      std::printf("  the countersink reaches the lower edges of the hole (each hyperbola touches the bottom): %s%s%c", g.ok ? "read, the volume right" : "refused: ", g.ok ? "" : g.why.substr(0, 150).c_str(), 10); } }
  // (3) random sizes, in random places: the volume against the integral, and one cut (the two parts add up)
  { std::mt19937 rng(20261216); auto uni = [&](double a, double b) { return a + (b - a) * (double)(rng() % 100000) / 100000.0; }; int readN = 0; const double t0 = now();
    const int N = std::max(2, (RANDOM_N + 1) / 2);
    for (int it = 0; it < N; ++it) { const int n = 3 + (int)(rng() % 6); Sink d;
      if (it % 3 == 2) { double a0 = uni(0, 1); for (int i = 0; i < n; ++i) { d.ang.push_back(a0); a0 += 2 * PI / n * uni(0.7, 1.3); } if (d.ang.back() - d.ang[0] > 2 * PI - 0.6) { d.ang.clear(); d = sinkRegular(n, uni(0, 6.28)); } }
      else d = sinkRegular(n, uni(0, 6.28));
      d.R = uni(0.6, 1.4); d.H = uni(1.5, 3); d.L = d.R + uni(0.5, 1.5); double amin = d.R; for (size_t i = 0; i < d.ang.size(); ++i) amin = std::min(amin, sinkSide(d, i));
      const double depth = uni(0.15, 0.4) * d.H; d.t = (d.R - amin) / depth; if (it % 2 == 1) d.t2 = (d.R - amin) / (uni(0.15, 0.4) * d.H);
      if (judge("a random socket of " + std::to_string(n) + " sides", sinkFile(d), placing(it % 5), sinkVolume(d), {{P3{uni(-1, 1), uni(-1, 1), 1}, 0.5 * d.H, -1, false, false}}, sinkFaces(d))) ++readN; }
    std::printf("  %d random sockets (every third one of unequal sides, every second one countersunk at both ends): %d read with the right volume  (%.1f s)\n", N, readN, now() - t0); CHECK(readN == N); }
}

// ---------------------------------------------------------------- operations at a vertex of a cone or a sphere and planes (2026-12-20)
// The plates with a countersunk (cone) or dimpled (sphere) hole above have vertices of four surfaces: the top plane,
// two sides of the hole and the curved surface. Another solid with a face in one of the plate's planes sends the
// operation the way of faces in one plane (tb_flush.hpp); until 2026-12-20 every such operation was refused ("two
// vertices on one edge cannot be told apart": abc 00000253 solids 1-3, 00000557 step_008 solids 4-11).
// Judged by closed formulas where there is one, by the two sums of volumes, and by points (tb_judge.hpp).
#include "geonel/exact/tb_boolean.hpp"
#include "geonel/exact/tb_any.hpp"
struct CornerBool { int asked = 0, solved = 0, refused = 0; };
// should[o] < 0: no formula for that operation. strict: a refusal is a failure (else: the right solid or a refusal)
static void cornerOps(CornerBool& cb, const std::string& name, const TbSolid& A, const TbSolid& B, const double should[3], bool strict) {
  TbSolid R[3]; bool have[3] = {false, false, false}; double v[3] = {0, 0, 0}; const double a = tbVolume(A).mean(), b = tbVolume(B).mean(), t0 = now();
  for (int o = 0; o < 3; ++o) { ++cb.asked;
    try { R[o] = tbBoolean(A, B, o == 0 ? Op::Union : o == 1 ? Op::Intersection : Op::Difference); have[o] = true; ++cb.solved; v[o] = R[o].faces.empty() ? 0.0 : tbVolume(R[o]).mean();
      if (should[o] >= 0) { const bool ok = std::fabs(v[o] - should[o]) <= 1e-7 * (1 + should[o]); CHECK(ok); if (!ok) std::printf("    %s, operation %d: volume %.15g, the formula says %.15g%c", name.c_str(), o, v[o], should[o], 10); } }
    catch (const BoolError& e) { ++cb.refused; CHECK(std::string(e.stage) != "internal"); if (strict) CHECK(false);
      std::printf("    %s, operation %d: %s: %s%c", name.c_str(), o, std::string(e.stage) == "internal" ? "ERROR" : "refused", std::string(e.what()).substr(0, 220).c_str(), 10); } }
  if (have[0] && have[1]) CHECK(std::fabs(v[0] + v[1] - a - b) <= 1e-7 * (a + b));
  if (have[1] && have[2]) CHECK(std::fabs(v[2] + v[1] - a) <= 1e-7 * a);
  if (have[0] || have[1] || have[2]) CHECK(g_pts.ops(A, B, have[0] ? &R[0] : nullptr, have[1] ? &R[1] : nullptr, have[2] ? &R[2] : nullptr, name.c_str(), 12, 30));
  std::printf("  %-90s %d solved, %d refused  (%.1f s)%c", name.c_str(), (int)have[0] + (int)have[1] + (int)have[2], 3 - (int)have[0] - (int)have[1] - (int)have[2], now() - t0, 10);
  std::fflush(stdout);
}
static TbSolid boxQ(const Q& x0, const Q& y0, const Q& z0, const Q& x1, const Q& y1, const Q& z1) { return tbBox(V3(x0, y0, z0), V3(x1, y1, z1)); }
// the corners of a plate, as the solid holds them (exact), in the order of their angle round the axis
static std::vector<V3> cornersOf(const TbSolid& A) { std::vector<V3> c; for (const TbCorner& K : A.corners) c.push_back(K.X);
  std::sort(c.begin(), c.end(), [](const V3& p, const V3& r) { return std::atan2(p[1].toDouble(), p[0].toDouble()) < std::atan2(r[1].toDouble(), r[0].toDouble()); }); return c; }
// the part of a solid of planes on one side of the vertical plane through the points p and r (which: 0 or 1)
static TbSolid sideOf(const TbSolid& B, const V3& p, const V3& r, int which) { const V3 n(r[1] - p[1], p[0] - r[0], q(0)); return tbCut(B, n, dot(n, p))[(size_t)which]; }
static void testCornerBool() {
  std::printf("[operations at a vertex of a cone or a sphere and planes: the plates with a countersunk or dimpled hole against boxes in their planes]\n");
  const double t0 = now(); CornerBool known, degenerate, random;
  for (int kind = 0; kind < 2; ++kind) {
    const std::string pre = kind ? "dimple, " : "countersink, "; const double R = 1.25;
    // the hole: a rectangle with its corners at (+-3/4, +-1), on the circle of radius 5/4; the plate [-3, 3]^2 x [0, 2]
    double VA = 0; Got g; if (kind == 0) { Sink d = sinkRectangle(std::atan2(1.0, 0.75)); d.R = R; d.t = 0.75; VA = sinkVolume(d); g = readTb(sinkFile(d)); } else { Dimple d; d.n = 4; d.rho = R; d.phi0 = PI / 4; d.zc = 2.5; VA = dimpleVolume(d); g = readTb(dimpleFile(d)); }
    CHECK(g.ok && g.T.corners.size() == 4); if (!g.ok || g.T.corners.size() != 4) continue;
    const TbSolid& A = g.T; const std::vector<V3> c = cornersOf(A); const Q top = c[0][2]; for (const V3& x : c) CHECK(x[2] == top);
    // (1) known solids: one plane in common; two; the corners in the plane of a face of the box
    const TbSolid side = boxQ(q(3), q(-1, 2), q(0), q(5), q(1, 2), q(2)), over = boxQ(q(2), q(-1, 2), q(0), q(5), q(1, 2), top), lid = boxQ(q(-3), q(-3), top, q(3), q(3), top + q(1));
    { const double s[3] = {VA + 4, 0, VA}; cornerOps(known, pre + "a box against a side of the plate", A, side, s, true); }
    { const double s[3] = {VA + 4, 2, VA - 2}; cornerOps(known, pre + "a box across the edge of the plate", A, over, s, true); }
    { const double s[3] = {VA + 36, 0, VA}; cornerOps(known, pre + "a box on the top, over the hole", A, lid, s, true); }
    // (the result keeps its corners, and is operated on again)
    try { const TbSolid U = tbBoolean(A, side, Op::Union); CHECK(U.corners.size() == 4); const double s[3] = {VA + 8, 0, VA + 4}; cornerOps(known, pre + "the union with the box, against a box at the other side", U, boxQ(q(-5), q(-1, 2), q(0), q(-3), q(1, 2), q(2)), s, true); }
    catch (const BoolError& e) { CHECK(false); std::printf("    %sthe union with the box: %s%c", pre.c_str(), e.what(), 10); }
    // (without the corners as points - GEONEL_TB_NOCURVEDCORNER -: refused, as until 2026-12-20)
    { tbFlushCurvedCorners() = false; bool ref = false; std::string why; try { tbBoolean(A, side, Op::Union); } catch (const BoolError& e) { ref = std::string(e.stage) != "internal"; why = e.what(); } tbFlushCurvedCorners() = true;
      CHECK(ref && why.find("two vertices on one edge cannot be told apart") != std::string::npos); std::printf("  %sthe corners not taken as points: %s%c", pre.c_str(), ref ? "refused, as before" : "NOT refused", 10); }
    // (2) degenerate: more surfaces through the corners. (A vertical plane through a corner holds the edge of the
    //  hole there, and a block on the top has an edge in the top plane: three planes through one line - another
    //  configuration; the planes here are tilted, and pass through the corner only.)
    const TbSolid block = boxQ(q(-3), q(-9, 4), q(1), q(3), q(9, 4), top + q(1)); const double none[3] = {-1, -1, -1};
    try {
      // five: a plane of the other solid through one corner, down through the plate (no formula: the sums and the points)
      const V3 n1(q(2), q(1), q(1)); const std::array<TbSolid, 2> one = tbCut(block, n1, dot(n1, c[0])); cornerOps(degenerate, pre + "five surfaces through a corner (a tilted side of a block)", A, one[0], none, false);
      // six: two planes of the other solid through that corner
      const V3 n2(q(1), q(-2), q(1)); cornerOps(degenerate, pre + "six surfaces through a corner (two tilted sides of a block)", A, tbCut(one[0], n2, dot(n2, c[0]))[0], none, false);
      // five, at two corners at once: a tilted plane through two opposite corners
      { const V3 n(c[2][1] - c[0][1], c[0][0] - c[2][0], q(1)); cornerOps(degenerate, pre + "five surfaces through two opposite corners (one tilted side)", A, tbCut(block, n, dot(n, c[0]))[0], none, false); }
      // a vertical plane through two corners and the axis: three planes through one line at each (half of what is between z = 1 and the top, by the symmetry)
      if (kind == 0) { const TbSolid deep = sideOf(block, c[0], c[2], 0); const double in = (VA - 33 - 9) / 2, s[3] = {VA + 27 - in, in, VA - in}; cornerOps(degenerate, pre + "a vertical side through two corners and the axis (three planes through a line)", A, deep, s, false); }
    } catch (const BoolError& e) { CHECK(std::string(e.stage) != "internal"); std::printf("    %sa block is not cut: %s%c", pre.c_str(), std::string(e.what()).substr(0, 200).c_str(), 10); }
    // (the box fills the hole: its corners ARE the corners of the plate, three planes of both solids there; the slow ones for the cone only)
    if (kind == 0) { Q lo[2] = {c[0][0], c[0][1]}, hi[2] = {c[0][0], c[0][1]}; for (const V3& x : c) for (int k = 0; k < 2; ++k) { if (x[k] < lo[k]) lo[k] = x[k]; if (hi[k] < x[k]) hi[k] = x[k]; }
      const double area = ((hi[0] - lo[0]) * (hi[1] - lo[1])).toDouble();
      { const double s[3] = {VA + area * top.toDouble(), 0, VA}; cornerOps(degenerate, pre + "a box that fills the hole", A, boxQ(lo[0], lo[1], q(0), hi[0], hi[1], top), s, false); } }
    // (a ball on the top plane that touches it in a corner)
    { TbSolid ball; std::string why; const Q r = q(1, 2); if (tbOfMixed(toMixed(BallSolid{Sphere{V3(c[0][0], c[0][1], top + r), r * r}}), ball, why)) { const double vb = 4.0 / 3 * PI * 0.125, s[3] = {VA + vb, 0, VA}; cornerOps(degenerate, pre + "a ball that touches the top plane in a corner", A, ball, s, false); } else { CHECK(false); std::printf("    the ball is not made: %s%c", why.c_str(), 10); } }
  }
  // (3) random plates, random blocks: on the top; against a side; across the edge; cut by a tilted plane through one
  // corner, down through the plate (no formula: the sums and the points)
  { std::mt19937 rng(20261220); auto uni = [&](double a, double b) { return a + (b - a) * (double)(rng() % 100000) / 100000.0; };
    for (int it = 0; it < RANDOM_N; ++it) { const int kind = it % 2, way = (it / 2 + 3) % 4; const int n = 3 + (int)(rng() % 6);
      const double Ls[3] = {3, 3.5, 4}; const double L = Ls[rng() % 3], R = uni(0.6, 1.4), H = uni(2, 3); double VA = 0, depth = 0; Got g; const double a = R * std::cos(PI / n);
      if (kind == 0) { Sink d = sinkRegular(n, uni(0, 6.28)); d.R = R; d.H = H; d.L = L; depth = uni(0.15, 0.35) * H; d.t = (R - a) / depth; VA = sinkVolume(d); g = readTb(sinkFile(d)); }
      else { Dimple d; d.n = n; d.rho = R; d.H = H; d.L = L; d.phi0 = uni(0, 6.28); d.zc = H + uni(0.2, 1) * R; depth = H - (d.zc - std::sqrt(dimpleR(d) * dimpleR(d) - a * a)); if (depth > 0.5 * H) { d.zc = H + R; depth = H - (d.zc - std::sqrt(dimpleR(d) * dimpleR(d) - a * a)); } VA = dimpleVolume(d); g = readTb(dimpleFile(d)); }
      const std::string name = std::string(kind ? "a random dimple of " : "a random countersink of ") + std::to_string(n) + " sides, " + (way == 0 ? "a box on the top" : way == 1 ? "a box against a side" : way == 2 ? "a box across the edge" : "a block with a tilted side through a corner");
      CHECK(g.ok && g.T.corners.size() == (size_t)n); if (!g.ok || g.T.corners.size() != (size_t)n) { std::printf("    %s: not read: %s%c", name.c_str(), g.why.substr(0, 200).c_str(), 10); continue; }
      const TbSolid& A = g.T; const std::vector<V3> c = cornersOf(A); const Q top = c[0][2], Lq = Q::fromDouble(L), z1 = Q::fromDouble(std::floor((H - depth - 0.25) * 8) / 8); const V3& x = c[rng() % c.size()];
      try {
        if (way == 0) { const double s[3] = {VA + (2 * L - 1) * (2 * L - 1), 0, VA}; cornerOps(random, name, A, boxQ(q(1, 2) - Lq, q(1, 2) - Lq, top, Lq - q(1, 2), Lq - q(1, 2), top + q(1)), s, false); }
        else if (way == 1) { const double s[3] = {VA + 1, 0, VA}; cornerOps(random, name, A, boxQ(Lq, q(-1, 2), q(0), Lq + q(1), q(1, 2), q(1)), s, false); }
        else if (way == 2) { const double h = top.toDouble(), s[3] = {VA + h, h, VA - h}; cornerOps(random, name, A, boxQ(Lq - q(1), q(-1, 2), q(0), Lq + q(1), q(1, 2), top), s, false); }
        else { const V3 nn(q(1 + (long long)(rng() % 3)), q((long long)(rng() % 5) - 2), q(1 + (long long)(rng() % 2))); const double s[3] = {-1, -1, -1};
          cornerOps(random, name, A, tbCut(boxQ(q(0) - Lq, q(1, 2) - Lq, z1, Lq, Lq - q(1, 2), top + q(1)), nn, dot(nn, x))[(size_t)(rng() % 2)], s, false); }
      } catch (const BoolError& e) { CHECK(std::string(e.stage) != "internal"); std::printf("    %s: the block is not cut: %s%c", name.c_str(), std::string(e.what()).substr(0, 200).c_str(), 10); } } }
  std::printf("  known: %d operations, %d solved, %d refused; degenerate: %d, %d solved, %d refused; random: %d, %d solved, %d refused  (%.1f s)%c", known.asked, known.solved, known.refused, degenerate.asked, degenerate.solved, degenerate.refused, random.asked, random.solved, random.refused, now() - t0, 10);
  CHECK(known.refused == 0);
}

// ---------------------------------------------------------------- the same operation again and again in one process (2026-12-21)
// `tests_tb_step repeat [n] [kind] [which] [judge]`: the time of every round, and what the process keeps between them.
static void repeatMeasure(int n, int kind, int which, bool judgeToo) {
  const double R = 1.25; Got g; if (kind == 0) { Sink d = sinkRectangle(std::atan2(1.0, 0.75)); d.R = R; d.t = 0.75; g = readTb(sinkFile(d)); } else { Dimple d; d.n = 4; d.rho = R; d.phi0 = PI / 4; d.zc = 2.5; g = readTb(dimpleFile(d)); }
  if (!g.ok) { std::printf("not read%c", 10); return; }
  const TbSolid& A = g.T; const Q top = cornersOf(A)[0][2];
  const TbSolid B = which == 0 ? boxQ(q(3), q(-1, 2), q(0), q(5), q(1, 2), q(2)) : which == 1 ? boxQ(q(2), q(-1, 2), q(0), q(5), q(1, 2), top) : boxQ(q(-3), q(-3), top, q(3), q(3), top + q(1));
  for (int i = 0; i < n; ++i) { double t[3] = {0, 0, 0}, v[3] = {0, 0, 0}; TbSolid Rr[3]; bool have[3] = {false, false, false};
    for (int o = 0; o < 3; ++o) { const double t1 = now(); try { Rr[o] = tbBoolean(A, B, o == 0 ? Op::Union : o == 1 ? Op::Intersection : Op::Difference); have[o] = true; v[o] = Rr[o].faces.empty() ? 0.0 : tbVolume(Rr[o]).mean(); } catch (const BoolError& e) { v[o] = -1; } t[o] = now() - t1; }
    double tj = 0; if (judgeToo) { const double t1 = now(); g_pts.ops(A, B, have[0] ? &Rr[0] : nullptr, have[1] ? &Rr[1] : nullptr, have[2] ? &Rr[2] : nullptr, "repeat", 12, 30); tj = now() - t1; }
    size_t polys, rootsN, maxBits, sumBits; long long digits; AlgReal::rootCacheStats(polys, rootsN, maxBits, sumBits, digits);
    std::printf("round %3d: union %.3f s, common %.3f s, difference %.3f s, judge %.3f s; volumes %.15g %.15g %.15g; kept: %zu polynomials, %zu roots, bits of the ends: largest %zu, sum %zu; the narrowest interval 2^-%lld%c", i, t[0], t[1], t[2], tj, v[0], v[1], v[2], polys, rootsN, maxBits, sumBits, digits, 10); std::fflush(stdout); }
}

// The same operations asked again in one process give the same solids, and the process keeps no more for it: the STEP
// text of every result is the text of the first round (and of a round after the kept roots are thrown away), and the
// ends of the isolating intervals kept with the polynomials (AlgReal::roots) are no longer, and the narrowest of them
// no narrower, after the last round than after the second. (Until 2026-12-21 they grew by 12,670 bits a round - nurbs_ssi.hpp, signAtPoint; with
// GEONEL_SSI_OLDSIGN in the environment the last two checks fail. The time itself is printed, not checked.)
static void testAgain() {
  std::printf("[the same operations again and again in one process: the same solids, nothing more kept]%c", 10);
  const int ROUNDS = 3;  // (and one box for the dimple: its operations are five times as slow, and the sanitizers run this too)
  for (int kind = 0; kind < 2; ++kind) {
    Got g; if (kind == 0) { Sink d = sinkRectangle(std::atan2(1.0, 0.75)); d.R = 1.25; d.t = 0.75; g = readTb(sinkFile(d)); } else { Dimple d; d.n = 4; d.rho = 1.25; d.phi0 = PI / 4; d.zc = 2.5; g = readTb(dimpleFile(d)); }
    CHECK(g.ok && g.T.corners.size() == 4); if (!g.ok || g.T.corners.size() != 4) continue;
    const TbSolid& A = g.T; const Q top = cornersOf(A)[0][2];
    const TbSolid Bs[2] = {boxQ(q(3), q(-1, 2), q(0), q(5), q(1, 2), q(2)), boxQ(q(2), q(-1, 2), q(0), q(5), q(1, 2), top)};
    std::string first[2][3]; size_t bits1 = 0, bitsLast = 0; long long digits1 = 0, digitsLast = 0; double tFirst = 0, tLast = 0; int same = 0, asked = 0;
    for (int round = 0; round <= ROUNDS; ++round) {  // (the last round: after the kept roots are thrown away)
      if (round == ROUNDS) AlgReal::rootCache().clear();
      const double t1 = now();
      for (int b = 0; b < (kind ? 1 : 2); ++b) for (int o = 0; o < 3; ++o) { std::string text;
        try { const TbSolid Rr = tbBoolean(A, Bs[b], o == 0 ? Op::Union : o == 1 ? Op::Intersection : Op::Difference); text = Rr.faces.empty() ? std::string("empty") : tbWriteStep(Rr, "again"); }
        catch (const BoolError& e) { CHECK(std::string(e.stage) != "internal"); text = std::string("refused: ") + e.what(); }
        if (round == 0) { first[b][o] = text; CHECK(text.compare(0, 8, "refused:") != 0); } else { ++asked; const bool eq = text == first[b][o]; CHECK(eq); same += eq; if (!eq) std::printf("    %s, box %d, operation %d, round %d: another result than in the first round%c", kind ? "dimple" : "countersink", b, o, round, 10); } }
      const double dt = now() - t1; size_t polys, rootsN, maxBits, sumBits; long long digits; AlgReal::rootCacheStats(polys, rootsN, maxBits, sumBits, digits);
      if (round == 0) tFirst = dt; if (round == 1) { bits1 = sumBits; digits1 = digits; } if (round == ROUNDS - 1) { bitsLast = sumBits; digitsLast = digits; tLast = dt; } }
    CHECK(bitsLast <= bits1); CHECK(digitsLast <= digits1);
    std::printf("  %s: %d rounds of %d operations and one more after the kept roots are thrown away: %d of %d results the same text as in the first round; the ends of the kept roots %zu bits after the second round, %zu after the last, the narrowest interval 2^-%lld and 2^-%lld; the first round %.2f s, the last %.2f s%c", kind ? "dimple" : "countersink", ROUNDS, kind ? 3 : 6, same, asked, bits1, bitsLast, digits1, digitsLast, tFirst, tLast, 10); std::fflush(stdout);
  }
}

// ---------------------------------------------------------------- faces written the wrong way round (2026-12-13)
#include "tests_tb_flip.inc"
static void testFlip() {
  flipTests([](const std::string& text, TbSolid& T, std::string& why) { const Got g = readTb(text); if (g.why.find("THROWN (internal") == 0) throw BoolError("internal", g.why); T = g.T; why = g.why; return g.ok; }, "tbSolidOfBrep", 4, (RANDOM_N + 1) / 2);
}

int main(int argc, char** argv) {
  const double t0 = now();
  if (argc > 1 && std::string(argv[1]) == "flip") { testFlip(); std::printf("%s: %d checks, %d failed  (%.1f s)%c", g_fail ? "FAILED" : "ok", g_checks, g_fail, now() - t0, 10); return g_fail ? 1 : 0; }  // (that part alone)
  if (argc > 1 && std::string(argv[1]) == "dimple") { testDimple(); std::printf("%s: %d checks, %d failed  (%.1f s)%c", g_fail ? "FAILED" : "ok", g_checks, g_fail, now() - t0, 10); return g_fail ? 1 : 0; }  // (that part alone)
  if (argc > 1 && std::string(argv[1]) == "corner") { testCornerBool(); g_pts.end(); std::printf("%s: %d checks, %d failed  (%.1f s)%c", g_fail ? "FAILED" : "ok", g_checks, g_fail, now() - t0, 10); return g_fail ? 1 : 0; }  // (that part alone)
  if (argc > 1 && std::string(argv[1]) == "repeat") { repeatMeasure(argc > 2 ? std::atoi(argv[2]) : 10, argc > 3 ? std::atoi(argv[3]) : 0, argc > 4 ? std::atoi(argv[4]) : 0, argc > 5); return 0; }
  if (argc > 1 && std::string(argv[1]) == "again") { testAgain(); std::printf("%s: %d checks, %d failed  (%.1f s)%c", g_fail ? "FAILED" : "ok", g_checks, g_fail, now() - t0, 10); return g_fail ? 1 : 0; }  // (that part alone)
  if (argc > 1 && std::string(argv[1]) == "sink") { testSink(); std::printf("%s: %d checks, %d failed  (%.1f s)%c", g_fail ? "FAILED" : "ok", g_checks, g_fail, now() - t0, 10); return g_fail ? 1 : 0; }  // (that part alone)
  // (after every part: what the process keeps with the polynomials - AlgReal::roots -, to see a part that makes the next ones slower)
  auto kept = [&](const char* part) { size_t polys, rootsN, maxBits, sumBits; long long digits; AlgReal::rootCacheStats(polys, rootsN, maxBits, sumBits, digits); std::printf("  (kept after %s, at %.0f s: %zu polynomials, %zu roots; the ends of their intervals: %zu bits the longest pair, %zu in all; the narrowest interval 2^-%lld)%c", part, now() - t0, polys, rootsN, maxBits, sumBits, digits, 10); };
  testHand(); kept("testHand"); testRefused(); kept("testRefused"); testKernel(); kept("testKernel"); testCorners(); kept("testCorners"); testSurfaceEnds(); kept("testSurfaceEnds"); testSizes(); kept("testSizes"); testRandom(); kept("testRandom"); testShortcuts(); kept("testShortcuts");
  testDimple(); kept("testDimple"); testSink(); kept("testSink"); testCornerBool(); kept("testCornerBool"); testAgain(); kept("testAgain"); testFlip(); kept("testFlip");
  std::printf("cuts: %d, of them refused %d; by special planes (through an axis, a centre, a seam): %d, of them refused %d\n", g_cuts, g_cutsRefused, g_specialCuts, g_specialRefused);
  CHECK(g_cutsRefused * 5 <= g_cuts);  // (the cuts of the solids written by hand must not be refused at all: judged where they are made)
  std::printf("the largest relative differences: volume %.3g, below a plane %.3g, the two parts against the whole %.3g\n", g_worst, g_worstCut, g_worstSum);
  g_pts.end(); std::printf("%s: %d checks, %d failed  (%.1f s)\n", g_fail ? "FAILED" : "ok", g_checks, g_fail, now() - t0);
  return g_fail ? 1 : 0;
}
