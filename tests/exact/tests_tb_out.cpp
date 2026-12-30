// tests_tb_out.cpp — a B-rep of trimmed faces WRITTEN as a STEP file (tb_step_out.hpp): tbWriteStep / anyWriteStep.
//
// Every solid written here is checked three ways, none of which shares anything with the writer but the STEP parser:
//   - the referee: the volume taken from the file's surfaces and curves alone (rv2 of tools/tb/tb_tangent_step.cpp -
//     the flux of every face, its curves as the file gives them), against the solid's own volume;
//   - read back through the one entrance (anySolidsOfStep) and as trimmed faces (tbSolidsOfStepAny): the volume, the
//     number of faces, and three cuts of the solid read back against the same cuts of the solid written;
//   - the reader so far (solidsOfStep), where it reads the file at all.
// Known answers (volumes by formula; which surfaces and curves the file has), what must be refused (an empty solid,
// a curve that cannot be written within the tolerance, a solid that is not what it says - nothing is written
// silently), and random families of results of operations.
// testTurn: where the turn of a torus starts in the file (its reference direction) - no face crosses that circle
// unless it goes round the torus, judged from the display mesh of the solid.
#include "geonel/exact/tb_step_out.hpp"
#include "geonel/exact/tb_mesh.hpp"
#include "geonel/exact/ops.hpp"
#include <chrono>
#include <cstdio>
#include <fstream>
#include <functional>
#include <random>
#include <sstream>
// (the referee is a tool: its text is taken in whole, its main() under another name. Every header that it names must
//  be named above this line - a header first met inside the namespace would put the standard library into it.)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wunused-function"
namespace rvtool {
#define main tb_tangent_step_main
#include "../../tools/tb/tb_tangent_step.cpp"
#undef main
}
#pragma GCC diagnostic pop

using namespace geonel::exact;
#ifndef RANDOM_N
#define RANDOM_N 24 // how many random solids per family (`make test-fast` and `make sanitize` give a smaller number)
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
static P3 sub3(const P3& a, const P3& b) { return P3{a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
static double dotP(const P3& a, const P3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
static P3 crossP(const P3& a, const P3& b) { return P3{a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]}; }
static double lenP(const P3& a) { return std::sqrt(dotP(a, a)); }

// ---- a STEP file written by hand (the writer of tests_tb_any.cpp, the part that is needed here)
static std::string num(double v) { char buf[64]; std::snprintf(buf, sizeof buf, "%.17g", v); std::string s = buf; if (s.find_first_of(".eEn") == std::string::npos) s += "."; else if (s.find('.') == std::string::npos) { const size_t e = s.find_first_of("eE"); if (e != std::string::npos) s.insert(e, "."); } return s; }
struct Sf {
  std::string out = "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('hand.step','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));\nENDSEC;\nDATA;\n";
  int next = 1;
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
  int bezier(const std::vector<P3>& c) { std::string p; for (const P3& x : c) p += (p.empty() ? "" : ",") + ref(pt(x)); const std::string m = std::to_string(c.size());
    return add("B_SPLINE_CURVE_WITH_KNOTS(''," + std::to_string(c.size() - 1) + ",(" + p + "),.UNSPECIFIED.,.F.,.F.,(" + m + "," + m + "),(0.,1.),.UNSPECIFIED.)"); }
  int plane(const P3& o, const P3& n) { return add("PLANE(''," + ref(axis(o, n)) + ")"); }
  int cylinder(const P3& o, const P3& z, double r) { return add("CYLINDRICAL_SURFACE(''," + ref(axis(o, z)) + "," + num(r) + ")"); }
  // z = c + sign (x^2 + y^2) / 2 over [-2, 2]^2, as one patch of degree 2 x 2 (its normal X_u x X_v looks to +z)
  int paraboloid(double c, double sign) { const double X[3] = {-2, 0, 2}, S[3] = {4, -4, 4}; std::string rows;
    for (int i = 0; i < 3; ++i) { std::string row; for (int j = 0; j < 3; ++j) row += (row.empty() ? "" : ",") + ref(pt(P3{X[i], X[j], c + sign * (S[i] + S[j]) / 2})); rows += (rows.empty() ? "(" : ",(") + row + ")"; }
    return add("B_SPLINE_SURFACE_WITH_KNOTS('',2,2,(" + rows + "),.UNSPECIFIED.,.F.,.F.,.F.,(3,3),(3,3),(0.,1.),(0.,1.),.UNSPECIFIED.)"); }
  int face(int surf, bool same, const std::vector<Loop>& loops) { std::string bounds;
    for (size_t l = 0; l < loops.size(); ++l) { std::string es; for (const auto& u : loops[l]) es += (es.empty() ? "" : ",") + ref(add("ORIENTED_EDGE('',*,*," + ref(u.first) + (u.second ? ",.T.)" : ",.F.)")));
      const int el = add("EDGE_LOOP('',(" + es + "))"); bounds += (bounds.empty() ? "" : ",") + ref(add(std::string(l == 0 ? "FACE_OUTER_BOUND" : "FACE_BOUND") + "(''," + ref(el) + ",.T.)")); }
    return add("ADVANCED_FACE('',(" + bounds + ")," + ref(surf) + (same ? ",.T.)" : ",.F.)")); }
  std::string solid(const std::vector<int>& faces) { std::string fs; for (int f : faces) fs += (fs.empty() ? "" : ",") + ref(f);
    const int sh = add("CLOSED_SHELL('',(" + fs + "))"); add("MANIFOLD_SOLID_BREP('hand'," + ref(sh) + ")"); return out + "ENDSEC;\nEND-ISO-10303-21;\n"; }
};
// the block [-1, 1]^2 from z = 0 up to the paraboloid z = 2 - (x^2 + y^2) / 2 (a B-spline surface; its four edges
// with the sides are parabolas): the volume is 8 - 4/3
static std::string paraboloidBlockFile() {
  Sf F; const double X[4] = {-1, 1, 1, -1}, Y[4] = {-1, -1, 1, 1}; int vb[4], vt[4], eb[4], et[4], ev[4]; P3 b[4], t[4];
  for (int i = 0; i < 4; ++i) { b[i] = P3{X[i], Y[i], 0}; t[i] = P3{X[i], Y[i], 1}; vb[i] = F.vertex(b[i]); vt[i] = F.vertex(t[i]); }
  for (int i = 0; i < 4; ++i) { const int j = (i + 1) % 4; eb[i] = F.edge(vb[i], vb[j], F.line(b[i], b[j])); ev[i] = F.edge(vb[i], vt[i], F.line(b[i], t[i]));
    et[i] = F.edge(vt[i], vt[j], F.bezier({t[i], P3{(X[i] + X[j]) / 2, (Y[i] + Y[j]) / 2, 2}, t[j]})); }
  std::vector<int> faces{F.face(F.plane(P3{0, 0, 0}, P3{0, 0, -1}), true, {{{eb[3], false}, {eb[2], false}, {eb[1], false}, {eb[0], false}}}), F.face(F.paraboloid(2, -1), true, {{{et[0], true}, {et[1], true}, {et[2], true}, {et[3], true}}})};
  for (int i = 0; i < 4; ++i) { const int j = (i + 1) % 4; const P3 n{(X[i] + X[j]) / 2, (Y[i] + Y[j]) / 2, 0}; faces.push_back(F.face(F.plane(b[i], n), true, {{{eb[i], true}, {ev[j], true}, {et[i], false}, {ev[i], false}}})); }
  return F.solid(faces);
}
// a cylinder of radius 1 from z = 0 to z = 3 with a dome of a paraboloid at either end: the volume is 3 pi + 2 pi / 4
static std::string capsuleFile() {
  Sf F; const P3 A{1, 0, 0}, B{1, 0, 3}; const int vA = F.vertex(A), vB = F.vertex(B);
  const int e0 = F.edge(vA, vA, F.circle(P3{0, 0, 0}, P3{0, 0, 1}, P3{1, 0, 0}, 1)), e1 = F.edge(vB, vB, F.circle(P3{0, 0, 3}, P3{0, 0, 1}, P3{1, 0, 0}, 1)), eS = F.edge(vA, vB, F.line(A, B));
  return F.solid({F.face(F.cylinder(P3{0, 0, 0}, P3{0, 0, 1}, 1), true, {{{e0, true}, {eS, true}, {e1, false}, {eS, false}}}), F.face(F.paraboloid(3.5, -1), true, {{{e1, true}}}), F.face(F.paraboloid(-0.5, 1), false, {{{e0, false}}})});
}
// a dome: the curve (r, z) of the control points (1, 0), (1, 3/5), (1/2, 1), (0, 1) turned about the z axis, on the
// disc of radius 1 - a rational B-spline surface that closes round the axis (two half turns) and ends in one point,
// the pole (0, 0, 1); its face has the pole inside (a VERTEX_LOOP) and one edge, the circle. The volume is
// pi * 2801 / 4200 (the integral of r^2 dz along the curve).
static std::string domeFile() {
  Sf F; const double R[4] = {1, 1, 0.5, 0}, Z[4] = {0, 0.6, 1, 1}, CX[7] = {1, 1, -1, -1, -1, 1, 1}, CY[7] = {0, 2, 2, 0, -2, -2, 0}, W[7] = {1, 1.0 / 3, 1.0 / 3, 1, 1.0 / 3, 1.0 / 3, 1};
  std::string rows, ws;
  for (int i = 0; i < 4; ++i) { std::string row, w; for (int j = 0; j < 7; ++j) { row += (row.empty() ? "" : ",") + Sf::ref(F.pt(P3{R[i] * CX[j], R[i] * CY[j], Z[i]})); w += (w.empty() ? "" : ",") + num(W[j]); } rows += (rows.empty() ? "(" : ",(") + row + ")"; ws += (ws.empty() ? "(" : ",(") + w + ")"; }
  const int dome = F.add("(BOUNDED_SURFACE()B_SPLINE_SURFACE(3,3,(" + rows + "),.UNSPECIFIED.,.F.,.T.,.F.)B_SPLINE_SURFACE_WITH_KNOTS((4,4),(4,3,4),(0.,1.),(0.,1.,2.),.UNSPECIFIED.)GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_SURFACE((" + ws + "))REPRESENTATION_ITEM('')SURFACE())");
  const int vA = F.vertex(P3{1, 0, 0}), vP = F.vertex(P3{0, 0, 1}), e0 = F.edge(vA, vA, F.circle(P3{0, 0, 0}, P3{0, 0, 1}, P3{1, 0, 0}, 1));
  const int oe = F.add("ORIENTED_EDGE('',*,*," + Sf::ref(e0) + ",.T.)"), el = F.add("EDGE_LOOP('',(" + Sf::ref(oe) + "))"), ob = F.add("FACE_OUTER_BOUND(''," + Sf::ref(el) + ",.T.)");
  const int vl = F.add("VERTEX_LOOP(''," + Sf::ref(vP) + ")"), vb = F.add("FACE_BOUND(''," + Sf::ref(vl) + ",.T.)");
  const int fd = F.add("ADVANCED_FACE('',(" + Sf::ref(vb) + "," + Sf::ref(ob) + ")," + Sf::ref(dome) + ",.F.)");
  return F.solid({fd, F.face(F.plane(P3{0, 0, 0}, P3{0, 0, -1}), true, {{{e0, false}}})});
}
// the integral of 2 - (x^2 + y^2) / 2 - z0 over the rectangle [a, b] x [c, d]
static double underParaboloid(double a, double b, double c, double d, double z0 = 0) { return (2 - z0) * (b - a) * (d - c) - (b * b * b - a * a * a) * (d - c) / 6 - (d * d * d - c * c * c) * (b - a) / 6; }

static MixedSolid boxM(Q x0, Q y0, Q z0, Q x1, Q y1, Q z1) { return toMixed(makeBox(x0, y0, z0, x1, y1, z1)); }
static MixedSolid cylZ(Q x, Q y, Q r, Q z0, Q z1) { return toMixed(CylinderSolid{Cylinder{V3(x, y, q(0)), V3(q(0), q(0), q(1)), r * r}, z0, z1}); }
static int vertexAt(const MixedSolid& m, double x, double y, double z) {
  for (size_t i = 0; i < m.verts.size(); ++i) if (std::fabs(m.verts[i].p[0] - x) + std::fabs(m.verts[i].p[1] - y) + std::fabs(m.verts[i].p[2] - z) < 1e-9) return (int)i;
  return -1;
}
static int circleAt(const MixedSolid& m, double z, double rad) {
  for (size_t i = 0; i < m.conics.size(); ++i) { const Conic& k = m.conics[i]; if (k.type == ConicType::Circle && std::fabs(k.center[2].toDouble() - z) < 1e-12 && std::fabs(std::sqrt(k.semiMinor2.toDouble()) - rad) < 1e-12) { for (const MFace& f : m.faces) for (const auto& l : f.loops) for (const HalfEdge& e : l) if (e.kind == EKind::Closed && e.conic == (int)i) return (int)i; } }
  return -1;
}
static TbSolid tbOf(const MixedSolid& m) { TbSolid T; std::string why; if (!tbOfMixed(m, T, why)) { CHECK(false); std::printf("  (not as trimmed faces: %s)\n", why.c_str()); } return T; }
static TbSolid readTbText(const std::string& text) { const std::vector<LooseBrep> bs = readStep(text); TbSolid T; TbReadInfo info; CHECK(bs.size() == 1 && tbSolidOfBrepAny(bs[0], 1e-5, T, info)); return T; }
static size_t countOf(const std::string& text, const char* word) { size_t n = 0; const std::string w = std::string("=") + word + "("; for (size_t p = text.find(w); p != std::string::npos; p = text.find(w, p + 1)) ++n; return n; }

// ---------------------------------------------------------------- one solid there and back
struct Tally { int written = 0, refused = 0, back = 0, backRefused = 0, old = 0, cuts = 0, cutsRefused = 0, cutsOneRefused = 0;
  int noReferee = 0; double worstRef = 0, worstRefFree = 0, worstBack = 0, worstBackTangent = 0, worstCut = 0, worstCutTangent = 0, worstOld = 0, worstSpline = 0, worstConic = 0, worstSurface = 0; size_t splineEdges = 0, spans = 0, kinds[6] = {0, 0, 0, 0, 0, 0}, curves[4] = {0, 0, 0, 0}; };
static Tally g_all;
static void checkUncertainty(const TbStepReport& R, const std::string& text);  // (below: the accuracy the file states)
struct Want { double known = -1;       // the volume by formula (< 0: not given)
  double epsKnown = 1e-9;              // ... and how near the solid's own volume is to it
  double epsRef = 1e-9, epsRefFree = 1e-8;  // the referee: a file without / with faces on a B-spline surface or edges on a spline (the writer's splines are within 1e-9 of the size of their curves; 2e-5 until 2026-12-10, when the referee summed such faces line by line - the worst measured went from 8.0e-8 to 9.7e-10)
  double epsBack = 1e-9;               // read back
  double epsAny = -1;                  // > 0: read back through the one entrance, and by the reader so far (else as epsBack)
  bool cuts = true; bool mustRead = true;
  bool referee = true;  // (see below)
  bool refereeMay = false; };  // true: the referee may say that it does not cover a face (bad) - a face round a torus within one closed edge; where it says nothing, its volume is held to  // false: a file with a face round a pole of its surface - the referee does not cover such a face (it says so: bad). Its volume is checked by the readers alone.
// returns the report; `text` gets the file
static bool trip(const char* name, const TbSolid& T, const Want& w, TbStepReport& R, std::string& text, bool say = true) {
  const double V0 = tbVolume(T).mean(); Tally& A = g_all; const int fail0 = g_fail;
  if (w.known >= 0) CHECK(std::fabs(V0 - w.known) <= w.epsKnown * w.known);
  try { text = tbWriteStep(T, name, &R); } catch (const BoolError& e) { ++A.refused; CHECK(false); std::printf("  %s: not written: %s\n", name, e.what()); return false; }
  ++A.written;
  // The writer finds every face of the solid one part - as the kernel made it (tbSplitRegions, 2026-12-19; before that
  // day 14 of the 66 solids named in this suite had a face the writer wrote as two or more). Since 2026-12-21 the
  // writer asks the same proof (faceRings, innerRings) and no longer the display mesh: this is one way, not two - the
  // second witness is the file read back (below, and tbStepReadBack in testParts).
  CHECK(R.splitFaces == 0 && R.faces == R.tbFaces); if (R.splitFaces != 0) std::printf("  %s: the writer found %zu faces of the solid in several parts\n", name, R.splitFaces);
  // what the report says is what the file has
  CHECK(countOf(text, "ADVANCED_FACE") == R.faces && countOf(text, "EDGE_CURVE") == R.edges && countOf(text, "VERTEX_POINT") == R.vertices);
  CHECK(countOf(text, "MANIFOLD_SOLID_BREP") + countOf(text, "BREP_WITH_VOIDS") == R.solids);
  CHECK(countOf(text, "PLANE") == R.surfaces[0] && countOf(text, "CYLINDRICAL_SURFACE") == R.surfaces[1] && countOf(text, "SPHERICAL_SURFACE") == R.surfaces[2] && countOf(text, "CONICAL_SURFACE") == R.surfaces[3] && countOf(text, "TOROIDAL_SURFACE") == R.surfaces[4]);
  CHECK(countOf(text, "LINE") == R.curves[0] && countOf(text, "CIRCLE") == R.curves[1] && countOf(text, "ELLIPSE") == R.curves[2] && countOf(text, "B_SPLINE_CURVE_WITH_KNOTS") == R.curves[3]);
  CHECK(R.splineError <= 1e-9 * R.size && R.conicError <= 1e-11 * R.size && R.surfaceError <= 1e-11 * R.size && R.vertexError <= 1e-9 * R.size && R.pairError <= 1e-9 * R.size);
  checkUncertainty(R, text);
  for (int k = 0; k < 6; ++k) A.kinds[k] += R.surfaces[k];
  for (int k = 0; k < 4; ++k) A.curves[k] += R.curves[k];
  A.splineEdges += R.curves[3]; A.spans += R.splineSpans; A.worstSpline = std::max(A.worstSpline, R.splineError / R.size); A.worstConic = std::max(A.worstConic, R.conicError / R.size); A.worstSurface = std::max(A.worstSurface, R.surfaceError / R.size);
  // the referee
  const bool free = R.surfaces[5] > 0 || R.curves[3] > 0; double vRef = 0; int bad = 0; size_t nb = 0;
  try { const std::vector<LooseBrep> bs = readStep(text); nb = bs.size(); for (const LooseBrep& b : bs) { const rvtool::rv2::Result r = rvtool::rv2::volume(b, false, false); vRef += r.V; bad += r.bad; } }
  catch (const std::exception& e) { CHECK(false); std::printf("  %s: the referee: %s\n", name, e.what()); }
  const double relRef = std::fabs(vRef - V0) / std::fabs(V0);
  if (w.refereeMay && bad > 0) { CHECK(nb == R.solids); ++A.noReferee; }
  else if (w.referee) { CHECK(nb == R.solids && bad == 0 && relRef <= (free ? w.epsRefFree : w.epsRef));
    (free ? A.worstRefFree : A.worstRef) = std::max(free ? A.worstRefFree : A.worstRef, relRef); }
  else { CHECK(nb == R.solids && bad > 0); ++A.noReferee; }  // (were it to cover the face one day, this says so: then it is to be asked)
  // read back through the one entrance
  double vAny = 0; size_t nAny = 0, okAny = 0; std::string whyAny;
  try { for (const AnyRead& r : anySolidsOfStep(text)) { ++nAny; if (r.ok) { ++okAny; vAny += anyVolume(r.solid); } else if (whyAny.empty()) whyAny = r.why + " | " + r.tb.why + " | " + r.tb.whyTangent; } }
  catch (const std::exception& e) { whyAny = e.what(); }
  const bool anyRead = nAny > 0 && okAny == nAny; const double relAny = anyRead ? std::fabs(vAny - V0) / std::fabs(V0) : -1;
  // ... and as trimmed faces: the faces, the cuts
  double vTb = 0; size_t nTb = 0, okTb = 0, fTb = 0; std::vector<TbRead> back; std::string whyTb;
  try { back = tbSolidsOfStepAny(text); for (const TbRead& r : back) { ++nTb; if (r.ok) { ++okTb; vTb += tbVolume(r.solid).mean(); fTb += tbCounts(r.solid).faces; } else if (whyTb.empty()) whyTb = r.tb.why + " | " + r.tb.whyTangent; } }
  catch (const std::exception& e) { whyTb = e.what(); }
  const bool tbRead = nTb > 0 && okTb == nTb; const double relTb = tbRead ? std::fabs(vTb - V0) / std::fabs(V0) : -1;
  if (w.mustRead) { CHECK(anyRead); CHECK(tbRead); }
  // the reader so far (which the entrance tries first) keeps a trimming curve on a free-form surface within its own
  // tolerance (1e-6 of the size), not exactly: its volume of such a file is held to 1e-7, not to epsBack (a cap of the
  // paraboloid cut by a plane came back 4.4e-9 off with RANDOM_N=2, 2026-12-09; read as trimmed faces it is 6e-12 off)
  const double epsOld = R.surfaces[5] > 0 ? std::max(w.epsBack, 1e-7) : w.epsBack;
  if (anyRead) { CHECK(nAny == R.solids && relAny <= (w.epsAny > 0 ? w.epsAny : epsOld)); A.worstBack = std::max(A.worstBack, relAny); }
  // (A solid with tangent edges read as trimmed faces: that reader puts the numbers of the file anew so that the faces
  //  touch exactly - a radius, a point moved by parts in 1e-9 of the size. Measured here: the same file read by the
  //  reader so far gives the volume to 1e-13, read as trimmed faces to 2.3e-9. So the bound for that reading is 1e-8.)
  const double epsTb = tbHasTangent(T) ? std::max(w.epsBack, 1e-8) : w.epsBack;
  if (tbRead) { CHECK(nTb == R.solids && relTb <= epsTb && fTb == R.faces); (tbHasTangent(T) ? A.worstBackTangent : A.worstBack) = std::max(tbHasTangent(T) ? A.worstBackTangent : A.worstBack, relTb); }
  if (anyRead && tbRead) ++A.back; else { ++A.backRefused; std::printf("  %s: not read back: %s\n", name, (anyRead ? whyTb : whyAny).substr(0, 300).c_str()); }
  // three cuts of the solid read back against the same cuts of the solid written
  double worstCut = 0; int nc = 0, ncRef = 0;
  if (w.cuts && tbRead && nTb == 1) for (int ax = 0; ax < 3; ++ax) {
    V3 n(q(0), q(0), q(0)); n[ax] = q(1); const Q d = Q::fromDouble(R.lo[ax] + (R.hi[ax] - R.lo[ax]) * (0.41 + 0.07 * ax)); double a[2] = {0, 0}, b[2] = {0, 0}; bool ca = false, cb = false;
    try { const auto p = tbCut(T, n, d); for (size_t i = 0; i < 2; ++i) a[i] = p[i].faces.empty() ? 0 : tbVolume(p[i]).mean(); ca = true; } catch (const BoolError&) {}
    try { const auto p = tbCut(back[0].solid, n, d); for (size_t i = 0; i < 2; ++i) b[i] = p[i].faces.empty() ? 0 : tbVolume(p[i]).mean(); cb = true; } catch (const BoolError&) {}
    if (ca && cb) { const double r = std::max(std::fabs(a[0] - b[0]), std::fabs(a[1] - b[1])) / std::fabs(V0); CHECK(r <= epsTb); worstCut = std::max(worstCut, r); ++nc; ++A.cuts; (tbHasTangent(T) ? A.worstCutTangent : A.worstCut) = std::max(tbHasTangent(T) ? A.worstCutTangent : A.worstCut, r); }
    else if (!ca && !cb) { ++ncRef; ++A.cutsRefused; } else { ++A.cutsOneRefused; std::printf("  %s: the cut across axis %d is %s for the solid written and %s for the solid read back\n", name, ax, ca ? "made" : "refused", cb ? "made" : "refused"); }
  }
  // the reader so far
  double relOld = -1;
  try { double v = 0; const std::vector<MixedSolid> ms = solidsOfStep(text, 1e-6 * R.size); for (const MixedSolid& m : ms) v += volume(m); if (ms.size() == R.solids) { relOld = std::fabs(v - V0) / std::fabs(V0); CHECK(relOld <= (w.epsAny > 0 ? w.epsAny : epsOld)); ++A.old; A.worstOld = std::max(A.worstOld, relOld); } }
  catch (const std::exception&) {}
  if (say || g_fail != fail0) { std::printf("  %-44s %zu faces (%zu), %zu edges, %zu vertices; planes %zu cyl %zu sph %zu cone %zu torus %zu free %zu; line %zu circle %zu ellipse %zu spline %zu (%zu spans, %.1e)\n", name, R.faces, R.tbFaces, R.edges, R.vertices,
      R.surfaces[0], R.surfaces[1], R.surfaces[2], R.surfaces[3], R.surfaces[4], R.surfaces[5], R.curves[0], R.curves[1], R.curves[2], R.curves[3], R.splineSpans, R.splineError / R.size);
    std::printf("  %-44s referee %.1e; read back %.1e (entrance) %.1e (trimmed faces, %zu faces); %d cuts within %.1e (%d refused by both); the reader so far: %s", "", relRef, relAny, relTb, fTb, nc, worstCut, ncRef, relOld < 0 ? "does not read it" : "");
    if (relOld >= 0) std::printf("%.1e", relOld);
    std::printf("\n"); }
  return true;
}

// ---------------------------------------------------------------- known answers
static void testKnown() {
  std::printf("[known answers: the volume by formula, what the file has, the referee, read back]\n");
  TbStepReport R; std::string text; Want w;
  // a box: 6 planes, 12 lines, 8 vertices
  try { const TbSolid T = tbBox(V3(q(0), q(0), q(0)), V3(q(3), q(2), q(1))); w = Want(); w.known = 6;
    if (trip("a box", T, w, R, text)) { CHECK(R.faces == 6 && R.edges == 12 && R.vertices == 8 && R.surfaces[0] == 6 && R.curves[0] == 12 && R.solids == 1 && R.voids == 0 && R.splitFaces == 0);
      CHECK(text.find("MANIFOLD_SOLID_BREP") != std::string::npos && text.find("ISO-10303-21;") == 0 && text.find("END-ISO-10303-21;") != std::string::npos); } } catch (const std::exception& e) { CHECK(false); std::printf("  THREW: %s\n", e.what()); }
  // a corner cut off a box: a pyramid on a triangle (1.5 * 1 * 0.5 / 6)
  try { const auto p = tbCut(tbBox(V3(q(0), q(0), q(0)), V3(q(3), q(2), q(1))), V3(q(2), q(3), q(6)), q(3)); w = Want(); w.known = 0.125;
    if (trip("a pyramid (a corner cut off a box)", p[0], w, R, text)) CHECK(R.faces == 4 && R.edges == 6 && R.vertices == 4 && R.surfaces[0] == 4 && R.curves[0] == 6);
    w.known = 5.875; trip("... and the rest of the box", p[1], w, R, text); CHECK(R.faces == 7); } catch (const std::exception& e) { CHECK(false); std::printf("  THREW: %s\n", e.what()); }
  // a cylinder: 2 planes, 1 cylinder, 2 circles (no seam: a closed edge runs from its vertex to its vertex)
  try { const TbSolid T = tbOf(cylZ(q(1), q(2), q(3, 2), q(-1), q(4))); w = Want(); w.known = PI * 2.25 * 5;
    if (trip("a cylinder", T, w, R, text)) CHECK(R.faces == 3 && R.edges == 2 && R.vertices == 2 && R.surfaces[0] == 2 && R.surfaces[1] == 1 && R.curves[1] == 2 && countOf(text, "VERTEX_LOOP") == 0); } catch (const std::exception& e) { CHECK(false); std::printf("  THREW: %s\n", e.what()); }
  const MixedSolid b = boxM(q(0), q(0), q(0), q(6), q(4), q(5));
  // a plate with a hole: the faces with the hole have two bounds
  try { const TbSolid T = tbOf(boolean(b, cylZ(q(3), q(2), q(1), q(-1), q(6)), Op::Difference)); w = Want(); w.known = 120 - 5 * PI;
    if (trip("a box with a hole through it", T, w, R, text)) { CHECK(R.faces == 7 && R.surfaces[0] == 6 && R.surfaces[1] == 1 && R.curves[0] == 12 && R.curves[1] == 2 && countOf(text, "FACE_BOUND") + countOf(text, "FACE_OUTER_BOUND") == 10);  // (the two planes with the hole: two bounds each; the cylinder: its two circles)
      // the results of operations on it: the two parts of a cut, and less a box
      const auto p = tbCut(T, V3(q(1), q(2), q(3)), q(13)); CHECK(g_pts.cut(T, V3(q(1), q(2), q(3)), q(13), p, "a box with a hole, cut")); w = Want(); trip("... below a plane (ellipses)", p[0], w, R, text); CHECK(R.curves[2] >= 1); trip("... above it", p[1], w, R, text);
      trip("... less a box", tbBoolean(T, tbBox(V3(q(1, 3), q(1, 7), q(2)), V3(q(7, 2), q(5, 2), q(6))), Op::Difference), w, R, text);
      trip("... and a box", tbBoolean(T, tbBox(V3(q(1, 3), q(1, 7), q(2)), V3(q(7, 2), q(5, 2), q(6))), Op::Intersection), w, R, text);
      trip("... with a box", tbBoolean(T, tbBox(V3(q(1, 3), q(1, 7), q(2)), V3(q(9), q(5, 2), q(6))), Op::Union), w, R, text); } } catch (const std::exception& e) { CHECK(false); std::printf("  THREW: %s\n", e.what()); }
  try { w = Want(); w.known = 120 - 2 * PI / 3; if (trip("a box with a round pocket", tbOf(boolean(b, toMixed(BallSolid{Sphere{V3(q(3), q(2), q(5)), q(1)}}), Op::Difference)), w, R, text)) CHECK(R.surfaces[2] == 1 && R.curves[1] == 1 && !R.meshed); }  /* (the flat face with the hole is one region by its rings in the plane: no display mesh is asked) */ catch (const std::exception& e) { CHECK(false); std::printf("  THREW: %s\n", e.what()); }
  try { w = Want(); w.known = 120 + 2 * PI; if (trip("a box with a boss", tbOf(boolean(b, cylZ(q(3), q(2), q(1), q(3), q(7)), Op::Union)), w, R, text)) CHECK(R.surfaces[1] == 1 && R.curves[1] == 2); } catch (const std::exception& e) { CHECK(false); std::printf("  THREW: %s\n", e.what()); }
  try { w = Want(); if (trip("a box with a conical hole", tbOf(boolean(b, toMixed(ConeSolid{Cone{V3(q(3), q(2), q(-2)), V3(q(0), q(0), q(1)), q(1, 16)}, q(1), q(8)}), Op::Difference)), w, R, text)) CHECK(R.surfaces[3] == 1 && R.curves[1] == 2); } catch (const std::exception& e) { CHECK(false); std::printf("  THREW: %s\n", e.what()); }
  // a void: BREP_WITH_VOIDS, the whole sphere with a VERTEX_LOOP
  try { w = Want(); w.known = 120 - 4 * PI / 3; if (trip("a box with a void (a whole sphere)", tbOf(boolean(b, toMixed(BallSolid{Sphere{V3(q(3), q(2), q(5, 2)), q(1)}}), Op::Difference)), w, R, text))
      CHECK(R.voids == 1 && R.solids == 1 && countOf(text, "BREP_WITH_VOIDS") == 1 && countOf(text, "ORIENTED_CLOSED_SHELL") == 1 && countOf(text, "VERTEX_LOOP") == 1); } catch (const std::exception& e) { CHECK(false); std::printf("  THREW: %s\n", e.what()); }
  try { w = Want(); w.known = 4 * PI * 8 / 3; w.cuts = true; if (trip("a ball", tbOf(toMixed(BallSolid{Sphere{V3(q(1), q(2), q(3)), q(4)}})), w, R, text)) CHECK(R.faces == 1 && R.edges == 0 && R.surfaces[2] == 1 && countOf(text, "VERTEX_LOOP") == 1); } catch (const std::exception& e) { CHECK(false); std::printf("  THREW: %s\n", e.what()); }
  try { w = Want(); w.known = 2 * PI * PI * 3; if (trip("a ring", tbOf(toMixed(TorusSolid{Torus{V3(q(1), q(2), q(3)), V3(q(0), q(0), q(1)), q(3), q(1)}})), w, R, text)) CHECK(R.faces == 1 && R.surfaces[4] == 1); } catch (const std::exception& e) { CHECK(false); std::printf("  THREW: %s\n", e.what()); }
  try { w = Want(); w.known = PI * 4 * 4 / 3; trip("a cone to its tip", tbOf(toMixed(ConeSolid{Cone{V3(q(0), q(0), q(0)), V3(q(0), q(0), q(1)), q(1, 4)}, q(0), q(4)})), w, R, text); CHECK(R.surfaces[3] == 1); } catch (const std::exception& e) { CHECK(false); std::printf("  THREW: %s\n", e.what()); }
  try { w = Want(); trip("a ball cut by a box", tbOf(boolean(toMixed(BallSolid{Sphere{V3(q(0), q(0), q(0)), q(9)}}), boxM(q(-1), q(-1), q(-1), q(5), q(5), q(5)), Op::Intersection)), w, R, text); CHECK(R.surfaces[2] == 1 && R.curves[1] >= 3); } catch (const std::exception& e) { CHECK(false); std::printf("  THREW: %s\n", e.what()); }
  // a cone cut by a plane parallel to its axis: a hyperbola - no line, circle or ellipse: a spline with its measured distance
  try { const TbSolid K = tbOf(boolean(b, toMixed(ConeSolid{Cone{V3(q(3), q(2), q(-2)), V3(q(0), q(0), q(1)), q(1, 16)}, q(1), q(8)}), Op::Difference)); const auto p = tbCut(K, V3(q(1), q(0), q(0)), q(10, 3));
    w = Want(); if (trip("a conical hole cut along its axis (hyperbolas)", p[0], w, R, text)) CHECK(R.curves[3] >= 1 && R.splineError > 0 && R.splineError <= 1e-9 * R.size); } catch (const std::exception& e) { CHECK(false); std::printf("  THREW: %s\n", e.what()); }
  // tangent edges: a box with a rounded edge - the edge where the faces touch is ONE edge of the file, used by both
  try { const MixedSolid B = boxM(q(0), q(0), q(0), q(4), q(4), q(2)); const TbSolid T = tbOf(filletEdge(B, vertexAt(B, 0, 0, 0), vertexAt(B, 0, 0, 2), q(1)));
    w = Want(); w.known = 32 - (1 - PI / 4) * 2; CHECK(tbHasTangent(T));
    if (trip("a box with a rounded edge (tangent edges)", T, w, R, text)) { CHECK(R.faces == 7 && R.edges == 15 && R.vertices == 10 && R.surfaces[0] == 6 && R.surfaces[1] == 1 && R.curves[0] == 13 && R.curves[1] == 2);
      trip("... less a box over a tangent edge", tbBoolean(T, tbBox(V3(q(-1), q(1, 2), q(1, 2)), V3(q(1, 3), q(7, 4), q(3, 2))), Op::Difference), Want(), R, text);
      trip("... and that box", tbBoolean(T, tbBox(V3(q(-1), q(1, 2), q(1, 2)), V3(q(1, 3), q(7, 4), q(3, 2))), Op::Intersection), Want(), R, text);
      const auto p = tbCut(T, V3(q(1), q(1), q(1)), q(7, 2)); trip("... below a slanted plane", p[0], Want(), R, text); trip("... above it", p[1], Want(), R, text); } } catch (const std::exception& e) { CHECK(false); std::printf("  THREW: %s\n", e.what()); }
  // closed tangent edges: a shaft with its upper rim rounded
  try { const MixedSolid s = cylZ(q(0), q(0), q(2), q(0), q(3)); const TbSolid T = tbOf(filletRim(s, circleAt(s, 3, 2), q(1, 2))); CHECK(tbHasTangent(T));
    w = Want(); if (trip("a shaft with a rounded rim (closed tangent edges)", T, w, R, text)) CHECK(R.surfaces[4] == 1 && R.surfaces[1] == 1 && R.curves[1] == 3 && R.edges == 3); } catch (const std::exception& e) { CHECK(false); std::printf("  THREW: %s\n", e.what()); }
  // free-form faces
  try { const TbSolid T = readTbText(paraboloidBlockFile()); w = Want(); w.known = 8 - 4.0 / 3; w.epsKnown = 1e-9;
    if (trip("the block under a paraboloid (a free-form lid)", T, w, R, text)) { CHECK(R.surfaces[5] == 1 && R.surfaces[0] == 5 && countOf(text, "B_SPLINE_SURFACE_WITH_KNOTS") == 1);
      const auto p = tbCut(T, V3(q(1), q(2), q(5)), q(5)); w = Want(); trip("... below a slanted plane", p[0], w, R, text); trip("... above it", p[1], w, R, text);
      const TbSolid B = tbBox(V3(q(-1, 2), q(-2, 5), q(1, 2)), V3(q(1, 2), q(3, 5), q(3))); const double VI = underParaboloid(-0.5, 0.5, -0.4, 0.6, 0.5);
      w = Want(); w.known = VI; trip("... and a box", tbBoolean(T, B, Op::Intersection), w, R, text);
      w = Want(); w.known = 8 - 4.0 / 3 - VI; trip("... less that box (a pocket)", tbBoolean(T, B, Op::Difference), w, R, text);
      w = Want(); w.known = 8 - 4.0 / 3 + 2.5 - VI; trip("... with that box", tbBoolean(T, B, Op::Union), w, R, text); } } catch (const std::exception& e) { CHECK(false); std::printf("  THREW: %s\n", e.what()); }
  try { const TbSolid T = readTbText(capsuleFile()); w = Want(); w.known = 3 * PI + PI / 2; w.epsKnown = 1e-9;
    if (trip("the capsule (a cylinder, two free-form domes)", T, w, R, text)) CHECK(R.surfaces[5] == 2 && R.surfaces[1] == 1 && R.curves[1] == 2); } catch (const std::exception& e) { CHECK(false); std::printf("  THREW: %s\n", e.what()); }
  // a face round a pole of its free-form surface, all its edges on one side of an iso-line: the dome less a box whose
  // top (z = 1/2) cuts the dome along an iso-line. The face goes on above that edge, round the pole, with no edge
  // there. (The writer cut the surface off at that edge - a wrong file, found on a real part, 00000021: with the rule
  // before, "less that box" and "with that box" here are not read back - "a face reaches beyond the border of its
  // surface". The surface is cut only towards a border that is a curve of its own.)
  try { const TbSolid T = readTbText(domeFile()); w = Want(); w.known = PI * 2801 / 4200; w.epsKnown = 1e-9; w.referee = false; Want pole; pole.referee = false;
    if (trip("a dome (a free-form surface that closes and ends in a pole)", T, w, R, text)) { CHECK(R.surfaces[5] == 1 && R.surfaces[0] == 1 && R.faces == 2);
      const auto p = tbCut(T, V3(q(0), q(0), q(1)), q(1, 2)); w = Want(); trip("... below z = 1/2 (an edge along an iso-line)", p[0], w, R, text); trip("... above it (the pole)", p[1], pole, R, text);
      const double vd = tbVolume(T).mean(), vb = 2.5 * (2.0 / 3) * 1.5; const TbSolid B = tbBox(V3(q(1, 2), q(-1, 3), q(-1)), V3(q(3), q(1, 3), q(1, 2)));
      const TbSolid D = tbBoolean(T, B, Op::Difference), U = tbBoolean(T, B, Op::Union), I = tbBoolean(T, B, Op::Intersection);
      const bool rd = trip("... less a box with its top along an iso-line (the face goes on round the pole)", D, pole, R, text); CHECK(rd && R.surfaces[5] == 1);
      const bool ru = trip("... with that box", U, pole, R, text); CHECK(ru && R.surfaces[5] == 1);
      const bool ri = trip("... and that box", I, Want(), R, text); CHECK(ri);
      // (the referee covers the part without the pole - "and that box", "below z = 1/2" - and the three results fit
      //  each other; the solids with the pole are read back by both readers)
      const double vD = tbVolume(D).mean(), vU = tbVolume(U).mean(), vI = tbVolume(I).mean(); CHECK(std::fabs(vD + vI - vd) <= 1e-9 * vd && std::fabs(vU - vd - vb + vI) <= 1e-9 * vU); CHECK(g_pts.ops(T, B, &U, &I, &D, "a dome and a box with its top along an iso-line")); } } catch (const std::exception& e) { CHECK(false); std::printf("  THREW: %s\n", e.what()); }
  // several pieces in one solid: the two prongs of a fork, cut off - two MANIFOLD_SOLID_BREPs
  try { const TbSolid U = tbOf(boolean(b, boxM(q(2), q(-1), q(2), q(4), q(5), q(6)), Op::Difference)); const auto p = tbCut(U, V3(q(0), q(0), q(1)), q(3));
    w = Want(); w.known = 32; w.cuts = false; if (trip("the two prongs of a fork (two pieces)", p[1], w, R, text)) CHECK(R.solids == 2 && countOf(text, "MANIFOLD_SOLID_BREP") == 2 && R.faces == 12); } catch (const std::exception& e) { CHECK(false); std::printf("  THREW: %s\n", e.what()); }
  // a solid of the reader so far goes out by the writer so far
  try { const MixedSolid m = boolean(b, cylZ(q(3), q(2), q(1), q(-1), q(6)), Op::Difference); CHECK(anyWriteStep(AnySolid(m)) == writeStep(m));
    TbStepReport r2; const std::string t2 = anyWriteStep(AnySolid(tbOf(m)), "part", &r2); CHECK(r2.faces == 7 && countOf(t2, "ADVANCED_FACE") == 7); } catch (const std::exception& e) { CHECK(false); std::printf("  THREW: %s\n", e.what()); }
}

// ---------------------------------------------------------------- the ways of boolean() in a program with this header
// tb_step_out.hpp names tb_any.hpp, and that names patch_boolean.hpp at the end of its chain (step_tb_tangent.hpp ->
// step_tb.hpp -> step_trimmed.hpp -> patch_boolean.hpp). patch_boolean.hpp gives boolean() two more ways "wherever
// this header is included" (its last lines set freeformBoolean(), freeformTag() and prismBooleanWay() of mixed.hpp
// when the program starts), and with them a pair with curved surfaces that both the generic engine and the way
// through boxes can take goes through the boxes first (detail::boxesFirst(), since 2026-12-02). So the same call
// gives another solid for the same set than in a program without the header: a torus less a ball has 5 faces by the
// generic engine (exact vertices) and 22 through the boxes (faces of NURBS patches, vertices in boxes; it keeps its
// recipe). Both are that set: closed, one shell, genus 1, the same volume. The exact way stays open by the switch.
static void testWaysOfBoolean() {
  std::printf("the ways of boolean() in a program that includes the writer\n");
  try {
    const V3 O(q(0), q(0), q(0)), Z(q(0), q(0), q(1));
    const MixedSolid T = toMixed(TorusSolid{Torus{O, Z, q(2), q(1, 2)}}), B = toMixed(BallSolid{Sphere{V3(q(2), q(0), q(1, 2)), q(1, 4)}});
    CHECK(freeformBoolean() != nullptr && freeformTag() != nullptr && prismBooleanWay() != nullptr && detail::boxesFirst());
    const EngineStats e0 = g_engine; const MixedSolid a = boolean(T, B, Op::Difference); const EngineStats e1 = g_engine;
    struct Off { bool was; Off() : was(detail::boxesFirst()) { detail::boxesFirst() = false; } ~Off() { detail::boxesFirst() = was; } };
    MixedSolid e; { Off off; e = boolean(T, B, Op::Difference); }
    const EngineStats e2 = g_engine; const MTopo ta = analyze(a), te = analyze(e); const double va = volume(a), ve = volume(e);
    std::printf("  a torus less a ball: as included %zu faces (through the boxes: %llu), volume %.12f; with boxesFirst() off %zu faces (through the boxes: %llu), volume %.12f\n", ta.F, e1.freeform - e0.freeform, va, te.F, e2.freeform - e1.freeform, ve);
    CHECK(e1.freeform - e0.freeform == 1 && hasBoxedVertices(a) && a.recipe != nullptr && ta.closed && ta.S == 1 && ta.genus == 1);
    CHECK(e2.freeform - e1.freeform == 0 && !hasBoxedVertices(e) && te.F == 5 && te.closed && te.S == 1 && te.genus == 1);
    CHECK(std::fabs(va - ve) <= 1e-9 * ve && detail::boxesFirst());
  } catch (const std::exception& e) { CHECK(false); std::printf("  THREW: %s\n", e.what()); }
}

// ---------------------------------------------------------------- what must be refused
static bool refusedAs(const char* name, const TbSolid& T, const char* stage, const TbStepOptions& opt = TbStepOptions()) {
  try { const std::string t = tbWriteStep(T, "part", nullptr, opt); std::printf("  %s: WRITTEN (%zu bytes)\n", name, t.size()); return false; }
  catch (const BoolError& e) { const bool ok = stage == nullptr || e.stage == stage; std::printf("  %-52s %s: %s\n", name, e.stage.c_str(), std::string(e.what()).substr(0, 150).c_str()); return ok; }
}
static void testRefused() {
  std::printf("[refused: nothing is written where the file would not be the solid]\n");
  CHECK(refusedAs("an empty solid", TbSolid(), "input"));
  try { anyWriteStep(AnySolid(TbSolid())); CHECK(false); } catch (const BoolError& e) { CHECK(e.stage == "input"); }
  const MixedSolid b = boxM(q(0), q(0), q(0), q(6), q(4), q(5));
  const TbSolid holed = tbOf(boolean(b, cylZ(q(3), q(2), q(1), q(-1), q(6)), Op::Difference)), box = tbBox(V3(q(0), q(0), q(0)), V3(q(3), q(2), q(1)));
  // a curve that is no line, circle or ellipse, with a tolerance that no spline of the allowed size reaches: refused, with the distance it measured
  try { const TbSolid X = readTbText(paraboloidBlockFile());
    TbStepOptions o; o.spline = 1e-30; o.splineMost = 1e-30; CHECK(refusedAs("a spline that cannot be as near as asked", X, "unsupported", o));
    TbStepOptions o2; o2.spline = 1e-6; o2.splineMost = 1e-5; TbStepReport R; const std::string t = tbWriteStep(X, "part", &R, o2); CHECK(R.splineError <= 1e-6 * R.size && R.splineError > 1e-12 * R.size);  // (asked for less: fewer spans, and the distance is told)
    TbStepReport R9; tbWriteStep(X, "part", &R9); CHECK(R9.splineSpans > R.splineSpans && R9.splineError < R.splineError);
    std::printf("  (the same solid asked for 1e-6 of its size: %zu spans, %.1e; for 1e-9: %zu spans, %.1e)\n", R.splineSpans, R.splineError / R.size, R9.splineSpans, R9.splineError / R9.size); } catch (const std::exception& e) { CHECK(false); std::printf("  THREW: %s\n", e.what()); }
  // a solid that is not what it says
  try { TbSolid T = box; T.faces.pop_back(); CHECK(refusedAs("a box without one of its faces", T, nullptr)); } catch (const std::exception& e) { CHECK(false); std::printf("  THREW: %s\n", e.what()); }
  try { TbSolid T = box; T.faces[0].uses.pop_back(); CHECK(refusedAs("a face without one of its edges", T, nullptr)); } catch (const std::exception& e) { CHECK(false); std::printf("  THREW: %s\n", e.what()); }
  try { TbSolid T = box; T.faces[0].uses[0].side = -T.faces[0].uses[0].side; CHECK(refusedAs("a face on the other side of one of its edges", T, nullptr)); } catch (const std::exception& e) { CHECK(false); std::printf("  THREW: %s\n", e.what()); }
  try { TbSolid T = box; T.faces[2].sign = -T.faces[2].sign; CHECK(refusedAs("a face that looks inward", T, nullptr)); } catch (const std::exception& e) { CHECK(false); std::printf("  THREW: %s\n", e.what()); }
  try { TbSolid T = holed; T.faces.erase(T.faces.begin() + 6); CHECK(refusedAs("a box with a hole, without the face of the hole", T, nullptr)); } catch (const std::exception& e) { CHECK(false); std::printf("  THREW: %s\n", e.what()); }
  try { TbSolid T = box; T.faces[1].surf = 99; CHECK(refusedAs("a face on a surface that is not there", T, nullptr)); } catch (const std::exception& e) { CHECK(false); std::printf("  THREW: %s\n", e.what()); }
  try { TbSolid T = box; T.faces[0].uses.push_back(T.faces[0].uses[0]); CHECK(refusedAs("an edge used twice by one face", T, nullptr)); } catch (const std::exception& e) { CHECK(false); std::printf("  THREW: %s\n", e.what()); }
  try { const MixedSolid B = boxM(q(0), q(0), q(0), q(4), q(4), q(2)); TbSolid T = tbOf(filletEdge(B, vertexAt(B, 0, 0, 0), vertexAt(B, 0, 0, 2), q(1)));
    int k = -1; for (size_t e = 0; e < T.twin.size(); ++e) if (T.twin[e] >= 0) { k = (int)e; break; }
    CHECK(k >= 0); if (k >= 0) { TbSolid U = T; U.twin[(size_t)k] = -1; CHECK(refusedAs("a tangent edge whose half does not know its twin", U, nullptr)); } } catch (const std::exception& e) { CHECK(false); std::printf("  THREW: %s\n", e.what()); }
}

// ---------------------------------------------------------------- random families of results of operations
// (an operation of testRandom, judged by points before its result is written: the files judge the writer, not the operation)
static TbSolid opJudged(const TbSolid& T, const TbSolid& B, int op, const V3& n, const Q& d, const char* what) {
  if (op < 3) { const Op o = op == 0 ? Op::Union : op == 1 ? Op::Intersection : Op::Difference; const TbSolid R = tbBoolean(T, B, o); CHECK(g_pts.op(T, B, R, o, what, 4, 8)); return R; }
  const std::array<TbSolid, 2> p = tbCut(T, n, d); CHECK(g_pts.cut(T, n, d, p, what, 4, 8)); return p[(size_t)(op - 3)];
}
static void testRandom() {
  std::printf("[random: results of operations written, the referee's volume from the file alone, read back (%d per family)]\n", RANDOM_N);
  std::mt19937 rng(20261209); auto uni = [&](int a, int b) { return std::uniform_int_distribution<int>(a, b)(rng); };
  const Tally before = g_all; int made = 0, opRefused = 0; const double t0 = now();
  auto one = [&](const char* fam, int i, const std::function<TbSolid()>& make, const Want& w) {
    TbSolid T; try { T = make(); } catch (const BoolError&) { ++opRefused; return; }
    if (T.faces.empty()) return;
    ++made; char name[96]; std::snprintf(name, sizeof name, "%s %d", fam, i); TbStepReport R; std::string text; trip(name, T, w, R, text, false); };
  // (1) a plate with a hole, a pocket or a boss, and a box: u, n, -; or cut by a slanted plane
  for (int i = 0; i < RANDOM_N; ++i) {
    const int kind = uni(0, 3), op = uni(0, 4); const Q cx = q(uni(20, 40), 10), cy = q(uni(15, 25), 10), r = q(uni(5, 12), 10);
    const Q x0 = q(uni(-10, 25), 7), y0 = q(uni(-10, 15), 7), z0 = q(uni(-10, 30), 7), dx = q(uni(8, 40), 7), dy = q(uni(8, 30), 7), dz = q(uni(8, 30), 7);
    const int a = uni(-3, 3), bb = uni(-3, 3), c = uni(1, 4), d = uni(4, 14);
    Want w; w.mustRead = true;
    one("a plate with a feature", i, [&]() {
      const MixedSolid b = boxM(q(0), q(0), q(0), q(6), q(4), q(5));
      const MixedSolid m = kind == 0 ? boolean(b, cylZ(cx, cy, r, q(-1), q(6)), Op::Difference) : kind == 1 ? boolean(b, toMixed(BallSolid{Sphere{V3(cx, cy, q(5)), r * r}}), Op::Difference)
                         : kind == 2 ? boolean(b, cylZ(cx, cy, r, q(3), q(7)), Op::Union) : boolean(b, toMixed(ConeSolid{Cone{V3(cx, cy, q(-2)), V3(q(0), q(0), q(1)), q(1, 16)}, q(1), q(8)}), Op::Difference);
      TbSolid T; std::string why; if (!tbOfMixed(m, T, why)) throw BoolError("unsupported", why);
      return opJudged(T, tbBox(V3(x0, y0, z0), V3(x0 + dx, y0 + dy, z0 + dz)), op, V3(q(a), q(bb), q(c)), q(d), "testRandom"); }, w);
  }
  // (2) a box with a rounded edge (tangent edges), and a box or a plane
  for (int i = 0; i < RANDOM_N; ++i) {
    const int op = uni(0, 4); const Q r = q(uni(3, 15), 10);
    const Q x0 = q(uni(-10, 20), 7), y0 = q(uni(-10, 20), 7), z0 = q(uni(-10, 10), 7), dx = q(uni(8, 30), 7), dy = q(uni(8, 30), 7), dz = q(uni(5, 20), 7);
    const int a = uni(-3, 3), bb = uni(-3, 3), c = uni(1, 4), d = uni(2, 9);
    one("a box with a rounded edge", i, [&]() {
      const MixedSolid B = boxM(q(0), q(0), q(0), q(4), q(4), q(2)); TbSolid T; std::string why;
      if (!tbOfMixed(filletEdge(B, vertexAt(B, 0, 0, 0), vertexAt(B, 0, 0, 2), r), T, why)) throw BoolError("unsupported", why);
      return opJudged(T, tbBox(V3(x0, y0, z0), V3(x0 + dx, y0 + dy, z0 + dz)), op, V3(q(a), q(bb), q(c)), q(d), "testRandom"); }, Want());
  }
  // (3) a free-form lid: the block under a paraboloid, and a box or a plane
  const TbSolid P = readTbText(paraboloidBlockFile());
  for (int i = 0; i < RANDOM_N; ++i) {
    const int op = uni(0, 4);
    const Q x0 = q(uni(-12, 3), 8), y0 = q(uni(-12, 3), 8), z0 = q(uni(-4, 10), 8), dx = q(uni(3, 14), 8), dy = q(uni(3, 14), 8), dz = q(uni(3, 20), 8);
    const int a = uni(-3, 3), bb = uni(-3, 3), c = uni(1, 4), d = uni(1, 6);
    one("the block under a paraboloid", i, [&]() {
      return opJudged(P, tbBox(V3(x0, y0, z0), V3(x0 + dx, y0 + dy, z0 + dz)), op, V3(q(a), q(bb), q(c)), q(d), "testRandom, the block under a paraboloid"); }, Want());
  }
  const Tally& A = g_all;
  std::printf("  %d results of operations (%d operations refused by the kernel, nothing to write): written %d, not written %d; read back %d, not read back %d\n", made, opRefused, A.written - before.written, A.refused - before.refused, A.back - before.back, A.backRefused - before.backRefused);
  std::printf("  (%.0f s)\n", now() - t0);
  CHECK(made >= RANDOM_N);
}

// ---------------------------------------------------------------- what another system needs of the file (2026-12-09)
// Found by reading 410 written files in Rhino 8: the kernel's own readers and the referee take a file whose faces
// another system cannot take. The checks here are of the FILE (step.hpp's readStep; nothing of the writer).
//
// A flat face of a file is ONE region: one ring that runs counter-clockwise seen against the face's normal, every
// other ring clockwise and inside that one. Returns the number of flat faces that are not so; judged: the flat faces
// it could judge (all edges lines and circles).
static int flatFacesWrong(const std::string& text, int* judged = nullptr) {
  int wrong = 0, n = 0; typedef std::array<double, 2> P2;
  auto area = [](const std::vector<P2>& r) { double a = 0; for (size_t i = 0; i < r.size(); ++i) { const P2& p = r[i], & q2 = r[(i + 1) % r.size()]; a += p[0] * q2[1] - p[1] * q2[0]; } return a / 2; };
  auto inside = [](const std::vector<P2>& r, const P2& g) { bool in = false; for (size_t i = 0, j = r.size() - 1; i < r.size(); j = i++) if ((r[i][1] > g[1]) != (r[j][1] > g[1]) && g[0] < r[i][0] + (r[j][0] - r[i][0]) * (g[1] - r[i][1]) / (r[j][1] - r[i][1])) in = !in; return in; };
  for (const LooseBrep& b : readStep(text)) for (const LooseBFace& f : b.faces) {
    const LooseSurface& s = b.surfs[(size_t)f.surf]; if (s.kind != 0) continue;
    P3 nn{s.a[0], s.a[1], s.a[2]}; { const double l = lenP(nn) * (f.same ? 1 : -1); for (double& x : nn) x /= l; }
    P3 e1 = crossP(nn, std::fabs(nn[2]) < 0.9 ? P3{0, 0, 1} : P3{1, 0, 0}); { const double l = lenP(e1); for (double& x : e1) x /= l; } const P3 e2 = crossP(nn, e1);
    std::vector<std::vector<P2>> rings; bool can = true;
    for (const auto& loop : f.loops) { std::vector<P2> ring;
      for (const LooseUse& u : loop) { const LooseEdge& e = b.edges[(size_t)u.edge]; const P3 A = b.verts[(size_t)e.v0], B = b.verts[(size_t)e.v1]; std::vector<P3> pts;
        if (e.curve == -2 || (e.curve >= 0 && b.curves[(size_t)e.curve].kind == 0)) pts = {A, B};
        else if (e.curve >= 0 && b.curves[(size_t)e.curve].kind == 1 && !looseEllipse(b.curves[(size_t)e.curve])) { const LooseCurve& c = b.curves[(size_t)e.curve];
          const P3 o{c.o[0], c.o[1], c.o[2]}; P3 ax{c.a[0], c.a[1], c.a[2]}; { const double l = lenP(ax) * (e.same ? 1 : -1); for (double& x : ax) x /= l; }
          P3 X = sub3(A, o); const double r = lenP(X); for (double& x : X) x /= r; const P3 Y = crossP(ax, X);
          double t1 = e.v0 == e.v1 ? 2 * PI : std::atan2(dotP(sub3(B, o), Y), dotP(sub3(B, o), X)); if (t1 <= 1e-12) t1 += 2 * PI;
          const int m = 64; for (int k = 0; k <= m; ++k) { const double t = t1 * k / m; pts.push_back(P3{o[0] + r * (std::cos(t) * X[0] + std::sin(t) * Y[0]), o[1] + r * (std::cos(t) * X[1] + std::sin(t) * Y[1]), o[2] + r * (std::cos(t) * X[2] + std::sin(t) * Y[2])}); } }
        else { can = false; break; }
        if (!u.fwd) std::reverse(pts.begin(), pts.end());
        for (size_t i = 0; i + 1 < pts.size(); ++i) ring.push_back(P2{dotP(pts[i], e1), dotP(pts[i], e2)}); }
      if (!can) break;
      rings.push_back(ring); }
    if (!can) continue;
    ++n; int outer = -1, outers = 0; for (size_t i = 0; i < rings.size(); ++i) if (area(rings[i]) > 0) { ++outers; outer = (int)i; }
    bool ok = outers == 1; if (ok) for (size_t i = 0; i < rings.size(); ++i) if ((int)i != outer) for (const P2& g : rings[i]) if (!inside(rings[(size_t)outer], g)) ok = false;
    if (!ok) ++wrong; }
  if (judged) *judged = n;
  return wrong;
}
static double uncertaintyOf(const std::string& text) { const std::string k = "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE("; const size_t p = text.find(k); return p == std::string::npos ? -1 : std::atof(text.c_str() + p + k.size()); }
// the accuracy the file states: what the report says, not less than twice what was measured nor than 1e-9 of the
// size, not more than ten times that (one digit, rounded up), and one digit
static void checkUncertainty(const TbStepReport& R, const std::string& text) {
  const double v = uncertaintyOf(text), worst = std::max(std::max(std::max(R.splineError, R.conicError), std::max(R.surfaceError, R.vertexError)), R.pairError), least = std::max(2 * worst, 1e-9 * R.size);
  CHECK(v > 0 && std::fabs(v - R.uncertainty) <= 1e-12 * v && v >= least * (1 - 1e-9) && v <= 10 * least * (1 + 1e-9));
  const double m = v / std::pow(10.0, std::floor(std::log10(v) + 1e-9)); CHECK(std::fabs(m - std::round(m)) <= 1e-9 && m > 0.5 && m < 10.5);
}
static double volumeOfText(const std::string& text, size_t* solids = nullptr) { double v = 0; size_t n = 0; for (const TbRead& r : tbSolidsOfStepAny(text)) { if (!r.ok) return -1; ++n; v += tbVolume(r.solid).mean(); } if (solids) *solids = n; return v; }
// the dome of domeFile(): the volume of its part beyond the plane at the distance c from its axis (0 < c < 1). By
// Simpson's rule along the curve that is turned: the segment of the disc of radius r(t), times dz.
static double domeBeyond(double c) {
  auto f = [&](double t) { const double s = 1 - t, r = s * s * s + 3 * s * s * t + 1.5 * s * t * t, dz = 1.8 * s * s + 2.4 * s * t; return r > c ? (r * r * std::acos(c / r) - c * std::sqrt(r * r - c * c)) * dz : 0.0; };
  const int N = 400000; double sum = f(0) + f(1); for (int i = 1; i < N; ++i) sum += (i % 2 ? 4 : 2) * f((double)i / N); return sum / (3.0 * N);
}

// The first B-spline surface of a file, in the direction in which it closes: the angle round the z axis of the line
// where it starts (of the control point of that line that is farthest from the axis). 1e9: none found.
static double startAngle(const std::string& text) {
  size_t p = text.find("B_SPLINE_SURFACE"); if (p == std::string::npos) return 1e9; p = text.find("((", p); if (p == std::string::npos) return 1e9;
  auto point = [&](int id) { const std::string k = "\n#" + std::to_string(id) + "=CARTESIAN_POINT('',("; const size_t a = text.find(k); P3 x{0, 0, 0}; if (a != std::string::npos) std::sscanf(text.c_str() + a + k.size(), "%lf,%lf,%lf", &x[0], &x[1], &x[2]); return x; };
  std::vector<std::vector<P3>> net;
  for (size_t i = p + 1; i + 1 < text.size(); ++i) { const char c = text[i]; if (c == '(') net.emplace_back(); else if (c == '#' && !net.empty()) net.back().push_back(point(std::atoi(text.c_str() + i + 1))); else if (c == ')' && text[i + 1] == ')') break; }
  if (net.size() < 2 || net[0].empty()) return 1e9;
  bool rows = true; for (size_t j = 0; j < net[0].size(); ++j) if (lenP(sub3(net[0][j], net.back()[j])) > 1e-9) rows = false;
  std::vector<P3> line; if (rows) line = net[0]; else for (const auto& r : net) line.push_back(r[0]);
  P3 far = line[0]; for (const P3& x : line) if (x[0] * x[0] + x[1] * x[1] > far[0] * far[0] + far[1] * far[1]) far = x;
  return std::atan2(far[1], far[0]);
}

// ---------------------------------------------------------------- results with cusp edges, there and back
// A cusp edge (docs/DESIGN.md, "尖りの辺"): two faces that touch along an edge on one side of it - a groove or a
// blade of angle zero. Operations make them (a box under the fillet of a rounded box; the corner a fillet takes away);
// the file of such a result is read again since 2026-12-12. Here: the volume by formula, the referee from the file
// alone, read back with the same volume, the same faces, the same cuts - and the same number of cusp edges and of
// tangent edges (a cusp must not come back as a smooth edge, nor the other way round).
static size_t twinsOf(const TbSolid& T) { size_t n = 0; for (int t : T.twin) if (t >= 0) ++n; return n / 2; }
static void testCusp() {
  std::printf("[cusp edges: results of operations with a groove or a blade of angle zero, written and read back]\n");
  const double t0 = now(), F = 1 - PI / 4; const Tally before = g_all; int made = 0, opRefused = 0, same = 0, cuspEdges = 0;
  auto rounded = [](Q a, Q b, Q h, Q r) { const MixedSolid B = boxM(q(0), q(0), q(0), a, b, h); TbSolid T; std::string why; if (!tbOfMixed(filletEdge(B, vertexAt(B, 0, 0, 0), vertexAt(B, 0, 0, h.toDouble()), r), T, why)) throw BoolError("unsupported", why); return T; };
  // one result: made (or refused by the operation: counted, said), its volume against the formula, there and back, the cusps
  auto one = [&](const std::string& name, const std::function<TbSolid()>& make, double V, int cusps, bool say) {
    TbSolid T; try { T = make(); } catch (const BoolError& e) { CHECK(std::string(e.stage) != "internal"); ++opRefused; if (say) std::printf("  %s: the operation is refused: %s\n", name.c_str(), std::string(e.what()).substr(0, 160).c_str()); return; }
    ++made; CHECK(tbCusps(T) == cusps); cuspEdges += tbCusps(T);
    Want w; w.known = V; TbStepReport R; std::string text; if (!trip(name.c_str(), T, w, R, text, say)) return;
    std::vector<TbRead> back; try { back = tbSolidsOfStepAny(text); } catch (const std::exception&) {}
    // (two solids where the box is beyond the end of the rounded box: then no cusp, and the file has both)
    bool all = !back.empty(); int cb = 0; size_t tb = 0; for (const TbRead& x : back) { if (!x.ok) { all = false; break; } cb += tbCusps(x.solid); tb += twinsOf(x.solid); try { tbCheck(x.solid); } catch (const std::exception& e) { CHECK(false); std::printf("  %s: read back, tbCheck: %s\n", name.c_str(), e.what()); } }
    CHECK(all); if (!all) return;
    CHECK(cb == tbCusps(T) && tb == twinsOf(T)); if (cb == tbCusps(T) && tb == twinsOf(T)) ++same;
    // once more: the solid read back, written and read again, is the same again
    if (back.size() == 1) { const TbSolid& B = back[0].solid;
      try { const std::string text2 = tbWriteStep(B, name); const std::vector<TbRead> b2 = tbSolidsOfStepAny(text2); CHECK(b2.size() == 1 && b2[0].ok); if (b2.size() == 1 && b2[0].ok) { CHECK(std::fabs(tbVolume(b2[0].solid).mean() - tbVolume(B).mean()) <= 1e-8 * V); CHECK(tbCusps(b2[0].solid) == tbCusps(T) && twinsOf(b2[0].solid) == twinsOf(T)); } }
      catch (const BoolError& e) { CHECK(false); std::printf("  %s: read back, not written again: %s\n", name.c_str(), e.what()); } } };
  // ---- known answers: the rounded box [0, 4] x [0, 3] x [0, 2], its edge x = y = 0 rounded with radius 1 (the fillet touches y = 0 along (1, 0, z) and x = 0 along (0, 1, z))
  { const TbSolid R = rounded(q(4), q(3), q(2), q(1)); const double vR = 24 - 2 * F; CHECK(tbCusps(R) == 0);
    auto bx = [](Q x0, Q y0, Q z0, Q x1, Q y1, Q z1) { return tbBox(V3(x0, y0, z0), V3(x1, y1, z1)); };
    one("a groove: a box under the fillet, shorter than the edge", [&] { return tbBoolean(R, bx(q(-1), q(-2), q(1, 2), q(3), q(0), q(3, 2)), Op::Union); }, vR + 8, 1, true);
    one("a groove from end to end: the box longer than the edge", [&] { return tbBoolean(R, bx(q(-1), q(-2), q(-1), q(3), q(0), q(3)), Op::Union); }, vR + 32, 1, true);
    one("a groove that ends in corners of the end faces: the box as long as the edge", [&] { return tbBoolean(R, bx(q(-1), q(-2), q(0), q(3), q(0), q(2)), Op::Union); }, vR + 16, 1, true);
    one("a groove, one end under the rounded box, one beyond it", [&] { return tbBoolean(R, bx(q(-1), q(-2), q(1), q(3), q(0), q(3)), Op::Union); }, vR + 16, 1, true);
    one("a groove at the other tangent line: a box against the face x = 0", [&] { return tbBoolean(R, bx(q(-2), q(-1), q(1, 2), q(0), q(2), q(3, 2)), Op::Union); }, vR + 6, 1, true);
    one("two grooves: both boxes", [&] { return tbBoolean(tbBoolean(R, bx(q(-1), q(-2), q(1, 2), q(3), q(0), q(3, 2)), Op::Union), bx(q(-2), q(-1), q(1, 2), q(0), q(2), q(3, 2)), Op::Union); }, vR + 8 + 6 - 1, 2, true);
    one("two blades: the corner the fillet takes away, a part of the edge", [&] { return tbBoolean(bx(q(0), q(0), q(1, 2), q(2), q(2), q(3, 2)), R, Op::Difference); }, F, 2, true);
    one("two blades from end to end", [&] { return tbBoolean(bx(q(0), q(0), q(0), q(2), q(2), q(2)), R, Op::Difference); }, 2 * F, 2, true);
    one("two blades and the box beyond the ends", [&] { return tbBoolean(bx(q(0), q(0), q(-1), q(2), q(2), q(3)), R, Op::Difference); }, 2 * F + 8, 2, true); }
  const int knownMade = made;
  // ---- random: the rounded box, the radius, the box under the fillet or over the corner
  std::mt19937 rng(20261212); auto uni = [&](int a, int b) { return std::uniform_int_distribution<int>(a, b)(rng); };
  for (int i = 0; i < RANDOM_N; ++i) {
    const Q r = q(uni(3, 12), 8), a = r + q(uni(4, 24), 8), b = r + q(uni(4, 24), 8), h = q(uni(8, 24), 8); const double rd = r.toDouble(), vR = a.toDouble() * b.toDouble() * h.toDouble() - rd * rd * F * h.toDouble();
    const Q z0 = q(uni(-8, 12), 8), z1 = z0 + q(uni(4, 24), 8); const double zin = std::max(0.0, std::min(z1.toDouble(), h.toDouble()) - std::max(z0.toDouble(), 0.0));  // (how much of [z0, z1] is along the rounded box)
    const std::string tag = " " + std::to_string(i);
    if (i % 2 == 0) { // a groove: the box [x0, x1] x [-d, 0] x [z0, z1] with x0 < r < x1 - its top touches the fillet along (r, 0, z)
      const Q x0 = r - q(uni(1, 16), 8), x1 = r + q(uni(1, 3), 8), d = q(uni(2, 16), 8);
      one("random: a box under the fillet" + tag, [&] { const TbSolid R = rounded(a, b, h, r); return tbBoolean(R, tbBox(V3(x0, -d, z0), V3(x1, q(0), z1)), Op::Union); }, vR + (x1 - x0).toDouble() * d.toDouble() * (z1 - z0).toDouble(), zin > 0 ? 1 : 0, false); }
    else { // two blades: the box [0, c] x [0, c2] x [z0, z1] with c, c2 > r, less the rounded box
      const Q c = r + q(uni(1, 3), 8), c2 = r + q(uni(1, 3), 8);
      one("random: the corner the fillet takes away" + tag, [&] { const TbSolid R = rounded(a, b, h, r); return tbBoolean(tbBox(V3(q(0), q(0), z0), V3(c, c2, z1)), R, Op::Difference); }, rd * rd * F * zin + c.toDouble() * c2.toDouble() * ((z1 - z0).toDouble() - zin), zin > 0 ? 2 : 0, false); } }
  const Tally& A = g_all;
  std::printf("  %d results (%d known, %d random), %d operations refused; %d cusp edges written; written %d, read back %d (not read back %d), with the same cusp and tangent edges %d  (%.0f s)\n", made, knownMade, made - knownMade, opRefused, cuspEdges, A.written - before.written, A.back - before.back, A.backRefused - before.backRefused, same, now() - t0);
  CHECK(knownMade >= 7); CHECK(made - knownMade >= RANDOM_N / 2); CHECK(A.back - before.back == made && same == made);
}

// ---------------------------------------------------------------- where the turn of a torus starts
// The tori of a file as its text gives them: centre, axis, reference direction, the two radii.
struct FileTorus { P3 o, z, x; double R, r; };
static std::vector<FileTorus> toriOf(const std::string& text) {
  auto line = [&](int id) { const std::string k = "\n#" + std::to_string(id) + "="; const size_t a = text.find(k); if (a == std::string::npos) return std::string(); const size_t e = text.find(';', a); return text.substr(a + k.size(), e - a - k.size()); };
  auto triple = [&](int id) { P3 x{0, 0, 0}; const std::string s = line(id); const size_t a = s.find(",("); if (a != std::string::npos) std::sscanf(s.c_str() + a + 2, "%lf,%lf,%lf", &x[0], &x[1], &x[2]); return x; };
  std::vector<FileTorus> out; const std::string k = "=TOROIDAL_SURFACE('',#";
  for (size_t p = text.find(k); p != std::string::npos; p = text.find(k, p + 1)) {
    int pl = 0, a = 0, b = 0, c = 0; FileTorus t; t.R = t.r = 0; if (std::sscanf(text.c_str() + p + k.size(), "%d,%lf,%lf", &pl, &t.R, &t.r) != 3) continue;
    if (std::sscanf(line(pl).c_str(), "AXIS2_PLACEMENT_3D('',#%d,#%d,#%d", &a, &b, &c) != 3) continue;
    t.o = triple(a); t.z = triple(b); t.x = triple(c); out.push_back(t); }
  return out;
}
// The faces of the solid that lie on a torus of the file and CROSS the circle where its turn starts (the half plane
// through its axis and its reference direction) without going round the torus. Told from the display mesh of the
// solid (tb_mesh.hpp), which shares nothing with how the writer chooses the direction (that works on the edges): a
// triangle crosses when its corners lie on either side of the start, the short way; so do two triangles that touch
// the start (a corner within 1e-9) from either side - a mesh may have its corners on the start itself; a face that
// touches the start from one side only does not cross it. A face goes round when its triangles cover every half
// degree of the turn. judged: the faces found on tori; round: those that go round.
static int startCrossed(const TbSolid& T, const std::string& text, int* judged = nullptr, int* round = nullptr) {
  const TbMesh M = tbMesh(T, 8); const std::vector<FileTorus> tori = toriOf(text); int bad = 0; if (judged) *judged = 0; if (round) *round = 0;
  const int nF = (int)T.faces.size(); std::vector<std::vector<int>> tris((size_t)nF);
  for (size_t t = 0; t < M.face.size(); ++t) if (M.face[t] >= 0 && M.face[t] < nF && M.tri[3 * t] != M.tri[3 * t + 1] && M.tri[3 * t + 1] != M.tri[3 * t + 2] && M.tri[3 * t] != M.tri[3 * t + 2]) tris[(size_t)M.face[t]].push_back((int)t);
  auto pos = [&](int i) { return P3{M.pos[(size_t)i * 3], M.pos[(size_t)i * 3 + 1], M.pos[(size_t)i * 3 + 2]}; };
  for (int f = 0; f < nF; ++f) { if (tris[(size_t)f].empty()) continue;
    const std::vector<BezierPatch>& S = T.surfaces[(size_t)T.faces[(size_t)f].surf]; if (S.size() == 1 && tb_detail::flatPatch(S[0]).flat) continue;  // (a flat face: its corners may all lie on a torus - a disc across the tube)
    for (const FileTorus& t : tori) { const double zl = lenP(t.z); const P3 z{t.z[0] / zl, t.z[1] / zl, t.z[2] / zl}; const double xz = dotP(t.x, z); P3 x{t.x[0] - xz * z[0], t.x[1] - xz * z[1], t.x[2] - xz * z[2]}; const double xl = lenP(x); for (double& c : x) c /= xl; const P3 y = crossP(z, x);
      auto angle = [&](const P3& p, double* off) { const P3 w = sub3(p, t.o); const double cx = dotP(w, x), cy = dotP(w, y), rr = std::hypot(cx, cy), h = dotP(w, z); if (off) *off = std::fabs(std::hypot(rr - t.R, h) - t.r); return std::atan2(cy, cx); };
      bool on = true; for (int tr : tris[(size_t)f]) for (int k = 0; k < 3 && on; ++k) { double off = 0; angle(pos(M.tri[(size_t)tr * 3 + k]), &off); if (!(off <= 1e-7 * (t.R + t.r))) on = false; }
      if (!on) continue;
      std::vector<char> bin(720, 0); bool crosses = false, plus = false, minus = false; const double tiny = 1e-9;
      for (int tr : tris[(size_t)f]) { double u[3]; for (int k = 0; k < 3; ++k) u[k] = angle(pos(M.tri[(size_t)tr * 3 + k]), nullptr);
        int k0 = 0; for (int k = 1; k < 3; ++k) if (std::fabs(u[k]) < std::fabs(u[k0])) k0 = k;
        if (std::fabs(u[k0]) >= PI / 2) continue;
        double lo = u[k0], hi = u[k0]; for (int k = 0; k < 3; ++k) { double d = std::fmod(u[k] - u[k0], 2 * PI); if (d > PI) d -= 2 * PI; if (d <= -PI) d += 2 * PI; lo = std::min(lo, u[k0] + d); hi = std::max(hi, u[k0] + d); }
        if (lo < -tiny && hi > tiny) crosses = true; else if (lo <= tiny && hi > tiny) plus = true; else if (hi >= -tiny && lo < -tiny) minus = true; }
      if (plus && minus) crosses = true;
      for (int tr : tris[(size_t)f]) for (int k = 0; k < 3; ++k) { const double ua = angle(pos(M.tri[(size_t)tr * 3 + k]), nullptr), ub = angle(pos(M.tri[(size_t)tr * 3 + (k + 1) % 3]), nullptr);
        double d = std::fmod(ub - ua, 2 * PI); if (d > PI) d -= 2 * PI; if (d <= -PI) d += 2 * PI;
        const double lo = std::min(ua, ua + d), hi = std::max(ua, ua + d); for (int b = (int)std::floor((lo + 4 * PI) / (PI / 360)); b <= (int)std::floor((hi + 4 * PI) / (PI / 360)); ++b) bin[(size_t)(b % 720)] = 1; }
      bool allRound = true; for (char c : bin) if (!c) allRound = false;
      if (judged) ++*judged; if (allRound) { if (round) ++*round; } else if (crosses) ++bad;
      break; } }
  return bad;
}
static void testTurn() {
  std::printf("[what another system needs: no face crosses the circle where the turn of its torus starts, unless it goes round]\n");
  TbStepReport R, R0; std::string text, text0; Want w; const double t0 = now(); TbStepOptions old; old.turn = false;
  const V3 C(q(1), q(2), q(3)), Z(q(0), q(0), q(1));
  const TbSolid ring = tbOf(toMixed(TorusSolid{Torus{C, Z, q(3), q(1)}}));
  auto refOf = [&](const std::string& t) { const std::vector<FileTorus> ts = toriOf(t); CHECK(ts.size() == 1); return ts.empty() ? P3{0, 0, 0} : ts[0].x; };
  // The direction that depends on the axis alone (the writer as it was): one of +-x, +-y for this ring - which one
  // hangs on the last bit of the axis as the writer recovers it - so it is read from the file: A. B is across it.
  V3 A(q(1), q(0), q(0)), B(q(0), q(1), q(0)); P3 Ad{1, 0, 0}, Bd{0, 1, 0}; int sawOld = 0;  // (sawOld: files of the writer as it was in which the check from the mesh sees a face across the start)
  try { text0 = tbWriteStep(ring, "part", &R0, old); const P3 x = refOf(text0); const int k = std::fabs(x[0]) > std::fabs(x[1]) ? 0 : 1; const int sg = x[(size_t)k] > 0 ? 1 : -1;
    CHECK(R0.turned == 0 && std::fabs(x[(size_t)k]) > 0.999999);
    A = V3(q(k == 0 ? sg : 0), q(k == 1 ? sg : 0), q(0)); B = cross(Z, A); Ad = P3{A[0].toDouble(), A[1].toDouble(), 0}; Bd = P3{B[0].toDouble(), B[1].toDouble(), 0};
  } catch (const std::exception& e) { CHECK(false); std::printf("  THREW: %s\n", e.what()); }
  const Q cA = dot(A, C), cB = dot(B, C);
  // known: the half of a ring beyond the plane through its axis (a pipe bend: its edges are two circles round the tube,
  // at two angles only - which side of them the face is on is told from the way its rings run). The old direction
  // goes through the middle of one half (the check itself: the file of the writer as it was has that face across the
  // start, and the check from the mesh sees it). Chosen for each half: the middle of what is free, away from it.
  try { const auto p = tbCut(ring, A, cA); int judged = 0, round = 0;
    for (int s = 1; s >= 0; --s) { const double side = s ? 1 : -1; w = Want(); w.known = PI * PI * 3;
      if (!trip(s ? "half a ring (the half round the old start)" : "the other half", p[(size_t)s], w, R, text)) continue;
      CHECK(R.turned == 1 && R.surfaces[4] == 1 && dotP(refOf(text), Ad) * side < -0.999999); CHECK(startCrossed(p[(size_t)s], text, &judged, &round) == 0 && judged == 1 && round == 0);
      text0 = tbWriteStep(p[(size_t)s], "part", &R0, old); CHECK(R0.turned == 0 && startCrossed(p[(size_t)s], text0) == (dotP(refOf(text0), Ad) * side > 0.5 ? 1 : 0)); sawOld += startCrossed(p[(size_t)s], text0);
      CHECK(R0.faces == R.faces && R0.edges == R.edges && volumeOfText(text0) > 0 && std::fabs(volumeOfText(text0) - volumeOfText(text)) <= 1e-12 * w.known); }  // (the same solid read back from either file)
  } catch (const std::exception& e) { CHECK(false); std::printf("  THREW: %s\n", e.what()); }
  // degenerate: the edges ON the circle where the turn started (the plane holds the axis and the old direction): the
  // face touches the old start along an edge and does not cross it. The chosen direction is the middle of the other half.
  try { const auto p = tbCut(ring, B, cB); int judged = 0;
    for (int s = 1; s >= 0; --s) { const double side = s ? 1 : -1; w = Want(); w.known = PI * PI * 3;
      if (!trip(s ? "half a ring (its edges on the old start)" : "the other half", p[(size_t)s], w, R, text)) continue;
      CHECK(R.turned == 1 && dotP(refOf(text), Bd) * side < -0.999999); CHECK(startCrossed(p[(size_t)s], text, &judged) == 0 && judged == 1); text0 = tbWriteStep(p[(size_t)s], "part", nullptr, old); CHECK(startCrossed(p[(size_t)s], text0) == (dotP(refOf(text0), Bd) * side > 0.5 ? 1 : 0)); sawOld += startCrossed(p[(size_t)s], text0); }
  } catch (const std::exception& e) { CHECK(false); std::printf("  THREW: %s\n", e.what()); }
  // degenerate: faces that go round the torus cross any start - nothing is chosen, the direction is as it was
  try { int judged = 0, round = 0; w = Want(); w.known = 2 * PI * PI * 3;
    if (trip("a ring (the whole torus)", ring, w, R, text)) CHECK(R.turned == 0 && dotP(refOf(text), Ad) > 0.999999);
    const auto p = tbCut(ring, Z, q(7, 2));  // (the plane z = 3.5 cuts the tube in two circles round the axis: both parts go round)
    for (int s = 1; s >= 0; --s) { w = Want(); w.refereeMay = true;
      if (trip(s ? "the top of a ring (two circles round the axis)" : "... and the rest of it", p[(size_t)s], w, R, text)) { CHECK(R.turned == 0 && std::fabs(dotP(refOf(text), Ad)) + std::fabs(dotP(refOf(text), Bd)) > 0.999999); CHECK(startCrossed(p[(size_t)s], text, &judged, &round) == 0 && judged == 1 && round == 1); } }
    CHECK(std::fabs(tbVolume(p[0]).mean() + tbVolume(p[1]).mean() - 2 * PI * PI * 3) <= 1e-9 * 2 * PI * PI * 3);
    const MixedSolid s = cylZ(q(0), q(0), q(2), q(0), q(3)); const TbSolid F = tbOf(filletRim(s, circleAt(s, 3, 2), q(1, 2)));
    text = tbWriteStep(F, "part", &R); CHECK(R.turned == 0 && R.surfaces[4] == 1 && startCrossed(F, text, &judged, &round) == 0 && judged == 1 && round == 1);
  } catch (const std::exception& e) { CHECK(false); std::printf("  THREW: %s\n", e.what()); }
  // known: a cap of the ring beyond a plane that misses the hole (one closed edge, no circle) round the old start,
  // and the rest (which goes round)
  try { const auto p = tbCut(ring, A, cA + q(5, 2)); int judged = 0, round = 0; double v = 0;
    w = Want(); w.mustRead = false; w.cuts = false; w.refereeMay = true;
    if (trip("a cap of a ring (2.5 from its axis)", p[1], w, R, text)) { v += tbVolume(p[1]).mean(); CHECK(R.turned == 1 && dotP(refOf(text), Ad) < -0.99); CHECK(startCrossed(p[1], text, &judged, &round) == 0 && judged == 1 && round == 0); text0 = tbWriteStep(p[1], "part", nullptr, old); CHECK(startCrossed(p[1], text0) == (dotP(refOf(text0), Ad) > 0.5 ? 1 : 0)); sawOld += startCrossed(p[1], text0); }
    if (trip("... and the rest of the ring", p[0], w, R, text)) { v += tbVolume(p[0]).mean(); CHECK(R.turned == 0); CHECK(startCrossed(p[0], text, &judged, &round) == 0 && judged == 1 && round == 1); }
    CHECK(std::fabs(v - 2 * PI * PI * 3) <= 1e-9 * 2 * PI * PI * 3);
  } catch (const std::exception& e) { CHECK(false); std::printf("  THREW: %s\n", e.what()); }
  // degenerate: two regions on one torus (the slab of the ring within 1.5 of the plane through its axis: two pieces,
  // round the old start and opposite it): the start chosen lies between them
  try { const TbSolid S = tbCut(tbCut(ring, B, cB + q(3, 2))[0], B, cB - q(3, 2))[1]; int judged = 0, round = 0;
    w = Want(); w.mustRead = false; w.cuts = false; w.refereeMay = true;
    if (trip("a slab of a ring (two pieces on one torus)", S, w, R, text)) { CHECK(R.turned == 1 && R.surfaces[4] == 1 && std::fabs(dotP(refOf(text), Bd)) > 0.99); const int c = startCrossed(S, text, &judged, &round); CHECK(c == 0 && judged == 2 && round == 0);  /* (the two pieces: a face each since 2026-12-19 - before, one face of the torus, judged == 1) */ if (c != 0 || judged != 2 || round != 0) std::printf("  the slab: crossed %d judged %d round %d\n", c, judged, round);
      text0 = tbWriteStep(S, "part", nullptr, old); CHECK(startCrossed(S, text0) == (std::fabs(dotP(refOf(text0), Ad)) > 0.5 ? 1 : 0)); sawOld += startCrossed(S, text0); }
  } catch (const std::exception& e) { CHECK(false); std::printf("  THREW: %s\n", e.what()); }
  CHECK(sawOld >= 1);
  // random: rings cut by planes. Both parts written; in neither file a face crosses the start of its torus without
  // going round (the check from the display mesh); the files of the writer as it was are counted for comparison.
  std::mt19937 rng(20261211); auto uni = [&](int a, int b) { return std::uniform_int_distribution<int>(a, b)(rng); };
  int made = 0, refused = 0, files = 0, turned = 0, faces = 0, rounds = 0, crossedOld = 0, filesOldCrossed = 0; const Tally before = g_all;
  for (int i = 0; i < RANDOM_N; ++i) {
    const V3 c(q(uni(-20, 20), 7), q(uni(-20, 20), 7), q(uni(-20, 20), 7)); const int ax = uni(0, 2); V3 a(q(0), q(0), q(0)); a[ax] = q(1);
    const Q Rr = q(uni(20, 40), 10), rr = q(uni(4, 12), 10); V3 n(q(uni(-4, 4)), q(uni(-4, 4)), q(uni(-4, 4))); if (n[0].sign() == 0 && n[1].sign() == 0 && n[2].sign() == 0) n[uni(0, 2)] = q(1);
    const double nl = std::sqrt(dot(n, n).toDouble()), reach = Rr.toDouble() + rr.toDouble(); const Q d = dot(n, c) + Q::fromDouble(std::round(nl * reach * uni(-90, 90) / 100.0 * 64) / 64);
    std::array<TbSolid, 2> p;
    try { p = tbCut(tbOf(toMixed(TorusSolid{Torus{c, a, Rr, rr}})), n, d); } catch (const BoolError&) { ++refused; continue; }
    ++made;
    for (int s = 0; s < 2; ++s) { if (p[(size_t)s].faces.empty()) continue;
      char name[64]; std::snprintf(name, sizeof name, "a ring cut by a plane %d%c", i, s ? 'b' : 'a'); Want ww; ww.mustRead = false; ww.cuts = false; ww.refereeMay = true;
      if (!trip(name, p[(size_t)s], ww, R, text, false)) continue;
      int judged = 0, round = 0; CHECK(startCrossed(p[(size_t)s], text, &judged, &round) == 0); CHECK(judged >= 1 && R.surfaces[4] == 1 && R.turned <= 1);
      ++files; turned += (int)R.turned; faces += judged; rounds += round;
      try { const int c0 = startCrossed(p[(size_t)s], tbWriteStep(p[(size_t)s], "part", &R0, old)); crossedOld += c0; filesOldCrossed += c0 > 0; CHECK(R0.turned == 0 && R0.faces == R.faces && R0.edges == R.edges); } catch (const BoolError&) { CHECK(false); }
    } }
  CHECK(made >= RANDOM_N / 2 && turned > 0 && crossedOld > 0);
  std::printf("  random: %d rings cut (%d cuts refused), %d files: %d faces on tori (%d go round), %d tori with a chosen start; a face across the start: 0 files (the writer as it was: %d faces in %d files); read back %d of %d, the volume off by %.1e at most (%.0f s)\n",
              made, refused, files, faces, rounds, turned, crossedOld, filesOldCrossed, g_all.back - before.back, g_all.written - before.written, std::max(g_all.worstBack, g_all.worstBackTangent), now() - t0);
}

// (the solid as an operation made it before 2026-12-19: a face is a surface and all its rings, in however many parts)
struct NoSplit { bool s, o; NoSplit() : s(tbRegionSplit()), o(tbRingOne()) { tbRegionSplit() = false; tbRingOne() = false; } ~NoSplit() { tbRegionSplit() = s; tbRingOne() = o; } };
static void testForOthers() {
  std::printf("[what another system needs: a flat face is one region, a closing surface starts where no face crosses, the unit of length, the accuracy stated]\n");
  TbStepReport R; std::string text; Want w; std::mt19937 rng(20261210); auto uni = [&](int a, int b) { return std::uniform_int_distribution<int>(a, b)(rng); };
  const double t0 = now();
  // ---- the regions of a flat face, told from its rings in its plane
  // (the file of a box: the check itself)
  try { int judged = 0; CHECK(flatFacesWrong(tbWriteStep(tbBox(V3(q(0), q(0), q(0)), V3(q(3), q(2), q(1)))), &judged) == 0 && judged == 6); } catch (const std::exception& e) { CHECK(false); std::printf("  THREW: %s\n", e.what()); }
  auto strip = [](double a, double b) { auto F = [](double x) { return x * std::sqrt(1 - x * x) + std::asin(x); }; return F(b) - F(a); };  // the part of the unit disc between x = a and x = b
  const TbSolid cyl = tbOf(cylZ(q(0), q(0), q(1), q(0), q(2)));
  // known: a cylinder with a slot across its top. The top is two caps, one of them 3/100 wide (on a real part,
  // 00000345 with a box, the display mesh had no triangle in such a cap, and the cap's ring was written as a hole of
  // the other cap: an inner bound that is not inside the outer one - Rhino 8 read an open shell).
  auto slot = [&](const char* name, Q a, Q b, bool cuts) {
    try { const TbSolid T = tbBoolean(cyl, tbBox(V3(a, q(-2), q(1)), V3(b, q(2), q(3))), Op::Difference); w = Want(); w.known = 2 * PI - strip(a.toDouble(), b.toDouble()); w.cuts = cuts;
      // (the one entrance asks the reader so far first, with ITS tolerance, 1e-5 of the file's unit: that reader puts the corners of the caps anew within it,
      //  and the volume comes back up to 1e-6 off - measured here: 3e-7 to 1e-6; as trimmed faces, and by solidsOfStep with 1e-6 of the size, 1e-14)
      w.epsAny = 3e-6;
      if (!trip(name, T, w, R, text, cuts)) return; int judged = 0; const int wrong = flatFacesWrong(text, &judged);
      // (the bottom, two caps - on one PLANE -, the floor and the two walls of the slot; the cylinder. Since 2026-12-19
      //  the Boolean gives each cap a face of its own: 7 faces of the solid, and the writer has nothing to tell apart.
      //  Before: R.tbFaces == 6 && R.splitFaces == 1.)
      CHECK(wrong == 0 && judged == 6 && R.surfaces[0] == 5 && R.faces == 7 && R.tbFaces == 7 && R.splitFaces == 0);
      { TbStepOptions o; o.regions = false; TbStepReport R1; const std::string t1 = tbWriteStep(T, "part", &R1, o); CHECK(R1.faces == 7 && flatFacesWrong(t1) == 0); }
      // the solid with the two caps ONE face (as the Boolean made it before): the writer tells them apart - the same
      // faces in the file as the kernel's own parts (two independent ways: the writer's in doubles, in the plane; the
      // kernel's exactly, along lines) - and written as it is (one ADVANCED_FACE for the two caps), the check tells it
      { TbSolid T0; { const NoSplit off; T0 = tbBoolean(cyl, tbBox(V3(a, q(-2), q(1)), V3(b, q(2), q(3))), Op::Difference); }
        TbStepReport R0; const std::string t0 = tbWriteStep(T0, "part", &R0); int j0 = 0; CHECK(flatFacesWrong(t0, &j0) == 0 && j0 == 6 && R0.faces == 7 && R0.tbFaces == 6 && R0.splitFaces == 1);
        CHECK(R0.faces == tbCounts(T).faces && R0.edges == R.edges && R0.vertices == R.vertices);
        CHECK(t0 == tbWriteStep(T, "part"));  // (and the same file, byte for byte: the kernel's parts stand in the order in which the writer writes the parts it tells)
        TbStepOptions o; o.regions = false; TbStepReport R1; const std::string t1 = tbWriteStep(T0, "part", &R1, o); CHECK(R1.faces == 6 && flatFacesWrong(t1) == 1); }
      if (cuts) std::printf("  %-44s faces of the solid %zu, of them in several regions %zu; flat faces of the file that are one region: %d of %d\n", "", R.tbFaces, R.splitFaces, judged - wrong, judged);
    } catch (const BoolError& e) { if (b.toDouble() > 0.9995) std::printf("  %s: the kernel does not make this solid (%s)\n", name, std::string(e.what()).substr(0, 120).c_str()); else { CHECK(false); std::printf("  %s: THREW: %s\n", name, e.what()); } }
      catch (const std::exception& e) { CHECK(false); std::printf("  %s: THREW: %s\n", name, e.what()); } };
  slot("a cylinder with a slot (caps 0.7 and 0.03 wide)", q(-3, 10), q(97, 100), true);
  // degenerate: a cap 1e-3 wide (and 1e-4, 1e-6: the plane all but touches the cylinder - the kernel refuses the operation, there is nothing to write); a slot that leaves caps of the same width
  slot("... a cap 1e-3 wide", q(-3, 10), q(999, 1000), true);
  slot("... a cap 1e-4 wide", q(-3, 10), q(9999, 10000), false);
  slot("... a cap 1e-6 wide", q(-1, 2), q(999999, 1000000), false);
  slot("... two caps of one width", q(-1, 2), q(1, 2), false);
  // degenerate: rings inside rings. A box with a ring-shaped groove in its top: the top is the rectangle with a round
  // hole, and inside that hole the island - a second region, whose ring lies inside the first region's ring.
  try { const TbSolid tube = tbOf(boolean(cylZ(q(3), q(2), q(3, 2), q(3), q(7)), cylZ(q(3), q(2), q(1, 2), q(2), q(8)), Op::Difference));
    const TbSolid T = tbBoolean(tbBox(V3(q(0), q(0), q(0)), V3(q(6), q(4), q(5))), tube, Op::Difference); w = Want(); w.known = 120 - 4 * PI;
    if (trip("a box with a ring-shaped groove (an island)", T, w, R, text)) { int judged = 0; const int wrong = flatFacesWrong(text, &judged); CHECK(wrong == 0 && judged == 8 && R.surfaces[0] == 7 && R.surfaces[1] == 2 && R.faces == 10 && R.tbFaces == 10 && R.splitFaces == 0);  // (since 2026-12-19 the island is a face of the solid: before, R.splitFaces == 1)
      TbStepOptions o; o.regions = false; CHECK(flatFacesWrong(tbWriteStep(T, "part", nullptr, o)) == 0);
      // (the top one face, as the Boolean made it before: the writer tells the island apart, the same faces; written as it is, the check tells it)
      TbSolid T0; { const NoSplit off; T0 = tbBoolean(tbBox(V3(q(0), q(0), q(0)), V3(q(6), q(4), q(5))), tube, Op::Difference); }
      TbStepReport R0; const std::string t0 = tbWriteStep(T0, "part", &R0); CHECK(flatFacesWrong(t0) == 0 && R0.faces == 10 && R0.tbFaces == 9 && R0.splitFaces == 1 && R0.faces == tbCounts(T).faces); CHECK(t0 == tbWriteStep(T, "part"));
      CHECK(flatFacesWrong(tbWriteStep(T0, "part", nullptr, o)) == 1);
      std::printf("  %-44s faces of the solid %zu, of them in several regions %zu; flat faces of the file that are one region: %d of %d\n", "", R.tbFaces, R.splitFaces, judged - wrong, judged); } } catch (const std::exception& e) { CHECK(false); std::printf("  THREW: %s\n", e.what()); }
  // random: slots at random places, every third with a cap of a width from 9e-2 down to 1e-3
  { int made = 0; const int N = std::max(2, RANDOM_N / 2);
    for (int i = 0; i < N; ++i) { const Q a = q(-uni(50, 900), 1000); Q b = q(uni(100, 950), 1000); if (i % 3 == 0) { long long den = 100; for (int k = uni(0, 1); k > 0; --k) den *= 10; b = q(den - uni(1, 9), den); }
      const int f0 = g_fail; char name[96]; std::snprintf(name, sizeof name, "random slot %d: x from %.4f to %.7f", i, a.toDouble(), b.toDouble()); slot(name, a, b, false); made += g_fail == f0; }
    std::printf("  random slots: %d of %d written with every flat face one region, the volume by formula, the referee, read back\n", made, N); }

  // ---- a free-form surface that closes, written from another start
  // The dome's surface closes round the axis: two half turns, starting at the half plane y = 0, x > 0. The part of
  // the dome beyond the plane x = 1/2 has a face on it from -60 to 60 degrees: across the start, not round. (Rhino 8
  // reads such a face as the whole surface: 00000471 and 00000548 with a box.) The file has the surface from the
  // border of the two half turns; the same solid comes back from it as from the file with the surface as it is.
  try { const TbSolid D = readTbText(domeFile());
    int acrossKnown = 0;
    auto beyond = [&](const char* name, int nx, int ny, int den, const Q& c, bool say) {  // the part where (nx x + ny y) / den > c; returns: was the surface written from another start?
      const auto p = tbCut(D, V3(q(nx), q(ny), q(0)), c * q(den)); w = Want(); w.known = domeBeyond(c.toDouble()); w.epsKnown = 1e-7; w.cuts = say;
      if (!trip(name, p[1], w, R, text, say)) return false;
      TbStepOptions o; o.seam = false; TbStepReport R0, R1; const std::string t0s = tbWriteStep(p[1], "part", &R0, o), t1s = tbWriteStep(p[1], "part", &R1);
      // foreseen from the FILE with the surface as it is: the face is across the start exactly when the foot of the line where the surface starts is beyond the plane
      const double a0 = startAngle(t0s), a1 = startAngle(t1s); const bool across = (nx * std::cos(a0) + ny * std::sin(a0)) / den > c.toDouble() + 1e-9;
      CHECK(a0 < 1e8 && a1 < 1e8 && R.movedSeams == (across ? 1u : 0u) && R1.movedSeams == R.movedSeams && R.seamFaces == 0 && R.surfaces[5] == 1);
      CHECK(R0.movedSeams == 0 && R0.faces == R.faces && R0.edges == R.edges); CHECK((t0s == t1s) == !across);
      CHECK(!((nx * std::cos(a1) + ny * std::sin(a1)) / den > c.toDouble() - 1e-9));  // (as written: the start is not in the part)
      size_t ns = 0; const double v0 = volumeOfText(t0s, &ns), v1 = volumeOfText(t1s); CHECK(ns == 1 && v0 > 0 && std::fabs(v0 - v1) <= 1e-9 * v0);
      if (say) { int bad0 = 0, bad1 = 0; for (const LooseBrep& b : readStep(t0s)) bad0 += rvtool::rv2::volume(b, false, false).bad; for (const LooseBrep& b : readStep(t1s)) bad1 += rvtool::rv2::volume(b, false, false).bad; CHECK(bad1 == 0);
        std::printf("  %-44s the surface starts at %.0f degrees: the face is %s; written from %.0f degrees; faces the referee does not cover: %d with the surface as it is, %d as written\n", "", a0 * 180 / PI, across ? "across" : "not across", a1 * 180 / PI, bad0, bad1);
        // the part on the other side holds the pole: its face goes round the surface - nothing to move
        TbStepReport Rp; tbWriteStep(p[0], "part", &Rp); CHECK(Rp.movedSeams == 0 && Rp.seamFaces == 0); }
      return across; };
    // known: four planes at the distance 1/2 from the axis - the face is across the start for one of them (the start
    // of the surface is the reader's affair: it is taken from the file). Degenerate: the others reach over the border of the two half turns, or over neither.
    acrossKnown += beyond("the dome beyond x = 1/2", 1, 0, 1, q(1, 2), true); acrossKnown += beyond("the dome beyond x = -1/2", -1, 0, 1, q(1, 2), true);
    acrossKnown += beyond("the dome beyond y = 1/2", 0, 1, 1, q(1, 2), true); acrossKnown += beyond("the dome beyond y = -1/2", 0, -1, 1, q(1, 2), true); CHECK(acrossKnown == 1);
    // two faces on the surface, at -60 to 60 and at 120 to 240 degrees: neither the start nor the border of the two half
    // turns is free; the surface is written from the middle of a free part (a patch cut in two exactly)
    try { const TbSolid T = tbBoolean(D, tbBox(V3(q(-1, 2), q(-2), q(-1)), V3(q(1, 2), q(2), q(2))), Op::Difference); w = Want(); w.known = 2 * domeBeyond(0.5); w.epsKnown = 1e-7;
      if (trip("the dome less a slab (two faces, one across the start)", T, w, R, text)) { CHECK(R.movedSeams == 1 && R.seamFaces == 0 && R.solids == 2);
        TbStepOptions o; o.seam = false; const std::string t0s = tbWriteStep(T, "part", nullptr, o); size_t ns = 0; const double v0 = volumeOfText(t0s, &ns), v1 = volumeOfText(text); CHECK(ns == 2 && v0 > 0 && std::fabs(v0 - v1) <= 1e-9 * v0);
        const double a1 = startAngle(text); CHECK(std::fabs(std::fabs(std::sin(a1)) - 1) <= 1e-9); std::printf("  %-44s written from %.0f degrees\n", "", a1 * 180 / PI); } } catch (const std::exception& e) { CHECK(false); std::printf("  the dome less a slab: THREW: %s\n", e.what()); }
    // random: planes round the axis
    { static const int dirs[8][3] = {{3, 4, 5}, {4, -3, 5}, {-3, 4, 5}, {-4, -3, 5}, {5, 12, 13}, {12, -5, 13}, {-12, 5, 13}, {4, 3, 5}}; int made = 0, moved = 0; const int N = std::max(2, RANDOM_N / 4);
      for (int i = 0; i < N; ++i) { const int* dd = dirs[i < 2 ? i * 2 : uni(0, 7)]; const int k = uni(20, 75); const int f0 = g_fail;
        char name[96]; std::snprintf(name, sizeof name, "random: the dome beyond (%d x + %d y) / %d = %d/97", dd[0], dd[1], dd[2], k);
        try { const bool across = beyond(name, dd[0], dd[1], dd[2], q(k, 97), false); made += g_fail == f0; moved += across; } catch (const BoolError& e) { std::printf("  %s: the cut is refused (%s)\n", name, e.what()); } }
      std::printf("  random planes: %d of %d as foreseen (the surface written from another start: %d), the volume by Simpson's rule, the referee, read back\n", made, N, moved); CHECK(made >= N - N / 2); }
  } catch (const std::exception& e) { CHECK(false); std::printf("  THREW: %s\n", e.what()); }

  // ---- the unit of length: carried, the numbers as they are
  try { const TbSolid B = tbBox(V3(q(0), q(0), q(0)), V3(q(3), q(2), q(1))); auto lengthIn = [](const std::string& t) { return readStep(t).at(0).length; };
    const std::string mm = tbWriteStep(B); CHECK(mm.find("SI_UNIT(.MILLI.,.METRE.)") != std::string::npos && lengthIn(mm).stated && lengthIn(mm).metres == 1e-3 && lengthIn(mm).name == "millimetre");
    TbStepOptions o; o.length = stepLengthOf(1.0); const std::string m = tbWriteStep(B, "part", nullptr, o); CHECK(m.find("SI_UNIT($,.METRE.)") != std::string::npos && m.find(".MILLI.") == std::string::npos && lengthIn(m).stated && lengthIn(m).metres == 1.0 && lengthIn(m).name == "metre");
    // (the numbers of the two files are the same: only the line of the unit differs)
    { std::istringstream a(mm), b(m); std::string la, lb; int differ = 0, points = 0; while (std::getline(a, la) && std::getline(b, lb)) if (la != lb) { ++differ; points += la.find("CARTESIAN_POINT") != std::string::npos; } CHECK(differ == 1 && points == 0); }
    o.length = stepLengthOf(0.0254, "inch"); const std::string in = tbWriteStep(B, "part", nullptr, o); const StepLength li = lengthIn(in);
    CHECK(in.find("CONVERSION_BASED_UNIT('INCH'") != std::string::npos && li.stated && std::fabs(li.metres - 0.0254) <= 1e-15 * 0.0254); std::printf("  a file in inches: read as '%s', %.17g m\n", li.name.c_str(), li.metres);
    CHECK(std::fabs(volumeOfText(in) - 6) <= 1e-12 && std::fabs(volumeOfText(m) - 6) <= 1e-12);
    // a file that names no unit (the files written by hand here): not stated, taken as millimetres
    { const StepLength l0 = lengthIn(paraboloidBlockFile()); CHECK(!l0.stated && l0.metres == 1e-3); }
    // read -> written -> read, through the one entrance and as trimmed faces, of both kinds of solids, and by the writer of step.hpp
    for (const std::string* t : {&m, &in}) { const StepLength l0 = lengthIn(*t);
      const std::vector<AnyRead> rs = anySolidsOfStep(*t); CHECK(rs.size() == 1 && rs[0].ok && rs[0].length.stated && rs[0].length.metres == l0.metres);
      if (rs.size() == 1 && rs[0].ok) { TbStepOptions o2; o2.length = rs[0].length; const std::string t2 = anyWriteStep(rs[0].solid, "part", nullptr, o2); const StepLength l2 = lengthIn(t2);
        CHECK(l2.stated && std::fabs(l2.metres - l0.metres) <= 1e-15 * l0.metres && l2.name == l0.name); const std::vector<AnyRead> r2 = anySolidsOfStep(t2); CHECK(r2.size() == 1 && r2[0].ok && std::fabs(anyVolume(r2[0].solid) - 6) <= 1e-12); }
      const std::vector<TbRead> ts = tbSolidsOfStepAny(*t); CHECK(ts.size() == 1 && ts[0].ok && ts[0].length.stated && ts[0].length.metres == l0.metres);
      const std::string t3 = writeStep(boxM(q(0), q(0), q(0), q(3), q(2), q(1)), "part", l0); const StepLength l3 = lengthIn(t3); CHECK(l3.stated && std::fabs(l3.metres - l0.metres) <= 1e-15 * l0.metres); }
    { const std::string t3 = writeStep(boxM(q(0), q(0), q(0), q(3), q(2), q(1))); CHECK(lengthIn(t3).metres == 1e-3 && lengthIn(t3).stated); }
    // refused: a unit that is no length
    { TbStepOptions ob; ob.length.metres = 0; try { tbWriteStep(B, "part", nullptr, ob); CHECK(false); } catch (const BoolError& e) { CHECK(e.stage == "input"); }
      ob.length.metres = -1; try { tbWriteStep(B, "part", nullptr, ob); CHECK(false); } catch (const BoolError& e) { CHECK(e.stage == "input"); } }
    // random: any length there and back, twice
    { int same = 0; for (int i = 0; i < RANDOM_N; ++i) { const double metres = std::pow(10.0, std::uniform_real_distribution<double>(-6, 3)(rng)); TbStepOptions o2; o2.length = stepLengthOf(metres, "my unit");
        const StepLength l1 = lengthIn(tbWriteStep(B, "part", nullptr, o2)); o2.length = l1; const StepLength l2 = lengthIn(tbWriteStep(B, "part", nullptr, o2));
        const bool ok = l1.stated && l2.stated && std::fabs(l1.metres - metres) <= 1e-15 * metres && std::fabs(l2.metres - metres) <= 2e-15 * metres && l1.name == l2.name; CHECK(ok); same += ok; }
      std::printf("  random units of length: %d of %d come back, there and back twice\n", same, RANDOM_N); }
  } catch (const std::exception& e) { CHECK(false); std::printf("  THREW: %s\n", e.what()); }
  std::printf("  (%.0f s)\n", now() - t0);
}

// ---- the referee itself, on faces of B-spline surfaces (2026-12-10). Found on a real part (ABC 00000100, solid 2: a
// B-spline surface that closes round an axis, with 30 scallops cut into its face): the referee's volume was 1.2e-5
// off the solid's and 1.7e-4 off with its loops carried onto the curves of the surfaces - and the solid was right.
// Two things in the referee: (1) the flux through a face on a B-spline surface was a sum line by line over a
// polygon, which converges like 1 / (the number of lines) where a loop runs along a line or touches one; it is now
// the integral along the loops (Green's theorem in the surface's parameters), and the sum line by line is kept as a
// second number; (2) carrying a loop onto the curve of a B-spline surface and another surface stopped at the seam of
// a surface that closes, and the nodes beyond the seam stayed on it.
// The files: a surface of revolution about the z axis written as a rational B-spline surface that closes (two half
// turns; its seam at the angle 0), the profile (r, z) a cubic with control points (1, 0), (b, 1), (b2, 2), (1, 3),
// times s. Its volume is the integral of pi r^2 dz, a polynomial: z = 3 t, and
//   the barrel (b2 = b): r = 1 + 3 (b - 1) t (1 - t), the integral of r^2 dt = 1 + a / 3 + a^2 / 30, a = 3 (b - 1);
//   the pin (b2 = 1):    r = 1 + 3 (b - 1) t (1 - t)^2, the integral = 1 + (b - 1) / 2 + 9 (b - 1)^2 / 105 - there
//                        the profile ends along the axis, and a cylinder of radius 1 (with an equation) of height c
//                        goes on from it: the two TOUCH along the circle between them.
// phi: where on their circles the vertices are (0: on the seam). off: the circles between the B-spline surface and
// its neighbours are written with the radius (1 + off) - the file's edges are then not on its surfaces, as in the
// real part, and the volume `snapped` (the loops carried onto the curves of the surfaces) must not care.
static int revolvedSurface(Sf& F, const double R[4], double s) {
  const double CX[7] = {1, 1, -1, -1, -1, 1, 1}, CY[7] = {0, 2, 2, 0, -2, -2, 0}, W[7] = {1, 1.0 / 3, 1.0 / 3, 1, 1.0 / 3, 1.0 / 3, 1}; std::string rows, ws;
  for (int i = 0; i < 4; ++i) { std::string row, w; for (int j = 0; j < 7; ++j) { row += (row.empty() ? "" : ",") + Sf::ref(F.pt(P3{s * R[i] * CX[j], s * R[i] * CY[j], s * i})); w += (w.empty() ? "" : ",") + num(W[j]); } rows += (rows.empty() ? "(" : ",(") + row + ")"; ws += (ws.empty() ? "(" : ",(") + w + ")"; }
  return F.add("(BOUNDED_SURFACE()B_SPLINE_SURFACE(3,3,(" + rows + "),.UNSPECIFIED.,.F.,.T.,.F.)B_SPLINE_SURFACE_WITH_KNOTS((4,4),(4,3,4),(0.,1.),(0.,1.,2.),.UNSPECIFIED.)GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_SURFACE((" + ws + "))REPRESENTATION_ITEM('')SURFACE())");
}
static std::string revolvedFile(bool pin, double b, double c, double s, double phi, double off, double* known) {
  Sf F; const double R[4] = {1, b, pin ? 1 : b, 1};
  const int surf = revolvedSurface(F, R, s);
  const P3 d{std::cos(phi), std::sin(phi), 0}, z{0, 0, 1}; const double ro = s * (1 + off), H = 3 * s, top = pin ? H + c * s : H;
  const int v0 = F.vertex(P3{ro * d[0], ro * d[1], 0}), v1 = F.vertex(P3{ro * d[0], ro * d[1], H});
  const int e0 = F.edge(v0, v0, F.circle(P3{0, 0, 0}, z, d, ro)), e1 = F.edge(v1, v1, F.circle(P3{0, 0, H}, z, d, ro));
  std::vector<int> faces{F.face(surf, false, {{{e0, true}}, {{e1, false}}}), F.face(F.plane(P3{0, 0, 0}, P3{0, 0, -1}), true, {{{e0, false}}})};
  if (pin) { const P3 A{s * d[0], s * d[1], H}, B{s * d[0], s * d[1], top}; const int vB = F.vertex(B), e2 = F.edge(vB, vB, F.circle(P3{0, 0, top}, z, d, s)), eS = F.edge(v1, vB, F.line(off == 0 ? A : P3{ro * d[0], ro * d[1], H}, B));
    faces.push_back(F.face(F.cylinder(P3{0, 0, 0}, z, s), true, {{{e1, true}, {eS, true}, {e2, false}, {eS, false}}})); faces.push_back(F.face(F.plane(P3{0, 0, top}, z), true, {{{e2, true}}})); }
  else faces.push_back(F.face(F.plane(P3{0, 0, H}, z), true, {{{e1, true}}}));
  const double a = 3 * (b - 1); *known = PI * s * s * s * (pin ? 3 * (1 + (b - 1) / 2 + 9 * (b - 1) * (b - 1) / 105) + c : 3 * (1 + a / 3 + a * a / 30));
  return F.solid(faces);
}
// The wedge of the barrel between the half planes through the axis at the angles p1 < p2: the face on the B-spline
// surface has two edges along meridians - lines of the sum line by line, at parameters that are no knots (the angle
// 0 is the seam: p1 < 0 < p2 puts it inside the face). The volume is the barrel's times (p2 - p1) / 2 pi.
static std::string wedgeFile(double b, double s, double p1, double p2, double* known) {
  Sf F; const double R[4] = {1, b, b, 1};
  const int surf = revolvedSurface(F, R, s);
  const double H = 3 * s; const P3 z{0, 0, 1}, d1{std::cos(p1), std::sin(p1), 0}, d2{std::cos(p2), std::sin(p2), 0}, O0{0, 0, 0}, O1{0, 0, H}, A1{s * d1[0], s * d1[1], 0}, A2{s * d2[0], s * d2[1], 0}, B1{s * d1[0], s * d1[1], H}, B2{s * d2[0], s * d2[1], H};
  const int vO0 = F.vertex(O0), vO1 = F.vertex(O1), vA1 = F.vertex(A1), vA2 = F.vertex(A2), vB1 = F.vertex(B1), vB2 = F.vertex(B2);
  auto meridian = [&](const P3& d) { std::vector<P3> c; for (int i = 0; i < 4; ++i) c.push_back(P3{s * R[i] * d[0], s * R[i] * d[1], s * i}); return F.bezier(c); };
  const int eb = F.edge(vA1, vA2, F.circle(O0, z, d1, s)), et = F.edge(vB1, vB2, F.circle(O1, z, d1, s)), m1 = F.edge(vA1, vB1, meridian(d1)), m2 = F.edge(vA2, vB2, meridian(d2));
  const int r1b = F.edge(vO0, vA1, F.line(O0, A1)), r2b = F.edge(vO0, vA2, F.line(O0, A2)), r1t = F.edge(vO1, vB1, F.line(O1, B1)), r2t = F.edge(vO1, vB2, F.line(O1, B2)), ax = F.edge(vO0, vO1, F.line(O0, O1));
  const double a = 3 * (b - 1); *known = PI * s * s * s * 3 * (1 + a / 3 + a * a / 30) * (p2 - p1) / (2 * PI);
  return F.solid({F.face(surf, false, {{{eb, true}, {m2, true}, {et, false}, {m1, false}}}), F.face(F.plane(O0, P3{0, 0, -1}), true, {{{eb, false}, {r1b, false}, {r2b, true}}}), F.face(F.plane(O1, z), true, {{{et, true}, {r2t, false}, {r1t, true}}}),
                  F.face(F.plane(O0, P3{-d2[1], d2[0], 0}), true, {{{ax, true}, {r2t, true}, {m2, false}, {r2b, false}}}), F.face(F.plane(O0, P3{d1[1], -d1[0], 0}), true, {{{r1b, true}, {m1, true}, {r1t, false}, {ax, false}}})});
}
// The wedge with a step: between p1 and pm the barrel's whole height, between pm and p2 only up to the profile's
// parameter t1 (the height 3 s t1, where the barrel's radius is s r(t1)). The face on the B-spline surface is an L in
// the parameters: its edge along the meridian at pm lies along a line of the sum INSIDE the face's range, where the
// sum line by line jumps (the wedge's two other meridians are the ends of the range). The volume: with
// I(t) = t + 2 a (t^2 / 2 - t^3 / 3) + a^2 (t^3 / 3 - t^4 / 2 + t^5 / 5), a = 3 (b - 1) - the integral of r^2 from 0 to t -
// it is s^3 (3 I(1) (pm - p1) + 3 I(t1) (p2 - pm)) / 2.
static std::string steppedWedgeFile(double b, double s, double p1, double pm, double p2, double t1, double* known) {
  Sf F; const double R[4] = {1, b, b, 1}; const int surf = revolvedSurface(F, R, s);
  // the profile (r, z) cut in two at t1 (de Casteljau): lo = its part below, hi = its part above
  double lo[4][2], hi[4][2], c[4][2]; for (int i = 0; i < 4; ++i) { c[i][0] = R[i]; c[i][1] = i; }
  for (int k = 0; k < 4; ++k) { lo[k][0] = c[0][0]; lo[k][1] = c[0][1]; hi[3 - k][0] = c[3 - k][0]; hi[3 - k][1] = c[3 - k][1]; for (int i = 0; i + k < 3; ++i) for (int q = 0; q < 2; ++q) c[i][q] = (1 - t1) * c[i][q] + t1 * c[i + 1][q]; }
  const double r1 = s * lo[3][0], z1 = s * lo[3][1], H = 3 * s; const P3 z{0, 0, 1}, d1{std::cos(p1), std::sin(p1), 0}, dm{std::cos(pm), std::sin(pm), 0}, d2{std::cos(p2), std::sin(p2), 0};
  auto at = [&](const P3& d, double r, double h) { return P3{r * d[0], r * d[1], h}; };
  auto curve = [&](const P3& d, const double q[4][2]) { std::vector<P3> cp; for (int i = 0; i < 4; ++i) cp.push_back(at(d, s * q[i][0], s * q[i][1])); return F.bezier(cp); };
  const double full[4][2] = {{R[0], 0}, {R[1], 1}, {R[2], 2}, {R[3], 3}};
  const P3 O0{0, 0, 0}, Oz{0, 0, z1}, O1{0, 0, H}, A1 = at(d1, s, 0), A2 = at(d2, s, 0), C2 = at(d2, r1, z1), Cm = at(dm, r1, z1), Bm = at(dm, s, H), B1 = at(d1, s, H);
  const int vO0 = F.vertex(O0), vOz = F.vertex(Oz), vO1 = F.vertex(O1), vA1 = F.vertex(A1), vA2 = F.vertex(A2), vC2 = F.vertex(C2), vCm = F.vertex(Cm), vBm = F.vertex(Bm), vB1 = F.vertex(B1);
  const int eb = F.edge(vA1, vA2, F.circle(O0, z, d1, s)), ec = F.edge(vCm, vC2, F.circle(Oz, z, dm, r1)), et = F.edge(vB1, vBm, F.circle(O1, z, d1, s));
  const int m1 = F.edge(vA1, vB1, curve(d1, full)), m2 = F.edge(vA2, vC2, curve(d2, lo)), mm = F.edge(vCm, vBm, curve(dm, hi));
  const int r1b = F.edge(vO0, vA1, F.line(O0, A1)), r2b = F.edge(vO0, vA2, F.line(O0, A2)), rc2 = F.edge(vOz, vC2, F.line(Oz, C2)), rcm = F.edge(vOz, vCm, F.line(Oz, Cm)), rtm = F.edge(vO1, vBm, F.line(O1, Bm)), rt1 = F.edge(vO1, vB1, F.line(O1, B1));
  const int ax0 = F.edge(vO0, vOz, F.line(O0, Oz)), ax1 = F.edge(vOz, vO1, F.line(Oz, O1));
  const double a = 3 * (b - 1); auto I = [&](double t) { return t + 2 * a * (t * t / 2 - t * t * t / 3) + a * a * (t * t * t / 3 - t * t * t * t / 2 + t * t * t * t * t / 5); };
  *known = s * s * s * (3 * I(1) * (pm - p1) + 3 * I(t1) * (p2 - pm)) / 2;
  return F.solid({F.face(surf, false, {{{eb, true}, {m2, true}, {ec, false}, {mm, true}, {et, false}, {m1, false}}}), F.face(F.plane(O0, P3{0, 0, -1}), true, {{{eb, false}, {r1b, false}, {r2b, true}}}),
                  F.face(F.plane(O1, z), true, {{{et, true}, {rtm, false}, {rt1, true}}}), F.face(F.plane(Oz, z), true, {{{ec, true}, {rc2, false}, {rcm, true}}}),
                  F.face(F.plane(O0, P3{-d2[1], d2[0], 0}), true, {{{ax0, true}, {rc2, true}, {m2, false}, {r2b, false}}}), F.face(F.plane(O0, P3{-dm[1], dm[0], 0}), true, {{{ax1, true}, {rtm, true}, {mm, false}, {rcm, false}}}),
                  F.face(F.plane(O0, P3{d1[1], -d1[0], 0}), true, {{{r1b, true}, {m1, true}, {rt1, false}, {ax1, false}, {ax0, false}}})});
}
struct RefTally { int n = 0, readByKernel = 0; double worst = 0, worstSnapped = 0, worstScan = 0, worstKernel = 0; };
// one file: the referee's volume and the volume with the loops carried onto the curves against the formula (and, where
// the file is exact and the kernel reads it, against the kernel's own volume); the sum line by line near the integral
static void refereeOn(const char* name, const std::string& text, double known, bool exact, bool kernel, int notCarried, RefTally& A, bool say, bool alongLines = false) {
  std::vector<LooseBrep> bs; try { bs = readStep(text); } catch (const std::exception& e) { CHECK(false); std::printf("  %s: THREW %s\n", name, e.what()); return; }
  CHECK(bs.size() == 1); if (bs.size() != 1) return;
  const rvtool::rv2::Result r = rvtool::rv2::volume(bs[0], false, false), few = rvtool::rv2::volume(bs[0], false, false, false, 300), sn = rvtool::rv2::volume(bs[0], false, false, true);
  const double rel = std::fabs(r.V - known) / known, relSn = std::fabs(sn.V - known) / known, relScan = r.scanDiff / known; ++A.n;
  CHECK(r.bad == 0 && sn.bad == 0 && few.bad == 0);
  if (exact) { CHECK(rel <= 1e-10); A.worst = std::max(A.worst, rel); }
  else if (say) CHECK(rel > 1e-8);                                   // (the file's edges are off its surfaces: its own volume is another)
  CHECK(std::fabs(few.V - r.V) <= 1e-13 * known);                    // the integral along the loops does not depend on the number of lines ...
  CHECK(r.scan.at(0) != 0 && few.scan.at(0) != 0 && relScan <= (alongLines ? 1e-3 : 1e-6));  // ... the sum line by line is there, and near (the first face is the one on the B-spline surface)
  if (alongLines) CHECK(relScan > 1e-9 && few.scanDiff > r.scanDiff);  // (a loop along the lines of the sum: there the sum is coarse, and coarser with fewer lines - what the referee's volume was before)
  CHECK(sn.snapped > 0 && sn.unsnapped == notCarried && relSn <= 1e-9);  // carried onto the curves of the surfaces: the solid of the SURFACES, whatever the edges say (notCarried: the seam of the pin's cylinder, in its face twice)
  A.worstSnapped = std::max(A.worstSnapped, relSn); A.worstScan = std::max(A.worstScan, relScan);
  double vk = -1; std::string whyNot;
  if (kernel) { TbSolid T; TbReadInfo info; try { if (tbSolidOfBrepAny(bs[0], 1e-5, T, info)) vk = tbVolume(T).mean(); else whyNot = info.why + " | " + info.whyTangent; } catch (const std::exception& e) { whyNot = e.what(); }
    if (vk > 0) { ++A.readByKernel; const double relK = std::fabs(vk - sn.V) / known; CHECK(relK <= 1e-9 && std::fabs(vk - known) <= 1e-9 * known); A.worstKernel = std::max(A.worstKernel, relK); } }
  if (say) { std::printf("  %-46s referee %.1e, with 300 lines the same to %.1e; line by line %.1e (300 lines: %.1e); onto the curves %.1e (%d edges)", name, rel, std::fabs(few.V - r.V) / known, relScan, few.scanDiff / known, relSn, sn.snapped);
    if (vk > 0) std::printf("; the kernel %.1e\n", std::fabs(vk - known) / known); else if (kernel) std::printf("; the kernel does not read it: %.90s\n", whyNot.c_str()); else std::printf("\n"); }
}
static void testReferee() {
  std::printf("[the referee on faces of B-spline surfaces: the integral along the loops, the loops carried across a seam]\n");
  RefTally A; double known = 0; const double t0 = now();
  // known answers: the barrel and the pin, the vertices on the seam and away from it
  { const std::string t = revolvedFile(false, 1.3, 0, 1, 2.0, 0, &known); CHECK(std::fabs(known - PI * 3.981) < 1e-12); refereeOn("a barrel, its circles across the seam", t, known, true, true, 0, A, true); }
  { const std::string t = revolvedFile(false, 1.3, 0, 1, 0.0, 0, &known); refereeOn("a barrel, its vertices on the seam", t, known, true, true, 0, A, true); }
  { const std::string t = revolvedFile(true, 1.4, 2, 1, 2.0, 0, &known); CHECK(std::fabs(known - PI * (3 * (1 + 0.2 + 9 * 0.16 / 105) + 2)) < 1e-12); refereeOn("a pin (the surfaces touch along a circle)", t, known, true, true, 2, A, true); }
  { const std::string t = revolvedFile(true, 0.8, 1, 2.5, 0.0, 0, &known); refereeOn("a pin with a waist, its vertices on the seam", t, known, true, true, 2, A, true); }
  // degenerate: the file's circles off its surfaces (5 and 20 parts in a million of the size - the real part: 3 tolerances of 1e-5)
  { const std::string t = revolvedFile(false, 1.3, 0, 1, 2.0, 5e-6, &known); refereeOn("a barrel, its circles 5e-6 off the surfaces", t, known, false, false, 0, A, true); }
  { const std::string t = revolvedFile(false, 0.75, 0, 1, 4.0, -2e-5, &known); refereeOn("a barrel with a waist, its circles 2e-5 inside", t, known, false, false, 0, A, true); }
  { const std::string t = revolvedFile(true, 1.4, 2, 1, 2.0, 5e-6, &known); refereeOn("a pin, the circles 5e-6 off the surfaces", t, known, false, false, 2, A, true); }
  // degenerate: edges along lines of the sum, at parameters that are no knots - at the ends of the face's range, and inside it (where the sum line by line is coarse)
  { const std::string t = wedgeFile(1.3, 1, 0.5, 2.5, &known); refereeOn("a wedge of the barrel (edges along meridians)", t, known, true, true, 0, A, true); }
  { const std::string t = wedgeFile(0.8, 2, -1.0, 1.2, &known); refereeOn("a wedge of a waist, the seam inside its face", t, known, true, true, 0, A, true); }
  { const std::string t = steppedWedgeFile(1.3, 1, 0.5, 1.7, 2.9, 0.4, &known); refereeOn("a wedge with a step (an edge along a line inside)", t, known, true, true, 0, A, true, true); }
  { const std::string t = steppedWedgeFile(0.8, 2, -1.0, 0.3, 1.2, 0.65, &known); refereeOn("a stepped wedge of a waist, the seam inside", t, known, true, true, 0, A, true, true); }
  // degenerate: every loop along lines of the sum (the block under a paraboloid: its face is the whole rectangle of the patch's parameters)
  try { const std::vector<LooseBrep> bs = readStep(paraboloidBlockFile()); const rvtool::rv2::Result r = rvtool::rv2::volume(bs.at(0), false, false), few = rvtool::rv2::volume(bs.at(0), false, false, false, 30);
    CHECK(r.bad == 0 && std::fabs(r.V - (8 - 4.0 / 3)) <= 1e-12 * 8 && std::fabs(few.V - r.V) <= 1e-13 * 8 && r.scanDiff <= 1e-6 * 8);
    std::printf("  %-46s referee %.1e, with 30 lines the same to %.1e; line by line %.1e (30 lines: %.1e)\n", "the block under a paraboloid", std::fabs(r.V - (8 - 4.0 / 3)) / (8 - 4.0 / 3), std::fabs(few.V - r.V) / 8, r.scanDiff / 8, few.scanDiff / 8); }
  catch (const std::exception& e) { CHECK(false); std::printf("  THREW: %s\n", e.what()); }
  // random (the same numbers on every machine: the generator's own integers)
  std::mt19937 rng(20261210); auto real = [&](double lo, double hi) { return lo + (hi - lo) * (double)(rng() >> 8) / 16777216.0; };
  const RefTally before = A;
  for (int i = 0; i < RANDOM_N; ++i) { const bool pin = i % 2 == 1; const double b = real(0.7, 1.5), c = real(0.5, 2), s = real(0.5, 3), phi = real(0, 2 * PI); const bool offIt = i % 3 == 2; const double off = offIt ? (i % 2 ? -1 : 1) * real(2e-6, 2e-5) : 0;
    char name[64]; std::snprintf(name, sizeof name, "random %d", i);
    if (i % 4 == 0) { const double p1 = real(-3, 3), p2 = p1 + real(0.4, 2.8); if (i % 8 == 0) refereeOn(name, wedgeFile(b, s, p1, p2, &known), known, true, i < 6, 0, A, false); else refereeOn(name, steppedWedgeFile(b, s, p1, p1 + real(0.2, 0.8) * (p2 - p1), p2, real(0.2, 0.8), &known), known, true, i < 6, 0, A, false, true); }
    else refereeOn(name, revolvedFile(pin, b, c, s, phi, off, &known), known, !offIt, !offIt && i < 6, pin ? 2 : 0, A, false); }
  std::printf("  %d files (%d random): the referee off the formula by %.1e at most, with the loops carried onto the curves %.1e; the sum line by line off the integral by %.1e at most; the kernel read %d and is off the referee by %.1e at most (%.0f s)\n",
              A.n, A.n - before.n, A.worst, A.worstSnapped, A.worstScan, A.readByKernel, A.worstKernel, now() - t0);
}

// ---------------------------------------------------------------- the parts of a face, proved; the poles of a sphere; read back (2026-12-21)
// Found on a real part (00000171 less a turned block): the wall of a cylinder with a circle at either end and two
// windows was written as TWO faces - the wall with one window, and the other window as the one bound of a face of its
// own. The writer told the parts of a face from the display mesh, and the mesh was not the face. Now the parts are
// proved (tb.hpp: faceRings, innerRings), every face on a cylinder or a cone is looked at once more as it is written,
// and a file can be read back against its solid (tbStepReadBack). And: Rhino 8 read 33 files with a ball as the tool
// as an open shell and a whole sphere - a ring of a face crossed the half circle between the poles of the sphere of
// the file; a sphere is now written with its poles and that half circle away from the edges of its faces.
static TbSolid blockTb(const V3& o, const V3& U, const V3& V, const V3& W) { return tbOf(toMixed(dot(cross(U, V), W).sign() > 0 ? detail::makeBlock(o, U, V, W) : detail::makeBlock(o, V, U, W))); }
// the number of bounds of every ADVANCED_FACE of the file that lies on a surface of the kind `word`
static std::vector<size_t> boundsOn(const std::string& text, const char* word) {
  std::vector<size_t> out; const std::string k = "=ADVANCED_FACE('',(";
  for (size_t p = text.find(k); p != std::string::npos; p = text.find(k, p + 1)) { const size_t a = p + k.size(), e = text.find(')', a); if (e == std::string::npos) break;
    size_t n = 0; for (size_t i = a; i < e; ++i) if (text[i] == '#') ++n;
    int sf = 0; if (std::sscanf(text.c_str() + e, "),#%d", &sf) != 1) continue;
    const std::string kk = "\n#" + std::to_string(sf) + "="; const size_t at = text.find(kk); if (at != std::string::npos && text.compare(at + kk.size(), std::strlen(word), word) == 0) out.push_back(n); }
  std::sort(out.begin(), out.end()); return out;
}
// The spheres of a file as its text gives them: centre, axis, reference direction, radius.
struct FileSphere { P3 o, z, x; double r; };
static std::vector<FileSphere> spheresOf(const std::string& text) {
  auto line = [&](int id) { const std::string k = "\n#" + std::to_string(id) + "="; const size_t a = text.find(k); if (a == std::string::npos) return std::string(); const size_t e = text.find(';', a); return text.substr(a + k.size(), e - a - k.size()); };
  auto triple = [&](int id) { P3 x{0, 0, 0}; const std::string t = line(id); const size_t a = t.find(",("); if (a != std::string::npos) std::sscanf(t.c_str() + a + 2, "%lf,%lf,%lf", &x[0], &x[1], &x[2]); return x; };
  std::vector<FileSphere> out; const std::string k = "=SPHERICAL_SURFACE('',#";
  for (size_t p = text.find(k); p != std::string::npos; p = text.find(k, p + 1)) {
    int pl = 0, a = 0, b = 0, c = 0; FileSphere t; t.r = 0; if (std::sscanf(text.c_str() + p + k.size(), "%d,%lf", &pl, &t.r) != 2) continue;
    if (std::sscanf(line(pl).c_str(), "AXIS2_PLACEMENT_3D('',#%d,#%d,#%d", &a, &b, &c) != 3) continue;
    t.o = triple(a); t.z = triple(b); t.x = triple(c); out.push_back(t); }
  return out;
}
// How often the BORDER of a face of the solid on a sphere of the file crosses the half circle from pole to pole at
// which the turn of that sphere starts (the half plane through its axis and its reference direction), or comes within
// 1e-6 of a radian of a pole. Told from the display mesh of the solid (tb_mesh.hpp) - the sides of triangles that
// belong to one triangle of the face only -, which shares nothing with how the writer chooses the two directions
// (that works on the points of the edges). judged: the faces found on spheres.
static int sphereStartCrossed(const TbSolid& T, const std::string& text, int* judged = nullptr) {
  const TbMesh M = tbMesh(T, 8); const std::vector<FileSphere> sph = spheresOf(text); int bad = 0; if (judged) *judged = 0;
  const int nF = (int)T.faces.size(); std::vector<std::vector<int>> tris((size_t)nF);
  for (size_t t = 0; t < M.face.size(); ++t) if (M.face[t] >= 0 && M.face[t] < nF && M.tri[3 * t] != M.tri[3 * t + 1] && M.tri[3 * t + 1] != M.tri[3 * t + 2] && M.tri[3 * t] != M.tri[3 * t + 2]) tris[(size_t)M.face[t]].push_back((int)t);
  auto pos = [&](int i) { return P3{M.pos[(size_t)i * 3], M.pos[(size_t)i * 3 + 1], M.pos[(size_t)i * 3 + 2]}; };
  for (int f = 0; f < nF; ++f) { if (tris[(size_t)f].empty()) continue;
    const std::vector<BezierPatch>& S = T.surfaces[(size_t)T.faces[(size_t)f].surf]; if (S.size() == 1 && tb_detail::flatPatch(S[0]).flat) continue;
    for (const FileSphere& t : sph) { const double zl = lenP(t.z); const P3 z{t.z[0] / zl, t.z[1] / zl, t.z[2] / zl}; const double xz = dotP(t.x, z); P3 x{t.x[0] - xz * z[0], t.x[1] - xz * z[1], t.x[2] - xz * z[2]}; const double xl = lenP(x); for (double& c : x) c /= xl; const P3 y = crossP(z, x);
      bool on = true; for (int tr : tris[(size_t)f]) for (int k = 0; k < 3 && on; ++k) if (!(std::fabs(lenP(sub3(pos(M.tri[(size_t)tr * 3 + k]), t.o)) - t.r) <= 1e-7 * t.r)) on = false;
      if (!on) continue;
      std::map<std::pair<int, int>, int> sides;
      for (int tr : tris[(size_t)f]) for (int k = 0; k < 3; ++k) { const int a = M.tri[(size_t)tr * 3 + k], b = M.tri[(size_t)tr * 3 + (k + 1) % 3]; ++sides[{std::min(a, b), std::max(a, b)}]; }
      for (const auto& kv : sides) { if (kv.second != 1) continue; const P3 a = sub3(pos(kv.first.first), t.o), b = sub3(pos(kv.first.second), t.o);
        const double la = std::atan2(dotP(a, y), dotP(a, x)); double d = std::fmod(std::atan2(dotP(b, y), dotP(b, x)) - la, 2 * PI); if (d > PI) d -= 2 * PI; if (d <= -PI) d += 2 * PI;
        if (std::fabs(la) < PI / 2 && ((la < 0) != (la + d < 0) || la == 0 || la + d == 0)) ++bad;
        if (std::hypot(dotP(a, x), dotP(a, y)) <= 1e-6 * t.r || std::hypot(dotP(b, x), dotP(b, y)) <= 1e-6 * t.r) ++bad; }
      if (judged) ++*judged; break; } }
  return bad;
}
static void testParts() {
  std::printf("[the parts of a face are proved; a sphere has its poles where its faces are not; every file read back against its solid, with points]\n");
  const double t0 = now(); const Tally before = g_all; TbStepReport R; std::string text; int files = 0, same = 0, asked = 0, told = 0, opRefused = 0; double backSeconds = 0, writeSeconds = 0;
  // the file read back by the kernel's reader is the solid: faces, volume, points (tbStepReadBack)
  auto back = [&](const char* name, const TbSolid& T) { const double a = now(); TbStepReport r2; const std::string t2 = tbWriteStep(T, name, &r2); writeSeconds += now() - a;
    const TbStepBack B = tbStepReadBack(T, t2, r2, 12, 30); ++files; CHECK(B.verdict == 1 && B.wrong == 0 && B.told > 0); if (B.verdict == 1) ++same; asked += B.asked; told += B.told; backSeconds += B.seconds;
    if (B.verdict != 1) std::printf("  %s: read back: verdict %d, %s\n", name, B.verdict, B.why.c_str()); };
  auto made = [&](const char* name, const std::function<TbSolid()>& make, TbSolid& T) { try { T = make(); return !T.faces.empty(); } catch (const BoolError& e) { if (e.stage == "internal") { CHECK(false); std::printf("  %s: %s\n", name, e.what()); } ++opRefused; return false; } };
  const TbSolid shaft = tbOf(cylZ(q(0), q(0), q(1), q(0), q(4)));
  // ---- known: a shaft with two windows - a block through it, across its axis (the shape of the real part)
  // (the block: 6 long along (c, s, 0), 1/2 wide, from z = 1 to z = 3; the volume it takes: 2 (2 a sqrt(1 - a^2) + 2 asin a), a = 1/4)
  const double aD = 0.25, taken = 2 * (2 * aD * std::sqrt(1 - aD * aD) + 2 * std::asin(aD));
  auto across = [&](const Q& c, const Q& s) { const V3 U(c * q(6), s * q(6), q(0)), V(q(0) - s * q(1, 2), c * q(1, 2), q(0)), W(q(0), q(0), q(2)); return blockTb(V3(q(0), q(0), q(2)) - U * q(1, 2) - V * q(1, 2) - W * q(1, 2), U, V, W); };
  // (round the axis: the windows at 16 places, some across the lines where the patches of the cylinder meet and where the turn of the cylinder of the file starts)
  const long long turns[8][2] = {{1, 0}, {3, 4}, {0, 1}, {-4, 3}, {5, 12}, {-12, 5}, {7, 24}, {-24, 7}}; const long long hyp[8] = {1, 5, 1, 5, 13, 13, 25, 25};
  TbSolid twoWindows; int walls = 0;
  for (int i = 0; i < 8; ++i) { const Q c = q(turns[i][0], hyp[i]), s = q(turns[i][1], hyp[i]); char name[96]; std::snprintf(name, sizeof name, "a shaft with two windows, turned %d", i); TbSolid T;
    if (!made(name, [&] { const TbSolid B = across(c, s); const TbSolid X = tbBoolean(shaft, B, Op::Difference); CHECK(g_pts.op(shaft, B, X, Op::Difference, name, 4, 8)); return X; }, T)) continue;
    Want w; w.known = 4 * PI - taken; if (!trip(name, T, w, R, text, i == 0)) continue;
    CHECK(R.faces == 7 && R.tbFaces == 7 && R.splitFaces == 0);
    CHECK(boundsOn(text, "CYLINDRICAL_SURFACE") == std::vector<size_t>{4}); ++walls;  // (ONE face on the cylinder: its two circles and its two windows)
    back(name, T); if (i == 0) twoWindows = T; }
  CHECK(walls == 8);
  // ... the block alone inside the shaft: two faces on the cylinder, one bound each
  { TbSolid T; if (made("the block inside the shaft", [&] { const TbSolid B = across(q(3, 5), q(4, 5)); const TbSolid X = tbBoolean(shaft, B, Op::Intersection); CHECK(g_pts.op(shaft, B, X, Op::Intersection, "the block inside the shaft", 4, 8)); return X; }, T)) {
      Want w; w.known = taken; if (trip("the block inside the shaft", T, w, R, text)) { CHECK(boundsOn(text, "CYLINDRICAL_SURFACE") == (std::vector<size_t>{1, 1})); back("the block inside the shaft", T); } } }
  // ... and the turned block of the tool (R = Rz(3/5, 4/5) Rx(5/13, 12/13); through the shaft along R ez)
  { const Q c1 = q(3, 5), s1 = q(4, 5), c2 = q(5, 13), s2 = q(12, 13); const V3 e0(c1, s1, q(0)), e1(q(0) - s1 * c2, c1 * c2, s2), e2(s1 * s2, q(0) - c1 * s2, c2);
    for (int op = 0; op < 3; ++op) { const Op o = op == 0 ? Op::Union : op == 1 ? Op::Intersection : Op::Difference; char name[96]; std::snprintf(name, sizeof name, "a shaft and a turned block, op %d", op); TbSolid T;
      if (!made(name, [&] { const V3 U = e0 * q(3, 8), V = e1 * q(5, 8), W = e2 * q(6); const TbSolid B = blockTb(V3(q(1, 16), q(-1, 16), q(2)) - U * q(1, 2) - V * q(1, 2) - W * q(1, 2), U, V, W); const TbSolid X = tbBoolean(shaft, B, o); CHECK(g_pts.op(shaft, B, X, o, name, 4, 8)); return X; }, T)) continue;
      if (!trip(name, T, Want(), R, text)) continue;
      if (op == 2) CHECK(boundsOn(text, "CYLINDRICAL_SURFACE") == std::vector<size_t>{4});
      back(name, T); } }
  // ---- a solid that is not what it says: the second window given to a face of its own (what the writer itself made
  // of the real part until 2026-12-21). The last look at the faces on cylinders refuses it; nothing is written.
  if (!twoWindows.faces.empty()) { TbSolid X = twoWindows; int wall = -1; std::vector<std::vector<size_t>> rs;
    for (size_t f = 0; f < X.faces.size(); ++f) { const std::vector<std::vector<size_t>> r = tb_detail::ringsOfFace(X, X.faces[f]); if (r.size() == 4) { wall = (int)f; rs = r; } }
    CHECK(wall >= 0);
    if (wall >= 0) { int win = -1; for (size_t r = 0; r < rs.size(); ++r) if (rs[r].size() > 1) win = (int)r;  // (a window: a ring of four edges)
      CHECK(win >= 0);
      if (win >= 0) { TbFace F = X.faces[(size_t)wall], G = F; F.uses.clear(); G.uses.clear(); F.place.clear(); G.place.clear(); F.whole = G.whole = -1;
        for (size_t r = 0; r < rs.size(); ++r) for (size_t k : rs[r]) ((int)r == win ? G : F).uses.push_back(X.faces[(size_t)wall].uses[k]);
        X.faces[(size_t)wall] = F; X.faces.push_back(G);
        CHECK(refusedAs("a window as a face of its own", X, "unsupported")); } } }
  // ---- known: balls. Where the poles are: `aimed` (another axis or reference direction), `poleFaces` (none is free)
  const MixedSolid ballM = toMixed(BallSolid{Sphere{V3(q(0), q(0), q(0)), q(1)}});
  struct BallCase { const char* name; MixedSolid m; double known; size_t aimed, poleFaces; };
  const std::vector<BallCase> balls = {
    {"a slice of a ball", boolean(ballM, boxM(q(-2), q(-2), q(-1, 2), q(2), q(2), q(1, 2)), Op::Intersection), 11 * PI / 12, 1, 0},  // (a band round z)
    {"half a ball", boolean(ballM, boxM(q(-2), q(-2), q(0), q(2), q(2), q(2)), Op::Intersection), 2 * PI / 3, 0, 1},  // (a great circle: every half circle from pole to pole meets it)
    {"a ball less a corner", boolean(ballM, boxM(q(1, 3), q(1, 3), q(1, 3), q(2), q(2), q(2)), Op::Difference), -1, 0, 0},  // (away from the half circle: as it was)
    {"a ball with a notch across the start", boolean(ballM, boxM(q(1, 3), q(-1, 4), q(-1, 4), q(2), q(1, 4), q(1, 4)), Op::Difference), -1, 1, 0},
    {"a ball with a notch at a pole", boolean(ballM, boxM(q(-1, 4), q(-1, 4), q(1, 2), q(1, 4), q(1, 4), q(2)), Op::Difference), -1, 1, 0}};  // (a ring round the pole: the pole in a face of four sides)
  for (const BallCase& bc : balls) { TbSolid T; if (!made(bc.name, [&] { return tbOf(bc.m); }, T)) continue;
    Want w; w.known = bc.known; w.refereeMay = true; if (!trip(bc.name, T, w, R, text)) continue;
    CHECK(R.aimed == bc.aimed && R.poleFaces == bc.poleFaces); if (R.aimed != bc.aimed || R.poleFaces != bc.poleFaces) std::printf("  %s: aimed %zu, pole faces %zu\n", bc.name, R.aimed, R.poleFaces);
    int judged = 0; const int crossed = sphereStartCrossed(T, text, &judged); CHECK(judged >= 1); if (R.poleFaces == 0) CHECK(crossed == 0); else CHECK(crossed > 0);
    { TbStepOptions old; old.poles = false; TbStepReport R0; const std::string t0 = tbWriteStep(T, bc.name, &R0, old); CHECK(R0.aimed == 0 && R0.poleFaces == 0); if (bc.aimed) CHECK(sphereStartCrossed(T, t0) > 0 && t0 != text); else CHECK(t0 == text); }  // (as until 2026-12-21: the ring crosses)
    back(bc.name, T); }
  // ---- random: a ball and a box; a shaft and a block turned about its axis - written, the referee, read back with points
  std::mt19937 rng(20261221); auto uni = [&](int a, int b) { return std::uniform_int_distribution<int>(a, b)(rng); };
  int rnd = 0, aimedN = 0, poleN = 0;
  for (int i = 0; i < RANDOM_N; ++i) { char name[96]; std::snprintf(name, sizeof name, "random: a ball and a box %d", i); TbSolid T;
    const Q cx = q(uni(-6, 6), 8), cy = q(uni(-6, 6), 8), cz = q(uni(-6, 6), 8), r = q(uni(6, 12), 8); const int op = uni(0, 2);
    const Q x0 = q(uni(-14, 4), 8), y0 = q(uni(-14, 4), 8), z0 = q(uni(-14, 4), 8), dx = q(uni(3, 16), 8), dy = q(uni(3, 16), 8), dz = q(uni(3, 16), 8);
    if (!made(name, [&] { const MixedSolid b = toMixed(BallSolid{Sphere{V3(cx, cy, cz), r * r}}); const MixedSolid m = boolean(b, boxM(x0, y0, z0, x0 + dx, y0 + dy, z0 + dz), op == 0 ? Op::Union : op == 1 ? Op::Intersection : Op::Difference);
          TbSolid X; std::string why; if (!tbOfMixed(m, X, why)) throw BoolError("unsupported", why); return X; }, T)) continue;
    Want w; w.refereeMay = true; w.mustRead = false; if (!trip(name, T, w, R, text, false)) continue;
    if (R.surfaces[2] > 0) { ++rnd; aimedN += (int)R.aimed; poleN += (int)R.poleFaces; int judged = 0; const int crossed = sphereStartCrossed(T, text, &judged); if (R.poleFaces == 0) CHECK(crossed == 0); }
    back(name, T); }
  int rndShaft = 0;
  for (int i = 0; i < RANDOM_N; ++i) { char name[96]; std::snprintf(name, sizeof name, "random: a shaft and a block %d", i); TbSolid T;
    const int tn = uni(0, 7), op = uni(0, 2); const Q c = q(turns[tn][0], hyp[tn]), s = q(turns[tn][1], hyp[tn]);
    const Q len = q(uni(6, 28), 8), wid = q(uni(2, 12), 8), hgt = q(uni(4, 40), 8), ox = q(uni(-8, 8), 8), oy = q(uni(-8, 8), 8), oz = q(uni(-4, 36), 8);
    const Op o = op == 0 ? Op::Union : op == 1 ? Op::Intersection : Op::Difference;
    if (!made(name, [&] { const V3 U(c * len, s * len, q(0)), V(q(0) - s * wid, c * wid, q(0)), W(q(0), q(0), hgt); const TbSolid B = blockTb(V3(ox, oy, oz) - U * q(1, 2) - V * q(1, 2) - W * q(1, 2), U, V, W);
          const TbSolid X = tbBoolean(shaft, B, o); CHECK(g_pts.op(shaft, B, X, o, name, 4, 8)); return X; }, T)) continue;
    Want w; w.mustRead = false; if (!trip(name, T, w, R, text, false)) continue;
    ++rndShaft; back(name, T); }
  const Tally& A = g_all;
  std::printf("  written %d (not written %d), operations refused %d; random: %d files with a sphere (%d spheres turned, %d with no half circle free), %d of a shaft and a block\n", A.written - before.written, A.refused - before.refused, opRefused, rnd, aimedN, poleN, rndShaft);
  std::printf("  read back against the solid: %d files, %d the same; %d points asked, %d told; writing %.1f s, reading back %.1f s (%.1f times)  (%.0f s)\n", files, same, asked, told, writeSeconds, backSeconds, writeSeconds > 0 ? backSeconds / writeSeconds : 0, now() - t0);
  CHECK(files >= 16 && same == files && rnd >= RANDOM_N / 4 && rndShaft >= RANDOM_N / 4);
}

// ---------------------------------------------------------------- the display mesh of a face with windows (2026-12-23)
// A ring and its holes are joined by bridges and cut into ears. A bridge from the corner of a window ALONG the window's
// own side crosses nothing, but the ring then runs over itself: no ears, triangles that overlap - and a mesh that is
// closed all the same (00000171: a wall of 888 mm2 shown with 1035). bridgedClear() takes bridges that touch nothing.
static void testMeshWindows() {
  using namespace tbm_detail; std::printf("the display mesh of a face with windows\n");
  // rings in the plane: a square with windows whose sides stand on lines through points of the border and of each other
  std::mt19937 g(46); int n = 0, before = 0, after = 0, none = 0; double worst = 0;
  auto area = [](const std::vector<MPt>& p, const std::vector<std::array<int, 3>>& t) { double s = 0; for (const auto& x : t) s += 0.5 * std::fabs(area2(p[(size_t)x[0]], p[(size_t)x[1]], p[(size_t)x[2]])); return s; };
  for (int c = 0; c < 2000; ++c) {
    int id = 0; const int m = 8 + (int)(g() % 9); Ring outer; auto add = [&](Ring& r, double u, double v) { MPt p; p.u = u; p.v = v; p.id = id++; r.push_back(p); };
    auto side = [&](Ring& r, double u0, double v0, double u1, double v1, int k) { for (int i = 0; i < k; ++i) add(r, u0 + (u1 - u0) * i / k, v0 + (v1 - v0) * i / k); };
    side(outer, 0, 0, m, 0, m); side(outer, m, 0, m, m, m); side(outer, m, m, 0, m, m); side(outer, 0, m, 0, 0, m);
    std::vector<Ring> holes; std::vector<std::array<int, 4>> used; const int want = 1 + (int)(g() % 4);
    for (int t = 0; t < 40 && (int)holes.size() < want; ++t) { const int u0 = 1 + (int)(g() % (unsigned)(m - 2)), v0 = 1 + (int)(g() % (unsigned)(m - 2)), u1 = u0 + 1 + (int)(g() % 3), v1 = v0 + 1 + (int)(g() % 5); if (u1 >= m || v1 >= m) continue;
      bool apart = true; for (const auto& w : used) if (u0 <= w[2] && w[0] <= u1 && v0 <= w[3] && w[1] <= v1) apart = false; if (!apart) continue; used.push_back({u0, v0, u1, v1});
      Ring h; side(h, u0, v0, u0, v1, v1 - v0); side(h, u0, v1, u1, v1, u1 - u0); side(h, u1, v1, u1, v0, v1 - v0); side(h, u1, v0, u0, v0, u1 - u0); holes.push_back(h); }
    double A = ringArea(outer); for (const Ring& h : holes) A += ringArea(h);
    std::vector<MPt> p; std::vector<std::array<int, 3>> t; size_t f = 0; ears(bridged(outer, holes), p, t, f); ++n; if (f) ++before;
    Ring r; if (!bridgedClear(outer, holes, r)) { ++none; continue; }
    p.clear(); t.clear(); size_t f2 = 0; ears(r, p, t, f2); if (f2) ++after; worst = std::max(worst, std::fabs(area(p, t) - A) / A); }
  std::printf("  %d squares with windows: cut by force with the first bridges %d, with the clear ones %d (no such bridge %d), area off by %.1e at most\n", n, before, after, none, worst);
  CHECK(before > 0); CHECK(after == 0); CHECK(none == 0); CHECK(worst < 1e-12);
  // the shaft with two windows, turned: nothing cut by force, and the wall has its area
  const TbSolid shaft = tbOf(cylZ(q(0), q(0), q(1), q(0), q(4))); const long long turns[4][3] = {{1, 0, 1}, {3, 4, 5}, {-12, 5, 13}, {7, 24, 25}};
  for (const auto& w : turns) for (int hw : {2, 4}) { const Q c = q(w[0], w[2]), s = q(w[1], w[2]); const V3 U(c * q(6), s * q(6), q(0)), V(q(0) - s * q(1, hw), c * q(1, hw), q(0)), W(q(0), q(0), q(2));
    try { const TbSolid X = tbBoolean(shaft, blockTb(V3(q(0), q(0), q(2)) - U * q(1, 2) - V * q(1, 2) - W * q(1, 2), U, V, W), Op::Difference); const double wall = 8 * 3.14159265358979 - 2 * 2 * 2 * std::asin(0.5 / hw);
      for (int k : {4, 8, 16}) { const TbMesh M = tbMesh(X, k); const TbMeshCheck z = tbMeshCheck(M); CHECK(z.closed); CHECK(M.forced == 0); std::vector<double> ar(X.faces.size(), 0);
        for (size_t t = 0; t < M.face.size(); ++t) { double e[2][3]; for (int j = 0; j < 3; ++j) for (int i = 0; i < 2; ++i) e[i][j] = M.pos[(size_t)(3 * M.tri[3 * t + (size_t)i + 1] + j)] - M.pos[(size_t)(3 * M.tri[3 * t] + j)];
          ar[(size_t)M.face[t]] += 0.5 * std::sqrt(std::pow(e[0][1] * e[1][2] - e[0][2] * e[1][1], 2) + std::pow(e[0][2] * e[1][0] - e[0][0] * e[1][2], 2) + std::pow(e[0][0] * e[1][1] - e[0][1] * e[1][0], 2)); }
        const double got = *std::max_element(ar.begin(), ar.end()); CHECK(std::fabs(got - wall) < 0.03 * wall); if (std::fabs(got - wall) >= 0.03 * wall) std::printf("  window 1/%d, n %d: the wall %.5g, %.5g expected\n", hw, k, got, wall); }
    } catch (const BoolError& e) { CHECK(false); std::printf("  refused: %s\n", e.what()); } }
}

int main(int argc, char** argv) {
  std::setvbuf(stdout, nullptr, _IONBF, 0);
  const double t0 = now();
  if (argc > 1 && std::string(argv[1]) == "referee") { testReferee(); std::printf("%d checks, %d failed (%.0f s)\n", g_checks, g_fail, now() - t0); return g_fail ? 1 : 0; }  // (that part alone)
  if (argc > 1 && std::string(argv[1]) == "cusp") { testCusp(); std::printf("%d checks, %d failed (%.0f s)\n", g_checks, g_fail, now() - t0); return g_fail ? 1 : 0; }  // (that part alone)
  if (argc > 1 && std::string(argv[1]) == "parts") { testParts(); g_pts.end(); std::printf("%d checks, %d failed (%.0f s)\n", g_checks, g_fail, now() - t0); return g_fail ? 1 : 0; }  // (that part alone)
  if (argc > 1 && std::string(argv[1]) == "turn") { testTurn(); std::printf("%d checks, %d failed (%.0f s)\n", g_checks, g_fail, now() - t0); return g_fail ? 1 : 0; }  // (that part alone)
  if (argc > 1 && std::string(argv[1]) == "mesh") { testMeshWindows(); std::printf("%d checks, %d failed (%.0f s)\n", g_checks, g_fail, now() - t0); return g_fail ? 1 : 0; }  // (that part alone)
  testMeshWindows();
  testKnown();
  testWaysOfBoolean();
  testRefused();
  testForOthers();
  testTurn();
  testParts();
  testCusp();
  testRandom();
  testReferee();
  const Tally& A = g_all;
  std::printf("[all of the above]\n");
  std::printf("  written %d, not written %d; read back %d, not read back %d; read by the reader so far too: %d\n", A.written, A.refused, A.back, A.backRefused, A.old);
  std::printf("  surfaces: PLANE %zu, CYLINDRICAL %zu, SPHERICAL %zu, CONICAL %zu, TOROIDAL %zu, B_SPLINE %zu; curves: LINE %zu, CIRCLE %zu, ELLIPSE %zu, B_SPLINE %zu (%zu spans)\n", A.kinds[0], A.kinds[1], A.kinds[2], A.kinds[3], A.kinds[4], A.kinds[5], A.curves[0], A.curves[1], A.curves[2], A.curves[3], A.spans);
  std::printf("  the most, as a part of the size: a spline off its curve %.2e, a line / circle / ellipse off its points %.2e, a surface with an equation off its patches %.2e\n", A.worstSpline, A.worstConic, A.worstSurface);
  std::printf("  the referee's volume off the solid's: %.2e (files of surfaces with equations and conics), %.2e (files with B-spline surfaces or splines)\n", A.worstRef, A.worstRefFree);
  std::printf("  read back: volume off by %.2e at most (solids with tangent edges, read as trimmed faces: %.2e); %d cuts off by %.2e at most (with tangent edges: %.2e; %d refused for both, %d for one only); the reader so far off by %.2e at most\n", A.worstBack, A.worstBackTangent, A.cuts, A.worstCut, A.worstCutTangent, A.cutsRefused, A.cutsOneRefused, A.worstOld);
  g_pts.end(); std::printf("%d checks, %d failed (%.0f s)\n", g_checks, g_fail, now() - t0);
  return g_fail ? 1 : 0;
}
