// tests_step.cpp — STEP files in and out (step.hpp): exact solids are written, read back as loose data (doubles, with
// noise, with seams, with faces cut in two) and built again exactly. The referee is the Boolean itself: the solid that
// comes back and the one that went out must differ by nothing (both differences empty), with the same volume and the
// same counts of faces, edges and vertices. Data that cannot be taken in must be refused with the reason.
#include "geonel/exact/step.hpp"
#include "geonel/exact/generic.hpp"
#include <cstdio>
using namespace geonel::exact;
static int g_checks = 0, g_fail = 0;
#define CHECK(c) do { ++g_checks; if (!(c)) { ++g_fail; std::printf("  FAIL %s:%d  %s\n", __FILE__, __LINE__, #c); } } while (0)
static Q q(long long a, long long b = 1) { return Q(BigInt(a), BigInt(b)); }
static unsigned long long g_st = 77;
static double noise() { g_st = g_st * 6364136223846793005ULL + 1442695040888963407ULL; return ((double)((g_st >> 11) % 2000001ULL) / 1000000.0 - 1.0); }
static LooseBrep shaken(LooseBrep b, double amp) {
  for (auto& v : b.verts) for (int a = 0; a < 3; ++a) v[a] += amp * noise();
  for (auto& s : b.surfs) { for (int a = 0; a < 3; ++a) { s.o[a] += amp * noise(); s.a[a] += 1e-3 * amp * noise(); } if (s.r > 0) s.r += amp * noise(); if (s.r2 > 0) s.r2 += amp * noise(); }
  for (auto& c : b.curves) for (int a = 0; a < 3; ++a) c.o[a] += amp * noise();
  return b;
}
static bool empty(const MixedSolid& m) { return m.faces.empty(); }
// the same point set: neither has anything the other lacks
static bool same(const MixedSolid& a, const MixedSolid& b) {
  const double va = volume(a), vb = volume(b);
  if (std::fabs(va - vb) > 1e-9 * std::max(1.0, std::fabs(va))) { std::printf("    volumes differ: %.12g and %.12g\n", va, vb); return false; }
  MTopo x = analyze(a), y = analyze(b);
  if (!(x.closed && y.closed && x.F == y.F && x.E == y.E && x.V == y.V && x.closedCurves == y.closedCurves && x.S == y.S)) { std::printf("    counts differ: F %zu/%zu E %zu/%zu V %zu/%zu closed curves %zu/%zu shells %zu/%zu\n", x.F, y.F, x.E, y.E, x.V, y.V, x.closedCurves, y.closedCurves, x.S, y.S); return false; }
  try { if (!empty(boolean(a, b, Op::Difference)) || !empty(boolean(b, a, Op::Difference))) { std::printf("    the difference is not empty\n"); return false; } }
  catch (const BoolError& e) { std::printf("    the Boolean of the two refused: %s\n", e.what()); return false; }
  return true;
}
static MixedSolid back(const MixedSolid& m, double amp = 0, double tol = 1e-6, HealReport* r = nullptr) {
  std::vector<LooseBrep> l = readStep(writeStep(m));
  if (l.size() != 1) throw BoolError("test", "expected one solid");
  return healBrep(amp > 0 ? shaken(l[0], amp) : l[0], tol, r);
}
static bool roundTrip(const char* name, const MixedSolid& m) {
  bool ok = true;
  for (double amp : {0.0, 1e-9, 1e-7}) {
    try { HealReport r; MixedSolid h = back(m, amp, amp > 0 ? 1e-5 : 1e-6, &r); const bool s = same(h, m); if (!s) std::printf("  %s (noise %.0e): not the same solid\n", name, amp); ok = ok && s; }
    catch (const BoolError& e) { std::printf("  %s (noise %.0e): %s\n", name, amp, e.what()); ok = false; }
  }
  return ok;
}
static bool refusedAs(const std::string& stage, const std::function<void()>& f) { try { f(); } catch (const BoolError& e) { if (e.stage != stage) std::printf("    refused at stage %s: %s\n", e.stage.c_str(), e.what()); return e.stage == stage; } return false; }

static MixedSolid box(long long x0, long long y0, long long z0, long long x1, long long y1, long long z1) { return toMixed(makeBox(q(x0), q(y0), q(z0), q(x1), q(y1), q(z1))); }
static CylinderSolid cylZ(Q x, Q y, Q r, Q z0, Q z1) { return CylinderSolid{Cylinder{V3(x, y, q(0)), V3(q(0), q(0), q(1)), r * r}, z0, z1}; }

static void testRoundTrip() {
  std::printf("[written, read back and built again: the same solid]\n");
  const MixedSolid b = box(0, 0, 0, 6, 4, 3);
  CHECK(roundTrip("box", b));
  CHECK(roundTrip("prism with a slanted face", toMixed(makePrism({{{q(0), q(0)}, {q(4), q(0)}, {q(0), q(3)}}}, q(0), q(2)))));
  CHECK(roundTrip("box with a cavity", boolean(box(0, 0, 0, 5, 5, 5), box(1, 1, 1, 3, 2, 4), Op::Difference)));
  CHECK(roundTrip("cylinder", toMixed(cylZ(q(1), q(2), q(3, 2), q(0), q(5)))));
  CHECK(roundTrip("ball", toMixed(BallSolid{Sphere{V3(q(1), q(2), q(3)), q(4)}})));
  CHECK(roundTrip("cone", toMixed(ConeSolid{Cone{V3(q(0), q(0), q(0)), V3(q(0), q(0), q(1)), q(1, 4)}, q(0), q(4)})));
  CHECK(roundTrip("truncated cone", toMixed(ConeSolid{Cone{V3(q(1), q(0), q(0)), V3(q(0), q(0), q(1)), q(4, 9)}, q(1), q(3)})));
  const MixedSolid hole = boolean(b, toMixed(cylZ(q(2), q(2), q(1), q(-1), q(4))), Op::Difference);
  CHECK(roundTrip("box with a round hole", hole));
  CHECK(roundTrip("box with a boss", boolean(b, toMixed(cylZ(q(3), q(2), q(1), q(1), q(5))), Op::Union)));
  CHECK(roundTrip("box with a hole through an edge", boolean(b, toMixed(cylZ(q(0), q(0), q(2), q(-1), q(4))), Op::Difference)));
  CHECK(roundTrip("box with a round pocket", boolean(b, toMixed(BallSolid{Sphere{V3(q(3), q(2), q(3)), q(1)}}), Op::Difference)));
  CHECK(roundTrip("box with a ball on a corner", boolean(b, toMixed(BallSolid{Sphere{V3(q(0), q(0), q(3)), q(1)}}), Op::Union)));
  CHECK(roundTrip("box with a countersink", boolean(b, toMixed(ConeSolid{Cone{V3(q(3), q(2), q(1)), V3(q(0), q(0), q(1)), q(1)}, q(0), q(3)}), Op::Difference)));
  // a cylinder cut at a slant (ellipses), and cut along its axis (rulings)
  const MixedSolid cyl = toMixed(cylZ(q(0), q(0), q(2), q(0), q(6)));
  CHECK(roundTrip("cylinder cut at a slant", splitByPlane(cyl, Plane{V3(q(1), q(0), q(2)), q(8)}).below));
  CHECK(roundTrip("cylinder cut along its axis", splitByPlane(cyl, Plane{V3(q(1), q(0), q(0)), q(1)}).below));
  // two cylinders with parallel axes (they meet in rulings), a shaft with a chamfer (a cone and a cylinder on one axis)
  CHECK(roundTrip("two parallel cylinders", boolean(cyl, toMixed(cylZ(q(3), q(0), q(2), q(1), q(5))), Op::Union)));
  CHECK(roundTrip("shaft with a cone", boolean(toMixed(cylZ(q(0), q(0), q(1), q(0), q(4))), toMixed(ConeSolid{Cone{V3(q(0), q(0), q(6)), V3(q(0), q(0), q(-1)), q(1)}, q(0), q(3)}), Op::Intersection)));
  CHECK(roundTrip("ball end", boolean(toMixed(cylZ(q(0), q(0), q(1), q(0), q(4))), toMixed(BallSolid{Sphere{V3(q(0), q(0), q(4)), q(1)}}), Op::Union)));
  // rounded and chamfered edges (a cylinder that touches two planes)
  { int va = -1, vb = -1; for (size_t i = 0; i < b.verts.size(); ++i) { const double* p = b.verts[i].p; if (p[0] == 0 && p[1] == 0 && p[2] == 0) va = (int)i; if (p[0] == 0 && p[1] == 0 && p[2] == 3) vb = (int)i; }
    CHECK(roundTrip("box with a rounded edge", filletEdge(b, va, vb, q(1))));
    CHECK(roundTrip("box with a chamfer", chamferEdge(b, va, vb, q(1), q(1, 2)))); }
  // the solid that comes back is an ordinary exact solid: Booleans with it give what they give with the original
  { MixedSolid h = back(hole, 1e-7, 1e-5); const MixedSolid cutter = box(1, 1, 1, 7, 3, 2);
    CHECK(same(boolean(h, cutter, Op::Difference), boolean(hole, cutter, Op::Difference)) && same(boolean(h, cutter, Op::Union), boolean(hole, cutter, Op::Union))); }
}

// The conventions of other systems, made from the loose data of a cylinder: a seam (one face, the seam twice in its
// loop), and the cylinder cut into two halves with a surface of its own each (one with the axis the other way round).
static LooseBrep withSeam(LooseBrep b) {
  int f = -1; for (size_t i = 0; i < b.faces.size(); ++i) if (b.surfs[b.faces[i].surf].kind == 1) f = (int)i;
  LooseBFace& F = b.faces[f]; const LooseUse u0 = F.loops[0][0], u1 = F.loops[1][0]; const int a0 = b.edges[u0.edge].v0, a1 = b.edges[u1.edge].v0;
  LooseCurve c; c.kind = 0; for (int k = 0; k < 3; ++k) { c.o[k] = b.verts[a0][k]; c.a[k] = b.verts[a1][k] - b.verts[a0][k]; } b.curves.push_back(c);
  LooseEdge e; e.v0 = a0; e.v1 = a1; e.curve = (int)b.curves.size() - 1; b.edges.push_back(e); const int s = (int)b.edges.size() - 1;
  F.loops = {{u0, {s, true}, u1, {s, false}}};
  return b;
}
static LooseBrep inHalves(LooseBrep b) {
  int f = -1; for (size_t i = 0; i < b.faces.size(); ++i) if (b.surfs[b.faces[i].surf].kind == 1) f = (int)i;
  const LooseUse u0 = b.faces[f].loops[0][0], u1 = b.faces[f].loops[1][0];
  int arcs[2][2], vs[2][2], seam[2];
  for (int k = 0; k < 2; ++k) {
    const int e = (k ? u1 : u0).edge; const LooseCurve& c = b.curves[b.edges[e].curve]; const int a = b.edges[e].v0;
    std::array<double, 3> opp; for (int i = 0; i < 3; ++i) opp[i] = 2 * c.o[i] - b.verts[a][i];
    b.verts.push_back(opp); const int o = (int)b.verts.size() - 1; vs[k][0] = a; vs[k][1] = o;
    LooseEdge e1 = b.edges[e], e2 = b.edges[e]; e1.v0 = a; e1.v1 = o; e2.v0 = o; e2.v1 = a;
    b.edges[e] = e1; arcs[k][0] = e; b.edges.push_back(e2); arcs[k][1] = (int)b.edges.size() - 1;
  }
  for (int j = 0; j < 2; ++j) { LooseCurve c; c.kind = 0; for (int k = 0; k < 3; ++k) { c.o[k] = b.verts[vs[0][j]][k]; c.a[k] = b.verts[vs[1][j]][k] - b.verts[vs[0][j]][k]; } b.curves.push_back(c); LooseEdge e; e.v0 = vs[0][j]; e.v1 = vs[1][j]; e.curve = (int)b.curves.size() - 1; b.edges.push_back(e); seam[j] = (int)b.edges.size() - 1; }
  // the caps: one closed edge became two arcs
  for (LooseBFace& F : b.faces) for (auto& l : F.loops) if (l.size() == 1 && (l[0].edge == u0.edge || l[0].edge == u1.edge)) { const int k = l[0].edge == u1.edge; const bool fw = l[0].fwd; l = fw ? std::vector<LooseUse>{{arcs[k][0], true}, {arcs[k][1], true}} : std::vector<LooseUse>{{arcs[k][1], false}, {arcs[k][0], false}}; }
  // the two halves
  LooseSurface s2 = b.surfs[b.faces[f].surf]; for (int k = 0; k < 3; ++k) { s2.o[k] += 0.5 * s2.a[k]; s2.a[k] = -s2.a[k]; } b.surfs.push_back(s2);
  LooseBFace A = b.faces[f], B = b.faces[f]; B.surf = (int)b.surfs.size() - 1;
  auto half = [&](int j) {  // j = 0: the half from the first vertex round to the opposite one
    std::vector<LooseUse> l;
    if (u0.fwd) { l.push_back({arcs[0][j], true}); l.push_back({seam[1 - j], true}); l.push_back({arcs[1][j], false}); l.push_back({seam[j], false}); }
    else { l.push_back({arcs[0][j], false}); l.push_back({seam[j], true}); l.push_back({arcs[1][j], true}); l.push_back({seam[1 - j], false}); }
    return l;
  };
  A.loops = {half(0)}; B.loops = {half(1)}; b.faces[f] = A; b.faces.push_back(B);
  return b;
}
// circles given as free-form curves (as some systems write them): every arc of a circle becomes a curve of the kind
// "other" with a polygon of points around it, the way the control points of a B-spline lie
static LooseBrep splineCircles(LooseBrep b) {
  const double tau = 6.283185307179586;
  for (LooseEdge& E : b.edges) {
    if (E.curve < 0 || b.curves[E.curve].kind != 1) continue;
    const LooseCurve c = b.curves[E.curve]; double a[3], e1[3], e2[3]; const double la = std::sqrt(c.a[0] * c.a[0] + c.a[1] * c.a[1] + c.a[2] * c.a[2]); for (int k = 0; k < 3; ++k) a[k] = c.a[k] / la;
    double w[3]; for (int k = 0; k < 3; ++k) w[k] = b.verts[E.v0][k] - c.o[k]; const double R = std::sqrt(w[0] * w[0] + w[1] * w[1] + w[2] * w[2]); for (int k = 0; k < 3; ++k) e1[k] = w[k] / R;
    e2[0] = a[1] * e1[2] - a[2] * e1[1]; e2[1] = a[2] * e1[0] - a[0] * e1[2]; e2[2] = a[0] * e1[1] - a[1] * e1[0];
    double d1[3]; for (int k = 0; k < 3; ++k) d1[k] = b.verts[E.v1][k] - c.o[k];
    double sweep = std::atan2(d1[0] * e2[0] + d1[1] * e2[1] + d1[2] * e2[2], d1[0] * e1[0] + d1[1] * e1[1] + d1[2] * e1[2]); if (sweep <= 1e-9) sweep += tau; if (E.v0 == E.v1) sweep = tau;
    if (!E.same) sweep = sweep == tau ? -tau : sweep - tau;
    LooseCurve g; g.kind = 2; const int N = 9;
    for (int i = 0; i <= N; ++i) { const double ph = sweep * i / N, rr = (i == 0 || i == N) ? R : 1.08 * R; g.guide.push_back({c.o[0] + rr * (std::cos(ph) * e1[0] + std::sin(ph) * e2[0]), c.o[1] + rr * (std::cos(ph) * e1[1] + std::sin(ph) * e2[1]), c.o[2] + rr * (std::cos(ph) * e1[2] + std::sin(ph) * e2[2])}); }
    b.curves.push_back(g); E.curve = (int)b.curves.size() - 1; E.same = true;
  }
  return b;
}
static LooseBrep inHalvesOrSame(const LooseBrep& b) { int n = 0; for (const auto& f : b.faces) if (b.surfs[f.surf].kind == 1 && f.loops.size() == 2 && f.loops[0].size() == 1 && f.loops[1].size() == 1) ++n; return n == 1 && b.faces.size() == 3 ? inHalves(b) : b; }
static void testConventions() {
  std::printf("[the conventions of other systems]\n");
  const MixedSolid cyl = toMixed(cylZ(q(1), q(2), q(3, 2), q(0), q(5)));
  const LooseBrep l = readStep(writeStep(cyl))[0];
  for (double amp : {0.0, 1e-8}) {
    try { CHECK(same(healBrep(shaken(withSeam(l), amp), 1e-5), cyl)); } catch (const BoolError& e) { ++g_checks; ++g_fail; std::printf("  FAIL seam: %s\n", e.what()); }
    try { CHECK(same(healBrep(shaken(inHalves(l), amp), 1e-5), cyl)); } catch (const BoolError& e) { ++g_checks; ++g_fail; std::printf("  FAIL halves: %s\n", e.what()); }
  }
  for (const MixedSolid* m : std::vector<const MixedSolid*>{&cyl}) (void)m;
  { const MixedSolid b = boolean(box(0, 0, 0, 6, 4, 3), toMixed(cylZ(q(0), q(0), q(2), q(-1), q(4))), Op::Difference);
    const MixedSolid pocket = boolean(b, toMixed(BallSolid{Sphere{V3(q(4), q(2), q(3)), q(1)}}), Op::Difference);
    for (const MixedSolid* m : std::vector<const MixedSolid*>{&cyl, &b, &pocket}) {
      const LooseBrep lm = readStep(writeStep(*m))[0];
      try { CHECK(same(healBrep(splineCircles(lm), 1e-6), *m)); CHECK(same(healBrep(shaken(splineCircles(inHalvesOrSame(lm)), 1e-8), 1e-5), *m)); }
      catch (const BoolError& e) { ++g_checks; ++g_fail; std::printf("  FAIL circles as free-form curves: %s\n", e.what()); }
    } }
  // a faceted B-rep (polygons of points, no surfaces, no edges), a face bound that runs the other way round, and
  // a unit of angle in degrees
  const char* head = "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('','',(''),(''),'','','');\nFILE_SCHEMA(('CONFIG_CONTROL_DESIGN'));\nENDSEC;\nDATA;\n";
  const std::string tetra = std::string(head) +
    "#1=CARTESIAN_POINT('',(0.,0.,0.));\n#2=CARTESIAN_POINT('',(6.,0.,0.));\n#3=CARTESIAN_POINT('',(0.,4.,0.));\n#4=CARTESIAN_POINT('',(0.,0.,3.));\n"
    "#11=POLY_LOOP('',(#1,#3,#2));\n#12=POLY_LOOP('',(#1,#2,#4));\n#13=POLY_LOOP('',(#1,#4,#3));\n#14=POLY_LOOP('',(#3,#2,#4)); /* this one runs the other way */\n"
    "#21=FACE_OUTER_BOUND('',#11,.T.);\n#22=FACE_OUTER_BOUND('',#12,.T.);\n#23=FACE_OUTER_BOUND('',#13,.T.);\n#24=FACE_OUTER_BOUND('',#14,.F.);\n"
    "#31=FACE('',(#21));\n#32=FACE('',(#22));\n#33=FACE('',(#23));\n#34=FACE('',(#24));\n#40=CLOSED_SHELL('',(#31,#32,#33,#34));\n#50=FACETED_BREP('tetra',#40);\nENDSEC;\nEND-ISO-10303-21;\n";
  try { std::vector<MixedSolid> s = solidsOfStep(tetra, 1e-6); CHECK(s.size() == 1 && std::fabs(volume(s[0]) - 12.0) < 1e-12 && analyze(s[0]).F == 4 && analyze(s[0]).V == 4); }
  catch (const BoolError& e) { ++g_checks; ++g_fail; std::printf("  FAIL tetra: %s\n", e.what()); }
  { const MixedSolid cone = toMixed(ConeSolid{Cone{V3(q(0), q(0), q(0)), V3(q(0), q(0), q(1)), q(1)}, q(1), q(3)});
    std::string t = writeStep(cone);  // the half angle of 45 degrees is written in radians: rewrite the unit and the value
    const size_t u = t.find("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))"), a = t.find("0.78539816339744828");
    CHECK(u != std::string::npos && a != std::string::npos);
    if (u != std::string::npos && a != std::string::npos) {
      t.replace(a, 19, "45."); t.replace(u, 52, "(CONVERSION_BASED_UNIT('DEGREE',#9001)NAMED_UNIT(#9002)PLANE_ANGLE_UNIT())");
      const size_t e = t.rfind("ENDSEC;"); t.insert(e, "#9000=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));\n#9001=PLANE_ANGLE_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(0.0174532925199433),#9000);\n#9002=DIMENSIONAL_EXPONENTS(0.,0.,0.,0.,0.,0.,0.);\n");
      try { CHECK(same(solidsOfStep(t, 1e-6)[0], cone)); } catch (const BoolError& e) { ++g_checks; ++g_fail; std::printf("  FAIL degrees: %s\n", e.what()); }
    } }
}

// Surfaces written as B-splines (as several systems write cylinders and cones): a surface of revolution about the z axis
// through (cx, cy), with the profile (rho, z) given by its control points and weights; swap: the two parameters the
// other way round, which turns the normal over.
static step_detail::Nurbs revolved(double cx, double cy, const std::vector<std::array<double, 3>>& prof, int pdeg, const std::vector<double>& pknots, bool swap) {
  const double w = std::sqrt(0.5), ux[9] = {1, 1, 0, -1, -1, -1, 0, 1, 1}, uy[9] = {0, 1, 1, 1, 0, -1, -1, -1, 0}, uw[9] = {1, w, 1, w, 1, w, 1, w, 1};
  const std::vector<double> ck = {0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4}; const int np = (int)prof.size();
  step_detail::Nurbs S;
  if (!swap) { S.du = 2; S.dv = pdeg; S.nu = 9; S.nv = np; S.ku = ck; S.kv = pknots; } else { S.du = pdeg; S.dv = 2; S.nu = np; S.nv = 9; S.ku = pknots; S.kv = ck; }
  S.cp.resize((size_t)S.nu * S.nv);
  for (int i = 0; i < 9; ++i) for (int j = 0; j < np; ++j) { const double ww = uw[i] * prof[j][2]; const std::array<double, 4> c = {(cx + prof[j][0] * ux[i]) * ww, (cy + prof[j][0] * uy[i]) * ww, prof[j][1] * ww, ww}; S.cp[swap ? (size_t)j * 9 + i : (size_t)i * np + j] = c; }
  return S;
}
static LooseBrep asBspline(LooseBrep b, int kind, const step_detail::Nurbs& S, bool turned) {
  for (size_t si = 0; si < b.surfs.size(); ++si) if (b.surfs[si].kind == kind) {
    LooseSurface n; n.kind = -1; n.type = "B_SPLINE_SURFACE"; step_detail::sampleNurbs(S, n.pts, n.nrm); b.surfs[si] = n;
    if (turned) for (LooseBFace& f : b.faces) if (f.surf == (int)si) f.same = !f.same;
    break;
  }
  return b;
}
static void testBsplineSurfaces() {
  std::printf("[planes, cylinders, cones and spheres written as B-splines]\n");
  const MixedSolid b = box(0, 0, 0, 6, 4, 3);
  const MixedSolid hole = boolean(b, toMixed(cylZ(q(2), q(2), q(1), q(-1), q(4))), Op::Difference);
  const MixedSolid sink = boolean(b, toMixed(ConeSolid{Cone{V3(q(3), q(2), q(1)), V3(q(0), q(0), q(1)), q(1)}, q(0), q(3)}), Op::Difference);
  const MixedSolid pocket = boolean(b, toMixed(BallSolid{Sphere{V3(q(3), q(2), q(3)), q(1)}}), Op::Difference);
  const double w = std::sqrt(0.5);
  for (int swap = 0; swap < 2; ++swap) for (double amp : {0.0, 1e-8}) {
    // (with the angle as the first parameter and the height as the second, the normal points away from the axis)
    try { CHECK(same(healBrep(shaken(asBspline(readStep(writeStep(hole))[0], 1, revolved(2, 2, {{1, -1, 1}, {1, 4, 1}}, 1, {0, 0, 1, 1}, swap), swap), amp), 1e-5), hole)); }
    catch (const BoolError& e) { ++g_checks; ++g_fail; std::printf("  FAIL cylinder as a B-spline: %s\n", e.what()); }
    try { CHECK(same(healBrep(shaken(asBspline(readStep(writeStep(sink))[0], 3, revolved(3, 2, {{0.5, 1.5, 1}, {2.5, 3.5, 1}}, 1, {0, 0, 1, 1}, swap), swap), amp), 1e-5), sink)); }
    catch (const BoolError& e) { ++g_checks; ++g_fail; std::printf("  FAIL cone as a B-spline: %s\n", e.what()); }
    try { CHECK(same(healBrep(shaken(asBspline(readStep(writeStep(pocket))[0], 2, revolved(3, 2, {{0, 2, 1}, {1, 2, w}, {1, 3, 1}, {1, 4, w}, {0, 4, 1}}, 2, {0, 0, 0, 1, 1, 2, 2, 2}, swap), swap), amp), 1e-5), pocket)); }
    catch (const BoolError& e) { ++g_checks; ++g_fail; std::printf("  FAIL sphere as a B-spline: %s\n", e.what()); }
  }
  // a surface that is none of these is refused: a cylinder with a bulge of 1e-3
  { step_detail::Nurbs S = revolved(2, 2, {{1, -1, 1}, {1.002, 1.5, 1}, {1, 4, 1}}, 2, {0, 0, 0, 1, 1, 1}, false);
    CHECK(refusedAs("heal", [&] { healBrep(asBspline(readStep(writeStep(hole))[0], 1, S, false), 1e-5); })); }
  // read from the text of a file: the cylinder of a round bar as a rational B-spline entity
  { const MixedSolid bar = toMixed(cylZ(q(2), q(2), q(1), q(0), q(3))); std::string t = writeStep(bar);
    const size_t a = t.find("CYLINDRICAL_SURFACE("), st = t.rfind('#', a), en = t.find(";\n", a); CHECK(a != std::string::npos);
    const std::string id = t.substr(st, t.find('=', st) - st); const step_detail::Nurbs S = revolved(2, 2, {{1, -1, 1}, {1, 4, 1}}, 1, {0, 0, 1, 1}, false);
    std::string pts, rows, ws; char buf[160]; int next = 9000;
    for (int i = 0; i < S.nu; ++i) { rows += i ? ",(" : "("; ws += i ? ",(" : "("; for (int j = 0; j < S.nv; ++j) { const auto& c = S.cp[(size_t)i * S.nv + j]; std::snprintf(buf, sizeof buf, "#%d=CARTESIAN_POINT('',(%.17g,%.17g,%.17g));\n", next, c[0] / c[3], c[1] / c[3], c[2] / c[3]); pts += buf; rows += (j ? ",#" : "#") + std::to_string(next++); std::snprintf(buf, sizeof buf, "%s%.17g", j ? "," : "", c[3]); ws += buf; } rows += ")"; ws += ")"; }
    const std::string ent = id + "=(BOUNDED_SURFACE()B_SPLINE_SURFACE(2,1,(" + rows + "),.UNSPECIFIED.,.T.,.F.,.F.)B_SPLINE_SURFACE_WITH_KNOTS((3,2,2,2,3),(2,2),(0.,1.,2.,3.,4.),(0.,1.),.UNSPECIFIED.)GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_SURFACE((" + ws + "))REPRESENTATION_ITEM('')SURFACE())";
    t.replace(st, en - st, ent); t.insert(t.rfind("ENDSEC;"), pts);
    try { CHECK(same(solidsOfStep(t, 1e-6)[0], bar)); } catch (const BoolError& e) { ++g_checks; ++g_fail; std::printf("  FAIL B-spline entity: %s\n", e.what()); } }
}

// Edges along which two curved surfaces cross (holes drilled across a round bar, pipes that meet): the Boolean builds
// these curves when the file is read
static void testCrossing() {
  std::printf("[curves in which two curved surfaces cross]\n");
  const MixedSolid bar = toMixed(cylZ(q(0), q(0), q(2), q(0), q(6)));
  auto alongX = [](Q y, Q z, Q r, Q x0, Q x1) { return toMixed(CylinderSolid{Cylinder{V3(q(0), y, z), V3(q(1), q(0), q(0)), r * r}, x0, x1}); };
  const MixedSolid drilled = boolean(bar, alongX(q(0), q(3), q(1), q(-3), q(3)), Op::Difference);
  CHECK(roundTrip("round bar drilled across", drilled));
  CHECK(roundTrip("round bar drilled off its axis", boolean(bar, alongX(q(1, 2), q(3), q(1), q(-3), q(3)), Op::Difference)));
  CHECK(roundTrip("two pipes that meet", boolean(bar, alongX(q(0), q(3), q(1), q(0), q(4)), Op::Union)));
  CHECK(roundTrip("ball with a hole off its centre", boolean(toMixed(BallSolid{Sphere{V3(q(0), q(0), q(0)), q(9)}}), toMixed(cylZ(q(1), q(0), q(1), q(-4), q(4))), Op::Difference)));
  CHECK(roundTrip("cone drilled across", boolean(toMixed(ConeSolid{Cone{V3(q(0), q(0), q(0)), V3(q(0), q(0), q(1)), q(1, 4)}, q(0), q(6)}), alongX(q(0), q(4), q(1, 2), q(-4), q(4)), Op::Difference)));
  // the curve ends in vertices where a plane crosses it: the drilled bar cut in two through the hole
  CHECK(roundTrip("drilled bar cut through the hole", splitByPlane(drilled, Plane{V3(q(0), q(1), q(0)), q(1, 3)}).below));
  CHECK(roundTrip("drilled bar cut at a slant", splitByPlane(drilled, Plane{V3(q(1), q(2), q(3)), q(9)}).below));
}

// Offset: every face moved along its normal, the faces and edges kept. Known answers: the solid built directly with the
// moved dimensions must be the same solid.
static void testOffset() {
  std::printf("[offset: every face moved along its normal]\n");
  const MixedSolid b = box(0, 0, 0, 6, 4, 3);
  auto bx = [](Q x0, Q y0, Q z0, Q x1, Q y1, Q z1) { return toMixed(makeBox(x0, y0, z0, x1, y1, z1)); };
  const Q h = q(1, 4);
  auto chk = [&](const char* name, const MixedSolid& m, const Q& d, const MixedSolid& want) {
    try { const bool ok = same(offsetSolid(m, d), want); if (!ok) std::printf("  %s: not the expected solid\n", name); CHECK(ok); }
    catch (const BoolError& e) { ++g_checks; ++g_fail; std::printf("  FAIL %s: %s\n", name, e.what()); } };
  chk("box out", b, h, bx(Q(0) - h, Q(0) - h, Q(0) - h, q(6) + h, q(4) + h, q(3) + h));
  chk("box in", b, Q(0) - h, bx(h, h, h, q(6) - h, q(4) - h, q(3) - h));
  chk("cylinder", toMixed(cylZ(q(1), q(2), q(3, 2), q(0), q(5))), h, toMixed(cylZ(q(1), q(2), q(3, 2) + h, Q(0) - h, q(5) + h)));
  chk("ball", toMixed(BallSolid{Sphere{V3(q(1), q(2), q(3)), q(4)}}), h, toMixed(BallSolid{Sphere{V3(q(1), q(2), q(3)), (q(2) + h) * (q(2) + h)}}));
  chk("box with a hole", boolean(b, toMixed(cylZ(q(2), q(2), q(1), q(-1), q(4))), Op::Difference), h, boolean(bx(Q(0) - h, Q(0) - h, Q(0) - h, q(6) + h, q(4) + h, q(3) + h), toMixed(cylZ(q(2), q(2), q(1) - h, q(-1), q(4))), Op::Difference));
  chk("box with a boss", boolean(b, toMixed(cylZ(q(3), q(2), q(1), q(1), q(5))), Op::Union), Q(0) - h, boolean(bx(h, h, h, q(6) - h, q(4) - h, q(3) - h), toMixed(cylZ(q(3), q(2), q(1) - h, q(1), q(5) - h)), Op::Union));
  chk("box with a cavity", boolean(box(0, 0, 0, 5, 5, 5), box(1, 1, 1, 3, 2, 4), Op::Difference), h, boolean(bx(Q(0) - h, Q(0) - h, Q(0) - h, q(5) + h, q(5) + h, q(5) + h), bx(q(1) + h, q(1) + h, q(1) + h, q(3) - h, q(2) - h, q(4) - h), Op::Difference));
  // an L-shaped block: the edge in the corner stays sharp
  chk("L-shaped block", toMixed(makePrism({{{q(0), q(0)}, {q(4), q(0)}, {q(4), q(1)}, {q(1), q(1)}, {q(1), q(3)}, {q(0), q(3)}}}, q(0), q(2))), h,
      toMixed(makePrism({{{Q(0) - h, Q(0) - h}, {q(4) + h, Q(0) - h}, {q(4) + h, q(1) + h}, {q(1) + h, q(1) + h}, {q(1) + h, q(3) + h}, {Q(0) - h, q(3) + h}}}, Q(0) - h, q(2) + h)));
  // a round bar drilled across: the bar grows, the hole narrows
  { auto alongX = [](Q r) { return toMixed(CylinderSolid{Cylinder{V3(q(0), q(0), q(3)), V3(q(1), q(0), q(0)), r * r}, q(-4), q(4)}); };
    chk("drilled bar", boolean(toMixed(cylZ(q(0), q(0), q(2), q(0), q(6))), alongX(q(1)), Op::Difference), h, boolean(toMixed(cylZ(q(0), q(0), q(2) + h, Q(0) - h, q(6) + h)), alongX(q(1) - h), Op::Difference)); }
  // a truncated cone (the slanted side keeps its angle): the volume against the formula
  { const MixedSolid cone = toMixed(ConeSolid{Cone{V3(q(0), q(0), q(0)), V3(q(0), q(0), q(1)), q(9, 16)}, q(2), q(6)});  // tan = 3/4: radius 3/4 of the height
    try { const double d = 0.25, r0 = 0.75 * (2 - d) + d * 1.25, r1 = 0.75 * (6 + d) + d * 1.25, hh = 4 + 2 * d, want = 3.141592653589793 * hh * (r0 * r0 + r0 * r1 + r1 * r1) / 3; const double got = volume(offsetSolid(cone, h));
      if (std::fabs(got - want) > 1e-6 * want) std::printf("  cone: %.9f, expected %.9f\n", got, want); CHECK(std::fabs(got - want) < 1e-6 * want); }
    catch (const BoolError& e) { ++g_checks; ++g_fail; std::printf("  FAIL cone: %s\n", e.what()); } }
  // refused: a hole that closes up, a block that vanishes
  CHECK(refusedAs("offset", [&] { offsetSolid(boolean(b, toMixed(cylZ(q(2), q(2), q(1), q(-1), q(4))), Op::Difference), q(1)); }));
  CHECK(refusedAs("offset", [&] { offsetSolid(b, q(-2)); }));
  // hollowing: a wall of 1/4 everywhere; the volume is that of the solid less that of the solid moved inwards
  { const MixedSolid hl = hollowed(b, h); CHECK(std::fabs(volume(hl) - (72 - 5.5 * 3.5 * 2.5)) < 1e-9 && analyze(hl).S == 2); }
}

// Rounded circular edges (faces on a torus that touch a plane and a cylinder): written, read back and built again
static int rimAt(const MixedSolid& m, double z, double rad) {
  for (size_t i = 0; i < m.conics.size(); ++i) { const Conic& k = m.conics[i]; if (k.type == ConicType::Circle && std::fabs(k.center[2].toDouble() - z) < 1e-12 && std::fabs(std::sqrt(k.semiMinor2.toDouble()) - rad) < 1e-12) for (const MFace& f : m.faces) for (const auto& l : f.loops) for (const HalfEdge& e : l) if (e.kind == EKind::Closed && e.conic == (int)i) return (int)i; }
  return -1;
}
static void testRounded() {
  std::printf("[rounded circular edges: faces on a torus]\n");
  const MixedSolid shaft = toMixed(cylZ(q(0), q(0), q(3), q(0), q(5)));
  const MixedSolid plate = box(-6, -6, 0, 6, 6, 2);
  const MixedSolid boss = boolean(plate, toMixed(cylZ(q(0), q(0), q(2), q(1), q(5))), Op::Union);
  const MixedSolid holed = boolean(plate, toMixed(cylZ(q(3), q(3), q(1), q(-1), q(3))), Op::Difference);
  std::vector<std::pair<const char*, MixedSolid>> cases;
  cases.push_back({"shaft with a rounded rim", filletRim(shaft, rimAt(shaft, 5, 3), q(1))});
  cases.push_back({"boss with a rounded foot", filletRim(boss, rimAt(boss, 2, 2), q(1, 2))});
  cases.push_back({"hole with a rounded mouth", filletRim(holed, rimAt(holed, 2, 1), q(1, 2))});
  { MixedSolid both = filletRim(shaft, rimAt(shaft, 5, 3), q(1)); both = filletRim(both, rimAt(both, 0, 3), q(1, 2)); cases.push_back({"shaft rounded at both ends", both}); }
  for (const auto& [name, m] : cases) for (double amp : {0.0, 1e-8}) {
    try {
      const MixedSolid h = back(m, amp, 1e-5); const MTopo a = analyze(h), b = analyze(m);
      const bool ok = std::fabs(volume(h) - volume(m)) < 1e-8 * volume(m) && a.closed && a.F == b.F && a.E == b.E && a.V == b.V && h.tori.size() == m.tori.size();
      if (!ok) std::printf("  %s (noise %.0e): volume %.9f / %.9f, faces %zu / %zu, edges %zu / %zu\n", name, amp, volume(h), volume(m), a.F, b.F, a.E, b.E);
      CHECK(ok);
    } catch (const BoolError& e) { ++g_checks; ++g_fail; std::printf("  FAIL %s (noise %.0e): %s\n", name, amp, e.what()); }
  }
}

// Assemblies: a part used twice, each time at its own place (the structure as the usual systems write it)
static void testPlaced() {
  std::printf("[parts placed by the assembly structure]\n");
  std::string t = writeStep(box(0, 0, 0, 4, 3, 2));
  const size_t a = t.find("ADVANCED_BREP_SHAPE_REPRESENTATION('',("), eq = t.rfind('#', a); const std::string R = t.substr(eq, t.find('=', eq) - eq);
  const size_t i0 = a + std::strlen("ADVANCED_BREP_SHAPE_REPRESENTATION('',("), i1 = t.find(',', i0), i2 = t.rfind(',', t.find(");", a)); const std::string A = t.substr(i0, i1 - i0), ctx = t.substr(i2 + 1, t.find(')', i2) - i2 - 1);
  const size_t pd = t.find("=PRODUCT_DEFINITION('"), pe = t.rfind('#', pd); const std::string PD = t.substr(pe, pd - pe);
  std::string add = "#9100=PRODUCT_DEFINITION('asm','',#5,#6);\n#9101=PRODUCT_DEFINITION_SHAPE('','',#9100);\n"
    "#9110=CARTESIAN_POINT('',(10.,0.,0.));\n#9111=DIRECTION('',(0.,0.,1.));\n#9112=DIRECTION('',(0.,1.,0.));\n#9113=AXIS2_PLACEMENT_3D('',#9110,#9111,#9112);\n"
    "#9120=CARTESIAN_POINT('',(0.,0.,5.));\n#9121=DIRECTION('',(0.,0.,1.));\n#9122=DIRECTION('',(1.,0.,0.));\n#9123=AXIS2_PLACEMENT_3D('',#9120,#9121,#9122);\n"
    "#9130=SHAPE_REPRESENTATION('',(#9113,#9123)," + ctx + ");\n#9131=SHAPE_DEFINITION_REPRESENTATION(#9101,#9130);\n";
  for (int k = 0; k < 2; ++k) { const std::string b = std::to_string(9140 + 10 * k), ax = k ? "#9123" : "#9113"; const int n = 9140 + 10 * k;
    add += "#" + b + "=NEXT_ASSEMBLY_USAGE_OCCURRENCE('" + std::to_string(k) + "','','',#9100," + PD + ",$);\n#" + std::to_string(n + 1) + "=PRODUCT_DEFINITION_SHAPE('','',#" + b + ");\n#" + std::to_string(n + 2) + "=ITEM_DEFINED_TRANSFORMATION('',''," + A + "," + ax + ");\n#" + std::to_string(n + 3) + "=(REPRESENTATION_RELATIONSHIP('',''," + R + ",#9130)REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#" + std::to_string(n + 2) + ")SHAPE_REPRESENTATION_RELATIONSHIP());\n#" + std::to_string(n + 4) + "=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#" + std::to_string(n + 3) + ",#" + std::to_string(n + 1) + ");\n"; }
  t.insert(t.rfind("ENDSEC;"), add);
  try {
    const std::vector<MixedSolid> plain = solidsOfStep(t, 1e-6), placed = solidsOfStep(t, 1e-6, nullptr, true);
    CHECK(plain.size() == 1 && same(plain[0], box(0, 0, 0, 4, 3, 2)));
    CHECK(placed.size() == 2);
    // the first use turns the part a quarter turn about z and moves it to x = 10: (x, y, z) -> (10 - y, x, z); the second lifts it by 5
    if (placed.size() == 2) { const bool first = same(placed[0], box(7, 0, 0, 10, 4, 2)) || same(placed[1], box(7, 0, 0, 10, 4, 2)), second = same(placed[0], box(0, 0, 5, 4, 3, 7)) || same(placed[1], box(0, 0, 5, 4, 3, 7)); CHECK(first && second); }
  } catch (const BoolError& e) { ++g_checks; ++g_fail; std::printf("  FAIL placed: %s\n", e.what()); }
}

static void testRefused() {
  std::printf("[data that is refused, with the reason]\n");
  const MixedSolid hole = boolean(box(0, 0, 0, 6, 4, 3), toMixed(cylZ(q(2), q(2), q(1), q(-1), q(4))), Op::Difference);
  const LooseBrep l = readStep(writeStep(hole))[0];
  CHECK(refusedAs("step", [] { readStep("hello"); }));
  CHECK(refusedAs("step", [] { readStep("ISO-10303-21;\nHEADER;\nENDSEC;\nDATA;\n#1=CARTESIAN_POINT('',(0.,0.,0.));\nENDSEC;\nEND-ISO-10303-21;\n"); }));
  { LooseBrep b = l; b.faces.pop_back(); CHECK(refusedAs("heal", [&] { healBrep(b, 1e-6); })); }                       // a face missing
  { LooseBrep b = l; b.surfs[b.faces[0].surf].kind = -1; b.surfs[b.faces[0].surf].type = "B_SPLINE_SURFACE_WITH_KNOTS"; CHECK(refusedAs("heal", [&] { healBrep(b, 1e-6); })); }  // a free-form face
  { LooseBrep b = l; for (auto& s : b.surfs) if (s.kind == 1) s.r += 1e-3; CHECK(refusedAs("heal", [&] { healBrep(b, 1e-6); }) || same(healBrep(b, 1e-6), hole) == false); }  // a radius that is off: never the original passed off as the file
  { LooseBrep b = l; for (auto& v : b.verts) v[0] += 0.01 * noise(); CHECK(refusedAs("heal", [&] { healBrep(b, 1e-6); })); }  // vertices far from where the surfaces meet
  { LooseBrep b = l; b.faces[0].same = !b.faces[0].same; CHECK(refusedAs("heal", [&] { healBrep(b, 1e-6); })); }       // one face inside out
  // a torus cut in half is written, but a face on a torus that is not a rounding is not taken in yet: refused by name
  CHECK(refusedAs("heal", [] { solidsOfStep(writeStep(splitByPlane(toMixed(TorusSolid{Torus{V3(q(0), q(0), q(0)), V3(q(0), q(0), q(1)), q(3), q(1)}}), Plane{V3(q(1), q(0), q(0)), q(0)}).below), 1e-6); }));
}

// ---- parts as other systems write them (docs/REALCORPUS.md): numbers that are not round, in metres, turned. The
// surfaces of such a file touch and meet in common points only up to the last digits written; rounding each surface
// for itself loses that, and the reader must put it back (step.hpp, 1a). The solids are made exactly here, written,
// read as loose data, then turned about z by an angle with no rational sine, scaled and moved in doubles. Known
// solution: the volume (scale^3 times the exact one), the counts, closed. The independent judge: the volume of the
// exact original, computed before anything was moved.
static LooseBrep moved(LooseBrep b, double scale, double phi, const double* sh) {
  const double c = std::cos(phi), s = std::sin(phi);
  auto pt = [&](double* p) { const double x = scale * (c * p[0] - s * p[1]) + sh[0], y = scale * (s * p[0] + c * p[1]) + sh[1]; p[0] = x; p[1] = y; p[2] = scale * p[2] + sh[2]; };
  auto dir = [&](double* p) { const double x = c * p[0] - s * p[1], y = s * p[0] + c * p[1]; p[0] = x; p[1] = y; };
  for (auto& v : b.verts) pt(v.data());
  for (auto& S : b.surfs) { pt(S.o); dir(S.a); S.r *= scale; S.r2 *= scale; }
  for (auto& C : b.curves) { pt(C.o); dir(C.a); dir(C.x); C.ra *= scale; C.rb *= scale; for (auto& g : C.guide) pt(g.data()); }  // (x, ra, rb: the first direction and the half axes of a circle or an ellipse - read since the edges on ellipses are sampled on the ellipse, 2026-12-08)
  return b;
}
static bool readsAs(const char* name, const MixedSolid& exact, double scale, double phi, double tol) {
  const double sh[3] = {0.0137291, -0.0412377, 0.0071113};
  const double v0 = volume(exact) * scale * scale * scale; const MTopo t0 = analyze(exact);
  double area = 0; { const DisplayMesh d = tessellate(exact, 24); for (size_t i = 0; i + 8 < d.pos.size(); i += 9) { const double a[3] = {d.pos[i + 3] - d.pos[i], d.pos[i + 4] - d.pos[i + 1], d.pos[i + 5] - d.pos[i + 2]}, b[3] = {d.pos[i + 6] - d.pos[i], d.pos[i + 7] - d.pos[i + 1], d.pos[i + 8] - d.pos[i + 2]}; const double n[3] = {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]}; area += 0.5 * std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]); } }
  try {
    HealReport r; const MixedSolid h = healBrep(moved(readStep(writeStep(exact))[0], scale, phi, sh), tol, &r);
    const double v = volume(h); const MTopo t = analyze(h);
    const bool ok = t.closed && t.F == t0.F && t.E == t0.E && t.V == t0.V && r.maxMove <= 4 * tol && std::fabs(v - v0) <= 2 * tol * area * scale * scale + 1e-9 * v0;
    if (!ok) std::printf("  %s: volume %.9g (expected %.9g, bound %.3g), F %zu/%zu E %zu/%zu V %zu/%zu, furthest move %.3g\n", name, v, v0, 2 * tol * area * scale * scale, t.F, t0.F, t.E, t0.E, t.V, t0.V, r.maxMove);
    return ok;
  } catch (const BoolError& e) { std::printf("  %s: refused: %s\n", name, e.what()); return false; }
}
static void testRealParts() {
  std::printf("[parts as other systems write them: surfaces that touch, corners of many planes, numbers that are not round]\n");
  const double S = 0.0158775728, PHI = 0.4321987, TOL = 1e-5;
  const MixedSolid b = box(0, 0, 0, 6, 4, 3);
  int va = -1, vb = -1; for (size_t i = 0; i < b.verts.size(); ++i) { const double* p = b.verts[i].p; if (p[0] == 0 && p[1] == 0 && p[2] == 0) va = (int)i; if (p[0] == 0 && p[1] == 0 && p[2] == 3) vb = (int)i; }
  const MixedSolid rounded = filletEdge(b, va, vb, q(1));
  // a rounded edge: a cylinder that touches two planes. Not turned (the planes keep their simple normals) and turned
  // (no plane has a normal of rational length as it is written: the reader must find such normals)
  CHECK(readsAs("rounded edge, scaled", rounded, S, 0, TOL));
  CHECK(readsAs("rounded edge, scaled and turned", rounded, S, PHI, TOL));
  CHECK(readsAs("rounded edge, scaled and turned, in millimetres", rounded, 1000 * S, PHI, 1e-3));
  // the end of a slot: a cylinder between two parallel planes
  { const MixedSolid slot = boolean(box(0, 0, 0, 4, 2, 1), toMixed(cylZ(q(4), q(1), q(1), q(0), q(1))), Op::Union);
    CHECK(readsAs("slot end, scaled", slot, S, 0, TOL));
    CHECK(readsAs("slot end, scaled and turned", slot, S, PHI, TOL)); }
  // a pyramid: four planes through the apex, none of them simple after turning
  { MixedSolid py = box(0, 0, 0, 2, 2, 2);
    for (const Plane& P : {Plane{V3(q(0), q(-2), q(1)), q(0)}, Plane{V3(q(0), q(2), q(1)), q(4)}, Plane{V3(q(-2), q(0), q(1)), q(0)}, Plane{V3(q(2), q(0), q(1)), q(4)}}) py = splitByPlane(py, P).below;
    CHECK(analyze(py).F == 5 && std::fabs(volume(py) - 8.0 / 3) < 1e-12);
    CHECK(readsAs("pyramid, scaled", py, S, 0, TOL));
    CHECK(readsAs("pyramid, scaled and turned", py, S, PHI, TOL));
    // still refused: one side of the pyramid moved out by 30 tolerances - the four planes have no common point any more
    { const double sh[3] = {0, 0, 0}; LooseBrep l = moved(readStep(writeStep(py))[0], S, PHI, sh); int n = 0;
      for (auto& s : l.surfs) if (s.kind == 0 && std::fabs(s.a[2]) > 0.1 && std::fabs(s.a[2]) < 0.9 && n++ == 0) for (int k = 0; k < 3; ++k) s.o[k] += 30 * TOL * s.a[k];
      CHECK(n > 0 && refusedAs("heal", [&] { healBrep(l, TOL); })); } }
  // a cone cut by planes along its axis: arcs of hyperbolas (and of a parabola, by a plane parallel to a ruling)
  { const MixedSolid cone = toMixed(ConeSolid{Cone{V3(q(0), q(0), q(0)), V3(q(0), q(0), q(1)), q(1)}, q(0), q(4)});
    const MixedSolid hyp = splitByPlane(cone, Plane{V3(q(1), q(0), q(0)), q(1)}).below, par = splitByPlane(cone, Plane{V3(q(1), q(0), q(1)), q(2)}).below;
    MixedSolid nut = cone; for (const Plane& P : {Plane{V3(q(1), q(0), q(0)), q(2)}, Plane{V3(q(-1), q(0), q(0)), q(2)}, Plane{V3(q(0), q(1), q(0)), q(2)}, Plane{V3(q(0), q(-1), q(0)), q(2)}}) nut = splitByPlane(nut, P).below;
    CHECK(roundTrip("cone cut along its axis (a hyperbola)", hyp));
    CHECK(roundTrip("cone cut parallel to a ruling (a parabola)", par));
    CHECK(roundTrip("cone inside four planes", nut));
    CHECK(readsAs("cone cut along its axis, scaled and turned", hyp, S, PHI, TOL));
    // the chamfer of a square head: the rim of the cone touches the four sides (cut at the distance of the rim's radius)
    MixedSolid head = boolean(toMixed(ConeSolid{Cone{V3(q(0), q(0), q(0)), V3(q(0), q(0), q(1)), q(1)}, q(0), q(3)}), box(-3, -3, 1, 3, 3, 3), Op::Intersection);
    for (const Plane& P : {Plane{V3(q(1), q(0), q(0)), q(3)}, Plane{V3(q(-1), q(0), q(0)), q(3)}, Plane{V3(q(0), q(1), q(0)), q(3)}, Plane{V3(q(0), q(-1), q(0)), q(3)}}) head = splitByPlane(head, P).below;
    CHECK(roundTrip("chamfered square head (the rim touches the sides)", head));
    CHECK(readsAs("chamfered square head, scaled", head, S, 0, TOL));
    CHECK(readsAs("chamfered square head, scaled and turned", head, S, PHI, TOL)); }
  // a round boss whose rim touches the four sides of a square plate (no edge between the cylinder and the sides: the
  // sides follow the cylinder)
  { const MixedSolid boss = boolean(box(-1, -1, 0, 1, 1, 1), toMixed(cylZ(q(0), q(0), q(1), q(1), q(2))), Op::Union);
    CHECK(roundTrip("boss on a square plate", boss));
    CHECK(readsAs("boss on a square plate, scaled and turned", boss, S, PHI, TOL)); }
  // two cylinders with parallel axes that touch: a cylinder of radius 18/5 cut by x <= 2, the two edges rounded by
  // cylinders of radius 1 that touch the plane and the large cylinder from inside (at (18/13, +-216/65) and (2, +-12/5))
  { MixedSolid m = splitByPlane(toMixed(cylZ(q(0), q(0), q(18, 5), q(0), q(1))), Plane{V3(q(1), q(0), q(0)), q(2)}).below;
    for (int sg = -1; sg <= 1; sg += 2) {
      const V3 t1(q(18, 13), q(216 * sg, 65), q(0)), t2(q(2), q(12 * sg, 5), q(0)); const V3 d = t2 - t1; V3 n(d[1], Q(0) - d[0], q(0)); if (dot(n, V3(q(0), q(0), q(0)) - t1).sign() > 0) n = n * Q(-1);
      m = splitByPlane(m, Plane{n, dot(n, t1)}).below;  // the corner cut off along the chord, then the small cylinder put on
      m = boolean(m, toMixed(cylZ(q(1), q(12 * sg, 5), q(1), q(0), q(1))), Op::Union);
    }
    CHECK(analyze(m).F == 6);
    CHECK(roundTrip("rounded edge between a cylinder and a plane", m));
    CHECK(readsAs("rounded edge between a cylinder and a plane, scaled and turned", m, S, PHI, TOL)); }
  // surfaces that meet at a small angle: a groove along x that just breaks through the top of a box (by 2/10000 of
  // its radius). The edge of the top meets the cylinder at 1 in 50; rounding the surfaces by a quarter of the
  // tolerance moves that corner out of the tolerance (healBrepOnce refuses), rounding them by 1/64 of it does not
  { const MixedSolid groove = boolean(box(0, 0, 0, 6, 4, 3), toMixed(CylinderSolid{Cylinder{V3(q(0), q(2), q(20002, 10000)), V3(q(1), q(0), q(0)), q(1)}, q(-1), q(7)}), Op::Difference);
    CHECK(analyze(groove).F == 8);
    CHECK(readsAs("groove that just breaks through, scaled and turned", groove, S, PHI, TOL)); }
  // two cylinders of one radius whose axes cross meet in two ellipses, and both pass through both ends of every edge
  // between them (the ends are the two points where the ellipses cross). Which ellipse an edge lies on is said by the
  // points of the file's own curve between its ends, not by its ends. (On a real file - abc/00000445 ..._step_004 of
  // docs/REALCORPUS.md - taking the first ellipse that fits the ends gave a closed solid with a volume 14 % off at
  // tolerances between 1.3e-7 and 2e-7; these two solids were refused at every tolerance when not turned.)
  { const CylinderSolid cx{Cylinder{V3(q(0), q(0), q(0)), V3(q(1), q(0), q(0)), q(1)}, q(-4), q(4)};
    const MixedSolid cross = boolean(toMixed(cylZ(q(0), q(0), q(1), q(-3), q(3))), toMixed(CylinderSolid{cx.cyl, q(-3), q(3)}), Op::Union);
    const MixedSolid drilled = boolean(boolean(box(-3, -2, -2, 3, 2, 2), toMixed(cylZ(q(0), q(0), q(1), q(-3), q(3))), Op::Difference), toMixed(cx), Op::Difference);
    for (double tol : {1e-5, 1e-6, 1.3e-7}) for (double phi : {0.0, PHI}) {
      CHECK(readsAs("two crossing cylinders of one radius", cross, S, phi, tol));
      CHECK(readsAs("a block drilled twice with one drill, the holes crossing", drilled, S, phi, tol)); } }
  // the tolerance to read with: a part of the size of the solid, never tighter than what the file states - if that is believable
  { const LooseBrep l = readStep(writeStep(box(0, 0, 0, 3, 4, 12)))[0];
    CHECK(std::fabs(readerTolerance(l) - 13e-6) < 1e-15 && std::fabs(readerTolerance(l, 1e-17) - 13e-6) < 1e-15 && std::fabs(readerTolerance(l, 0.05) - 13e-6) < 1e-15);
    CHECK(readerTolerance(l, 1e-4) == 1e-4 && std::fabs(readerTolerance(l, 0, 1e-4) - 13e-4) < 1e-12);
    CHECK(stepUncertainty("#7=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-07),#5,'distance_accuracy_value','');") == 1e-7 && stepUncertainty("#7=CARTESIAN_POINT('',(0.,0.,0.));") == 0);
    const double sh[3] = {0, 0, 0}; const LooseBrep r = moved(readStep(writeStep(rounded))[0], S, PHI, sh); const double t = readerTolerance(r, stepUncertainty(writeStep(rounded)));
    CHECK(t < 2e-7 && t > 1e-8);
    CHECK(readsAs("rounded edge, scaled and turned, read with the tolerance of the rule", rounded, S, PHI, t)); }
  // still refused: the cylinder of the rounded edge with a radius that is off by 30 tolerances - it does not touch the
  // planes, and the corners of the file are not where the surfaces meet
  { const double sh[3] = {0, 0, 0}; LooseBrep l = moved(readStep(writeStep(rounded))[0], S, PHI, sh);
    for (auto& s : l.surfs) if (s.kind == 1) s.r += 30 * TOL;
    CHECK(refusedAs("heal", [&] { healBrep(l, TOL); })); }
  // rounded circular edges (a torus that touches a plane and a cylinder on its axis), with numbers that are not
  // round: the torus, the plane and the cylinder each rounded for itself do not touch exactly, and the rounding was
  // refused ("an edge on a torus"; the most frequent refusal of a rounding in the real files, docs/REALCORPUS.md
  // 2026-12-03). The torus is derived from the plane and the cylinder. Turned about the axis too, and in millimetres.
  { const MixedSolid shaft = toMixed(cylZ(q(0), q(0), q(3), q(0), q(5))); const MixedSolid plate = box(-6, -6, 0, 6, 6, 2);
    const MixedSolid boss = boolean(plate, toMixed(cylZ(q(0), q(0), q(2), q(1), q(5))), Op::Union);
    const MixedSolid holed = boolean(plate, toMixed(cylZ(q(3), q(3), q(1), q(-1), q(3))), Op::Difference);
    std::vector<std::pair<const char*, MixedSolid>> cases;
    cases.push_back({"shaft with a rounded rim, scaled", filletRim(shaft, rimAt(shaft, 5, 3), q(1))});
    cases.push_back({"boss with a rounded foot, scaled", filletRim(boss, rimAt(boss, 2, 2), q(1, 2))});
    cases.push_back({"hole with a rounded mouth, scaled", filletRim(holed, rimAt(holed, 2, 1), q(1, 2))});
    { MixedSolid both = filletRim(shaft, rimAt(shaft, 5, 3), q(1)); both = filletRim(both, rimAt(both, 0, 3), q(1, 2)); cases.push_back({"shaft rounded at both ends, scaled", both}); }
    for (const auto& [name, m] : cases) { CHECK(readsAs(name, m, S, 0, TOL)); CHECK(readsAs(name, m, S, PHI, TOL)); CHECK(readsAs(name, m, 1000 * S, PHI, 1e-3)); }
    // the independent judge of the first: Pappus (a quarter disc of radius 1 turned about the axis, taken off the square)
    { const double sh[3] = {0, 0, 0}; const MixedSolid h = healBrep(moved(readStep(writeStep(cases[0].second))[0], S, 0, sh), 1e-7);  // (read tightly: the surfaces move by less)
      const double pi = 3.14159265358979323846, cut = 2 * pi * (2.5 * 1.0 - (2 + 4 / (3 * pi)) * pi / 4), want = (45 * pi - cut) * S * S * S;
      const bool ok = h.tori.size() == 1 && std::fabs(volume(h) - want) <= 1e-5 * want; if (!ok) std::printf("  rounded rim against Pappus: %zu tori, volume %.9g, expected %.9g\n", h.tori.size(), volume(h), want); CHECK(ok); }
    // still refused: the minor radius off by 30 tolerances (the torus does not touch its neighbours), and the ring
    // moved along the axis by 30 tolerances
    { const double sh[3] = {0, 0, 0}; LooseBrep l = moved(readStep(writeStep(cases[0].second))[0], S, 0, sh);
      LooseBrep a = l; for (auto& s : a.surfs) if (s.kind == 4) s.r2 += 30 * TOL; CHECK(refusedAs("heal", [&] { healBrep(a, TOL); }));
      LooseBrep b2 = l; for (auto& s : b2.surfs) if (s.kind == 4) s.o[2] += 30 * TOL; CHECK(refusedAs("heal", [&] { healBrep(b2, TOL); })); }
  }
}

// Rounded circular edges whose neighbours are not a plane and a cylinder that touch: a sphere, a cone, neighbours that
// cross the torus, two planes. Such a face on a torus is read as the face on the cone (cylinder, plane) through its
// two circles, and the ring between that chord and the arc is put back at the end (step.hpp 2a, torusSegment).
// The solids are built here the same way from exact parts; their volumes are known in closed form (cylinders,
// frusta, spherical caps, and Pappus for the ring), which is the judge that does not go through the kernel.
static const double PI = 3.14159265358979323846;
static V3 onZ(Q z) { return V3(q(0), q(0), z); }
// the ring between the arc from the tube point (x1, y1) to (x2, y2) and its chord, by Pappus (area of the segment times the way of its centroid)
static double ringVolume(double R, double r, double x1, double y1, double x2, double y2, bool ccw) {
  const double a1 = std::atan2(y1, x1), a2 = std::atan2(y2, x2); double th = ccw ? a2 - a1 : a1 - a2; while (th <= 0) th += 2 * PI;
  const double mid = ccw ? a1 + th / 2 : a1 - th / 2, A = 0.5 * r * r * (th - std::sin(th)), dc = 4 * r * std::pow(std::sin(th / 2), 3) / (3 * (th - std::sin(th)));
  return 2 * PI * (R + dc * std::cos(mid)) * A;
}
static double frustumVolume(double ra, double rb, double h) { return PI * h * (ra * ra + ra * rb + rb * rb) / 3; }
// the frustum between the circles (rho1, z1) and (rho2, z2), rho1 != rho2, z1 != z2
static MixedSolid frustum(Q rho1, Q z1, Q rho2, Q z2) {
  const Q zv = z1 - rho1 * (z2 - z1) / (rho2 - rho1); const int up = (z1 - zv).sign(); const Q k = ((rho2 - rho1) / (z2 - z1)) * ((rho2 - rho1) / (z2 - z1));
  const Q t1 = (z1 - zv) * Q(up), t2 = (z2 - zv) * Q(up);
  return toMixed(ConeSolid{Cone{onZ(zv), V3(q(0), q(0), q(up)), k}, std::min(t1, t2), std::max(t1, t2)});
}
struct RimCase { const char* name; MixedSolid m; double volume; };
static std::vector<RimCase> chordRimCases() {
  std::vector<RimCase> out; const V3 Z(q(0), q(0), q(1)), O(q(0), q(0), q(0));
  auto slabZ = [&](Q z0, Q z1) { return toMixed(CylinderSolid{Cylinder{O, Z, q(10000)}, z0, z1}); };
  // a pin with a domed end, the edge between the cylinder (radius 3) and the sphere (radius 7/2 about (0, 0, 3)) rounded
  // with the radius 1: the torus (R 2, centre at the height 9/2) touches the cylinder at (3, 9/2) and the sphere at (14/5, 51/10)
  { MixedSolid s = toMixed(cylZ(q(0), q(0), q(3), q(0), q(9, 2)));
    s = boolean(s, frustum(q(3), q(9, 2), q(14, 5), q(51, 10)), Op::Union);
    s = boolean(s, boolean(toMixed(BallSolid{Sphere{onZ(q(3)), q(49, 4)}}), slabZ(q(51, 10), q(10)), Op::Intersection), Op::Union);
    s = boolean(s, torusSegment(Torus{onZ(q(9, 2)), Z, q(2), q(1)}, q(1), q(0), q(4, 5), q(3, 5), true), Op::Union);
    const double cap = PI * 1.4 * 1.4 * (3 * 3.5 - 1.4) / 3;  // the cap of the sphere above the height 51/10: h = 3 + 7/2 - 51/10
    out.push_back({"domed pin, the edge between cylinder and sphere rounded", s, PI * 9 * 4.5 + frustumVolume(3, 2.8, 0.6) + cap + ringVolume(2, 1, 1, 0, 0.8, 0.6, true)}); }
  // a ball (radius 4) with a boss (radius 2), the inside corner filled: the torus (R 3, r 1, centre at the height 4) touches the boss at (2, 4) and the ball at (12/5, 16/5)
  { MixedSolid s = boolean(toMixed(BallSolid{Sphere{O, q(16)}}), toMixed(cylZ(q(0), q(0), q(2), q(0), q(6))), Op::Union);
    s = boolean(s, frustum(q(12, 5), q(16, 5), q(2), q(4)), Op::Union);
    s = boolean(s, torusSegment(Torus{onZ(q(4)), Z, q(3), q(1)}, q(-1), q(0), q(-3, 5), q(-4, 5), true), Op::Difference);
    const double capAbove = PI * 0.8 * 0.8 * (3 * 4 - 0.8) / 3;  // the ball above the height 16/5
    out.push_back({"ball with a boss, the inside corner rounded", s, 4 * PI * 64 / 3 - capAbove + frustumVolume(2.4, 2, 0.8) + PI * 4 * 2 - ringVolume(3, 1, -1, 0, -0.6, -0.8, true)}); }
  // a frustum (radius 6 at the bottom, slope 3 : 4) with its top rim rounded: the torus (R 5/2, r 1, centre at the height 3) touches the top at (5/2, 4) and the cone at (33/10, 18/5)
  { MixedSolid s = boolean(frustum(q(6), q(0), q(33, 10), q(18, 5)), frustum(q(33, 10), q(18, 5), q(5, 2), q(4)), Op::Union);
    s = boolean(s, torusSegment(Torus{onZ(q(3)), Z, q(5, 2), q(1)}, q(4, 5), q(3, 5), q(0), q(1), true), Op::Union);
    out.push_back({"frustum with a rounded top rim (cone and plane)", s, frustumVolume(6, 3.3, 3.6) + frustumVolume(3.3, 2.5, 0.4) + ringVolume(2.5, 1, 0.8, 0.6, 0, 1, true)}); }
  // a shaft (radius 2) on a conical foot (slope 4 : 3 from the radius 4), the inside corner filled: the torus (R 3, r 1, centre at the height 2) touches the shaft at (2, 2) and the cone at (12/5, 6/5)
  { MixedSolid s = boolean(toMixed(cylZ(q(0), q(0), q(2), q(0), q(5))), frustum(q(4), q(0), q(12, 5), q(6, 5)), Op::Union);
    s = boolean(s, frustum(q(12, 5), q(6, 5), q(2), q(2)), Op::Union);
    s = boolean(s, torusSegment(Torus{onZ(q(2)), Z, q(3), q(1)}, q(-1), q(0), q(-3, 5), q(-4, 5), true), Op::Difference);
    out.push_back({"shaft on a conical foot, the inside corner rounded (cone and cylinder)", s, frustumVolume(4, 2.4, 1.2) + frustumVolume(2.4, 2, 0.8) + PI * 4 * 3 - ringVolume(3, 1, -1, 0, -0.6, -0.8, true)}); }
  // a disc with a half-round rim: the torus (R 3, r 1) touches both flat sides (two planes: its minor radius is half their distance)
  { MixedSolid s = toMixed(cylZ(q(0), q(0), q(3), q(-1), q(1)));
    s = boolean(s, torusSegment(Torus{O, Z, q(3), q(1)}, q(0), q(1), q(0), q(-1), false), Op::Union);
    out.push_back({"disc with a half-round rim (two planes)", s, PI * 9 * 2 + ringVolume(3, 1, 0, 1, 0, -1, false)}); }
  // neighbours that cross the torus instead of touching it: a shaft (radius 3) with a flange that flares from (3, 4) to (4, 5),
  // and under the flare a quarter-round bead - the torus (R 3, r 1, centre at the height 5) crosses the top at (4, 5) and the shaft at (3, 4) at right angles
  { MixedSolid s = boolean(toMixed(cylZ(q(0), q(0), q(3), q(0), q(5))), frustum(q(3), q(4), q(4), q(5)), Op::Union);
    s = boolean(s, torusSegment(Torus{onZ(q(5)), Z, q(3), q(1)}, q(1), q(0), q(0), q(-1), false), Op::Union);
    out.push_back({"bead under a flange (the plane and the cylinder cross the torus)", s, PI * 9 * 4 + frustumVolume(3, 4, 1) + ringVolume(3, 1, 1, 0, 0, -1, false)}); }
  // both circles on one surface: a bead round a shaft (radius 3; the torus R 12/5, r 1 crosses the cylinder at the heights 3 +- 4/5),
  // a groove round it (the same torus taken away: R 18/5), and a bead on a flat top (the torus R 3, r 1 with its centre 3/5 under the top crosses it at the radii 3 +- 4/5)
  { const MixedSolid shaft = toMixed(cylZ(q(0), q(0), q(3), q(0), q(6)));
    out.push_back({"bead round a shaft (both circles on one cylinder)", boolean(shaft, torusSegment(Torus{onZ(q(3)), Z, q(12, 5), q(1)}, q(3, 5), q(4, 5), q(3, 5), q(-4, 5), false), Op::Union), PI * 54 + ringVolume(2.4, 1, 0.6, 0.8, 0.6, -0.8, false)});
    out.push_back({"groove round a shaft (both circles on one cylinder)", boolean(shaft, torusSegment(Torus{onZ(q(3)), Z, q(18, 5), q(1)}, q(-3, 5), q(4, 5), q(-3, 5), q(-4, 5), true), Op::Difference), PI * 54 - ringVolume(3.6, 1, -0.6, 0.8, -0.6, -0.8, true)});
    out.push_back({"bead on a flat top (both circles on one plane)", boolean(shaft, torusSegment(Torus{onZ(q(27, 5)), Z, q(3, 2), q(1)}, q(4, 5), q(3, 5), q(-4, 5), q(3, 5), true), Op::Union), PI * 54 + ringVolume(1.5, 1, 0.8, 0.6, -0.8, 0.6, true)}); }
  return out;
}
// a pin whose rounding lies between its cylinder and a cone or a plane that crosses the torus at any angle: the tube
// points are rational points of the circle (parameters m1, m2), the cone leaves the second one by ct inwards for 1 upwards (0: a flat top; the tangent of the angle of the second point: it touches; more: it crosses)
static RimCase randomRim(Q R, Q r, Q z0, Q m1, Q m2, Q ct, Q rise) {
  const V3 Z(q(0), q(0), q(1));
  auto pt = [&](const Q& mm, Q& x, Q& y) { const Q den = q(1) + mm * mm; x = r * (q(1) - mm * mm) / den; y = r * q(2) * mm / den; };
  Q x1, y1, x2, y2; pt(m1, x1, y1); pt(m2, x2, y2); const Q rho1 = R + x1, h1 = z0 + y1, rho2 = R + x2, h2 = z0 + y2;
  MixedSolid s = boolean(toMixed(cylZ(q(0), q(0), rho1, q(0), h1)), frustum(rho1, h1, rho2, h2), Op::Union);
  double v = PI * rho1.toDouble() * rho1.toDouble() * h1.toDouble() + frustumVolume(rho1.toDouble(), rho2.toDouble(), (h2 - h1).toDouble());
  if (ct.sign() > 0) { const Q rho3 = rho2 - ct * rise, h3 = h2 + rise; s = boolean(s, frustum(rho2, h2, rho3, h3), Op::Union); v += frustumVolume(rho2.toDouble(), rho3.toDouble(), rise.toDouble()); }
  s = boolean(s, torusSegment(Torus{onZ(z0), Z, R, r}, x1, y1, x2, y2, true), Op::Union);
  v += ringVolume(R.toDouble(), r.toDouble(), x1.toDouble(), y1.toDouble(), x2.toDouble(), y2.toDouble(), true);
  return {"pin with a rounding between its cylinder and a cone or a plane at any angle", s, v};
}
static void testChordRims() {
  std::printf("[rounded circular edges next to spheres and cones, and neighbours that cross the torus]\n");
  const double S = 0.0158775728, PHI = 0.4321987, TOL = 1e-5; const double sh[3] = {0, 0, 0};
  const std::vector<RimCase> cases = chordRimCases();
  for (const RimCase& c : cases) {
    // the solid itself: closed, one torus, the volume of the closed form, a mesh without gaps with that volume
    const double v = volume(c.m); const bool built = analyze(c.m).closed && c.m.tori.size() == 1 && std::fabs(v - c.volume) <= 1e-6 * c.volume && meshGaps(tessellate(c.m, 24)) == 0 && std::fabs(meshVolume(tessellate(c.m, 256)) - c.volume) <= 2e-3 * c.volume;
    if (!built) std::printf("  %s: built with the volume %.10g, closed form %.10g, mesh %.10g\n", c.name, v, c.volume, meshVolume(tessellate(c.m, 256)));
    CHECK(built);
    // read back as written, and with numbers that are not round: scaled, turned about the axis, moved; in millimetres too
    CHECK(readsAs(c.name, c.m, 1, 0, 1e-6)); CHECK(readsAs(c.name, c.m, S, 0, TOL)); CHECK(readsAs(c.name, c.m, S, PHI, TOL)); CHECK(readsAs(c.name, c.m, 1000 * S, PHI, 1e-3));
    // the judges that do not go through volume(): the closed form, and the mesh of what was read
    try { const MixedSolid h = healBrep(moved(readStep(writeStep(c.m))[0], S, PHI, sh), 1e-7); const double want = c.volume * S * S * S, vm = meshVolume(tessellate(h, 256));
      const bool ok = h.tori.size() == 1 && std::fabs(volume(h) - want) <= 1e-5 * want && meshGaps(tessellate(h, 24)) == 0 && std::fabs(vm - want) <= 2e-3 * want;
      if (!ok) std::printf("  %s, read: %zu tori, volume %.10g, mesh %.10g, closed form %.10g\n", c.name, h.tori.size(), volume(h), vm, want);
      CHECK(ok);
    } catch (const BoolError& e) { ++g_checks; ++g_fail; std::printf("  FAIL %s, read tightly: %s\n", c.name, e.what()); }
  }
  // what was read is a solid the Boolean takes: cut in two through the axis, the halves add up (splitByPlane checks that itself) and are equal
  for (int i : {0, 2}) {
    try { const MixedSolid h = healBrep(readStep(writeStep(cases[i].m))[0], 1e-6); const SolidSplit sp = splitByPlane(h, Plane{V3(q(1), q(0), q(0)), q(0)});
      CHECK(std::fabs(volume(sp.below) - volume(sp.above)) <= 1e-7 * cases[i].volume && std::fabs(volume(sp.below) + volume(sp.above) - cases[i].volume) <= 1e-6 * cases[i].volume);
    } catch (const BoolError& e) { ++g_checks; ++g_fail; std::printf("  FAIL %s, cut in two: %s\n", cases[i].name, e.what()); }
  }
  // at random: where the circles are on the tube, how steep the cone is (deterministic; the judge is the closed form)
  { unsigned long long st = 2026120301ULL; auto rnd = [&](int n) { st = st * 6364136223846793005ULL + 1442695040888963407ULL; return (int)((st >> 33) % (unsigned long long)n); };
    for (int it = 0; it < 12; ++it) {
      const Q r = q(1 + rnd(3), 2), R = r + q(1 + rnd(8), 2), z0 = q(4 + rnd(5)), m1 = q(rnd(4), 20), m2 = q(9 + rnd(8), 20);  // the first circle 0..17 degrees above the middle of the tube, the second 48..80
      const Q den = q(1) + m2 * m2, tn = (q(2) * m2) / (q(1) - m2 * m2); const int kind = rnd(3); const Q ct = kind == 0 ? q(0) : kind == 1 ? tn : tn * q(3 + rnd(2), 2);  // flat, touching, crossing
      const Q x2 = r * (q(1) - m2 * m2) / den, rho2 = R + x2, rise = ct.sign() > 0 ? std::min(q(1), rho2 / (ct * q(2))) : q(0);
      try {
        const RimCase c = randomRim(R, r, z0, m1, m2, ct, rise); const double v = volume(c.m);
        const bool built = analyze(c.m).closed && c.m.tori.size() == 1 && std::fabs(v - c.volume) <= 1e-6 * c.volume;
        if (!built) std::printf("  random %d: built with the volume %.10g, closed form %.10g\n", it, v, c.volume);
        CHECK(built); CHECK(readsAs(c.name, c.m, S, it % 2 ? PHI : 0, TOL));
      } catch (const BoolError& e) { ++g_checks; ++g_fail; std::printf("  FAIL random %d: %s\n", it, e.what()); }
    } }
  // still refused (each off by 30 tolerances): the minor radius of the torus; the torus moved along its axis; the
  // radius of the sphere (it no longer passes through its circle); the sphere moved off the axis
  { LooseBrep l = moved(readStep(writeStep(cases[0].m))[0], S, 0, sh);
    LooseBrep a = l; for (auto& s : a.surfs) if (s.kind == 4) s.r2 += 30 * TOL; CHECK(refusedAs("heal", [&] { healBrep(a, TOL); }));
    LooseBrep b = l; for (auto& s : b.surfs) if (s.kind == 4) s.o[2] += 30 * TOL; CHECK(refusedAs("heal", [&] { healBrep(b, TOL); }));
    LooseBrep c = l; for (auto& s : c.surfs) if (s.kind == 2) s.r += 30 * TOL; CHECK(refusedAs("heal", [&] { healBrep(c, TOL); }));
    LooseBrep d = l; for (auto& s : d.surfs) if (s.kind == 2) s.o[0] += 30 * TOL; CHECK(refusedAs("heal", [&] { healBrep(d, TOL); })); }
  // still refused: a bump round a ball - both circles of the torus lie on one sphere (the chord is a cone inside the ball; not taken in)
  { const MixedSolid s = boolean(toMixed(BallSolid{Sphere{V3(q(0), q(0), q(0)), q(25)}}), toMixed(TorusSolid{Torus{onZ(q(3)), V3(q(0), q(0), q(1)), q(3), q(1)}}), Op::Union);
    CHECK(analyze(s).closed && s.tori.size() == 1 && s.sphs.size() == 1);
    CHECK(refusedAs("heal", [&] { healBrep(moved(readStep(writeStep(s))[0], S, PHI, sh), TOL); })); }
}

// ---- Tori written as B-spline surfaces; surfaces of extrusion and of revolution (step.hpp: recognize, sampleNurbs,
// Builder::finishSwept). The solids are made exactly by the kernel and written; in the text (or in the loose data) the
// surface is then written the way other systems write it. Known solution: the solid that went out. Independent
// judges: the closed formula of the volume (Pappus) and the volume of the display mesh.
typedef std::array<double, 3> P3;
static const double PI_ = 3.14159265358979323846;
static P3 perpTo(const P3& a) { const P3 e = std::fabs(a[0]) < 0.6 ? P3{1, 0, 0} : P3{0, 1, 0}; P3 x = {a[1] * e[2] - a[2] * e[1], a[2] * e[0] - a[0] * e[2], a[0] * e[1] - a[1] * e[0]}; const double l = std::sqrt(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]); for (double& v : x) v /= l; return x; }
static P3 crossP(const P3& a, const P3& b) { return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]}; }
static double dotP(const P3& a, const P3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
static P3 unitP(const P3& a) { const double l = std::sqrt(dotP(a, a)); return {a[0] / l, a[1] / l, a[2] / l}; }
// an arc of the unit circle from the angle a to b as a rational quadratic B-spline: (x, y, weight) and the knots
static void arcOf(double a, double b, std::vector<std::array<double, 3>>& cp, std::vector<double>& knots) {
  const int n = std::max(1, (int)std::ceil((b - a) / 1.5707963267948966 - 1e-9)); const double h = (b - a) / (2 * n);
  cp.clear(); knots = {0, 0, 0};
  for (int i = 0; i < n; ++i) { const double t0 = a + 2 * h * i, tm = t0 + h, t1 = t0 + 2 * h; if (i == 0) cp.push_back({std::cos(t0), std::sin(t0), 1}); cp.push_back({std::cos(tm) / std::cos(h), std::sin(tm) / std::cos(h), std::cos(h)}); cp.push_back({std::cos(t1), std::sin(t1), 1}); knots.push_back(i + 1); knots.push_back(i + 1); }
  knots.push_back(n);
}
// A piece of a torus (centre o, axis a, x at a right angle to a; radii R and r): round the axis from th0 to th1, round
// the tube from ph0 to ph1. swap: the two parameters the other way round, which turns the normal over.
static step_detail::Nurbs torusPatch(const P3& o, const P3& a0, const P3& x0, double R, double r, double th0, double th1, double ph0, double ph1, bool swap) {
  const P3 a = unitP(a0), x = unitP(x0), y = crossP(a, x);
  std::vector<std::array<double, 3>> ct, cp; std::vector<double> kt, kp; arcOf(th0, th1, ct, kt); arcOf(ph0, ph1, cp, kp);
  step_detail::Nurbs S; const int nt = (int)ct.size(), np = (int)cp.size();
  S.du = S.dv = 2; S.nu = swap ? np : nt; S.nv = swap ? nt : np; S.ku = swap ? kp : kt; S.kv = swap ? kt : kp;
  S.cp.resize((size_t)nt * np); S.xyz.resize((size_t)nt * np); S.w.resize((size_t)nt * np);
  for (int i = 0; i < nt; ++i) for (int j = 0; j < np; ++j) {
    const double rho = R + r * cp[j][0], h = r * cp[j][1], w = ct[i][2] * cp[j][2]; const size_t at = swap ? (size_t)j * nt + i : (size_t)i * np + j;
    P3 p; for (int k = 0; k < 3; ++k) p[k] = o[k] + rho * (ct[i][0] * x[k] + ct[i][1] * y[k]) + h * a[k];
    S.cp[at] = {p[0] * w, p[1] * w, p[2] * w, w}; S.xyz[at] = p; S.w[at] = w;
  }
  return S;
}
static LooseSurface looseOf(const step_detail::Nurbs& S) { LooseSurface n; n.kind = -1; n.type = "B_SPLINE_SURFACE"; step_detail::sampleNurbs(S, n.pts, n.nrm); n.nurbs = std::make_shared<const step_detail::Nurbs>(S); return n; }
// ---- the text of a file, rewritten
// the body of a (rational) B-spline surface entity; its points go to pts, numbered from next on
static std::string bsplineBody(const step_detail::Nurbs& S, int& next, std::string& pts) {
  std::string rows, ws; char buf[200];
  for (int i = 0; i < S.nu; ++i) { rows += i ? ",(" : "("; ws += i ? ",(" : "("; for (int j = 0; j < S.nv; ++j) { const auto& c = S.cp[(size_t)i * S.nv + j]; std::snprintf(buf, sizeof buf, "#%d=CARTESIAN_POINT('',(%.17g,%.17g,%.17g));\n", next, c[0] / c[3], c[1] / c[3], c[2] / c[3]); pts += buf; rows += (j ? ",#" : "#") + std::to_string(next++); std::snprintf(buf, sizeof buf, "%s%.17g", j ? "," : "", c[3]); ws += buf; } rows += ")"; ws += ")"; }
  auto knots = [&](const std::vector<double>& k, std::string& mu, std::string& kn) { for (size_t i = 0; i < k.size();) { size_t j = i; while (j < k.size() && k[j] == k[i]) ++j; std::snprintf(buf, sizeof buf, "%s%.17g", i ? "," : "", k[i]); kn += buf; mu += (i ? "," : "") + std::to_string(j - i); i = j; } };
  std::string mu, ku, mv, kv; knots(S.ku, mu, ku); knots(S.kv, mv, kv);
  return "(BOUNDED_SURFACE()B_SPLINE_SURFACE(" + std::to_string(S.du) + "," + std::to_string(S.dv) + ",(" + rows + "),.UNSPECIFIED.,.F.,.F.,.F.)B_SPLINE_SURFACE_WITH_KNOTS((" + mu + "),(" + mv + "),(" + ku + "),(" + kv + "),.UNSPECIFIED.)GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_SURFACE((" + ws + "))REPRESENTATION_ITEM('')SURFACE())";
}
static void setEntity(std::string& t, int id, const std::string& body) { const std::string key = "\n#" + std::to_string(id) + "="; const size_t a = t.find(key); if (a == std::string::npos) throw BoolError("test", "no such entity"); const size_t e = t.find(";\n", a); t.replace(a + key.size(), e - a - key.size(), body); }
static void addEntities(std::string& t, const std::string& lines) { t.insert(t.rfind("ENDSEC;"), lines); }
// the faces on surface id: the other side
static void turnFaces(std::string& t, int id) {
  const std::string tail = ",#" + std::to_string(id) + ",.";
  for (size_t p = 0; (p = t.find("ADVANCED_FACE(", p)) != std::string::npos;) { const size_t e = t.find(";\n", p), k = t.rfind(tail, e); if (k != std::string::npos && k > p && k + tail.size() + 3 == e) { char& c = t[k + tail.size()]; c = c == 'T' ? 'F' : 'T'; } p = e; }
}
static std::vector<int> entsOf(const step_detail::File& F, const char* type) { std::vector<int> r; for (const auto& [id, e] : F.ents) if (F.rec(id, type)) r.push_back(id); return r; }
// lines of a file, written one entity at a time
struct Lines {
  std::string s; int next; char buf[400];
  explicit Lines(int from) : next(from) {}
  int put(const std::string& body) { s += "#" + std::to_string(next) + "=" + body + ";\n"; return next++; }
  int pt(const P3& p) { std::snprintf(buf, sizeof buf, "CARTESIAN_POINT('',(%.17g,%.17g,%.17g))", p[0], p[1], p[2]); return put(buf); }
  int dir(const P3& p) { std::snprintf(buf, sizeof buf, "DIRECTION('',(%.17g,%.17g,%.17g))", p[0], p[1], p[2]); return put(buf); }
  int vec(const P3& d) { const int k = dir(d); return put("VECTOR('',#" + std::to_string(k) + ",1.)"); }
  int line(const P3& p, const P3& d) { const int a = pt(p), b = vec(d); return put("LINE('',#" + std::to_string(a) + ",#" + std::to_string(b) + ")"); }
  int ax1(const P3& p, const P3& d) { const int a = pt(p), b = dir(d); return put("AXIS1_PLACEMENT('',#" + std::to_string(a) + ",#" + std::to_string(b) + ")"); }
  int ax2(const P3& p, const P3& z, const P3& x) { const int a = pt(p), b = dir(z), c = dir(x); return put("AXIS2_PLACEMENT_3D('',#" + std::to_string(a) + ",#" + std::to_string(b) + ",#" + std::to_string(c) + ")"); }
  int circle(const P3& p, const P3& z, const P3& x, double r) { const int a = ax2(p, z, x); std::snprintf(buf, sizeof buf, "CIRCLE('',#%d,%.17g)", a, r); return put(buf); }
  int ellipse(const P3& p, const P3& z, const P3& x, double ra, double rb) { const int a = ax2(p, z, x); std::snprintf(buf, sizeof buf, "ELLIPSE('',#%d,%.17g,%.17g)", a, ra, rb); return put(buf); }
  // a B-spline curve with knots (mult, knots as text); weights: empty or as text
  int bspline(int deg, const std::vector<P3>& cp, const std::string& mult, const std::string& knots, const std::string& weights = "") {
    std::string refs; for (size_t i = 0; i < cp.size(); ++i) refs += (i ? ",#" : "#") + std::to_string(pt(cp[i]));
    if (weights.empty()) return put("B_SPLINE_CURVE_WITH_KNOTS(''," + std::to_string(deg) + ",(" + refs + "),.UNSPECIFIED.,.F.,.F.,(" + mult + "),(" + knots + "),.UNSPECIFIED.)");
    return put("(BOUNDED_CURVE()B_SPLINE_CURVE(" + std::to_string(deg) + ",(" + refs + "),.UNSPECIFIED.,.F.,.F.)B_SPLINE_CURVE_WITH_KNOTS((" + mult + "),(" + knots + "),.UNSPECIFIED.)CURVE()GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_CURVE((" + weights + "))REPRESENTATION_ITEM(''))");
  }
};
static std::string ref(int id) { return "#" + std::to_string(id); }
// the volume enclosed by the display mesh: nothing of the exact volume is in it
static double meshVolume(const MixedSolid& m, int perTurn) {
  const DisplayMesh d = tessellate(m, perTurn); double v = 0;
  for (size_t i = 0; i + 8 < d.pos.size(); i += 9) { const double* a = &d.pos[i]; const double* b = &d.pos[i + 3]; const double* c = &d.pos[i + 6]; v += (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0])) / 6; }
  return std::fabs(v);
}
static bool likeOriginal(const char* name, const MixedSolid& h, const MixedSolid& m, double scale = 1, double rel = 1e-8) {
  const MTopo a = analyze(h), b = analyze(m); const double v0 = volume(m) * scale * scale * scale;
  const bool ok = std::fabs(volume(h) - v0) < rel * v0 && a.closed && a.F == b.F && a.E == b.E && a.V == b.V && h.tori.size() == m.tori.size() && h.cyls.size() == m.cyls.size() && h.cones.size() == m.cones.size();
  if (!ok) std::printf("  %s: volume %.12g / %.12g, faces %zu / %zu, edges %zu / %zu, vertices %zu / %zu, tori %zu / %zu\n", name, volume(h), v0, a.F, b.F, a.E, b.E, a.V, b.V, h.tori.size(), m.tori.size());
  return ok;
}
// the text of a solid with every torus written as one whole rational B-spline torus
static std::string torusAsBsplineText(const MixedSolid& m, bool swap, double bump = 0, double dr = 0) {
  using namespace step_detail;
  std::string t = writeStep(m), pts; const File F = parse(t); Builder B(F); int next = 9000;
  for (int id : entsOf(F, "TOROIDAL_SURFACE")) {
    const Rec& r = *F.rec(id, "TOROIDAL_SURFACE"); P3 o, a; B.axis(refOf(r, 1), o.data(), a.data());
    Nurbs S = torusPatch(o, a, perpTo(unitP(a)), numOf(r, 2), numOf(r, 3) + dr, 0, 2 * PI_, 0, 2 * PI_, swap);
    if (bump != 0) { auto& c = S.cp[(size_t)2 * S.nv + 3]; const double w = c[3]; c[0] += bump * w; c[1] += bump * w; c[2] += bump * w; }  // (one control point moved: no torus any more)
    setEntity(t, id, bsplineBody(S, next, pts)); if (swap) turnFaces(t, id);
  }
  addEntities(t, pts); return t;
}
// The loose data of a solid with every face on a torus on a B-spline patch of its own, the way the real files have it
// (abc 00000505): half a turn round the axis, starting where the face starts, and round the tube only as far as the
// rounding goes; every other patch with its axis the other way and every other with its parameters swapped.
static LooseBrep torusFacesAsPatches(LooseBrep b) {
  int count = 0;
  for (LooseBFace& f : b.faces) {
    const LooseSurface T = b.surfs[(size_t)f.surf]; if (T.kind != 4) continue;
    const P3 o = {T.o[0], T.o[1], T.o[2]}, ta = unitP({T.a[0], T.a[1], T.a[2]}); P3 ax = ta, x0 = perpTo(ta); bool found = false;
    for (const auto& l : f.loops) for (const LooseUse& u : l) { const LooseEdge& e = b.edges[(size_t)u.edge]; if (found || e.curve < 0 || e.v0 == e.v1) continue; const LooseCurve& c = b.curves[(size_t)e.curve]; if (c.kind != 1) continue;
      const P3 ca = unitP({c.a[0], c.a[1], c.a[2]}); if (std::fabs(std::fabs(dotP(ca, ta)) - 1) > 1e-9) continue;  // (an arc round the axis of the torus: it runs counter-clockwise about its own axis)
      ax = e.same ? ca : P3{-ca[0], -ca[1], -ca[2]}; const P3 p = b.verts[(size_t)e.v0]; const double h = (p[0] - o[0]) * ta[0] + (p[1] - o[1]) * ta[1] + (p[2] - o[2]) * ta[2];
      x0 = unitP({p[0] - o[0] - h * ta[0], p[1] - o[1] - h * ta[1], p[2] - o[2] - h * ta[2]}); found = true; }
    if (!found) throw BoolError("test", "a face on a torus without an arc round its axis");
    double ph0 = 1e300, ph1 = -1e300;
    for (const auto& l : f.loops) for (const LooseUse& u : l) for (int v : {b.edges[(size_t)u.edge].v0, b.edges[(size_t)u.edge].v1}) { const P3 p = b.verts[(size_t)v]; const P3 w = {p[0] - o[0], p[1] - o[1], p[2] - o[2]}; const double h = dotP(w, ax); const P3 rad = {w[0] - h * ax[0], w[1] - h * ax[1], w[2] - h * ax[2]}; const double ph = std::atan2(h, std::sqrt(dotP(rad, rad)) - T.r); ph0 = std::min(ph0, ph); ph1 = std::max(ph1, ph); }
    if (ph1 - ph0 > PI_) { const double t = ph0; ph0 = ph1; ph1 = t + 2 * PI_; }
    const bool swap = count % 2 == 1; ++count;
    b.surfs.push_back(looseOf(torusPatch(o, ax, x0, T.r, T.r2, 0, PI_, ph0, ph1, swap))); f.surf = (int)b.surfs.size() - 1; if (swap) f.same = !f.same;
  }
  return b;
}
static void testTorusAsBspline() {
  std::printf("[tori written as B-spline surfaces]\n");
  const MixedSolid shaft = toMixed(cylZ(q(0), q(0), q(3), q(0), q(5))); const MixedSolid plate = box(-6, -6, 0, 6, 6, 2);
  const MixedSolid boss = boolean(plate, toMixed(cylZ(q(0), q(0), q(2), q(1), q(5))), Op::Union);
  const MixedSolid holed = boolean(plate, toMixed(cylZ(q(3), q(3), q(1), q(-1), q(3))), Op::Difference);
  std::vector<std::pair<const char*, MixedSolid>> cases;
  cases.push_back({"shaft with a rounded rim", filletRim(shaft, rimAt(shaft, 5, 3), q(1))});
  cases.push_back({"boss with a rounded foot", filletRim(boss, rimAt(boss, 2, 2), q(1, 2))});
  cases.push_back({"hole with a rounded mouth", filletRim(holed, rimAt(holed, 2, 1), q(1, 2))});
  { MixedSolid both = filletRim(shaft, rimAt(shaft, 5, 3), q(1)); both = filletRim(both, rimAt(both, 0, 3), q(1, 2)); cases.push_back({"shaft rounded at both ends", both}); }
  // (1) from the text of a file: every torus as one whole B-spline torus, the parameters either way round
  for (const auto& [name, m] : cases) for (int swap = 0; swap < 2; ++swap) {
    try { const MixedSolid h = solidsOfStep(torusAsBsplineText(m, swap), 1e-6).at(0); CHECK(likeOriginal(name, h, m)); }
    catch (const BoolError& e) { ++g_checks; ++g_fail; std::printf("  FAIL %s, the torus as a B-spline entity (swap %d): %s\n", name, swap, e.what()); }
  }
  // (2) several patches of one torus are one torus: each face on a patch of its own; as written, and scaled, turned
  //     and moved (in metres and in millimetres)
  const double S = 0.0158775728, PHI = 0.4321987, sh[3] = {0.0137291, -0.0412377, 0.0071113}, none[3] = {0, 0, 0};
  for (const auto& [name, m] : cases) for (int var = 0; var < 3; ++var) {
    const double sc = var == 0 ? 1 : var == 1 ? S : 1000 * S, tol = var == 0 ? 1e-6 : var == 1 ? 1e-5 : 1e-3;
    try { const LooseBrep l = torusFacesAsPatches(moved(readStep(writeStep(m))[0], sc, var ? PHI : 0, var ? sh : none));
      size_t patches = 0; for (const LooseSurface& s : l.surfs) if (s.nurbs) ++patches; CHECK(patches == 2 * m.tori.size());
      const MixedSolid h = healBrep(l, tol); CHECK(likeOriginal(name, h, m, sc, var == 0 ? 1e-8 : 1e-3)); }
    catch (const BoolError& e) { ++g_checks; ++g_fail; std::printf("  FAIL %s, each face on a patch of its own (variant %d): %s\n", name, var, e.what()); }
  }
  // (3) the independent judges, on shafts of random sizes (radius a, height H, rounding r): Pappus - the corner taken
  //     off is a square less a quarter disc, turned about the axis - and the volume of the display mesh
  for (int it = 0; it < 6; ++it) {
    g_st = g_st * 6364136223846793005ULL + 1442695040888963407ULL; const long long a2 = 4 + (long long)((g_st >> 33) % 9), H2 = 6 + (long long)((g_st >> 40) % 7), r4 = 1 + (long long)((g_st >> 47) % 3);  // a = a2/2, H = H2/2, r = r4/4 (the ring stays wider than the tube: r < a - r)
    const Q a = q(a2, 2), H = q(H2, 2), r = q(r4, 4); const double ad = a.toDouble(), Hd = H.toDouble(), rd = r.toDouble();
    const MixedSolid sf = toMixed(cylZ(q(1), q(-2), a, q(0), H)); const int rim = rimAt(sf, Hd, ad); CHECK(rim >= 0); if (rim < 0) continue;
    const MixedSolid m = filletRim(sf, rim, r);
    const double want = PI_ * ad * ad * Hd - 2 * PI_ * ((ad - rd / 2) * rd * rd - (ad - rd + 4 * rd / (3 * PI_)) * PI_ * rd * rd / 4);
    try { const MixedSolid h = it % 2 ? healBrep(torusFacesAsPatches(readStep(writeStep(m))[0]), 1e-6) : solidsOfStep(torusAsBsplineText(m, it % 4 == 2), 1e-6).at(0);
      const double v = volume(h), mv = meshVolume(h, 256); const bool ok = h.tori.size() == 1 && std::fabs(v - want) <= 1e-9 * want && std::fabs(mv - want) <= 2e-3 * want;
      if (!ok) std::printf("  rounded shaft a=%g H=%g r=%g: %zu tori, volume %.12g, of the mesh %.9g, by Pappus %.12g\n", ad, Hd, rd, h.tori.size(), v, mv, want); CHECK(ok); }
    catch (const BoolError& e) { ++g_checks; ++g_fail; std::printf("  FAIL rounded shaft a=%g H=%g r=%g: %s\n", ad, Hd, rd, e.what()); }
  }
  // (4) what must not be taken for a torus
  { const P3 o = {0.3, -0.2, 0.7}, a = unitP({1, 2, 2}), x = perpTo(a); bool flip; const double tol = 5e-6;
    // a torus is one: a quarter turn of a rounding, the normal either way
    for (int swap = 0; swap < 2; ++swap) { LooseSurface s = looseOf(torusPatch(o, a, x, 2, 0.5, 0.3, 1.9, 0, PI_ / 2, swap)); const bool ok = step_detail::recognize(s, tol, flip);
      CHECK(ok && s.kind == 4 && std::fabs(s.r - 2) < 1e-9 && std::fabs(s.r2 - 0.5) < 1e-9 && flip == (swap == 1) && std::fabs(s.o[0] - o[0]) + std::fabs(s.o[1] - o[1]) + std::fabs(s.o[2] - o[2]) < 1e-9); }
    // a tube as wide as the ring (the hole closes), and wider (the torus crosses itself): refused
    { LooseSurface s = looseOf(torusPatch(o, a, x, 1, 1, 0, 1.5, -0.7, 0.7, false)); CHECK(!(step_detail::recognize(s, tol, flip) && s.kind == 4)); }
    { LooseSurface s = looseOf(torusPatch(o, a, x, 1, 2, 0, 1.5, -0.7, 0.7, false)); CHECK(!(step_detail::recognize(s, tol, flip) && s.kind == 4)); }
    // a sphere and a cone stay what they are (a sphere is a torus without a ring; a cone a torus with a tube without end)
    { LooseSurface s = looseOf(torusPatch(o, a, x, 0, 2, 0, 1.5, -0.7, 0.7, false)); CHECK(step_detail::recognize(s, tol, flip) && s.kind == 2); }
    { step_detail::Nurbs C = torusPatch(o, a, x, 10, 5, 0, 1.5, 0.6, 0.62, false);  // a thin strip of a wide tube ...
      for (int i = 0; i < C.nu; ++i) { auto& m = C.cp[(size_t)i * 3 + 1]; const auto& p = C.cp[(size_t)i * 3]; const auto& e = C.cp[(size_t)i * 3 + 2]; for (int k = 0; k < 3; ++k) m[k] = 0.5 * (p[k] / p[3] + e[k] / e[3]) * p[3]; m[3] = p[3]; }  // ... made straight across: a cone
      LooseSurface s = looseOf(C); CHECK(step_detail::recognize(s, tol, flip) && s.kind == 3); }
    // a thin ruled strip that is no cone (a line askew to the axis, turned about it: a hyperboloid): no torus
    { std::vector<std::array<double, 3>> ct; std::vector<double> kt; arcOf(0, 1.5, ct, kt); step_detail::Nurbs Hy; Hy.du = 2; Hy.dv = 1; Hy.nu = 3; Hy.nv = 2; Hy.ku = kt; Hy.kv = {0, 0, 1, 1}; Hy.cp.resize(6); Hy.xyz.resize(6); Hy.w.resize(6);
      const double p0[3] = {10, 0, 0}, p1[3] = {10.04, 0.08, 0.1};
      for (int i = 0; i < 3; ++i) for (int j = 0; j < 2; ++j) { const double* p = j ? p1 : p0; const double w = ct[i][2]; const P3 xyz = {p[0] * ct[i][0] - p[1] * ct[i][1], p[0] * ct[i][1] + p[1] * ct[i][0], p[2]}; Hy.cp[(size_t)i * 2 + j] = {xyz[0] * w, xyz[1] * w, xyz[2] * w, w}; Hy.xyz[(size_t)i * 2 + j] = xyz; Hy.w[(size_t)i * 2 + j] = w; }
      for (double tl : {5e-6, 1e-4, 1e-3}) { LooseSurface s = looseOf(Hy); CHECK(!(step_detail::recognize(s, tl, flip) && s.kind == 4)); } }
    // a face far smaller than its tube is wide (nearly flat: any torus fits): not taken for a torus
    { LooseSurface s = looseOf(torusPatch(o, a, x, 3, 1, 0, 0.02, 0.3, 0.32, false)); CHECK(!(step_detail::recognize(s, tol, flip) && s.kind == 4)); } }
  // a torus with a bulge of 2e-3, and a tube that is 30 tolerances too thick: the solid is refused
  CHECK(refusedAs("heal", [&] { solidsOfStep(torusAsBsplineText(cases[0].second, false, 2e-3), 1e-6); }));
  CHECK(refusedAs("heal", [&] { solidsOfStep(torusAsBsplineText(cases[0].second, false, 0, 30e-6), 1e-6); }));
  // a cylinder that is one at the points between its borders but not at them (a bulge of the fourth degree with its
  // zeros at 1/8, 3/8, 5/8, 7/8 of the height; 2.6e-5 off at the borders): refused
  { const MixedSolid hole = boolean(box(0, 0, 0, 6, 4, 3), toMixed(cylZ(q(2), q(2), q(1), q(-1), q(4))), Op::Difference);
    double pw[5] = {1, 0, 0, 0, 0}; for (double z : {0.125, 0.375, 0.625, 0.875}) { for (int k = 4; k > 0; --k) pw[k] = pw[k - 1] - z * pw[k]; pw[0] *= -z; }  // the product of (v - z), by powers of v
    const double bin[5] = {1, 4, 6, 4, 1}; std::vector<std::array<double, 3>> prof;
    for (int i = 0; i <= 4; ++i) { double bz = 0; for (int k = 0; k <= i; ++k) { double cik = 1; for (int j = 0; j < k; ++j) cik = cik * (i - j) / (j + 1); bz += cik / bin[k] * pw[k]; } prof.push_back({1 + 1e-3 * bz, -1 + 5.0 * i / 4, 1}); }
    const step_detail::Nurbs Sb = revolved(2, 2, prof, 4, {0, 0, 0, 0, 0, 1, 1, 1, 1, 1}, false);
    { double x[3]; Sb.eval(0.3, 0.125, x); CHECK(std::fabs(std::hypot(x[0] - 2, x[1] - 2) - 1) < 1e-12); Sb.eval(0.3, 0, x); CHECK(std::fabs(std::hypot(x[0] - 2, x[1] - 2) - 1) > 2e-5); }
    CHECK(refusedAs("heal", [&] { healBrep(asBspline(readStep(writeStep(hole))[0], 1, Sb, false), 1e-5); })); }
}
static void testSwept() {
  std::printf("[surfaces of extrusion and of revolution]\n");
  using namespace step_detail;
  const P3 Z = {0, 0, 1};
  auto readOf = [](const std::string& t) { return solidsOfStep(t, 1e-6).at(0); };
  auto first = [](const std::string& t, const char* type) { const File F = parse(t); const std::vector<int> v = entsOf(F, type); if (v.empty()) throw BoolError("test", "no such surface"); return v[0]; };
  // a round bar: its cylinder as a line turned about the axis (either way along it), as a B-spline curve of degree 1
  // turned, and as a circle pushed along the axis
  { const MixedSolid bar = toMixed(cylZ(q(2), q(2), q(1), q(0), q(3))); const std::string t0 = writeStep(bar); const int id = first(t0, "CYLINDRICAL_SURFACE");
    for (int var = 0; var < 5; ++var) {
      std::string t = t0; Lines L(9000);
      if (var == 0) { const int c = L.line({3, 2, -1}, Z), ax = L.ax1({2, 2, 0}, Z); setEntity(t, id, "SURFACE_OF_REVOLUTION(''," + ref(c) + "," + ref(ax) + ")"); }
      if (var == 1) { const int c = L.line({3, 2, 7}, {0, 0, -1}), ax = L.ax1({2, 2, 0}, Z); setEntity(t, id, "SURFACE_OF_REVOLUTION(''," + ref(c) + "," + ref(ax) + ")"); turnFaces(t, id); }
      if (var == 2) { const int c = L.bspline(1, {{2, 3, -1}, {2, 3, 4}}, "2,2", "0.,1."), ax = L.ax1({2, 2, 9}, Z); setEntity(t, id, "SURFACE_OF_REVOLUTION(''," + ref(c) + "," + ref(ax) + ")"); }
      if (var == 3) { const int c = L.circle({2, 2, 7}, Z, {1, 0, 0}, 1), v = L.vec(Z); setEntity(t, id, "SURFACE_OF_LINEAR_EXTRUSION(''," + ref(c) + "," + ref(v) + ")"); }
      if (var == 4) { const int c = L.circle({2, 2, 7}, {0, 0, -1}, {0, 1, 0}, 1), v = L.vec(Z); setEntity(t, id, "SURFACE_OF_LINEAR_EXTRUSION(''," + ref(c) + "," + ref(v) + ")"); turnFaces(t, id); }
      addEntities(t, L.s);
      try { CHECK(same(readOf(t), bar)); } catch (const BoolError& e) { ++g_checks; ++g_fail; std::printf("  FAIL round bar, variant %d: %s\n", var, e.what()); }
    }
    // judges: the formula and the mesh
    { std::string t = t0; Lines L(9000); const int c = L.line({3, 2, -1}, Z), ax = L.ax1({2, 2, 0}, Z); setEntity(t, id, "SURFACE_OF_REVOLUTION(''," + ref(c) + "," + ref(ax) + ")"); addEntities(t, L.s);
      try { const MixedSolid h = readOf(t); CHECK(std::fabs(volume(h) - 3 * PI_) < 1e-12 && std::fabs(meshVolume(h, 256) - 3 * PI_) < 2e-3 * 3 * PI_); } catch (const BoolError& e) { ++g_checks; ++g_fail; std::printf("  FAIL round bar against the formula: %s\n", e.what()); } } }
  // a countersink: its cone as a line turned about the axis, and as a B-spline curve of degree 1 turned
  { const MixedSolid sink = boolean(box(0, 0, 0, 6, 4, 3), toMixed(ConeSolid{Cone{V3(q(3), q(2), q(1)), V3(q(0), q(0), q(1)), q(1)}, q(0), q(3)}), Op::Difference);
    const std::string t0 = writeStep(sink); const int id = first(t0, "CONICAL_SURFACE"); const double w = std::sqrt(0.5);
    for (int var = 0; var < 3; ++var) {
      std::string t = t0; Lines L(9000); const int ax = L.ax1({3, 2, -4}, Z);
      const int c = var == 0 ? L.line({4, 2, 2}, {w, 0, w}) : var == 1 ? L.bspline(1, {{3.5, 2, 1.5}, {5.5, 2, 3.5}}, "2,2", "0.,1.") : L.line({3, 0, 3}, {0, w, -w});
      setEntity(t, id, "SURFACE_OF_REVOLUTION(''," + ref(c) + "," + ref(ax) + ")"); if (var == 2) turnFaces(t, id); addEntities(t, L.s);
      try { CHECK(same(readOf(t), sink)); } catch (const BoolError& e) { ++g_checks; ++g_fail; std::printf("  FAIL countersink, variant %d: %s\n", var, e.what()); }
    } }
  // a box: one of its planes as a line pushed along a direction
  { const MixedSolid b = box(0, 0, 0, 6, 4, 3); const std::string t0 = writeStep(b); const File F = parse(t0); Builder Bd(F); int n = 0;
    for (int id : entsOf(F, "PLANE")) { if (n++ % 3) continue; std::string t = t0; Lines L(9000); P3 o, a; Bd.axis(refOf(*F.rec(id, "PLANE"), 1), o.data(), a.data()); a = unitP(a);
      const P3 l = unitP({perpTo(a)[0] + 0.3 * crossP(a, perpTo(a))[0], perpTo(a)[1] + 0.3 * crossP(a, perpTo(a))[1], perpTo(a)[2] + 0.3 * crossP(a, perpTo(a))[2]}), d = crossP(a, l);  // l x d = a
      const int c = L.line({o[0] + 0.7 * l[0], o[1] + 0.7 * l[1], o[2] + 0.7 * l[2]}, l), v = L.vec(d); setEntity(t, id, "SURFACE_OF_LINEAR_EXTRUSION(''," + ref(c) + "," + ref(v) + ")"); addEntities(t, L.s);
      try { CHECK(same(readOf(t), b)); } catch (const BoolError& e) { ++g_checks; ++g_fail; std::printf("  FAIL box with a pushed line: %s\n", e.what()); } } }
  // a shaft with a rounded rim: the torus as a circle turned about the axis (and that circle run the other way)
  { const MixedSolid shaft = toMixed(cylZ(q(0), q(0), q(3), q(0), q(5))); const MixedSolid m = filletRim(shaft, rimAt(shaft, 5, 3), q(1));
    const std::string t0 = writeStep(m); const File F = parse(t0); Builder Bd(F); const int id = first(t0, "TOROIDAL_SURFACE"); const Rec& r = *F.rec(id, "TOROIDAL_SURFACE");
    P3 o, a; Bd.axis(refOf(r, 1), o.data(), a.data()); a = unitP(a); const P3 x = perpTo(a), et = crossP(a, x); const double R = numOf(r, 2), rr = numOf(r, 3);
    for (int var = 0; var < 2; ++var) { std::string t = t0; Lines L(9000);
      const int c = L.circle({o[0] + R * x[0], o[1] + R * x[1], o[2] + R * x[2]}, var ? et : P3{-et[0], -et[1], -et[2]}, x, rr), ax = L.ax1(o, a);
      setEntity(t, id, "SURFACE_OF_REVOLUTION(''," + ref(c) + "," + ref(ax) + ")"); if (var) turnFaces(t, id); addEntities(t, L.s);
      try { CHECK(likeOriginal("rounded shaft, the torus as a circle turned", readOf(t), m)); } catch (const BoolError& e) { ++g_checks; ++g_fail; std::printf("  FAIL the torus as a circle turned (variant %d): %s\n", var, e.what()); } } }
  // free-form: whole surfaces, written by hand. A bar with an elliptic section (semi-axes 3 and 2, height 5: volume
  // 30 pi) - the ellipse pushed along z, as an ELLIPSE and as a rational B-spline curve - and a spindle: a parabola
  // from the axis to the axis, turned (its radius 4 t (1 - t) at the height 2 t: volume 16 pi / 15).
  const char* head = "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('','',(''),(''),'','','');\nFILE_SCHEMA(('CONFIG_CONTROL_DESIGN'));\nENDSEC;\nDATA;\n";
  for (int var = 0; var < 2; ++var) {
    Lines L(100); const double w = std::sqrt(0.5); char ws[200]; std::snprintf(ws, sizeof ws, "1.,%.17g,1.,%.17g,1.,%.17g,1.,%.17g,1.", w, w, w, w);
    const int bottom = var == 0 ? L.ellipse({0, 0, 0}, Z, {1, 0, 0}, 3, 2) : L.bspline(2, {{3, 0, 0}, {3, 2, 0}, {0, 2, 0}, {-3, 2, 0}, {-3, 0, 0}, {-3, -2, 0}, {0, -2, 0}, {3, -2, 0}, {3, 0, 0}}, "3,2,2,2,3", "0.,1.,2.,3.,4.", ws);
    const int top = L.ellipse({0, 0, 5}, Z, {1, 0, 0}, 3, 2), seam = L.line({3, 0, 0}, Z), vz = L.vec(Z);
    const int v0 = L.put("VERTEX_POINT(''," + ref(L.pt({3, 0, 0})) + ")"), v1 = L.put("VERTEX_POINT(''," + ref(L.pt({3, 0, 5})) + ")");
    const int eb = L.put("EDGE_CURVE(''," + ref(v0) + "," + ref(v0) + "," + ref(bottom) + ",.T.)"), et = L.put("EDGE_CURVE(''," + ref(v1) + "," + ref(v1) + "," + ref(top) + ",.T.)"), es = L.put("EDGE_CURVE(''," + ref(v0) + "," + ref(v1) + "," + ref(seam) + ",.T.)");
    auto oe = [&](int e, bool f) { return L.put("ORIENTED_EDGE('',*,*," + ref(e) + (f ? ",.T.)" : ",.F.)")); };
    auto face = [&](const std::vector<int>& es2, int surf, bool same) { std::string l; for (size_t i = 0; i < es2.size(); ++i) l += (i ? "," : "") + ref(es2[i]); const int lp = L.put("EDGE_LOOP('',(" + l + "))"), fb = L.put("FACE_OUTER_BOUND(''," + ref(lp) + ",.T.)"); return L.put("ADVANCED_FACE('',(" + ref(fb) + ")," + ref(surf) + (same ? ",.T.)" : ",.F.)")); };
    const int side = L.put("SURFACE_OF_LINEAR_EXTRUSION(''," + ref(bottom) + "," + ref(vz) + ")"), p0 = L.put("PLANE(''," + ref(L.ax2({0, 0, 0}, Z, {1, 0, 0})) + ")"), p1 = L.put("PLANE(''," + ref(L.ax2({0, 0, 5}, Z, {1, 0, 0})) + ")");
    const int f0 = face({oe(eb, true), oe(es, true), oe(et, false), oe(es, false)}, side, true), f1 = face({oe(eb, false)}, p0, false), f2 = face({oe(et, true)}, p1, true);
    const int shell = L.put("CLOSED_SHELL('',(" + ref(f0) + "," + ref(f1) + "," + ref(f2) + "))"); L.put("MANIFOLD_SOLID_BREP('bar'," + ref(shell) + ")");
    const std::string t = std::string(head) + L.s + "ENDSEC;\nEND-ISO-10303-21;\n";
    try { const MixedSolid h = readOf(t); const double v = volume(h), want = 30 * PI_; const bool ok = analyze(h).closed && std::fabs(v - want) < 1e-9 * want && std::fabs(meshVolume(h, 128) - want) < 5e-3 * want; if (!ok) std::printf("  elliptic bar (variant %d): volume %.12g, of the mesh %.9g, expected %.12g\n", var, v, meshVolume(h, 128), want); CHECK(ok); }
    catch (const std::exception& e) { ++g_checks; ++g_fail; std::printf("  FAIL elliptic bar (variant %d): %s\n", var, e.what()); }
  }
  { Lines L(100); const int prof = L.bspline(2, {{0, 0, 0}, {2, 0, 1}, {0, 0, 2}}, "3,3", "0.,1."), ax = L.ax1({0, 0, -3}, Z);
    const int v0 = L.put("VERTEX_POINT(''," + ref(L.pt({0, 0, 0})) + ")"), v1 = L.put("VERTEX_POINT(''," + ref(L.pt({0, 0, 2})) + ")"), es = L.put("EDGE_CURVE(''," + ref(v0) + "," + ref(v1) + "," + ref(prof) + ",.T.)");
    const int a = L.put("ORIENTED_EDGE('',*,*," + ref(es) + ",.T.)"), b = L.put("ORIENTED_EDGE('',*,*," + ref(es) + ",.F.)"), lp = L.put("EDGE_LOOP('',(" + ref(a) + "," + ref(b) + "))"), fb = L.put("FACE_OUTER_BOUND(''," + ref(lp) + ",.T.)");
    const int srf = L.put("SURFACE_OF_REVOLUTION(''," + ref(prof) + "," + ref(ax) + ")"), f0 = L.put("ADVANCED_FACE('',(" + ref(fb) + ")," + ref(srf) + ",.T.)"), shell = L.put("CLOSED_SHELL('',(" + ref(f0) + "))"); L.put("MANIFOLD_SOLID_BREP('spindle'," + ref(shell) + ")");
    const std::string t = std::string(head) + L.s + "ENDSEC;\nEND-ISO-10303-21;\n";
    try { const MixedSolid h = readOf(t); const double v = volume(h), want = 16 * PI_ / 15; const bool ok = analyze(h).closed && std::fabs(v - want) < 1e-9 * want; if (!ok) std::printf("  spindle: volume %.12g, expected %.12g\n", v, want); CHECK(ok); }
    catch (const std::exception& e) { ++g_checks; ++g_fail; std::printf("  FAIL spindle: %s\n", e.what()); } }
  // refused, as before: a line at a right angle to the axis (a plane, but which side of the axis?), a line on the
  // axis, a line pushed along itself, a circle that crosses the axis (a sphere covered twice, one sheet inside out),
  // a curve that is none of those taken
  { const MixedSolid b = box(0, 0, 0, 6, 4, 3); const std::string t0 = writeStep(b); const File F = parse(t0); Builder Bd(F); const int id = entsOf(F, "PLANE").at(0);
    P3 o, a; Bd.axis(refOf(*F.rec(id, "PLANE"), 1), o.data(), a.data()); a = unitP(a); const P3 l = perpTo(a);
    for (int var = 0; var < 3; ++var) { std::string t = t0; Lines L(9000);
      if (var == 0) { const int c = L.line(o, l), ax = L.ax1({o[0] - 50 * l[0], o[1] - 50 * l[1], o[2] - 50 * l[2]}, a); setEntity(t, id, "SURFACE_OF_REVOLUTION(''," + ref(c) + "," + ref(ax) + ")"); }
      if (var == 1) { const int c = L.line(o, l), ax = L.ax1(o, l); setEntity(t, id, "SURFACE_OF_REVOLUTION(''," + ref(c) + "," + ref(ax) + ")"); }
      if (var == 2) { const int c = L.line(o, l), v = L.vec(l); setEntity(t, id, "SURFACE_OF_LINEAR_EXTRUSION(''," + ref(c) + "," + ref(v) + ")"); }
      addEntities(t, L.s); CHECK(refusedAs("heal", [&] { solidsOfStep(t, 1e-6); })); } }
  { const MixedSolid pocket = boolean(box(0, 0, 0, 6, 4, 3), toMixed(BallSolid{Sphere{V3(q(3), q(2), q(3)), q(1)}}), Op::Difference); const std::string t0 = writeStep(pocket); const int id = first(t0, "SPHERICAL_SURFACE");
    { std::string t = t0; Lines L(9000); const int c = L.circle({3, 2, 3}, {0, -1, 0}, {1, 0, 0}, 1), ax = L.ax1({3, 2, 3}, Z); setEntity(t, id, "SURFACE_OF_REVOLUTION(''," + ref(c) + "," + ref(ax) + ")"); addEntities(t, L.s); CHECK(refusedAs("heal", [&] { solidsOfStep(t, 1e-6); })); }
    { std::string t = t0; Lines L(9000); const int fp = L.pt({3, 2, 3}), ax2 = L.ax2({3, 2, 3}, {0, -1, 0}, {1, 0, 0}), c = L.put("PARABOLA(''," + ref(ax2) + ",1.)"), ax = L.ax1({3, 2, 3}, Z); (void)fp; setEntity(t, id, "SURFACE_OF_REVOLUTION(''," + ref(c) + "," + ref(ax) + ")"); addEntities(t, L.s); CHECK(refusedAs("heal", [&] { solidsOfStep(t, 1e-6); })); } }
}

// ---- A file that does not fit is refused before the work that could not have helped (2026-12-05). The corners that
// planes decide are settled before any curve of two curved surfaces is built; the curves are built in the order of
// how few surfaces cut them; a corner on such a curve is looked for as soon as its last curve is there. Nothing of
// this changes what is read: the solids below come back as they went out (known answers, the Boolean as the referee),
// and what is refused was refused before - only now after fewer Booleans, which are counted here (g_engine.calls).
// Every vertex of the file is moved in turn by far more than the tolerance: the file must be refused, or - where the
// vertex is only a point on a closed curve, which the reader does not use - the very same solid must come back.
struct MovedCount { int atOnce = 0, early = 0, late = 0, afterAll = 0, readSame = 0, readOther = 0; unsigned long long whole = 0; };
static MovedCount movedVertices(const char* name, const MixedSolid& s, unsigned long long earlyUpTo) {
  MovedCount r; const LooseBrep l = readStep(writeStep(s))[0];
  { const unsigned long long c0 = g_engine.calls; try { healBrep(l, 1e-6); } catch (const BoolError&) {} r.whole = g_engine.calls - c0; }
  for (size_t v = 0; v < l.verts.size(); ++v) {
    LooseBrep b = l; b.verts[v][0] += 0.01; b.verts[v][1] -= 0.007;
    const unsigned long long c0 = g_engine.calls;
    try { const MixedSolid h = healBrep(b, 1e-6); if (same(h, s)) ++r.readSame; else { ++r.readOther; std::printf("  %s: vertex %zu moved, and another solid was read\n", name, v); } }
    catch (const BoolError& e) { const unsigned long long n = g_engine.calls - c0; if (e.stage != "heal") { ++r.readOther; std::printf("  %s: vertex %zu moved: refused at stage %s\n", name, v, e.stage.c_str()); } else if (n == 0) ++r.atOnce; else if (n <= earlyUpTo) ++r.early; else if (n < r.whole) ++r.late; else ++r.afterAll; }
  }
  std::printf("  %s: the whole reading takes %llu Booleans; a vertex moved: %d refused before any Boolean, %d after at most %llu, %d later but before the last, %d after all, %d read as the same solid\n", name, r.whole, r.atOnce, r.early, earlyUpTo, r.late, r.afterAll, r.readSame);
  return r;
}
static void testCornersFirst() {
  std::printf("[a file that does not fit: refused before the curves are built, or as soon as the corner's own curves are]\n");
  auto alongX = [](Q y, Q z, Q r, Q x0, Q x1) { return toMixed(CylinderSolid{Cylinder{V3(q(0), y, z), V3(q(1), q(0), q(0)), r * r}, x0, x1}); };
  auto alongY = [](Q x, Q z, Q r, Q y0, Q y1) { return toMixed(CylinderSolid{Cylinder{V3(x, q(0), z), V3(q(0), q(1), q(0)), r * r}, y0, y1}); };
  auto below = [](const MixedSolid& s, long long a, long long b, long long c, Q d) { return splitByPlane(s, Plane{V3(q(a), q(b), q(c)), d}).below; };
  const MixedSolid bar = toMixed(cylZ(q(0), q(0), q(2), q(0), q(6)));
  // a block with a wide hole along x and a narrow one along z that crosses it: closed curves (no surface cuts them), eight corners of three planes
  const MixedSolid blk = boolean(boolean(box(-3, -3, 0, 3, 3, 6), alongX(q(0), q(3), q(1), q(-4), q(4)), Op::Difference), toMixed(cylZ(q(0), q(0), q(1, 2), q(-1), q(7))), Op::Difference);
  CHECK(roundTrip("block with two holes that cross", blk));
  { const MovedCount m = movedVertices("block with two holes that cross", blk, 0); CHECK(m.whole == 2 && m.atOnce == 8 && m.early + m.late + m.afterAll == 0 && m.readSame == 8 && m.readOther == 0); }
  { const MixedSolid c = below(blk, 1, 2, 3, q(9)); CHECK(roundTrip("the block cut at a slant", c));
    const MovedCount m = movedVertices("the block cut at a slant", c, 0); CHECK(m.whole == 2 && m.atOnce == 11 && m.early + m.late + m.afterAll == 0 && m.readOther == 0); }
  // a bar with two holes across it at two heights, cut by three planes so that one plane cuts the curve of the lower
  // hole and two cut the curve of the upper one - and the same with lower and upper exchanged (the order in which the
  // file names the surfaces must not matter: the curve with one cutting surface is built first in both). A corner on
  // that curve is refused after its three Booleans (the two cylinders, and the plane's two sides), a corner on the
  // other curve after all of the curves but before the check of the whole solid.
  const MixedSolid two = boolean(boolean(bar, alongX(q(0), q(2), q(1, 2), q(-3), q(3)), Op::Difference), alongY(q(0), q(4), q(3, 4), q(-3), q(3)), Op::Difference);
  { const MixedSolid c = below(below(below(two, 0, 1, 0, q(1, 10)), 1, 0, 0, q(1, 4)), 0, 0, 1, q(17, 4)); CHECK(roundTrip("two holes: one plane through the lower, two through the upper", c));
    const MovedCount m = movedVertices("one plane through the lower, two through the upper", c, 3); CHECK(m.whole == 11 && m.atOnce == 8 && m.early == 2 && m.late == 2 && m.afterAll == 0 && m.readSame == 2 && m.readOther == 0); }
  { const MixedSolid c = below(below(below(two, 1, 0, 0, q(1, 10)), 0, 1, 0, q(1, 4)), 0, 0, -1, q(-7, 4)); CHECK(roundTrip("two holes: one plane through the upper, two through the lower", c));
    const MovedCount m = movedVertices("one plane through the upper, two through the lower", c, 3); CHECK(m.whole == 11 && m.atOnce == 8 && m.early == 2 && m.late == 2 && m.afterAll == 0 && m.readSame == 2 && m.readOther == 0); }
  // three cylinders through one corner (a second hole that crosses the curve of the first): every curve through the
  // corner is cut by a curved surface, and the corner is one of all three - it can be refused only after the last
  { const MixedSolid c = boolean(boolean(bar, alongX(q(0), q(3), q(1), q(-3), q(3)), Op::Difference), alongY(q(7, 4), q(3), q(1, 2), q(-3), q(3)), Op::Difference);
    CHECK(roundTrip("three cylinders through a corner", c));
    const MovedCount m = movedVertices("three cylinders through a corner", c, 0); CHECK(m.whole == 10 && m.atOnce == 0 && m.late == 4 && m.afterAll == 0 && m.readOther == 0); }
  // the degenerate case: a corner that no plane decides and through which no curve of two curved surfaces goes that
  // the reader builds (a sphere, a plane and a torus) in a solid that has such curves elsewhere (two holes): it is
  // refused by name before any of them is built (until 2026-12-05: after all nine Booleans)
  { const MixedSolid bump = boolean(toMixed(BallSolid{Sphere{V3(q(0), q(0), q(0)), q(25)}}), toMixed(TorusSolid{Torus{V3(q(0), q(0), q(3)), V3(q(0), q(0), q(1)), q(3), q(1)}}), Op::Union);
    const MixedSolid d = below(boolean(boolean(bump, toMixed(cylZ(q(0), q(0), q(1, 2), q(-6), q(0))), Op::Difference), alongX(q(0), q(-2), q(1), q(-6), q(6)), Op::Difference), 0, 1, 0, q(0));
    CHECK(analyze(d).closed && d.tori.size() == 1);
    const LooseBrep l = readStep(writeStep(d))[0]; const unsigned long long c0 = g_engine.calls; std::string why;
    try { healBrep(l, 1e-6); } catch (const BoolError& e) { why = e.what(); }
    CHECK(why.find("fewer than two planes") != std::string::npos && why.find("TOROIDAL_SURFACE") != std::string::npos); CHECK(g_engine.calls == c0); }
}

// Balls in the corners of rounded edges (2026-12-05). Where rounded edges of one radius meet, two cylinders, the ball
// between them and the face they touch meet in one point with one normal. The file has that point to the last digit;
// the surfaces rounded one by one do not pass through one point any more (real parts: 23 solids of the corpus were
// refused for this). The reader derives the ball from the cylinders that end on it.
// The referee does not come from the kernel: Steiner's formula for the solid grown by d from a convex solid with planar
// faces, V + d S + d^2 (sum over the edges of length times outer angle) / 2 + 4/3 pi d^3.
static double steinerBox(double a, double b, double c, double d) { return a * b * c + 2 * d * (a * b + b * c + c * a) + PI * d * d * (a + b + c) + 4.0 / 3 * PI * d * d * d; }
static double areaOf(const MixedSolid& m) { double area = 0; const DisplayMesh d = tessellate(m, 24); for (size_t i = 0; i + 8 < d.pos.size(); i += 9) { const double a[3] = {d.pos[i + 3] - d.pos[i], d.pos[i + 4] - d.pos[i + 1], d.pos[i + 5] - d.pos[i + 2]}, b[3] = {d.pos[i + 6] - d.pos[i], d.pos[i + 7] - d.pos[i + 1], d.pos[i + 8] - d.pos[i + 2]}; const double n[3] = {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]}; area += 0.5 * std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]); } return area; }
// 1: read, with the counts of the solid it was made from and the volume the formula gives; 0: refused; -1: read as something else
static int readsRounded(const char* name, const LooseBrep& l, double tol, double want, double area, const MTopo& t0, double* vol = nullptr) {
  try {
    HealReport r; const MixedSolid h = healBrep(l, tol, &r); const double v = volume(h); const MTopo t = analyze(h); if (vol) *vol = v;
    const bool ok = t.closed && t.F == t0.F && t.E == t0.E && t.V == t0.V && r.maxMove <= 4 * tol && std::fabs(v - want) <= 2 * tol * area + 1e-9 * want;
    if (!ok) std::printf("  %s: volume %.12g (the formula: %.12g, bound %.3g), F %zu/%zu E %zu/%zu V %zu/%zu, furthest move %.3g\n", name, v, want, 2 * tol * area, t.F, t0.F, t.E, t0.E, t.V, t0.V, r.maxMove);
    return ok ? 1 : -1;
  } catch (const BoolError& e) { std::printf("  %s: refused: %s\n", name, e.what()); return 0; }
}
static void testBallCorners() {
  std::printf("[balls in the corners of rounded edges: the sphere is derived from the cylinders that end on it]\n");
  const double sh[3] = {0.0137291, -0.0412377, 0.0071113};
  // ---- a known answer: the box 4 x 3 x 2 grown by 1/2 (6 planes, 12 cylinders, 8 balls; 24 corners of four surfaces)
  const MixedSolid m = roundedOffset(makeBox(q(0), q(0), q(0), q(4), q(3), q(2)), q(1, 2)); const MTopo t0 = analyze(m);
  const double want = steinerBox(4, 3, 2, 0.5), area = areaOf(m);
  CHECK(t0.closed && t0.F == 26 && t0.E == 48 && t0.V == 24 && m.sphs.size() == 8 && m.cyls.size() == 12 && std::fabs(volume(m) - want) < 1e-9 * want);
  const LooseBrep l0 = readStep(writeStep(m))[0];
  // as written (the numbers are short, every surface comes back as it was): the same solid, by the Boolean
  try { CHECK(same(healBrep(l0, 1e-6), m)); } catch (const BoolError& e) { ++g_checks; ++g_fail; std::printf("  FAIL rounded box as written: %s\n", e.what()); }
  // turned and scaled - what a file in inches or millimetres from another system looks like: no number is short any more
  struct Placed { double scale, phi, tol; };
  for (const Placed& p : {Placed{1, 0.3, 1e-6}, Placed{0.0254, 1.1, 1e-7}, Placed{0.001, 0, 1e-8}, Placed{25.4, 2.5, 1e-4}}) {
    const double s3 = p.scale * p.scale * p.scale;
    CHECK(readsRounded("rounded box, placed", moved(l0, p.scale, p.phi, sh), p.tol, want * s3, area * p.scale * p.scale, t0) == 1);
  }
  // ---- degenerate
  const double tol = 1e-6; const LooseBrep l = moved(l0, 1, 0.3, sh); double v0 = 0, v1 = 0;
  CHECK(readsRounded("rounded box", l, tol, want, area, t0, &v0) == 1);
  // every ball of the file off by a part of the tolerance, each for itself: the same solid to the last digit (the balls are derived, not rounded)
  { LooseBrep x = l; for (auto& s : x.surfs) if (s.kind == 2) { for (int a = 0; a < 3; ++a) s.o[a] += 0.3 * tol * noise(); s.r += 0.3 * tol * noise(); }
    CHECK(readsRounded("balls off by 0.3 of the tolerance", x, tol, want, area, t0, &v1) == 1 && v1 == v0); }
  // a ball that is not where the cylinders end, a ball of another radius, a cylinder of another radius: refused, not bent into place
  { LooseBrep x = l; int k = 0; for (auto& s : x.surfs) if (s.kind == 2 && k++ == 3) s.o[0] += 50 * tol; CHECK(refusedAs("heal", [&] { healBrep(x, tol); })); }
  { LooseBrep x = l; int k = 0; for (auto& s : x.surfs) if (s.kind == 2 && k++ == 3) s.r += 50 * tol; CHECK(refusedAs("heal", [&] { healBrep(x, tol); })); }
  { LooseBrep x = l; int k = 0; for (auto& s : x.surfs) if (s.kind == 1 && k++ == 3) s.r += 3 * tol; CHECK(refusedAs("heal", [&] { healBrep(x, tol); })); }
  // one cylinder ends on the ball (a rod with a round end): nothing to derive from, read as before
  { const MixedSolid rod = boolean(toMixed(cylZ(q(0), q(0), q(1), q(0), q(5))), toMixed(BallSolid{Sphere{V3(q(0), q(0), q(5)), q(1)}}), Op::Union); const MTopo tr = analyze(rod);
    const double wr = PI * 5 + 2.0 / 3 * PI; CHECK(std::fabs(volume(rod) - wr) < 1e-9 * wr);
    try { CHECK(same(healBrep(readStep(writeStep(rod))[0], 1e-6), rod)); } catch (const BoolError& e) { ++g_checks; ++g_fail; std::printf("  FAIL rod with a round end: %s\n", e.what()); }
    CHECK(readsRounded("rod with a round end, placed", moved(readStep(writeStep(rod))[0], 0.0254, 0.9, sh), 1e-7, wr * 0.0254 * 0.0254 * 0.0254, areaOf(rod) * 0.0254 * 0.0254, tr) == 1); }
  // axes that do not cross at right angles, planes that are not along the axes: a prism over the triangle 3-4-5, grown by 1/3
  const MixedSolid w = roundedOffset(makePrism({{{q(0), q(0)}, {q(4), q(0)}, {q(0), q(3)}}}, q(0), q(2)), q(1, 3)); const MTopo tw = analyze(w);
  const double dw = 1.0 / 3, wantW = 12 + dw * 36 + dw * dw * 8 * PI + 4.0 / 3 * PI * dw * dw * dw, areaW = areaOf(w);
  CHECK(tw.closed && tw.F == 20 && w.sphs.size() == 6 && std::fabs(volume(w) - wantW) < 1e-9 * wantW);
  const LooseBrep lw = readStep(writeStep(w))[0];
  CHECK(readsRounded("rounded wedge", lw, 1e-6, wantW, areaW, tw) == 1);
  // ---- a family: the two solids at random places, sizes and tolerances; the formula is the referee
  int read = 0, refused = 0, wrong = 0;
  for (int it = 0; it < 60; ++it) {
    const bool wedge = it % 3 == 2; const double scales[5] = {1, 0.0254, 0.001, 25.4, 0.3048};
    const double sc = scales[(int)(std::fabs(noise()) * 4.999)], phi = PI * noise(), rel = it % 2 ? 1e-6 : 1e-7;
    const double shv[3] = {sc * noise(), sc * noise(), sc * noise()};
    const LooseBrep x = moved(wedge ? lw : l0, sc, phi, shv); const double tl = readerTolerance(x, 0, rel);
    const int r = readsRounded(wedge ? "rounded wedge, placed" : "rounded box, placed", x, tl, (wedge ? wantW : want) * sc * sc * sc, (wedge ? areaW : area) * sc * sc, wedge ? tw : t0);
    if (r == 1) ++read; else if (r == 0) ++refused; else ++wrong;
  }
  std::printf("  60 placements: %d read (counts and the volume of the formula), %d refused, %d read as something else\n", read, refused, wrong);
  CHECK(wrong == 0 && read == 60);
}

// ---------------------------------------------------------------- edges on ELLIPSEs (docs/DECISIONS.md, 2026-12-08)
// Files written here by hand, the way CAD systems write them: a cylinder cut at a slant, a cone cut at a slant, a
// plate with a slanted round hole - every slanted cut is an ELLIPSE, given with its centre, axis, first direction and
// two half axes. (The kernel's own writer is tested above; it never writes the first half axis as the smaller one, an
// edge against its curve, or an ellipse that is not where the surfaces are.) The reader samples such an edge on the
// ellipse itself (step.hpp: looseEllipseArc) - it used to turn the first vertex round the axis, a circle.
// Known solutions: closed formulas. Independent referee: the same solids made by the kernel (a cylinder, a cone cut
// by splitByPlane; a box less a slanted cylinder), compared by the Boolean (both differences empty), by volume(), and
// by a second cut. Degenerate: the smaller half axis first, an ELLIPSE with two equal half axes, an ellipse a
// hair off (inside the tolerance), a very long ellipse. Refused: an ellipse that is not the curve of its surfaces.
struct EllPlace { double R[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}, t[3] = {0, 0, 0}, s = 1; };
static EllPlace ellTurned(double w, double x, double y, double z, double tx, double ty, double tz, double s) {  // the rotation of a quaternion
  EllPlace P; const double N = w * w + x * x + y * y + z * z;
  const double R[3][3] = {{w * w + x * x - y * y - z * z, 2 * (x * y - w * z), 2 * (x * z + w * y)}, {2 * (x * y + w * z), w * w - x * x + y * y - z * z, 2 * (y * z - w * x)}, {2 * (x * z - w * y), 2 * (y * z + w * x), w * w - x * x - y * y + z * z}};
  for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) P.R[i][j] = R[i][j] / N;
  P.t[0] = tx; P.t[1] = ty; P.t[2] = tz; P.s = s; return P;
}
static EllPlace ellPlace(int which) {
  switch (which) {
    case 1: return ellTurned(2, 1, 1, 1, 7.25, -3.5, 11, 1);                                    // a rational rotation, moved
    case 2: return ellTurned(std::cos(0.35), std::sin(0.35) / std::sqrt(14.0), 2 * std::sin(0.35) / std::sqrt(14.0), 3 * std::sin(0.35) / std::sqrt(14.0), std::sqrt(2.0), -PI, std::exp(1.0), 1);  // by 0.7 radians about (1, 2, 3)
    case 3: return ellTurned(3, 0, 1, 0, 1500, -200, 40, 1000);                                 // a thousand times as large
    case 4: return ellTurned(std::cos(1.1), 0.6 * std::sin(1.1), 0, 0.8 * std::sin(1.1), 0.003, 0.0007, -0.0019, 0.001);  // a thousandth, turned by 2.2 radians
    default: return EllPlace();
  }
}
struct HandStep {
  std::string out = "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('hand.step','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));\nENDSEC;\nDATA;\n";
  int next = 1; EllPlace P;
  typedef std::vector<std::pair<int, bool>> Loop;
  explicit HandStep(const EllPlace& p) : P(p) {}
  int add(const std::string& s) { out += "#" + std::to_string(next) + "=" + s + ";\n"; return next++; }
  static std::string num(double v) { char buf[64]; std::snprintf(buf, sizeof buf, "%.17g", v); std::string s = buf; if (s.find_first_of(".eEn") == std::string::npos) s += "."; else if (s.find('.') == std::string::npos) { const size_t e = s.find_first_of("eE"); if (e != std::string::npos) s.insert(e, "."); } return s; }
  static std::string rf(int i) { return "#" + std::to_string(i); }
  int pt(const P3& x) { double y[3]; for (int k = 0; k < 3; ++k) y[k] = P.s * (P.R[k][0] * x[0] + P.R[k][1] * x[1] + P.R[k][2] * x[2]) + P.t[k]; return add("CARTESIAN_POINT('',(" + num(y[0]) + "," + num(y[1]) + "," + num(y[2]) + "))"); }
  int dr(const P3& x0) { const P3 x = unitP(x0); double y[3]; for (int k = 0; k < 3; ++k) y[k] = P.R[k][0] * x[0] + P.R[k][1] * x[1] + P.R[k][2] * x[2]; return add("DIRECTION('',(" + num(y[0]) + "," + num(y[1]) + "," + num(y[2]) + "))"); }
  int axis(const P3& o, const P3& z, const P3& x) { const int a = pt(o), b = dr(z), c = dr(x); return add("AXIS2_PLACEMENT_3D(''," + rf(a) + "," + rf(b) + "," + rf(c) + ")"); }
  int axis(const P3& o, const P3& z) { return axis(o, z, perpTo(unitP(z))); }
  int vertex(const P3& p) { return add("VERTEX_POINT(''," + rf(pt(p)) + ")"); }
  int edge(int v0, int v1, int curve, bool same = true) { return add("EDGE_CURVE(''," + rf(v0) + "," + rf(v1) + "," + rf(curve) + (same ? ",.T.)" : ",.F.)")); }
  int line(const P3& a, const P3& b) { const int p = pt(a), d = dr({b[0] - a[0], b[1] - a[1], b[2] - a[2]}), v = add("VECTOR(''," + rf(d) + ",1.)"); return add("LINE(''," + rf(p) + "," + rf(v) + ")"); }
  int circle(const P3& o, const P3& z, const P3& x, double r) { return add("CIRCLE(''," + rf(axis(o, z, x)) + "," + num(P.s * r) + ")"); }
  int ellipse(const P3& o, const P3& z, const P3& x, double r1, double r2) { return add("ELLIPSE(''," + rf(axis(o, z, x)) + "," + num(P.s * r1) + "," + num(P.s * r2) + ")"); }
  int plane(const P3& o, const P3& n) { return add("PLANE(''," + rf(axis(o, n)) + ")"); }
  int cylinder(const P3& o, const P3& z, double r) { return add("CYLINDRICAL_SURFACE(''," + rf(axis(o, z)) + "," + num(P.s * r) + ")"); }
  int cone(const P3& o, const P3& z, double r, double angle) { return add("CONICAL_SURFACE(''," + rf(axis(o, z)) + "," + num(P.s * r) + "," + num(angle) + ")"); }
  int face(int surf, bool same, const std::vector<Loop>& loops) { std::string bounds;
    for (size_t l = 0; l < loops.size(); ++l) { std::string es; for (const auto& u : loops[l]) es += (es.empty() ? "" : ",") + rf(add("ORIENTED_EDGE('',*,*," + rf(u.first) + (u.second ? ",.T.)" : ",.F.)")));
      const int el = add("EDGE_LOOP('',(" + es + "))"); bounds += (bounds.empty() ? "" : ",") + rf(add(std::string(l == 0 ? "FACE_OUTER_BOUND" : "FACE_BOUND") + "(''," + rf(el) + ",.T.)")); }
    return add("ADVANCED_FACE('',(" + bounds + ")," + rf(surf) + (same ? ",.T.)" : ",.F.)")); }
  std::string solid(const std::vector<int>& faces) { std::string fs; for (int f : faces) fs += (fs.empty() ? "" : ",") + rf(f);
    add("MANIFOLD_SOLID_BREP('hand'," + rf(add("CLOSED_SHELL('',(" + fs + "))")) + ")"); return out + "ENDSEC;\nEND-ISO-10303-21;\n"; }
};
static HandStep::Loop backOf(const HandStep::Loop& l) { HandStep::Loop r; for (size_t i = l.size(); i-- > 0;) r.push_back({l[i].first, !l[i].second}); return r; }
static HandStep::Loop joined(HandStep::Loop a, const HandStep::Loop& b) { a.insert(a.end(), b.begin(), b.end()); return a; }
// what is wrong with the ELLIPSE of a file (its vertices and surfaces are right)
enum EllBad { ELL_GOOD, ELL_HAIR, ELL_SCALED, ELL_SWAPPED, ELL_MOVED, ELL_TURNED };
struct EllOpt {
  bool minorFirst = false;  // the smaller half axis first (the first direction along it)
  bool against = false;     // the edges on the ellipse run against it (EDGE_CURVE ... .F.)
  bool split = false;       // the ellipse in two edges (two vertices)
  bool seam = true;         // a seam on the round face (else the face has two bounds)
  bool asEllipse = false;   // a cut straight across (k = 0), its circle written as an ELLIPSE with two equal half axes
  EllBad bad = ELL_GOOD;
};
// the edge(s) on the ellipse with centre c in the plane with the normal n (ex, ey: unit vectors along its half axes
// a and b, ex x ey along n), counter-clockwise about n, starting in c + a ex
static HandStep::Loop ellipseRound(HandStep& F, const P3& c0, const P3& n, const P3& ex, const P3& ey, double a, double b, const EllOpt& o, int& vStart) {
  auto at = [&](double sx, double sy) { return P3{c0[0] + sx * a * ex[0] + sy * b * ey[0], c0[1] + sx * a * ex[1] + sy * b * ey[1], c0[2] + sx * a * ex[2] + sy * b * ey[2]}; };
  const P3 A = at(1, 0), B = at(-1, 0); vStart = F.vertex(A);
  double fa = a, fb = b; P3 c = c0, dx = ex, dy = ey;
  if (o.bad == ELL_HAIR) { fa *= 1 + 1e-7; fb *= 1 - 1e-7; }
  if (o.bad == ELL_SCALED) { fa *= 1 + 2e-3; fb *= 1 + 2e-3; }
  if (o.bad == ELL_SWAPPED) std::swap(fa, fb);
  if (o.bad == ELL_MOVED) for (int k = 0; k < 3; ++k) c[k] += 2e-3 * a * ey[k];
  if (o.bad == ELL_TURNED) { const double cs = std::cos(0.05), sn = std::sin(0.05); for (int k = 0; k < 3; ++k) { dx[k] = cs * ex[k] + sn * ey[k]; dy[k] = cs * ey[k] - sn * ex[k]; } }
  int cv;
  if (a == b && !o.asEllipse) cv = F.circle(c, n, dx, fa);
  else cv = o.minorFirst ? F.ellipse(c, n, dy, fb, fa) : F.ellipse(c, n, dx, fa, fb);
  HandStep::Loop round;
  if (!o.split) round.push_back({o.against ? F.edge(vStart, vStart, cv, false) : F.edge(vStart, vStart, cv), !o.against});
  else { const int v2 = F.vertex(B);
    if (!o.against) { round.push_back({F.edge(vStart, v2, cv), true}); round.push_back({F.edge(v2, vStart, cv), true}); }
    else { round.push_back({F.edge(v2, vStart, cv, false), false}); round.push_back({F.edge(vStart, v2, cv, false), false}); } }
  return round;
}
// the cylinder x^2 + y^2 <= r^2 between z = 0 and the plane z = h + k x: its volume is pi r^2 h
static std::string slantedCylinder(double r, double h, double k, const EllPlace& P = EllPlace(), const EllOpt& o = EllOpt()) {
  HandStep F(P); const P3 A{r, 0, 0}, B{r, 0, h + k * r}, top{0, 0, h}, nTop{-k, 0, 1};
  const int vA = F.vertex(A), e0 = F.edge(vA, vA, F.circle({0, 0, 0}, {0, 0, 1}, {1, 0, 0}, r)); int vB = -1;
  const HandStep::Loop round = ellipseRound(F, top, nTop, unitP({1, 0, k}), {0, 1, 0}, r * std::sqrt(1 + k * k), r, o, vB);
  const int cyl = F.cylinder({0, 0, -1}, {0, 0, 1}, r); std::vector<int> faces;
  if (o.seam) { const int eS = F.edge(vA, vB, F.line(A, B)); HandStep::Loop l{{e0, true}, {eS, true}}; l = joined(l, backOf(round)); l.push_back({eS, false}); faces.push_back(F.face(cyl, true, {l})); }
  else faces.push_back(F.face(cyl, true, {backOf(round), {{e0, true}}}));
  faces.push_back(F.face(F.plane({0, 0, 0}, {0, 0, -1}), true, {{{e0, false}}}));
  faces.push_back(F.face(F.plane(top, nTop), true, {round}));
  return F.solid(faces);
}
// the cone x^2 + y^2 <= (t z)^2 (its tip in the origin) between z = z0 and the plane z = h + k x (|k| t < 1: an ellipse)
static double slantedConeVolume(double t, double z0, double h, double k) { return PI * t * t * h * h * h / (3 * std::pow(1 - t * t * k * k, 1.5)) - PI * t * t * z0 * z0 * z0 / 3; }
static std::string slantedCone(double t, double z0, double h, double k, const EllPlace& P = EllPlace(), const EllOpt& o = EllOpt()) {
  HandStep F(P); const double r0 = t * z0, den = 1 - t * t * k * k, x0 = t * t * h * k / den, ax = t * h / den, by = t * h / std::sqrt(den);
  const P3 A{r0, 0, z0}, B{x0 + ax, 0, h + k * (x0 + ax)}, top{x0, 0, h + k * x0}, nTop{-k, 0, 1};
  const int vA = F.vertex(A), e0 = F.edge(vA, vA, F.circle({0, 0, z0}, {0, 0, 1}, {1, 0, 0}, r0)); int vB = -1;
  const HandStep::Loop round = ellipseRound(F, top, nTop, unitP({1, 0, k}), {0, 1, 0}, ax * std::sqrt(1 + k * k), by, o, vB);
  const int cone = F.cone({0, 0, z0}, {0, 0, 1}, r0, std::atan(t)); std::vector<int> faces;
  if (o.seam) { const int eS = F.edge(vA, vB, F.line(A, B)); HandStep::Loop l{{e0, true}, {eS, true}}; l = joined(l, backOf(round)); l.push_back({eS, false}); faces.push_back(F.face(cone, true, {l})); }
  else faces.push_back(F.face(cone, true, {backOf(round), {{e0, true}}}));
  faces.push_back(F.face(F.plane({0, 0, z0}, {0, 0, -1}), true, {{{e0, false}}}));
  faces.push_back(F.face(F.plane(top, nTop), true, {round}));
  return F.solid(faces);
}
// the plate |x| <= a, |y| <= b, 0 <= z <= H with a round hole of radius r along (s, 0, 1) through (0, 0, H / 2):
// what the hole takes away is the ellipse of the cut (r sqrt(1 + s^2) by r) times H
static double slantedHoleVolume(double a, double b, double H, double r, double s) { return 4 * a * b * H - PI * r * r * std::sqrt(1 + s * s) * H; }
static std::string slantedHole(double a, double b, double H, double r, double s, const EllPlace& P = EllPlace(), const EllOpt& o = EllOpt()) {
  HandStep F(P); const double ra = r * std::sqrt(1 + s * s);
  const P3 c[8] = {{-a, -b, 0}, {a, -b, 0}, {a, b, 0}, {-a, b, 0}, {-a, -b, H}, {a, -b, H}, {a, b, H}, {-a, b, H}}; int v[8]; for (int i = 0; i < 8; ++i) v[i] = F.vertex(c[i]);
  std::map<std::pair<int, int>, int> es;
  auto use = [&](int i, int j) { const auto it = es.find({j, i}); if (it != es.end()) return std::make_pair(it->second, false); const int e = F.edge(v[i], v[j], F.line(c[i], c[j])); es[{i, j}] = e; return std::make_pair(e, true); };
  auto quad = [&](int i, int j, int k, int l) { return HandStep::Loop{use(i, j), use(j, k), use(k, l), use(l, i)}; };
  int vT = -1, vB = -1;
  const HandStep::Loop top = ellipseRound(F, {s * H / 2, 0, H}, {0, 0, 1}, {1, 0, 0}, {0, 1, 0}, ra, r, o, vT), bottom = ellipseRound(F, {-s * H / 2, 0, 0}, {0, 0, 1}, {1, 0, 0}, {0, 1, 0}, ra, r, o, vB);
  std::vector<int> faces;
  faces.push_back(F.face(F.plane({0, 0, H}, {0, 0, 1}), true, {quad(4, 5, 6, 7), backOf(top)}));
  faces.push_back(F.face(F.plane({0, 0, 0}, {0, 0, -1}), true, {quad(0, 3, 2, 1), bottom}));
  faces.push_back(F.face(F.plane({0, -b, 0}, {0, -1, 0}), true, {quad(0, 1, 5, 4)}));
  faces.push_back(F.face(F.plane({a, 0, 0}, {1, 0, 0}), true, {quad(1, 2, 6, 5)}));
  faces.push_back(F.face(F.plane({0, b, 0}, {0, 1, 0}), true, {quad(2, 3, 7, 6)}));
  faces.push_back(F.face(F.plane({-a, 0, 0}, {-1, 0, 0}), true, {quad(3, 0, 4, 7)}));
  const int cyl = F.cylinder({0, 0, H / 2}, {s, 0, 1}, r);  // (the solid is outside the cylinder: the face against the surface)
  if (o.seam) { const int eS = F.edge(vB, vT, F.line({-s * H / 2 + ra, 0, 0}, {s * H / 2 + ra, 0, H})); HandStep::Loop l = top; l.push_back({eS, false}); l = joined(l, backOf(bottom)); l.push_back({eS, true}); faces.push_back(F.face(cyl, false, {l})); }
  else faces.push_back(F.face(cyl, false, {top, backOf(bottom)}));
  return F.solid(faces);
}
// two pipes of one radius r: one along z (from -a to a), one along x that ends on it (from the first pipe to x = L).
// They meet along two half ellipses (in the planes z = x and z = -x) between the two points (0, +-r, 0) - a closed
// loop of two edges on two different ellipses, through two corners where only the two cylinders meet.
// (nudge1, nudge2: the centres of the two ellipses as the file has them, moved by so much along the long axis of the
// other ellipse - the noise in the last digits of a real file, far inside any tolerance.)
static double teeVolume(double r, double a, double L) { return 2 * PI * r * r * a + PI * r * r * L - 8 * r * r * r / 3; }
static std::string teeJoint(double r, double a, double L, const EllPlace& P = EllPlace(), bool against = false, double nudge1 = 0, double nudge2 = 0) {
  HandStep F(P); const double s = std::sqrt(0.5);
  const P3 V1{0, r, 0}, V2{0, -r, 0}; const int v1 = F.vertex(V1), v2 = F.vertex(V2), vT = F.vertex({r, 0, a}), vB = F.vertex({r, 0, -a}), vE = F.vertex({L, r, 0});
  const int c1 = F.ellipse({nudge1 * s, 0, -nudge1 * s}, {s, 0, -s}, {s, 0, s}, r * std::sqrt(2.0), r), c2 = F.ellipse({nudge2 * s, 0, nudge2 * s}, {s, 0, s}, {s, 0, -s}, r * std::sqrt(2.0), r);
  // h1: from V1 over (r, 0, r) to V2; h2: from V2 over (r, 0, -r) to V1 (`against`: the edges written the other way round)
  const std::pair<int, bool> h1 = against ? std::make_pair(F.edge(v2, v1, c1, false), false) : std::make_pair(F.edge(v1, v2, c1), true), h2 = against ? std::make_pair(F.edge(v1, v2, c2, false), false) : std::make_pair(F.edge(v2, v1, c2), true);
  const int eTop = F.edge(vT, vT, F.circle({0, 0, a}, {0, 0, 1}, {1, 0, 0}, r)), eBot = F.edge(vB, vB, F.circle({0, 0, -a}, {0, 0, 1}, {1, 0, 0}, r)), eEnd = F.edge(vE, vE, F.circle({L, 0, 0}, {1, 0, 0}, {0, 1, 0}, r));
  const HandStep::Loop joint{h1, h2};
  return F.solid({F.face(F.cylinder({0, 0, 0}, {0, 0, 1}, r), true, {{{eBot, true}}, {{eTop, false}}, backOf(joint)}), F.face(F.cylinder({0, 0, 0}, {1, 0, 0}, r), true, {joint, {{eEnd, false}}}),
                  F.face(F.plane({0, 0, a}, {0, 0, 1}), true, {{{eTop, true}}}), F.face(F.plane({0, 0, -a}, {0, 0, -1}), true, {{{eBot, false}}}), F.face(F.plane({L, 0, 0}, {1, 0, 0}), true, {{{eEnd, true}}})});
}
// 1: read, closed, with the volume `want` (to eps); 0: refused; -1: read as something else
static int ellReads(const char* name, const std::string& text, double want, double eps, MixedSolid* keep = nullptr, bool quiet = false) {
  try {
    const std::vector<LooseBrep> bs = readStep(text); if (bs.size() != 1) { std::printf("    %s: %zu solids in the file\n", name, bs.size()); return -1; }
    const MixedSolid m = healBrep(bs[0], readerTolerance(bs[0], 0, 1e-6)); const MTopo t = analyze(m); const double v = volume(m);
    if (keep) *keep = m;
    if (t.closed && std::fabs(v - want) <= eps * std::fabs(want)) return 1;
    std::printf("    %s: read with the volume %.12g, expected %.12g (closed: %d)\n", name, v, want, (int)t.closed); return -1;
  } catch (const BoolError& e) { if (!quiet) std::printf("    %s: refused: %s\n", name, e.what()); return 0; }
}
static std::vector<EllOpt> ellWays() {
  std::vector<EllOpt> w(7); w[1].minorFirst = true; w[2].against = true; w[3].split = true; w[4].split = w[4].against = true; w[5].seam = false; w[6].seam = false; w[6].minorFirst = w[6].against = true; return w;
}
static void testEllipseEdges() {
  std::printf("[edges on ELLIPSEs: cylinders and cones cut at a slant, slanted holes]\n");
  const std::vector<EllOpt> ways = ellWays();
  // ---- 1. known solutions: the formulas, in five placements, the ellipse written in seven ways
  // (a placement that is not rational moves the surfaces within the tolerance: the volume to 1e-5 there)
  int read = 0, all = 0;
  for (int pl = 0; pl < 5; ++pl) {
    const EllPlace P = ellPlace(pl); const double s3 = P.s * P.s * P.s, eps = pl == 0 || pl == 1 || pl == 3 ? 1e-9 : 1e-5;
    for (size_t w = 0; w < ways.size(); ++w) {
      char name[120];
      const double cy[3][3] = {{1.5, 4, 0.5}, {1, 3, 1.25}, {2, 5, -0.75}};
      for (const auto& c : cy) { std::snprintf(name, sizeof name, "cylinder r %g h %g k %g, placement %d, way %zu", c[0], c[1], c[2], pl, w); ++all; const int r = ellReads(name, slantedCylinder(c[0], c[1], c[2], P, ways[w]), PI * c[0] * c[0] * c[1] * s3, eps); CHECK(r == 1); read += r == 1; }
      const double co[2][4] = {{0.5, 1, 3, 0.4}, {1, 0.5, 2, -0.3}};
      for (const auto& c : co) { std::snprintf(name, sizeof name, "cone t %g z0 %g h %g k %g, placement %d, way %zu", c[0], c[1], c[2], c[3], pl, w); ++all; const int r = ellReads(name, slantedCone(c[0], c[1], c[2], c[3], P, ways[w]), slantedConeVolume(c[0], c[1], c[2], c[3]) * s3, eps); CHECK(r == 1); read += r == 1; }
      { std::snprintf(name, sizeof name, "plate with a slanted hole, placement %d, way %zu", pl, w); ++all; const int r = ellReads(name, slantedHole(4, 3, 2, 1, 0.5, P, ways[w]), slantedHoleVolume(4, 3, 2, 1, 0.5) * s3, eps); CHECK(r == 1); read += r == 1; }
    }
  }
  std::printf("  %d files in 5 placements and 7 ways of writing the ellipse: %d read with the volume of the formula\n", all, read);
  // ---- 2. the same solids made by the kernel: the same point sets (the Boolean), the same parts after another cut
  { const MixedSolid whole = toMixed(cylZ(q(0), q(0), q(3, 2), q(0), q(9))); const SolidSplit sp = splitByPlane(whole, Plane{V3(q(-1, 2), q(0), q(1)), q(4)});
    const Plane second{V3(q(1), q(2), q(3)), q(5)}; const double below = volume(splitByPlane(sp.below, second).below);
    CHECK(std::fabs(volume(sp.below) - PI * 2.25 * 4) < 1e-9 * PI * 9);
    for (const EllOpt& o : ways) { MixedSolid m; CHECK(ellReads("cylinder against the kernel's", slantedCylinder(1.5, 4, 0.5, EllPlace(), o), volume(sp.below), 1e-9, &m) == 1); CHECK(same(m, sp.below));
      try { CHECK(std::fabs(volume(splitByPlane(m, second).below) - below) < 1e-9 * below); } catch (const BoolError& e) { ++g_checks; ++g_fail; std::printf("  FAIL the second cut of the cylinder: %s\n", e.what()); } } }
  { const MixedSolid whole = toMixed(ConeSolid{Cone{V3(q(0), q(0), q(0)), V3(q(0), q(0), q(1)), q(1, 4)}, q(1), q(9)}); const SolidSplit sp = splitByPlane(whole, Plane{V3(q(-2, 5), q(0), q(1)), q(3)});
    const Plane second{V3(q(1), q(2), q(3)), q(6)}; const double below = volume(splitByPlane(sp.below, second).below);
    CHECK(std::fabs(volume(sp.below) - slantedConeVolume(0.5, 1, 3, 0.4)) < 1e-9 * volume(sp.below));
    for (const EllOpt& o : ways) { MixedSolid m; CHECK(ellReads("cone against the kernel's", slantedCone(0.5, 1, 3, 0.4, EllPlace(), o), volume(sp.below), 1e-9, &m) == 1); CHECK(same(m, sp.below));
      try { CHECK(std::fabs(volume(splitByPlane(m, second).below) - below) < 1e-9 * below); } catch (const BoolError& e) { ++g_checks; ++g_fail; std::printf("  FAIL the second cut of the cone: %s\n", e.what()); } } }
  { const MixedSolid plate = boolean(box(-4, -3, 0, 4, 3, 2), toMixed(CylinderSolid{Cylinder{V3(q(0), q(0), q(1)), V3(q(1, 2), q(0), q(1)), q(1)}, q(-20), q(20)}), Op::Difference);
    const Plane second{V3(q(1), q(2), q(3)), q(2)}; const double below = volume(splitByPlane(plate, second).below);
    CHECK(std::fabs(volume(plate) - slantedHoleVolume(4, 3, 2, 1, 0.5)) < 1e-9 * volume(plate));
    for (const EllOpt& o : ways) { MixedSolid m; CHECK(ellReads("plate against the kernel's", slantedHole(4, 3, 2, 1, 0.5, EllPlace(), o), volume(plate), 1e-9, &m) == 1); CHECK(same(m, plate));
      try { CHECK(std::fabs(volume(splitByPlane(m, second).below) - below) < 1e-9 * below); } catch (const BoolError& e) { ++g_checks; ++g_fail; std::printf("  FAIL the second cut of the plate: %s\n", e.what()); } } }
  // ---- 3. degenerate
  // a cut straight across, its circle written as an ELLIPSE with two equal half axes: a circle
  { EllOpt o; o.asEllipse = true; CHECK(ellReads("an ELLIPSE with two equal half axes", slantedCylinder(1.5, 4, 0, EllPlace(), o), PI * 9, 1e-9) == 1); o.seam = false; o.split = true; CHECK(ellReads("an ELLIPSE with two equal half axes, in two edges", slantedCylinder(1.5, 4, 0, ellPlace(1), o), PI * 9, 1e-9) == 1); }
  // an ellipse that is all but a circle (its half axes differ in the ninth digit)
  CHECK(ellReads("an ellipse that is nearly a circle", slantedCylinder(1.5, 4, 1e-4), PI * 9, 1e-9) == 1);
  // a long ellipse: a cylinder cut at 88 degrees (its half axes 30 to 1). In one edge, in two, the smaller half axis first
  for (const EllOpt& o : ways) { CHECK(ellReads("a cylinder cut at 88 degrees", slantedCylinder(1, 40, 30, EllPlace(), o), PI * 40, 1e-9) == 1); CHECK(ellReads("a cylinder cut at 88 degrees, placed", slantedCylinder(1, 40, 30, ellPlace(1), o), PI * 40, 1e-9) == 1); }
  // an ellipse of the file a hair off its surfaces (1e-7 of its size; the tolerance is 1e-6 of the solid's): the solid of the surfaces, to the last digit
  { MixedSolid m0, m1; EllOpt o; CHECK(ellReads("cylinder", slantedCylinder(1.5, 4, 0.5, ellPlace(1)), PI * 9, 1e-9, &m0) == 1); o.bad = ELL_HAIR;
    CHECK(ellReads("an ellipse a hair off", slantedCylinder(1.5, 4, 0.5, ellPlace(1), o), PI * 9, 1e-9, &m1) == 1); CHECK(volume(m0) == volume(m1)); }
  // ---- 4. refused: the file's ellipse is not the curve of its two surfaces (the vertices and the surfaces are right)
  int refused = 0, bads = 0;
  for (const EllBad bad : {ELL_SCALED, ELL_SWAPPED, ELL_MOVED, ELL_TURNED}) for (int pl = 0; pl < 2; ++pl) for (int sp = 0; sp < 2; ++sp) {
    EllOpt o; o.bad = bad; o.split = sp == 1; const EllPlace P = ellPlace(pl);
    for (const std::string& text : {slantedCylinder(1.5, 4, 0.5, P, o), slantedCone(0.5, 1, 3, 0.4, P, o), slantedHole(4, 3, 2, 1, 0.5, P, o)}) { ++bads; const int r = ellReads("an ellipse off its surfaces", text, 1, 0, nullptr, true); CHECK(r == 0); refused += r == 0; }
  }
  // an ELLIPSE where the surfaces meet in a circle (a cut straight across, the file's curve an ellipse of 1 by 0.8)
  { HandStep F{EllPlace()}; const P3 A{1, 0, 0}, B{1, 0, 3}; const int vA = F.vertex(A), vB = F.vertex(B), e0 = F.edge(vA, vA, F.circle({0, 0, 0}, {0, 0, 1}, {1, 0, 0}, 1)), e1 = F.edge(vB, vB, F.ellipse({0, 0, 3}, {0, 0, 1}, {1, 0, 0}, 1, 0.8)), eS = F.edge(vA, vB, F.line(A, B));
    const std::string text = F.solid({F.face(F.cylinder({0, 0, 0}, {0, 0, 1}, 1), true, {{{e0, true}, {eS, true}, {e1, false}, {eS, false}}}), F.face(F.plane({0, 0, 0}, {0, 0, -1}), true, {{{e0, false}}}), F.face(F.plane({0, 0, 3}, {0, 0, 1}), true, {{{e1, true}}})});
    ++bads; const int r = ellReads("an ellipse where the surfaces meet in a circle", text, 1, 0, nullptr, true); CHECK(r == 0); refused += r == 0; }
  std::printf("  %d files whose ellipse is not the curve of its surfaces: %d refused\n", bads, refused);
  // ---- two pipes of one radius, one ending on the other: a loop of two half ellipses through two corners where only
  // the two cylinders meet. The reader takes such a loop for one curve. Where the two ellipses lie in rational planes
  // (the pipes along rational directions) that curve is one of the two ellipses, and the loop taken for the whole of
  // it would be another solid: refused, because the file's other ellipse is not that curve (before, these 54 files
  // were refused too, by what came of it further on: "not clearly which way round" 36, "inside out" 18). Elsewhere the
  // curve is the whole curve of the two cylinders, and the loop is read or refused - never read as something else.
  { int tees = 0, teeRead = 0, teeRefused = 0, teeWrong = 0;
    int rats = 0, ratRefused = 0, ratWrong = 0;
    for (int pl : {0, 1, 3}) for (int ag = 0; ag < 2; ++ag) for (double n1 : {0.0, 1e-10, -1e-10}) for (double n2 : {0.0, 1e-10, -1e-10}) {
      const EllPlace P = ellPlace(pl); const LooseBrep b = readStep(teeJoint(1, 3, 4, P, ag == 1, n1, n2))[0]; std::string why; double v = 0; ++rats;
      try { v = volume(healBrep(b, readerTolerance(b, 0, 1e-6))); } catch (const BoolError& e) { why = e.what(); }
      if (why.find("a pipe that ends on a pipe") != std::string::npos) { ++ratRefused; continue; }
      const double want = teeVolume(1, 3, 4) * P.s * P.s * P.s; if (why.empty() && std::fabs(v - want) > 1e-5 * want) ++ratWrong;
      std::printf("    a pipe ending on a pipe along rational directions (placement %d, against %d, centres moved by %g and %g): %s", pl, ag, n1, n2, why.empty() ? "read" : why.c_str());
      if (why.empty()) std::printf(" with the volume %.9g (the pipes': %.9g)", v, want); std::printf("\n");
    }
    std::printf("  %d files of a pipe ending on a pipe along rational directions (the centres of the file's ellipses as they are, and moved by 1e-10): %d refused as a loop of two ellipses, %d read as something else\n", rats, ratRefused, ratWrong);
    CHECK(ratWrong == 0); CHECK(ratRefused == rats);
    auto tee = [&](const EllPlace& P, bool against) { ++tees; const int r = ellReads("a pipe ending on a pipe", teeJoint(1, 3, 4, P, against), teeVolume(1, 3, 4) * P.s * P.s * P.s, 1e-5, nullptr, true); if (r == 1) ++teeRead; else if (r == 0) ++teeRefused; else ++teeWrong; };
    for (int pl = 0; pl < 5; ++pl) for (int ag = 0; ag < 2; ++ag) tee(ellPlace(pl), ag == 1);
    for (int it = 0; it < 60; ++it) { const double ang = PI * noise(), ax[3] = {noise(), noise(), noise() + 1.5}, la = std::sqrt(ax[0] * ax[0] + ax[1] * ax[1] + ax[2] * ax[2]), sc = it % 3 == 0 ? 0.002 : it % 3 == 1 ? 1 : 25.4;
      tee(ellTurned(std::cos(ang / 2), std::sin(ang / 2) * ax[0] / la, std::sin(ang / 2) * ax[1] / la, std::sin(ang / 2) * ax[2] / la, sc * noise(), sc * noise(), sc * noise(), sc), it % 2 == 1); }
    std::printf("  %d files of a pipe ending on a pipe of the same radius: %d read with the volume of the formula, %d refused, %d read as something else\n", tees, teeRead, teeRefused, teeWrong);
    CHECK(teeWrong == 0); CHECK(teeRead + teeRefused == tees); }
  // ---- 5. at random: cylinders, cones and plates at random sizes, slants, placements and ways; the formula is the referee
  int rRead = 0, rRefused = 0, rWrong = 0; const int N = 90;
  for (int it = 0; it < N; ++it) {
    const double u1 = 0.5 * (noise() + 1), u2 = 0.5 * (noise() + 1), u3 = noise(), ang = PI * noise(), ax[3] = {noise(), noise(), noise() + 1.5};
    const double scales[5] = {1, 0.0254, 0.001, 25.4, 1000}; const double sc = scales[(int)(std::fabs(noise()) * 4.999)], la = std::sqrt(ax[0] * ax[0] + ax[1] * ax[1] + ax[2] * ax[2]);
    const EllPlace P = ellTurned(std::cos(ang / 2), std::sin(ang / 2) * ax[0] / la, std::sin(ang / 2) * ax[1] / la, std::sin(ang / 2) * ax[2] / la, sc * 3 * noise(), sc * 3 * noise(), sc * 3 * noise(), sc);
    const EllOpt o = ways[(size_t)(std::fabs(noise()) * 6.999)]; std::string text; double want = 0;
    if (it % 3 == 0) { const double r = 0.5 + 2 * u1, k = 2 * u3, h = r * std::fabs(k) + 0.5 + 3 * u2; text = slantedCylinder(r, h, k, P, o); want = PI * r * r * h; }
    else if (it % 3 == 1) { const double t = 0.3 + u1, k = 0.8 * u3 / t, z0 = 0.5 + u2, h = (z0 + 0.5 + 2 * u2) / (1 - std::fabs(k) * t); text = slantedCone(t, z0, h, k, P, o); want = slantedConeVolume(t, z0, h, k); }
    else { const double r = 0.5 + u1, s = 1.2 * u3, H = 1 + 2 * u2, a = std::fabs(s) * H / 2 + r * std::sqrt(1 + s * s) + 1, b = r + 0.5 + u2; text = slantedHole(a, b, H, r, s, P, o); want = slantedHoleVolume(a, b, H, r, s); }
    const int r = ellReads("at random", text, want * sc * sc * sc, 1e-5, nullptr, true);
    if (r == 1) ++rRead; else if (r == 0) ++rRefused; else ++rWrong;
  }
  std::printf("  %d files at random: %d read with the volume of the formula, %d refused, %d read as something else\n", N, rRead, rRefused, rWrong);
  CHECK(rWrong == 0); CHECK(rRead == N);
}

// Small solids with curves of two curved surfaces. At its end the reader sends such a solid through a Boolean with a
// block around it. The block lay on a grid of 1/64 whatever the size of the solid: for a solid smaller than that (a
// part of a few millimetres in a file in metres) a side of the block could fall inside the solid, and the solid came
// back with a part cut off - closed, with one face more, and unnoticed, because the volumes before and after were
// compared to 1e-7 absolute (2026-12-08; found with pipes of radius 0.002 that end on pipes).
// A pipe of radius 3u along z through a pipe of radius 2u along x, at (t, t, t). The referee: the same solid of the
// kernel, and the solid at u = 1 (where the block is far away) times u^3.
static void testSmallSolids() {
  std::printf("[small solids with curves of two curved surfaces: the block around them]\n");
  auto pipes = [](Q u, Q t) {
    const MixedSolid a = toMixed(CylinderSolid{Cylinder{V3(t, t, q(0)), V3(q(0), q(0), q(1)), q(9) * u * u}, t - q(6) * u, t + q(6) * u});
    const MixedSolid b = toMixed(CylinderSolid{Cylinder{V3(q(0), t, t), V3(q(1), q(0), q(0)), q(4) * u * u}, t - q(8) * u, t + q(8) * u});
    return boolean(a, b, Op::Union); };
  const double V1 = volume(pipes(q(1), q(0)));
  // (the two pipes by themselves, less what they share - the kernel's own identity, at u = 1)
  { const MixedSolid a = toMixed(cylZ(q(0), q(0), q(3), q(-6), q(6))), b = toMixed(CylinderSolid{Cylinder{V3(q(0), q(0), q(0)), V3(q(1), q(0), q(0)), q(4)}, q(-8), q(8)});
    CHECK(std::fabs(volume(a) - PI * 9 * 12) < 1e-9 * V1); CHECK(std::fabs(volume(b) - PI * 4 * 16) < 1e-9 * V1); CHECK(std::fabs(V1 - (volume(a) + volume(b) - volume(boolean(a, b, Op::Intersection)))) < 1e-9 * V1); }
  int files = 0, read = 0, refused = 0, wrong = 0; double worst = 0;
  for (int which = 0; which < 3; ++which) for (int j = -12; j <= 12; ++j) {
    const Q u = which == 0 ? q(1, 4000) : which == 1 ? q(1, 1000) : q(1), t = which == 0 ? q(13 * j, 10000) : which == 1 ? q(7 * j, 10000) : q(7 * j, 10);
    if (which == 2 && j % 6 != 0) continue;
    const MixedSolid m = pipes(u, t); const double want = V1 * u.toDouble() * u.toDouble() * u.toDouble(); ++files;
    CHECK(std::fabs(volume(m) - want) < 1e-9 * want);
    try {
      const LooseBrep b = readStep(writeStep(m))[0]; const MixedSolid r = healBrep(b, readerTolerance(b, 0, 1e-6)); const double v = volume(r), off = std::fabs(v - want) / want;
      if (analyze(r).closed && off < 1e-6) { ++read; worst = std::max(worst, off); }
      else { ++wrong; std::printf("    pipes of radius %g and %g at (%g, %g, %g): read with the volume %.12g, the kernel's solid has %.12g (%zu faces, the kernel's %zu)\n", 3 * u.toDouble(), 2 * u.toDouble(), t.toDouble(), t.toDouble(), t.toDouble(), v, want, r.faces.size(), m.faces.size()); }
    } catch (const BoolError& e) { ++refused; std::printf("    pipes of radius %g and %g at (%g, %g, %g): refused: %s\n", 3 * u.toDouble(), 2 * u.toDouble(), t.toDouble(), t.toDouble(), t.toDouble(), e.what()); }
  }
  std::printf("  %d files of two crossing pipes (radii 0.00075 and 0.0005, 0.003 and 0.002, 3 and 2): %d read with the kernel's volume (to %.1e), %d refused, %d read as something else\n", files, read, worst, refused, wrong);
  CHECK(wrong == 0); CHECK(read == files);
}

int main() {
  setvbuf(stdout, nullptr, _IOLBF, 0);
  if (std::getenv("TESTS_STEP_ONLY_ELLIPSES")) { testEllipseEdges(); testSmallSolids(); std::printf("\n%d checks, %d failed\n", g_checks, g_fail); return g_fail ? 1 : 0; }  // (for looking into this section alone)
  try { testRoundTrip(); testConventions(); testBsplineSurfaces(); testCrossing(); testOffset(); testRounded(); testPlaced(); testRefused(); testRealParts(); testChordRims(); testTorusAsBspline(); testSwept(); testCornersFirst(); testBallCorners(); testEllipseEdges(); testSmallSolids(); }
  catch (const std::exception& e) { std::printf("EXCEPTION: %s\n", e.what()); return 2; }
  std::printf("\n%d checks, %d failed\n", g_checks, g_fail);
  return g_fail ? 1 : 0;
}
