// tests_scale.cpp — the size of the model must not matter. Every entry of the kernel is run on one position at the
// size 1 and on the same position made 2^-8, 2^-12, 2^-16, 2^-20, 2^8 and 2^16 times as large (a factor that is a
// power of two: every rational of the input is multiplied exactly, so the exact result is the first one, scaled).
// The referee is the result at the size 1: volumes must be the cube of the factor times it (areas the square), the
// counts of faces, edges, vertices and shells the same, the result closed. A different solid fails. Refusing at
// another size is counted, and fails too for the entries that work on exact solids (not for the readers and the offset).
//   same     the result is the result at the size 1, scaled
//   seam     the same volume, closed, the same faces and shells - other counts of edges and vertices (the generic
//            engine cuts a closed curve where fixed steps put the cut: the same solid with a vertex elsewhere; for a
//            solid with free-form faces also another number of faces: they are cells of its patches)
//   refused  a BoolError at this size (the text is printed once per group)
//   WRONG    anything else: another volume, not closed, other faces, or a result where the size 1 refuses
// Why: parts of a few millimetres in files in metres are common, and fixed lengths in the code (a grid of 1/64, a
// margin of 1, a bound of 1e-7 on a volume) did give wrong solids there (docs/DECISIONS.md, 2026-12-08, twice).
#include "geonel/exact/step_trimmed.hpp"
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <map>
#include <fstream>
#include <sstream>
using namespace geonel::exact;
static int g_checks = 0, g_fail = 0;
#define CHECK(c) do { ++g_checks; if (!(c)) { ++g_fail; std::printf("  FAIL %s:%d  %s\n", __FILE__, __LINE__, #c); } } while (0)
static Q q(long long a, long long b = 1) { return Q(BigInt(a), BigInt(b)); }
static Q pow2(int e) { Q r(1); for (int i = 0; i < std::abs(e); ++i) r = e > 0 ? r * q(2) : r * q(1, 2); return r; }

// ---- the position at the size s: every length goes through K
struct K {
  Q s; double sd;
  explicit K(int e) : s(pow2(e)), sd(std::ldexp(1.0, e)) {}
  Q L(long long a, long long b = 1) const { return q(a, b) * s; }
  Q L(const Q& x) const { return x * s; }
  V3 P(const Q& x, const Q& y, const Q& z) const { return V3(x * s, y * s, z * s); }
  V3 P(long long x, long long y, long long z) const { return V3(q(x) * s, q(y) * s, q(z) * s); }
  MixedSolid box(const Q& x0, const Q& y0, const Q& z0, const Q& x1, const Q& y1, const Q& z1) const { return toMixed(makeBox(x0 * s, y0 * s, z0 * s, x1 * s, y1 * s, z1 * s)); }
  MixedSolid box(long long x0, long long y0, long long z0, long long x1, long long y1, long long z1) const { return box(q(x0), q(y0), q(z0), q(x1), q(y1), q(z1)); }
  // (the heights of a cylinder are counted from its point c along a, in units of |a|: a is a unit vector here)
  MixedSolid cyl(const V3& c, const V3& a, const Q& r, const Q& h0, const Q& h1) const { return toMixed(CylinderSolid{Cylinder{c * s, a, r * r * s * s}, h0 * s, h1 * s}); }
  MixedSolid cylZ(const Q& x, const Q& y, const Q& r, const Q& z0, const Q& z1) const { return cyl(V3(x, y, q(0)), V3(q(0), q(0), q(1)), r, z0, z1); }
  MixedSolid ball(const V3& c, const Q& r) const { return toMixed(BallSolid{Sphere{c * s, r * r * s * s}}); }
  MixedSolid cone(const V3& v, const V3& a, const Q& k, const Q& t0, const Q& t1) const { return toMixed(ConeSolid{Cone{v * s, a, k}, t0 * s, t1 * s}); }
  MixedSolid torus(const V3& c, const V3& a, const Q& R, const Q& r) const { return toMixed(TorusSolid{Torus{c * s, a, R * s, r * s}}); }
  MixedSolid prism(const std::vector<std::pair<Q, Q>>& loop, const Q& z0, const Q& z1) const { std::vector<std::pair<Q, Q>> l; for (const auto& p : loop) l.push_back({p.first * s, p.second * s}); return toMixed(makePrism({l}, z0 * s, z1 * s)); }
  Plane plane(const V3& n, const Q& d) const { return Plane{n, d * s}; }
};
static const V3 O3(q(0), q(0), q(0)), EX(q(1), q(0), q(0)), EY(q(0), q(1), q(0)), EZ(q(0), q(0), q(1));

// ---- what a case gives back: measures (a number and its dimension: 3 a volume, 2 an area, 0 a count that is a double) and counts
struct Res {
  std::vector<std::pair<double, int>> m; std::vector<long long> shape, fine;  // shape: faces, shells, closed ...; fine: edges, vertices
  void solid(const MixedSolid& x) { const MTopo t = analyze(x); m.push_back({volume(x), 3});
    // (the faces of a solid with free-form faces are the cells its patches are cut into by every surface the reader
    // worked with, its helpers included - the walls under an open surface stand on a grid - so their number is no
    // more a property of the solid than the place of a seam: rhino_made4/loft_diff_tilted_box.step has 44 at the size 1
    // and 51 at 2^-8, the same volume within the file's tolerance)
    if (x.freeform) { shape.insert(shape.end(), {(long long)t.S, (long long)t.closed, (long long)t.manifold}); fine.insert(fine.end(), {(long long)t.F, (long long)t.E, (long long)t.V, (long long)t.closedCurves}); }
    else { shape.insert(shape.end(), {(long long)t.F, (long long)t.S, (long long)t.closed, (long long)t.manifold}); fine.insert(fine.end(), {(long long)t.E, (long long)t.V, (long long)t.closedCurves}); } if (!x.faces.empty() && !t.closed) open = true; }
  void area(double a) { m.push_back({a, 2}); }
  void count(long long n) { shape.push_back(n); }
  bool open = false;
};
struct Case { std::string group, name; std::function<Res(const K&)> run; };
static std::vector<Case> g_cases;
static void add(const std::string& group, const std::string& name, std::function<Res(const K&)> run) { g_cases.push_back({group, name, std::move(run)}); }

static int vertexAt(const MixedSolid& m, const K& k, double x, double y, double z) {
  for (size_t i = 0; i < m.verts.size(); ++i) if (m.verts[i].p[0] == x * k.sd && m.verts[i].p[1] == y * k.sd && m.verts[i].p[2] == z * k.sd)
    for (const auto& f : m.faces) for (const auto& l : f.loops) for (const auto& e : l) if (e.kind != EKind::Closed && (e.from == (int)i || e.to == (int)i)) return (int)i;
  throw BoolError("test", "vertexAt: no such vertex");
}
static int circleAt(const MixedSolid& m, const K& k, double z, double rad) {
  for (size_t i = 0; i < m.conics.size(); ++i) { const Conic& c = m.conics[i]; if (c.type == ConicType::Circle && c.center[2].toDouble() == z * k.sd && std::fabs(std::sqrt(c.semiMinor2.toDouble()) - rad * k.sd) < 1e-12 * rad * k.sd) return (int)i; }
  throw BoolError("test", "circleAt: no such circle");
}
static MixedSolid facesAlong(const MixedSolid& m, const V3& n) {
  std::vector<int> f; for (size_t i = 0; i < m.faces.size(); ++i) if (m.faces[i].planar && isZero(cross(m.faces[i].pl.n, n)) && dot(m.faces[i].pl.n, n).sign() > 0) f.push_back((int)i);
  return sheetOfFaces(m, f);
}
static MixedSolid curvedFaces(const MixedSolid& m) { std::vector<int> f; for (size_t i = 0; i < m.faces.size(); ++i) if (!m.faces[i].planar) f.push_back((int)i); return sheetOfFaces(m, f); }

// a file's data at another size (doubles: the factor is a power of two, every product exact)
static LooseBrep scaledLoose(LooseBrep b, double s) {
  for (auto& v : b.verts) for (double& x : v) x *= s;
  for (auto& S : b.surfs) {
    for (double& x : S.o) x *= s; S.r *= s; S.r2 *= s; for (auto& p : S.pts) for (double& x : p) x *= s;
    if (S.nurbs) { auto n = std::make_shared<step_detail::Nurbs>(*S.nurbs); for (auto& c : n->cp) for (int k = 0; k < 3; ++k) c[k] *= s; for (auto& p : n->xyz) for (double& x : p) x *= s; S.nurbs = n; }
  }
  for (auto& C : b.curves) { for (double& x : C.o) x *= s; C.ra *= s; C.rb *= s; for (auto& g : C.guide) for (double& x : g) x *= s; }
  return b;
}
static LooseBrep movedLoose(LooseBrep b, const double t[3]) {
  for (auto& v : b.verts) for (int k = 0; k < 3; ++k) v[(size_t)k] += t[k];
  for (auto& S : b.surfs) {
    for (int k = 0; k < 3; ++k) S.o[k] += t[k]; for (auto& p : S.pts) for (int k = 0; k < 3; ++k) p[(size_t)k] += t[k];
    if (S.nurbs) { auto n = std::make_shared<step_detail::Nurbs>(*S.nurbs); for (auto& c : n->cp) for (int k = 0; k < 3; ++k) c[k] += t[k]; for (auto& p : n->xyz) for (int k = 0; k < 3; ++k) p[(size_t)k] += t[k]; S.nurbs = n; }
  }
  for (auto& C : b.curves) { for (int k = 0; k < 3; ++k) C.o[k] += t[k]; for (auto& g : C.guide) for (int k = 0; k < 3; ++k) g[(size_t)k] += t[k]; }
  return b;
}

// a solid of a file as solidsOfStep takes it in (step.hpp, with the readers of step_trimmed.hpp), from the file's data
static MixedSolid readLoose(const LooseBrep& b, double tol) {
  try { return healBrep(b, tol); }
  catch (const BoolError& e) {
    bool freeform = false; for (const LooseSurface& S : b.surfs) if (S.nurbs) freeform = true;
    NurbsSolid ns; std::string why, why2, why3, why4; MixedSolid m;
    if (!freeform) { if (revolvedSolidOfBrep(b, tol, m, why4)) return m; throw; }
    if (wholeNurbsSolidOfBrep(b, tol, ns, why)) return toMixed(ns);
    if (prismSolidOfBrep(b, tol, m, why3)) return m;
    if (trimmedSolidOfBrep(b, tol, m, why2)) return m;
    if (revolvedSolidOfBrep(b, tol, m, why4)) return m;
    throw BoolError(e.stage, std::string(e.what()) + " | as whole free-form surfaces: " + why + " | as a prism: " + why3 + " | as whole solids and a formula: " + why2 + " | as a solid of revolution: " + why4);
  }
}
static std::string sampleText(const std::string& name) {
  for (const char* d : {"samples/", "../samples/", "../../samples/", "../../../samples/"}) { std::ifstream f(std::string(d) + name, std::ios::binary); if (f) { std::stringstream ss; ss << f.rdbuf(); return ss.str(); } }
  return "";
}

// ---- the solids the cases work on (each at the size of K)
static MixedSolid plateHole(const K& k) { return boolean(k.box(0, 0, 0, 4, 4, 2), k.cylZ(q(2), q(2), q(1), q(-1), q(3)), Op::Difference); }
static MixedSolid drilledBar(const K& k) { return boolean(k.cylZ(q(0), q(0), q(2), q(0), q(6)), k.cyl(V3(q(0), q(0), q(3)), EX, q(1), q(-3), q(3)), Op::Difference); }
static MixedSolid dome(const K& k) { return boolean(k.box(0, 0, 0, 4, 4, 2), k.ball(V3(q(2), q(2), q(2)), q(1)), Op::Union); }
static MixedSolid cavity(const K& k) { return boolean(k.box(0, 0, 0, 5, 5, 5), k.box(1, 1, 1, 3, 2, 4), Op::Difference); }
static MixedSolid pipes(const K& k, const Q& t) {
  return boolean(k.cyl(V3(t, t, q(0)), EZ, q(3), t - q(6), t + q(6)), k.cyl(V3(q(0), t, t), EX, q(2), t - q(8), t + q(8)), Op::Union); }
static MixedSolid lBlock(const K& k) { return k.prism({{q(0), q(0)}, {q(4), q(0)}, {q(4), q(1)}, {q(1), q(1)}, {q(1), q(3)}, {q(0), q(3)}}, q(0), q(2)); }

static void buildCases() {
  // ---------------------------------------------------------------- boolean(): the three operations of two solids
  struct Pair { const char* name; std::function<MixedSolid(const K&)> a, b; };
  const std::vector<Pair> pairs = {
    {"box, box across a corner", [](const K& k) { return k.box(0, 0, 0, 4, 4, 2); }, [](const K& k) { return k.box(q(1), q(1), q(1), q(6), q(3), q(5)); }},
    {"box, box with faces in one plane", [](const K& k) { return k.box(0, 0, 0, 4, 4, 2); }, [](const K& k) { return k.box(2, 0, 0, 6, 4, 2); }},
    {"box, prism with slanted faces", [](const K& k) { return k.box(0, 0, 0, 4, 4, 2); }, [](const K& k) { return k.prism({{q(1), q(-1)}, {q(5), q(2)}, {q(2), q(5)}}, q(1), q(3)); }},
    {"box, cylinder through it", [](const K& k) { return k.box(0, 0, 0, 4, 4, 2); }, [](const K& k) { return k.cylZ(q(2), q(2), q(1), q(-1), q(3)); }},
    {"box, cylinder that touches a face from inside", [](const K& k) { return k.box(0, 0, 0, 4, 4, 2); }, [](const K& k) { return k.cylZ(q(1), q(2), q(1), q(-1), q(3)); }},
    {"box, cylinder across an edge", [](const K& k) { return k.box(0, 0, 0, 4, 4, 2); }, [](const K& k) { return k.cyl(V3(q(0), q(2), q(2)), EY, q(1), q(-3), q(3)); }},
    {"box, ball on a face", [](const K& k) { return k.box(0, 0, 0, 4, 4, 2); }, [](const K& k) { return k.ball(V3(q(2), q(2), q(2)), q(1)); }},
    {"box, ball that touches the lower face", [](const K& k) { return k.box(0, 0, 0, 4, 4, 2); }, [](const K& k) { return k.ball(V3(q(2), q(2), q(1)), q(1)); }},
    {"box, cone (a countersink)", [](const K& k) { return k.box(0, 0, 0, 4, 4, 1); }, [](const K& k) { return k.cone(V3(q(2), q(2), q(-1, 2)), EZ, q(1), q(0), q(3)); }},
    {"box, torus (a ring groove)", [](const K& k) { return k.box(0, 0, 0, 4, 4, 1); }, [](const K& k) { return k.torus(V3(q(2), q(2), q(1)), EZ, q(1), q(1, 3)); }},
    {"two cylinders that cross (radii 3 and 2)", [](const K& k) { return k.cyl(V3(q(0), q(0), q(0)), EZ, q(3), q(-6), q(6)); }, [](const K& k) { return k.cyl(V3(q(0), q(0), q(0)), EX, q(2), q(-8), q(8)); }},
    {"two cylinders of one radius that cross", [](const K& k) { return k.cyl(V3(q(0), q(0), q(0)), EZ, q(2), q(-6), q(6)); }, [](const K& k) { return k.cyl(V3(q(0), q(0), q(0)), EX, q(2), q(-8), q(8)); }},
    {"cylinder, ball on its axis", [](const K& k) { return k.cylZ(q(0), q(0), q(1), q(-3), q(3)); }, [](const K& k) { return k.ball(V3(q(0), q(0), q(1)), q(2)); }},
    {"cylinder, ball off its axis", [](const K& k) { return k.cylZ(q(0), q(0), q(2), q(-3), q(3)); }, [](const K& k) { return k.ball(V3(q(2), q(0), q(1)), q(3, 2)); }},
    {"two balls", [](const K& k) { return k.ball(V3(q(0), q(0), q(0)), q(2)); }, [](const K& k) { return k.ball(V3(q(1), q(2), q(2)), q(2)); }},
    {"cone, cylinder on its axis", [](const K& k) { return k.cone(V3(q(0), q(0), q(0)), EZ, q(1, 4), q(0), q(4)); }, [](const K& k) { return k.cylZ(q(0), q(0), q(1), q(1), q(5)); }},
    {"cone, box", [](const K& k) { return k.cone(V3(q(0), q(0), q(0)), EZ, q(1, 4), q(1), q(4)); }, [](const K& k) { return k.box(q(0), q(-3), q(2), q(3), q(3), q(5)); }},
    {"torus, cylinder through its hole and its ring", [](const K& k) { return k.torus(V3(q(0), q(0), q(0)), EZ, q(3), q(1)); }, [](const K& k) { return k.cyl(V3(q(3), q(0), q(0)), EZ, q(1, 2), q(-2), q(2)); }},
    {"torus, box over half of it", [](const K& k) { return k.torus(V3(q(0), q(0), q(0)), EZ, q(3), q(1)); }, [](const K& k) { return k.box(q(0), q(-5), q(-2), q(5), q(5), q(2)); }},
    {"plate with a hole, bar across the hole", [](const K& k) { return plateHole(k); }, [](const K& k) { return k.cyl(V3(q(0), q(2), q(1)), EX, q(1, 2), q(-1), q(5)); }},
  };
  for (const Pair& p : pairs) for (int op = 0; op < 3; ++op)
    add("boolean", std::string(p.name) + (op == 0 ? ", union" : op == 1 ? ", intersection" : ", difference"), [p, op](const K& k) { Res r; r.solid(boolean(p.a(k), p.b(k), op == 0 ? Op::Union : op == 1 ? Op::Intersection : Op::Difference)); return r; });
  // the two engines by themselves (boolean() tries the special-purpose code first)
  for (size_t i : {(size_t)3, (size_t)6, (size_t)8, (size_t)10, (size_t)13}) for (int op = 0; op < 3; ++op) {
    const Pair p = pairs[i];
    add("booleanGeneric", std::string(p.name) + (op == 0 ? ", union" : op == 1 ? ", intersection" : ", difference"), [p, op](const K& k) { Res r; r.solid(booleanGeneric(p.a(k), p.b(k), op == 0 ? Op::Union : op == 1 ? Op::Intersection : Op::Difference)); return r; });
    add("booleanSpecial", std::string(p.name) + (op == 0 ? ", union" : op == 1 ? ", intersection" : ", difference"), [p, op](const K& k) { Res r; r.solid(booleanSpecial(p.a(k), p.b(k), op == 0 ? Op::Union : op == 1 ? Op::Intersection : Op::Difference)); return r; });
  }
  // a chain: the result of one Boolean is the operand of the next
  add("boolean", "a plate: hole, countersink, dimple, groove one after another", [](const K& k) {
    MixedSolid p = k.box(0, 0, 0, 16, 4, 1);
    p = boolean(p, k.cylZ(q(2), q(2), q(1), q(-1), q(2)), Op::Difference);
    p = boolean(p, k.cone(V3(q(6), q(2), q(-1, 2)), EZ, q(1), q(0), q(3)), Op::Difference);
    p = boolean(p, k.ball(V3(q(10), q(2), q(3, 2)), q(1)), Op::Difference);
    p = boolean(p, k.torus(V3(q(14), q(2), q(1)), EZ, q(1), q(1, 3)), Op::Difference);
    Res r; r.solid(p); return r; });

  // ---------------------------------------------------------------- ops.hpp
  struct Named { const char* name; std::function<MixedSolid(const K&)> mk; };
  const std::vector<Named> solids = {
    {"box", [](const K& k) { return k.box(0, 0, 0, 4, 4, 2); }}, {"plate with a hole", plateHole}, {"drilled bar", drilledBar}, {"box with a dome", dome}, {"box with a cavity", cavity},
    {"ball", [](const K& k) { return k.ball(V3(q(1), q(2), q(3)), q(2)); }}, {"cone", [](const K& k) { return k.cone(V3(q(0), q(0), q(0)), EZ, q(1, 4), q(1), q(4)); }},
    {"torus", [](const K& k) { return k.torus(V3(q(0), q(0), q(0)), EZ, q(3), q(1)); }}, {"L-shaped block", lBlock}, {"two pipes", [](const K& k) { return pipes(k, q(0)); }},
  };
  struct Pl { const char* name; V3 n; Q d; };
  const std::vector<Pl> planes = {{"x = 2", EX, q(2)}, {"z = 1", EZ, q(1)}, {"x + y = 3", V3(q(1), q(1), q(0)), q(3)}, {"x + 2 y + 3 z = 5", V3(q(1), q(2), q(3)), q(5)}, {"3 x + 4 z = 5 (a normal of length 5)", V3(q(3), q(0), q(4)), q(5)}};
  for (const Named& sd : solids) for (const Pl& pl : planes) {
    add("splitByPlane", std::string(sd.name) + ", " + pl.name, [sd, pl](const K& k) { Res r; const SolidSplit sp = splitByPlane(sd.mk(k), k.plane(pl.n, pl.d)); r.solid(sp.below); r.solid(sp.above); return r; });
    add("sectionByPlane", std::string(sd.name) + ", " + pl.name, [sd, pl](const K& k) { Res r; const Section sc = sectionByPlane(sd.mk(k), k.plane(pl.n, pl.d)); r.area(sc.area); r.count((long long)sc.regions); r.count((long long)sc.holes); return r; });
  }
  for (const Named& sd : solids) {
    add("splitBySolid", std::string(sd.name) + ", by a ball", [sd](const K& k) { Res r; const SolidSplit sp = splitBySolid(sd.mk(k), k.ball(V3(q(1), q(1), q(1)), q(3, 2))); r.solid(sp.below); r.solid(sp.above); return r; });
    add("pieces / shells", std::string(sd.name), [sd](const K& k) { Res r; const MixedSolid m = sd.mk(k); for (const MixedSolid& p : pieces(m)) r.solid(p); for (const MixedSolid& p : shells(m)) r.count((long long)p.faces.size()); return r; });
    add("pointInSolid", std::string(sd.name), [sd](const K& k) { Res r; const MixedSolid m = sd.mk(k);
      for (int i = 0; i < 12; ++i) { const V3 p = k.P(q(7 * i % 11, 3) - q(1, 7), q(5 * i % 7, 2) + q(1, 9), q(3 * i % 5) + q(1, 11)); r.count(pointInSolid(m, p)); } return r; });
    add("sewSheets", std::string(sd.name) + ", its faces dealt out to two and to three sheets", [sd](const K& k) { Res r; const MixedSolid m = sd.mk(k);
      for (int parts = 2; parts <= 3; ++parts) { std::vector<std::vector<int>> ids((size_t)parts); for (size_t f = 0; f < m.faces.size(); ++f) ids[f % (size_t)parts].push_back((int)f);
        std::vector<MixedSolid> sh; for (const auto& s : ids) sh.push_back(sheetOfFaces(m, s)); r.solid(sewSheets(sh)); } return r; });
    add("STEP: written, read (healBrep at the reader's own tolerance)", std::string(sd.name), [sd](const K& k) { Res r; const LooseBrep b = readStep(writeStep(sd.mk(k)))[0]; r.solid(healBrep(b, readerTolerance(b))); return r; });
    add("STEP: written, read (solidsOfStep, tolerance 1e-6 of the size 1)", std::string(sd.name), [sd](const K& k) { Res r; for (const MixedSolid& m : solidsOfStep(writeStep(sd.mk(k)), 1e-6 * k.sd)) r.solid(m); return r; });
    add("STEP: the file's data of the size 1, scaled in doubles (healBrep)", std::string(sd.name), [sd](const K& k) { Res r; const LooseBrep b = scaledLoose(readStep(writeStep(sd.mk(K(0))))[0], k.sd); r.solid(healBrep(b, 1e-6 * k.sd)); return r; });
    add("offsetSolid", std::string(sd.name) + ", out by 1/4", [sd](const K& k) { Res r; r.solid(offsetSolid(sd.mk(k), k.L(1, 4), 1e-6 * k.sd)); return r; });
    add("offsetSolid", std::string(sd.name) + ", in by 1/4", [sd](const K& k) { Res r; r.solid(offsetSolid(sd.mk(k), k.L(-1, 4), 1e-6 * k.sd)); return r; });
    add("offsetSolid at its default tolerance", std::string(sd.name) + ", out by 1/4", [sd](const K& k) { Res r; r.solid(offsetSolid(sd.mk(k), k.L(1, 4))); return r; });
    add("hollowed", std::string(sd.name) + ", a wall of 1/4", [sd](const K& k) { Res r; r.solid(hollowed(sd.mk(k), k.L(1, 4), 1e-6 * k.sd)); return r; });
  }
  // offsets that must be refused at every size: a hole that closes up, a block that vanishes, a slot whose walls pass each other
  add("offsetSolid", "a hole that closes up", [](const K& k) { Res r; r.solid(offsetSolid(plateHole(k), k.L(1), 1e-6 * k.sd)); return r; });
  add("offsetSolid", "a block that vanishes", [](const K& k) { Res r; r.solid(offsetSolid(k.box(0, 0, 0, 6, 4, 3), k.L(-2), 1e-6 * k.sd)); return r; });
  add("offsetSolid", "box with a boss, in by 1/4", [](const K& k) { Res r; r.solid(offsetSolid(boolean(k.box(0, 0, 0, 6, 4, 3), k.cylZ(q(3), q(2), q(1), q(1), q(5)), Op::Union), k.L(-1, 4), 1e-6 * k.sd)); return r; });
  // A plate with two bosses 1/4 apart, out by 1/4: the two cylinders of the result pass through each other. Refused at
  // every size since offsetSolid asks whether its faces cross (selfIntersection). (Until 2026-12-08 it gave the solid
  // back at every size, the size 1 included - volume 77.00995, the overlap counted twice, the bosses run together have
  // 76.6429 - and the position was left out of this family: docs/DECISIONS.md 2026-12-08, the faces that cross.)
  // Out by 1/8 the bosses just touch, along a line: that solid comes back.
  for (int den : {8, 4}) add("offsetSolid", den == 4 ? "two bosses 1/4 apart, out by 1/4 (they run into each other)" : "two bosses 1/4 apart, out by 1/8 (they just touch)", [den](const K& k) { Res r;
    const MixedSolid m = boolean(boolean(k.box(0, 0, 0, 8, 4, 1), k.cylZ(q(23, 8), q(2), q(1), q(1, 2), q(3)), Op::Union), k.cylZ(q(41, 8), q(2), q(1), q(1, 2), q(3)), Op::Union);
    r.solid(offsetSolid(m, k.L(1, den), 1e-6 * k.sd)); return r; });
  add("offsetSolid", "a slot nearly as wide as the offset (the walls of the slot pass each other)", [](const K& k) { Res r; r.solid(offsetSolid(boolean(k.box(0, 0, 0, 6, 4, 3), k.box(q(2), q(-1), q(1), q(5, 2), q(5), q(4)), Op::Difference), k.L(1, 2), 1e-6 * k.sd)); return r; });
  // cutting by a sheet, trimming a sheet
  add("splitBySheet", "box by the wall of a cylinder", [](const K& k) { Res r; for (const MixedSolid& p : splitBySheet(k.box(0, 0, 0, 4, 4, 2), curvedFaces(k.cylZ(q(2), q(2), q(1), q(-1), q(3))))) r.solid(p); return r; });
  add("splitBySheet", "box by a face of a larger box", [](const K& k) { Res r; for (const MixedSolid& p : splitBySheet(k.box(0, 0, 0, 4, 4, 2), facesAlong(k.box(q(1), q(-3), q(-3), q(9), q(7), q(5)), V3(q(-1), q(0), q(0))))) r.solid(p); return r; });
  add("splitBySheet", "box by a part of a sphere", [](const K& k) { Res r; for (const MixedSolid& p : splitBySheet(k.box(0, 0, 0, 4, 4, 2), curvedFaces(k.ball(O3, q(2))))) r.solid(p); return r; });
  add("trimSheet", "a face of a larger box by a ball", [](const K& k) { Res r; const SheetTrim t = trimSheet(facesAlong(k.box(q(1), q(-3), q(-3), q(9), q(7), q(5)), V3(q(-1), q(0), q(0))), k.ball(O3, q(2))); r.area(sheetArea(t.inside)); r.area(sheetArea(t.outside)); r.count((long long)t.inside.faces.size()); r.count((long long)t.outside.faces.size()); return r; });
  add("trimSheet", "a sphere by a box", [](const K& k) { Res r; const SheetTrim t = trimSheet(curvedFaces(k.ball(O3, q(2))), k.box(0, 0, 0, 4, 4, 2)); r.area(sheetArea(t.inside)); r.area(sheetArea(t.outside)); r.count((long long)t.inside.faces.size()); r.count((long long)t.outside.faces.size()); return r; });
  // edges
  add("chamferEdge / filletEdge", "box: one edge chamfered", [](const K& k) { Res r; const MixedSolid b = k.box(0, 0, 0, 4, 4, 2); r.solid(chamferEdge(b, vertexAt(b, k, 0, 0, 0), vertexAt(b, k, 0, 0, 2), k.L(1), k.L(1, 2))); return r; });
  add("chamferEdge / filletEdge", "box: one edge rounded", [](const K& k) { Res r; const MixedSolid b = k.box(0, 0, 0, 4, 4, 2); r.solid(filletEdge(b, vertexAt(b, k, 0, 0, 0), vertexAt(b, k, 0, 0, 2), k.L(1))); return r; });
  add("chamferEdge / filletEdge", "box: four edges rounded, then one more across them", [](const K& k) { Res r; MixedSolid g = k.box(0, 0, 0, 4, 4, 2);
    for (auto xy : {std::pair<int, int>{0, 0}, {4, 0}, {4, 4}, {0, 4}}) g = filletEdge(g, vertexAt(g, k, xy.first, xy.second, 0), vertexAt(g, k, xy.first, xy.second, 2), k.L(1));
    r.solid(g); r.solid(filletEdge(g, vertexAt(g, k, 1, 0, 2), vertexAt(g, k, 3, 0, 2), k.L(1, 2))); return r; });
  add("chamferEdge / filletEdge", "L-shaped block: the inside corner rounded and chamfered", [](const K& k) { Res r; const MixedSolid l = lBlock(k); r.solid(filletEdge(l, vertexAt(l, k, 1, 1, 0), vertexAt(l, k, 1, 1, 2), k.L(1, 2))); r.solid(chamferEdge(l, vertexAt(l, k, 1, 1, 0), vertexAt(l, k, 1, 1, 2), k.L(1, 2), k.L(1, 4))); return r; });
  add("filletRim", "the rim of a shaft, then its other end", [](const K& k) { Res r; const MixedSolid sh = k.cylZ(q(0), q(0), q(3), q(0), q(5)); const MixedSolid f = filletRim(sh, circleAt(sh, k, 5, 3), k.L(1)); r.solid(f); r.solid(filletRim(f, circleAt(f, k, 0, 3), k.L(1, 2))); return r; });
  add("filletRim", "the foot of a boss and the mouth of a hole", [](const K& k) { Res r; const MixedSolid plate = k.box(-6, -6, 0, 6, 6, 2);
    MixedSolid both = boolean(boolean(plate, k.cylZ(q(0), q(0), q(2), q(1), q(5)), Op::Union), k.cylZ(q(3), q(3), q(1), q(-1), q(3)), Op::Difference);
    both = filletRim(both, circleAt(both, k, 2, 2), k.L(1, 2)); r.solid(both); both = filletRim(both, circleAt(both, k, 2, 1), k.L(1, 2)); r.solid(both); return r; });
  add("filletRim", "a shaft with a slot: the arcs of its rim", [](const K& k) { Res r; const MixedSolid cut = boolean(k.cylZ(q(0), q(0), q(3), q(0), q(5)), k.box(q(-1, 2), q(-4), q(3), q(1, 2), q(4), q(6)), Op::Difference); r.solid(filletRim(cut, circleAt(cut, k, 5, 3), k.L(1))); return r; });
  // (16 seconds at one size. Not a box of 2 x 1 x 1 by 1/2, where the spheres of neighbouring corners touch: that one
  // takes 1,060 seconds at the size 1 - it does come back, with the right volume; seven sizes would be two hours.
  // Not a matter of the size: docs/DECISIONS.md 2026-12-08, the faces that cross.)
  add("roundedOffset", "box of 4 x 3 x 2, by 1/2", [](const K& k) { Res r; r.solid(roundedOffset(makeBox(k.L(0), k.L(0), k.L(0), k.L(4), k.L(3), k.L(2)), k.L(1, 2))); return r; });
  add("torusSegment", "a segment of a ring", [](const K& k) { Res r; r.solid(torusSegment(Torus{k.P(0, 0, 0), EZ, k.L(3), k.L(1)}, k.L(3, 5), k.L(4, 5), k.L(-4, 5), k.L(3, 5), true)); return r; });

  // ---------------------------------------------------------------- STEP: more solids through the reader
  const std::vector<Named> files = {
    {"two pipes, off the origin", [](const K& k) { return pipes(k, q(7, 10)); }},
    {"plate: hole, countersink, dimple", [](const K& k) { MixedSolid p = k.box(0, 0, 0, 12, 4, 1); p = boolean(p, k.cylZ(q(2), q(2), q(1), q(-1), q(2)), Op::Difference); p = boolean(p, k.cone(V3(q(6), q(2), q(-1, 2)), EZ, q(1), q(0), q(3)), Op::Difference); return boolean(p, k.ball(V3(q(10), q(2), q(3, 2)), q(1)), Op::Difference); }},
    {"shaft with a rounded rim", [](const K& k) { const MixedSolid sh = k.cylZ(q(0), q(0), q(3), q(0), q(5)); return filletRim(sh, circleAt(sh, k, 5, 3), k.L(1)); }},
    {"box with a rounded edge", [](const K& k) { const MixedSolid b = k.box(0, 0, 0, 4, 4, 2); return filletEdge(b, vertexAt(b, k, 0, 0, 0), vertexAt(b, k, 0, 0, 2), k.L(1)); }},
    {"truncated cone", [](const K& k) { return k.cone(V3(q(1), q(0), q(0)), EZ, q(4, 9), q(1), q(3)); }},
    {"cylinder cut at a slant", [](const K& k) { return boolean(k.cylZ(q(0), q(0), q(1), q(-3), q(3)), toMixed(detail::halfBlock(k.plane(V3(q(1), q(0), q(2)), q(1)), std::array<double, 3>{0, 0, 0}.data(), 8 * k.sd, k.sd)), Op::Intersection); }},
    {"ball with a hole through it", [](const K& k) { return boolean(k.ball(O3, q(2)), k.cylZ(q(0), q(0), q(1), q(-3), q(3)), Op::Difference); }},
    {"torus cut in half", [](const K& k) { return boolean(k.torus(O3, EZ, q(3), q(1)), k.box(q(0), q(-5), q(-2), q(5), q(5), q(2)), Op::Intersection); }},
  };
  for (const Named& sd : files) {
    add("STEP: written, read (healBrep at the reader's own tolerance)", std::string(sd.name), [sd](const K& k) { Res r; const LooseBrep b = readStep(writeStep(sd.mk(k)))[0]; r.solid(healBrep(b, readerTolerance(b))); return r; });
    add("STEP: written, read (solidsOfStep, tolerance 1e-6 of the size 1)", std::string(sd.name), [sd](const K& k) { Res r; for (const MixedSolid& m : solidsOfStep(writeStep(sd.mk(k)), 1e-6 * k.sd)) r.solid(m); return r; });
    add("STEP: the file's data of the size 1, scaled in doubles (healBrep)", std::string(sd.name), [sd](const K& k) { Res r; const LooseBrep b = scaledLoose(readStep(writeStep(sd.mk(K(0))))[0], k.sd); r.solid(healBrep(b, 1e-6 * k.sd)); return r; });
  }
  // ---------------------------------------------------------------- STEP files of another system (Rhino 8, samples/): their data at other sizes
  // (the tolerance: the reader's own rule, with the uncertainty the file states scaled like the file)
  for (const char* name : {"rhino_made2/box_filleted.step", "rhino_made4/box_diff_slanted_cyl.step", "rhino_made/box_minus_sphere.step", "rhino_made/plate_with_holes.step", "rhino_made6/box_all_rounded.step", "rhino_made/cylinder_cross.step", "rhino_made/cone.step", "nurbs_cylinder_minus_box.step",
                           "rhino_made2/extrusion.step", "rhino_made2/ellipsoid.step", "rhino_made/revolved.step", "vase.step", "rhino_made/torus.step", "rhino_made4/rev_turned.step", "rhino_made/loft.step",
                           "rhino_made3/box_under_wavy.step", "freeform_minus_box.step", "rhino_made2/rev_and_box.step", "rhino_made2/ellipsoid_diff_box.step", "rhino_made2/extrusion_diff_cyl.step", "rhino_made2/loft_and_box.step", "rhino_made3/cylinder_under_wavy.step", "rhino_made2/loft_diff_box.step", "rhino_made2/rev_diff_box.step", "rhino_made5/loft_or_rounded_box.step", "rhino_made4/loft_diff_tilted_box.step"}) {
    const std::string nm = name;
    add("STEP files written by Rhino (samples/), their data scaled", nm, [nm](const K& k) { Res r; const std::string text = sampleText(nm); if (text.empty()) throw BoolError("test", "the sample file " + nm + " was not found (run from the repository or from build/<dir>)");
      const LooseBrep b = scaledLoose(readStep(text)[0], k.sd); r.solid(readLoose(b, readerTolerance(b, stepUncertainty(text) * k.sd))); return r; });
  }
  // the same, the part then moved by a fixed length (the same at every size): the grids of the reader - of the plane
  // under an open free-form surface, of the box around a block - must not depend on where a small part lies. (With
  // the grid of 1/256 the first of these was refused at 2^-16: "does not have the file's edges".)
  struct Moved { const char* file; double t[3]; };
  for (const Moved& mv : {Moved{"rhino_made3/box_under_wavy.step", {0, 0, -0.001}}, Moved{"rhino_made3/box_under_wavy.step", {0.0017, -0.0017, 0.0007}}, Moved{"rhino_made3/cylinder_under_wavy.step", {0, 0, -0.001}}, Moved{"freeform_minus_box.step", {-0.0011, 0.0006, -0.001}}}) {
    const std::string nm = mv.file; const std::array<double, 3> t{mv.t[0], mv.t[1], mv.t[2]}; char by[96]; std::snprintf(by, sizeof by, ", moved by (%g, %g, %g)", t[0], t[1], t[2]);
    add("STEP files written by Rhino (samples/), their data scaled", nm + by, [nm, t](const K& k) { Res r; const std::string text = sampleText(nm); if (text.empty()) throw BoolError("test", "the sample file " + nm + " was not found");
      const LooseBrep b = movedLoose(scaledLoose(readStep(text)[0], k.sd), t.data()); r.solid(readLoose(b, readerTolerance(b, stepUncertainty(text) * k.sd))); return r; });
  }
}

int main(int argc, char**) {
  setvbuf(stdout, nullptr, _IOLBF, 0);
  buildCases();
  const char* only = std::getenv("TESTS_SCALE_ONLY");  // (a part of a group's or a case's name: that part alone)
  const bool verbose = std::getenv("TESTS_SCALE_VERBOSE") != nullptr || argc > 1;
  const std::vector<int> sizes = {-8, -12, -16, -20, 8, 16};
  struct Tally { int cases = 0, runs = 0, same = 0, seam = 0, refused = 0, wrong = 0, refusedAtOne = 0; std::map<std::string, int> why; };
  std::map<std::string, Tally> tally; std::vector<std::string> order;
  auto run = [](const Case& c, int e, Res& r, std::string& why) { try { r = c.run(K(e)); return true; } catch (const BoolError& x) { why = x.stage + ": " + x.what(); return false; } catch (const std::exception& x) { why = std::string("exception: ") + x.what(); return false; } };
  // (the text of a refusal without its numbers, for the count of the reasons)
  auto shortWhy = [](std::string w) { std::string o; bool num = false; for (char ch : w) { const bool d = (ch >= '0' && ch <= '9') || ((ch == '.' || ch == '-' || ch == 'e' || ch == '+') && num); if (d) { if (!num) o += '#'; num = true; } else { num = false; o += ch; } } return o.size() > 150 ? o.substr(0, 150) + "..." : o; };
  for (const Case& c : g_cases) {
    if (only && c.group.find(only) == std::string::npos && c.name.find(only) == std::string::npos) continue;
    if (!tally.count(c.group)) order.push_back(c.group);
    Tally& t = tally[c.group]; ++t.cases;
    // How far a volume may be from the cube of the factor times the volume at the size 1: 1e-9 of it (doubles) - and
    // 1e-5 of it where the entry rounds the surfaces within a tolerance (the readers, the offset: the tolerance is 1e-6
    // of the size here, and the simplest number within it is not the same number at every size). Areas: 1e-4 - the area
    // of a section bounded by a curve of degree 4 is the area of the polygon through the samples of the curve, and the
    // samples are not the same at every size (a torus cut by 3 x + 4 z = 5: 14.73015 at the size 1, 14.73066 at the
    // small sizes, 14.73039 at the large ones, the area itself 14.7327; the sections bounded by conics were within 1e-5 before this bound was widened).
    // The files of Rhino state an uncertainty of 0.001 for parts of the size 20 to 35, and the reader takes that as its
    // tolerance: a face may sit 0.001 off at one size and not at another, 3e-4 of the volume (the largest seen: 1.8e-4).
    const double bound = c.group.compare(0, 19, "STEP files written ") == 0 ? 3e-4 : (c.group.compare(0, 4, "STEP") == 0 || c.group.compare(0, 6, "offset") == 0 || c.group == "hollowed") ? 1e-5 : 1e-9;
    Res one; std::string whyOne; const bool okOne = run(c, 0, one, whyOne);
    if (!okOne) ++t.refusedAtOne;
    if (verbose) std::printf("  %s | %s: size 1: %s\n", c.group.c_str(), c.name.c_str(), okOne ? "solved" : whyOne.c_str());
    for (int e : sizes) {
      Res r; std::string why; const bool ok = run(c, e, r, why); ++t.runs; const double f = std::ldexp(1.0, e);
      std::string verdict;
      if (!ok) { verdict = "refused"; ++t.refused; ++t.why[shortWhy(why)]; }
      else if (!okOne) { verdict = "WRONG (a result where the size 1 refuses: " + whyOne + ")"; }
      else {
        bool vol = r.m.size() == one.m.size(), shape = r.shape == one.shape, fine = r.fine == one.fine; double worst = 0;
        for (size_t i = 0; vol && i < r.m.size(); ++i) { const double want = one.m[i].first * std::pow(f, one.m[i].second), off = std::fabs(r.m[i].first - want); worst = std::max(worst, (want != 0 ? off / std::fabs(want) : (off != 0 ? 1.0 : 0.0)) * (one.m[i].second == 2 ? bound / 1e-4 : 1.0)); }
        vol = vol && worst <= bound;
        if (vol && shape && fine && !r.open) { verdict = "same"; ++t.same; }
        else if (vol && shape && !r.open) { verdict = "seam"; ++t.seam; }
        else { char buf[160]; std::snprintf(buf, sizeof buf, "WRONG (volumes off by %.3g of the expected, counts %s, %s)", worst, shape ? "the same" : "different", r.open ? "not closed" : "closed"); verdict = buf; }
      }
      if (verdict.compare(0, 5, "WRONG") == 0) {
        ++t.wrong; std::printf("  %s | %s, at 2^%d: %s\n", c.group.c_str(), c.name.c_str(), e, verdict.c_str());
        if (ok && okOne) { std::printf("      size 1:"); for (const auto& x : one.m) std::printf(" %.12g", x.first); std::printf(" |"); for (long long n : one.shape) std::printf(" %lld", n); std::printf(" |"); for (long long n : one.fine) std::printf(" %lld", n);
          std::printf("\n      2^%d (measures divided by the factor):", e); for (const auto& x : r.m) std::printf(" %.12g", x.first / std::pow(f, x.second)); std::printf(" |"); for (long long n : r.shape) std::printf(" %lld", n); std::printf(" |"); for (long long n : r.fine) std::printf(" %lld", n); std::printf("\n"); }
      } else if (verbose) std::printf("      2^%d: %s%s\n", e, verdict.c_str(), ok ? "" : (" - " + why).c_str());
    }
  }
  std::printf("\n[the same position at the sizes 2^-8, 2^-12, 2^-16, 2^-20, 2^8, 2^16 against the size 1]\n");
  for (const std::string& g : order) { const Tally& t = tally[g];
    std::printf("  %-70s %3d positions (%d refused at the size 1), %4d runs: %4d same, %3d seam, %3d refused, %d WRONG\n", g.c_str(), t.cases, t.refusedAtOne, t.runs, t.same, t.seam, t.refused, t.wrong);
    for (const auto& w : t.why) std::printf("      refused %3d: %s\n", w.second, w.first.c_str());
    CHECK(t.wrong == 0);
    // (the entries that work on exact solids alone refuse at no size; the readers and the offset - which goes through
    // the reader - still refuse small crossing cylinders: the grid of 1/64 of the heights in step.hpp, DECISIONS 2026-12-08)
    if (!only && g.compare(0, 4, "STEP") != 0 && g.compare(0, 6, "offset") != 0 && g != "hollowed") CHECK(t.refused == 0); }
  std::printf("\n%d checks, %d failed\n", g_checks, g_fail);
  return g_fail ? 1 : 0;
}
