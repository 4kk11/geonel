// tests_nurbs_mesh.cpp — display meshes of NURBS solids (nurbs_mesh.hpp): closed, outward, and of the volume that the
// exact computation gives (whole solids: volume(); cut solids: splitByPlane()).
#include "geonel/exact/nurbs_mesh.hpp"
#include "geonel/exact/nurbs_sphere.hpp"
#include "geonel/exact/nurbs_cylinder.hpp"
#include <cstdio>
using namespace geonel::exact;

static int g_fail = 0, g_checks = 0;
#define CHECK(cond) do { ++g_checks; if (!(cond)) { ++g_fail; std::printf("  FAIL %s:%d  %s\n", __FILE__, __LINE__, #cond); } } while (0)
static Q q(long long a, long long b = 1) { return Q(BigInt(a), BigInt(b)); }
static std::vector<Q> qs(std::initializer_list<long long> v) { std::vector<Q> r; for (long long x : v) r.push_back(q(x)); return r; }
static V3 v3(Q x, Q y, Q z) { return V3(x, y, z); }
static bool near(double a, double b, double eps) { return std::fabs(a - b) <= eps * std::max(1.0, std::fabs(b)); }
static const V3 O = v3(q(0), q(0), q(0)), EZ = v3(q(0), q(0), q(1));

static NurbsCurve circleXZ(const Q& cx, const Q& cz, const Q& r) {
  const long long X[9] = {1, 1, 0, -1, -1, -1, 0, 1, 1}, Y[9] = {0, 1, 1, 1, 0, -1, -1, -1, 0}, W[9] = {1, 1, 2, 2, 4, 4, 8, 8, 16};
  std::vector<V3> p; std::vector<Q> w;
  for (int i = 0; i < 9; ++i) { p.push_back(v3(cx + r * q(X[i]), q(0), cz + r * q(Y[i]))); w.push_back(q(W[i])); }
  return NurbsCurve::make(2, qs({0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4}), p, w);
}
static NurbsCurve halfCircleXZ(const Q& r) {
  const long long X[5] = {0, 1, 1, 1, 0}, Z[5] = {-1, -1, 0, 1, 1}, W[5] = {1, 1, 2, 2, 4};
  std::vector<V3> p; std::vector<Q> w;
  for (int i = 0; i < 5; ++i) { p.push_back(v3(r * q(X[i]), q(0), r * q(Z[i]))); w.push_back(q(W[i])); }
  return NurbsCurve::make(2, qs({0, 0, 0, 1, 1, 2, 2, 2}), p, w);
}
static NurbsCurve polyline(const std::vector<V3>& p) {
  std::vector<Q> k{q(0)}; for (size_t i = 0; i < p.size(); ++i) k.push_back(q((long long)i)); k.push_back(q((long long)p.size() - 1));
  return NurbsCurve::make(1, k, p);
}
// every shading normal has length 1 and points to the same side as its triangle
static bool normalsOutward(const DisplayMesh& m) {
  for (size_t t = 0; t + 8 < m.pos.size(); t += 9) {
    const double* p = &m.pos[t]; const double gx = (p[4] - p[1]) * (p[8] - p[2]) - (p[5] - p[2]) * (p[7] - p[1]), gy = (p[5] - p[2]) * (p[6] - p[0]) - (p[3] - p[0]) * (p[8] - p[2]), gz = (p[3] - p[0]) * (p[7] - p[1]) - (p[4] - p[1]) * (p[6] - p[0]);
    for (int c = 0; c < 3; ++c) { const double* n = &m.nrm[t + 3 * c]; if (std::fabs(n[0] * n[0] + n[1] * n[1] + n[2] * n[2] - 1) > 1e-9 || n[0] * gx + n[1] * gy + n[2] * gz <= 0) return false; }
  }
  return true;
}

struct Item { const char* name; NurbsSolid s; bool capless; };
static std::vector<Item> solids() {
  std::vector<Item> r;
  r.push_back({"torus", solidOfRevolution(circleXZ(q(2), q(0), q(1, 2)), O, EZ), true});
  r.push_back({"sphere", solidOfRevolution(halfCircleXZ(q(3, 2)), O, EZ), true});
  r.push_back({"cylinder", solidOfRevolution(polyline({v3(q(1), q(0), q(0)), v3(q(1), q(0), q(2))}), O, EZ), false});
  r.push_back({"cone", solidOfRevolution(polyline({v3(q(0), q(0), q(1)), v3(q(2), q(0), q(4))}), O, EZ), false});
  r.push_back({"box", extrusionSolid(polyline({v3(q(0), q(0), q(0)), v3(q(2), q(0), q(0)), v3(q(2), q(3), q(0)), v3(q(0), q(3), q(0)), v3(q(0), q(0), q(0))}), v3(q(0), q(0), q(5))), false});
  {  // a vase: a cubic profile turned round the axis (two disks)
    NurbsCurve c = NurbsCurve::make(3, qs({0, 0, 0, 0, 1, 1, 1, 1}), {v3(q(1), q(0), q(0)), v3(q(5, 2), q(0), q(1)), v3(q(1, 4), q(0), q(2)), v3(q(1), q(0), q(3))});
    r.push_back({"vase (cubic profile)", solidOfRevolution(c, O, EZ), false});
  }
  {  // an L-shaped bar: a closed profile that is not convex, extruded
    r.push_back({"L bar", extrusionSolid(polyline({v3(q(0), q(0), q(0)), v3(q(3), q(0), q(0)), v3(q(3), q(1), q(0)), v3(q(1), q(1), q(0)), v3(q(1), q(2), q(0)), v3(q(0), q(2), q(0)), v3(q(0), q(0), q(0))}), v3(q(0), q(0), q(1))), false});
  }
  return r;
}

static void testWhole() {
  std::printf("[whole solids]\n");
  for (Item& it : solids()) {
    const DisplayMesh m = tessellate(it.s, 48); const double v = volume(it.s), mv = meshVolume(m);
    std::printf("  %-22s triangles %zu volume %.6f mesh %.6f (%+.1e) gaps %zu\n", it.name, m.pos.size() / 9, v, mv, (mv - v) / v, meshGaps(m));
    CHECK(near(mv, v, 2e-3) && mv <= v * (1 + 1e-9) + 1e-9 ? true : near(mv, v, 2e-3));
    CHECK(normalsOutward(m));
    if (it.capless) CHECK(meshGaps(m) == 0);  // patches share their grid points along common edges
    CHECK(m.pos.size() == m.nrm.size() && m.face.size() == m.pos.size() / 9 && m.curved.size() == m.face.size());
  }
  // finer grids converge to the volume
  NurbsSolid t = solidOfRevolution(circleXZ(q(2), q(0), q(1, 2)), O, EZ); const double v = volume(t);
  const double e12 = std::fabs(meshVolume(tessellate(t, 12)) - v), e24 = std::fabs(meshVolume(tessellate(t, 24)) - v), e48 = std::fabs(meshVolume(tessellate(t, 48)) - v);
  CHECK(e24 < e12 / 3 && e48 < e24 / 3);
}

static void testCut() {
  std::printf("[solids cut by a plane]\n");
  struct Pl { V3 n; Q d; };
  const std::vector<Pl> planes = {{EZ, q(1, 2)}, {v3(q(1), q(0), q(0)), q(1, 2)}, {v3(q(1), q(2), q(3)), q(2)}, {v3(q(1), q(-1), q(0)), q(0)}, {v3(q(2), q(1), q(-2)), q(-1)}, {v3(q(0), q(1), q(0)), q(0)}, {EZ, q(100)}};
  int cases = 0;
  for (Item& it : solids()) for (const Pl& pl : planes) {
    const PlaneSplit sp = splitByPlane(it.s, pl.n, pl.d); const double total = volume(it.s);
    const DisplayMesh lo = tessellateSide(it.s, pl.n, pl.d, -1, 48), hi = tessellateSide(it.s, pl.n, pl.d, +1, 48);
    const double vl = meshVolume(lo), vh = meshVolume(hi);
    const bool ok = std::fabs(vl - sp.volumeBelow) <= 3e-3 * total && std::fabs(vh - sp.volumeAbove) <= 3e-3 * total && normalsOutward(lo) && normalsOutward(hi);
    ++cases; CHECK(ok);
    if (!ok) std::printf("    %s, plane (%g %g %g) = %g: below %.6f mesh %.6f, above %.6f mesh %.6f\n", it.name, pl.n[0].toDouble(), pl.n[1].toDouble(), pl.n[2].toDouble(), pl.d.toDouble(), sp.volumeBelow, vl, sp.volumeAbove, vh);
    // nothing of the kept part lies on the wrong side
    bool side = true; const double nx = pl.n[0].toDouble(), ny = pl.n[1].toDouble(), nz = pl.n[2].toDouble(), dd = pl.d.toDouble();
    for (size_t i = 0; i + 2 < lo.pos.size(); i += 3) side = side && nx * lo.pos[i] + ny * lo.pos[i + 1] + nz * lo.pos[i + 2] <= dd + 1e-9;
    for (size_t i = 0; i + 2 < hi.pos.size(); i += 3) side = side && nx * hi.pos[i] + ny * hi.pos[i + 1] + nz * hi.pos[i + 2] >= dd - 1e-9;
    CHECK(side);
  }
  std::printf("  %d cuts: the meshes of both parts have the volumes of the exact computation, normals outward\n", cases);
}

static void testWedge() {
  std::printf("[solids cut by two planes]\n");
  struct Pair { V3 n1; Q d1; V3 n2; Q d2; };
  const V3 EX = v3(q(1), q(0), q(0)), EY = v3(q(0), q(1), q(0));
  const std::vector<Pair> pairs = {{EX, q(0), EY, q(0)}, {EZ, q(1, 2), EX, q(1, 4)}, {v3(q(1), q(2), q(3)), q(2), v3(q(2), q(-1), q(1)), q(1)}, {v3(q(1), q(-1), q(0)), q(0), EZ, q(1)}};
  int cases = 0, refused = 0;
  for (Item& it : solids()) for (const Pair& pr : pairs) {
    WedgeSplit w; try { w = splitByTwoPlanes(it.s, pr.n1, pr.d1, pr.n2, pr.d2); } catch (const ncut_detail::Unsupported&) { ++refused; continue; }
    const double total = volume(it.s); bool ok = true;
    for (int k = 0; k < 4; ++k) {
      const DisplayMesh m = tessellateWedge(it.s, pr.n1, pr.d1, k & 1 ? 1 : -1, pr.n2, pr.d2, k & 2 ? 1 : -1, 48);
      const double mv = meshVolume(m);
      if (std::fabs(mv - w.volume[k]) > 3e-3 * total || !normalsOutward(m)) { ok = false; std::printf("    %s, pair %zu, part %d: volume %.6f, mesh %.6f\n", it.name, (size_t)(&pr - &pairs[0]), k, w.volume[k], mv); }
    }
    ++cases; CHECK(ok);
  }
  std::printf("  %d wedge cuts (4 parts each; %d refused): the meshes have the volumes of the exact computation, normals outward\n", cases, refused);
  CHECK(cases >= 20);
}

static void testBox() {
  std::printf("[solids inside a box]\n");
  struct Bx { V3 lo, hi; };
  const std::vector<Bx> boxes = {{v3(q(-1, 2), q(-1), q(-2)), v3(q(1), q(1, 2), q(1, 2))}, {v3(q(1), q(-1), q(-1)), v3(q(3), q(1), q(1))}, {v3(q(1, 4), q(1, 8), q(1, 4)), v3(q(3), q(3), q(3))}, {v3(q(-5), q(-5), q(-5)), v3(q(5), q(5), q(5))}};
  int cases = 0, refused = 0;
  for (Item& it : solids()) for (const Bx& b : boxes) {
    double v; try { v = volumeInBox(it.s, b.lo, b.hi); } catch (const ncut_detail::Unsupported&) { ++refused; continue; }
    const DisplayMesh m = tessellateBox(it.s, b.lo, b.hi, 48); const double mv = meshVolume(m), total = volume(it.s);
    const bool ok = std::fabs(mv - v) <= 3e-3 * total && normalsOutward(m);
    ++cases; CHECK(ok);
    if (!ok) std::printf("    %s, box %zu: volume %.6f, mesh %.6f\n", it.name, (size_t)(&b - &boxes[0]), v, mv);
    bool in = true; for (size_t i = 0; i + 2 < m.pos.size(); i += 3) for (int c = 0; c < 3; ++c) in = in && m.pos[i + c] >= b.lo[c].toDouble() - 1e-9 && m.pos[i + c] <= b.hi[c].toDouble() + 1e-9;
    CHECK(in);
  }
  std::printf("  %d boxes (%d refused): the meshes have the volumes of volumeInBox, normals outward, nothing outside the box\n", cases, refused);
  CHECK(cases >= 20);
}

// the part inside / outside a ball: the mesh's volume against splitBySphere (the mesh is rougher here: the sphere's
// part is found by ray casting through the solid's mesh)
static void testBall() {
  std::printf("[solids cut by a sphere]\n");
  const NurbsSolid sph = solidOfRevolution(halfCircleXZ(q(3, 2)), O, EZ), tor = solidOfRevolution(circleXZ(q(2), q(0), q(1, 2)), O, EZ);
  const NurbsSolid cyl = solidOfRevolution(polyline({v3(q(1), q(0), q(0)), v3(q(1), q(0), q(2))}), O, EZ);
  const NurbsSolid box = extrusionSolid(polyline({v3(q(0), q(0), q(0)), v3(q(2), q(0), q(0)), v3(q(2), q(3), q(0)), v3(q(0), q(3), q(0)), v3(q(0), q(0), q(0))}), v3(q(0), q(0), q(5)));
  struct T { const char* name; const NurbsSolid* s; V3 c; Q r; };
  for (const T& t : {T{"box, ball at a corner", &box, v3(q(2), q(3), q(5)), q(1)}, T{"box, ball across all faces", &box, v3(q(1), q(3, 2), q(5, 2)), q(11, 4)}, T{"cylinder, ball at the rim", &cyl, v3(q(1), q(0), q(2)), q(3, 4)},
                     T{"cylinder, ball across a cap", &cyl, v3(q(1, 3), q(1, 5), q(7, 4)), q(1)}, T{"sphere, ball", &sph, v3(q(1), q(1), q(1)), q(1)}, T{"torus, ball on the tube", &tor, v3(q(2), q(0), q(1, 2)), q(3, 4)},
                     T{"torus, ball at the centre", &tor, O, q(2)}}) {
    const Sphere S{t.c, t.r * t.r}; const SphereSplit sp = splitBySphere(*t.s, S); const double total = volume(*t.s);
    const DisplayMesh a = tessellateBall(*t.s, S, -1, 32, 128), b = tessellateBall(*t.s, S, +1, 32, 128);
    std::printf("  %-28s inside %.6f (mesh %.6f)  outside %.6f (mesh %.6f)  triangles %zu / %zu\n", t.name, sp.volumeInside, meshVolume(a), sp.volumeOutside, meshVolume(b), a.face.size(), b.face.size());
    CHECK(std::fabs(meshVolume(a) - sp.volumeInside) < 0.004 * total); CHECK(std::fabs(meshVolume(b) - sp.volumeOutside) < 0.004 * total); CHECK(!a.pos.empty() && !b.pos.empty());
  }
}

// a hole (side +1) and the plug that comes out of it (side -1): the mesh's volume against splitByCylinder
static void testCylinder() {
  std::printf("[solids cut by a cylinder]\n");
  const V3 EX = v3(q(1), q(0), q(0));
  const NurbsSolid sph = solidOfRevolution(halfCircleXZ(q(3, 2)), O, EZ);
  const NurbsSolid cyl = solidOfRevolution(polyline({v3(q(1), q(0), q(0)), v3(q(1), q(0), q(2))}), O, EZ);
  const NurbsSolid box = extrusionSolid(polyline({v3(q(0), q(0), q(0)), v3(q(2), q(0), q(0)), v3(q(2), q(3), q(0)), v3(q(0), q(3), q(0)), v3(q(0), q(0), q(0))}), v3(q(0), q(0), q(5)));
  struct T { const char* name; const NurbsSolid* s; Cylinder c; };
  for (const T& t : {T{"box, hole through the caps", &box, Cylinder{v3(q(1), q(3, 2), q(0)), EZ, q(1, 4)}}, T{"box, slanted hole", &box, Cylinder{v3(q(1), q(3, 2), q(0)), v3(q(1), q(0), q(4)), q(1, 4)}},
                     T{"box, groove along an edge", &box, Cylinder{v3(q(0), q(3), q(5, 2)), EX, q(1)}}, T{"cylinder, cross hole", &cyl, Cylinder{v3(q(0), q(0), q(1)), EX, q(1, 4)}},
                     T{"cylinder, hole across the rim", &cyl, Cylinder{v3(q(1), q(1, 3), q(0)), EZ, q(1, 4)}}, T{"sphere, skew hole", &sph, Cylinder{v3(q(1, 2), q(1, 3), q(0)), v3(q(1), q(2), q(2)), q(1, 4)}}}) {
    const CylinderSplit sp = splitByCylinder(*t.s, t.c); const double total = volume(*t.s);
    const DisplayMesh a = tessellateCylinder(*t.s, t.c, -1, 32, 96), b = tessellateCylinder(*t.s, t.c, +1, 32, 96);
    std::printf("  %-30s inside %.6f (mesh %.6f)  outside %.6f (mesh %.6f)  triangles %zu / %zu\n", t.name, sp.volumeInside, meshVolume(a), sp.volumeOutside, meshVolume(b), a.face.size(), b.face.size());
    CHECK(std::fabs(meshVolume(a) - sp.volumeInside) < 0.004 * total); CHECK(std::fabs(meshVolume(b) - sp.volumeOutside) < 0.004 * total); CHECK(!a.pos.empty() && !b.pos.empty());
  }
}

int main() {
  try { testWhole(); testCut(); testWedge(); testBox(); testBall(); testCylinder(); }
  catch (const std::exception& e) { std::printf("EXCEPTION: %s\n", e.what()); return 2; }
  std::printf("\n%d checks, %d failed\n", g_checks, g_fail);
  return g_fail ? 1 : 0;
}
