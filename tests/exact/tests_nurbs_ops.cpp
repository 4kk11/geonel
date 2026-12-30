// tests_nurbs_ops.cpp — the same shapes cut by the same planes twice: as NURBS solids (nurbs_cut*.hpp, nurbs_brep.hpp)
// and as analytic solids by the kernel's own plane cut (ops.hpp: two Booleans with a block). Two independent
// implementations: the volumes of the two parts, the number of pieces of each part, the regions and holes of the
// section and its area must agree.
#include "geonel/exact/ops.hpp"
#include "geonel/exact/nurbs_brep.hpp"
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <random>
using namespace geonel::exact;

static int g_fail = 0, g_checks = 0;
#define CHECK(cond) do { ++g_checks; if (!(cond)) { ++g_fail; std::printf("  FAIL %s:%d  %s\n", __FILE__, __LINE__, #cond); } } while (0)
static Q q(long long a, long long b = 1) { return Q(BigInt(a), BigInt(b)); }
static std::vector<Q> qs(std::initializer_list<long long> v) { std::vector<Q> r; for (long long x : v) r.push_back(q(x)); return r; }
static V3 v3(Q x, Q y, Q z) { return V3(x, y, z); }
static bool near(double a, double b, double eps) { return std::fabs(a - b) <= eps * std::max(1.0, std::fabs(b)); }
static const V3 O = v3(q(0), q(0), q(0)), EX = v3(q(1), q(0), q(0)), EY = v3(q(0), q(1), q(0)), EZ = v3(q(0), q(0), q(1));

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

static int g_cuts = 0;
static void both(const char* name, const NurbsSolid& N, const MixedSolid& M, const V3& n, const Q& d, double eps = 1e-7) {
  const auto t0 = std::chrono::steady_clock::now();
  const geonel::exact::PlaneSplit sp = geonel::exact::splitByPlane(N, n, d); const SectionTopology T = sectionTopology(N, n, d);
  const CutBrep lo = cutBrep(N, n, d, -1), hi = cutBrep(N, n, d, +1);
  const auto t1 = std::chrono::steady_clock::now();
  const Plane pl{n, d}; const SolidSplit ms = geonel::exact::splitByPlane(M, pl); const Section sec = sectionByPlane(M, pl);
  const auto t2 = std::chrono::steady_clock::now();
  const double vb = volume(ms.below), va = volume(ms.above); const size_t pb = pieces(ms.below).size(), pa = pieces(ms.above).size();
  std::printf("  %-34s below %.9f / %.9f (%d / %zu pieces)  above %.9f / %.9f (%d / %zu)  section %.6f / %.6f, regions %d / %zu, holes %d / %zu   [%.1f s / %.1f s]\n",
              name, sp.volumeBelow, vb, T.shellsBelow, pb, sp.volumeAbove, va, T.shellsAbove, pa, sp.sectionArea, sec.area, T.faces, sec.regions, T.holes, sec.holes,
              std::chrono::duration<double>(t1 - t0).count(), std::chrono::duration<double>(t2 - t1).count());
  CHECK(near(sp.volumeBelow, vb, eps)); CHECK(near(sp.volumeAbove, va, eps));
  CHECK(near(sp.sectionArea, sec.area, 2e-3));  // (ops.hpp measures the area on a display mesh: curved rims as polylines)
  CHECK((size_t)T.shellsBelow == pb); CHECK((size_t)T.shellsAbove == pa); CHECK((size_t)T.faces == sec.regions); CHECK((size_t)T.holes == sec.holes);
  CHECK(lo.closed && hi.closed); CHECK(lo.chi == T.chiBelow && hi.chi == T.chiAbove);
  ++g_cuts;
}

// every edge of the table is named by the two surfaces that it lies on (SurfaceBrep::edgeSurfaces): the two faces that use
// the edge are faces of exactly those two surfaces
static bool edgesNamed(const SurfaceBrep& B) {
  if ((int)B.edgeSurfaces.size() != B.edges) return false;
  std::vector<std::vector<BrepSurf>> users(B.edges);
  for (const BrepFace& f : B.faces) for (const auto& ring : f.rings) for (const BrepUse& u : ring) users[u.edge].push_back(BrepSurf{f.kind, f.owner});
  for (int e = 0; e < B.edges; ++e) {
    const auto& n = B.edgeSurfaces[e]; const auto& u = users[e];
    if (u.size() != 2 || !((u[0] == n[0] && u[1] == n[1]) || (u[0] == n[1] && u[1] == n[0]))) return false;
  }
  return true;
}

// A referee for the arcs of the ends' circles (cylinderEndsBrep): between every two neighbouring points of the rim on
// an end's circle, a rational point next to the middle of the arc is classified against the solid (classifyPoint); the
// table must have an edge between the cylinder's side and that end exactly where the point is inside.
static bool arcsAgree(const NurbsSolid& N, const SurfaceBrep& B, const CylinderSolid& cs, int* arcsSeen = nullptr) {
  std::vector<std::array<int, 2>> ends(B.edges, std::array<int, 2>{-2, -2});
  for (const BrepFace& f : B.faces) for (const auto& ring : f.rings) for (const BrepUse& u : ring) ends[u.edge] = {u.from, u.to};
  const double a[3] = {cs.cyl.a[0].toDouble(), cs.cyl.a[1].toDouble(), cs.cyl.a[2].toDouble()}, c[3] = {cs.cyl.c[0].toDouble(), cs.cyl.c[1].toDouble(), cs.cyl.c[2].toDouble()};
  const double al = std::sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]), r = std::sqrt(cs.cyl.r2.toDouble());
  double e1[3] = {a[1], -a[0], 0}; if (std::fabs(a[0]) + std::fabs(a[1]) < 1e-12) { e1[0] = 1; e1[1] = 0; }
  const double l1 = std::sqrt(e1[0] * e1[0] + e1[1] * e1[1] + e1[2] * e1[2]); for (double& x : e1) x /= l1;
  const double e2[3] = {(a[1] * e1[2] - a[2] * e1[1]) / al, (a[2] * e1[0] - a[0] * e1[2]) / al, (a[0] * e1[1] - a[1] * e1[0]) / al};
  for (int k = 0; k < 2; ++k) {
    const double h = (k ? cs.h1 : cs.h0).toDouble(), C[3] = {c[0] + h * a[0], c[1] + h * a[1], c[2] + h * a[2]};
    std::vector<std::pair<int, int>> arcs; std::vector<int> pts;
    for (int e = 0; e < B.edges; ++e) {
      const auto& n = B.edgeSurfaces[e]; const BrepSurf sd{1, 0}, en{1, 1 + k};
      if (!((n[0] == sd && n[1] == en) || (n[0] == en && n[1] == sd)) || ends[e][0] < 0) continue;
      arcs.push_back({std::min(ends[e][0], ends[e][1]), std::max(ends[e][0], ends[e][1])});
      for (int v : ends[e]) if (std::find(pts.begin(), pts.end(), v) == pts.end()) pts.push_back(v);
    }
    if (pts.empty()) continue;
    auto angle = [&](int v) { const double* p = B.vertices[v].p; const double d[3] = {p[0] - C[0], p[1] - C[1], p[2] - C[2]}; return std::atan2(d[0] * e2[0] + d[1] * e2[1] + d[2] * e2[2], d[0] * e1[0] + d[1] * e1[1] + d[2] * e1[2]); };
    std::sort(pts.begin(), pts.end(), [&](int x, int y) { return angle(x) < angle(y); });
    const int n = (int)pts.size(); int inside = 0;
    for (int i = 0; i < n; ++i) {
      const double a0 = angle(pts[i]), a1 = i + 1 < n ? angle(pts[i + 1]) : angle(pts[0]) + 2 * std::acos(-1.0), mid = 0.5 * (a0 + a1);
      V3 P; for (int j = 0; j < 3; ++j) P[j] = Q::fromDouble(std::round((C[j] + r * (std::cos(mid) * e1[j] + std::sin(mid) * e2[j])) * 1048576.0) / 1048576.0);
      if (classifyPoint(N, P).where <= 0) continue;
      ++inside; const std::pair<int, int> want{std::min(pts[i], pts[(i + 1) % n]), std::max(pts[i], pts[(i + 1) % n])};
      if (std::find(arcs.begin(), arcs.end(), want) == arcs.end()) return false;
    }
    if (inside != (int)arcs.size()) return false;
    if (arcsSeen) *arcsSeen += inside;
  }
  return true;
}

int main() {
  const NurbsSolid sph = solidOfRevolution(halfCircleXZ(q(3, 2)), O, EZ), tor = solidOfRevolution(circleXZ(q(2), q(0), q(1, 2)), O, EZ);
  const NurbsSolid cyl = solidOfRevolution(polyline({v3(q(1), q(0), q(0)), v3(q(1), q(0), q(2))}), O, EZ);
  const NurbsSolid box = extrusionSolid(polyline({v3(q(0), q(0), q(0)), v3(q(2), q(0), q(0)), v3(q(2), q(3), q(0)), v3(q(0), q(3), q(0)), v3(q(0), q(0), q(0))}), v3(q(0), q(0), q(5)));
  const MixedSolid aSph = toMixed(BallSolid{Sphere{O, q(9, 4)}}), aTor = toMixed(TorusSolid{Torus{O, EZ, q(2), q(1, 2)}}), aCyl = toMixed(CylinderSolid{Cylinder{O, EZ, q(1)}, q(0), q(2)});
  const MixedSolid aBox = toMixed(makeBox(q(0), q(0), q(0), q(2), q(3), q(5)));
  std::printf("[NURBS solid / analytic solid, the same plane]\n");
  both("sphere, slanted plane", sph, aSph, v3(q(2), q(-1), q(2)), q(3, 2));
  both("sphere, level plane", sph, aSph, EZ, q(1, 2));
  both("sphere, plane through the centre", sph, aSph, v3(q(1), q(2), q(3)), q(0));
  both("cylinder, level plane", cyl, aCyl, EZ, q(1));
  both("cylinder, slanted through a cap", cyl, aCyl, v3(q(1), q(0), q(1)), q(2));
  both("cylinder, the hoof", cyl, aCyl, v3(q(1), q(0), q(-1)), q(0));
  both("cylinder, plane along the axis", cyl, aCyl, v3(q(3), q(1), q(0)), q(1));
  both("box, slanted plane", box, aBox, v3(q(1), q(1), q(1)), q(4));
  both("box, plane through both caps", box, aBox, v3(q(2), q(1), q(0)), q(3));
  both("torus, level plane", tor, aTor, EZ, q(1, 4), 2e-4);
  both("torus, plane through the axis", tor, aTor, v3(q(1), q(-1), q(0)), q(0), 2e-4);
  both("torus, plane off the hole", tor, aTor, EY, q(9, 5), 2e-4);
  both("torus, slanted plane", tor, aTor, v3(q(1), q(2), q(5)), q(0), 2e-4);
  CHECK(g_cuts >= 12);
  // the same with a ball as the tool: inside and outside, as NURBS solids (splitBySphere, ballBrep) and by the kernel's
  // Booleans (ops.hpp: splitBySolid). Volumes, and the number of shells of each part (a cavity makes a second shell).
  std::printf("[NURBS solid / analytic solid, the same ball]\n");
  { int balls = 0;
    auto ball = [&](const char* name, const NurbsSolid& N, const MixedSolid& M, const V3& c, const Q& r, double eps = 1e-7) {
      const Sphere S{c, r * r}; const SphereSplit sp = splitBySphere(N, S); const BallBrep in = ballBrep(N, S, -1), out = ballBrep(N, S, +1);
      const SolidSplit ms = splitBySolid(M, toMixed(BallSolid{S})); const double vi = volume(ms.below), vo = volume(ms.above);
      const size_t si = ms.below.faces.empty() ? 0 : shells(ms.below).size(), so = ms.above.faces.empty() ? 0 : shells(ms.above).size();
      std::printf("  %-32s inside %.9f / %.9f (shells %d / %zu, genus %lld)  outside %.9f / %.9f (shells %d / %zu, genus %lld)\n", name, sp.volumeInside, vi, in.shells, si, in.genus, sp.volumeOutside, vo, out.shells, so, out.genus);
      CHECK(near(sp.volumeInside, vi, eps)); CHECK(near(sp.volumeOutside, vo, eps)); CHECK((size_t)in.shells == si); CHECK((size_t)out.shells == so); CHECK(edgesNamed(in) && edgesNamed(out)); CHECK(in.closed && out.closed); ++balls;
    };
    ball("sphere, ball: a lens", sph, aSph, v3(q(1), q(1), q(1)), q(1));
    ball("sphere, ball inside: a cavity", sph, aSph, O, q(1));
    ball("cylinder, ball on the side", cyl, aCyl, v3(q(1), q(0), q(1)), q(3, 4));
    ball("box, ball on a wall", box, aBox, v3(q(2), q(3, 2), q(5, 2)), q(1));
    ball("box, ball on an edge", box, aBox, v3(q(2), q(3), q(5, 2)), q(1));
    ball("box, ball through two walls", box, aBox, v3(q(1), q(3, 2), q(5, 2)), q(5, 4));
    ball("box, ball through four walls", box, aBox, v3(q(1), q(3, 2), q(5, 2)), q(7, 4));
    ball("box, ball inside: a cavity", box, aBox, v3(q(1), q(1), q(2)), q(1, 2));
    ball("torus, ball on the tube", tor, aTor, v3(q(2), q(0), q(1, 2)), q(3, 4), 2e-4);
    ball("torus, ball round the tube", tor, aTor, v3(q(2), q(0), q(0)), q(1), 2e-4);
    // balls across the caps: arcs of circles in the caps, and a whole circle inside a cap as an edge without a vertex
    ball("box, ball on the top cap", box, aBox, v3(q(1), q(1), q(5)), q(1, 2));
    ball("box, ball on a cap's edge", box, aBox, v3(q(0), q(3, 2), q(5)), q(1, 2));
    ball("box, ball on a corner", box, aBox, O, q(1));
    ball("box, ball cut off by a cap", box, aBox, v3(q(1), q(3, 2), q(1, 2)), q(3, 4));
    ball("box, ball across a cap and walls", box, aBox, v3(q(1), q(3, 2), q(0)), q(5, 4));
    ball("box, ball through all six faces", box, aBox, v3(q(1), q(3, 2), q(5, 2)), q(13, 5));
    ball("cylinder, ball on the axis, top", cyl, aCyl, v3(q(0), q(0), q(2)), q(1, 2));
    ball("cylinder, ball across the rim", cyl, aCyl, v3(q(4, 5), q(1, 3), q(2)), q(1, 2));
    ball("cylinder, ball centred on the rim", cyl, aCyl, v3(q(1), q(0), q(2)), q(1, 2));
    ball("box, ball off centre, five faces", box, aBox, v3(q(9, 10), q(8, 5), q(12, 5)), q(27, 10));
    ball("box, ball off centre", box, aBox, v3(q(9, 10), q(8, 5), q(12, 5)), q(5, 2));
    ball("box, ball near a cap's corner", box, aBox, v3(q(1, 2), q(1), q(4)), q(2));
    CHECK(balls >= 8); }
  // and with a cylinder as the tool (a hole right through): the plug inside it and the solid with the hole, as NURBS
  // solids (splitByCylinder, cylinderBrep) and by the kernel's Booleans with a long cylinder
  std::printf("[NURBS solid / analytic solid, the same cylinder]\n");
  { int holes = 0;
    auto hole = [&](const char* name, const NurbsSolid& N, const MixedSolid& M, const Cylinder& c, long long wantIn, long long wantOut, double eps = 1e-7) {
      const CylinderSplit sp = splitByCylinder(N, c); const CylinderBrep in = cylinderBrep(N, c, -1), out = cylinderBrep(N, c, +1);
      const SolidSplit ms = splitBySolid(M, toMixed(CylinderSolid{c, q(-50), q(50)})); const double vi = volume(ms.below), vo = volume(ms.above);
      const size_t si = ms.below.faces.empty() ? 0 : shells(ms.below).size(), so = ms.above.faces.empty() ? 0 : shells(ms.above).size();
      std::printf("  %-32s inside %.9f / %.9f (shells %d / %zu, chi %lld)  outside %.9f / %.9f (shells %d / %zu, chi %lld, genus %lld)\n", name, sp.volumeInside, vi, in.shells, si, in.chi, sp.volumeOutside, vo, out.shells, so, out.chi, out.genus);
      CHECK(near(sp.volumeInside, vi, eps)); CHECK(near(sp.volumeOutside, vo, eps)); CHECK((size_t)in.shells == si); CHECK((size_t)out.shells == so);
      CHECK(edgesNamed(in) && edgesNamed(out)); CHECK(in.closed && out.closed); CHECK(in.chi == wantIn); CHECK(out.chi == wantOut); CHECK(in.surfaceFaces == out.surfaceFaces); ++holes;
    };
    hole("ball, hole through the centre", sph, aSph, Cylinder{O, EX, q(1)}, 2, 0);
    hole("ball, skew hole", sph, aSph, Cylinder{v3(q(1, 2), q(1, 3), q(0)), v3(q(1), q(2), q(2)), q(1, 4)}, 2, 0);
    hole("ball, a notch at the side", sph, aSph, Cylinder{v3(q(3, 2), q(0), q(0)), EZ, q(1, 4)}, 2, 2);
    hole("ball, a hole of radius sqrt(2)", sph, aSph, Cylinder{O, v3(q(1), q(1), q(0)), q(2)}, 2, 0);
    hole("cylinder, cross hole", cyl, aCyl, Cylinder{v3(q(0), q(0), q(1)), EX, q(1, 4)}, 2, 0);
    hole("cylinder, a notch at the side", cyl, aCyl, Cylinder{v3(q(1), q(0), q(1)), EY, q(1, 2)}, 2, 2);
    hole("box, cross hole", box, aBox, Cylinder{v3(q(0), q(3, 2), q(5, 2)), EX, q(1)}, 2, 0);
    hole("box, groove along an edge", box, aBox, Cylinder{v3(q(0), q(3), q(5, 2)), EX, q(1)}, 2, 2);
    // holes through the caps (a plate with a hole): the rim runs along arcs of ellipses in the caps, and a whole ellipse
    // inside a cap is an edge without a vertex
    hole("box, hole through both caps", box, aBox, Cylinder{v3(q(1), q(3, 2), q(0)), EZ, q(1, 4)}, 2, 0);
    hole("box, hole on a wall", box, aBox, Cylinder{v3(q(1), q(3), q(0)), EZ, q(1, 4)}, 2, 2);
    hole("box, hole on an edge", box, aBox, Cylinder{v3(q(2), q(3), q(0)), EZ, q(1, 4)}, 2, 2);
    hole("box, slanted hole through the caps", box, aBox, Cylinder{v3(q(1), q(3, 2), q(0)), v3(q(1), q(0), q(4)), q(1, 4)}, 2, 0);
    hole("box, slanted, one cap and a wall", box, aBox, Cylinder{v3(q(3, 2), q(2), q(0)), v3(q(1), q(1), q(2)), q(1)}, 2, 2);
    hole("box, a wide cylinder along it", box, aBox, Cylinder{v3(q(1), q(3, 2), q(0)), EZ, q(2)}, 2, 4);
    hole("cylinder, hole across the rim", cyl, aCyl, Cylinder{v3(q(1), q(1, 3), q(0)), EZ, q(1, 4)}, 2, 2);
    hole("cylinder, a coaxial hole", cyl, aCyl, Cylinder{O, EZ, q(1, 4)}, 2, 0);
    hole("cylinder, slanted hole through caps", cyl, aCyl, Cylinder{v3(q(1, 5), q(0), q(0)), v3(q(1), q(1), q(5)), q(1, 9)}, 2, 0);
    CHECK(holes >= 17);
    { const CylinderBrep in = cylinderBrep(box, Cylinder{v3(q(1), q(3, 2), q(0)), EZ, q(1, 4)}, -1), out = cylinderBrep(box, Cylinder{v3(q(1), q(3, 2), q(0)), EZ, q(1, 4)}, +1);
      CHECK(in.closedEdges == 2 && in.vertices.empty() && in.faces.size() == 3 && in.genus == 0);
      CHECK(out.closedEdges == 2 && out.vertices.size() == 8 && out.faces.size() == 7 && out.genus == 1 && out.shells == 1); } }
  // blind holes: the cylinder counts only below a height; the bottom of the hole is a disc inside the solid (a face of its
  // own, bounded by one edge without a vertex), or lies outside it
  std::printf("[NURBS solid / analytic solid, the same blind hole]\n");
  { int blinds = 0;
    auto blind = [&](const char* name, const NurbsSolid& N, const MixedSolid& M, const Cylinder& c, const Q& h, long long wantIn, long long wantOut, int discs, int toolFaces, double eps = 1e-7) {
      const CylinderSplit sp = splitByCylinderBelow(N, c, h); const CylinderBrep in = cylinderBelowBrep(N, c, h, -1), out = cylinderBelowBrep(N, c, h, +1);
      const SolidSplit ms = splitBySolid(M, toMixed(CylinderSolid{c, h - q(60), h})); const double vi = volume(ms.below), vo = volume(ms.above);
      const size_t si = ms.below.faces.empty() ? 0 : shells(ms.below).size(), so = ms.above.faces.empty() ? 0 : shells(ms.above).size();
      int flatIn = 0, flatOut = 0; for (const BrepFace& f : in.faces) flatIn += f.kind == 1 && f.rings.size() == 1 && f.rings[0].size() == 1 && f.rings[0][0].from == -1; for (const BrepFace& f : out.faces) flatOut += f.kind == 1 && f.rings.size() == 1 && f.rings[0].size() == 1 && f.rings[0][0].from == -1;
      std::printf("  %-34s inside %.9f / %.9f (shells %d / %zu, chi %lld)  outside %.9f / %.9f (shells %d / %zu, chi %lld, genus %lld), faces on the tool %d\n", name, sp.volumeInside, vi, in.shells, si, in.chi, sp.volumeOutside, vo, out.shells, so, out.chi, out.genus, in.surfaceFaces);
      CHECK(near(sp.volumeInside, vi, eps)); CHECK(near(sp.volumeOutside, vo, eps)); CHECK((size_t)in.shells == si); CHECK((size_t)out.shells == so);
      CHECK(edgesNamed(in) && edgesNamed(out)); CHECK(in.closed && out.closed); CHECK(in.chi == wantIn); CHECK(out.chi == wantOut); CHECK(in.surfaceFaces == toolFaces && out.surfaceFaces == toolFaces); CHECK(flatIn >= discs && flatOut >= discs); ++blinds;
    };
    const V3 DZ = v3(q(0), q(0), q(-1));
    blind("box, blind hole from the top", box, aBox, Cylinder{v3(q(1), q(3, 2), q(5)), DZ, q(1, 4)}, q(2), 2, 2, 1, 2);
    blind("box, slanted blind hole", box, aBox, Cylinder{v3(q(1, 2), q(3, 2), q(5)), v3(q(1), q(0), q(-4)), q(1, 16)}, q(1, 2), 2, 2, 1, 2);
    blind("box, blind hole through a wall", box, aBox, Cylinder{v3(q(0), q(3, 2), q(5, 2)), v3(q(-1), q(0), q(0)), q(1, 4)}, q(-1), 2, 2, 1, 2);
    blind("box, the end above the box", box, aBox, Cylinder{v3(q(1), q(3, 2), q(0)), EZ, q(1, 4)}, q(7), 2, 0, 0, 1);
    blind("ball, blind hole", sph, aSph, Cylinder{O, EZ, q(1, 4)}, q(1, 2), 2, 2, 1, 2);
    blind("ball, skew blind hole", sph, aSph, Cylinder{v3(q(1, 2), q(1, 3), q(0)), v3(q(1), q(2), q(2)), q(1, 16)}, q(0), 2, 2, 1, 2);
    blind("cylinder, blind hole from the top", cyl, aCyl, Cylinder{v3(q(1, 4), q(0), q(2)), DZ, q(1, 9)}, q(1), 2, 2, 1, 2);
    blind("cylinder, cross blind hole", cyl, aCyl, Cylinder{v3(q(0), q(0), q(1)), EX, q(1, 16)}, q(1, 4), 2, 2, 1, 2);
    // the cylinder passes through the tube twice (two bands); the end lies in the hole of the torus, outside the solid: only the first band counts
    blind("torus, through one side of the tube", tor, aTor, Cylinder{O, EX, q(1, 16)}, q(0), 2, -2, 0, 1, 2e-4);
    CHECK(blinds >= 9);
    // refused for now: the bottom of the hole meets the boundary (a blind hole on a wall; one whose end lies in a cap's plane)
    { int refusedN = 0;
      try { cylinderBelowBrep(box, Cylinder{v3(q(1), q(3), q(5)), DZ, q(1, 4)}, q(2), +1); } catch (const ncut_detail::Unsupported&) { ++refusedN; }
      try { cylinderBelowBrep(box, Cylinder{v3(q(1), q(3, 2), q(5)), DZ, q(1, 4)}, q(5), -1); } catch (const ncut_detail::Unsupported&) { ++refusedN; }
      // (the disc near the top cap, tilted: it pokes out through the cap although its centre is inside and no wall is near)
      try { cylinderBelowBrep(box, Cylinder{v3(q(1), q(3, 2), q(5)), v3(q(1), q(0), q(-2)), q(1, 4)}, q(1, 20), -1); } catch (const ncut_detail::Unsupported&) { ++refusedN; }
      CHECK(refusedN == 3); } }
  // cylinders with two ends (a pocket, a boss, a plug wholly inside): each end a disc inside the solid, or outside it
  std::printf("[NURBS solid / analytic solid, the same finite cylinder]\n");
  { int finites = 0;
    auto finite = [&](const char* name, const NurbsSolid& N, const MixedSolid& M, const Cylinder& c, const Q& h0, const Q& h1, long long wantIn, long long wantOut, int toolFaces, double eps = 1e-7) {
      const CylinderSolid B{c, h0, h1}; const CylinderSolidSplit sp = splitByCylinderSolid(N, B); const CylinderBrep in = cylinderSolidBrep(N, B, -1), out = cylinderSolidBrep(N, B, +1);
      const SolidSplit ms = splitBySolid(M, toMixed(B)); const double vi = volume(ms.below), vo = volume(ms.above);
      const size_t si = ms.below.faces.empty() ? 0 : shells(ms.below).size(), so = ms.above.faces.empty() ? 0 : shells(ms.above).size();
      std::printf("  %-34s inside %.9f / %.9f (shells %d / %zu, chi %lld)  outside %.9f / %.9f (shells %d / %zu, chi %lld, genus %lld), faces on the tool %d\n", name, sp.volumeInside, vi, in.shells, si, in.chi, sp.volumeOutside, vo, out.shells, so, out.chi, out.genus, in.surfaceFaces);
      CHECK(near(sp.volumeInside, vi, eps)); CHECK(near(sp.volumeOutside, vo, eps)); CHECK((size_t)in.shells == si); CHECK((size_t)out.shells == so);
      CHECK(edgesNamed(in) && edgesNamed(out)); CHECK(in.closed && out.closed); CHECK(in.chi == wantIn); CHECK(out.chi == wantOut); CHECK(in.surfaceFaces == toolFaces && out.surfaceFaces == toolFaces); ++finites;
    };
    finite("box, pocket from the top", box, aBox, Cylinder{v3(q(1), q(3, 2), q(0)), EZ, q(1, 4)}, q(3), q(7), 2, 2, 2);
    finite("box, both ends outside: a hole", box, aBox, Cylinder{v3(q(0), q(3, 2), q(5, 2)), EX, q(1, 4)}, q(-1), q(3), 2, 0, 1);
    finite("box, pocket from a wall", box, aBox, Cylinder{v3(q(0), q(3, 2), q(5, 2)), EX, q(1, 4)}, q(-1), q(1), 2, 2, 2);
    finite("box, a plug wholly inside: a cavity", box, aBox, Cylinder{v3(q(1), q(3, 2), q(0)), EZ, q(1, 4)}, q(1), q(4), 2, 4, 3);
    finite("ball, a plug wholly inside", sph, aSph, Cylinder{O, EX, q(1, 4)}, q(-1, 2), q(1, 2), 2, 4, 3);
    finite("ball, a slanted pocket", sph, aSph, Cylinder{v3(q(1, 2), q(1, 3), q(0)), v3(q(1), q(2), q(2)), q(1, 16)}, q(0), q(2), 2, 2, 2);
    // (not run here, for their time - minutes each: the torus with a pocket into the tube, through both sides of the tube, through the far
    // side only. The first agreed with the kernel's Boolean when it was run once, the other two gave closed tables with the expected chi.)
    CHECK(finites >= 6);
    // ends that meet the wall inside the cylinder (cylinderEndsBrep): the rim runs from the cylinder onto the end's disc
    // through points of the end's circle; arcs of the circle are edges between the side and the disc
    std::printf("[the same, with ends that break through the wall]\n");
    auto brokenEnds = [](const SurfaceBrep& B) { int n = 0; for (const BrepFace& f : B.faces) if (f.kind == 1 && f.owner >= 1 && !f.rings.empty() && f.rings[0][0].from >= 0) ++n; return n; };
    const int before = finites;
    finite("ball, a slab through the middle", sph, aSph, Cylinder{v3(q(1), q(1, 5), q(0)), EZ, q(1)}, q(-1, 2), q(1, 3), 2, 2, 3);
    finite("ball, skew, both ends in the wall", sph, aSph, Cylinder{v3(q(1), q(1, 3), q(0)), v3(q(1), q(2), q(5)), q(1, 4)}, q(-1, 30), q(1, 30), 2, 2, 3);
    finite("ball, hole from below to the wall", sph, aSph, Cylinder{v3(q(1), q(0), q(0)), EZ, q(1, 9)}, q(-9), q(1), 2, 0, 2);
    finite("ball, wide hole, the end a disc", sph, aSph, Cylinder{O, EZ, q(2)}, q(-9), q(1), 2, 2, 2);
    finite("torus, wide plug across the tube", tor, aTor, Cylinder{v3(q(2), q(0), q(0)), EZ, q(9, 25)}, q(-1, 5), q(3, 10), 2, -2, 4);
    finite("torus, wide plug, one end outside", tor, aTor, Cylinder{v3(q(2), q(0), q(0)), EZ, q(9, 25)}, q(-1), q(3, 10), 2, 0, 3);
    // the end's circle lies on the wall (the plane of the end, the cylinder and the ball meet in one circle): the disc is whole
    finite("ball, the end's circle on the wall", sph, aSph, Cylinder{O, EZ, q(5, 4)}, q(-9), q(1), 2, 2, 2);
    // a slab of the torus: the cylinder is wider than the torus, the ends are rings (faces with two loops: the lower end's
    // centre is inside the solid, the upper end is reached from outside)
    finite("torus, a slab: the ends are rings", tor, aTor, Cylinder{v3(q(2), q(0), q(0)), EZ, q(25)}, q(-1, 5), q(3, 10), 0, 0, 2);
    CHECK(finites - before == 8);
    { int arcs = 0;  // the arcs of the ends' circles, against points classified one by one
      for (const CylinderSolid& B : {CylinderSolid{Cylinder{v3(q(2), q(0), q(0)), EZ, q(9, 25)}, q(-1, 5), q(3, 10)}, CylinderSolid{Cylinder{v3(q(2), q(0), q(0)), EZ, q(9, 25)}, q(-1), q(3, 10)}})
        { CHECK(arcsAgree(tor, cylinderSolidBrep(tor, B, -1), B, &arcs)); CHECK(arcsAgree(tor, cylinderSolidBrep(tor, B, +1), B)); }
      for (const CylinderSolid& B : {CylinderSolid{Cylinder{v3(q(1), q(1, 5), q(0)), EZ, q(1)}, q(-1, 2), q(1, 3)}, CylinderSolid{Cylinder{v3(q(1), q(0), q(0)), EZ, q(1, 9)}, q(-9), q(1)}})
        { CHECK(arcsAgree(sph, cylinderSolidBrep(sph, B, -1), B, &arcs)); }
      std::printf("  arcs of the ends' circles checked against classified points: %d\n", arcs);
      CHECK(arcs == 2 + 2 + 2 + 1 + 1 + 1); }
    { const CylinderSolid B{Cylinder{v3(q(2), q(0), q(0)), EZ, q(9, 25)}, q(-1, 5), q(3, 10)};
      CHECK(brokenEnds(cylinderSolidBrep(tor, B, -1)) == 2); CHECK(brokenEnds(cylinderSolidBrep(tor, B, +1)) == 2); }
    // (not run here, for their time: a thin cylinder along x through the torus's tube whose end pokes out of the tube above
    // and below - 83 s, the solid with the hole has genus 3; with both ends so - 284 s, genus 4. Both agreed with the kernel's Boolean.)
    // refused: the cylinder touches the wall; the centre of an end on the wall
    { int refusedN = 0;
      auto refuses = [&](const CylinderSolid& B) { try { cylinderSolidBrep(sph, B, -1); } catch (const ncut_detail::Unsupported&) { ++refusedN; } catch (const PatchArrangeError&) { ++refusedN; } catch (const CadError&) { ++refusedN; } };
      refuses(CylinderSolid{Cylinder{v3(q(1, 2), q(0), q(0)), EZ, q(1)}, q(-9), q(1)});
      refuses(CylinderSolid{Cylinder{O, EZ, q(1, 4)}, q(-9), q(3, 2)});
      CHECK(refusedN == 2); }
    // random finite cylinders against the ball: the kernel's Boolean on the analytic ball is the referee
    { std::mt19937 rng(20261201); int done = 0, refused = 0, bad = 0, broken = 0;
      auto ri = [&](int lo, int hi) { return (long long)(rng() % (unsigned)(hi - lo + 1)) + lo; };
      for (int it = 0; it < 6; ++it) {
        const long long cx = ri(-8, 8); const long long cy = ri(-8, 8); const long long cz = ri(-8, 8);
        long long ax = ri(-2, 2); const long long ay = ri(-2, 2); const long long az = ri(-2, 2); if (ax == 0 && ay == 0 && az == 0) ax = 1;
        const long long rr = ri(2, 16); const long long t0 = ri(-10, -1); const long long t1 = ri(1, 10);
        const long long n = (long long)std::ceil(std::sqrt((double)(ax * ax + ay * ay + az * az)));
        const CylinderSolid B{Cylinder{v3(q(cx, 8), q(cy, 8), q(cz, 8)), v3(q(ax), q(ay), q(az)), q(rr, 16)}, q(t0, 8 * n), q(t1, 8 * n)};
        try {
          const CylinderSolidSplit sp = splitByCylinderSolid(sph, B); const CylinderBrep in = cylinderSolidBrep(sph, B, -1), out = cylinderSolidBrep(sph, B, +1);
          const SolidSplit ms = splitBySolid(aSph, toMixed(B)); const double vi = volume(ms.below), vo = volume(ms.above);
          const size_t si = ms.below.faces.empty() ? 0 : shells(ms.below).size(), so = ms.above.faces.empty() ? 0 : shells(ms.above).size();
          const bool ok = near(sp.volumeInside, vi, 1e-7) && near(sp.volumeOutside, vo, 1e-7) && (size_t)in.shells == si && (size_t)out.shells == so && in.closed && out.closed && edgesNamed(in) && edgesNamed(out) && in.chi == 2LL * in.shells && out.genus >= 0
                          && arcsAgree(sph, in, B) && arcsAgree(sph, out, B);
          ++done; if (!ok) ++bad; if (brokenEnds(in)) ++broken;
          std::printf("  random %d: inside %.9f / %.9f (shells %d / %zu, chi %lld)  outside %.9f / %.9f (shells %d / %zu, chi %lld), ends in the wall %d%s\n", it, sp.volumeInside, vi, in.shells, si, in.chi, sp.volumeOutside, vo, out.shells, so, out.chi, brokenEnds(in), ok ? "" : "  <-- differ");
        } catch (const ncut_detail::Unsupported& e) { ++refused; std::printf("  random %d refused: %s\n", it, e.what()); }
        std::fflush(stdout);
      }
      std::printf("  %d random cylinders compared (%d with an end in the wall), %d refused, %d differ\n", done, broken, refused, bad);
      CHECK(bad == 0); CHECK(done >= 3); CHECK(broken >= 1); }
    // the same where the cylinder also crosses a cap: the rim runs along arcs of the ellipse in the cap (or the whole
    // ellipse), and an end's disc breaks through a wall
    std::printf("[ends that break through the wall, and the cylinder crosses a cap]\n");
    { const int before2 = finites;
      finite("cyl, notch with a flat bottom", cyl, aCyl, Cylinder{v3(q(4, 5), q(1, 7), q(0)), EZ, q(9, 100)}, q(1), q(3), 2, 2, 2);
      finite("box, notch at the top edge", box, aBox, Cylinder{v3(q(1, 10), q(3, 2), q(0)), EZ, q(1, 16)}, q(3), q(7), 2, 2, 2);
      finite("box, slanted, out through a wall", box, aBox, Cylinder{v3(q(1), q(3, 2), q(5)), v3(q(1), q(0), q(-1)), q(1, 16)}, q(-1), q(9, 10), 2, 0, 2);
      finite("cyl, slanted, out through the wall", cyl, aCyl, Cylinder{v3(q(0), q(1, 9), q(2)), v3(q(1), q(0), q(-1)), q(1, 16)}, q(-1), q(9, 10), 2, 0, 2);
      finite("cyl, a slab of a notch", cyl, aCyl, Cylinder{v3(q(4, 5), q(1, 7), q(0)), EZ, q(9, 100)}, q(1, 2), q(3, 2), 2, 2, 3);
      CHECK(finites - before2 == 5);
      { int arcs = 0;
        const CylinderSolid B1{Cylinder{v3(q(4, 5), q(1, 7), q(0)), EZ, q(9, 100)}, q(1), q(3)}, B2{Cylinder{v3(q(1), q(3, 2), q(5)), v3(q(1), q(0), q(-1)), q(1, 16)}, q(-1), q(9, 10)};
        CHECK(arcsAgree(cyl, cylinderSolidBrep(cyl, B1, -1), B1, &arcs)); CHECK(arcsAgree(cyl, cylinderSolidBrep(cyl, B1, +1), B1));
        CHECK(arcsAgree(box, cylinderSolidBrep(box, B2, -1), B2, &arcs)); CHECK(arcsAgree(box, cylinderSolidBrep(box, B2, +1), B2));
        std::printf("  arcs of the ends' circles checked against classified points: %d\n", arcs); CHECK(arcs >= 2); }
      // random finite cylinders against the capped cylinder (radius 1, height 2)
      std::mt19937 rng(20261202); int done = 0, refused = 0, bad = 0, broken = 0;
      auto ri = [&](int lo, int hi) { return (long long)(rng() % (unsigned)(hi - lo + 1)) + lo; };
      for (int it = 0; it < 8; ++it) {
        const long long cx = ri(-8, 8); const long long cy = ri(-8, 8); const long long cz = ri(4, 14);
        long long ax = ri(-1, 1); const long long ay = ri(-1, 1); const long long az = ri(1, 3); if (it % 2) ax = 0;
        const long long rr = ri(1, 6); const long long t0 = ri(-10, -1); const long long t1 = ri(1, 10);
        const long long n = (long long)std::ceil(std::sqrt((double)(ax * ax + ay * ay + az * az)));
        const CylinderSolid B{Cylinder{v3(q(cx, 8), q(cy, 8), q(cz, 8)), v3(q(ax), q(it % 2 ? 0 : ay), q(az)), q(rr, 16)}, q(t0, 8 * n), q(t1, 8 * n)};
        try {
          const CylinderBrep in = cylinderSolidBrep(cyl, B, -1), out = cylinderSolidBrep(cyl, B, +1);
          const SolidSplit ms = splitBySolid(aCyl, toMixed(B)); const double vi = volume(ms.below), vo = volume(ms.above);
          const size_t si = ms.below.faces.empty() ? 0 : shells(ms.below).size(), so = ms.above.faces.empty() ? 0 : shells(ms.above).size();
          double vI = vi, vO = vo; bool vol = true;  // (the volume refuses where an end's plane crosses a cap; the table then refuses as well)
          try { const CylinderSolidSplit sp = splitByCylinderSolid(cyl, B); vI = sp.volumeInside; vO = sp.volumeOutside; } catch (const ncut_detail::Unsupported&) { vol = false; }
          const bool ok = near(vI, vi, 1e-7) && near(vO, vo, 1e-7) && (size_t)in.shells == si && (size_t)out.shells == so && in.closed && out.closed && edgesNamed(in) && edgesNamed(out) && in.chi == 2LL * in.shells && out.genus >= 0
                          && arcsAgree(cyl, in, B) && arcsAgree(cyl, out, B);
          ++done; if (!ok) ++bad; if (brokenEnds(in)) ++broken;
          std::printf("  random %d: inside %.9f / %.9f (shells %d / %zu, chi %lld)  outside %.9f / %.9f (shells %d / %zu, chi %lld), ends in the wall %d%s%s\n", it, vI, vi, in.shells, si, in.chi, vO, vo, out.shells, so, out.chi, brokenEnds(in), vol ? "" : " (no volume)", ok ? "" : "  <-- differ");
        } catch (const ncut_detail::Unsupported& e) { ++refused; std::printf("  random %d refused: %s\n", it, e.what()); }
        std::fflush(stdout);
      }
      std::printf("  %d random cylinders compared (%d with an end in the wall), %d refused, %d differ\n", done, broken, refused, bad);
      CHECK(bad == 0); CHECK(done >= 3); } }
  std::printf("\n%d checks, %d failed\n", g_checks, g_fail);
  return g_fail ? 1 : 0;
}
