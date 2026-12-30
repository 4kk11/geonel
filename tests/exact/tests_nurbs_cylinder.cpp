// tests_nurbs_cylinder.cpp — a NURBS solid and an infinite solid cylinder (nurbs_cylinder.hpp): the volume inside and
// outside. Referees: closed formulas (a ball with a hole drilled through its centre, a box crossed by a cylinder), the
// kernel's own Boolean of the same shapes given as analytic solids, and the display mesh (triangles clipped by the
// cylinder + ray casting from points of the cylinder).
#include "geonel/exact/nurbs_cylinder.hpp"
#include "geonel/exact/nurbs_mesh.hpp"
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <map>
#include <random>
using namespace geonel::exact;

static int g_fail = 0, g_checks = 0;
#define CHECK(cond) do { ++g_checks; if (!(cond)) { ++g_fail; std::printf("  FAIL %s:%d  %s\n", __FILE__, __LINE__, #cond); } } while (0)
static Q q(long long a, long long b = 1) { return Q(BigInt(a), BigInt(b)); }
static std::vector<Q> qs(std::initializer_list<long long> v) { std::vector<Q> r; for (long long x : v) r.push_back(q(x)); return r; }
static V3 v3(Q x, Q y, Q z) { return V3(x, y, z); }
static const double PI = std::acos(-1.0);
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

static bool near(double a, double b, double eps = 1e-8) { return std::fabs(a - b) <= eps * std::max(1.0, std::fabs(b)); }
static const V3 EX = v3(q(1), q(0), q(0)), EY = v3(q(0), q(1), q(0));

static int meshInside(const DisplayMesh& d, double px, double py, double pz, double dx, double dy, double dz) {
  int n = 0;
  for (size_t i = 0; i + 8 < d.pos.size(); i += 9) {
    const double* a = &d.pos[i]; const double e1[3] = {a[3] - a[0], a[4] - a[1], a[5] - a[2]}, e2[3] = {a[6] - a[0], a[7] - a[1], a[8] - a[2]};
    const double h[3] = {dy * e2[2] - dz * e2[1], dz * e2[0] - dx * e2[2], dx * e2[1] - dy * e2[0]};
    const double det = e1[0] * h[0] + e1[1] * h[1] + e1[2] * h[2]; if (std::fabs(det) < 1e-14) continue;
    const double s[3] = {px - a[0], py - a[1], pz - a[2]}; const double u = (s[0] * h[0] + s[1] * h[1] + s[2] * h[2]) / det; if (u < 0 || u > 1) continue;
    const double qv[3] = {s[1] * e1[2] - s[2] * e1[1], s[2] * e1[0] - s[0] * e1[2], s[0] * e1[1] - s[1] * e1[0]};
    const double v = (dx * qv[0] + dy * qv[1] + dz * qv[2]) / det; if (v < 0 || u + v > 1) continue;
    const double t = (e2[0] * qv[0] + e2[1] * qv[1] + e2[2] * qv[2]) / det; if (t > 0) ++n;
  }
  return n % 2 ? 1 : -1;
}

// ---- the referee for solids without a formula (doubles, good to a percent or so): the flux of (X - c)_perp / 2 through
// the mesh's triangles inside the cylinder (those across it are divided) + r / 2 times the area of the cylinder inside
// the mesh (samples on a grid of angle and height, ray casting)
struct P3 { double x, y, z; };
static P3 sub(P3 a, P3 b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
static double dt(P3 a, P3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
static P3 cr(P3 a, P3 b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
static double refereeInside(const DisplayMesh& d, const Cylinder& S, double zmin = -1e300, double zmax = 1e300) {  // zmin, zmax: along the unit axis from c
  const P3 C{S.c[0].toDouble(), S.c[1].toDouble(), S.c[2].toDouble()}; const double al = std::sqrt(dot(S.a, S.a).toDouble()), r = std::sqrt(S.r2.toDouble());
  const P3 ax{S.a[0].toDouble() / al, S.a[1].toDouble() / al, S.a[2].toDouble() / al};
  auto perp = [&](P3 x) { const P3 v = sub(x, C); const double z = dt(v, ax); return P3{v.x - ax.x * z, v.y - ax.y * z, v.z - ax.z * z}; };
  auto in = [&](P3 x) { const P3 v = perp(x); const double z = dt(sub(x, C), ax); return dt(v, v) < r * r && z > zmin && z < zmax; };
  double flux = 0, zlo = 1e300, zhi = -1e300;
  std::function<void(P3, P3, P3, int)> tri = [&](P3 a, P3 b, P3 c, int depth) {
    const int k = in(a) + in(b) + in(c); const double longest = std::max(dt(sub(b, a), sub(b, a)), std::max(dt(sub(c, b), sub(c, b)), dt(sub(a, c), sub(a, c))));
    const P3 mid{(a.x + b.x + c.x) / 3, (a.y + b.y + c.y) / 3, (a.z + b.z + c.z) / 3}; const P3 mp = perp(mid);
    const double zm = dt(sub(mid, C), ax);
    const bool near = std::fabs(std::sqrt(dt(mp, mp)) - r) < std::sqrt(longest) || std::fabs(zm - zmin) < std::sqrt(longest) || std::fabs(zm - zmax) < std::sqrt(longest);
    if (depth < 7 && ((k != 0 && k != 3) || (near && longest > r * r / 64))) { const P3 ab{(a.x + b.x) / 2, (a.y + b.y) / 2, (a.z + b.z) / 2}, bc{(b.x + c.x) / 2, (b.y + c.y) / 2, (b.z + c.z) / 2}, ca{(c.x + a.x) / 2, (c.y + a.y) / 2, (c.z + a.z) / 2};
      tri(a, ab, ca, depth + 1); tri(ab, b, bc, depth + 1); tri(ca, bc, c, depth + 1); tri(ab, bc, ca, depth + 1); return; }
    if (!in(mid)) return;
    flux += dt(mp, cr(sub(b, a), sub(c, a))) / 4;  // (the field is linear: its mean over the triangle is its value at the centroid)
  };
  for (size_t i = 0; i + 8 < d.pos.size(); i += 9) { const double* p = &d.pos[i]; const P3 v[3] = {{p[0], p[1], p[2]}, {p[3], p[4], p[5]}, {p[6], p[7], p[8]}};
    for (const P3& x : v) { const double z = dt(sub(x, C), ax); zlo = std::min(zlo, z); zhi = std::max(zhi, z); }
    tri(v[0], v[1], v[2], 0); }
  const P3 h = std::fabs(ax.x) < 0.7 ? P3{1, 0, 0} : P3{0, 1, 0}; P3 u = cr(ax, h); const double ul = std::sqrt(dt(u, u)); u = {u.x / ul, u.y / ul, u.z / ul}; const P3 v = cr(ax, u);
  zlo = std::max(zlo, zmin); zhi = std::min(zhi, zmax); if (!(zhi > zlo)) return flux;
  const int NZ = 60, NP = 96; int hit = 0;
  for (int i = 0; i < NZ; ++i) for (int j = 0; j < NP; ++j) {
    const double z = zlo + (zhi - zlo) * (i + 0.5) / NZ, ph = 2 * PI * (j + 0.37) / NP, cs = r * std::cos(ph), sn = r * std::sin(ph);
    hit += meshInside(d, C.x + ax.x * z + u.x * cs + v.x * sn, C.y + ax.y * z + u.y * cs + v.y * sn, C.z + ax.z * z + u.z * cs + v.z * sn, 0.8131, 0.3719, 0.4477) > 0;
  }
  return flux + 0.5 * r * (2 * PI * r * (zhi - zlo) * hit / (NZ * NP));
}
static bool refuses(const NurbsSolid& s, const Cylinder& c) { try { splitByCylinder(s, c); } catch (const ncut_detail::Unsupported&) { return true; } return false; }
static MixedSolid longCylinder(const Cylinder& c) { return toMixed(CylinderSolid{c, q(-50), q(50)}); }

static void testKnown() {
  std::printf("[known volumes]\n");
  const NurbsSolid sph = solidOfRevolution(halfCircleXZ(q(3, 2)), O, EZ), tor = solidOfRevolution(circleXZ(q(2), q(0), q(1, 2)), O, EZ);
  const NurbsSolid cyl = solidOfRevolution(polyline({v3(q(1), q(0), q(0)), v3(q(1), q(0), q(2))}), O, EZ);
  const NurbsSolid box = extrusionSolid(polyline({v3(q(0), q(0), q(0)), v3(q(2), q(0), q(0)), v3(q(2), q(3), q(0)), v3(q(0), q(3), q(0)), v3(q(0), q(0), q(0))}), v3(q(0), q(0), q(5)));
  // a hole drilled through the centre of a ball: what the cylinder removes is 4 pi / 3 (R^3 - (R^2 - r^2)^(3/2)), for any direction
  for (const auto& [dir, r2] : std::vector<std::pair<V3, Q>>{{EZ, q(1, 4)}, {EX, q(1)}, {v3(q(1), q(2), q(2)), q(1, 2)}, {v3(q(3), q(-1), q(2)), q(1, 9)}}) {
    const CylinderSplit s = splitByCylinder(sph, Cylinder{O, dir, r2}); const double want = 4 * PI / 3 * (3.375 - std::pow(2.25 - r2.toDouble(), 1.5));
    std::printf("  ball, hole of radius^2 %-8g through the centre: inside %.9f (formula %.9f), cells %d / %d\n", r2.toDouble(), s.volumeInside, want, s.cellsInside, s.cellsOutside);
    CHECK(near(s.volumeInside, want)); CHECK(near(s.volumeInside + s.volumeOutside, 4.5 * PI)); CHECK(s.cuts);
  }
  // a box crossed by a cylinder: the whole disc, half of it on a face, a quarter on an edge; times the box's width
  { const CylinderSplit a = splitByCylinder(box, Cylinder{v3(q(0), q(3, 2), q(5, 2)), EX, q(1)}); CHECK(near(a.volumeInside, 2 * PI)); CHECK(near(a.volumeInside + a.volumeOutside, 30)); CHECK(a.capsOutside == 2);
    const CylinderSplit b = splitByCylinder(box, Cylinder{v3(q(0), q(3), q(5, 2)), EX, q(1)}); CHECK(near(b.volumeInside, PI)); CHECK(near(b.volumeOutside, 30 - PI));
    std::printf("  box: disc %.9f, half %.9f\n", a.volumeInside, b.volumeInside); }
  // one cap inside a cylinder that is skew to it, the other outside: the integrand on a cap is then not constant, and its
  // linear part does not cancel between the two caps (leaving it out went unnoticed by every other case here)
  { const Cylinder c{v3(q(1), q(3, 2), q(0)), v3(q(2), q(0), q(1)), q(25, 4)}; const CylinderSplit s = splitByCylinder(box, c);
    const double want = volume(boolean(toMixed(makeBox(q(0), q(0), q(0), q(2), q(3), q(5))), longCylinder(c), Op::Intersection));
    std::printf("  box, one cap inside a skew cylinder: inside %.9f (kernel %.9f)\n", s.volumeInside, want);
    CHECK(near(s.volumeInside, want, 1e-7)); CHECK(s.capsInside == 1 && s.capsOutside == 1); CHECK(near(s.volumeInside + s.volumeOutside, 30)); }
  // holes through the caps: the cap is cut by an ellipse (a circle when the hole is square to it). Straight holes by formula
  // (in the middle, on a wall, on an edge of the box; off the axis of the cylinder), the others against the kernel's Boolean
  { const MixedSolid aCyl2 = toMixed(CylinderSolid{Cylinder{O, EZ, q(1)}, q(0), q(2)}), aBox = toMixed(makeBox(q(0), q(0), q(0), q(2), q(3), q(5)));
    struct T { const char* name; const NurbsSolid* s; const MixedSolid* a; Cylinder c; double want; int crossed; };
    for (const T& t : {T{"box, hole through both caps", &box, &aBox, Cylinder{v3(q(1), q(3, 2), q(0)), EZ, q(1, 4)}, 5 * PI / 4, 2}, T{"box, hole on a wall", &box, &aBox, Cylinder{v3(q(1), q(3), q(0)), EZ, q(1, 4)}, 5 * PI / 8, 2},
                       T{"box, hole on an edge", &box, &aBox, Cylinder{v3(q(2), q(3), q(0)), EZ, q(1, 4)}, 5 * PI / 16, 2}, T{"box, slanted hole", &box, &aBox, Cylinder{v3(q(1), q(3, 2), q(0)), v3(q(1), q(0), q(4)), q(1, 4)}, -1, 2},
                       T{"box, slanted, through one cap", &box, &aBox, Cylinder{v3(q(3, 2), q(2), q(0)), v3(q(1), q(1), q(2)), q(1)}, -1, 1}, T{"box, a large skew cylinder", &box, &aBox, Cylinder{v3(q(1), q(1), q(1)), v3(q(1), q(2), q(3)), q(4)}, -1, 2},
                       T{"box, hole of radius sqrt(2)/2", &box, &aBox, Cylinder{v3(q(1), q(3, 2), q(0)), EZ, q(1, 2)}, 5 * PI / 2, 2}, T{"cylinder, hole off the axis", &cyl, &aCyl2, Cylinder{v3(q(1, 4), q(0), q(0)), EZ, q(1, 16)}, PI / 8, 2},
                       T{"cylinder, hole across the rim", &cyl, &aCyl2, Cylinder{v3(q(1), q(1, 3), q(0)), EZ, q(1, 4)}, -1, 2}, T{"cylinder, slanted hole", &cyl, &aCyl2, Cylinder{v3(q(1, 4), q(1, 5), q(0)), v3(q(1), q(1), q(3)), q(1, 9)}, -1, 2}}) {
      const double want = t.want >= 0 ? t.want : volume(boolean(*t.a, longCylinder(t.c), Op::Intersection)); const CylinderSplit s = splitByCylinder(*t.s, t.c);
      std::printf("  %-30s inside %.9f (%s %.9f), caps inside / outside / crossed %d / %d / %d\n", t.name, s.volumeInside, t.want >= 0 ? "formula" : "kernel", want, s.capsInside, s.capsOutside, s.capsCrossed);
      CHECK(near(s.volumeInside, want, t.want >= 0 ? 1e-8 : 1e-7)); CHECK(near(s.volumeInside + s.volumeOutside, volume(*t.s))); CHECK(s.capsCrossed == t.crossed); CHECK(s.cuts); } }
  // against the kernel's own Boolean (the torus: its volume() is only good to about 1e-5 here; a cylinder across the torus's
  // tube takes 4 minutes and is left out)
  const MixedSolid aSph = toMixed(BallSolid{Sphere{O, q(9, 4)}}), aTor = toMixed(TorusSolid{Torus{O, EZ, q(2), q(1, 2)}}), aCyl = toMixed(CylinderSolid{Cylinder{O, EZ, q(1)}, q(0), q(2)});
  struct K { const char* name; const NurbsSolid* n; const MixedSolid* a; Cylinder c; double eps; };
  for (const K& k : {K{"ball", &sph, &aSph, Cylinder{v3(q(1, 2), q(1, 3), q(0)), v3(q(1), q(2), q(2)), q(1, 4)}, 1e-7}, K{"ball", &sph, &aSph, Cylinder{v3(q(1), q(0), q(0)), EX, q(1)}, 1e-7},
                     K{"ball", &sph, &aSph, Cylinder{v3(q(1), q(1), q(1, 2)), EZ, q(2)}, 1e-7}, K{"cylinder", &cyl, &aCyl, Cylinder{v3(q(0), q(0), q(1)), EX, q(1, 4)}, 1e-7},
                     K{"cylinder", &cyl, &aCyl, Cylinder{v3(q(1, 2), q(0), q(1)), v3(q(1), q(2), q(0)), q(9, 25)}, 1e-7}, K{"cylinder", &cyl, &aCyl, Cylinder{v3(q(1), q(0), q(1)), EY, q(1, 2)}, 1e-7},
                     K{"torus", &tor, &aTor, Cylinder{v3(q(2), q(0), q(0)), EZ, q(1, 4)}, 2e-4}}) {
    const CylinderSplit s = splitByCylinder(*k.n, k.c); const double want = volume(boolean(*k.a, longCylinder(k.c), Op::Intersection));
    std::printf("  %-8s and a cylinder of radius^2 %-5g  inside %.9f (kernel %.9f)  outside %.9f\n", k.name, k.c.r2.toDouble(), s.volumeInside, want, s.volumeOutside);
    CHECK(near(s.volumeInside, want, k.eps)); CHECK(near(s.volumeInside + s.volumeOutside, volume(*k.n)));
  }
}

static void testDegenerate() {
  std::printf("[degenerate positions]\n");
  const NurbsSolid sph = solidOfRevolution(halfCircleXZ(q(3, 2)), O, EZ);
  const NurbsSolid cyl = solidOfRevolution(polyline({v3(q(1), q(0), q(0)), v3(q(1), q(0), q(2))}), O, EZ);
  const NurbsSolid box = extrusionSolid(polyline({v3(q(0), q(0), q(0)), v3(q(2), q(0), q(0)), v3(q(2), q(3), q(0)), v3(q(0), q(3), q(0)), v3(q(0), q(0), q(0))}), v3(q(0), q(0), q(5)));
  // nothing inside / everything inside
  { const CylinderSplit s = splitByCylinder(sph, Cylinder{v3(q(5), q(0), q(0)), EZ, q(1)}); CHECK(near(s.volumeInside, 0, 1e-9)); CHECK(!s.cuts); CHECK(near(s.cylinderArea, 0, 1e-9)); }
  { const CylinderSplit s = splitByCylinder(sph, Cylinder{O, v3(q(1), q(1), q(0)), q(9)}); CHECK(near(s.volumeInside, 4.5 * PI)); CHECK(!s.cuts); }
  { const CylinderSplit s = splitByCylinder(box, Cylinder{v3(q(1), q(1), q(0)), v3(q(1), q(1), q(1)), q(100)}); CHECK(near(s.volumeInside, 30)); CHECK(s.capsInside == 2); CHECK(near(s.volumeOutside, 0, 1e-7)); }  // the caps wholly inside, the axis skew to them
  // touching the ball from outside along its equator's tangent, and from inside round the equator: 0 / everything, or refused
  int ok = 0, refused = 0;
  for (const auto& [c, want] : std::vector<std::pair<Cylinder, double>>{{Cylinder{v3(q(5, 2), q(0), q(0)), EZ, q(1)}, 0.0}, {Cylinder{v3(q(5, 2), q(0), q(0)), EY, q(1)}, 0.0}, {Cylinder{O, EZ, q(9, 4)}, 4.5 * PI}, {Cylinder{v3(q(15, 7), q(15, 14), q(5, 7)), v3(q(1), q(-2), q(0)), q(1)}, 0.0}}) {
    try { const CylinderSplit s = splitByCylinder(sph, c); CHECK(near(s.volumeInside, want, 1e-7)); ++ok; } catch (const ncut_detail::Unsupported&) { ++refused; }
  }
  std::printf("  touching cylinders: %d right, %d refused\n", ok, refused);
  // refused: the solid's own cylinder (the patches lie on it)
  CHECK(refuses(cyl, Cylinder{O, EZ, q(1)}));
  // refused: a cylinder through a corner of a cap (the rim of the solid cylinder is one closed edge; its ends are at (1, 0, .))
  CHECK(refuses(cyl, Cylinder{v3(q(1), q(1, 2), q(0)), EZ, q(1, 4)}));
  // refused: a cap parallel to the axis, crossed by the cylinder
  CHECK(refuses(box, Cylinder{v3(q(1), q(0), q(5)), EX, q(1, 4)}));
  // a radius that is not rational is no obstacle: two equal cylinders at right angles (the Steinmetz solid is 16 r^3 / 3) cut from a larger ball
  { const NurbsSolid big = solidOfRevolution(halfCircleXZ(q(4)), O, EZ); const CylinderSplit s = splitByCylinder(big, Cylinder{O, EX, q(2)});
    const double want = 4 * PI / 3 * (64 - std::pow(14.0, 1.5)); CHECK(near(s.volumeInside, want)); std::printf("  radius sqrt(2): inside %.9f (formula %.9f)\n", s.volumeInside, want); }
  // coaxial with a solid of revolution: the cut is a circle of latitude, a parameter line of the patches (twice: above and below)
  { const CylinderSplit s = splitByCylinder(sph, Cylinder{O, EZ, q(1)}); CHECK(near(s.volumeInside, 4 * PI / 3 * (3.375 - std::pow(1.25, 1.5)))); }
}

// ---- the referee for the number of loops of the rim: the triangles of the solid's mesh with corners on both sides of
// the cylinder form one band per loop, joined through the points where their sides cross it (doubles; the mesh must be fine compared with the distance between two loops)
static int refereeLoops(const DisplayMesh& d, const Cylinder& S) {
  const P3 C{S.c[0].toDouble(), S.c[1].toDouble(), S.c[2].toDouble()}; const double al = std::sqrt(dot(S.a, S.a).toDouble()), r2 = S.r2.toDouble();
  const P3 ax{S.a[0].toDouble() / al, S.a[1].toDouble() / al, S.a[2].toDouble() / al};
  std::map<std::array<long long, 3>, int> id; std::vector<int> uf;
  std::function<int(int)> find = [&](int x) { while (uf[x] != x) x = uf[x] = uf[uf[x]]; return x; };
  // (large triangles - the caps have them - are divided first: a circle inside a cap would otherwise go unseen)
  std::function<void(const double*, const double*, const double*, int)> leaf = [&](const double* A0, const double* B0, const double* C0, int depth) {
    const double* P[3] = {A0, B0, C0}; double longest = 0;
    for (int k = 0; k < 3; ++k) { const double* x = P[k]; const double* y = P[(k + 1) % 3]; longest = std::max(longest, (x[0] - y[0]) * (x[0] - y[0]) + (x[1] - y[1]) * (x[1] - y[1]) + (x[2] - y[2]) * (x[2] - y[2])); }
    if (longest > 0.07 * 0.07 && depth < 9) {
      double m[3][3]; for (int k = 0; k < 3; ++k) for (int c = 0; c < 3; ++c) m[k][c] = 0.5 * (P[k][c] + P[(k + 1) % 3][c]);
      leaf(A0, m[0], m[2], depth + 1); leaf(m[0], B0, m[1], depth + 1); leaf(m[2], m[1], C0, depth + 1); leaf(m[0], m[1], m[2], depth + 1); return;
    }
    // the points where the triangle's sides cross the surface: neighbours along a loop share them, also where their
    // corners do not match (a cap against a wall, two depths of division)
    auto inside = [&](const double* p) { const P3 w = sub({p[0], p[1], p[2]}, C); const double z = dt(w, ax); return dt(w, w) - z * z < r2; };
    const bool I[3] = {inside(P[0]), inside(P[1]), inside(P[2])}; std::vector<int> v;
    for (int k = 0; k < 3; ++k) {
      if (I[k] == I[(k + 1) % 3]) continue;
      const double* x = P[k]; const double* y = P[(k + 1) % 3]; double lo = 0, hi = 1, pt[3];
      for (int it = 0; it < 48; ++it) { const double mid = 0.5 * (lo + hi); for (int c = 0; c < 3; ++c) pt[c] = x[c] + (y[c] - x[c]) * mid; (inside(pt) == I[k] ? lo : hi) = mid; }
      for (int c = 0; c < 3; ++c) pt[c] = x[c] + (y[c] - x[c]) * 0.5 * (lo + hi);
      const std::array<long long, 3> key{std::llround(pt[0] * 1e5), std::llround(pt[1] * 1e5), std::llround(pt[2] * 1e5)};
      auto it2 = id.find(key); if (it2 == id.end()) { it2 = id.emplace(key, (int)uf.size()).first; uf.push_back((int)uf.size()); } v.push_back(it2->second);
    }
    for (size_t k = 1; k < v.size(); ++k) uf[find(v[0])] = find(v[k]);
  };
  for (size_t i = 0; i + 8 < d.pos.size(); i += 9) leaf(&d.pos[i], &d.pos[i + 3], &d.pos[i + 6], 0);
  int n = 0; for (int i = 0; i < (int)uf.size(); ++i) n += find(i) == i;
  return n;
}

// the same solid with some patches parametrized the other way round in t (and flipped back): shared edges then run in
// opposite directions in the two patches that meet there. Only for solids without caps.
static NurbsSolid withReversedPatches(NurbsSolid s, std::initializer_list<size_t> ks) {
  for (size_t k : ks) { BezierPatch& p = s.patches[k]; for (int i = 0; i <= p.du; ++i) std::reverse(p.h.begin() + (size_t)i * (p.dv + 1), p.h.begin() + (size_t)(i + 1) * (p.dv + 1));
    if (s.flip.size() < s.patches.size()) { s.flip.resize(s.patches.size(), 0); }
    s.flip[k] = !s.flip[k]; }
  return s;
}
// the closed curves in which the cylinder enters and leaves the solid, counted exactly from the arrangements
static void testLoops() {
  std::printf("[the loops of the rim]\n");
  const NurbsSolid sph = solidOfRevolution(halfCircleXZ(q(3, 2)), O, EZ), tor = solidOfRevolution(circleXZ(q(2), q(0), q(1, 2)), O, EZ);
  const NurbsSolid cyl = solidOfRevolution(polyline({v3(q(1), q(0), q(0)), v3(q(1), q(0), q(2))}), O, EZ);
  const NurbsSolid box = extrusionSolid(polyline({v3(q(0), q(0), q(0)), v3(q(2), q(0), q(0)), v3(q(2), q(3), q(0)), v3(q(0), q(3), q(0)), v3(q(0), q(0), q(0))}), v3(q(0), q(0), q(5)));
  const DisplayMesh mSph = tessellate(sph, 64), mTor = tessellate(tor, 64), mCyl = tessellate(cyl, 64), mBox = tessellate(box, 64);
  struct T { const char* name; const NurbsSolid* s; const DisplayMesh* m; Cylinder c; int want; };
  for (const T& t : {T{"ball, hole through the centre", &sph, &mSph, Cylinder{O, EX, q(1)}, 2}, T{"ball, hole along the axis", &sph, &mSph, Cylinder{O, EZ, q(1, 4)}, 2}, T{"ball, skew hole", &sph, &mSph, Cylinder{v3(q(1, 2), q(1, 3), q(0)), v3(q(1), q(2), q(2)), q(1, 4)}, 2},
                     T{"ball, a notch at the side", &sph, &mSph, Cylinder{v3(q(3, 2), q(0), q(0)), EZ, q(1, 4)}, 1}, T{"ball, apart", &sph, &mSph, Cylinder{v3(q(5), q(0), q(0)), EZ, q(1)}, 0}, T{"ball inside the cylinder", &sph, &mSph, Cylinder{O, v3(q(1), q(1), q(0)), q(9)}, 0},
                     T{"cylinder, cross hole", &cyl, &mCyl, Cylinder{v3(q(0), q(0), q(1)), EX, q(1, 4)}, 2}, T{"cylinder, a notch at the side", &cyl, &mCyl, Cylinder{v3(q(1), q(0), q(1)), EY, q(1, 2)}, 1},
                     T{"box, cross hole", &box, &mBox, Cylinder{v3(q(0), q(3, 2), q(5, 2)), EX, q(1)}, 2}, T{"box, groove along an edge", &box, &mBox, Cylinder{v3(q(0), q(3), q(5, 2)), EX, q(1)}, 1}, T{"box, groove along a wall", &box, &mBox, Cylinder{v3(q(0), q(3), q(5, 2)), EX, q(1, 4)}, 1},
                     T{"torus, hole through the tube, along the axis", &tor, &mTor, Cylinder{v3(q(2), q(0), q(0)), EZ, q(1, 16)}, 2}}) {
    const CylinderSplit s = splitByCylinder(*t.s, t.c); const int ref = refereeLoops(*t.m, t.c);
    std::printf("  %-44s loops %d (the mesh says %d)\n", t.name, s.rimLoops, ref);
    CHECK(s.rimLoops == t.want); CHECK(ref == t.want); CHECK(s.rimSimple);
  }
  // patches that run a shared edge in opposite directions: the same answers
  { const NurbsSolid sr = withReversedPatches(sph, {2, 5});
    for (const Cylinder& c : {Cylinder{O, EX, q(1)}, Cylinder{v3(q(1, 2), q(1, 3), q(0)), v3(q(1), q(2), q(2)), q(1, 4)}, Cylinder{v3(q(3, 2), q(0), q(0)), EZ, q(1, 4)}}) {
      const CylinderSplit a = splitByCylinder(sph, c), b = splitByCylinder(sr, c); CHECK(b.rimLoops == a.rimLoops); CHECK(b.rimSimple); CHECK(near(a.volumeInside, b.volumeInside)); } }
  // not counted when the cylinder is cut short
  CHECK(splitByCylinderBelow(sph, Cylinder{O, EX, q(1)}, q(0)).rimLoops == -1);
  // through the caps: the arcs of the ellipse inside a cap join the points where it crosses the cap's edges; an ellipse
  // inside a cap is a loop of its own (-1: the expected number is left to the mesh alone)
  { int n = 0;
    for (const T& t : {T{"", &box, &mBox, Cylinder{v3(q(1), q(3, 2), q(0)), EZ, q(1, 4)}, 2}, T{"", &box, &mBox, Cylinder{v3(q(1), q(3), q(0)), EZ, q(1, 4)}, 1}, T{"", &box, &mBox, Cylinder{v3(q(2), q(3), q(0)), EZ, q(1, 4)}, 1},
                       T{"", &box, &mBox, Cylinder{v3(q(1), q(3, 2), q(0)), v3(q(1), q(0), q(4)), q(1, 4)}, 2}, T{"", &box, &mBox, Cylinder{v3(q(3, 2), q(2), q(0)), v3(q(1), q(1), q(2)), q(1)}, -1}, T{"", &box, &mBox, Cylinder{v3(q(1), q(1), q(1)), v3(q(1), q(2), q(3)), q(4)}, -1},
                       T{"", &cyl, &mCyl, Cylinder{v3(q(1, 4), q(0), q(0)), EZ, q(1, 16)}, 2}, T{"", &cyl, &mCyl, Cylinder{v3(q(1), q(1, 3), q(0)), EZ, q(1, 4)}, 1}, T{"", &cyl, &mCyl, Cylinder{v3(q(1, 4), q(1, 5), q(0)), v3(q(1), q(1), q(3)), q(1, 9)}, -1}}) {
      const CylinderSplit s = splitByCylinder(*t.s, t.c); const int ref = refereeLoops(*t.m, t.c);
      if (t.want >= 0) { CHECK(s.rimLoops == t.want); }
      CHECK(s.rimLoops == ref); CHECK(s.capsCrossed >= 1); CHECK(s.rimSimple); ++n; if (s.rimLoops != ref) std::printf("    cylinder %d: %d loops, the mesh says %d\n", n, s.rimLoops, ref); }
    std::printf("  %d cylinders through caps: the loops agree with the mesh\n", n); }
}

// ---- the referee for the faces of the cylinder's part: points of the cylinder on a grid of angle and height, tested
// against the solid by ray casting through its mesh; the pieces are the groups of neighbouring inside points
static int refereeFaces(const DisplayMesh& d, const Cylinder& S, int NP = 96, int NZ = 160) {
  const P3 C{S.c[0].toDouble(), S.c[1].toDouble(), S.c[2].toDouble()}; const double al = std::sqrt(dot(S.a, S.a).toDouble()), r = std::sqrt(S.r2.toDouble());
  const P3 ax{S.a[0].toDouble() / al, S.a[1].toDouble() / al, S.a[2].toDouble() / al};
  double zlo = 1e300, zhi = -1e300; for (size_t i = 0; i + 2 < d.pos.size(); i += 3) { const double z = dt(sub({d.pos[i], d.pos[i + 1], d.pos[i + 2]}, C), ax); zlo = std::min(zlo, z); zhi = std::max(zhi, z); }
  const P3 h = std::fabs(ax.x) < 0.7 ? P3{1, 0, 0} : P3{0, 1, 0}; P3 u = cr(ax, h); const double ul = std::sqrt(dt(u, u)); u = {u.x / ul, u.y / ul, u.z / ul}; const P3 v = cr(ax, u);
  std::vector<char> in((size_t)NZ * NP); std::vector<int> uf((size_t)NZ * NP);
  for (int i = 0; i < NZ; ++i) for (int j = 0; j < NP; ++j) {
    const double z = zlo + (zhi - zlo) * (i + 0.5) / NZ, ph = 2 * PI * (j + 0.37) / NP, cs = r * std::cos(ph), sn = r * std::sin(ph);
    in[(size_t)i * NP + j] = meshInside(d, C.x + ax.x * z + u.x * cs + v.x * sn, C.y + ax.y * z + u.y * cs + v.y * sn, C.z + ax.z * z + u.z * cs + v.z * sn, 0.8131, 0.3719, 0.4477) > 0; uf[(size_t)i * NP + j] = i * NP + j;
  }
  std::function<int(int)> find = [&](int x) { while (uf[x] != x) x = uf[x] = uf[uf[x]]; return x; };
  auto join = [&](int a, int b) { if (in[a] && in[b]) uf[find(a)] = find(b); };
  for (int i = 0; i < NZ; ++i) for (int j = 0; j < NP; ++j) { join(i * NP + j, i * NP + (j + 1) % NP); if (i + 1 < NZ) join(i * NP + j, (i + 1) * NP + j); }
  int n = 0; for (int i = 0; i < NZ * NP; ++i) n += in[i] && find(i) == i;
  return n;
}

// the part of the cylinder inside the solid as faces: their number and the Euler characteristic, exactly
static void testFaces() {
  std::printf("[the faces of the cylinder's part]\n");
  const NurbsSolid sph = solidOfRevolution(halfCircleXZ(q(3, 2)), O, EZ), tor = solidOfRevolution(circleXZ(q(2), q(0), q(1, 2)), O, EZ);
  const NurbsSolid cyl = solidOfRevolution(polyline({v3(q(1), q(0), q(0)), v3(q(1), q(0), q(2))}), O, EZ);
  const NurbsSolid box = extrusionSolid(polyline({v3(q(0), q(0), q(0)), v3(q(2), q(0), q(0)), v3(q(2), q(3), q(0)), v3(q(0), q(3), q(0)), v3(q(0), q(0), q(0))}), v3(q(0), q(0), q(5)));
  const DisplayMesh mSph = tessellate(sph, 64), mTor = tessellate(tor, 64), mCyl = tessellate(cyl, 64), mBox = tessellate(box, 64);
  struct T { const char* name; const NurbsSolid* s; const DisplayMesh* m; Cylinder c; int faces; long long chi; };
  for (const T& t : {T{"ball, hole through the centre: a band", &sph, &mSph, Cylinder{O, EX, q(1)}, 1, 0}, T{"ball, hole along the axis: a band", &sph, &mSph, Cylinder{O, EZ, q(1, 4)}, 1, 0},
                     T{"ball, skew hole: a band", &sph, &mSph, Cylinder{v3(q(1, 2), q(1, 3), q(0)), v3(q(1), q(2), q(2)), q(1, 4)}, 1, 0}, T{"ball, a notch at the side: a disc", &sph, &mSph, Cylinder{v3(q(3, 2), q(0), q(0)), EZ, q(1, 4)}, 1, 1},
                     T{"ball, apart: nothing", &sph, &mSph, Cylinder{v3(q(5), q(0), q(0)), EZ, q(1)}, 0, 0}, T{"ball inside the cylinder: nothing", &sph, &mSph, Cylinder{O, v3(q(1), q(1), q(0)), q(9)}, 0, 0},
                     T{"ball, a hole of radius sqrt(2): a band", &sph, &mSph, Cylinder{O, v3(q(1), q(1), q(0)), q(2)}, 1, 0},
                     T{"cylinder, cross hole: a band", &cyl, &mCyl, Cylinder{v3(q(0), q(0), q(1)), EX, q(1, 4)}, 1, 0}, T{"cylinder, a notch at the side: a disc", &cyl, &mCyl, Cylinder{v3(q(1), q(0), q(1)), EY, q(1, 2)}, 1, 1},
                     T{"box, cross hole: a band", &box, &mBox, Cylinder{v3(q(0), q(3, 2), q(5, 2)), EX, q(1)}, 1, 0}, T{"box, groove along an edge: a disc", &box, &mBox, Cylinder{v3(q(0), q(3), q(5, 2)), EX, q(1)}, 1, 1},
                     T{"box, a wide cylinder across: two discs", &box, &mBox, Cylinder{v3(q(0), q(3, 2), q(5, 2)), EX, q(9, 4)}, -1, 0},
                     T{"torus, hole through the tube along the axis", &tor, &mTor, Cylinder{v3(q(2), q(0), q(0)), EZ, q(1, 16)}, 1, 0}}) {
    const CylinderFaces f = cylinderFaces(*t.s, t.c); const int ref = refereeFaces(*t.m, t.c);
    std::printf("  %-44s faces %d (the grid says %d), loops %d, chi %lld, planes %d\n", t.name, f.faces, ref, f.loops, f.chi, f.planes);
    if (t.faces >= 0) { CHECK(f.faces == t.faces); CHECK(f.chi == t.chi); }
    CHECK(ref == f.faces); CHECK(f.chi == 2LL * f.faces - f.loops); CHECK((int)f.faceLoops.size() == f.faces);
    { std::vector<int> used(f.loops, 0); for (const auto& fl : f.faceLoops) for (int l : fl) ++used[l]; for (int u2 : used) CHECK(u2 == 1); }
  }
  // the cylinder crosses caps: the rim runs along arcs of ellipses in the caps
  for (const T& t : {T{"box, hole through both caps: a band", &box, &mBox, Cylinder{v3(q(1), q(3, 2), q(0)), EZ, q(1, 4)}, 1, 0}, T{"box, hole on a wall: a disc", &box, &mBox, Cylinder{v3(q(1), q(3), q(0)), EZ, q(1, 4)}, 1, 1},
                     T{"box, hole on an edge: a disc", &box, &mBox, Cylinder{v3(q(2), q(3), q(0)), EZ, q(1, 4)}, 1, 1}, T{"box, slanted hole through both caps", &box, &mBox, Cylinder{v3(q(1), q(3, 2), q(0)), v3(q(1), q(0), q(4)), q(1, 4)}, 1, 0},
                     T{"box, slanted through one cap and a wall", &box, &mBox, Cylinder{v3(q(3, 2), q(2), q(0)), v3(q(1), q(1), q(2)), q(1)}, 1, 1}, T{"box, a wide cylinder along it: two discs", &box, &mBox, Cylinder{v3(q(1), q(3, 2), q(0)), EZ, q(2)}, 2, 2},
                     T{"box inside the cylinder: nothing", &box, &mBox, Cylinder{v3(q(1), q(3, 2), q(0)), EZ, q(9)}, 0, 0}, T{"cylinder, hole across the rim: a disc", &cyl, &mCyl, Cylinder{v3(q(1), q(1, 3), q(0)), EZ, q(1, 4)}, 1, 1},
                     T{"cylinder, a coaxial hole: a band", &cyl, &mCyl, Cylinder{O, EZ, q(1, 4)}, 1, 0}, T{"cylinder, slanted hole through the caps", &cyl, &mCyl, Cylinder{v3(q(1, 5), q(0), q(0)), v3(q(1), q(1), q(5)), q(1, 9)}, 1, 0}}) {
    const CylinderFaces f = cylinderFaces(*t.s, t.c); const int ref = refereeFaces(*t.m, t.c);
    std::printf("  %-44s faces %d (the grid says %d), loops %d, chi %lld, planes %d\n", t.name, f.faces, ref, f.loops, f.chi, f.planes);
    CHECK(f.faces == t.faces); CHECK(f.chi == t.chi);
    CHECK(ref == f.faces); CHECK(f.chi == 2LL * f.faces - f.loops); CHECK((int)f.faceLoops.size() == f.faces);
    { std::vector<int> used(f.loops, 0); for (const auto& fl : f.faceLoops) for (int l : fl) ++used[l]; for (int u2 : used) CHECK(u2 == 1); }
  }
}

// the points of a cap's ellipse in given directions (the part of cylinderFaces for cylinders across caps), one by one
// against doubles: the point lies on the cylinder and in the cap's plane; the arc that it is said to lie on is the one
// that its angle among the crossings' angles gives; its height and its side of the axis are those of the point
static void testCapArcs() {
  std::printf("[the points of a cap's ellipse]\n");
  const NurbsSolid cyl = solidOfRevolution(polyline({v3(q(1), q(0), q(0)), v3(q(1), q(0), q(2))}), O, EZ);
  const NurbsSolid box = extrusionSolid(polyline({v3(q(0), q(0), q(0)), v3(q(2), q(0), q(0)), v3(q(2), q(3), q(0)), v3(q(0), q(3), q(0)), v3(q(0), q(0), q(0))}), v3(q(0), q(0), q(5)));
  struct T { const NurbsSolid* s; Cylinder c; };
  int points = 0, onArcs = 0, offArcs = 0, nextToCrossing = 0, refusedRays = 0, wrong = 0, slanted = 0; std::mt19937 rng(515151);
  auto ri = [&](int lo, int hi) { return q((long long)(rng() % (unsigned)(hi - lo + 1)) + lo); };
  for (const T& t : {T{&box, Cylinder{v3(q(1), q(3, 2), q(0)), EZ, q(1, 4)}}, T{&box, Cylinder{v3(q(1), q(3), q(0)), EZ, q(1, 4)}}, T{&box, Cylinder{v3(q(2), q(3), q(0)), EZ, q(1, 4)}},
                     T{&box, Cylinder{v3(q(1), q(3, 2), q(0)), v3(q(1), q(0), q(4)), q(1, 4)}}, T{&box, Cylinder{v3(q(3, 2), q(2), q(0)), v3(q(1), q(1), q(2)), q(1)}}, T{&box, Cylinder{v3(q(1), q(3, 2), q(0)), EZ, q(2)}},
                     T{&box, Cylinder{v3(q(1, 5), q(2, 5), q(0)), v3(q(1), q(-1), q(3)), q(1, 2)}}, T{&box, Cylinder{v3(q(9, 5), q(1), q(5)), v3(q(2), q(1), q(-3)), q(2, 3)}},
                     T{&cyl, Cylinder{v3(q(1), q(1, 3), q(0)), EZ, q(1, 4)}}, T{&cyl, Cylinder{v3(q(1, 5), q(0), q(0)), v3(q(1), q(1), q(5)), q(1, 9)}}, T{&cyl, Cylinder{v3(q(4, 5), q(0), q(2)), v3(q(1), q(2), q(2)), q(1, 5)}}}) {
    const CylinderSplit sp = splitByCylinder(*t.s, t.c); const std::vector<nsolid_detail::Edge> es = nsolid_detail::edgesOf(*t.s);
    const double al = std::sqrt(dot(t.c.a, t.c.a).toDouble());
    for (const CylinderCapRim& cr : sp.capRims) {
      const NurbsSolid::Cap& c = t.s->caps[cr.cap]; const int nX = (int)cr.crossings.size();
      V3 e1; for (int j = 0; j < 3; ++j) { V3 ax(q(0), q(0), q(0)); ax[j] = q(1); e1 = cross(c.n, ax); if (!isZero(e1)) break; }
      const V3 e2 = cross(c.n, e1); const double l1 = std::sqrt(dot(e1, e1).toDouble()), l2 = std::sqrt(dot(e2, e2).toDouble());
      for (int it = 0; it < 30; ++it) {
        const V3 dir = e1 * ri(-6, 6) + e2 * ri(-6, 6), h = v3(ri(-3, 3), ri(-3, 3), ri(-3, 3)); if (isZero(dir)) continue;
        ExtraCrossing e; try { e = ncyl_detail::crossingOnCap(*t.s, es, t.c, cr, dir, h); } catch (const ncut_detail::Unsupported&) { ++refusedRays; continue; }
        const double sk = std::sqrt(e.kappa.toDouble()); double rel[3], along = 0, r2 = 0, xa = 0, xb = 0, hside = 0;
        for (int a = 0; a < 3; ++a) { const double off = sk * dir[a].toDouble(); rel[a] = cr.cp[a].toDouble() + off - t.c.c[a].toDouble(); along += rel[a] * t.c.a[a].toDouble(); xa += off * e1[a].toDouble(); xb += off * e2[a].toDouble(); hside += h[a].toDouble() * dir[a].toDouble(); }
        for (int a = 0; a < 3; ++a) { const double perp = rel[a] - along * t.c.a[a].toDouble() / (al * al); r2 += perp * perp; }
        ++points; slanted += e.beta.sign() != 0; bool ok = std::fabs(r2 - t.c.r2.toDouble()) < 1e-9 && std::fabs(e.alpha.toDouble() + e.beta.toDouble() * sk - along) < 1e-9;
        const double th = std::atan2(xb / l2, xa / l1); int g = nX - 1; double nearest = 1e9;
        for (int i = 0; i < nX; ++i) { if (cr.crossings[i].angle < th) g = i; double dth = std::fabs(cr.crossings[i].angle - th); dth = std::min(dth, 2 * PI - dth); nearest = std::min(nearest, dth); }
        const int want = nX == 0 ? cr.freeLoop : cr.loopOfGap[g];
        if (nearest > 1e-6) { ok = ok && want == e.loop; (e.loop >= 0 ? onArcs : offArcs)++; nextToCrossing += nearest < 0.5; }
        ok = ok && e.half == (hside > 1e-12 ? 1 : hside < -1e-12 ? -1 : 0);
        if (!ok) { ++wrong; std::printf("    wrong: cap %d, angle %.4f, loop %d (by its angle %d), height %.9f / %.9f, radius^2 %.9f, half %d / %.3g\n", cr.cap, th, e.loop, want, e.alpha.toDouble() + e.beta.toDouble() * sk, along, r2, e.half, hside); }
      }
    }
  }
  std::printf("  %d points (%d on arcs inside caps, %d on arcs outside, %d within half a radian of a crossing, %d with a slanted axis), %d rays refused, %d wrong\n", points, onArcs, offArcs, nextToCrossing, slanted, refusedRays, wrong);
  CHECK(wrong == 0); CHECK(points >= 300); CHECK(onArcs >= 80 && offArcs >= 40 && nextToCrossing >= 40 && slanted >= 100);
}

static void testFinite() {
  std::printf("[finite cylinders: blind holes]\n");
  const NurbsSolid sph = solidOfRevolution(halfCircleXZ(q(3, 2)), O, EZ), cyl = solidOfRevolution(polyline({v3(q(1), q(0), q(0)), v3(q(1), q(0), q(2))}), O, EZ);
  const NurbsSolid box = extrusionSolid(polyline({v3(q(0), q(0), q(0)), v3(q(2), q(0), q(0)), v3(q(2), q(3), q(0)), v3(q(0), q(3), q(0)), v3(q(0), q(0), q(0))}), v3(q(0), q(0), q(5)));
  const MixedSolid aSph = toMixed(BallSolid{Sphere{O, q(9, 4)}}), aCyl = toMixed(CylinderSolid{Cylinder{O, EZ, q(1)}, q(0), q(2)}), aBox = toMixed(makeBox(q(0), q(0), q(0), q(2), q(3), q(5)));
  struct T { const char* name; const NurbsSolid* s; const MixedSolid* a; CylinderSolid c; double want; };
  for (const T& t : {T{"box, blind hole from the top", &box, &aBox, CylinderSolid{Cylinder{v3(q(1), q(3, 2), q(0)), EZ, q(1, 4)}, q(3), q(7)}, PI / 2},
                     T{"box, pocket inside", &box, &aBox, CylinderSolid{Cylinder{v3(q(1), q(3, 2), q(0)), EZ, q(1, 4)}, q(1), q(4)}, 3 * PI / 4},
                     T{"box, hole ending on the bottom", &box, &aBox, CylinderSolid{Cylinder{v3(q(1), q(3, 2), q(0)), EZ, q(1, 4)}, q(0), q(2)}, PI / 2},
                     T{"box, blind cross hole", &box, &aBox, CylinderSolid{Cylinder{v3(q(0), q(3, 2), q(5, 2)), EX, q(1)}, q(-1), q(1)}, PI},
                     T{"box, slanted blind hole", &box, &aBox, CylinderSolid{Cylinder{v3(q(1), q(3, 2), q(5)), v3(q(1), q(0), q(4)), q(1, 4)}, q(-1, 2), q(1)}, -1},
                     T{"ball, finite skew cylinder", &sph, &aSph, CylinderSolid{Cylinder{v3(q(1, 2), q(1, 3), q(0)), v3(q(1), q(2), q(2)), q(1, 4)}, q(-1, 6), q(1)}, -1},
                     T{"ball, short cylinder inside", &sph, &aSph, CylinderSolid{Cylinder{v3(q(1, 4), q(0), q(0)), v3(q(1), q(1), q(1)), q(1, 4)}, q(-1, 3), q(1, 3)}, PI / 4 * 2 * std::sqrt(3.0) / 3},
                     T{"ball, coaxial blind hole", &sph, &aSph, CylinderSolid{Cylinder{O, EZ, q(1, 4)}, q(0), q(5)}, 2 * PI / 3 * (3.375 - std::pow(2.0, 1.5))},
                     T{"cylinder, blind cross hole", &cyl, &aCyl, CylinderSolid{Cylinder{v3(q(0), q(0), q(1)), EX, q(1, 4)}, q(0), q(3)}, -1},
                     T{"cylinder, blind hole from the top", &cyl, &aCyl, CylinderSolid{Cylinder{v3(q(1, 4), q(0), q(0)), EZ, q(1, 16)}, q(1), q(3)}, PI / 16}}) {
    const double kernel = volume(boolean(*t.a, toMixed(t.c), Op::Intersection)); const CylinderSolidSplit s = splitByCylinderSolid(*t.s, t.c);
    std::printf("  %-34s inside %.9f (kernel %.9f)\n", t.name, s.volumeInside, kernel);
    CHECK(near(s.volumeInside, kernel, 1e-7)); if (t.want >= 0) { CHECK(near(s.volumeInside, t.want)); } CHECK(near(s.volumeInside + s.volumeOutside, volume(*t.s)));
  }
  // the bound far above everything: the infinite cylinder; far below: nothing
  { const Cylinder c{v3(q(1, 2), q(1, 3), q(0)), v3(q(1), q(2), q(2)), q(1, 4)}; const double all = splitByCylinder(sph, c).volumeInside;
    CHECK(near(splitByCylinderBelow(sph, c, q(9)).volumeInside, all)); CHECK(near(splitByCylinderBelow(sph, c, q(-9)).volumeInside, 0, 1e-9));
    // and cut in two at any height: the two parts add up
    const double lo = splitByCylinderSolid(sph, CylinderSolid{c, q(-9), q(1, 7)}).volumeInside, hi = splitByCylinderSolid(sph, CylinderSolid{c, q(1, 7), q(9)}).volumeInside; CHECK(near(lo + hi, all)); CHECK(lo > 0.1 && hi > 0.1); }
  // refused: the end of the cylinder crosses a cap of the solid inside the cylinder (a slanted hole that ends in the top face)
  { bool threw = false; try { splitByCylinderBelow(box, Cylinder{v3(q(1), q(3, 2), q(5)), v3(q(1), q(0), q(4)), q(1, 4)}, q(0)); } catch (const ncut_detail::Unsupported&) { threw = true; } CHECK(threw); }
}

// A cylinder whose rim turns sharply in the middle of a slab (found by running the random test with another compiler,
// which draws the numbers of one expression in another order): the fixed rule in x missed 0.04 rad of the rim's turn
// round the axis, and the volume inside came out up to 1% wrong and moved with the origin chosen on the axis. With the
// adaptive rule: the same volume for three origins on the axis, and nothing between two ends where the cylinder is
// outside the solid.
static void testSharpTurn() {
  std::printf("[a rim that turns sharply inside a slab]\n");
  std::mt19937 rng(14142);
  auto rq = [&](int lo, int hi, int den) { return q((long long)(rng() % (unsigned)((hi - lo) * den + 1)) + (long long)lo * den, den); };
  std::vector<V3> p; std::vector<Q> w;
  for (int i = 0; i < 5; ++i) { const double a = 2 * PI * i / 5; const Q r = q(1) + rq(-1, 1, 8) * q(1, 4);
    p.push_back(v3(q(3) + r * Q::fromDouble(std::round(std::cos(a) * 64) / 64), q(0), r * Q::fromDouble(std::round(std::sin(a) * 64) / 64))); w.push_back(q(1)); }
  p.push_back(p[0]); w.push_back(w[0]);
  const NurbsSolid s = solidOfRevolution(NurbsCurve::make(2, {q(0), q(0), q(0), q(1), q(2), q(3), q(4), q(4), q(4)}, p, w), O, EZ);
  const double total = volume(s); const V3 c0 = v3(q(4), q(-5, 6), q(-1)), dir = v3(q(4, 3), q(1, 3), q(-1, 3));
  double v[3]; int k = 0;
  for (const Q& sh : {q(0), q(-3), q(5)}) { const CylinderSplit sp = splitByCylinder(s, Cylinder{c0 + dir * sh, dir, q(1, 4)}); v[k++] = sp.volumeInside; CHECK(near(sp.volumeInside + sp.volumeOutside, total, 1e-9)); CHECK(sp.rimLoops == 1); }
  std::printf("  inside, for three origins on the axis: %.9f %.9f %.9f (the solid: %.9f)\n", v[0], v[1], v[2], total);
  CHECK(std::fabs(v[1] - v[0]) < 1e-8 && std::fabs(v[2] - v[0]) < 1e-8); CHECK(std::fabs(v[0] - 2.210643284) < 1e-7);
  const CylinderSolidSplit fs = splitByCylinderSolid(s, CylinderSolid{Cylinder{c0, dir, q(1, 4)}, q(-1, 8), q(1, 8)});
  std::printf("  between two ends where the cylinder is outside the solid: %.3e\n", fs.volumeInside);
  CHECK(std::fabs(fs.volumeInside) < 1e-8);
}

static void testRandom() {
  std::printf("[random solids and cylinders: the display mesh]\n");
  std::mt19937 rng(14142);
  auto rq = [&](int lo, int hi, int den) { return q((long long)(rng() % (unsigned)((hi - lo) * den + 1)) + (long long)lo * den, den); };
  int done = 0, bad = 0, refused = 0, cutting = 0, capCuts = 0, finite = 0, finiteRefused = 0, loopsChecked = 0, loopsMany = 0, facesChecked = 0, facesRefused = 0; double worst = 0, worstSum = 0, worstFinite = 0, finiteSum = 0;
  for (int it = 0; it < 6; ++it) {  // (about 13 s per cylinder)
    const int n = 5 + it % 3; std::vector<V3> p; std::vector<Q> w;
    for (int i = 0; i < n; ++i) { const double a = 2 * PI * i / n; const Q r = q(1) + rq(-1, 1, 8) * q(1, 4);
      p.push_back(v3(q(3) + r * Q::fromDouble(std::round(std::cos(a) * 64) / 64), q(0), r * Q::fromDouble(std::round(std::sin(a) * 64) / 64))); w.push_back(it % 2 ? rq(0, 1, 2) + q(1, 2) : q(1)); }
    p.push_back(p[0]); w.push_back(w[0]);
    std::vector<Q> k = {q(0), q(0), q(0)}; for (int i = 1; i <= n - 2; ++i) k.push_back(q(i)); for (int i = 0; i < 3; ++i) k.push_back(q(n - 1));
    const NurbsCurve c = NurbsCurve::make(2, k, p, w);
    const bool rev = it % 2 == 0; const V3 ext = v3(q(0), q(3), q(0));
    const NurbsSolid s = rev ? solidOfRevolution(c, O, EZ) : extrusionSolid(c, ext);
    const DisplayMesh d = tessellate(s, 40); const double total = volume(s);
    for (int j = 0; j < 2; ++j) {
      // a cylinder through the neighbourhood of the profile; for the extrusions one roughly along the bar (through the caps) and one across it
      const Q r = q(1, 4) + rq(0, 1, 4) * q(1, 2);
      const V3 c0 = v3(q(3) + rq(-1, 1, 6), rev ? rq(-1, 1, 6) : q(3, 2) + rq(-1, 1, 6) * q(1, 4), rq(-1, 1, 6)), dir = v3(rq(-1, 1, 3) + q(j ? 2 : 0), rev ? rq(-1, 1, 3) : (j ? q(0) : q(3)), rq(-1, 1, 3) + q(j || !rev ? 0 : 2));
      const Cylinder cy{c0, dir, r * r};
      CylinderSplit sp; try { sp = splitByCylinder(s, cy); } catch (const ncut_detail::Unsupported& e) { ++refused; std::printf("    %d.%d refused: %s\n", it, j, e.what()); continue; }
      const double ref = refereeInside(d, cy), e = std::fabs(sp.volumeInside - ref) / total, es = std::fabs(sp.volumeInside + sp.volumeOutside - total) / total;
      worst = std::max(worst, e); worstSum = std::max(worstSum, es); ++done; cutting += sp.cuts; capCuts += sp.capsCrossed > 0;
      // (the faces only for the first solid: slow - an arrangement with a second curve on every patch, about 40 s a cylinder)
      if (it < 2) { try { const CylinderFaces f = cylinderFaces(s, cy); const int rf = refereeFaces(d, cy); ++facesChecked; if (f.faces != rf) { ++bad; std::printf("    %d.%d: %d faces, the grid says %d\n", it, j, f.faces, rf); } } catch (const ncut_detail::Unsupported& e) { ++facesRefused; std::printf("    %d.%d faces refused: %s\n", it, j, e.what()); } }
      if (sp.rimLoops >= 0) { const int ref2 = refereeLoops(d, cy); ++loopsChecked; loopsMany += sp.rimLoops >= 2; if (sp.rimLoops != ref2) { ++bad; std::printf("    %d.%d: %d loops, the mesh says %d\n", it, j, sp.rimLoops, ref2); } }
      if (j == 1 && it < 2) {  // the same cylinder cut short at both ends (two more arrangements with two cuts each: slow)
        const Q h0 = rq(-1, 0, 4) * q(1, 2), h1 = rq(0, 1, 4) * q(1, 2) + q(1, 8); const double al = std::sqrt(dot(dir, dir).toDouble());
        try { const CylinderSolidSplit fs = splitByCylinderSolid(s, CylinderSolid{cy, h0, h1}); const double fref = refereeInside(d, cy, h0.toDouble() * al, h1.toDouble() * al), fe = std::fabs(fs.volumeInside - fref) / std::max(fref, 0.001 * total);  // relative to the piece itself
          ++finite; finiteSum += fs.volumeInside / total; worstFinite = std::max(worstFinite, fe); if (fe > 0.02) { ++bad; std::printf("    %d.%d finite: inside %.6f, the mesh says %.6f\n", it, j, fs.volumeInside, fref); } }
        catch (const ncut_detail::Unsupported& e) { ++finiteRefused; std::printf("    %d.%d finite refused: %s\n", it, j, e.what()); }
      }
      if (e > 0.01 || es > 1e-8) { ++bad; std::printf("    %d.%d: inside %.6f, the mesh says %.6f (total %.6f); sum - total %.2e\n", it, j, sp.volumeInside, ref, total, sp.volumeInside + sp.volumeOutside - total); }
    }
  }
  std::printf("  %d cylinders (%d cut the boundary, %d cut a cap), %d refused, %d wrong; worst difference from the mesh %.4f of the solid, worst (inside + outside - total) %.1e\n", done, cutting, capCuts, refused, bad, worst, worstSum);
  std::printf("  %d finite cylinders, %d refused; worst difference from the mesh %.4f of the piece (the pieces hold %.4f of the solid on average)\n", finite, finiteRefused, worstFinite, finite ? finiteSum / finite : 0.0);
  std::printf("  the loops of the rim agree with the mesh for %d cylinders (%d with two or more loops)\n", loopsChecked, loopsMany);
  std::printf("  the faces of the cylinder's part agree with the grid for %d cylinders, %d refused\n", facesChecked, facesRefused);
  CHECK(bad == 0); CHECK(loopsChecked >= 6); CHECK(facesChecked >= 1); CHECK(facesRefused == 0); CHECK(refused <= 1); CHECK(cutting >= 8); CHECK(capCuts >= 2); CHECK(finite >= 2);
  // (Whether the two pieces hold any volume depends on the order in which the compiler draws the random numbers of one
  // expression: with g++ they do, with clang both lie outside the solid. Pieces that hold volume are checked in testFinite.)
  CHECK(finiteSum > -1e-9 * finite);
}

// An argument 1, 2 or 3 runs a third of the suite (under the sanitizers the whole takes more than two hours); none: all.
int main(int argc, char** argv) {
  const int part = argc > 1 ? std::atoi(argv[1]) : 0;
  if (part == 0 || part == 1) { testKnown(); testLoops(); testFaces(); }
  if (part == 0 || part == 2) { testCapArcs(); testDegenerate(); testFinite(); testSharpTurn(); }
  if (part == 0 || part == 3) testRandom();
  std::printf("\n%d checks, %d failed\n", g_checks, g_fail);
  return g_fail ? 1 : 0;
}
