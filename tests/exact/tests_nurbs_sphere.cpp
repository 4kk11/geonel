// tests_nurbs_sphere.cpp — a NURBS solid and a ball (nurbs_sphere.hpp): the volume inside and outside the ball.
// Referees: the lens formula for two balls, fractions of a ball at a face / an edge of a box, the kernel's own Boolean
// of the same shapes given as analytic solids, and the display mesh (triangles clipped by the ball + ray casting).
#include "geonel/exact/nurbs_sphere.hpp"
#include "geonel/exact/nurbs_mesh.hpp"
#include <algorithm>
#include <cstdio>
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
static const V3 EX = v3(q(1), q(0), q(0));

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

// ---- the referee for solids without a formula (doubles, good to a percent or so): the mesh's triangles inside the
// ball (those across the sphere are divided) + the part of the sphere inside the mesh (equal-area samples, ray casting)
struct P3 { double x, y, z; };
static double refereeInside(const DisplayMesh& d, const V3& cq, double r, double* areaOut = nullptr) {
  const P3 C{cq[0].toDouble(), cq[1].toDouble(), cq[2].toDouble()}; double flux = 0;
  auto in = [&](const P3& a) { return (a.x - C.x) * (a.x - C.x) + (a.y - C.y) * (a.y - C.y) + (a.z - C.z) * (a.z - C.z) < r * r; };
  std::function<void(P3, P3, P3, int)> tri = [&](P3 a, P3 b, P3 c, int depth) {
    const int k = in(a) + in(b) + in(c);
    if (k != 0 && k != 3 && depth < 5) { const P3 ab{(a.x + b.x) / 2, (a.y + b.y) / 2, (a.z + b.z) / 2}, bc{(b.x + c.x) / 2, (b.y + c.y) / 2, (b.z + c.z) / 2}, ca{(c.x + a.x) / 2, (c.y + a.y) / 2, (c.z + a.z) / 2};
      tri(a, ab, ca, depth + 1); tri(ab, b, bc, depth + 1); tri(ca, bc, c, depth + 1); tri(ab, bc, ca, depth + 1); return; }
    if (!in(P3{(a.x + b.x + c.x) / 3, (a.y + b.y + c.y) / 3, (a.z + b.z + c.z) / 3})) return;
    const double u[3] = {b.x - a.x, b.y - a.y, b.z - a.z}, v[3] = {c.x - a.x, c.y - a.y, c.z - a.z};
    flux += ((a.x - C.x) * (u[1] * v[2] - u[2] * v[1]) + (a.y - C.y) * (u[2] * v[0] - u[0] * v[2]) + (a.z - C.z) * (u[0] * v[1] - u[1] * v[0])) / 2;
  };
  for (size_t i = 0; i + 8 < d.pos.size(); i += 9) { const double* p = &d.pos[i]; tri({p[0], p[1], p[2]}, {p[3], p[4], p[5]}, {p[6], p[7], p[8]}, 0); }
  const int NZ = 48, NP = 96; int hit = 0;
  for (int i = 0; i < NZ; ++i) for (int j = 0; j < NP; ++j) {
    const double z = -1 + 2 * (i + 0.5) / NZ, ph = 2 * PI * (j + 0.37) / NP, s = std::sqrt(1 - z * z);
    hit += meshInside(d, C.x + r * s * std::cos(ph), C.y + r * s * std::sin(ph), C.z + r * z, 0.8131, 0.3719, 0.4477) > 0;
  }
  const double area = 4 * PI * r * r * hit / (NZ * NP); if (areaOut) *areaOut = area;
  return (flux + r * area) / 3;
}
static double lens(double r1, double r2, double d) {
  if (d >= r1 + r2) return 0;
  if (d <= std::fabs(r1 - r2)) return 4 * PI * std::pow(std::min(r1, r2), 3) / 3;
  return PI * (r1 + r2 - d) * (r1 + r2 - d) * (d * d + 2 * d * (r1 + r2) - 3 * (r1 - r2) * (r1 - r2)) / (12 * d);
}
// the torus (R = 2, r = 1/2, axis z) inside a ball of radius Rb at its centre: rings 2 pi rho dA over the tube's disc,
// in polar coordinates about the tube's centre, the radial integral in closed form between the ball's crossings
static double torusBallAtCentre(double Rb, int N = 400000) {
  double tot = 0;
  for (int i = 0; i < N; ++i) {
    const double th = 2 * PI * (i + 0.5) / N, c = std::cos(th), s = std::sin(th), disc = 4 * c * c - (4 - Rb * Rb); std::vector<double> pts{0, 0.5};
    if (disc >= 0) for (double u : {-2 * c - std::sqrt(disc), -2 * c + std::sqrt(disc)}) if (u > 0 && u < 0.5) pts.push_back(u);
    std::sort(pts.begin(), pts.end());
    for (size_t k = 0; k + 1 < pts.size(); ++k) { const double a = pts[k], b = pts[k + 1], m = (a + b) / 2, rho = 2 + m * c, z = m * s;
      if (rho * rho + z * z < Rb * Rb) tot += 2 * PI * ((b * b - a * a) + c * (b * b * b - a * a * a) / 3); }
  }
  return tot * 2 * PI / N;
}
static bool refuses(const NurbsSolid& s, const Sphere& b) { try { splitBySphere(s, b); } catch (const ncut_detail::Unsupported&) { return true; } return false; }

// ---- the referee for the number of loops of the rim: the triangles of the solid's mesh that have corners on both sides
// of the sphere form one band per loop; the triangles of a band are joined through the points where their sides cross the sphere (doubles; the mesh must be fine
// compared with the distance between two loops)
static int refereeLoops(const DisplayMesh& d, const V3& cq, double r) {
  const double C[3] = {cq[0].toDouble(), cq[1].toDouble(), cq[2].toDouble()}; std::map<std::array<long long, 3>, int> id; std::vector<int> uf;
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
    auto inside = [&](const double* p) { return (p[0] - C[0]) * (p[0] - C[0]) + (p[1] - C[1]) * (p[1] - C[1]) + (p[2] - C[2]) * (p[2] - C[2]) < r * r; };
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
// the closed curves in which the sphere enters and leaves the solid, counted exactly from the arrangements
static void testLoops() {
  std::printf("[the loops of the rim]\n");
  const NurbsSolid sph = solidOfRevolution(halfCircleXZ(q(3, 2)), O, EZ), tor = solidOfRevolution(circleXZ(q(2), q(0), q(1, 2)), O, EZ);
  const NurbsSolid box = extrusionSolid(polyline({v3(q(0), q(0), q(0)), v3(q(2), q(0), q(0)), v3(q(2), q(3), q(0)), v3(q(0), q(3), q(0)), v3(q(0), q(0), q(0))}), v3(q(0), q(0), q(5)));
  const DisplayMesh mSph = tessellate(sph, 64), mTor = tessellate(tor, 64), mBox = tessellate(box, 64);
  struct T { const char* name; const NurbsSolid* s; const DisplayMesh* m; V3 c; Q r; int want; };
  for (const T& t : {T{"sphere, ball", &sph, &mSph, v3(q(1), q(1), q(1)), q(1), 1}, T{"sphere, ball across the pole", &sph, &mSph, v3(q(1, 9), q(0), q(2)), q(3, 4), 1}, T{"sphere, ball on the axis", &sph, &mSph, v3(q(0), q(0), q(2)), q(3, 4), 1},
                     T{"sphere, apart", &sph, &mSph, v3(q(4), q(0), q(1)), q(1), 0}, T{"sphere, ball inside", &sph, &mSph, O, q(1), 0}, T{"torus, ball on the tube", &tor, &mTor, v3(q(2), q(0), q(1, 2)), q(3, 4), 1},
                     T{"torus, ball inside the tube", &tor, &mTor, v3(q(2), q(0), q(0)), q(1, 4), 0}, T{"torus, ball round the tube", &tor, &mTor, v3(q(2), q(0), q(0)), q(1), 2}, T{"torus, ball at the centre", &tor, &mTor, O, q(2), 2},
                     T{"torus, ball over the hole", &tor, &mTor, v3(q(0), q(0), q(1, 4)), q(7, 4), 2}, T{"torus, ball across the hole", &tor, &mTor, v3(q(1, 2), q(0), q(0)), q(9, 4), 1}, T{"box, ball on a wall", &box, &mBox, v3(q(2), q(3, 2), q(5, 2)), q(1), 1},
                     T{"box, ball on an edge", &box, &mBox, v3(q(2), q(3), q(5, 2)), q(1), 1}, T{"box, ball through two walls", &box, &mBox, v3(q(1), q(3, 2), q(5, 2)), q(5, 4), 2}, T{"box, ball through four walls", &box, &mBox, v3(q(1), q(3, 2), q(5, 2)), q(7, 4), 4}}) {
    const SphereSplit s = splitBySphere(*t.s, Sphere{t.c, t.r * t.r}); const int ref = refereeLoops(*t.m, t.c, t.r.toDouble());
    std::printf("  %-30s loops %d (the mesh says %d)\n", t.name, s.rimLoops, ref);
    CHECK(s.rimLoops == t.want); CHECK(ref == t.want); CHECK(s.rimSimple);
  }
  // patches that run a shared edge in opposite directions: the same answers (the points on such an edge are matched in reverse)
  { const NurbsSolid tr = withReversedPatches(tor, {1, 3, 4, 6, 9, 11, 12, 14}), sr = withReversedPatches(sph, {1, 2, 4, 7}); int n = 0;  // (every second patch, like a chess board)
    for (const T& t : {T{"", &tor, &mTor, v3(q(2), q(0), q(0)), q(1), 2}, T{"", &tor, &mTor, O, q(2), 2}, T{"", &tor, &mTor, v3(q(1, 2), q(0), q(0)), q(9, 4), 1}, T{"", &tor, &mTor, v3(q(2), q(1, 3), q(1, 2)), q(3, 4), 1},
                       T{"", &tor, &mTor, v3(q(1), q(1), q(1, 5)), q(3, 2), 2}, T{"", &sph, &mSph, v3(q(1), q(1), q(1)), q(1), 1}, T{"", &sph, &mSph, v3(q(1, 9), q(0), q(2)), q(3, 4), 1}, T{"", &sph, &mSph, v3(q(1, 5), q(1, 7), q(0)), q(8, 5), -1},
                       // small balls centred on an edge between two patches: the loop crosses that edge twice
                       T{"", &tor, &mTor, v3(q(6, 5), q(8, 5), q(1, 2)), q(1, 4), 1}, T{"", &tor, &mTor, v3(q(3, 2), q(2), q(0)), q(1, 4), 1}, T{"", &tor, &mTor, v3(q(5, 2), q(0), q(0)), q(1, 3), 1}, T{"", &sph, &mSph, v3(q(9, 10), q(6, 5), q(0)), q(1, 3), 1}}) {
      const SphereSplit a = splitBySphere(*t.s, Sphere{t.c, t.r * t.r}), b = splitBySphere(t.s == &tor ? tr : sr, Sphere{t.c, t.r * t.r});
      if (t.want >= 0) { CHECK(a.rimLoops == t.want); }
      CHECK(b.rimLoops == a.rimLoops); CHECK(b.rimSimple); CHECK(near(a.volumeInside, b.volumeInside)); CHECK(refereeLoops(*t.m, t.c, t.r.toDouble()) == a.rimLoops); ++n; }
    std::printf("  %d balls against solids with reversed patches: the same loops and volumes\n", n); }
  // across the caps: the arcs of the circle inside a cap join the points where it crosses the cap's edges; a circle
  // inside a cap is a loop of its own (the expected numbers are what the mesh says: -1 leaves it to the mesh alone)
  { const NurbsSolid cyl = solidOfRevolution(polyline({v3(q(1), q(0), q(0)), v3(q(1), q(0), q(2))}), O, EZ); const DisplayMesh mCyl = tessellate(cyl, 64); int n = 0;
    for (const T& t : {T{"", &box, &mBox, v3(q(1), q(1), q(5)), q(1, 2), 1}, T{"", &box, &mBox, v3(q(2), q(1), q(5)), q(1, 2), 1}, T{"", &box, &mBox, v3(q(2), q(3), q(5)), q(1), 1}, T{"", &box, &mBox, v3(q(1), q(3, 2), q(5, 2)), q(11, 4), 4},
                       T{"", &box, &mBox, v3(q(1), q(3, 2), q(19, 4)), q(1, 2), 1}, T{"", &box, &mBox, v3(q(1), q(3, 2), q(5, 2)), q(13, 5), -1}, T{"", &box, &mBox, v3(q(1, 2), q(1), q(1, 3)), q(3, 2), -1}, T{"", &cyl, &mCyl, v3(q(1), q(1, 3), q(2)), q(3, 4), 1},
                       T{"", &cyl, &mCyl, v3(q(1, 3), q(1, 5), q(1)), q(6, 5), -1}, T{"", &cyl, &mCyl, v3(q(1, 3), q(1, 4), q(2)), q(1, 2), 1}, T{"", &cyl, &mCyl, v3(q(0), q(1, 7), q(1)), q(5, 4), -1}}) {
      const SphereSplit s = splitBySphere(*t.s, Sphere{t.c, t.r * t.r}); const int ref = refereeLoops(*t.m, t.c, t.r.toDouble());
      if (t.want >= 0) { CHECK(s.rimLoops == t.want); }
      CHECK(s.rimLoops == ref); CHECK(s.capsCrossed >= 1); CHECK(s.rimSimple); ++n; if (s.rimLoops != ref) std::printf("    ball %d: %d loops, the mesh says %d\n", n, s.rimLoops, ref); }
    std::printf("  %d balls across caps: the loops agree with the mesh\n", n); }
}

// ---- the referee for the faces of the sphere's part: points of the sphere on a grid of latitude and longitude (about a
// skew axis), tested against the solid by ray casting through its mesh; the pieces are the groups of neighbouring
// inside points (doubles; the grid must be fine compared with the pieces and the gaps between them)
static int refereeFaces(const DisplayMesh& d, const V3& cq, double r, int NP = 96) {
  const int NZ = NP / 2; const double C[3] = {cq[0].toDouble(), cq[1].toDouble(), cq[2].toDouble()};
  const double wz[3] = {0.3712 / 0.9997, -0.5391 / 0.9997, 0.7561 / 0.9997}; double ux[3] = {0, wz[2], -wz[1]}; const double ul = std::sqrt(ux[1] * ux[1] + ux[2] * ux[2]); for (double& x : ux) x /= ul;
  const double vy[3] = {wz[1] * ux[2] - wz[2] * ux[1], wz[2] * ux[0] - wz[0] * ux[2], wz[0] * ux[1] - wz[1] * ux[0]};
  std::vector<char> in((size_t)NZ * NP); std::vector<int> uf((size_t)NZ * NP);
  for (int i = 0; i < NZ; ++i) for (int j = 0; j < NP; ++j) {
    const double th = PI * (i + 0.5) / NZ, ph = 2 * PI * j / NP, a = std::sin(th) * std::cos(ph), b = std::sin(th) * std::sin(ph), c = std::cos(th);
    in[(size_t)i * NP + j] = meshInside(d, C[0] + r * (a * ux[0] + b * vy[0] + c * wz[0]), C[1] + r * (a * ux[1] + b * vy[1] + c * wz[1]), C[2] + r * (a * ux[2] + b * vy[2] + c * wz[2]), 0.8131, 0.3719, 0.4477) > 0;
    uf[(size_t)i * NP + j] = i * NP + j;
  }
  std::function<int(int)> find = [&](int x) { while (uf[x] != x) x = uf[x] = uf[uf[x]]; return x; };
  auto join = [&](int a, int b) { if (in[a] && in[b]) uf[find(a)] = find(b); };
  for (int i = 0; i < NZ; ++i) for (int j = 0; j < NP; ++j) { join(i * NP + j, i * NP + (j + 1) % NP); if (i + 1 < NZ) join(i * NP + j, (i + 1) * NP + j); }
  for (int j = 0; j + 1 < NP; ++j) { join(j, j + 1 + NP / 2 < NP ? j + NP / 2 : (j + NP / 2) % NP); join((NZ - 1) * NP + j, (NZ - 1) * NP + (j + NP / 2) % NP); }  // across the two poles
  int n = 0; for (int i = 0; i < NZ * NP; ++i) n += in[i] && find(i) == i;
  return n;
}

// the part of the sphere inside the solid as faces: their number and the Euler characteristic, exactly
static void testFaces() {
  std::printf("[the faces of the sphere's part]\n");
  const NurbsSolid sph = solidOfRevolution(halfCircleXZ(q(3, 2)), O, EZ), tor = solidOfRevolution(circleXZ(q(2), q(0), q(1, 2)), O, EZ);
  const NurbsSolid box = extrusionSolid(polyline({v3(q(0), q(0), q(0)), v3(q(2), q(0), q(0)), v3(q(2), q(3), q(0)), v3(q(0), q(3), q(0)), v3(q(0), q(0), q(0))}), v3(q(0), q(0), q(5)));
  const DisplayMesh mSph = tessellate(sph, 64), mTor = tessellate(tor, 64), mBox = tessellate(box, 64);
  struct T { const char* name; const NurbsSolid* s; const DisplayMesh* m; V3 c; Q r; int faces; long long chi; int grid = 96; };
  for (const T& t : {T{"sphere, ball: a disc", &sph, &mSph, v3(q(1), q(1), q(1)), q(1), 1, 1}, T{"sphere, ball across the pole", &sph, &mSph, v3(q(1, 9), q(0), q(2)), q(3, 4), 1, 1}, T{"sphere, ball on the axis", &sph, &mSph, v3(q(0), q(0), q(2)), q(3, 4), 1, 1},
                     T{"sphere, apart: nothing", &sph, &mSph, v3(q(4), q(0), q(1)), q(1), 0, 0}, T{"sphere, ball inside: the whole sphere", &sph, &mSph, O, q(1), 1, 2}, T{"sphere, a larger ball: a disc", &sph, &mSph, v3(q(1), q(1, 2), q(1, 3)), q(2), 1, 1},
                     T{"torus, ball on the tube: a disc", &tor, &mTor, v3(q(2), q(0), q(1, 2)), q(3, 4), 1, 1}, T{"torus, ball inside the tube", &tor, &mTor, v3(q(2), q(0), q(0)), q(1, 4), 1, 2}, T{"torus, ball round the tube: two discs", &tor, &mTor, v3(q(2), q(0), q(0)), q(1), 2, 2},
                     T{"torus, ball at the centre: a band", &tor, &mTor, O, q(2), 1, 0}, T{"torus, ball over the hole: a band", &tor, &mTor, v3(q(0), q(0), q(1, 4)), q(7, 4), 1, 0}, T{"torus, ball across the hole", &tor, &mTor, v3(q(1, 2), q(0), q(0)), q(9, 4), 1, 1},
                     T{"box, ball on a wall: a disc", &box, &mBox, v3(q(2), q(3, 2), q(5, 2)), q(1), 1, 1}, T{"box, ball on an edge", &box, &mBox, v3(q(2), q(3), q(5, 2)), q(1), 1, 1}, T{"box, ball through two walls: a band", &box, &mBox, v3(q(1), q(3, 2), q(5, 2)), q(5, 4), 1, 0},
                     T{"box, ball through four walls: a band with two more holes", &box, &mBox, v3(q(1), q(3, 2), q(5, 2)), q(7, 4), 1, -2}}) {
    const SphereFaces f = sphereFaces(*t.s, Sphere{t.c, t.r * t.r}); const int ref = refereeFaces(*t.m, t.c, t.r.toDouble(), t.grid);
    std::printf("  %-42s faces %d (the grid says %d), loops %d, chi %lld, meridian planes %d\n", t.name, f.faces, ref, f.loops, f.chi, f.planes);
    if (t.faces >= 0) { CHECK(f.faces == t.faces); CHECK(f.chi == t.chi); }
    { long long chi = 0; std::vector<int> used(f.loops, 0); for (const auto& fl : f.faceLoops) { chi += 2 - (long long)fl.size(); for (int l : fl) ++used[l]; }  // every loop bounds exactly one face
      CHECK((int)f.faceLoops.size() == f.faces); CHECK(chi == f.chi); for (int u : used) CHECK(u == 1); }
    CHECK(ref == f.faces); CHECK(f.chi == 2LL * f.faces - f.loops);
  }
  // the loops of each face: two discs (one loop each), a band (two), a face with four holes (four)
  { auto sizes = [&](const NurbsSolid& s, const V3& c, const Q& r) { std::vector<size_t> v; for (const auto& fl : sphereFaces(s, Sphere{c, r * r}).faceLoops) v.push_back(fl.size()); std::sort(v.begin(), v.end()); return v; };
    CHECK(sizes(tor, v3(q(2), q(0), q(0)), q(1)) == std::vector<size_t>({1, 1})); CHECK(sizes(tor, O, q(2)) == std::vector<size_t>({2})); CHECK(sizes(box, v3(q(1), q(3, 2), q(5, 2)), q(7, 4)) == std::vector<size_t>({4}));
    CHECK(sizes(sph, O, q(1)) == std::vector<size_t>({0})); CHECK(sizes(sph, v3(q(4), q(0), q(1)), q(1)).empty()); CHECK(sizes(sph, v3(q(1), q(1), q(1)), q(1)) == std::vector<size_t>({1})); }
  // the sphere crosses caps: the rim runs along arcs of circles in the caps
  const NurbsSolid cyl = solidOfRevolution(polyline({v3(q(1), q(0), q(0)), v3(q(1), q(0), q(2))}), O, EZ); const DisplayMesh mCyl = tessellate(cyl, 64);
  for (const T& t : {T{"box, ball on the top cap: a disc", &box, &mBox, v3(q(1), q(1), q(5)), q(1, 2), 1, 1}, T{"box, ball on a cap's edge", &box, &mBox, v3(q(0), q(3, 2), q(5)), q(1, 2), 1, 1}, T{"box, ball on a corner", &box, &mBox, O, q(1), 1, 1},
                     T{"box, ball inside, cut off by a cap", &box, &mBox, v3(q(1), q(3, 2), q(1, 2)), q(3, 4), 1, 1}, T{"box, ball across a cap and two walls", &box, &mBox, v3(q(1), q(3, 2), q(0)), q(5, 4), 1, 1},
                     T{"box, ball through all six faces: two bands", &box, &mBox, v3(q(1), q(3, 2), q(5, 2)), q(13, 5), 2, 0}, T{"cylinder, ball on the axis at the top", &cyl, &mCyl, v3(q(0), q(0), q(2)), q(1, 2), 1, 1},
                     T{"cylinder, ball across the rim", &cyl, &mCyl, v3(q(4, 5), q(1, 3), q(2)), q(1, 2), 1, 1},
                     // (these need another pole than the first: the rim passes through it or opposite it, or a loop is too small for the planes about it;
                     // the last two need a finer grid for the referee: a face 0.1 across, a strip 0.02 wide)
                     T{"cylinder, ball centred on the rim", &cyl, &mCyl, v3(q(1), q(0), q(2)), q(1, 2), 1, 1}, T{"box, ball off centre through five faces", &box, &mBox, v3(q(9, 10), q(8, 5), q(12, 5)), q(27, 10), 3, 2},
                     T{"box, ball off centre: a disc and a band", &box, &mBox, v3(q(9, 10), q(8, 5), q(12, 5)), q(5, 2), 2, 1}, T{"box, ball near a corner of a cap: two discs", &box, &mBox, v3(q(1, 2), q(1), q(4)), q(2), 2, 2, 480},
                     T{"cylinder, ball inside across the bottom: a band", &cyl, &mCyl, v3(q(1, 4), q(1, 5), q(3, 4)), q(1), 1, 0, 960}}) {
    const SphereFaces f = sphereFaces(*t.s, Sphere{t.c, t.r * t.r}); const int ref = refereeFaces(*t.m, t.c, t.r.toDouble(), t.grid);
    std::printf("  %-42s faces %d (the grid says %d), loops %d, chi %lld, meridian planes %d\n", t.name, f.faces, ref, f.loops, f.chi, f.planes);
    CHECK(f.faces == t.faces); CHECK(f.chi == t.chi); CHECK(ref == f.faces); CHECK(f.chi == 2LL * f.faces - f.loops); CHECK((int)f.faceLoops.size() == f.faces);
    { std::vector<int> used(f.loops, 0); for (const auto& fl : f.faceLoops) for (int l : fl) ++used[l]; for (int u : used) CHECK(u == 1); }
  }
}

// the points in which a plane through the centre meets the circle on a cap (the part of sphereFaces for spheres across
// caps), one by one against doubles: the point lies on the sphere, the cap's plane and the plane; the arc that it is
// said to lie on is the one that its angle among the crossings' angles gives; its height and its side of the axis are
// those of the point
static void testCirclePoints() {
  std::printf("[the points of a plane on a cap's circle]\n");
  const NurbsSolid cyl = solidOfRevolution(polyline({v3(q(1), q(0), q(0)), v3(q(1), q(0), q(2))}), O, EZ);
  const NurbsSolid box = extrusionSolid(polyline({v3(q(0), q(0), q(0)), v3(q(2), q(0), q(0)), v3(q(2), q(3), q(0)), v3(q(0), q(3), q(0)), v3(q(0), q(0), q(0))}), v3(q(0), q(0), q(5)));
  struct T { const NurbsSolid* s; V3 c; Q r; };
  int points = 0, onArcs = 0, offArcs = 0, nextToCrossing = 0, refusedPlanes = 0, wrong = 0; std::mt19937 rng(424242);
  auto rq = [&](int lo, int hi) { return q((long long)(rng() % (unsigned)(hi - lo + 1)) + lo); };
  for (const T& t : {T{&box, v3(q(1), q(1), q(5)), q(1, 2)}, T{&box, v3(q(0), q(3, 2), q(5)), q(1, 2)}, T{&box, O, q(1)}, T{&box, v3(q(1), q(3, 2), q(0)), q(5, 4)}, T{&box, v3(q(1), q(3, 2), q(5, 2)), q(13, 5)},
                     T{&box, v3(q(1), q(16, 5), q(28, 5)), q(1)}, T{&box, v3(q(-1, 5), q(13, 5), q(27, 5)), q(7, 5)}, T{&box, v3(q(1, 2), q(1), q(4)), q(2)}, T{&box, v3(q(1, 5), q(-2, 5), q(5)), q(8, 5)},
                     T{&cyl, v3(q(0), q(0), q(2)), q(1, 2)}, T{&cyl, v3(q(4, 5), q(1, 3), q(2)), q(1, 2)}, T{&cyl, v3(q(1, 2), q(0), q(1)), q(6, 5)}}) {
    const Sphere S{t.c, t.r * t.r}; const SphereSplit sp = splitBySphere(*t.s, S); const std::vector<nsolid_detail::Edge> es = nsolid_detail::edgesOf(*t.s);
    for (const CapRim& cr : sp.capRims) {
      const NurbsSolid::Cap& c = t.s->caps[cr.cap]; const int nX = (int)cr.crossings.size();
      V3 e1; for (int j = 0; j < 3; ++j) { V3 ax(q(0), q(0), q(0)); ax[j] = q(1); e1 = cross(c.n, ax); if (!isZero(e1)) break; }
      const V3 e2 = cross(c.n, e1); const double l1 = std::sqrt(dot(e1, e1).toDouble()), l2 = std::sqrt(dot(e2, e2).toDouble());
      for (int it = 0; it < 24; ++it) {
        const V3 m = v3(rq(-5, 5), rq(-5, 5), rq(-5, 5)), ed = v3(rq(-3, 3), rq(-3, 3), rq(-3, 3)), h = v3(rq(-3, 3), rq(-3, 3), rq(-3, 3)); if (isZero(m)) continue;
        std::vector<nsph_detail::CirclePoint> xs; try { xs = nsph_detail::planeOnCapCircle(*t.s, es, S, cr, m); } catch (const ncut_detail::Unsupported&) { ++refusedPlanes; continue; }
        CHECK(xs.empty() || xs.size() == 2);
        for (const nsph_detail::CirclePoint& x : xs) {
          const double sk = std::sqrt(x.kappa.toDouble()); double X[3], rel[3], r2 = 0, onCap = 0, onPlane = 0, xa = 0, xb = 0, height = 0, hside = 0;
          for (int a = 0; a < 3; ++a) { X[a] = x.p0[a].toDouble() + x.sg * sk * x.d[a].toDouble(); rel[a] = X[a] - S.c[a].toDouble(); r2 += rel[a] * rel[a]; onCap += c.n[a].toDouble() * (X[a] - cr.cp[a].toDouble()); onPlane += m[a].toDouble() * rel[a];
            xa += (X[a] - cr.cp[a].toDouble()) * e1[a].toDouble(); xb += (X[a] - cr.cp[a].toDouble()) * e2[a].toDouble(); height += ed[a].toDouble() * rel[a]; hside += h[a].toDouble() * rel[a]; }
          ++points; bool ok = std::fabs(r2 - S.r2.toDouble()) < 1e-9 && std::fabs(onCap) < 1e-9 && std::fabs(onPlane) < 1e-9;
          const double th = std::atan2(xb / l2, xa / l1); int g = nX - 1; double nearest = 1e9;
          for (int i = 0; i < nX; ++i) { if (cr.crossings[i].angle < th) g = i; double dth = std::fabs(cr.crossings[i].angle - th); dth = std::min(dth, 2 * PI - dth); nearest = std::min(nearest, dth); }
          const int want = nX == 0 ? cr.freeLoop : cr.loopOfGap[g];
          if (nearest > 1e-6) { ok = ok && want == x.loop; (x.loop >= 0 ? onArcs : offArcs)++; nextToCrossing += nearest < 0.5; }
          const ExtraCrossing e = nsph_detail::crossingOf(x, S, ed, h);
          ok = ok && std::fabs(e.alpha.toDouble() + e.beta.toDouble() * std::sqrt(e.kappa.toDouble()) - height) < 1e-9 && e.loop == x.loop;
          if (std::fabs(hside) > 1e-9) ok = ok && e.half == (hside > 0 ? 1 : -1);
          if (!ok) { ++wrong; std::printf("    wrong: cap %d, angle %.4f, loop %d (by its angle %d), height %.9f / %.9f, half %d / %.3g\n", cr.cap, th, x.loop, want, e.alpha.toDouble() + e.beta.toDouble() * std::sqrt(e.kappa.toDouble()), height, e.half, hside); }
        }
      }
    }
  }
  std::printf("  %d points (%d on arcs inside caps, %d on arcs outside, %d within half a radian of a crossing), %d planes refused, %d wrong\n", points, onArcs, offArcs, nextToCrossing, refusedPlanes, wrong);
  CHECK(wrong == 0); CHECK(points >= 200); CHECK(onArcs >= 60 && offArcs >= 60 && nextToCrossing >= 40);
}

static void testKnown() {
  std::printf("[known volumes]\n");
  const NurbsSolid sph = solidOfRevolution(halfCircleXZ(q(3, 2)), O, EZ), tor = solidOfRevolution(circleXZ(q(2), q(0), q(1, 2)), O, EZ);
  const NurbsSolid cyl = solidOfRevolution(polyline({v3(q(1), q(0), q(0)), v3(q(1), q(0), q(2))}), O, EZ);
  const NurbsSolid box = extrusionSolid(polyline({v3(q(0), q(0), q(0)), v3(q(2), q(0), q(0)), v3(q(2), q(3), q(0)), v3(q(0), q(3), q(0)), v3(q(0), q(0), q(0))}), v3(q(0), q(0), q(5)));
  const NurbsSolid lbar = extrusionSolid(polyline({v3(q(0), q(0), q(0)), v3(q(3), q(0), q(0)), v3(q(3), q(1), q(0)), v3(q(1), q(1), q(0)), v3(q(1), q(2), q(0)), v3(q(0), q(2), q(0)), v3(q(0), q(0), q(0))}), v3(q(0), q(0), q(1)));
  // two balls: the lens formula
  struct B { V3 c; Q r; };
  for (const B& b : {B{v3(q(3, 2), q(1, 3), q(1, 5)), q(1)}, B{v3(q(1, 7), q(1, 5), q(1, 9)), q(1)}, B{v3(q(4), q(0), q(1)), q(1)}, B{v3(q(1), q(1), q(1)), q(1)}, B{v3(q(-1, 2), q(2, 3), q(-3, 4)), q(5, 4)},
                     B{v3(q(1, 4), q(-1, 5), q(1, 3)), q(3)}, B{v3(q(1, 9), q(0), q(2)), q(3, 4)}, B{v3(q(1, 10), q(-1, 10), q(-9, 5)), q(2, 3)}, B{v3(q(-2), q(1, 9), q(1, 7)), q(7, 4)}}) {
    SphereSplit s; try { s = splitBySphere(sph, Sphere{b.c, b.r * b.r}); } catch (const ncut_detail::Unsupported& e) { CHECK(false); std::printf("    refused (%g %g %g): %s\n", b.c[0].toDouble(), b.c[1].toDouble(), b.c[2].toDouble(), e.what()); continue; }
    const double want = lens(1.5, b.r.toDouble(), std::sqrt(dot(b.c, b.c).toDouble()));
    std::printf("  ball r = 3/2 and ball r = %-5g  inside %.9f (formula %.9f)  outside %.9f  cells %d / %d\n", b.r.toDouble(), s.volumeInside, want, s.volumeOutside, s.cellsInside, s.cellsOutside);
    CHECK(near(s.volumeInside, want)); CHECK(near(s.volumeInside + s.volumeOutside, volume(sph)));
  }
  // a ball centred on a face of the box: half of it; on an edge: a quarter; at the inner edge of the L bar: three quarters
  { const SphereSplit a = splitBySphere(box, Sphere{v3(q(2), q(3, 2), q(5, 2)), q(1)}); CHECK(near(a.volumeInside, 2 * PI / 3)); CHECK(near(a.volumeInside + a.volumeOutside, 30));
    const SphereSplit b = splitBySphere(box, Sphere{v3(q(2), q(3), q(5, 2)), q(1)}); CHECK(near(b.volumeInside, PI / 3)); CHECK(near(b.volumeOutside, 30 - PI / 3));
    const SphereSplit c = splitBySphere(lbar, Sphere{v3(q(1), q(1), q(1, 2)), q(4, 25)}); CHECK(near(c.volumeInside, PI * 0.064)); CHECK(near(c.volumeInside + c.volumeOutside, 4));
    const SphereSplit e = splitBySphere(box, Sphere{v3(q(1), q(1), q(2)), q(1, 4)}); CHECK(near(e.volumeInside, PI / 6)); CHECK(e.poleInside == 1); CHECK(e.cellsInside == 0);  // the ball inside the box
    const SphereSplit f = splitBySphere(box, Sphere{v3(q(1), q(1), q(2)), q(100)}); CHECK(near(f.volumeInside, 30)); CHECK(near(f.volumeOutside, 0, 1e-7)); CHECK(f.capsInside == 2);  // the box inside the ball
    std::printf("  box and L bar: half %.9f, quarter %.9f, three quarters %.9f, ball inside %.9f, box inside %.9f\n", a.volumeInside, b.volumeInside, c.volumeInside, e.volumeInside, f.volumeInside); }
  // against the kernel's own Boolean of the analytic solids
  const MixedSolid aTor = toMixed(TorusSolid{Torus{O, EZ, q(2), q(1, 2)}}), aCyl = toMixed(CylinderSolid{Cylinder{O, EZ, q(1)}, q(0), q(2)});
  struct K { const char* name; const NurbsSolid* n; const MixedSolid* a; V3 c; Q r; double eps; };
  for (const K& k : {K{"cylinder", &cyl, &aCyl, v3(q(1), q(0), q(1)), q(3, 4), 1e-7}, K{"cylinder", &cyl, &aCyl, v3(q(1, 3), q(1, 4), q(1)), q(4, 5), 1e-7}, K{"cylinder", &cyl, &aCyl, v3(q(0), q(0), q(1)), q(3), 1e-7},
                     K{"torus", &tor, &aTor, v3(q(2), q(0), q(1, 2)), q(1, 2), 1e-4}, K{"torus", &tor, &aTor, v3(q(1), q(1), q(0)), q(1), 1e-4}}) {
    const SphereSplit s = splitBySphere(*k.n, Sphere{k.c, k.r * k.r});
    const double want = volume(boolean(*k.a, toMixed(BallSolid{Sphere{k.c, k.r * k.r}}), Op::Intersection));
    std::printf("  %-8s and ball r = %-5g  inside %.9f (kernel %.9f)  outside %.9f\n", k.name, k.r.toDouble(), s.volumeInside, want, s.volumeOutside);
    CHECK(near(s.volumeInside, want, k.eps)); CHECK(near(s.volumeInside + s.volumeOutside, volume(*k.n)));
  }
}

static void testDegenerate() {
  std::printf("[degenerate positions]\n");
  const NurbsSolid sph = solidOfRevolution(halfCircleXZ(q(3, 2)), O, EZ);
  const NurbsSolid cyl = solidOfRevolution(polyline({v3(q(1), q(0), q(0)), v3(q(1), q(0), q(2))}), O, EZ);
  // refused: the same sphere; a radius that is not rational
  CHECK(refuses(sph, Sphere{O, q(9, 4)})); CHECK(refuses(sph, Sphere{O, q(2)}));
  // a sphere through a corner of a cap (the rim of the cylinder is one closed edge: its ends are such a corner), or on the cylinder's axis
  // so that it meets the cap in the rim itself
  CHECK(refuses(cyl, Sphere{v3(q(0), q(0), q(2)), q(1)}));
  // spheres across the caps: fractions of a ball at a cap of the box (half, a quarter at an edge, an eighth at a corner), a ball
  // with a segment cut off, and the cylinder against the kernel's Boolean
  { const NurbsSolid box = extrusionSolid(polyline({v3(q(0), q(0), q(0)), v3(q(2), q(0), q(0)), v3(q(2), q(3), q(0)), v3(q(0), q(3), q(0)), v3(q(0), q(0), q(0))}), v3(q(0), q(0), q(5)));
    struct T { V3 c; Q r; double want; int crossed; };
    for (const T& t : {T{v3(q(1), q(1), q(5)), q(1, 2), PI / 12, 1}, T{v3(q(1), q(1), q(0)), q(1, 2), PI / 12, 1}, T{v3(q(2), q(1), q(5)), q(1, 2), PI / 24, 1}, T{v3(q(2), q(3), q(5)), q(1), PI / 6, 1}, T{v3(q(0), q(0), q(0)), q(3, 2), 9 * PI / 16, 1},
                       T{v3(q(1), q(3, 2), q(19, 4)), q(1, 2), PI / 6 - PI * (1.0 / 16) * 1.25 / 3, 1}, T{v3(q(1), q(3, 2), q(5, 2)), q(11, 4), -1, 2}, T{v3(q(1), q(3, 2), q(21, 4)), q(1, 2), PI * (1.0 / 16) * 1.25 / 3, 1}}) {
      const SphereSplit s = splitBySphere(box, Sphere{t.c, t.r * t.r});
      if (t.want >= 0) { CHECK(near(s.volumeInside, t.want)); }
      CHECK(near(s.volumeInside + s.volumeOutside, 30)); CHECK(s.capsCrossed == t.crossed); }
    const MixedSolid aCyl = toMixed(CylinderSolid{Cylinder{O, EZ, q(1)}, q(0), q(2)}), aBox = toMixed(makeBox(q(0), q(0), q(0), q(2), q(3), q(5)));
    struct K { const NurbsSolid* n; const MixedSolid* a; V3 c; Q r; };
    for (const K& k : {K{&cyl, &aCyl, v3(q(1, 3), q(1, 4), q(2)), q(1, 2)}, K{&cyl, &aCyl, v3(q(1), q(0), q(2)), q(3, 4)}, K{&cyl, &aCyl, v3(q(1, 3), q(1, 5), q(7, 4)), q(1)}, K{&cyl, &aCyl, v3(q(0), q(0), q(1)), q(5, 4)}, K{&cyl, &aCyl, v3(q(1, 2), q(1, 3), q(1, 4)), q(2)},
                       K{&box, &aBox, v3(q(1), q(3, 2), q(5, 2)), q(11, 4)}, K{&box, &aBox, v3(q(1, 2), q(1), q(1, 3)), q(3, 2)}}) {
      const SphereSplit s = splitBySphere(*k.n, Sphere{k.c, k.r * k.r}); const double want = volume(boolean(*k.a, toMixed(BallSolid{Sphere{k.c, k.r * k.r}}), Op::Intersection));
      std::printf("  across the caps: inside %.9f (kernel %.9f), caps inside / outside / crossed %d / %d / %d\n", s.volumeInside, want, s.capsInside, s.capsOutside, s.capsCrossed);
      CHECK(near(s.volumeInside, want, 1e-7)); CHECK(near(s.volumeInside + s.volumeOutside, volume(*k.n))); CHECK(s.capsCrossed >= 1); } }
  // a ball on the axis of a solid of revolution: the cut is a circle of latitude, a parameter line of the patches
  for (const auto& [z, r] : std::vector<std::pair<Q, Q>>{{q(2), q(3, 4)}, {q(-1), q(1)}, {q(1, 2), q(5, 4)}, {q(0), q(1)}, {q(-7, 4), q(1, 3)}}) {
    const SphereSplit s = splitBySphere(sph, Sphere{v3(q(0), q(0), z), r * r}); CHECK(near(s.volumeInside, lens(1.5, r.toDouble(), std::fabs(z.toDouble())))); CHECK(near(s.volumeInside + s.volumeOutside, 4.5 * PI)); }
  { const NurbsSolid tor = solidOfRevolution(circleXZ(q(2), q(0), q(1, 2)), O, EZ);  // the torus and a ball at its centre: against a direct integral (8 digits),
    // and against the kernel's Boolean (its volume() of faces on a torus is only good to about 1e-4 here)
    const MixedSolid aTor = toMixed(TorusSolid{Torus{O, EZ, q(2), q(1, 2)}});
    for (const Q& r : {q(2), q(9, 4), q(7, 4)}) { const SphereSplit s = splitBySphere(tor, Sphere{O, r * r}); const double want = volume(boolean(aTor, toMixed(BallSolid{Sphere{O, r * r}}), Op::Intersection));
      std::printf("  torus and a ball at its centre, r = %-5g inside %.9f (kernel %.9f)\n", r.toDouble(), s.volumeInside, want); CHECK(near(s.volumeInside, want, 1e-4)); CHECK(near(s.volumeInside, torusBallAtCentre(r.toDouble()), 1e-8)); CHECK(near(s.volumeInside + s.volumeOutside, volume(tor))); } }
  // touching from outside and from inside, at a point of general position and on a seam: 0 / the whole ball, or refused
  int ok = 0, refused = 0;
  struct T { V3 c; Q r; double want; };
  for (const T& t : {T{v3(q(15, 7), q(15, 14), q(5, 7)), q(1), 0.0}, T{v3(q(3, 7), q(3, 14), q(1, 7)), q(1), 4 * PI / 3}, T{v3(q(5, 2), q(0), q(0)), q(1), 0.0}, T{v3(q(0), q(0), q(1, 2)), q(1), 4 * PI / 3},
                     T{v3(q(0), q(0), q(3)), q(3, 2), 0.0}}) {
    try { const SphereSplit s = splitBySphere(sph, Sphere{t.c, t.r * t.r}); CHECK(near(s.volumeInside, t.want, 1e-7)); ++ok; } catch (const ncut_detail::Unsupported&) { ++refused; }
  }
  std::printf("  touching spheres: %d right, %d refused\n", ok, refused);
  // a pole of the ball on the boundary of the solid: another pole is taken
  { const V3 c = v3(q(1), q(1), q(-1, 2)); const SphereSplit s = splitBySphere(sph, Sphere{c, q(1)}); CHECK(near(s.volumeInside, lens(1.5, 1, 1.5))); }
  { const V3 c = v3(q(1, 2), q(1), q(-1)); const SphereSplit s = splitBySphere(sph, Sphere{c + EX, q(1)}); CHECK(near(s.volumeInside, lens(1.5, 1, std::sqrt(dot(c + EX, c + EX).toDouble())))); }
  // the ball's centre on the solid's boundary, and at its centre with a smaller and a larger radius
  { const SphereSplit s = splitBySphere(sph, Sphere{v3(q(1), q(1), q(1, 2)), q(1, 4)}); CHECK(near(s.volumeInside, lens(1.5, 0.5, 1.5))); }
  { const SphereSplit s = splitBySphere(sph, Sphere{O, q(1)}); CHECK(near(s.volumeInside, 4 * PI / 3)); CHECK(s.cellsInside == 0); CHECK(!s.cuts); }
  { const SphereSplit s = splitBySphere(sph, Sphere{O, q(4)}); CHECK(near(s.volumeInside, 4.5 * PI)); CHECK(s.cellsOutside == 0); CHECK(near(s.sphereArea, 0, 1e-9)); }
}

static void testRandom() {
  std::printf("[random solids and balls: the display mesh]\n");
  std::mt19937 rng(57721);
  auto rq = [&](int lo, int hi, int den) { return q((long long)(rng() % (unsigned)((hi - lo) * den + 1)) + (long long)lo * den, den); };
  int done = 0, bad = 0, refused = 0, cutting = 0, capCuts = 0, loopsChecked = 0, loopsMany = 0, facesChecked = 0, facesMany = 0, facesRefused = 0; double worst = 0, worstSum = 0;
  for (int it = 0; it < 12; ++it) {
    const int n = 5 + it % 3; std::vector<V3> p; std::vector<Q> w;
    for (int i = 0; i < n; ++i) { const double a = 2 * PI * i / n; const Q r = q(1) + rq(-1, 1, 8) * q(1, 4);
      p.push_back(v3(q(3) + r * Q::fromDouble(std::round(std::cos(a) * 64) / 64), q(0), r * Q::fromDouble(std::round(std::sin(a) * 64) / 64))); w.push_back(it % 2 ? rq(0, 1, 2) + q(1, 2) : q(1)); }
    p.push_back(p[0]); w.push_back(w[0]);
    std::vector<Q> k = {q(0), q(0), q(0)}; for (int i = 1; i <= n - 2; ++i) k.push_back(q(i)); for (int i = 0; i < 3; ++i) k.push_back(q(n - 1));
    const NurbsCurve c = NurbsCurve::make(2, k, p, w);
    const bool rev = it % 4 < 2; const V3 ext = v3(q(0), q(3), q(0));
    const NurbsSolid s = rev ? solidOfRevolution(c, O, EZ) : extrusionSolid(c, ext);
    const DisplayMesh d = tessellate(s, 40); const double total = volume(s);
    for (int j = 0; j < 2; ++j) {
      // a ball near the profile; for the extrusions, every other one near a cap (y = 0 and y = 3)
      const Q r = q(1, 2) + rq(0, 1, 4) * q(1, 2);
      const V3 cq = rev ? v3(q(3) + rq(-1, 1, 6), rq(-1, 1, 6), rq(-1, 1, 6)) : v3(q(3) + rq(-1, 1, 6), j ? q(3, 2) + rq(-1, 1, 6) * q(1, 4) : rq(0, 1, 6) * q(1, 2) + q(it % 8 < 4 ? 0 : 5, 2), rq(-1, 1, 6));
      SphereSplit sp; try { sp = splitBySphere(s, Sphere{cq, r * r}); } catch (const ncut_detail::Unsupported& e) { ++refused; std::printf("    %d.%d refused: %s\n", it, j, e.what()); continue; }
      double refArea = 0; const double ref = refereeInside(d, cq, r.toDouble(), &refArea), ball = 4 * PI * std::pow(r.toDouble(), 3) / 3;
      const double e = std::fabs(sp.volumeInside - ref) / ball, es = std::fabs(sp.volumeInside + sp.volumeOutside - total) / total;
      worst = std::max(worst, e); worstSum = std::max(worstSum, es); ++done; cutting += sp.cuts; capCuts += sp.capsCrossed > 0;
      { try { const SphereFaces f = sphereFaces(s, Sphere{cq, r * r}); const int rf = refereeFaces(d, cq, r.toDouble()); ++facesChecked; facesMany += f.faces >= 2; if (f.faces != rf) { ++bad; std::printf("    %d.%d: %d faces, the grid says %d\n", it, j, f.faces, rf); } } catch (const ncut_detail::Unsupported& e) { ++facesRefused; std::printf("    %d.%d faces refused: %s\n", it, j, e.what()); } }
      if (sp.rimLoops >= 0) { const int ref2 = refereeLoops(d, cq, r.toDouble()); ++loopsChecked; loopsMany += sp.rimLoops >= 2; if (sp.rimLoops != ref2) { ++bad; std::printf("    %d.%d: %d loops, the mesh says %d\n", it, j, sp.rimLoops, ref2); } }
      if (e > 0.02 || es > 1e-8) { ++bad; std::printf("    %d.%d: inside %.6f, the mesh says %.6f (ball %.6f); area %.5f, the mesh says %.5f; sum - total %.2e\n", it, j, sp.volumeInside, ref, ball, sp.sphereArea, refArea, sp.volumeInside + sp.volumeOutside - total); }
    }
  }
  std::printf("  %d balls (%d cut the boundary, %d cut a cap), %d refused, %d wrong; worst difference from the mesh %.4f of the ball, worst (inside + outside - total) %.1e\n", done, cutting, capCuts, refused, bad, worst, worstSum);
  std::printf("  the loops of the rim agree with the mesh for %d balls (%d with two or more loops)\n", loopsChecked, loopsMany);
  std::printf("  the faces of the sphere's part agree with the grid for %d balls (%d with two or more faces), %d refused\n", facesChecked, facesMany, facesRefused);
  CHECK(bad == 0); CHECK(refused == 0); CHECK(cutting >= 12); CHECK(capCuts >= 3); CHECK(loopsChecked >= 12); CHECK(facesChecked >= 10); CHECK(facesRefused <= 2);
}

int main() {
  testKnown(); testLoops(); testFaces(); testCirclePoints(); testDegenerate(); testRandom();
  std::printf("\n%d checks, %d failed\n", g_checks, g_fail);
  return g_fail ? 1 : 0;
}
