// tests_nurbs_point.cpp — is a rational point inside a NURBS solid? (nurbs_point.hpp). Referees: the exact implicit
// inequalities of the sphere, the torus, the cylinder and prisms (rationals), and ray casting through the display mesh.
#include "geonel/exact/nurbs_point.hpp"
#include "geonel/exact/nurbs_mesh.hpp"
#include <cstdio>
#include <functional>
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
static int sgn(const Q& x) { return x.sign(); }

// classifyPoint, with a refusal reported as 9
static int where(const NurbsSolid& s, const V3& p) { try { return classifyPoint(s, p).where; } catch (const ncut_detail::Unsupported&) { return 9; } }

// ---- the referee for solids without a formula: ray casting through the display mesh (doubles)
struct Ray { std::vector<double> pos; };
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
// +1 / -1 when the point and six points around it agree for two rays; 0 when too near the boundary to say
static int refereeWhere(const DisplayMesh& d, const V3& p, double delta = 0.04) {
  const double x = p[0].toDouble(), y = p[1].toDouble(), z = p[2].toDouble(); int first = 0;
  const double off[7][3] = {{0, 0, 0}, {1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}, {0, 0, 1}, {0, 0, -1}};
  for (auto& o : off) for (int r = 0; r < 2; ++r) {
    const int w = meshInside(d, x + delta * o[0], y + delta * o[1], z + delta * o[2], r ? 0.4123 : 0.8131, r ? -0.5377 : 0.3719, r ? 0.7351 : 0.4477);
    if (!first) first = w; else if (w != first) return 0;
  }
  return first;
}

static void testKnown() {
  std::printf("[known solids: exact inequalities]\n");
  std::mt19937 rng(2718);
  auto rq = [&](int lo, int hi, int den) { return q((long long)(rng() % (unsigned)((hi - lo) * den + 1)) + (long long)lo * den, den); };
  const NurbsSolid sph = solidOfRevolution(halfCircleXZ(q(3, 2)), O, EZ), tor = solidOfRevolution(circleXZ(q(2), q(0), q(1, 2)), O, EZ);
  const NurbsSolid cyl = solidOfRevolution(polyline({v3(q(1), q(0), q(0)), v3(q(1), q(0), q(2))}), O, EZ);
  const NurbsSolid lbar = extrusionSolid(polyline({v3(q(0), q(0), q(0)), v3(q(3), q(0), q(0)), v3(q(3), q(1), q(0)), v3(q(1), q(1), q(0)), v3(q(1), q(2), q(0)), v3(q(0), q(2), q(0)), v3(q(0), q(0), q(0))}), v3(q(0), q(0), q(1)));
  auto fSph = [](const V3& p) { return -sgn(dot(p, p) - q(9, 4)); };
  auto fTor = [](const V3& p) { const Q rr = p[0] * p[0] + p[1] * p[1], s = rr + p[2] * p[2] + q(4) - q(1, 4); return -sgn(s * s - q(16) * rr); };
  auto fCyl = [](const V3& p) { const int a = -sgn(p[0] * p[0] + p[1] * p[1] - q(1)), b = -sgn(p[2] * (p[2] - q(2))); return a < 0 || b < 0 ? -1 : (a == 0 || b == 0 ? 0 : 1); };
  auto fL = [](const V3& p) {
    auto in = [&](const Q& x0, const Q& x1, const Q& y0, const Q& y1) { const int a = -sgn((p[0] - x0) * (p[0] - x1)), b = -sgn((p[1] - y0) * (p[1] - y1)), c = -sgn(p[2] * (p[2] - q(1))); return std::min(a, std::min(b, c)); };
    const int u = in(q(0), q(3), q(0), q(1)), v = in(q(0), q(1), q(0), q(2));  // the two arms; they overlap in [0,1]x[0,1]
    if (u > 0 || v > 0) return 1;
    if (u < 0 && v < 0) return -1;
    return p[0] > q(0) && p[0] < q(1) && p[1] == q(1) && p[2] > q(0) && p[2] < q(1) ? 1 : 0;  // (not reached by the samples below except on faces)
  };
  struct Case { const char* name; const NurbsSolid* s; std::function<int(const V3&)> f; int lo, hi; };
  const std::vector<Case> cases = {{"sphere", &sph, fSph, -2, 2}, {"torus", &tor, fTor, -3, 3}, {"cylinder", &cyl, fCyl, -1, 3}, {"L bar", &lbar, fL, -1, 4}};
  for (const Case& c : cases) {
    int in = 0, out = 0, bad = 0, refused = 0, tries = 0;
    for (int it = 0; it < 40; ++it) {
      V3 p = v3(rq(c.lo, c.hi, 7) * q(1, it % 3 ? 1 : 2), rq(c.lo, c.hi, 7) * q(1, it % 3 ? 1 : 2), rq(c.lo, c.hi, 7) * q(1, it % 3 ? 1 : 2));
      if (c.s == &tor && it % 4) { static const long long cs[3][3] = {{3, 4, 5}, {-5, 12, 13}, {-8, -15, 17}}; const long long* t = cs[it % 3];  // near the tube
        const Q rho = q(2) + rq(-1, 1, 12) * q(3, 4); p = v3(rho * q(t[0], t[2]), rho * q(t[1], t[2]), rq(-1, 1, 12) * q(3, 4)); }
      if (c.s == &lbar && it % 4) p = v3(rq(-1, 7, 9) * q(1, 2), rq(-1, 5, 9) * q(1, 2), rq(-1, 3, 9) * q(1, 2));
      const int want = c.f(p); if (want == 0) continue;
      try { const PointClass r = classifyPoint(*c.s, p); tries += r.tries; if (r.where != want) { ++bad; std::printf("    %s: (%g %g %g) got %d want %d\n", c.name, p[0].toDouble(), p[1].toDouble(), p[2].toDouble(), r.where, want); } (want > 0 ? in : out)++; }
      catch (const ncut_detail::Unsupported&) { ++refused; }
    }
    std::printf("  %-8s %d inside, %d outside, %d refused, %d wrong (%d lines tried)\n", c.name, in, out, refused, bad, tries);
    CHECK(bad == 0); CHECK(refused == 0); CHECK(in >= 3); CHECK(out >= 3);
  }
  // points on the boundary, away from the edges
  CHECK(where(sph, v3(q(9, 7), q(9, 14), q(3, 7))) == 0);            // (3/2)(6/7, 3/7, 2/7)
  CHECK(where(sph, v3(q(-9, 7), q(9, 14), q(-3, 7))) == 0);
  CHECK(where(sph, v3(q(1, 2), q(1), q(-1))) == 0);                  // (3/2)(1/3, 2/3, -2/3)
  { const Q rho = q(2) + q(1, 2) * q(3, 5), z = q(1, 2) * q(4, 5);   // the tube circle at (3/5, 4/5), turned by (5/13, 12/13)
    CHECK(where(tor, v3(rho * q(5, 13), rho * q(12, 13), z)) == 0); CHECK(fTor(v3(rho * q(5, 13), rho * q(12, 13), z)) == 0);
    const Q rho2 = q(2) - q(1, 2) * q(5, 13);
    CHECK(where(tor, v3(rho2 * q(-3, 5), rho2 * q(4, 5), q(1, 2) * q(-12, 13))) == 0); }
  CHECK(where(cyl, v3(q(1, 3), q(1, 4), q(2))) == 0);                // on the top cap
  CHECK(where(cyl, v3(q(-1, 5), q(2, 7), q(0))) == 0);               // on the bottom cap
  CHECK(where(cyl, v3(q(5, 13), q(-12, 13), q(4, 3))) == 0);         // on the side
  CHECK(where(lbar, v3(q(5, 2), q(1, 3), q(1))) == 0);               // top cap
  CHECK(where(lbar, v3(q(2), q(1), q(1, 3))) == 0);                  // the inner wall y = 1
  CHECK(where(lbar, v3(q(1), q(3, 2), q(2, 3))) == 0);               // the inner wall x = 1
  CHECK(where(lbar, v3(q(0), q(5, 4), q(1, 2))) == 0);               // the outer wall x = 0
}

static void testDegenerate() {
  std::printf("[degenerate positions]\n");
  const NurbsSolid sph = solidOfRevolution(halfCircleXZ(q(3, 2)), O, EZ), tor = solidOfRevolution(circleXZ(q(2), q(0), q(1, 2)), O, EZ);
  const NurbsSolid cyl = solidOfRevolution(polyline({v3(q(1), q(0), q(0)), v3(q(1), q(0), q(2))}), O, EZ);
  const NurbsSolid box = extrusionSolid(polyline({v3(q(0), q(0), q(0)), v3(q(2), q(0), q(0)), v3(q(2), q(3), q(0)), v3(q(0), q(3), q(0)), v3(q(0), q(0), q(0))}), v3(q(0), q(0), q(5)));
  // far away: no section at all
  CHECK(where(sph, v3(q(10), q(-7), q(3))) == -1); CHECK(where(tor, v3(q(0), q(0), q(9))) == -1);
  // the centre of the sphere, and the centre of the torus's hole (the axis of revolution: every patch has a pole or a seam near)
  CHECK(where(sph, O) == 1); CHECK(where(tor, O) == -1); CHECK(where(tor, v3(q(2), q(0), q(0))) == 1); CHECK(where(tor, v3(q(0), q(-2), q(0))) == 1);
  // on the axis of the cylinder; level with a cap but outside; level with the sphere's top but outside
  CHECK(where(cyl, v3(q(0), q(0), q(1))) == 1); CHECK(where(cyl, v3(q(3), q(1), q(2))) == -1); CHECK(where(cyl, v3(q(3), q(1), q(0))) == -1);
  CHECK(where(sph, v3(q(1), q(0), q(3, 2))) == -1); CHECK(where(sph, v3(q(3, 2), q(3, 2), q(0))) == -1);
  // in the plane of a wall of the box, outside it; and in the planes of three walls at once
  CHECK(where(box, v3(q(2), q(4), q(1))) == -1); CHECK(where(box, v3(q(2), q(3), q(7))) == -1); CHECK(where(box, v3(q(1), q(1), q(1))) == 1);
  // on an edge or at a corner: the boundary, or refused - never inside or outside
  int on = 0, refused = 0;
  for (const V3& p : {v3(q(2), q(3), q(1)), v3(q(0), q(0), q(0)), v3(q(2), q(1), q(5)), v3(q(0), q(3), q(5))}) { const int w = where(box, p); CHECK(w == 0 || w == 9); (w == 0 ? on : refused)++; if (w == 9) std::printf("    refused: box (%g %g %g)\n", p[0].toDouble(), p[1].toDouble(), p[2].toDouble()); }
  for (const V3& p : {v3(q(1), q(0), q(2)), v3(q(0), q(1), q(0)), v3(q(3, 5), q(4, 5), q(2))}) { const int w = where(cyl, p); CHECK(w == 0 || w == 9); (w == 0 ? on : refused)++; }
  for (const V3& p : {v3(q(0), q(0), q(3, 2)), v3(q(3, 2), q(0), q(0)), v3(q(0), q(-3, 2), q(0))}) { const int w = where(sph, p); CHECK(w == 0 || w == 9); (w == 0 ? on : refused)++; }  // a pole, and points on the seams
  std::printf("  edges, corners, poles and seams: %d on the boundary, %d refused\n", on, refused);
}

static void testRandom() {
  std::printf("[random solids: ray casting through the mesh]\n");
  std::mt19937 rng(1618);
  auto rq = [&](int lo, int hi, int den) { return q((long long)(rng() % (unsigned)((hi - lo) * den + 1)) + (long long)lo * den, den); };
  int in = 0, out = 0, bad = 0, refused = 0, unsure = 0;
  for (int it = 0; it < 12; ++it) {
    const int n = 5 + it % 3; std::vector<V3> p; std::vector<Q> w;
    for (int i = 0; i < n; ++i) { const double a = 2 * PI * i / n; const Q r = q(1) + rq(-1, 1, 8) * q(1, 4);
      p.push_back(v3(q(3) + r * Q::fromDouble(std::round(std::cos(a) * 64) / 64), q(0), r * Q::fromDouble(std::round(std::sin(a) * 64) / 64))); w.push_back(it % 2 ? rq(0, 1, 2) + q(1, 2) : q(1)); }
    p.push_back(p[0]); w.push_back(w[0]);
    std::vector<Q> k = {q(0), q(0), q(0)}; for (int i = 1; i <= n - 2; ++i) k.push_back(q(i)); for (int i = 0; i < 3; ++i) k.push_back(q(n - 1));
    const NurbsCurve c = NurbsCurve::make(2, k, p, w);
    const bool rev = it % 4 < 2; const V3 ext = v3(rq(-1, 1, 2), rq(1, 3, 2), rq(-1, 1, 2));
    const NurbsSolid s = rev ? solidOfRevolution(c, O, EZ) : extrusionSolid(c, ext);
    const DisplayMesh d = tessellate(s, 40);
    for (int j = 0; j < 6; ++j) {
      // near the profile (so that about half the points are inside), turned about the axis or pushed along the extrusion
      V3 x = v3(q(3) + rq(-1, 1, 16) * q(5, 4), q(0), rq(-1, 1, 16) * q(5, 4));
      if (rev) { static const long long cs[4][2] = {{3, 4}, {-5, 12}, {-8, -15}, {7, -24}}; const long long* t = cs[(it + j) % 4]; const long long h = t[0] * t[0] + t[1] * t[1]; long long hh = 1; while (hh * hh < h) ++hh;
        x = v3(x[0] * q(t[0], hh), x[0] * q(t[1], hh), x[2]); }
      else x = x + ext * rq(0, 1, 16);
      const int want = refereeWhere(d, x); if (want == 0) { ++unsure; continue; }
      const int got = where(s, x);
      if (got == 9) { ++refused; continue; }
      if (got != want) { ++bad; std::printf("    solid %d: (%g %g %g) got %d, the mesh says %d\n", it, x[0].toDouble(), x[1].toDouble(), x[2].toDouble(), got, want); }
      (want > 0 ? in : out)++;
    }
  }
  std::printf("  %d inside, %d outside, %d too near the boundary for the referee, %d refused, %d wrong\n", in, out, unsure, refused, bad);
  CHECK(bad == 0); CHECK(refused == 0); CHECK(in >= 10); CHECK(out >= 10);
}

// the adaptive rule for the slabs (npoint_detail::wallIntegrate): known integrals over [0, 1] - powers, a square root
// and a fourth root at a wall (what the substitution is for; both at the left wall, where the distance from the wall is the fraction itself and loses no digits), and a narrow peak in the middle (what the halving is for)
static void testWallIntegrate() {
  std::printf("[the adaptive rule for the slabs]\n");
  const double PI = std::acos(-1.0), e = 1e-3;
  double worst = 0; int calls = 0;
  std::vector<std::pair<int, double>> used;
  const std::vector<double> got = npoint_detail::wallIntegrate(7, [&](double g, double gc, std::vector<double>& out) {
    if (std::fabs(g + gc - 1) > 1e-15) ++calls;  // (never: the two fractions add up)
    ++calls; out[0] += 1; out[1] += g * g * g; out[2] += std::pow(g, 9); if (g > 0) out[3] += 0.5 / std::sqrt(g); if (g > 0) out[4] += 0.25 * std::pow(g, -0.75); out[5] += e / (e * e + (g - 0.6) * (g - 0.6)); out[6] += std::cos(40 * g);
  }, &worst, &used);
  const double want[7] = {1, 0.25, 0.1, 1, 1, std::atan(0.4 / e) + std::atan(0.6 / e), std::sin(40.0) / 40};
  for (int k = 0; k < 7; ++k) { std::printf("  integral %d: %.12f (exact %.12f)\n", k, got[k], want[k]); CHECK(std::fabs(got[k] - want[k]) < 1e-8); }
  std::printf("  %d evaluations, %zu nodes kept, what was left where the depth ran out: %.1e\n", calls, used.size(), worst);
  double wsum = 0; for (const auto& u : used) { wsum += u.second; CHECK(u.first >= 0 && u.first < calls); }
  CHECK(std::fabs(wsum - 1) < 1e-12); CHECK(used.size() % 15 == 0); CHECK(worst < 1e-8); CHECK(PI > 3);
}

int main() {
  testWallIntegrate();
  testKnown(); testDegenerate(); testRandom();
  std::printf("\n%d checks, %d failed\n", g_checks, g_fail);
  return g_fail ? 1 : 0;
}
