// tests_nurbs_foreign.cpp — what another chart's arrangement needs from a curve cut on NURBS patches
// (nurbs_foreign.hpp): points on two surfaces, the turning points of a plane section, and the section at a rational x.
// Referees: the surfaces' equations at the exact coordinates; the tangent of the section in doubles; the number of
// points of the section on a line, which may change only where there is a turning point (and must be the number that
// crossingsAlongLine finds by another route).
#include "geonel/exact/nurbs_foreign.hpp"
#include <algorithm>
#include <cstdio>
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

static int g_turning = 0, g_lines = 0, g_points = 0;

// one plane section of a solid without caps, in the frame (e1, n x e1) of its plane
static void section(const char* name, const NurbsSolid& A, const V3& n, const Q& d, const V3& e1, int want = -1) {
  const V3 e2 = cross(n, e1); const std::vector<PatchPoint> tp = turningPoints(A, n, d, e1);
  if (want >= 0) CHECK((int)tp.size() == want);
  // each turning point: in the plane (exactly), and the section's tangent there has no x component (doubles)
  double worst = 0;
  for (const PatchPoint& t : tp) {
    CHECK(t.v.lin(q(0) - d, n).sign() == 0);
    const ncut_detail::PatchD pd(A.patches[t.patch]); nsolid_detail::D3 X, Xs, Xt; const double s = t.s.toDouble(), tt = t.t.toDouble(), h = 1e-6;
    pd.at(s, tt, X, Xs, Xt);
    auto F = [&](double a, double b) { nsolid_detail::D3 Y, Ys, Yt; pd.at(a, b, Y, Ys, Yt); return n[0].toDouble() * Y.x + n[1].toDouble() * Y.y + n[2].toDouble() * Y.z - d.toDouble(); };
    const double Fs = (F(s + h, tt) - F(s - h, tt)) / (2 * h), Ft = (F(s, tt + h) - F(s, tt - h)) / (2 * h);  // the plane's function on the patch, by differences
    const nsolid_detail::D3 T = Xs * (-Ft) + Xt * Fs; const double tl = std::sqrt(nsolid_detail::dotD(T, T)), e1l = std::sqrt(dot(e1, e1).toDouble());
    if (tl > 1e-6) worst = std::max(worst, std::fabs(T.x * e1[0].toDouble() + T.y * e1[1].toDouble() + T.z * e1[2].toDouble()) / (tl * e1l));  // (a singular point of the cut has no tangent)
  }
  CHECK(worst < 1e-4);
  // the x of the turning points and of the points on patch edges, in order; between two neighbours (and outside all) the number of points of the section
  // on the line x = x0 does not change, and beyond the last there are none
  const std::vector<PatchPoint> ep = edgePoints(A, n, d); for (const PatchPoint& t : ep) CHECK(t.v.lin(q(0) - d, n).sign() == 0);
  std::vector<double> xs; for (const PatchPoint& t : tp) xs.push_back(t.v.lin(q(0), e1).toDouble());
  for (const PatchPoint& t : ep) xs.push_back(t.v.lin(q(0), e1).toDouble());  // (the section may turn at a crease between two patches)
  std::sort(xs.begin(), xs.end()); xs.erase(std::unique(xs.begin(), xs.end(), [](double a, double b) { return std::fabs(a - b) < 1e-7; }), xs.end());
  auto count = [&](double x0) {
    const Q xq = Q::fromDouble(std::round(x0 * 4096) / 4096); const std::vector<PatchPoint> pts = sectionAt(A, n, d, e1, xq); ++g_lines; g_points += (int)pts.size();
    for (size_t i = 0; i < pts.size(); ++i) { CHECK(pts[i].v.lin(q(0) - d, n).sign() == 0); CHECK(pts[i].v.lin(q(0) - xq, e1).sign() == 0); if (i) CHECK(AlgReal::cmp(pts[i - 1].v.lin(q(0), e2), pts[i].v.lin(q(0), e2)) < 0); }
    // the same number by another route: the crossings of the line with the outline of the section
    if (g_lines % 4 == 0) { const PlaneSplit s2 = splitByPlane(A, n, d, {{e1, xq}}); std::vector<LineCrossing> lc;  // (every fourth line: this is the slow part)
      if (crossingsAlongLine(A, n, d, e1, xq, s2, lc)) CHECK(lc.size() == pts.size()); }
    return (int)pts.size();
  };
  int prev = -1, maxCount = 0; bool ok = true;
  if (!xs.empty()) {
    CHECK(count(xs.front() - 0.37) == 0); CHECK(count(xs.back() + 0.41) == 0);
    for (size_t i = 0; i + 1 < xs.size(); ++i) {
      if (xs[i + 1] - xs[i] < 0.03) continue;
      const int a = count(xs[i] + 0.31 * (xs[i + 1] - xs[i])), b = count(xs[i] + 0.73 * (xs[i + 1] - xs[i]));
      if (a != b || a % 2) ok = false;
      prev = a; maxCount = std::max(maxCount, a);
    }
  }
  CHECK(ok); (void)prev; g_turning += (int)tp.size();
  std::printf("  %-36s turning points %zu, points on patch edges %zu, up to %d points on a line, tangent off by %.1e\n", name, tp.size(), ep.size(), maxCount, worst);
}

int main() {
  const V3 EX = v3(q(1), q(0), q(0)), EY = v3(q(0), q(1), q(0));
  const NurbsSolid sph = solidOfRevolution(halfCircleXZ(q(3, 2)), O, EZ), tor = solidOfRevolution(circleXZ(q(2), q(0), q(1, 2)), O, EZ);
  std::printf("[points on two surfaces]\n");
  { // three planes and the sphere: the two ends of a chord, by formula; a plane and a ball on the torus: against the surfaces' equations
    const std::vector<PatchPoint> a = pointsOnTwoSurfaces(sph, equationOf(EZ, q(1, 2)), equationOf(EX, q(1, 3)));
    CHECK(a.size() == 2); for (const PatchPoint& p : a) { CHECK(p.v.c[2].cmp(q(1, 2)) == 0); CHECK(p.v.c[0].cmp(q(1, 3)) == 0); CHECK(AlgReal::times(p.v.c[1], p.v.c[1]).cmp(q(9, 4) - q(1, 4) - q(1, 9)) == 0); }
    const Sphere S{v3(q(2), q(0), q(1, 2)), q(9, 16)}; const std::vector<PatchPoint> b = pointsOnTwoSurfaces(tor, equationOf(S), equationOf(v3(q(1), q(2), q(3)), q(2)));
    CHECK(b.size() >= 2 && b.size() % 2 == 0);
    for (const PatchPoint& p : b) { AlgReal sq[3]; for (int k = 0; k < 3; ++k) { V3 e(q(0), q(0), q(0)); e[k] = q(1); const AlgReal u = p.v.lin(q(0) - S.c[k], e); sq[k] = AlgReal::times(u, u); }
      CHECK(AlgReal::combine(q(0) - S.r2, q(1), sq[0], q(1), sq[1], q(1), sq[2]).sign() == 0); CHECK(p.v.lin(q(-2), v3(q(1), q(2), q(3))).sign() == 0); }
    CHECK(pointsOnTwoSurfaces(sph, equationOf(EZ, q(5)), equationOf(EX, q(0))).empty());  // a plane that misses
    std::printf("  sphere and two planes: %zu points; torus, a ball and a plane: %zu points\n", a.size(), b.size()); }
  std::printf("[plane sections: turning points and points on a line]\n");
  section("sphere, level plane", sph, EZ, q(1, 2), EX, 2);
  section("sphere, slanted plane", sph, v3(q(2), q(-1), q(2)), q(3, 2), v3(q(1), q(2), q(0)), 2);
  section("sphere, another frame", sph, v3(q(2), q(-1), q(2)), q(3, 2), v3(q(1), q(0), q(-1)));
  section("torus, level plane: two circles", tor, EZ, q(1, 4), v3(q(3), q(1), q(0)), 4);
  section("torus, plane through the axis", tor, v3(q(1), q(-1), q(0)), q(0), v3(q(1), q(1), q(1)), 4);
  section("torus, slanted plane", tor, v3(q(1), q(2), q(5)), q(0), v3(q(2), q(-1), q(0)));
  section("torus, plane across the hole", tor, EY, q(1, 3), v3(q(2), q(0), q(1)));
  section("torus, plane off the hole: ovals", tor, EY, q(9, 5), v3(q(1), q(0), q(3)), 2);
  std::mt19937 rng(4104);
  auto rq = [&](int lo, int hi, int den) { return q((long long)(rng() % (unsigned)((hi - lo) * den + 1)) + (long long)lo * den, den); };
  for (int it = 0; it < 4; ++it) {  // random solids of revolution (closed profiles: no caps), random planes and frames
    const int nn = 5 + it % 3; std::vector<V3> p; std::vector<Q> w;
    for (int i = 0; i < nn; ++i) { const double a = 2 * PI * i / nn; const Q r = q(1) + rq(-1, 1, 8) * q(1, 4);
      p.push_back(v3(q(3) + r * Q::fromDouble(std::round(std::cos(a) * 64) / 64), q(0), r * Q::fromDouble(std::round(std::sin(a) * 64) / 64))); w.push_back(it % 2 ? rq(0, 1, 2) + q(1, 2) : q(1)); }
    p.push_back(p[0]); w.push_back(w[0]);
    std::vector<Q> k = {q(0), q(0), q(0)}; for (int i = 1; i <= nn - 2; ++i) k.push_back(q(i)); for (int i = 0; i < 3; ++i) k.push_back(q(nn - 1));
    const NurbsSolid s = solidOfRevolution(NurbsCurve::make(2, k, p, w), O, EZ);
    const V3 n = v3(rq(-2, 2, 2), rq(-2, 2, 2), q(2) + rq(0, 1, 2)), e1 = cross(n, v3(q(1), rq(-1, 1, 3), rq(-1, 1, 3)));
    char name[64]; std::snprintf(name, sizeof name, "random solid of revolution %d", it); section(name, s, n, rq(-1, 1, 4), e1);
  }
  std::printf("  in all: %d turning points, %d lines with %d points\n", g_turning, g_lines, g_points);
  CHECK(g_turning >= 40); CHECK(g_points >= 100);
  // refused: a section with a piece at constant x (a level plane cuts the box in a rectangle; x along one of its sides)
  { const NurbsSolid box = extrusionSolid(polyline({v3(q(0), q(0), q(0)), v3(q(2), q(0), q(0)), v3(q(2), q(3), q(0)), v3(q(0), q(3), q(0)), v3(q(0), q(0), q(0))}), v3(q(0), q(0), q(5)));
    bool threw = false; try { turningPoints(box, EZ, q(2), EX); } catch (const ncut_detail::Unsupported&) { threw = true; } CHECK(threw);
    CHECK(turningPoints(box, EZ, q(2), v3(q(1), q(1), q(0))).empty()); }  // in a skew frame the sides are monotone: the corners are no turning points of a patch
  std::printf("\n%d checks, %d failed\n", g_checks, g_fail);
  return g_fail ? 1 : 0;
}
