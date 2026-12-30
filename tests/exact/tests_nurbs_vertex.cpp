// tests_nurbs_vertex.cpp — points of NURBS patches as vertices of the kernel's solids (nurbs_vertex.hpp): the three
// coordinates of a vertex of an arrangement, as numbers built on one root. Referees: the cutting surface's own equation
// evaluated at the coordinates (against the sign of its pull-back to the patch), the doubles, and the same point seen
// from two patches.
#include "geonel/exact/nurbs_vertex.hpp"
#include "geonel/exact/nurbs_sphere.hpp"
#include <cstdio>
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

static int g_vertices = 0, g_irrational = 0, g_shared = 0, g_onSurface = 0;

// every vertex of every patch's arrangement: its coordinates against the doubles, corners against the control net, and
// the same node of the rim from two patches
static void common(const NurbsSolid& A, const std::vector<Cad>& cads, const RimLoops* rl, const std::function<void(int, const CadVertex&, const MVertex&)>& more) {
  std::map<int, MVertex> atNode;
  for (size_t p = 0; p < A.patches.size(); ++p) {
    const PatchChart ch = chartOf(A.patches[p]); const ncut_detail::PatchD pd(A.patches[p]); const Cad& cad = cads[p];
    for (size_t v = 0; v < cad.verts.size(); ++v) {
      if (cad.wallOf.empty() || cad.wallOf[v] < 0) continue;
      const CadVertex& cv = cad.verts[v]; const MVertex mv = vertexOnPatch(ch, cv); ++g_vertices; g_irrational += !mv.c[0].isRational() || !mv.c[1].isRational() || !mv.c[2].isRational();
      nsolid_detail::D3 X, Xs, Xt; pd.at(cv.x.toDouble(), cv.y.toDouble(), X, Xs, Xt);
      CHECK(std::fabs(mv.p[0] - X.x) < 1e-9 && std::fabs(mv.p[1] - X.y) < 1e-9 && std::fabs(mv.p[2] - X.z) < 1e-9);
      const bool cs = cv.xw.cmp(q(0)) == 0 || cv.xw.cmp(q(1)) == 0, ct = cv.y.cmp(q(0)) == 0 || cv.y.cmp(q(1)) == 0;
      if (cs && ct) { const MVertex corner = vertexAt(A.patches[p].eval(q(cv.xw.cmp(q(1)) == 0 ? 1 : 0), q(cv.y.cmp(q(1)) == 0 ? 1 : 0))); CHECK(samePoint(mv, corner)); CHECK(mv.c[0].isRational() && mv.c[1].isRational() && mv.c[2].isRational()); }
      if (rl && rl->nodeOfVertex[p][v] >= 0) { auto it = atNode.find(rl->nodeOfVertex[p][v]); if (it == atNode.end()) atNode.emplace(rl->nodeOfVertex[p][v], mv); else { CHECK(samePoint(it->second, mv)); ++g_shared; } }
      more((int)p, cv, mv);
    }
  }
}
static void withSphere(const NurbsSolid& A, const Sphere& S) {
  const SphereSplit sp = splitBySphere(A, S); const RimLoops rl = rimLoops(A, sp.cads, sp.side); const SurfaceEq eq = equationOf(S);
  common(A, sp.cads, &rl, [&](int p, const CadVertex& cv, const MVertex& mv) {
    // |X - c|^2 - r^2 at the three coordinates: one number of the vertex's field; its sign is that of the equation on the patch
    AlgReal sq[3]; for (int k = 0; k < 3; ++k) { V3 e(q(0), q(0), q(0)); e[k] = q(1); const AlgReal a = mv.lin(q(0) - S.c[k], e); sq[k] = AlgReal::times(a, a); }
    const int exact = AlgReal::combine(q(0) - S.r2, q(1), sq[0], q(1), sq[1], q(1), sq[2]).sign(), onPatch = signAt(equationOnPatch(chartOf(A.patches[p]), eq), cv.x, cv.y);
    CHECK(exact == onPatch); g_onSurface += exact == 0;
  });
}
static void withPlane(const NurbsSolid& A, const V3& n, const Q& d) {
  const PlaneSplit sp = splitByPlane(A, n, d); std::vector<Cad> cads; for (const PatchSplit& ps : sp.patches) cads.push_back(ps.cad);
  const SurfaceEq eq = equationOf(n, d);
  common(A, cads, nullptr, [&](int p, const CadVertex& cv, const MVertex& mv) {
    const int exact = mv.lin(q(0) - d, n).sign(), onPatch = signAt(equationOnPatch(chartOf(A.patches[p]), eq), cv.x, cv.y);  // n.X - d: the form MVertex is made for
    CHECK(exact == onPatch); g_onSurface += exact == 0;
  });
}

int main() {
  const NurbsSolid sph = solidOfRevolution(halfCircleXZ(q(3, 2)), O, EZ), tor = solidOfRevolution(circleXZ(q(2), q(0), q(1, 2)), O, EZ);
  const NurbsSolid box = extrusionSolid(polyline({v3(q(0), q(0), q(0)), v3(q(2), q(0), q(0)), v3(q(2), q(3), q(0)), v3(q(0), q(3), q(0)), v3(q(0), q(0), q(0))}), v3(q(0), q(0), q(5)));
  auto report = [&](const char* name) { std::printf("  %-40s vertices %d (off the rationals %d), on the surface %d, seen from two patches %d\n", name, g_vertices, g_irrational, g_onSurface, g_shared); };
  std::printf("[vertices on the cut of a sphere]\n");
  withSphere(sph, Sphere{v3(q(1), q(1), q(1)), q(1)}); report("sphere, ball");
  withSphere(sph, Sphere{v3(q(1, 9), q(0), q(2)), q(9, 16)}); report("sphere, ball across the pole");
  withSphere(tor, Sphere{v3(q(2), q(0), q(0)), q(1)}); report("torus, ball round the tube");
  withSphere(tor, Sphere{v3(q(1), q(1), q(1, 5)), q(9, 4)}); report("torus, skew ball");
  withSphere(box, Sphere{v3(q(2), q(3), q(5, 2)), q(1)}); report("box, ball on an edge");
  withSphere(box, Sphere{v3(q(1), q(3, 2), q(5, 2)), q(49, 16)}); report("box, ball through four walls");
  CHECK(g_irrational >= 20); CHECK(g_shared >= 10); CHECK(g_onSurface >= 30);
  std::printf("[vertices on the cut of a plane]\n");
  withPlane(sph, v3(q(2), q(-1), q(2)), q(3, 2)); report("sphere, slanted plane");
  withPlane(tor, v3(q(1), q(-1), q(0)), q(0)); report("torus, plane through the axis");
  withPlane(tor, v3(q(1), q(2), q(5)), q(0)); report("torus, slanted plane");
  withPlane(tor, EZ, q(1, 4)); report("torus, level plane");
  withPlane(box, v3(q(1), q(1), q(1)), q(4)); report("box, slanted plane");
  // random solids of revolution and extrusions
  std::printf("[random solids]\n");
  std::mt19937 rng(8128);
  auto rq = [&](int lo, int hi, int den) { return q((long long)(rng() % (unsigned)((hi - lo) * den + 1)) + (long long)lo * den, den); };
  for (int it = 0; it < 6; ++it) {
    const int n = 5 + it % 3; std::vector<V3> p; std::vector<Q> w;
    for (int i = 0; i < n; ++i) { const double a = 2 * PI * i / n; const Q r = q(1) + rq(-1, 1, 8) * q(1, 4);
      p.push_back(v3(q(3) + r * Q::fromDouble(std::round(std::cos(a) * 64) / 64), q(0), r * Q::fromDouble(std::round(std::sin(a) * 64) / 64))); w.push_back(it % 2 ? rq(0, 1, 2) + q(1, 2) : q(1)); }
    p.push_back(p[0]); w.push_back(w[0]);
    std::vector<Q> k = {q(0), q(0), q(0)}; for (int i = 1; i <= n - 2; ++i) k.push_back(q(i)); for (int i = 0; i < 3; ++i) k.push_back(q(n - 1));
    const NurbsCurve c = NurbsCurve::make(2, k, p, w);
    const NurbsSolid s = it % 2 ? extrusionSolid(c, v3(q(0), q(3), q(0))) : solidOfRevolution(c, O, EZ);
    withPlane(s, v3(rq(-2, 2, 2), rq(-2, 2, 2), q(2) + rq(0, 1, 2)), rq(-1, 1, 4));
    if (it < 3) withSphere(s, Sphere{v3(q(3) + rq(-1, 1, 6), it % 2 ? q(3, 2) : rq(-1, 1, 6), rq(-1, 1, 6)), q(1, 4)});
  }
  report("6 random solids, planes and balls");
  std::printf("\n%d checks, %d failed\n", g_checks, g_fail);
  return g_fail ? 1 : 0;
}
