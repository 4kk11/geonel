// tests_nurbs_section.cpp — the section of a NURBS solid by a plane as ordered, directed rings (nurbs_section.hpp).
// Referees: every ring closes; every point is in the plane (exactly); the rings are the loops of splitByPlane; the
// signed area of each ring (a polygon through its points and one more point on every arc, doubles) is positive for an
// outer rim and negative for a hole, as sectionTopology tells them apart by another route; the areas add up to about
// the section's.
#include "geonel/exact/nurbs_section.hpp"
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

static int g_sections = 0, g_rings = 0, g_holes = 0, g_chords = 0, g_refused = 0, g_sides = 0;

static void section(const char* name, const NurbsSolid& A, const V3& n, const Q& d, int wantRings = -1, bool quiet = false) {
  SectionRings R; try { R = sectionRings(A, n, d); } catch (const ncut_detail::Unsupported& e) { ++g_refused; if (!quiet) std::printf("  %-34s refused: %s\n", name, e.what()); CHECK(wantRings == -2); return; }
  const PlaneSplit& sp = R.split; ++g_sections; g_rings += (int)R.rings.size();
  CHECK((int)R.rings.size() == sp.sectionLoops); if (wantRings >= 0) CHECK((int)R.rings.size() == wantRings);
  for (const MVertex& v : R.points) CHECK(v.lin(q(0) - d, n).sign() == 0);
  SectionTopology T; bool haveT = true; try { T = sectionTopology(A, n, d); } catch (const ncut_detail::Unsupported&) { haveT = false; }
  const double nl = std::sqrt(dot(n, n).toDouble()); size_t edges = 0; double total = 0; int holes = 0;
  for (size_t i = 0; i < R.rings.size(); ++i) {
    const std::vector<SectionEdge>& ring = R.rings[i]; edges += ring.size(); std::vector<nsolid_detail::D3> poly;
    for (size_t k = 0; k < ring.size(); ++k) {
      const SectionEdge& e = ring[k]; CHECK(e.to == ring[(k + 1) % ring.size()].from); CHECK(e.from != e.to || ring.size() == 1);
      poly.push_back({R.points[e.from].p[0], R.points[e.from].p[1], R.points[e.from].p[2]});
      if (e.kind == 0 || e.kind == 1) {  // one more point, inside the arc
        const Cad& cad = sp.patches[e.owner].cad; const CadPiece& c = cad.pieces[e.piece]; double x, y;
        if (e.kind == 0) { const Pt2 m = cad.pointOn(e.piece); x = m.x.toDouble(); y = m.y.toDouble(); } else { x = cad.walls[c.wall].toDouble(); y = 0.5 * (cad.verts[c.vS].y.toDouble() + cad.verts[c.vE].y.toDouble()); }
        const ncut_detail::PatchD pd(A.patches[e.owner]); nsolid_detail::D3 X, Xs, Xt; pd.at(x, y, X, Xs, Xt); poly.push_back(X);
        // the arc's own direction is from its vertex vS to vE
        const MVertex vs = vertexOnPatch(chartOf(A.patches[e.owner]), cad.verts[c.vS]); CHECK(samePoint(vs, R.points[e.reversed ? e.to : e.from]));
      } else if (e.kind == 3) ++g_chords;
      else { const Cad& cad = sp.patches[e.owner].cad; const CadPiece& c = cad.pieces[e.piece]; CHECK(samePoint(vertexOnPatch(chartOf(A.patches[e.owner]), cad.verts[c.vS]), R.points[e.reversed ? e.to : e.from])); ++g_sides; }
    }
    nsolid_detail::D3 av{0, 0, 0}; for (size_t k = 0; k < poly.size(); ++k) av = av + nsolid_detail::crossD(poly[k], poly[(k + 1) % poly.size()]) * 0.5;
    const double area = (av.x * n[0].toDouble() + av.y * n[1].toDouble() + av.z * n[2].toDouble()) / nl; total += area;
    if (haveT) { const bool hole = T.isHole[R.loopOf[i]] != 0; holes += hole; CHECK(hole ? area < 0 : area > 0); }
  }
  CHECK(edges == sp.outline.size()); g_holes += holes;
  if (!R.rings.empty()) CHECK(total > 0.3 * sp.sectionArea && total < 1.1 * sp.sectionArea);
  if (!quiet) std::printf("  %-34s rings %zu (holes %d), edges %zu, points %zu; polygon area %.4f of %.4f\n", name, R.rings.size(), holes, edges, R.points.size(), total, sp.sectionArea);
}

int main() {
  const V3 EX = v3(q(1), q(0), q(0)), EY = v3(q(0), q(1), q(0));
  const NurbsSolid sph = solidOfRevolution(halfCircleXZ(q(3, 2)), O, EZ), tor = solidOfRevolution(circleXZ(q(2), q(0), q(1, 2)), O, EZ);
  const NurbsSolid cyl = solidOfRevolution(polyline({v3(q(1), q(0), q(0)), v3(q(1), q(0), q(2))}), O, EZ);
  const NurbsSolid box = extrusionSolid(polyline({v3(q(0), q(0), q(0)), v3(q(2), q(0), q(0)), v3(q(2), q(3), q(0)), v3(q(0), q(3), q(0)), v3(q(0), q(0), q(0))}), v3(q(0), q(0), q(5)));
  const NurbsSolid lbar = extrusionSolid(polyline({v3(q(0), q(0), q(0)), v3(q(3), q(0), q(0)), v3(q(3), q(1), q(0)), v3(q(1), q(1), q(0)), v3(q(1), q(2), q(0)), v3(q(0), q(2), q(0)), v3(q(0), q(0), q(0))}), v3(q(0), q(0), q(1)));
  std::printf("[known sections]\n");
  section("sphere, slanted plane", sph, v3(q(2), q(-1), q(2)), q(3, 2), 1);
  section("sphere, level plane", sph, EZ, q(1, 2), 1);
  section("sphere, a plane that misses", sph, EZ, q(5), 0);
  section("torus, level plane: a ring", tor, EZ, q(1, 4), 2);
  section("torus, plane through the axis", tor, v3(q(1), q(-1), q(0)), q(0), 2);
  section("torus, slanted plane", tor, v3(q(1), q(2), q(5)), q(0), 2);
  section("torus, plane off the hole", tor, EY, q(9, 5), 1);
  section("torus, the middle plane: a ring", tor, EZ, q(0), 2);
  section("torus, level plane, another height", tor, EZ, q(-1, 3), 2);
  { const NurbsSolid ring2 = solidOfRevolution(circleXZ(q(3), q(1), q(3, 4)), v3(q(0), q(0), q(0)), EZ); section("a larger torus off the origin, level", ring2, EZ, q(5, 4), 2); section("the same, slanted a little", ring2, v3(q(1), q(0), q(8)), q(8), 2); }
  section("cylinder, slanted through a cap", cyl, v3(q(1), q(0), q(1)), q(2), 1);
  section("cylinder, plane along the axis", cyl, v3(q(3), q(1), q(0)), q(1), 1);
  section("cylinder, the hoof", cyl, v3(q(1), q(0), q(-1)), q(0), 1);
  section("box, slanted plane", box, v3(q(1), q(1), q(1)), q(4), 1);
  section("box, plane through both caps", box, v3(q(2), q(1), q(0)), q(3), 1);
  section("L bar, across both arms", lbar, v3(q(1), q(1), q(0)), q(5, 2), 2);
  section("L bar, slanted", lbar, v3(q(1), q(1), q(1)), q(2), 1);
  section("box, a wall in the plane", box, EX, q(2), -2);  // refused
  CHECK(g_holes >= 4); CHECK(g_chords >= 6); CHECK(g_sides >= 8);
  std::printf("[random solids and planes]\n");
  std::mt19937 rng(6174);
  auto rq = [&](int lo, int hi, int den) { return q((long long)(rng() % (unsigned)((hi - lo) * den + 1)) + (long long)lo * den, den); };
  const int before = g_sections, refusedBefore = g_refused;
  for (int it = 0; it < 8; ++it) {
    const int nn = 5 + it % 3; std::vector<V3> p; std::vector<Q> w;
    for (int i = 0; i < nn; ++i) { const double a = 2 * PI * i / nn; const Q r = q(1) + rq(-1, 1, 8) * q(1, 4);
      p.push_back(v3(q(3) + r * Q::fromDouble(std::round(std::cos(a) * 64) / 64), q(0), r * Q::fromDouble(std::round(std::sin(a) * 64) / 64))); w.push_back(it % 2 ? rq(0, 1, 2) + q(1, 2) : q(1)); }
    p.push_back(p[0]); w.push_back(w[0]);
    std::vector<Q> k = {q(0), q(0), q(0)}; for (int i = 1; i <= nn - 2; ++i) k.push_back(q(i)); for (int i = 0; i < 3; ++i) k.push_back(q(nn - 1));
    const NurbsCurve c = NurbsCurve::make(2, k, p, w);
    const NurbsSolid s = it % 4 < 2 ? solidOfRevolution(c, O, EZ) : extrusionSolid(c, v3(rq(-1, 1, 2), rq(1, 3, 2), rq(-1, 1, 2)));
    for (int j = 0; j < 3; ++j) { V3 n = v3(rq(-2, 2, 2), rq(-2, 2, 2), rq(-2, 2, 2)); n[j] = q(2) + rq(0, 1, 2); const V3 x0 = v3(q(3) + rq(-1, 1, 4), it % 4 < 2 ? rq(-1, 1, 4) : q(1) + rq(-1, 1, 4), rq(-1, 1, 4)); section("", s, n, dot(n, x0), -1, true); }
  }
  std::printf("  %d sections of 8 random solids, %d refused; in all %d rings (%d holes), %d chords across caps\n", g_sections - before, g_refused - refusedBefore, g_rings, g_holes, g_chords);
  CHECK(g_sections - before >= 18);
  std::printf("\n%d checks, %d failed\n", g_checks, g_fail);
  return g_fail ? 1 : 0;
}
