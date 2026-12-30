// tests_nurbs_cut2.cpp — NURBS solids cut by two planes at once (nurbs_cut2.hpp): the volumes of the four parts,
// against the single cuts (nurbs_cut.hpp), closed formulas, and a clipped fine triangulation.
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
static bool near(double a, double b, double eps = 1e-7) { return std::fabs(a - b) <= eps * std::max(1.0, std::fabs(b)); }
static const double PI = std::acos(-1.0);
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

// ---- the referee: a fine triangulation clipped by both planes (no arrangement, no classification of cells)
struct D { double x, y, z; };
static D operator-(D a, D b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
static D operator+(D a, D b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
static D operator*(D a, double s) { return {a.x * s, a.y * s, a.z * s}; }
static double dotd(D a, D b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
static D crossd(D a, D b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
static std::vector<D> clipPoly(const std::vector<D>& in, D n, double d, double sg) {  // the part with sg (n.X - d) >= 0
  std::vector<D> out;
  for (size_t i = 0; i < in.size(); ++i) { const D p = in[i], r = in[(i + 1) % in.size()]; const double fp = sg * (dotd(n, p) - d), fr = sg * (dotd(n, r) - d);
    if (fp >= 0) out.push_back(p);
    if ((fp > 0 && fr < 0) || (fp < 0 && fr > 0)) out.push_back(p + (r - p) * (fp / (fp - fr))); }
  return out;
}
static void refereeVolumes(const NurbsSolid& A, const V3& n1q, const Q& d1q, const V3& n2q, const Q& d2q, double out[4], int N = 96) {
  const D n1{n1q[0].toDouble(), n1q[1].toDouble(), n1q[2].toDouble()}, n2{n2q[0].toDouble(), n2q[1].toDouble(), n2q[2].toDouble()}; const double d1 = d1q.toDouble(), d2 = d2q.toDouble();
  // a point on both planes
  const double a11 = dotd(n1, n1), a22 = dotd(n2, n2), a12 = dotd(n1, n2), det = a11 * a22 - a12 * a12;
  const D X0 = n1 * ((d1 * a22 - d2 * a12) / det) + n2 * ((d2 * a11 - d1 * a12) / det);
  for (int k = 0; k < 4; ++k) out[k] = 0;
  auto tri = [&](D a, D b, D c) {
    for (int k = 0; k < 4; ++k) {
      std::vector<D> poly = clipPoly(clipPoly({a, b, c}, n1, d1, k & 1 ? 1 : -1), n2, d2, k & 2 ? 1 : -1);
      for (size_t i = 1; i + 1 < poly.size(); ++i) out[k] += dotd(poly[0] - X0, crossd(poly[i] - poly[0], poly[i + 1] - poly[0])) / 6;
    }
  };
  for (size_t pi = 0; pi < A.patches.size(); ++pi) {
    const BezierPatch& p = A.patches[pi]; std::vector<D> g((N + 1) * (N + 1)); const ncut_detail::PatchD pd(p);
    for (int i = 0; i <= N; ++i) for (int j = 0; j <= N; ++j) { nsolid_detail::D3 X, Xs, Xt; pd.at((double)i / N, (double)j / N, X, Xs, Xt); g[i * (N + 1) + j] = {X.x, X.y, X.z}; }
    const bool fl = A.flip[pi];
    for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) {
      const D a = g[i * (N + 1) + j], b = g[(i + 1) * (N + 1) + j], c = g[(i + 1) * (N + 1) + j + 1], e = g[i * (N + 1) + j + 1];
      if (!fl) { tri(a, b, c); tri(a, c, e); } else { tri(a, c, b); tri(a, e, c); }
    }
  }
  const auto es = nsolid_detail::edgesOf(A);
  for (const auto& c : A.caps) {  // a fan (the caps of these tests are star-shaped about their centroid)
    std::vector<D> loop;
    for (auto [pi, k] : c.edges) { const std::vector<H4> cv = nsolid_detail::reversed(es[4 * pi + k].c); for (int i = 0; i < N; ++i) { nsolid_detail::D3 X, dX; nsolid_detail::curveAt(cv, (double)i / N, X, dX); loop.push_back({X.x, X.y, X.z}); } }
    D m{0, 0, 0}; for (const D& x : loop) m = m + x * (1.0 / loop.size());
    for (size_t i = 0; i < loop.size(); ++i) tri(m, loop[i], loop[(i + 1) % loop.size()]);
  }
}

// one wedge cut, with the checks every cut must pass: the four parts fill the solid, each pair adds up to a single cut,
// and exchanging the planes exchanges the parts
static int g_closures = 0;
static WedgeSplit wedge(const char* name, const NurbsSolid& A, const V3& n1, const Q& d1, const V3& n2, const Q& d2) {
  const WedgeSplit w = splitByTwoPlanes(A, n1, d1, n2, d2); const double total = volume(A);
  const PlaneSplit s1 = splitByPlane(A, n1, d1), s2 = splitByPlane(A, n2, d2);
  std::printf("  %-52s %.8f %.8f %.8f %.8f (sum - total %+.1e)\n", name, w.volume[0], w.volume[1], w.volume[2], w.volume[3], w.volume[0] + w.volume[1] + w.volume[2] + w.volume[3] - total);
  const double tol = 1e-7 * std::max(1.0, total);
  CHECK(std::fabs(w.volume[0] + w.volume[1] + w.volume[2] + w.volume[3] - total) < tol);
  CHECK(std::fabs(w.volume[0] + w.volume[2] - s1.volumeBelow) < tol && std::fabs(w.volume[1] + w.volume[3] - s1.volumeAbove) < tol);  // below / above plane 1
  CHECK(std::fabs(w.volume[0] + w.volume[1] - s2.volumeBelow) < tol && std::fabs(w.volume[2] + w.volume[3] - s2.volumeAbove) < tol);  // below / above plane 2
  for (int k = 0; k < 4; ++k) CHECK(w.volume[k] > -tol);
  // every part's boundary closes up: its patch cells and caps, its piece of the first section, its piece of the second
  if (!w.parallel && !w.faceInPlane) {
    try {
      const WedgeClosure c = wedgeClosure(A, n1, d1, n2, d2);
      const double scale = std::max(1.0, std::max(c.sectionArea1[0] + c.sectionArea1[1], c.sectionArea2[0] + c.sectionArea2[1]));
      std::printf("  %-52s closure %.1e %.1e %.1e %.1e; section 1 below/above plane 2: %.6f %.6f; section 2: %.6f %.6f\n", "", c.gap[0], c.gap[1], c.gap[2], c.gap[3], c.sectionArea1[0], c.sectionArea1[1], c.sectionArea2[0], c.sectionArea2[1]);
      for (int k = 0; k < 4; ++k) CHECK(c.gap[k] >= 0 && c.gap[k] < 1e-7 * scale);
      const PlaneSplit s1x = splitByPlane(A, n1, d1), s2x = splitByPlane(A, n2, d2);
      CHECK(std::fabs(c.sectionArea1[0] + c.sectionArea1[1] - s1x.sectionArea) < 1e-7 * scale && std::fabs(c.sectionArea2[0] + c.sectionArea2[1] - s2x.sectionArea) < 1e-7 * scale);
      ++g_closures;
    } catch (const ncut_detail::Unsupported& e) { std::printf("    closure not computed: %s\n", e.what()); }
  }
  const WedgeSplit sw = splitByTwoPlanes(A, n2, d2, n1, d1);
  CHECK(std::fabs(sw.volume[0] - w.volume[0]) < tol && std::fabs(sw.volume[1] - w.volume[2]) < tol && std::fabs(sw.volume[2] - w.volume[1]) < tol && std::fabs(sw.volume[3] - w.volume[3]) < tol);
  return w;
}

static void testKnown() {
  std::printf("[known wedges]  volumes of the parts (below 1, below 2) (above 1, below 2) (below 1, above 2) (above 1, above 2)\n");
  const NurbsSolid sph = solidOfRevolution(halfCircleXZ(q(3, 2)), O, EZ), tor = solidOfRevolution(circleXZ(q(2), q(0), q(1, 2)), O, EZ);
  const NurbsSolid cyl = solidOfRevolution(polyline({v3(q(1), q(0), q(0)), v3(q(1), q(0), q(2))}), O, EZ);
  const NurbsSolid box = extrusionSolid(polyline({v3(q(0), q(0), q(0)), v3(q(2), q(0), q(0)), v3(q(2), q(3), q(0)), v3(q(0), q(3), q(0)), v3(q(0), q(0), q(0))}), v3(q(0), q(0), q(5)));
  const double VS = 4.0 / 3 * PI * 3.375, VT = 2 * PI * PI * 2 * 0.25;
  WedgeSplit w = wedge("sphere, x = 0 and y = 0 (quarters)", sph, EX, q(0), EY, q(0));
  for (int k = 0; k < 4; ++k) CHECK(near(w.volume[k], VS / 4));
  w = wedge("sphere, x = 0 and x + y = 0 (45 degrees)", sph, EX, q(0), v3(q(1), q(1), q(0)), q(0));
  CHECK(near(w.volume[0], VS * 3 / 8) && near(w.volume[1], VS / 8) && near(w.volume[2], VS / 8) && near(w.volume[3], VS * 3 / 8));
  w = wedge("sphere, two slanted planes through the centre", sph, v3(q(1), q(2), q(2)), q(0), v3(q(2), q(-2), q(1)), q(0));  // perpendicular normals
  for (int k = 0; k < 4; ++k) CHECK(near(w.volume[k], VS / 4));
  w = wedge("sphere, z = 0 and x = 0", sph, EZ, q(0), EX, q(0));  // along the equator (patch borders) and a meridian
  for (int k = 0; k < 4; ++k) CHECK(near(w.volume[k], VS / 4));
  w = wedge("torus, x = 0 and y = 0 (quarters)", tor, EX, q(0), EY, q(0));
  for (int k = 0; k < 4; ++k) CHECK(near(w.volume[k], VT / 4));
  w = wedge("torus, z = 0 and x = y", tor, EZ, q(0), v3(q(1), q(-1), q(0)), q(0));
  for (int k = 0; k < 4; ++k) CHECK(near(w.volume[k], VT / 4));
  w = wedge("torus, x = 0 and 3x - 4y = 0", tor, EX, q(0), v3(q(3), q(-4), q(0)), q(0));  // the angle between the planes: atan(3/4) from the y axis
  { const double th = std::atan2(3.0, 4.0);  // the part x > 0, 3x - 4y < 0 is the sector between the directions (0, 1) and (4, 3): 90 degrees - atan(3/4)
    CHECK(near(w.volume[1], VT * (PI / 2 - th) / (2 * PI)) && near(w.volume[3], VT * (PI / 2 + th) / (2 * PI))); }
  w = wedge("cylinder, x = 0 and z = 1 (cuts through the side)", cyl, EX, q(0), EZ, q(1));
  for (int k = 0; k < 4; ++k) CHECK(near(w.volume[k], PI / 2));
  w = wedge("cylinder, x = 0 and y = 0 (both cut both caps)", cyl, EX, q(0), EY, q(0));
  for (int k = 0; k < 4; ++k) CHECK(near(w.volume[k], PI / 2));
  w = wedge("cylinder, x = 1/2 and y = 1/2 (off the axis)", cyl, EX, q(1, 2), EY, q(1, 2));
  { // the corner x > 1/2, y > 1/2 of the unit disk, times the height 2: area = integral over x from 1/2 to sqrt(3)/2 of (sqrt(1 - x^2) - 1/2)
    auto F = [](double x) { return 0.5 * (x * std::sqrt(1 - x * x) + std::asin(x)) - 0.5 * x; };
    CHECK(near(w.volume[3], 2 * (F(std::sqrt(0.75)) - F(0.5)))); }
  w = wedge("box, x = 1 and y = 1", box, EX, q(1), EY, q(1));
  CHECK(near(w.volume[0], 5) && near(w.volume[1], 5) && near(w.volume[2], 10) && near(w.volume[3], 10));
  w = wedge("box, two slanted planes through one corner", box, v3(q(1), q(1), q(1)), q(1), v3(q(1), q(0), q(-1)), q(0));
  double ref[4]; refereeVolumes(box, v3(q(1), q(1), q(1)), q(1), v3(q(1), q(0), q(-1)), q(0), ref);
  for (int k = 0; k < 4; ++k) CHECK(near(w.volume[k], ref[k], 1e-6));
}

static void testDegenerate() {
  std::printf("[planes in special position]\n");
  const NurbsSolid sph = solidOfRevolution(halfCircleXZ(q(3, 2)), O, EZ);
  const NurbsSolid cyl = solidOfRevolution(polyline({v3(q(1), q(0), q(0)), v3(q(1), q(0), q(2))}), O, EZ);
  const NurbsSolid box = extrusionSolid(polyline({v3(q(0), q(0), q(0)), v3(q(2), q(0), q(0)), v3(q(2), q(3), q(0)), v3(q(0), q(3), q(0)), v3(q(0), q(0), q(0))}), v3(q(0), q(0), q(5)));
  const double VS = 4.0 / 3 * PI * 3.375;
  // parallel planes: slabs
  WedgeSplit w = wedge("sphere, z = -1/2 and z = 1/2 (a slab)", sph, EZ, q(-1, 2), EZ, q(1, 2));
  { auto cap = [](double h) { const double k = 1.5 - h; return PI * k * k * (4.5 - k) / 3; };
    CHECK(w.parallel && near(w.volume[1], VS - 2 * cap(0.5)) && near(w.volume[0], cap(0.5)) && near(w.volume[3], cap(0.5)) && near(w.volume[2], 0)); }
  w = wedge("sphere, z = 1/2 and -z = 1/2 (normals opposed)", sph, EZ, q(1, 2), v3(q(0), q(0), q(-2)), q(1));
  { auto cap = [](double h) { const double k = 1.5 - h; return PI * k * k * (4.5 - k) / 3; };
    CHECK(w.parallel && near(w.volume[0], VS - 2 * cap(0.5)) && near(w.volume[1], cap(0.5)) && near(w.volume[2], cap(0.5)) && near(w.volume[3], 0)); }  // below both: -1/2 < z < 1/2
  // one plane misses, or touches
  w = wedge("sphere, x = 0 and a plane that misses", sph, EX, q(0), v3(q(1), q(1), q(1)), q(50));
  CHECK(near(w.volume[0], VS / 2) && near(w.volume[1], VS / 2) && near(w.volume[2], 0) && near(w.volume[3], 0));
  w = wedge("sphere, x = 0 and the tangent plane z = 3/2", sph, EX, q(0), EZ, q(3, 2));
  CHECK(near(w.volume[0], VS / 2) && near(w.volume[2], 0) && near(w.volume[3], 0));
  // the line of the two planes touches the sphere; lies in a cap; passes through a box edge
  w = wedge("sphere, x = 3/2 and y = 0 (the line touches)", sph, EX, q(3, 2), EY, q(0));
  CHECK(near(w.volume[0], VS / 2) && near(w.volume[2], VS / 2) && near(w.volume[1], 0) && near(w.volume[3], 0));
  w = wedge("cylinder, the top cap's plane and x = 0", cyl, EZ, q(2), EX, q(0));
  CHECK(near(w.volume[0], PI) && near(w.volume[2], PI) && near(w.volume[1], 0) && near(w.volume[3], 0));
  w = wedge("box, x = y and x = 0 (a side face's plane)", box, v3(q(1), q(-1), q(0)), q(0), EX, q(0));
  CHECK(near(w.volume[0], 0) && near(w.volume[1], 0) && near(w.volume[2], 20) && near(w.volume[3], 10));
  w = wedge("box, x = 1 and x = y (meet in a line inside)", box, EX, q(1), v3(q(1), q(-1), q(0)), q(0));
  CHECK(near(w.volume[0] + w.volume[1] + w.volume[2] + w.volume[3], 30));
  // refused: the same plane twice; both planes crossing a cap along parallel lines
  auto stage = [&](const std::function<void()>& f) { try { f(); } catch (const BoolError& e) { return e.stage; } catch (const ncut_detail::Unsupported&) { return std::string("unsupported"); } return std::string("ok"); };
  CHECK(stage([&] { splitByTwoPlanes(sph, EX, q(1), v3(q(2), q(0), q(0)), q(2)); }) == "input");
  CHECK(stage([&] { splitByTwoPlanes(sph, O, q(1), EX, q(0)); }) == "input");
  CHECK(stage([&] { splitByTwoPlanes(cyl, v3(q(1), q(0), q(1)), q(1, 2), v3(q(1), q(0), q(-1)), q(0)); }) == "unsupported");  // their line runs along y: both cross the bottom cap, in the parallel chords x = 1/2 and x = 0
  w = wedge("cylinder, x + z = 1 and x = z (only one crosses each cap)", cyl, v3(q(1), q(0), q(1)), q(1), v3(q(1), q(0), q(-1)), q(0));
  { double ref[4]; refereeVolumes(cyl, v3(q(1), q(0), q(1)), q(1), v3(q(1), q(0), q(-1)), q(0), ref, 160); for (int k = 0; k < 4; ++k) CHECK(near(w.volume[k], ref[k], 3e-4)); }
}

static void testRandom() {
  std::printf("[random solids and pairs of planes]\n");
  std::mt19937 rng(20261130);
  auto rq = [&](int lo, int hi, int den) { return q((long long)(rng() % (unsigned)((hi - lo) * den + 1)) + (long long)lo * den, den); };
  int cuts = 0, bad = 0, refused = 0, fourParts = 0, closed = 0; double worst = 0;
  for (int it = 0; it < 20; ++it) {
    const int n = 5 + it % 3; std::vector<V3> p; std::vector<Q> w;
    for (int i = 0; i < n; ++i) { const double a = 2 * PI * i / n; const Q r = q(1) + rq(-1, 1, 8) * q(1, 4);
      p.push_back(v3(q(3) + r * Q::fromDouble(std::round(std::cos(a) * 64) / 64), q(0), r * Q::fromDouble(std::round(std::sin(a) * 64) / 64))); w.push_back(it % 2 ? rq(0, 1, 2) + q(1, 2) : q(1)); }
    p.push_back(p[0]); w.push_back(w[0]);
    std::vector<Q> k = {q(0), q(0), q(0)}; for (int i = 1; i <= n - 2; ++i) k.push_back(q(i)); for (int i = 0; i < 3; ++i) k.push_back(q(n - 1));
    NurbsCurve c = NurbsCurve::make(2, k, p, w);
    const bool rev = it % 4 < 2;
    NurbsSolid s = rev ? solidOfRevolution(c, O, EZ) : extrusionSolid(c, v3(rq(-1, 1, 2), rq(1, 3, 2), rq(-1, 1, 2)));
    const V3 ctr = rev ? O : v3(q(3), q(1), q(0));
    const V3 n1 = v3(rq(-2, 2, 2), rq(-2, 2, 2), q(1) + rq(0, 2, 2)), n2 = v3(q(1) + rq(0, 2, 2), rq(-2, 2, 2), rq(-2, 2, 2));
    const Q d1 = dot(n1, ctr) + rq(-1, 1, 4), d2 = dot(n2, ctr) + rq(-1, 1, 4);
    WedgeSplit ws; try { ws = splitByTwoPlanes(s, n1, d1, n2, d2); } catch (const ncut_detail::Unsupported&) { ++refused; continue; } catch (const std::exception& e) { ++bad; std::printf("    %d: %s\n", it, e.what()); continue; }
    double ref[4]; refereeVolumes(s, n1, d1, n2, d2, ref);
    const double total = volume(s); double sum = 0, e = 0; int parts = 0;
    for (int kk = 0; kk < 4; ++kk) { sum += ws.volume[kk]; e = std::max(e, std::fabs(ws.volume[kk] - ref[kk]) / total); parts += ref[kk] > 0.02 * total; }
    ++cuts; fourParts += parts == 4; worst = std::max(worst, e);
    if (!ws.faceInPlane) {  // every part's boundary closes up (pieces of the two sections from the single cuts)
      try { const WedgeClosure wc = wedgeClosure(s, n1, d1, n2, d2); const double sc = std::max(1.0, wc.sectionArea1[0] + wc.sectionArea1[1] + wc.sectionArea2[0] + wc.sectionArea2[1]);
        for (int kk = 0; kk < 4; ++kk) if (!(wc.gap[kk] >= 0 && wc.gap[kk] < 1e-7 * sc)) { ++bad; std::printf("    %d: part %d does not close: %.1e\n", it, kk, wc.gap[kk]); }
        ++closed; } catch (const ncut_detail::Unsupported&) {}
    }
    if (e > 1e-3 || std::fabs(sum - total) > 1e-7 * total) { ++bad; std::printf("    %d (%s): %.6f %.6f %.6f %.6f against %.6f %.6f %.6f %.6f, total %.6f\n", it, rev ? "revolution" : "extrusion", ws.volume[0], ws.volume[1], ws.volume[2], ws.volume[3], ref[0], ref[1], ref[2], ref[3], total); }
  }
  std::printf("  %d cuts (%d with all four parts above 2%% of the solid), %d refused, %d wrong, largest difference from the triangulation %.1e of the volume\n", cuts, fourParts, refused, bad, worst);
  std::printf("  the boundaries of all four parts close up in %d of them\n", closed);
  CHECK(bad == 0 && cuts >= 15 && fourParts >= 6 && closed >= 12);
}

// ---- which loops of a section are outer rims and which are holes
// The referee (doubles): the triangulation's crossing segments chained into polygons; a polygon is a hole when one of
// its corners lies inside an odd number of the other polygons.
static std::vector<int> g_refHoles;  // filled by refereeNesting: the numbers of holes of the faces, sorted
static void refereeNesting(const NurbsSolid& A, const V3& nq, const Q& dq, int& outer, int& holes, int N = 96) {
  const D n{nq[0].toDouble(), nq[1].toDouble(), nq[2].toDouble()}; const double d = dq.toDouble() + 1.2345e-7 * std::sqrt(nq[0].toDouble() * nq[0].toDouble() + nq[1].toDouble() * nq[1].toDouble() + nq[2].toDouble() * nq[2].toDouble());  // a hair off, so that no grid point lies in the plane
  std::vector<std::pair<D, D>> segs;
  auto tri = [&](D a, D b, D c) {
    std::vector<D> pts; const D in[3] = {a, b, c};
    for (int i = 0; i < 3; ++i) { const D p = in[i], r = in[(i + 1) % 3]; const double fp = dotd(n, p) - d, fr = dotd(n, r) - d; if ((fp > 0 && fr < 0) || (fp < 0 && fr > 0)) pts.push_back(p + (r - p) * (fp / (fp - fr))); }
    if (pts.size() == 2) segs.push_back({pts[0], pts[1]});
  };
  for (size_t pi = 0; pi < A.patches.size(); ++pi) {
    const ncut_detail::PatchD pd(A.patches[pi]); std::vector<D> g((N + 1) * (N + 1));
    for (int i = 0; i <= N; ++i) for (int j = 0; j <= N; ++j) { nsolid_detail::D3 X, Xs, Xt; pd.at((double)i / N, (double)j / N, X, Xs, Xt); g[i * (N + 1) + j] = {X.x, X.y, X.z}; }
    for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) { tri(g[i * (N + 1) + j], g[(i + 1) * (N + 1) + j], g[(i + 1) * (N + 1) + j + 1]); tri(g[i * (N + 1) + j], g[(i + 1) * (N + 1) + j + 1], g[i * (N + 1) + j + 1]); }
  }
  const auto es = nsolid_detail::edgesOf(A);
  for (const auto& c : A.caps) {
    std::vector<D> loop;
    for (auto [pi, k] : c.edges) { const std::vector<H4> cv = nsolid_detail::reversed(es[4 * pi + k].c); for (int i = 0; i < N; ++i) { nsolid_detail::D3 X, dX; nsolid_detail::curveAt(cv, (double)i / N, X, dX); loop.push_back({X.x, X.y, X.z}); } }
    D m{0, 0, 0}; for (const D& x : loop) m = m + x * (1.0 / loop.size());
    for (size_t i = 0; i < loop.size(); ++i) tri(m, loop[i], loop[(i + 1) % loop.size()]);
  }
  // chain the segments
  std::vector<D> pts; auto idOf = [&](D x) { for (size_t i = 0; i < pts.size(); ++i) { const D e = pts[i] - x; if (dotd(e, e) < 1e-16) return (int)i; } pts.push_back(x); return (int)pts.size() - 1; };
  std::vector<std::vector<int>> adj; for (auto& sg : segs) { const int u = idOf(sg.first), v = idOf(sg.second); if (u == v) continue; adj.resize(pts.size()); adj[u].push_back(v); adj[v].push_back(u); }
  adj.resize(pts.size());
  const D w = n * (1 / std::sqrt(dotd(n, n))), helper = std::fabs(w.x) < 0.7 ? D{1, 0, 0} : D{0, 1, 0}; D u = crossd(w, helper); u = u * (1 / std::sqrt(dotd(u, u))); const D v = crossd(w, u);
  std::vector<std::vector<std::pair<double, double>>> polys; std::vector<char> used(pts.size(), 0);
  for (size_t s0 = 0; s0 < pts.size(); ++s0) {
    if (used[s0] || adj[s0].size() != 2) continue;
    std::vector<std::pair<double, double>> poly; int prev = -1, cur = (int)s0;
    while (!used[cur]) { used[cur] = 1; poly.push_back({dotd(pts[cur], u), dotd(pts[cur], v)}); int nx = adj[cur][0] == prev ? adj[cur][1] : adj[cur][0]; if (adj[cur].size() != 2) break; prev = cur; cur = nx; }
    polys.push_back(poly);
  }
  auto inside = [](const std::vector<std::pair<double, double>>& poly, std::pair<double, double> q0) { bool in = false; for (size_t i = 0, j = poly.size() - 1; i < poly.size(); j = i++) if ((poly[i].second > q0.second) != (poly[j].second > q0.second) && q0.first < (poly[j].first - poly[i].first) * (q0.second - poly[i].second) / (poly[j].second - poly[i].second) + poly[i].first) in = !in; return in; };
  outer = holes = 0; std::vector<int> depth(polys.size(), 0), holesIn(polys.size(), 0);
  for (size_t i = 0; i < polys.size(); ++i) { for (size_t j = 0; j < polys.size(); ++j) if (j != i && inside(polys[j], polys[i][0])) ++depth[i]; (depth[i] % 2 ? holes : outer)++; }
  // a hole belongs to the outer polygon that contains it and lies one level above
  for (size_t i = 0; i < polys.size(); ++i) if (depth[i] % 2) for (size_t j = 0; j < polys.size(); ++j) if (j != i && depth[j] == depth[i] - 1 && inside(polys[j], polys[i][0])) ++holesIn[j];
  g_refHoles.clear(); for (size_t i = 0; i < polys.size(); ++i) if (depth[i] % 2 == 0) g_refHoles.push_back(holesIn[i]);
  std::sort(g_refHoles.begin(), g_refHoles.end());
}
// the referee for the number of separate pieces: the display mesh of the part (doubles), its triangles joined where
// corners coincide
static int refereeShells(const NurbsSolid& A, const V3& n, const Q& d, int side) {
  const DisplayMesh m = tessellateSide(A, n, d, side, 40); const size_t nt = m.pos.size() / 9; if (!nt) return 0;
  std::map<std::array<long long, 3>, int> ids; std::vector<int> uf;
  auto idOf = [&](const double* p) { const std::array<long long, 3> k{std::llround(p[0] * 1e6), std::llround(p[1] * 1e6), std::llround(p[2] * 1e6)}; auto it = ids.find(k); if (it == ids.end()) { it = ids.emplace(k, (int)uf.size()).first; uf.push_back((int)uf.size()); } return it->second; };
  auto find = [&](int x) { while (uf[x] != x) x = uf[x] = uf[uf[x]]; return x; };
  for (size_t t = 0; t < nt; ++t) { const int a = idOf(&m.pos[9 * t]), b = idOf(&m.pos[9 * t + 3]), c = idOf(&m.pos[9 * t + 6]); uf[find(a)] = find(b); uf[find(b)] = find(c); }
  int comps = 0; for (size_t i = 0; i < uf.size(); ++i) comps += find((int)i) == (int)i;
  return comps;
}
static SectionTopology topo(const char* name, const NurbsSolid& A, const V3& n, const Q& d, int outer, int holes, bool referee = true) {
  const SectionTopology t = sectionTopology(A, n, d); const PlaneSplit sp = splitByPlane(A, n, d);
  std::printf("  %-50s outer rims %d, holes %d; Euler characteristic of the section %lld, of the two parts' boundaries %lld / %lld (%d lines)\n", name, t.outer, t.holes, t.chiSection, t.chiBelow, t.chiAbove, t.lines);
  CHECK(t.outer == outer && t.holes == holes && t.outer + t.holes == sp.sectionLoops && t.chiSection == outer - holes);
  CHECK(t.chiBelow % 2 == 0 && t.chiAbove % 2 == 0);  // closed surfaces
  // the faces: one per outer rim; every loop bounds a face; the holes are shared out as the referee sees them
  CHECK(t.faces == outer && (int)t.faceOfLoop.size() == sp.sectionLoops && (int)t.holesOfFace.size() == t.faces);
  { int hs = 0; for (int h : t.holesOfFace) hs += h; CHECK(hs == holes); for (int f : t.faceOfLoop) CHECK(f >= 0 && f < t.faces); }
  if (referee) { int ro, rh; refereeNesting(A, n, d, ro, rh); CHECK(ro == outer && rh == holes); std::vector<int> mine = t.holesOfFace; std::sort(mine.begin(), mine.end()); CHECK(mine == g_refHoles); }
  // the cut solids: pieces and handles
  std::printf("  %-50s below: %d piece(s), genus %lld; above: %d piece(s), genus %lld\n", "", t.shellsBelow, t.genusBelow, t.shellsAbove, t.genusAbove);
  CHECK(t.genusBelow >= 0 && t.genusAbove >= 0 && t.shellsBelow >= 1 && t.shellsAbove >= 1);
  if (referee) CHECK(refereeShells(A, n, d, -1) == t.shellsBelow && refereeShells(A, n, d, +1) == t.shellsAbove);
  return t;
}
#define SOLIDS(t, sb, gb, sa, ga) CHECK((t).shellsBelow == (sb) && (t).genusBelow == (gb) && (t).shellsAbove == (sa) && (t).genusAbove == (ga))
static void testTopology() {
  std::printf("[the loops of a section: outer rims and holes]\n");
  const NurbsSolid sph = solidOfRevolution(halfCircleXZ(q(3, 2)), O, EZ), tor = solidOfRevolution(circleXZ(q(2), q(0), q(1, 2)), O, EZ);
  const NurbsSolid cyl = solidOfRevolution(polyline({v3(q(1), q(0), q(0)), v3(q(1), q(0), q(2))}), O, EZ);
  const NurbsSolid tube = solidOfRevolution(polyline({v3(q(1), q(0), q(0)), v3(q(2), q(0), q(0)), v3(q(2), q(0), q(1)), v3(q(1), q(0), q(1)), v3(q(1), q(0), q(0))}), O, EZ);  // a washer: inner radius 1, outer 2, height 1
  const NurbsSolid lbar = extrusionSolid(polyline({v3(q(0), q(0), q(0)), v3(q(3), q(0), q(0)), v3(q(3), q(1), q(0)), v3(q(1), q(1), q(0)), v3(q(1), q(2), q(0)), v3(q(0), q(2), q(0)), v3(q(0), q(0), q(0))}), v3(q(0), q(0), q(1)));
  SectionTopology t = topo("sphere, slanted plane", sph, v3(q(2), q(-1), q(2)), q(3, 2), 1, 0);
  CHECK(t.chiBelow == 2 && t.chiAbove == 2);  // two balls
  SOLIDS(t, 1, 0, 1, 0);
  t = topo("torus, plane through the axis", tor, v3(q(1), q(-1), q(0)), q(0), 2, 0);
  CHECK(t.chiBelow == 2 && t.chiAbove == 2);  // two half tori: balls
  SOLIDS(t, 1, 0, 1, 0);
  t = topo("torus, horizontal plane z = 1/4", tor, EZ, q(1, 4), 1, 1);
  CHECK(t.chiBelow == 0 && t.chiAbove == 0);  // the section is a ring; both parts are solid tori
  SOLIDS(t, 1, 1, 1, 1);
  t = topo("torus, plane beyond the hole (x = 2)", tor, EX, q(2), 1, 0);
  CHECK(t.chiBelow == 0 && t.chiAbove == 2);  // a ball cut off a solid torus
  SOLIDS(t, 1, 1, 1, 0);
  t = topo("torus, steep plane through the centre", tor, v3(q(1), q(2), q(5)), q(0), 2, 0);  // steeper than the Villarceau angle: two ovals
  CHECK(t.chiBelow == 2 && t.chiAbove == 2);
  t = topo("torus, flat plane through the centre", tor, v3(q(1), q(1), q(10)), q(0), 1, 1);  // flatter: an inner and an outer curve
  CHECK(t.chiBelow == 0 && t.chiAbove == 0);
  t = topo("cylinder, slanted plane through both caps", cyl, v3(q(1), q(1), q(1)), q(1), 1, 0);
  CHECK(t.chiBelow == 2 && t.chiAbove == 2);
  t = topo("washer, horizontal plane", tube, EZ, q(1, 2), 1, 1);
  CHECK(t.chiBelow == 0 && t.chiAbove == 0);
  t = topo("washer, plane through the axis", tube, v3(q(1), q(-1), q(0)), q(0), 2, 0);
  CHECK(t.chiBelow == 2 && t.chiAbove == 2);
  t = topo("washer, plane x = 3/2 (beyond the hole)", tube, EX, q(3, 2), 1, 0);
  CHECK(t.chiBelow == 0 && t.chiAbove == 2);
  t = topo("washer, plane x = 1/2 (through the hole)", tube, EX, q(1, 2), 2, 0);
  CHECK(t.chiBelow == 2 && t.chiAbove == 2);
  t = topo("L bar, plane across both arms", lbar, v3(q(1), q(1), q(0)), q(5, 2), 2, 0, false);  // (the referee fills caps by a fan from their centroid: wrong for an L)
  CHECK(t.chiBelow == 2 && t.chiAbove == 4);  // one piece below, two tips above
  SOLIDS(t, 1, 0, 2, 0);
  {  // a ball inside the hole of the torus (two shells): the section is a ring with a disk in its hole - two faces, nested
    const NurbsSolid both = solidFrom({revolve(circleXZ(q(2), q(0), q(1, 2)), O, EZ), revolve(halfCircleXZ(q(1)), O, EZ)});
    t = topo("torus with a ball in its hole, horizontal plane", both, EZ, q(1, 4), 2, 1);
    std::vector<int> hs = t.holesOfFace; std::sort(hs.begin(), hs.end());
    CHECK(t.faces == 2 && hs == std::vector<int>({0, 1}) && t.chiBelow == 2 && t.chiAbove == 2);  // (a solid torus and a ball on each side: 0 + 2)
    SOLIDS(t, 2, 1, 2, 1);  // two pieces on each side, one of them with a handle
    t = topo("torus with a ball in its hole, slanted plane", both, v3(q(1), q(1), q(10)), q(1), 2, 1);
  }
  // an outline that is not made of simple loops is refused
  bool refused = false; try { sectionTopology(tor, EX, q(3, 2)); } catch (const ncut_detail::Unsupported&) { refused = true; }
  CHECK(refused);
  // no section at all
  const SectionTopology none = sectionTopology(sph, EZ, q(5)); CHECK(none.outer == 0 && none.holes == 0 && none.chiBelow == 2 && none.chiAbove == 0);
  // random rings (solids of revolution of wobbly profiles) and planes, against the referee
  std::mt19937 rng(4711);
  auto rq = [&](int lo, int hi, int den) { return q((long long)(rng() % (unsigned)((hi - lo) * den + 1)) + (long long)lo * den, den); };
  int cuts = 0, bad = 0, refusedN = 0, withHoles = 0, two = 0, twoPieces = 0, handles = 0;
  for (int it = 0; it < 16; ++it) {
    const int nn = 5 + it % 3; std::vector<V3> p; std::vector<Q> w;
    for (int i = 0; i < nn; ++i) { const double a = 2 * PI * i / nn; const Q r = q(1) + rq(-1, 1, 8) * q(1, 4);
      p.push_back(v3(q(3) + r * Q::fromDouble(std::round(std::cos(a) * 64) / 64), q(0), r * Q::fromDouble(std::round(std::sin(a) * 64) / 64))); w.push_back(it % 2 ? rq(0, 1, 2) + q(1, 2) : q(1)); }
    p.push_back(p[0]); w.push_back(w[0]);
    std::vector<Q> k = {q(0), q(0), q(0)}; for (int i = 1; i <= nn - 2; ++i) k.push_back(q(i)); for (int i = 0; i < 3; ++i) k.push_back(q(nn - 1));
    const NurbsSolid s = solidOfRevolution(NurbsCurve::make(2, k, p, w), O, EZ);
    // flat planes (rings in the section), steep ones (two ovals), and planes off the centre
    const V3 nrm = it % 3 == 0 ? v3(rq(-1, 1, 4), rq(-1, 1, 4), q(4)) : it % 3 == 1 ? v3(q(2), rq(-2, 2, 2), rq(-1, 1, 2)) : v3(rq(-2, 2, 2), rq(-2, 2, 2), q(1));
    const Q d = it % 3 == 0 ? rq(-1, 1, 4) : rq(-2, 2, 2);
    SectionTopology t; try { t = sectionTopology(s, nrm, d); } catch (const ncut_detail::Unsupported&) { ++refusedN; continue; } catch (const std::exception& e) { ++bad; std::printf("    %d: %s\n", it, e.what()); continue; }
    int ro, rh; refereeNesting(s, nrm, d, ro, rh); ++cuts; withHoles += t.holes > 0; two += t.outer >= 2;
    if (t.genusBelow < 0 || t.genusAbove < 0 || refereeShells(s, nrm, d, -1) != t.shellsBelow || refereeShells(s, nrm, d, +1) != t.shellsAbove) { ++bad; std::printf("    %d: pieces %d / %d, genus %lld / %lld; the mesh sees %d / %d pieces\n", it, t.shellsBelow, t.shellsAbove, t.genusBelow, t.genusAbove, refereeShells(s, nrm, d, -1), refereeShells(s, nrm, d, +1)); }
    twoPieces += t.shellsBelow + t.shellsAbove >= 3; handles += t.genusBelow + t.genusAbove >= 1;
    { std::vector<int> mine = t.holesOfFace; std::sort(mine.begin(), mine.end()); if (mine != g_refHoles || t.faces != t.outer) { ++bad; std::printf("    %d: the holes are shared out differently\n", it); } }
    if (ro != t.outer || rh != t.holes || t.chiBelow % 2 || t.chiAbove % 2) { ++bad; std::printf("    %d: outer %d holes %d, the triangulation sees %d and %d\n", it, t.outer, t.holes, ro, rh); }
  }
  std::printf("  %d random cuts (%d with a hole in the section, %d with two or more outer rims; %d that fall into three or more pieces, %d that keep a handle), %d refused, %d wrong\n", cuts, withHoles, two, twoPieces, handles, refusedN, bad);
  CHECK(bad == 0 && cuts >= 12 && withHoles >= 2 && two >= 2);
}

// ---- a second plane across a section: the chords
// The referee: the triangulation's crossing segments with the first plane, cut by the second plane; the points on the
// line in order, joined in pairs.
static double refereeChordLength(const NurbsSolid& A, const V3& nq, const Q& dq, const V3& mq, const Q& d2q, int& count, int N = 96) {
  const D n{nq[0].toDouble(), nq[1].toDouble(), nq[2].toDouble()}, m{mq[0].toDouble(), mq[1].toDouble(), mq[2].toDouble()}; const double d = dq.toDouble() + 1.2345e-7 * std::sqrt(dotd(n, n)), d2 = d2q.toDouble() + 0.7071e-7 * std::sqrt(dotd(m, m));
  const D dir = crossd(n, m); std::vector<double> lam;
  auto tri = [&](D a, D b, D c) {
    std::vector<D> pts; const D in[3] = {a, b, c};
    for (int i = 0; i < 3; ++i) { const D p = in[i], r = in[(i + 1) % 3]; const double fp = dotd(n, p) - d, fr = dotd(n, r) - d; if ((fp > 0 && fr < 0) || (fp < 0 && fr > 0)) pts.push_back(p + (r - p) * (fp / (fp - fr))); }
    if (pts.size() != 2) return;
    const double g0 = dotd(m, pts[0]) - d2, g1 = dotd(m, pts[1]) - d2;
    if ((g0 > 0 && g1 < 0) || (g0 < 0 && g1 > 0)) lam.push_back(dotd(dir, pts[0] + (pts[1] - pts[0]) * (g0 / (g0 - g1))));
  };
  for (size_t pi = 0; pi < A.patches.size(); ++pi) {
    const ncut_detail::PatchD pd(A.patches[pi]); std::vector<D> g((N + 1) * (N + 1));
    for (int i = 0; i <= N; ++i) for (int j = 0; j <= N; ++j) { nsolid_detail::D3 X, Xs, Xt; pd.at((double)i / N, (double)j / N, X, Xs, Xt); g[i * (N + 1) + j] = {X.x, X.y, X.z}; }
    for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) { tri(g[i * (N + 1) + j], g[(i + 1) * (N + 1) + j], g[(i + 1) * (N + 1) + j + 1]); tri(g[i * (N + 1) + j], g[(i + 1) * (N + 1) + j + 1], g[i * (N + 1) + j + 1]); }
  }
  const auto es = nsolid_detail::edgesOf(A);
  for (const auto& c : A.caps) {
    std::vector<D> loop;
    for (auto [pi, k] : c.edges) { const std::vector<H4> cv = nsolid_detail::reversed(es[4 * pi + k].c); for (int i = 0; i < N; ++i) { nsolid_detail::D3 X, dX; nsolid_detail::curveAt(cv, (double)i / N, X, dX); loop.push_back({X.x, X.y, X.z}); } }
    D ctr{0, 0, 0}; for (const D& x : loop) ctr = ctr + x * (1.0 / loop.size());
    for (size_t i = 0; i < loop.size(); ++i) tri(ctr, loop[i], loop[(i + 1) % loop.size()]);
  }
  std::sort(lam.begin(), lam.end()); double len = 0; count = (int)lam.size() / 2;
  for (size_t i = 0; i + 1 < lam.size(); i += 2) len += lam[i + 1] - lam[i];
  return len / std::sqrt(dotd(dir, dir));
}
static SectionChords chords(const char* name, const NurbsSolid& A, const V3& n, const Q& d, const V3& m, const Q& d2, int count, bool referee = true) {
  const SectionChords c = sectionChords(A, n, d, m, d2);
  std::printf("  %-52s %zu chords, total length %.9f\n", name, c.chords.size(), c.length);
  CHECK((int)c.chords.size() == count);
  for (auto& ch : c.chords) CHECK(ch.first.est < ch.second.est);
  if (referee) { int rc; const double rl = refereeChordLength(A, n, d, m, d2, rc); CHECK(rc == count && near(c.length, rl, 2e-3)); }
  // the same line seen from the other plane: the chords of the second plane's section along the first plane
  const SectionChords o = sectionChords(A, m, d2, n, d);
  CHECK(o.chords.size() == c.chords.size() && near(o.length, c.length, 1e-9));
  return c;
}
static void testChords() {
  std::printf("[a second plane across a section]\n");
  const NurbsSolid sph = solidOfRevolution(halfCircleXZ(q(3, 2)), O, EZ), tor = solidOfRevolution(circleXZ(q(2), q(0), q(1, 2)), O, EZ);
  const NurbsSolid cyl = solidOfRevolution(polyline({v3(q(1), q(0), q(0)), v3(q(1), q(0), q(2))}), O, EZ);
  const NurbsSolid lbar = extrusionSolid(polyline({v3(q(0), q(0), q(0)), v3(q(3), q(0), q(0)), v3(q(3), q(1), q(0)), v3(q(1), q(1), q(0)), v3(q(1), q(2), q(0)), v3(q(0), q(2), q(0)), v3(q(0), q(0), q(0))}), v3(q(0), q(0), q(1)));
  SectionChords c = chords("sphere, z = 1/2 crossed by x = 1/4", sph, EZ, q(1, 2), EX, q(1, 4), 1);
  CHECK(near(c.length, 2 * std::sqrt(2.25 - 0.25 - 0.0625)));  // a chord of the sphere at distance sqrt(1/4 + 1/16) from the centre
  c = chords("sphere, two slanted planes", sph, v3(q(1), q(2), q(2)), q(1), v3(q(2), q(-1), q(1)), q(1, 2), 1);
  c = chords("torus, y = 0 crossed by z = 0 (two disks)", tor, EY, q(0), EZ, q(0), 2);
  CHECK(near(c.length, 2.0));  // a diameter of each of the two circles of radius 1/2
  c = chords("torus, z = 0 crossed by y = 0 (a ring)", tor, EZ, q(0), EY, q(0), 2);
  CHECK(near(c.length, 2.0));  // the ring between the radii 3/2 and 5/2, crossed through its centre
  c = chords("torus, z = 1/4 crossed by x = 1/4", tor, EZ, q(1, 4), EX, q(1, 4), 2);
  { const double a = std::sqrt(0.1875), ro = 2 + a, ri = 2 - a, x = 0.25; CHECK(near(c.length, 2 * (std::sqrt(ro * ro - x * x) - std::sqrt(ri * ri - x * x)))); }
  c = chords("torus, z = 1/4 crossed by x = 9/4 (beyond the hole)", tor, EZ, q(1, 4), EX, q(9, 4), 1);
  { const double a = std::sqrt(0.1875), ro = 2 + a; CHECK(near(c.length, 2 * std::sqrt(ro * ro - 2.25 * 2.25))); }
  c = chords("cylinder, z = 1 crossed by x = 1/2", cyl, EZ, q(1), EX, q(1, 2), 1);
  CHECK(near(c.length, std::sqrt(3.0)));
  c = chords("cylinder, x = 1/2 crossed by z = 1 (the section is a rectangle)", cyl, EX, q(1, 2), EZ, q(1), 1);
  CHECK(near(c.length, std::sqrt(3.0)));
  c = chords("cylinder, slanted plane crossed by a plane through both caps' chords", cyl, v3(q(1), q(1), q(1)), q(1), v3(q(1), q(-1), q(0)), q(0), 1);
  c = chords("L bar, z = 1/2 crossed by x + y = 5/2 (two chords)", lbar, EZ, q(1, 2), v3(q(1), q(1), q(0)), q(5, 2), 2, false);
  CHECK(near(c.length, std::sqrt(2.0) + std::sqrt(2.0) / 2));
  c = chords("L bar, x + y = 5/2 crossed by z = 1/2", lbar, v3(q(1), q(1), q(0)), q(5, 2), EZ, q(1, 2), 2, false);
  CHECK(near(c.length, std::sqrt(2.0) + std::sqrt(2.0) / 2));
  // the second plane misses the section: no chords
  c = chords("sphere, z = 1/2 and a plane that misses", sph, EZ, q(1, 2), EX, q(5), 0);
  CHECK(c.length == 0);
  bool thrown = false; try { sectionChords(sph, EZ, q(0), EZ, q(1)); } catch (const BoolError& e) { thrown = e.stage == "input"; }
  CHECK(thrown);
  // random rings and pairs of planes
  std::mt19937 rng(987);
  auto rq = [&](int lo, int hi, int den) { return q((long long)(rng() % (unsigned)((hi - lo) * den + 1)) + (long long)lo * den, den); };
  int cuts = 0, bad = 0, refusedN = 0, multi = 0;
  for (int it = 0; it < 14; ++it) {
    const int nn = 5 + it % 3; std::vector<V3> p; std::vector<Q> w;
    for (int i = 0; i < nn; ++i) { const double a = 2 * PI * i / nn; const Q r = q(1) + rq(-1, 1, 8) * q(1, 4);
      p.push_back(v3(q(3) + r * Q::fromDouble(std::round(std::cos(a) * 64) / 64), q(0), r * Q::fromDouble(std::round(std::sin(a) * 64) / 64))); w.push_back(it % 2 ? rq(0, 1, 2) + q(1, 2) : q(1)); }
    p.push_back(p[0]); w.push_back(w[0]);
    std::vector<Q> k = {q(0), q(0), q(0)}; for (int i = 1; i <= nn - 2; ++i) k.push_back(q(i)); for (int i = 0; i < 3; ++i) k.push_back(q(nn - 1));
    const NurbsSolid s = solidOfRevolution(NurbsCurve::make(2, k, p, w), O, EZ);
    const V3 n1 = v3(rq(-1, 1, 4), rq(-1, 1, 4), q(2)), n2 = v3(q(2), rq(-2, 2, 2), rq(-1, 1, 2)); const Q d1 = rq(-1, 1, 4), d2 = rq(-2, 2, 2);
    SectionChords sc; try { sc = sectionChords(s, n1, d1, n2, d2); } catch (const ncut_detail::Unsupported&) { ++refusedN; continue; } catch (const std::exception& e) { ++bad; std::printf("    %d: %s\n", it, e.what()); continue; }
    int rc; const double rl = refereeChordLength(s, n1, d1, n2, d2, rc); ++cuts; multi += sc.chords.size() >= 2;
    if ((int)sc.chords.size() != rc || !near(sc.length, rl, 3e-3)) { ++bad; std::printf("    %d: %zu chords of length %.6f, the triangulation sees %d of length %.6f\n", it, sc.chords.size(), sc.length, rc, rl); }
  }
  std::printf("  %d random pairs of planes (%d with two or more chords), %d refused, %d wrong\n", cuts, multi, refusedN, bad);
  CHECK(bad == 0 && cuts >= 10 && multi >= 3);
}

int main() {
  try { testKnown(); testDegenerate(); testRandom(); testTopology(); testChords();
    std::printf("[closure] checked on %d wedge cuts\n", g_closures); CHECK(g_closures >= 12); }
  catch (const std::exception& e) { std::printf("EXCEPTION: %s\n", e.what()); return 2; }
  std::printf("\n%d checks, %d failed\n", g_checks, g_fail);
  return g_fail ? 1 : 0;
}
