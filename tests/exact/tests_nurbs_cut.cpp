// tests_nurbs_cut.cpp — NURBS solids cut by a plane (nurbs_cut.hpp): the exact classification of the boundary and the
// volumes of the two parts, against closed formulas and against a clipped fine triangulation.
#include "geonel/exact/nurbs_cut.hpp"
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
static bool near(double a, double b, double eps = 1e-7) { return std::fabs(a - b) <= eps * std::max(1.0, std::fabs(b)); }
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

// ---- the referee: a fine triangulation of the boundary, clipped by the plane. The flux of X - X0 (X0 in the plane)
// through the clipped triangles is three times the volume on that side; the section adds nothing. No arrangement, no
// classification of cells: only points of the patches and of the caps' edges.
struct D { double x, y, z; };
static D operator-(D a, D b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
static D operator+(D a, D b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
static D operator*(D a, double s) { return {a.x * s, a.y * s, a.z * s}; }
static double dotd(D a, D b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
static D crossd(D a, D b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
static std::vector<std::pair<D, D>>* g_segs = nullptr;  // when set: the segments in which the triangles cross the plane
static void clipTri(D a, D b, D c, D n, double d, D X0, double out[2]) {
  if (g_segs) {
    std::vector<D> pts; const D in[3] = {a, b, c};
    for (int i = 0; i < 3; ++i) { const D p = in[i], r = in[(i + 1) % 3]; const double fp = dotd(n, p) - d, fr = dotd(n, r) - d; if ((fp > 0 && fr < 0) || (fp < 0 && fr > 0)) pts.push_back(p + (r - p) * (fp / (fp - fr))); else if (fp == 0) pts.push_back(p); }
    if (pts.size() == 2) g_segs->push_back({pts[0], pts[1]});
  }
  for (int side = 0; side < 2; ++side) {
    const double sg = side ? 1 : -1; std::vector<D> poly, in{a, b, c};
    for (int i = 0; i < 3; ++i) {
      const D p = in[i], r = in[(i + 1) % 3]; const double fp = sg * (dotd(n, p) - d), fr = sg * (dotd(n, r) - d);
      if (fp >= 0) poly.push_back(p);
      if ((fp > 0 && fr < 0) || (fp < 0 && fr > 0)) poly.push_back(p + (r - p) * (fp / (fp - fr)));
    }
    for (size_t i = 1; i + 1 < poly.size(); ++i) out[side] += dotd(poly[0] - X0, crossd(poly[i] - poly[0], poly[i + 1] - poly[0])) / 2;
  }
}
// a point of a patch by de Casteljau in doubles (the referee's own evaluation)
static D patchPoint(const BezierPatch& p, const std::vector<std::array<double, 4>>& h, double s, double t) {
  std::vector<std::array<double, 4>> col(p.du + 1);
  for (int i = 0; i <= p.du; ++i) {
    std::vector<std::array<double, 4>> r(h.begin() + (size_t)i * (p.dv + 1), h.begin() + (size_t)(i + 1) * (p.dv + 1));
    for (int lvl = p.dv; lvl >= 1; --lvl) for (int j = 0; j < lvl; ++j) for (int c = 0; c < 4; ++c) r[j][c] = r[j][c] * (1 - t) + r[j + 1][c] * t;
    col[i] = r[0];
  }
  for (int lvl = p.du; lvl >= 1; --lvl) for (int i = 0; i < lvl; ++i) for (int c = 0; c < 4; ++c) col[i][c] = col[i][c] * (1 - s) + col[i + 1][c] * s;
  return {col[0][0] / col[0][3], col[0][1] / col[0][3], col[0][2] / col[0][3]};
}
static void refereeVolumes(const NurbsSolid& A, const V3& nq, const Q& dq, double& below, double& above, int N = 96) {
  const D n{nq[0].toDouble(), nq[1].toDouble(), nq[2].toDouble()}; const double d = dq.toDouble(); const D X0 = n * (d / dotd(n, n));
  double out[2] = {0, 0};
  for (size_t pi = 0; pi < A.patches.size(); ++pi) {
    const BezierPatch& p = A.patches[pi]; std::vector<D> g((N + 1) * (N + 1));
    std::vector<std::array<double, 4>> hd; for (const H4& h : p.h) hd.push_back({h[0].toDouble(), h[1].toDouble(), h[2].toDouble(), h[3].toDouble()});
    for (int i = 0; i <= N; ++i) for (int j = 0; j <= N; ++j) g[i * (N + 1) + j] = patchPoint(p, hd, (double)i / N, (double)j / N);
    const bool fl = A.flip[pi];
    for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) {
      const D a = g[i * (N + 1) + j], b = g[(i + 1) * (N + 1) + j], c = g[(i + 1) * (N + 1) + j + 1], e = g[i * (N + 1) + j + 1];
      if (!fl) { clipTri(a, b, c, n, d, X0, out); clipTri(a, c, e, n, d, X0, out); } else { clipTri(a, c, b, n, d, X0, out); clipTri(a, e, c, n, d, X0, out); }
    }
  }
  const auto es = nsolid_detail::edgesOf(A);
  for (const auto& c : A.caps) {  // a fan from a point inside (the caps of these tests are star-shaped about their centroid)
    std::vector<D> loop;
    for (auto [pi, k] : c.edges) { BezierCurve bc; bc.h = nsolid_detail::reversed(es[4 * pi + k].c); bc.deg = (int)bc.h.size() - 1; for (int i = 0; i < N; ++i) { const V3 X = bc.eval(q(i, N)); loop.push_back({X[0].toDouble(), X[1].toDouble(), X[2].toDouble()}); } }
    D m{0, 0, 0}; for (const D& x : loop) m = m + x * (1.0 / loop.size());
    for (size_t i = 0; i < loop.size(); ++i) clipTri(m, loop[i], loop[(i + 1) % loop.size()], n, d, X0, out);
  }
  below = out[0] / 3; above = out[1] / 3;
}

// the number of connected components of the outline, from the triangulation: segments joined where their ends coincide
static int refereeLoops(const NurbsSolid& A, const V3& n, const Q& d, int N = 96) {
  std::vector<std::pair<D, D>> segs; g_segs = &segs; double b, a; refereeVolumes(A, n, d, b, a, N); g_segs = nullptr;
  std::vector<D> pts; std::vector<int> id;
  auto idOf = [&](D x) { for (size_t i = 0; i < pts.size(); ++i) { const D e = pts[i] - x; if (dotd(e, e) < 1e-16) return (int)i; } pts.push_back(x); return (int)pts.size() - 1; };
  std::vector<std::pair<int, int>> es; for (auto& sg : segs) { const int u = idOf(sg.first), v = idOf(sg.second); if (u != v) es.push_back({u, v}); }
  std::vector<int> uf(pts.size()); for (size_t i = 0; i < uf.size(); ++i) uf[i] = (int)i;
  auto find = [&](int x) { while (uf[x] != x) x = uf[x] = uf[uf[x]]; return x; };
  std::vector<char> used(pts.size(), 0);
  for (auto [u, v] : es) { uf[find(u)] = find(v); used[u] = used[v] = 1; }
  int c = 0; for (size_t i = 0; i < pts.size(); ++i) c += used[i] && find((int)i) == (int)i;
  return c;
}

static long long g_marked = 0, g_more = 0;  // over all cuts: outline ends marked by an extra plane, extra pieces
struct Cut { PlaneSplit s; double total; };
static Cut cutShow(const char* name, const NurbsSolid& A, const V3& n, const Q& d) {
  Cut c{splitByPlane(A, n, d), volume(A)};
  int below = 0, above = 0, crossed = 0; for (auto& p : c.s.patches) { below += p.cellsBelow; above += p.cellsAbove; crossed += p.cellsBelow && p.cellsAbove; }
  std::printf("  %-44s below %.9f above %.9f (sum - total %+.1e) cells %d/%d, %d patches crossed; outline: %d pieces, %d loops%s%s\n", name, c.s.volumeBelow, c.s.volumeAbove, c.s.volumeBelow + c.s.volumeAbove - c.total, below, above, crossed,
              c.s.sectionEdges, c.s.sectionLoops, c.s.sectionClosed ? "" : " NOT CLOSED", c.s.sectionSimple || !c.s.sectionClosed ? "" : " (not simple)");
  const NTopo whole = analyze(A); const long long chiAll = (long long)whole.V - (long long)whole.E + (long long)whole.F;
  std::printf("  %-44s section area %.9f, closure of the two boundaries %.1e / %.1e; Euler characteristic below %lld above %lld outline %lld (whole %lld)\n", "", c.s.sectionArea, c.s.closureBelow, c.s.closureAbove, c.s.chiBelow, c.s.chiAbove, c.s.outlineChi, chiAll);
  CHECK(c.s.chiBelow + c.s.chiAbove - c.s.outlineChi == chiAll);  // the two parts of the boundary, glued along the outline, are the boundary
  if (c.s.sectionSimple) CHECK(c.s.outlineChi == 0);
  CHECK(c.s.sectionClosed);
  { // the pieces of the outline: as many as counted; the loops are numbered 0 .. loops - 1; in a simple outline every loop is a cycle (each of its points on two of its pieces)
    CHECK((int)c.s.outline.size() == c.s.sectionEdges);
    std::map<int, std::map<int, int>> deg; int maxLoop = -1; bool ok = true;
    for (const OutlinePiece& o : c.s.outline) { ++deg[o.loop][o.a]; ++deg[o.loop][o.b]; maxLoop = std::max(maxLoop, o.loop); ok = ok && o.kind >= 0 && o.kind <= 3 && o.owner >= 0 && o.a >= 0 && o.b >= 0 && o.loop >= 0; }
    CHECK(ok && maxLoop + 1 == c.s.sectionLoops && (int)deg.size() == c.s.sectionLoops);
    if (c.s.sectionSimple) { bool cyc = true; for (auto& [l, m] : deg) for (auto& [v, k] : m) cyc = cyc && k == 2; CHECK(cyc); }
  }
  // each part's boundary (kept patch cells + kept parts of caps + the section) is a closed surface: its vector area vanishes
  CHECK(c.s.closureBelow < 1e-7 * std::max(1.0, c.s.sectionArea) && c.s.closureAbove < 1e-7 * std::max(1.0, c.s.sectionArea));
  CHECK(c.s.sectionArea > -1e-9);
  CHECK(near(c.s.volumeBelow + c.s.volumeAbove, c.total, 1e-8));
  // Extra planes in the arrangements change nothing but the number of pieces: the same sides, volumes, loops, area,
  // Euler characteristics. (The curves of two more planes cut the cells and the outline into more pieces.)
  if (std::getenv("NURBS_CUT_NO_EXTRA") == nullptr) {
    PlaneSplit x;
    try { x = splitByPlane(A, n, d, {{v3(q(3), q(5), q(7)), q(1, 3)}, {v3(q(-2), q(7), q(3)), q(5, 7)}}); }
    catch (const std::exception& e) { std::printf("    with extra planes: %s\n", e.what()); CHECK(false); return c; }
    const double tol = 1e-7 * std::max(1.0, c.total);
    CHECK(std::fabs(x.volumeBelow - c.s.volumeBelow) < tol && std::fabs(x.volumeAbove - c.s.volumeAbove) < tol && std::fabs(x.sectionArea - c.s.sectionArea) < tol);
    CHECK(x.sectionLoops == c.s.sectionLoops && x.sectionClosed == c.s.sectionClosed && x.sectionSimple == c.s.sectionSimple && x.sectionEdges >= c.s.sectionEdges);
    CHECK(x.chiBelow == c.s.chiBelow && x.chiAbove == c.s.chiAbove && x.outlineChi == c.s.outlineChi && x.cuts == c.s.cuts);
    CHECK(x.closureBelow < tol && x.closureAbove < tol);
    // every marked point is an end of an outline piece or not on the outline at all; marks only where a plane really passes
    int marked = 0; for (const OutlinePiece& o : x.outline) marked += x.pointExtra.count(o.a) + x.pointExtra.count(o.b);
    g_marked += marked; g_more += x.sectionEdges - c.s.sectionEdges;
  }
  return c;
}

#define CHI(c, below, above) CHECK((c).s.chiBelow == (below) && (c).s.chiAbove == (above))
#define LOOPS(c, nloops, simple) CHECK((c).s.sectionLoops == (nloops) && (c).s.sectionSimple == (simple))
static void testKnown() {
  std::printf("[known cuts]\n");
  {  // sphere r = 3/2 cut at height h: the cap above is pi k^2 (3 r - k) / 3 with k = r - h
    NurbsSolid s = solidOfRevolution(halfCircleXZ(q(3, 2)), O, EZ);
    for (const Q& h : {q(0), q(1, 2), q(-1), q(5, 4)}) {
      Cut c = cutShow("sphere, plane z = h", s, EZ, h); const double k = 1.5 - h.toDouble();
      CHECK(near(c.s.volumeAbove, PI * k * k * (4.5 - k) / 3) && c.s.cuts); LOOPS(c, 1, true);
      CHECK(near(c.s.sectionArea, PI * (2.25 - h.toDouble() * h.toDouble())));  // a disk
      CHI(c, 1, 1);  // two caps of the sphere: disks
    }
    Cut c = cutShow("sphere, slanted plane through the centre", s, v3(q(1), q(2), q(3)), q(0));
    CHECK(near(c.s.volumeBelow, c.total / 2) && near(c.s.volumeAbove, c.total / 2)); LOOPS(c, 1, true);
    c = cutShow("sphere, slanted plane off the centre", s, v3(q(2), q(-1), q(2)), q(3, 2));  // distance 1/2 from the centre
    CHECK(near(c.s.volumeAbove, PI * 1 * 1 * (4.5 - 1) / 3)); LOOPS(c, 1, true);
  }
  {  // torus R = 2, r = 1/2
    NurbsSolid s = solidOfRevolution(circleXZ(q(2), q(0), q(1, 2)), O, EZ); const double V = 2 * PI * PI * 2 * 0.25;
    Cut c = cutShow("torus, plane through the axis (x = y)", s, v3(q(1), q(-1), q(0)), q(0));
    CHECK(near(c.s.volumeBelow, V / 2) && near(c.s.volumeAbove, V / 2)); LOOPS(c, 2, true);  // two circles of the tube
    CHECK(near(c.s.sectionArea, 2 * PI * 0.25)); CHI(c, 0, 0);  // two half tubes: cylinders
    c = cutShow("torus, slanted plane through the centre", s, v3(q(1), q(2), q(5)), q(0));
    CHECK(near(c.s.volumeBelow, V / 2) && near(c.s.volumeAbove, V / 2)); LOOPS(c, 2, true);  // an inner and an outer loop
    c = cutShow("torus, plane z = 1/4", s, EZ, q(1, 4));  // the part of the tube's disk above a chord at 1/4: segment area * 2 pi R
    const double seg = 0.25 * std::acos(0.5) - 0.25 * std::sqrt(0.25 - 0.0625);
    CHECK(near(c.s.volumeAbove, 2 * PI * 2 * seg)); LOOPS(c, 2, true);
    CHECK(near(c.s.sectionArea, 8 * PI * std::sqrt(0.1875)));  // the ring between the radii 2 -+ sqrt(3)/4
    CHI(c, 0, 0);  // both parts of the surface are rings
    c = cutShow("torus, plane x = 2 (through the tube's centre circle)", s, v3(q(1), q(0), q(0)), q(2));
    double rb, ra; refereeVolumes(s, v3(q(1), q(0), q(0)), q(2), rb, ra, 160);
    CHECK(near(c.s.volumeAbove, ra, 2e-4) && near(c.s.volumeBelow, rb, 2e-4)); LOOPS(c, 1, true);  // beyond the hole: one oval
    CHI(c, -1, 1);  // a disk cut out of the torus: the rest has Euler characteristic 0 - 1
  }
  {  // cylinder r = 1, 0 <= z <= 2 (revolved segment, two caps)
    NurbsSolid s = solidOfRevolution(polyline({v3(q(1), q(0), q(0)), v3(q(1), q(0), q(2))}), O, EZ);
    Cut c = cutShow("cylinder, plane z = 1/2", s, EZ, q(1, 2));
    CHECK(near(c.s.volumeBelow, PI * 0.5) && near(c.s.volumeAbove, PI * 1.5)); LOOPS(c, 1, true); CHECK(near(c.s.sectionArea, PI)); CHI(c, 1, 1);
    c = cutShow("cylinder, plane x = 1/2 (cuts both caps)", s, v3(q(1), q(0), q(0)), q(1, 2));
    const double segm = std::acos(0.5) - 0.5 * std::sqrt(0.75);  // the circular segment beyond the chord at 1/2
    CHECK(near(c.s.volumeAbove, 2 * segm) && c.s.capSide[0] == 0 && c.s.capSide[1] == 0); LOOPS(c, 1, true); CHECK(c.s.sectionEdges == 4);  // two rulings, two chords
    c = cutShow("cylinder, hoof: plane z = x through a diameter of the base", s, v3(q(1), q(0), q(-1)), q(0));
    CHECK(near(c.s.volumeAbove, 2.0 / 3)); LOOPS(c, 1, true); CHECK(near(c.s.sectionArea, PI * std::sqrt(2.0) / 2));  // half an ellipse with half-axes 1 and sqrt(2)
    CHI(c, 1, 1);  // n.X > 0 is x > z: the wedge between the base and the plane, (2/3) r^3 tan 45
    c = cutShow("cylinder, slanted plane through the centre", s, v3(q(1), q(1), q(1)), q(1));
    CHECK(near(c.s.volumeBelow, PI) && near(c.s.volumeAbove, PI)); LOOPS(c, 1, true);
  }
  {  // cone: apex (0,0,1), base radius 2 at z = 4; cut parallel to the base at z = 2: the tip is pi (2/3)^2 * 1 / 3
    NurbsSolid s = solidOfRevolution(polyline({v3(q(0), q(0), q(1)), v3(q(2), q(0), q(4))}), O, EZ);
    Cut c = cutShow("cone, plane z = 2", s, EZ, q(2));
    CHECK(near(c.s.volumeBelow, PI * 4.0 / 9 / 3)); LOOPS(c, 1, true);
  }
  {  // box 2 x 3 x 5 (extruded square, degree 1)
    NurbsSolid s = extrusionSolid(polyline({v3(q(0), q(0), q(0)), v3(q(2), q(0), q(0)), v3(q(2), q(3), q(0)), v3(q(0), q(3), q(0)), v3(q(0), q(0), q(0))}), v3(q(0), q(0), q(5)));
    Cut c = cutShow("box, plane through the centre", s, v3(q(3), q(1), q(-2)), q(3) * q(1) + q(1) * q(3, 2) - q(2) * q(5, 2));
    CHECK(near(c.s.volumeBelow, 15) && near(c.s.volumeAbove, 15)); LOOPS(c, 1, true);
    c = cutShow("box, a corner cut off", s, v3(q(1), q(1), q(1)), q(1));  // the tetrahedron x + y + z < 1: 1/6
    CHECK(near(c.s.volumeBelow, 1.0 / 6)); LOOPS(c, 1, true); CHECK(c.s.sectionEdges == 3);  // a triangle
    CHECK(near(c.s.sectionArea, std::sqrt(3.0) / 2)); CHI(c, 1, 1);
    c = cutShow("box, plane x = 1/2", s, v3(q(1), q(0), q(0)), q(1, 2));
    CHECK(near(c.s.volumeBelow, 0.5 * 15)); LOOPS(c, 1, true); CHECK(c.s.sectionEdges == 4); CHECK(near(c.s.sectionArea, 15)); CHI(c, 1, 1);
  }
}

static void testDegenerate() {
  std::printf("[planes in special position]\n");
  NurbsSolid sph = solidOfRevolution(halfCircleXZ(q(3, 2)), O, EZ);
  NurbsSolid cyl = solidOfRevolution(polyline({v3(q(1), q(0), q(0)), v3(q(1), q(0), q(2))}), O, EZ);
  NurbsSolid tor = solidOfRevolution(circleXZ(q(2), q(0), q(1, 2)), O, EZ);
  NurbsSolid box = extrusionSolid(polyline({v3(q(0), q(0), q(0)), v3(q(2), q(0), q(0)), v3(q(2), q(3), q(0)), v3(q(0), q(3), q(0)), v3(q(0), q(0), q(0))}), v3(q(0), q(0), q(5)));
  Cut c = cutShow("sphere, tangent plane at the pole", sph, EZ, q(3, 2));
  CHECK(near(c.s.volumeAbove, 0) && !c.s.cuts); LOOPS(c, 0, true); CHI(c, 2, 0);
  c = cutShow("sphere, tangent plane at the equator", sph, v3(q(1), q(0), q(0)), q(3, 2));
  CHECK(near(c.s.volumeAbove, 0) && !c.s.cuts); LOOPS(c, 0, true);
  c = cutShow("sphere, plane that misses", sph, v3(q(1), q(2), q(2)), q(100));
  CHECK(near(c.s.volumeAbove, 0) && near(c.s.volumeBelow, c.total) && !c.s.cuts); LOOPS(c, 0, true);
  c = cutShow("sphere, plane along patch borders (y = 0)", sph, v3(q(0), q(1), q(0)), q(0));
  CHECK(near(c.s.volumeBelow, c.total / 2) && c.s.cuts); LOOPS(c, 1, true);  // a meridian circle made of patch borders, through both poles
  c = cutShow("torus, plane along patch borders (z = 0)", tor, EZ, q(0));
  CHECK(near(c.s.volumeBelow, c.total / 2)); LOOPS(c, 2, true);
  c = cutShow("torus, plane touching it along a circle (z = 1/2)", tor, EZ, q(1, 2));
  CHECK(near(c.s.volumeAbove, 0) && !c.s.cuts); LOOPS(c, 0, true);
  c = cutShow("torus, plane touching in one point (x = 5/2)", tor, v3(q(1), q(0), q(0)), q(5, 2));
  CHECK(near(c.s.volumeAbove, 0) && !c.s.cuts); LOOPS(c, 0, true);
  c = cutShow("torus, plane touching the hole from inside (x = 3/2)", tor, v3(q(1), q(0), q(0)), q(3, 2));  // tangent at one point of the inner equator, and cutting elsewhere
  double rb, ra; refereeVolumes(tor, v3(q(1), q(0), q(0)), q(3, 2), rb, ra, 160);
  CHECK(near(c.s.volumeAbove, ra, 2e-4) && c.s.cuts); LOOPS(c, 1, false);  // a figure of eight: one component, its double point has four pieces
  c = cutShow("cylinder, plane of the top cap", cyl, EZ, q(2));
  CHECK(near(c.s.volumeAbove, 0) && near(c.s.volumeBelow, 2 * PI) && (c.s.capSide[0] == 2 || c.s.capSide[1] == 2)); LOOPS(c, 0, true); CHI(c, 2, 0);  // the cap in the plane belongs to the part below
  c = cutShow("cylinder, plane touching along a ruling (x = 1)", cyl, v3(q(1), q(0), q(0)), q(1));
  CHECK(near(c.s.volumeAbove, 0) && !c.s.cuts); LOOPS(c, 0, true);
  c = cutShow("cylinder, plane through the axis (irrational rulings)", cyl, v3(q(1), q(-1), q(0)), q(0));
  CHECK(near(c.s.volumeBelow, PI) && near(c.s.volumeAbove, PI)); LOOPS(c, 1, true); CHECK(c.s.sectionEdges == 4);
  c = cutShow("box, plane of a side face (x = 2)", box, v3(q(1), q(0), q(0)), q(2));
  CHECK(near(c.s.volumeAbove, 0) && near(c.s.volumeBelow, 30)); LOOPS(c, 0, true); CHI(c, 2, 0);
  c = cutShow("box, plane through an edge (x = y)", box, v3(q(1), q(-1), q(0)), q(0));
  CHECK(near(c.s.volumeAbove, 0.5 * 2 * 2 * 5) && near(c.s.volumeBelow, 30 - 10)); LOOPS(c, 1, true); CHECK(c.s.sectionEdges == 4);  // a box edge, a ruling, two chords from a corner
  c = cutShow("box, plane through a corner only", box, v3(q(1), q(1), q(1)), q(0));
  CHECK(near(c.s.volumeBelow, 0) && !c.s.cuts); LOOPS(c, 0, true);
  // touching along a line inside a patch (not on a patch border): the cut curve is there, but the side does not change
  c = cutShow("cylinder, plane touching along a ruling inside a patch", cyl, v3(q(3), q(4), q(0)), q(5));
  CHECK(near(c.s.volumeAbove, 0) && !c.s.cuts); LOOPS(c, 0, true); CHECK(c.s.sectionEdges == 0);
  {
    const long long X[9] = {1, 1, 0, -1, -1, -1, 0, 1, 1}, Y[9] = {0, 1, 1, 1, 0, -1, -1, -1, 0}, W[9] = {1, 1, 2, 2, 4, 4, 8, 8, 16};
    std::vector<V3> p; std::vector<Q> w; for (int i = 0; i < 9; ++i) { p.push_back(v3(q(X[i]), q(Y[i]), q(0))); w.push_back(q(W[i])); }
    NurbsSolid ext = extrusionSolid(NurbsCurve::make(2, qs({0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4}), p, w), v3(q(0), q(0), q(2)));
    c = cutShow("extruded cylinder, the same touching plane", ext, v3(q(3), q(4), q(0)), q(5));  // here the ruling is a line s = const
    CHECK(near(c.s.volumeAbove, 0) && !c.s.cuts); LOOPS(c, 0, true); CHECK(c.s.sectionEdges == 0);
  }
  {  // A sphere made of two separately built hemispheres, the upper one with its angle running the other way: the patches
     // meet along the equator in opposite directions. A plane that crosses one quarter of the equator twice.
    auto quarter = [](bool upper) { const long long X[3] = {0, 1, 1}, Z[3] = {-1, -1, 0}, W[3] = {1, 1, 2}; std::vector<V3> p; std::vector<Q> w;
      for (int i = 0; i < 3; ++i) { p.push_back(v3(q(3, 2) * q(X[i]), q(0), q(3, 2) * q(upper ? -Z[i] : Z[i]))); w.push_back(q(W[i])); }
      return NurbsCurve::make(2, qs({0, 0, 0, 1, 1, 1}), p, w); };
    NurbsSurface lower = revolve(quarter(false), O, EZ), upper = revolve(quarter(true), O, EZ);
    NurbsSurface back = upper;  // the same surface with v running backwards: control points and knots mirrored in v
    for (int i = 0; i < upper.nu; ++i) for (int j = 0; j < upper.nv; ++j) back.h[(size_t)i * upper.nv + j] = upper.h[(size_t)i * upper.nv + (upper.nv - 1 - j)];
    for (size_t i = 0; i < upper.kv.size(); ++i) back.kv[i] = q(4) - upper.kv[upper.kv.size() - 1 - i];
    NurbsSolid two = solidFrom({lower, back});
    NTopo t = analyze(two); CHECK(t.closed && t.oriented && t.genus == 0 && t.F == 8);
    c = cutShow("two hemispheres glued backwards, plane x + y = 9/5", two, v3(q(1), q(1), q(0)), q(9, 5));
    const double k = 1.5 - 1.8 / std::sqrt(2.0);
    CHECK(near(c.s.volumeAbove, PI * k * k * (4.5 - k) / 3)); LOOPS(c, 1, true);
    c = cutShow("two hemispheres glued backwards, slanted plane", two, v3(q(2), q(3), q(1)), q(3));
    double rb2, ra2; refereeVolumes(two, v3(q(2), q(3), q(1)), q(3), rb2, ra2, 160);
    CHECK(near(c.s.volumeAbove, ra2, 2e-4)); LOOPS(c, 1, true);
    // crossing one quarter of the equator twice and leaving the lower patch through its two other borders: the two
    // points on the common edge must not be exchanged
    c = cutShow("two hemispheres glued backwards, plane x + y - 2z = 9/5", two, v3(q(1), q(1), q(-2)), q(9, 5));
    refereeVolumes(two, v3(q(1), q(1), q(-2)), q(9, 5), rb2, ra2, 160);
    CHECK(near(c.s.volumeAbove, ra2, 2e-4)); LOOPS(c, 1, true);
  }
  {  // A thick tube (inner radius 9/5, outer 2, -1 <= z <= 1) made of a lower and an upper half glued along two circles
     // at z = 0, the upper half with its angle running backwards. The plane x + y = 11/5 gives two loops, and each of
     // the two common circles is crossed twice within one quarter, once by each loop: if the two points of a common
     // edge were exchanged between the patches, the two loops would merge into one.
    auto half = [](int sgn) { return polyline({v3(q(9, 5), q(0), q(0)), v3(q(9, 5), q(0), q(sgn)), v3(q(2), q(0), q(sgn)), v3(q(2), q(0), q(0))}); };
    NurbsSurface lower = revolve(half(-1), O, EZ), upper = revolve(half(1), O, EZ), back = upper;
    for (int i = 0; i < upper.nu; ++i) for (int j = 0; j < upper.nv; ++j) back.h[(size_t)i * upper.nv + j] = upper.h[(size_t)i * upper.nv + (upper.nv - 1 - j)];
    for (size_t i = 0; i < upper.kv.size(); ++i) back.kv[i] = q(4) - upper.kv[upper.kv.size() - 1 - i];
    NurbsSolid tube = solidFrom({lower, back});
    NTopo t = analyze(tube); CHECK(t.closed && t.oriented && t.genus == 1 && tube.caps.empty());
    CHECK(near(volume(tube), PI * (4 - 3.24) * 2));
    c = cutShow("thick tube in two halves, plane x + y = 11/5", tube, v3(q(1), q(1), q(0)), q(11, 5));
    double rb3, ra3; refereeVolumes(tube, v3(q(1), q(1), q(0)), q(11, 5), rb3, ra3, 160);
    CHECK(near(c.s.volumeAbove, ra3, 2e-4)); LOOPS(c, 2, true); CHI(c, 0, 0);  // a C-shaped piece and a short piece, each a ball: 2 - two disks
    CHECK(refereeLoops(tube, v3(q(1), q(1), q(0)), q(11, 5)) == 2);
    // x + y = 19/10: the inner circle is still crossed twice in one quarter, the outer circle now in two different
    // quarters. (With 11/5 both circles have their two points exchanged together, which changes nothing.)
    c = cutShow("thick tube in two halves, plane x + y = 19/10", tube, v3(q(1), q(1), q(0)), q(19, 10));
    refereeVolumes(tube, v3(q(1), q(1), q(0)), q(19, 10), rb3, ra3, 160);
    CHECK(near(c.s.volumeAbove, ra3, 2e-4)); LOOPS(c, 2, true);
    CHECK(refereeLoops(tube, v3(q(1), q(1), q(0)), q(19, 10)) == 2);
  }
  // a small cap cut out of the middle of one patch: the rest of that patch is a face with a hole
  c = cutShow("sphere, a small cap inside one patch", sph, v3(q(1), q(1), q(1)), q(12, 5));
  { const double k = 1.5 - 2.4 / std::sqrt(3.0); CHECK(near(c.s.volumeAbove, PI * k * k * (4.5 - k) / 3)); LOOPS(c, 1, true); CHI(c, 1, 1); CHECK(c.s.patches.size() == 8); }
  {  // an L-shaped bar cut across both arms: each cap falls into three pieces, two of them on the same side
    NurbsSolid lbar = extrusionSolid(polyline({v3(q(0), q(0), q(0)), v3(q(3), q(0), q(0)), v3(q(3), q(1), q(0)), v3(q(1), q(1), q(0)), v3(q(1), q(2), q(0)), v3(q(0), q(2), q(0)), v3(q(0), q(0), q(0))}), v3(q(0), q(0), q(1)));
    c = cutShow("L bar, plane x + y = 5/2 across both arms", lbar, v3(q(1), q(1), q(0)), q(5, 2));
    CHECK(near(c.s.volumeAbove, 1.0 + 0.125) && near(c.s.volumeBelow, 4 - 1.125));  // the tips of the two arms: a trapezoid of area 1 and a triangle of area 1/8, height 1
    LOOPS(c, 2, true); CHI(c, 0, 2);  // below: one piece (a ball) minus two disks; above: two balls minus a disk each
    CHECK(near(c.s.sectionArea, std::sqrt(2.0) + std::sqrt(2.0) / 2));
  }
  bool thrown = false; try { splitByPlane(box, O, q(1)); } catch (const BoolError& e) { thrown = e.stage == "input"; }
  CHECK(thrown);
}

// Random solids (wobbly closed profiles of degree 2, half of them weighted; turned round the axis or extruded) cut by
// random planes, against the clipped triangulation.
static void testRandom() {
  std::printf("[random solids and planes]\n");
  std::mt19937 rng(20261129);
  auto rq = [&](int lo, int hi, int den) { return q((long long)(rng() % (unsigned)((hi - lo) * den + 1)) + (long long)lo * den, den); };
  int cuts = 0, bad = 0, crossing = 0, loops = 0, multi = 0; double worst = 0;
  for (int it = 0; it < 24; ++it) {
    const int n = 5 + it % 3; std::vector<V3> p; std::vector<Q> w;
    for (int i = 0; i < n; ++i) { const double a = 2 * PI * i / n; const Q r = q(1) + rq(-1, 1, 8) * q(1, 4);
      p.push_back(v3(q(3) + r * Q::fromDouble(std::round(std::cos(a) * 64) / 64), q(0), r * Q::fromDouble(std::round(std::sin(a) * 64) / 64))); w.push_back(it % 2 ? rq(0, 1, 2) + q(1, 2) : q(1)); }
    p.push_back(p[0]); w.push_back(w[0]);
    std::vector<Q> k = {q(0), q(0), q(0)}; for (int i = 1; i <= n - 2; ++i) k.push_back(q(i)); for (int i = 0; i < 3; ++i) k.push_back(q(n - 1));
    NurbsCurve c = NurbsCurve::make(2, k, p, w);
    const bool rev = it % 4 < 2;
    NurbsSolid s = rev ? solidOfRevolution(c, O, EZ) : extrusionSolid(c, v3(rq(-1, 1, 2), rq(1, 3, 2), rq(-1, 1, 2)));
    const V3 nrm = v3(rq(-2, 2, 2), rq(-2, 2, 2), q(1) + rq(0, 2, 2)); const Q d = rev ? rq(-1, 1, 4) : dot(nrm, v3(q(3), q(1), q(0))) + rq(-1, 1, 4);
    PlaneSplit sp; try { sp = splitByPlane(s, nrm, d); } catch (const std::exception& e) { ++bad; std::printf("    %d: %s\n", it, e.what()); continue; }
    double rb, ra; refereeVolumes(s, nrm, d, rb, ra);
    const int rl = refereeLoops(s, nrm, d); loops += sp.sectionLoops; multi += sp.sectionLoops >= 2;
    { const NTopo wt = analyze(s); if (sp.chiBelow + sp.chiAbove - sp.outlineChi != (long long)wt.V - (long long)wt.E + (long long)wt.F || sp.outlineChi != 0) { ++bad; std::printf("    %d: Euler characteristics %lld + %lld - %lld do not add up\n", it, sp.chiBelow, sp.chiAbove, sp.outlineChi); } }
    if (sp.closureBelow > 1e-7 * std::max(1.0, sp.sectionArea) || sp.closureAbove > 1e-7 * std::max(1.0, sp.sectionArea)) { ++bad; std::printf("    %d: the boundaries do not close: %.1e / %.1e (section area %.6f)\n", it, sp.closureBelow, sp.closureAbove, sp.sectionArea); }
    if (rl != sp.sectionLoops || !sp.sectionClosed || !sp.sectionSimple) { ++bad; std::printf("    %d: outline %d loops (closed %d, simple %d), the triangulation sees %d\n", it, sp.sectionLoops, sp.sectionClosed, sp.sectionSimple, rl); }
    const double total = volume(s), e1 = std::fabs(sp.volumeBelow - rb) / total, e2 = std::fabs(sp.volumeAbove - ra) / total, e3 = std::fabs(sp.volumeBelow + sp.volumeAbove - total) / total;
    ++cuts; crossing += sp.cuts && std::min(rb, ra) > 0.02 * total; worst = std::max(worst, std::max(e1, e2));
    if (e1 > 1e-3 || e2 > 1e-3 || e3 > 1e-8) { ++bad; std::printf("    %d (%s): below %.6f / %.6f above %.6f / %.6f total %.6f\n", it, rev ? "revolution" : "extrusion", sp.volumeBelow, rb, sp.volumeAbove, ra, total); }
  }
  std::printf("  %d cuts (%d with both parts above 2%% of the solid), %d wrong, largest difference from the triangulation %.1e of the volume; %d loops in all, %d cuts with two or more\n", cuts, crossing, bad, worst, loops, multi);
  CHECK(bad == 0 && cuts == 24 && crossing >= 15 && multi >= 3);
}

int main() {
  try { testKnown(); testDegenerate(); testRandom();
    std::printf("[extra planes] over all cuts: %lld more outline pieces, %lld marked ends\n", g_more, g_marked);
    CHECK(g_more > 50 && g_marked == 2 * g_more); }  // each crossing of an outline piece by an extra plane makes one more piece and two marked ends
  catch (const std::exception& e) { std::printf("EXCEPTION: %s\n", e.what()); return 2; }
  std::printf("\n%d checks, %d failed\n", g_checks, g_fail);
  return g_fail ? 1 : 0;
}
