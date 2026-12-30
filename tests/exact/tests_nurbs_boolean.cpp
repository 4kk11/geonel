// tests_nurbs_boolean.cpp — Booleans of closed free-form solids from proved intersection curves (nurbs_boolean.hpp),
// judged by (1) known volumes, (2) the kernel's Booleans of the same shapes as analytic solids (mixed.hpp /
// generic.hpp: volume, shells, genus - nothing shared), (3) for free-form solids of revolution that have no analytic
// twin, a count of grid points judged from the profile curves alone, and the identities between the volumes.
#include "geonel/exact/nurbs_boolean.hpp"
#include "geonel/exact/patch_solid.hpp"
#include <chrono>
#include <cstdio>
#include <random>
using namespace geonel::exact;

static int g_fail = 0, g_checks = 0;
#define CHECK(cond) do { ++g_checks; if (!(cond)) { ++g_fail; std::printf("  FAIL %s:%d  %s\n", __FILE__, __LINE__, #cond); } } while (0)
static Q q(long long a, long long b = 1) { return Q(BigInt(a), BigInt(b)); }
static V3 v3(Q x, Q y, Q z) { return V3(x, y, z); }
static const double PI = std::acos(-1.0);
static const V3 O = v3(q(0), q(0), q(0)), EX = v3(q(1), q(0), q(0)), EY = v3(q(0), q(1), q(0)), EZ = v3(q(0), q(0), q(1));
static const std::vector<Op> OPS{Op::Intersection, Op::Union, Op::Difference};
static const char* const OPNAME[3] = {"A & B", "A + B", "A - B"};

static NurbsCurve circleAt(const V3& c, const V3& e1, const V3& e2, const Q& r) {
  const long long X[9] = {1, 1, 0, -1, -1, -1, 0, 1, 1}, Y[9] = {0, 1, 1, 1, 0, -1, -1, -1, 0}, W[9] = {1, 1, 2, 2, 4, 4, 8, 8, 16};
  std::vector<V3> p; std::vector<Q> w; for (int i = 0; i < 9; ++i) { p.push_back(c + e1 * (r * q(X[i])) + e2 * (r * q(Y[i]))); w.push_back(q(W[i])); }
  std::vector<Q> k; for (int x : {0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4}) k.push_back(q(x));
  return NurbsCurve::make(2, k, p, w);
}
static NurbsSolid ball(const V3& c, const Q& r) {  // a half circle from pole to pole, turned around the vertical line through c
  const long long X[5] = {0, 1, 1, 1, 0}, Z[5] = {-1, -1, 0, 1, 1}, W[5] = {1, 1, 2, 2, 4};
  std::vector<V3> p; std::vector<Q> w; for (int i = 0; i < 5; ++i) { p.push_back(c + v3(r * q(X[i]), q(0), r * q(Z[i]))); w.push_back(q(W[i])); }
  std::vector<Q> k; for (int x : {0, 0, 0, 1, 1, 2, 2, 2}) k.push_back(q(x));
  return solidOfRevolution(NurbsCurve::make(2, k, p, w), c, EZ);
}
struct Three { NurbsBoolean r[3]; bool ok = false; double seconds = 0; std::string why; };
static Three three(const NurbsSolid& A, const NurbsSolid& B) {
  Three t; const auto t0 = std::chrono::steady_clock::now();
  try { const std::vector<NurbsBoolean> v = booleanClosed(A, B, OPS); for (int k = 0; k < 3; ++k) t.r[k] = v[k]; t.ok = true; } catch (const ncut_detail::Unsupported& e) { t.why = e.what(); }
  t.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  return t;
}
static void identities(const Three& t, const NurbsSolid& A, const NurbsSolid& B, double eps = 1e-9) {
  const double va = volume(A), vb = volume(B);
  CHECK(std::fabs(t.r[0].volume + t.r[2].volume - va) < eps * (1 + va)); CHECK(std::fabs(t.r[1].volume + t.r[0].volume - va - vb) < eps * (1 + va + vb));
  for (int k = 0; k < 3; ++k) { CHECK(t.r[k].closed); CHECK(t.r[k].faces.empty() ? t.r[k].volume == 0 : t.r[k].volume > 0); }
  // every item of every loop knows where its points start in the polygon, in order
  for (int k = 0; k < 3; ++k) for (const TrimFace& f : t.r[k].faces) {
    bool ok = f.first.size() == f.loop.size() && !f.loop.empty();
    for (size_t i = 0; ok && i < f.first.size(); ++i) ok = f.first[i] >= 0 && f.first[i] < (int)f.polygon.size() && (i == 0 || f.first[i] > f.first[i - 1]);
    CHECK(ok);
  }
}

// ---------------------------------------------------------------- known answers
static void testKnown() {
  std::printf("[known answers]\n");
  const NurbsSolid tor = solidOfRevolution(circleAt(v3(q(2), q(0), q(0)), EX, EZ, q(1, 2)), O, EZ);
  { // far apart: nothing in common
    const NurbsSolid far = solidOfRevolution(circleAt(v3(q(12), q(0), q(0)), EX, EZ, q(1, 2)), v3(q(10), q(0), q(0)), EZ);
    const Three t = three(tor, far); CHECK(t.ok); identities(t, tor, far);
    CHECK(t.r[0].faces.empty() && t.r[0].S == 0); CHECK(t.r[1].S == 2 && t.r[1].genus == 2 && std::fabs(t.r[1].volume - 2 * PI * PI) < 1e-9); CHECK(t.r[2].S == 1 && t.r[2].genus == 1 && std::fabs(t.r[2].volume - PI * PI) < 1e-9);
    std::printf("  two tori far apart: nothing / both / the first  (volumes %.9f %.9f %.9f)  [%.1f s]\n", t.r[0].volume, t.r[1].volume, t.r[2].volume, t.seconds);
  }
  { // a thinner ring inside the tube: no curve at all; the difference is a tube with a hollow ring in it (two shells)
    const NurbsSolid thin = solidOfRevolution(circleAt(v3(q(2), q(0), q(0)), EX, EZ, q(1, 4)), O, EZ);
    const Three t = three(tor, thin); CHECK(t.ok); identities(t, tor, thin);
    CHECK(t.r[0].curves == 0 && t.r[0].byPoint == 2);
    CHECK(std::fabs(t.r[0].volume - PI * PI / 4) < 1e-9 && t.r[0].S == 1 && t.r[0].genus == 1); CHECK(std::fabs(t.r[1].volume - PI * PI) < 1e-9 && t.r[1].S == 1 && t.r[1].genus == 1);
    CHECK(std::fabs(t.r[2].volume - 0.75 * PI * PI) < 1e-9 && t.r[2].S == 2 && t.r[2].genus == 2);
    std::printf("  a thinner ring inside the tube: the difference has 2 shells, volume %.9f (3 pi^2 / 4 = %.9f)  [%.1f s]\n", t.r[2].volume, 0.75 * PI * PI, t.seconds);
  }
  { // two balls: the lens. d = distance of the centres, radii 1 and 3/4
    const V3 c = v3(q(1, 9), q(1, 5), q(1, 7)), d = v3(q(1), q(1, 3), q(1, 2)); const NurbsSolid s1 = ball(c, q(1)), s2 = ball(d, q(3, 4));
    const Three t = three(s1, s2); CHECK(t.ok); identities(t, s1, s2, 1e-5);
    const double dd = std::sqrt(((d - c)[0] * (d - c)[0] + (d - c)[1] * (d - c)[1] + (d - c)[2] * (d - c)[2]).toDouble()), r1 = 1, r2 = 0.75;
    const double lens = PI * (r1 + r2 - dd) * (r1 + r2 - dd) * (dd * dd + 2 * dd * (r1 + r2) - 3 * (r1 - r2) * (r1 - r2)) / (12 * dd);
    CHECK(std::fabs(t.r[0].volume - lens) < 1e-5); CHECK(t.r[0].S == 1 && t.r[0].genus == 0 && t.r[1].S == 1 && t.r[1].genus == 0 && t.r[2].S == 1 && t.r[2].genus == 0); CHECK(t.r[0].curves == 1);
    std::printf("  two balls (patches with poles): the lens %.8f, formula %.8f  [%.1f s]\n", t.r[0].volume, lens, t.seconds);
  }
}

// ---------------------------------------------------------------- the same shapes as analytic solids
static int g_twins = 0;
static void twin(const char* name, const NurbsSolid& A, const NurbsSolid& B, const MixedSolid& MA, const MixedSolid& MB, int wantSplits = -1) {
  const Three t = three(A, B);
  if (!t.ok) { std::printf("  %-34s refused: %s\n", name, t.why.c_str()); CHECK(t.ok); return; }
  identities(t, A, B, 1e-5); double worst = 0; bool same = true;
  for (int k = 0; k < 3; ++k) {
    const MixedSolid M = boolean(MA, MB, OPS[k]); const MTopo m = analyze(M); const double v = M.faces.empty() ? 0 : volume(M);
    worst = std::max(worst, std::fabs(v - t.r[k].volume)); if (m.S != t.r[k].S || m.genus != t.r[k].genus) same = false;
    if (m.S != t.r[k].S || m.genus != t.r[k].genus || std::fabs(v - t.r[k].volume) > 1e-5) std::printf("    %s %s: volume %.8f / %.8f, shells %zu / %zu, genus %lld / %lld  <-- differ\n", name, OPNAME[k], t.r[k].volume, v, t.r[k].S, m.S, t.r[k].genus, m.genus);
  }
  std::printf("  %-34s curves %d, splits %d: volumes within %.1e of the kernel's, shells and genus %s  [%.1f s]\n", name, t.r[0].curves, t.r[0].splits, worst, same ? "equal" : "DIFFER", t.seconds); std::fflush(stdout);
  CHECK(worst < 1e-5); CHECK(same); ++g_twins; if (wantSplits >= 0) CHECK(t.r[0].splits >= wantSplits);
}
static void testTwins() {
  std::printf("[the same operations on analytic solids (the kernel's own Booleans)]\n");
  const NurbsSolid tor = solidOfRevolution(circleAt(v3(q(2), q(0), q(0)), EX, EZ, q(1, 2)), O, EZ); const MixedSolid aTor = toMixed(TorusSolid{Torus{O, EZ, q(2), q(1, 2)}});
  auto withBall = [&](const char* name, const V3& c, const Q& r, int wantSplits = -1) { twin(name, tor, ball(c, r), aTor, toMixed(BallSolid{Sphere{c, r * r}}), wantSplits); };
  // a small ball through the skin in the middle of one patch of the torus: the closed curve lies inside that patch's
  // square, and the patch (with the strip of patches around the tube) is split so that the curve becomes chords
  withBall("torus, small ball inside one patch", v3(q(1664, 1000), q(1664, 1000), q(354, 1000)), q(1, 5), 1);
  withBall("torus, ball on the tube", v3(q(2), q(1, 5), q(1, 7)), q(1));
  withBall("torus, small ball inside the tube", v3(q(2), q(1, 5), q(1, 7)), q(1, 4));
  withBall("torus, small ball through the skin", v3(q(2), q(1, 5), q(9, 20)), q(1, 4));
  withBall("torus, ball in the hole", v3(q(1, 10), q(1, 9), q(1, 8)), q(7, 4));  // (the curves run almost along lines of the torus's parameters)
  withBall("torus, big ball around it", v3(q(1, 10), q(1, 9), q(1, 8)), q(4));
  { const V3 c = v3(q(1, 9), q(1, 5), q(1, 7)), d = v3(q(1), q(1, 3), q(1, 2)); twin("two balls", ball(c, q(1)), ball(d, q(3, 4)), toMixed(BallSolid{Sphere{c, q(1)}}), toMixed(BallSolid{Sphere{d, q(9, 16)}})); }
  { const V3 c = v3(q(1, 9), q(1, 5), q(1, 7)), d = v3(q(1, 3), q(1, 4), q(1, 5)); twin("a ball inside a ball", ball(c, q(1)), ball(d, q(1, 3)), toMixed(BallSolid{Sphere{c, q(1)}}), toMixed(BallSolid{Sphere{d, q(1, 9)}})); }
}

// ---------------------------------------------------------------- solids with caps (lids): the caps become fans of flat patches
static NurbsCurve polyline(const std::vector<V3>& p) { std::vector<Q> k{q(0)}; for (size_t i = 0; i < p.size(); ++i) k.push_back(q((long long)i)); k.push_back(q((long long)p.size() - 1)); return NurbsCurve::make(1, k, p); }
static void testCaps() {
  std::printf("[solids with caps: a cylinder, a box, a free-form prism - against the kernel's Booleans]\n");
  const NurbsSolid cyl = solidOfRevolution(polyline({v3(q(1), q(0), q(0)), v3(q(1), q(0), q(2))}), O, EZ); const MixedSolid aCyl = toMixed(CylinderSolid{Cylinder{O, EZ, q(1)}, q(0), q(2)});
  { const NurbsSolid fans = withoutCaps(cyl); CHECK(cyl.caps.size() == 2 && fans.caps.empty() && fans.patches.size() == 12); const NTopo t = analyze(fans); CHECK(t.closed && t.oriented && t.genus == 0); CHECK(std::fabs(volume(fans) - 2 * PI) < 1e-9); }
  { const V3 c = v3(q(4, 5), q(1, 7), q(9, 5)); twin("cylinder, ball on the rim", cyl, ball(c, q(3, 5)), aCyl, toMixed(BallSolid{Sphere{c, q(9, 25)}})); }
  { const V3 c = v3(q(1, 5), q(1, 7), q(9, 5)); twin("cylinder, ball in the lid", cyl, ball(c, q(2, 5)), aCyl, toMixed(BallSolid{Sphere{c, q(4, 25)}})); }
  // the ball's seam (the meridian in the plane y = 0) crosses the cylinder's seam (the line x = 1, y = 0) twice
  { const V3 c = v3(q(9, 10), q(0), q(4, 5)); twin("cylinder, seams cross twice", cyl, ball(c, q(1, 2)), aCyl, toMixed(BallSolid{Sphere{c, q(1, 4)}})); }
  // the ball's centre ON the cylinder's seam line: the ball's other seam (the meridian in the plane x = 1) only touches
  // the cylinder there - an edge tangent to a surface. Refused.
  { const Three t = three(cyl, ball(v3(q(1), q(0), q(4, 5)), q(1, 2))); CHECK(!t.ok); std::printf("  cylinder, a seam of the ball tangent to the wall: %s\n", t.ok ? "NOT REFUSED" : "refused"); }
  const NurbsSolid box = extrusionSolid(polyline({v3(q(0), q(0), q(0)), v3(q(2), q(0), q(0)), v3(q(2), q(3), q(0)), v3(q(0), q(3), q(0)), v3(q(0), q(0), q(0))}), v3(q(0), q(0), q(5)));
  const MixedSolid aBox = toMixed(makeBox(q(0), q(0), q(0), q(2), q(3), q(5)));
  // the ball sits in two planes of symmetry of the box's faces: the circle on the face x = 2 turns exactly where it crosses the ball's seams
  { const V3 c = v3(q(9, 5), q(1), q(22, 5)); twin("box, ball on an edge (symmetric)", box, ball(c, q(4, 5)), aBox, toMixed(BallSolid{Sphere{c, q(16, 25)}})); }
  { const V3 c = v3(q(1), q(8, 3), q(0)); twin("box, cylinder on the top edge", box, solidOfRevolution(polyline({v3(q(7, 5), q(8, 3), q(4)), v3(q(7, 5), q(8, 3), q(6))}), c, EZ), aBox, toMixed(CylinderSolid{Cylinder{c, EZ, q(4, 25)}, q(4), q(6)})); }
  { const V3 c = v3(q(13, 10), q(1, 9), q(0)); twin("two cylinders, side by side", cyl, solidOfRevolution(polyline({v3(q(2), q(1, 9), q(1, 2)), v3(q(2), q(1, 9), q(3))}), c, EZ), aCyl, toMixed(CylinderSolid{Cylinder{c, EZ, q(49, 100)}, q(1, 2), q(3)})); }
  // the curve passes through a corner of a patch (the corner lies on the other solid's boundary: decided exactly, the
  // corner is a rational point): a corner of the box, and the corner of the cylinder's wall where a seam line meets the rim
  { const V3 c = v3(q(2) - q(2, 7), q(3) - q(3, 7), q(5) - q(6, 7)); twin("box, ball through a corner", box, ball(c, q(1)), aBox, toMixed(BallSolid{Sphere{c, q(1)}})); }
  { const V3 c = v3(q(1) + q(2, 7), q(3, 7), q(2) + q(6, 7)); twin("cylinder, ball through a corner", cyl, ball(c, q(1)), aCyl, toMixed(BallSolid{Sphere{c, q(1)}})); }
  // (in the box above the ball only touches the corner from outside the three faces - no curve runs through it. Here the
  // curve really runs through the corner (2, 3, 5), from the top face into the face y = 3; and through the corner (1, 0, 2)
  // of the cylinder into the wall patch on the other side of the seam. Both reach the far corners of the square (second
  // parameter 1), which the tests above do not: a mutation that swapped those two corners had gone unnoticed.)
  { const V3 c = v3(q(2) + q(2, 7), q(3) - q(3, 7), q(5) - q(6, 7)); twin("box, curve through a corner", box, ball(c, q(1)), aBox, toMixed(BallSolid{Sphere{c, q(1)}})); }
  { const V3 c = v3(q(1) + q(2, 7), q(-3, 7), q(2) + q(6, 7)); twin("cylinder, ball through a corner (other side)", cyl, ball(c, q(1)), aCyl, toMixed(BallSolid{Sphere{c, q(1)}})); }
  // caps that are not star-shaped: an L and a comb. Polygons are cut into triangles (exactly), each a flat patch.
  { const NurbsSolid lbar = extrusionSolid(polyline({v3(q(0), q(0), q(0)), v3(q(3), q(0), q(0)), v3(q(3), q(1), q(0)), v3(q(1), q(1), q(0)), v3(q(1), q(2), q(0)), v3(q(0), q(2), q(0)), v3(q(0), q(0), q(0))}), v3(q(0), q(0), q(1)));
    const NurbsSolid comb = extrusionSolid(polyline({v3(q(0), q(0), q(0)), v3(q(5), q(0), q(0)), v3(q(5), q(3), q(0)), v3(q(4), q(3), q(0)), v3(q(4), q(1), q(0)), v3(q(3), q(1), q(0)), v3(q(3), q(3), q(0)), v3(q(2), q(3), q(0)), v3(q(2), q(1), q(0)), v3(q(1), q(1), q(0)), v3(q(1), q(3), q(0)), v3(q(0), q(3), q(0)), v3(q(0), q(0), q(0))}), v3(q(0), q(0), q(1)));
    const NurbsSolid fl = withoutCaps(lbar), fc = withoutCaps(comb); const NTopo tl = analyze(fl), tc = analyze(fc);
    CHECK(tl.closed && tl.oriented && tl.genus == 0 && fl.patches.size() == 6 + 2 * 4 && std::fabs(volume(fl) - 4) < 1e-12);
    CHECK(tc.closed && tc.oriented && tc.genus == 0 && fc.patches.size() == 12 + 2 * 10 && std::fabs(volume(fc) - 11) < 1e-12);
    std::printf("  an L (6 corners) and a comb (12 corners): caps cut into %zu and %zu triangles, volumes %.9f and %.9f\n", (fl.patches.size() - 6) / 2, (fc.patches.size() - 12) / 2, volume(fl), volume(fc));
    const V3 c = v3(q(11, 10), q(9, 10), q(4, 5)); twin("L-shaped bar, ball in the inner corner", lbar, ball(c, q(3, 5)), toMixed(lbar), toMixed(BallSolid{Sphere{c, q(9, 25)}}));
    const V3 d = v3(q(7, 2), q(11, 5), q(2, 5)); twin("comb, ball in the gap between two teeth", comb, ball(d, q(7, 10)), toMixed(comb), toMixed(BallSolid{Sphere{d, q(49, 100)}})); }
  // a free-form prism (a closed quadratic B-spline outline, pushed along z): the referee is the kernel's Boolean on the
  // same solid with faces on patches (generic.hpp through patch_solid.hpp)
  { const long long px[6] = {9, 13, 12, 8, 5, 6}, py[6] = {-3, -1, 3, 4, 1, -2}; std::vector<V3> prof; for (int i = 0; i < 8; ++i) prof.push_back(v3(q(px[i % 6], 4), q(py[i % 6], 4), q(0)));
    std::vector<Q> pk; for (int i = 0; i <= 10; ++i) pk.push_back(q(i));
    const NurbsSolid prism = extrusionSolid(NurbsCurve::make(2, pk, prof), v3(q(0), q(0), q(2))); const MixedSolid mPrism = toMixed(prism);
    const V3 c = v3(q(14, 5), q(1, 5), q(9, 5)); twin("free-form prism, ball on the rim", prism, ball(c, q(3, 4)), mPrism, toMixed(BallSolid{Sphere{c, q(9, 16)}}));
    // the same ball moved so that one of its seams (the meridian in the plane x = 11/4) crosses a seam of the prism (the
    // line x = 11/4, y = -1/2) in a point of the curve: four pairs of patches meet there. The crossing of the two seam
    // curves is found exactly and becomes a vertex.
    { const V3 e = v3(q(11, 4), q(1, 5), q(9, 5)); twin("free-form prism, seam across seam", prism, ball(e, q(3, 4)), mPrism, toMixed(BallSolid{Sphere{e, q(9, 16)}})); }
    const V3 d = v3(q(9, 4), q(1, 3), q(1)); twin("free-form prism, ball in the wall", prism, ball(d, q(3, 5)), mPrism, toMixed(BallSolid{Sphere{d, q(9, 25)}})); }
}

// ---------------------------------------------------------------- free-form solids: a referee that knows no patches
// A solid of revolution is "the points whose distance from the axis and height along it lie inside the profile": a
// point-in-polygon test in a plane (doubles, the profile sampled finely). Volumes of A op B by counting grid points.
struct Rev { NurbsSolid solid; double c[3], a[3], e1len, alen; std::vector<std::array<double, 2>> poly; double rmax = 0, hmin = 0, hmax = 0; };
static Rev revOf(const NurbsCurve& prof, const V3& centre, const V3& axis, const V3& e1) {
  Rev r; r.solid = solidOfRevolution(prof, centre, axis);
  for (int k = 0; k < 3; ++k) { r.c[k] = centre[k].toDouble(); r.a[k] = axis[k].toDouble(); }
  r.alen = std::sqrt(dot(axis, axis).toDouble()); r.e1len = std::sqrt(dot(e1, e1).toDouble());
  const int n = 1440; const Q u0 = prof.uMin(), u1 = prof.uMax();
  for (int i = 0; i < n; ++i) { const V3 p = prof.eval(u0 + (u1 - u0) * q(i, n)) - centre; r.poly.push_back({dot(p, e1).toDouble() / (r.e1len * r.e1len), dot(p, axis).toDouble() / (r.alen * r.alen)}); }
  r.hmin = r.hmax = r.poly[0][1]; for (const auto& x : r.poly) { r.rmax = std::max(r.rmax, x[0]); r.hmin = std::min(r.hmin, x[1]); r.hmax = std::max(r.hmax, x[1]); }
  return r;
}
static bool insideRev(const Rev& r, const double p[3]) {
  const double w[3] = {p[0] - r.c[0], p[1] - r.c[1], p[2] - r.c[2]}; const double h = (w[0] * r.a[0] + w[1] * r.a[1] + w[2] * r.a[2]) / (r.alen * r.alen);
  const double d[3] = {w[0] - h * r.a[0], w[1] - h * r.a[1], w[2] - h * r.a[2]}; const double rho = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]) / r.e1len;
  if (h < r.hmin || h > r.hmax || rho > r.rmax) return false;
  bool in = false; const size_t n = r.poly.size();
  for (size_t i = 0, j = n - 1; i < n; j = i++) { const auto& A = r.poly[i]; const auto& B = r.poly[j]; if ((A[1] > h) != (B[1] > h) && rho < A[0] + (B[0] - A[0]) * (h - A[1]) / (B[1] - A[1])) in = !in; }
  return in;
}
static Rev ringRev(const V3& centre, const V3& axis, const V3& e1, const Q& scale, int variant) {
  const long long px[2][6] = {{9, 13, 12, 8, 5, 6}, {8, 12, 13, 10, 6, 5}}, pz[2][6] = {{-3, -1, 3, 4, 1, -2}, {-2, -3, 1, 4, 3, 0}};
  std::vector<V3> prof; for (int i = 0; i < 8; ++i) prof.push_back(centre + e1 * (scale * q(px[variant][i % 6], 4)) + axis * (scale * q(pz[variant][i % 6], 4)));
  std::vector<Q> pk; for (int i = 0; i <= 10; ++i) pk.push_back(q(i));
  return revOf(NurbsCurve::make(2, pk, prof), centre, axis, e1);
}
static Rev ballRev(const V3& c, const Q& r) {
  const long long X[5] = {0, 1, 1, 1, 0}, Z[5] = {-1, -1, 0, 1, 1}, W[5] = {1, 1, 2, 2, 4};
  std::vector<V3> p; std::vector<Q> w; for (int i = 0; i < 5; ++i) { p.push_back(c + v3(r * q(X[i]), q(0), r * q(Z[i]))); w.push_back(q(W[i])); }
  std::vector<Q> k; for (int x : {0, 0, 0, 1, 1, 2, 2, 2}) k.push_back(q(x));
  return revOf(NurbsCurve::make(2, k, p, w), c, EZ, EX);
}
static void testFreeForm() {
  std::printf("[free-form rings (no analytic twin): volumes against a count of grid points judged from the profiles, and the identities]\n");
  struct Case { const char* name; Rev A, B; };
  std::vector<Case> cases;
  const Rev r0 = ringRev(O, EZ, EX, q(1), 0);
  cases.push_back({"ring and a ball on its skin", r0, ballRev(v3(q(5, 2), q(1, 5), q(3, 5)), q(1))});
  cases.push_back({"ring and a torus linked with it", r0, revOf(circleAt(v3(q(5, 2), q(2), q(1, 7)), EY, EX, q(1, 2)), v3(q(5, 2), q(0), q(1, 7)), EX, EY)});
  cases.push_back({"two free-form rings, linked, apart", r0, ringRev(v3(q(9, 4), q(0), q(1, 5)), EY, EX, q(7, 8), 1)});
  cases.push_back({"two free-form rings, linked, biting", r0, ringRev(v3(q(5, 4), q(0), q(1, 5)), EY, EX, q(7, 8), 1)});
  cases.push_back({"two free-form rings, tilted axis", r0, ringRev(v3(q(1, 5), q(1, 7), q(1, 3)), v3(q(2, 3), q(1, 3), q(2, 3)), v3(q(1, 3), q(2, 3), q(-2, 3)), q(1), 1)});
  int done = 0;
  for (const Case& c : cases) {
    // the referee first on the solids themselves: its volume of A and of B against the exact patches'
    const int n = 320; const double lo = -6.3, hi = 6.7, cell = (hi - lo) / n; long long cnt[5] = {0, 0, 0, 0, 0};
    for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) for (int k = 0; k < n; ++k) {
      const double p[3] = {lo + (i + 0.37) * cell, lo + (j + 0.48) * cell, lo + (k + 0.59) * cell}; const bool a = insideRev(c.A, p), b = insideRev(c.B, p);
      cnt[0] += a && b; cnt[1] += a || b; cnt[2] += a && !b; cnt[3] += a; cnt[4] += b;
    }
    double g[5]; for (int k = 0; k < 5; ++k) g[k] = cnt[k] * cell * cell * cell;
    const double va = volume(c.A.solid), vb = volume(c.B.solid), tol = 0.01 * (1 + va + vb) / 3;
    CHECK(std::fabs(g[3] - va) < tol && std::fabs(g[4] - vb) < tol);
    const Three t = three(c.A.solid, c.B.solid);
    if (!t.ok) { std::printf("  %-34s refused: %s  [%.1f s]\n", c.name, t.why.c_str(), t.seconds); continue; }
    identities(t, c.A.solid, c.B.solid, 1e-5);
    std::printf("  %-34s", c.name); bool ok = true;
    for (int k = 0; k < 3; ++k) { std::printf("  %s %.5f (grid %.3f; shells %zu, genus %lld)", OPNAME[k], t.r[k].volume, g[k], t.r[k].S, t.r[k].genus); if (std::fabs(t.r[k].volume - g[k]) > tol) ok = false; }
    std::printf("  curves %d, splits %d; the grid gives A %.3f / %.3f, B %.3f / %.3f  [%.1f s]%s\n", t.r[0].curves, t.r[0].splits, g[3], va, g[4], vb, t.seconds, ok ? "" : "  <-- differ"); std::fflush(stdout);
    CHECK(ok); ++done;
  }
  CHECK(done >= 4);
}

// ---------------------------------------------------------------- curves along seams: an edge of a patch on the other solid's surface
static void testSeams() {
  std::printf("[curves along seams: a face of one solid holds a seam of the other - against the kernel's Booleans]\n");
  // the shapes of tools/fuzz/fuzz_nurbs.cpp on the half-integer grid (0 ball, 1 torus, 2 cylinder, 3 box); each pair was refused before
  struct Shape { NurbsSolid n; MixedSolid m; };
  auto make = [&](int kind, int a, int b, int c, int rr) {
    const V3 o = v3(q(a, 2), q(b, 2), q(c, 2)); const Q r = q(rr, 2);
    if (kind == 0) return Shape{ball(o, r), toMixed(BallSolid{Sphere{o, r * r}})};
    if (kind == 1) return Shape{solidOfRevolution(circleAt(o + EX * (r * q(2)), EX, EZ, r * q(1, 2)), o, EZ), toMixed(TorusSolid{Torus{o, EZ, r * q(2), r * q(1, 2)}})};
    if (kind == 2) return Shape{solidOfRevolution(polyline({o + EX * r, o + EX * r + EZ * (r * q(2))}), o, EZ), toMixed(CylinderSolid{Cylinder{o, EZ, r * r}, q(0), r * q(2)})};
    return Shape{extrusionSolid(polyline({o, o + v3(r, q(0), q(0)), o + v3(r, r * q(3, 2), q(0)), o + v3(q(0), r * q(3, 2), q(0)), o}), v3(q(0), q(0), r * q(2))), toMixed(makeBox(o[0], o[1], o[2], o[0] + r, o[1] + r * q(3, 2), o[2] + r * q(2)))};
  };
  auto pair = [&](const char* name, const Shape& A, const Shape& B) { twin(name, A.n, B.n, A.m, B.m); };
  // a face of the box in the plane through the cylinder's axis: two rulings of the wall (seams) and two spokes of each lid's fan lie on it
  pair("box, cylinder: a face through the axis", make(3, 3, -2, -2, 3), make(2, 3, -3, -4, 2));
  // a face of the box in the plane of a meridian of the ball (a seam from pole to pole)
  pair("box, ball: a face through the poles", make(3, -3, 5, 2, 3), make(0, 0, 4, 5, 3));
  // a face of the box in a plane through the torus's axis: a circle around the tube (a seam) lies on it
  pair("box, torus: a face through the axis", make(3, -1, -5, 1, 3), make(1, -2, 1, 1, 4));
  // the lid of the cylinder in the plane of the torus's middle circle... the two share planes of symmetry
  pair("torus, cylinder: shared planes", make(1, 0, -5, 4, 4), make(2, -2, 0, 4, 4));
  // a surface through an edge of the other solid that does not cut it: the slanted face x + z = 2 of a wedge holds the
  // edge x = 1, z = 1 of the unit cube, and the cube lies on one side of it. The solids touch along the edge. Refused.
  { const NurbsSolid cube = extrusionSolid(polyline({v3(q(0), q(0), q(0)), v3(q(1), q(0), q(0)), v3(q(1), q(1), q(0)), v3(q(0), q(1), q(0)), v3(q(0), q(0), q(0))}), v3(q(0), q(0), q(1)));
    const NurbsSolid wedge = extrusionSolid(polyline({v3(q(0), q(-1), q(2)), v3(q(2), q(-1), q(0)), v3(q(2), q(-1), q(2)), v3(q(0), q(-1), q(2))}), v3(q(0), q(3), q(0)));
    const Three t = three(cube, wedge); CHECK(!t.ok); std::printf("  a cube and a wedge that touch along an edge: %s\n", t.ok ? "NOT REFUSED" : ("refused: " + t.why.substr(t.why.rfind(": ") == std::string::npos ? 0 : t.why.rfind(": ") + 2)).c_str()); }
}

int main(int argc, char** argv) {
  // (an argument: only the sections whose letters it holds - k t c f s)
  const std::string only = argc > 1 ? argv[1] : "ktcfs";
  auto on = [&](char c) { return only.find(c) != std::string::npos; };
  if (on('k')) testKnown(); if (on('t')) testTwins(); if (on('c')) testCaps(); if (on('f')) testFreeForm(); if (on('s')) testSeams();
  std::printf("\n%d checks, %d failed (%d pairs compared with the kernel's Booleans)\n", g_checks, g_fail, g_twins);
  return g_fail ? 1 : 0;
}
