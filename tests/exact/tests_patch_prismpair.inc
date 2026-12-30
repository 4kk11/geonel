// tests_patch_prismpair.inc - two prisms with free-form walls along one axis (prism_boolean.hpp; docs/DECISIONS.md
// 2026-12-07 "柱どうしの演算"). Included by tests_patch.cpp.

// The judge of its own: the area two regions of the plane have in common. Each region is its loops as polygons (the
// first loop the outline, the others holes); the boundary of the common part is the part of the one's boundary inside
// the other and the other way round, and its area the sum of x dy - y dx over these. Two polygons of different
// fineness give the limit. Nothing is shared with the kernel. (Only for regions whose boundaries cross cleanly.)
namespace pairjudge {
using P2 = std::array<double, 2>; using Loop = std::vector<P2>; using Region = std::vector<Loop>;
static void pointsN(const prismfile::OPiece& p, int n, Loop& out) {
  if (p.kind == 0) { out.push_back({{p.x0, p.y0}}); return; }
  if (p.kind == 1) { const double a0 = std::atan2(p.y0 - p.cy, p.x0 - p.cx); double sw = std::atan2(p.y1 - p.cy, p.x1 - p.cx) - a0; if (p.ccw) { while (sw <= 1e-12) sw += 2 * PI; } else { while (sw >= -1e-12) sw -= 2 * PI; }
    const int m = std::max(4, (int)std::ceil(n * std::fabs(sw) / (PI / 2))); for (int i = 0; i < m; ++i) { const double a = a0 + sw * i / m; out.push_back({{p.cx + p.r * std::cos(a), p.cy + p.r * std::sin(a)}}); } return; }
  const int nc = (int)p.cp.size(); const double t0 = p.knots[(size_t)p.deg], t1 = p.knots[(size_t)nc]; const int M = n * (nc - p.deg);
  for (int i = 0; i < M; ++i) { const double t = t0 + (t1 - t0) * i / M; int span; double B[8]; step_detail::Nurbs::basis(p.knots, p.deg, nc, t, span, B); double h[3] = {0, 0, 0};
    for (int k = 0; k <= p.deg; ++k) { const size_t j = (size_t)(span - p.deg + k); const double w = p.w.empty() ? 1 : p.w[j]; h[0] += B[k] * w * p.cp[j][0]; h[1] += B[k] * w * p.cp[j][1]; h[2] += B[k] * w; }
    out.push_back({{h[0] / h[2], h[1] / h[2]}}); }
}
static double signedArea(const Loop& l) { double a = 0; for (size_t i = 0; i < l.size(); ++i) { const P2& u = l[i]; const P2& v = l[(i + 1) % l.size()]; a += u[0] * v[1] - v[0] * u[1]; } return a / 2; }
static Region regionOf(const std::vector<prismfile::Outline>& loops, int n) {  // the outline counterclockwise, the holes clockwise
  Region R; for (size_t li = 0; li < loops.size(); ++li) { Loop l; for (const prismfile::OPiece& x : loops[li]) pointsN(x, n, l); if ((signedArea(l) > 0) != (li == 0)) std::reverse(l.begin(), l.end()); R.push_back(std::move(l)); }
  return R;
}
static bool inside(const Region& R, double x, double y) {
  bool in = false;
  for (const Loop& l : R) for (size_t i = 0; i < l.size(); ++i) { const P2& u = l[i]; const P2& v = l[(i + 1) % l.size()]; if ((u[1] > y) != (v[1] > y) && x < u[0] + (y - u[1]) * (v[0] - u[0]) / (v[1] - u[1])) in = !in; }
  return in;
}
static double boundaryInside(const Region& A, const Region& B) {
  struct Ed { double x0, y0, x1, y1; }; std::vector<Ed> eb; for (const Loop& l : B) for (size_t i = 0; i < l.size(); ++i) { const P2& u = l[i]; const P2& v = l[(i + 1) % l.size()]; eb.push_back({u[0], u[1], v[0], v[1]}); }
  double s = 0;
  for (const Loop& l : A) {
    for (size_t i = 0; i < l.size(); ++i) {
      const P2& p = l[i]; const P2& q = l[(i + 1) % l.size()]; const double dx = q[0] - p[0], dy = q[1] - p[1]; std::vector<double> ts;
      const double lx = std::min(p[0], q[0]), hx = std::max(p[0], q[0]), ly = std::min(p[1], q[1]), hy = std::max(p[1], q[1]);
      for (const Ed& e : eb) {
        if (std::max(e.x0, e.x1) < lx || std::min(e.x0, e.x1) > hx || std::max(e.y0, e.y1) < ly || std::min(e.y0, e.y1) > hy) continue;
        const double ex = e.x1 - e.x0, ey = e.y1 - e.y0, den = dx * ey - dy * ex; if (den == 0) continue;
        const double t = ((e.x0 - p[0]) * ey - (e.y0 - p[1]) * ex) / den, u = ((e.x0 - p[0]) * dy - (e.y0 - p[1]) * dx) / den;
        if (t > 0 && t < 1 && u >= 0 && u < 1) ts.push_back(t);
      }
      std::sort(ts.begin(), ts.end()); ts.insert(ts.begin(), 0.0); ts.push_back(1.0);
      for (size_t k = 0; k + 1 < ts.size(); ++k) {
        const double ta = ts[k], tb = ts[k + 1], tm = 0.5 * (ta + tb);
        if (inside(B, p[0] + tm * dx, p[1] + tm * dy)) { const double x0 = p[0] + ta * dx, y0 = p[1] + ta * dy, x1 = p[0] + tb * dx, y1 = p[1] + tb * dy; s += 0.5 * (x0 * y1 - x1 * y0); }
      }
    }
  }
  return s;
}
static double common(const std::vector<prismfile::Outline>& A, const std::vector<prismfile::Outline>& B, int n) { const Region a = regionOf(A, n), b = regionOf(B, n); return boundaryInside(a, b) + boundaryInside(b, a); }
static double common(const std::vector<prismfile::Outline>& A, const std::vector<prismfile::Outline>& B) { return (4 * common(A, B, 320) - common(A, B, 160)) / 3; }
}  // namespace pairjudge

namespace prismpair {
using namespace prismfile;
using Ring = std::vector<std::array<double, 2>>;
static Ring movedRing(Ring r, double s, double dx, double dy, double turn = 0) { const double c = std::cos(turn), sn = std::sin(turn); for (auto& p : r) p = {{s * (c * p[0] - sn * p[1]) + dx, s * (sn * p[0] + c * p[1]) + dy}}; return r; }
static Outline rect(double x0, double y0, double x1, double y1) { return Outline{line(x0, y0, x1, y0), line(x1, y0, x1, y1), line(x1, y1, x0, y1), line(x0, y1, x0, y0)}; }
static Outline disc(double cx, double cy, double r) { const double h = PI / 2; return Outline{arc(cx, cy, r, 0, h), arc(cx, cy, r, h, 2 * h), arc(cx, cy, r, 2 * h, 3 * h), arc(cx, cy, r, 3 * h, 4 * h)}; }
static double overlap(double a0, double a1, double b0, double b1) { return std::max(0.0, std::min(a1, b1) - std::max(a0, b0)); }
struct Three { MixedSolid u, i, d, e; std::string why; };  // A u B, A n B, A - B, B - A (why: the first refusal)
static Three ops(const MixedSolid& A, const MixedSolid& B) {
  Three t; for (int k = 0; k < 4 && t.why.empty(); ++k) t.why = k < 3 ? ownOp(A, B, k == 0 ? Op::Union : k == 1 ? Op::Intersection : Op::Difference, k == 0 ? t.u : k == 1 ? t.i : t.d) : ownOp(B, A, Op::Difference, t.e);
  return t;
}
// the four results against the common volume c (the two prisms' volumes va, vb): the worst difference, as a part of va
static double against(const Three& t, double va, double vb, double c) {
  return std::max(std::max(std::fabs(volOf(t.u) - (va + vb - c)), std::fabs(volOf(t.i) - c)), std::max(std::fabs(volOf(t.d) - (va - c)), std::fabs(volOf(t.e) - (vb - c)))) / va;
}
static const Ring RING = {{{0, 0}}, {{4, -1}}, {{5, 3}}, {{2, 2}}, {{1, 5}}, {{-2, 3}}};
}  // namespace prismpair

static void testPrismPairKnown() {
  std::printf("[two prisms along one axis: known solutions]\n");
  using namespace prismpair;
  const auto t0 = std::chrono::steady_clock::now(); const unsigned long long before = prismbool_detail::solvedCount();
  int solved = 0; double worst = 0, worstId = 0;
  struct Case { const char* what; std::vector<Outline> a, b; double a0, a1, b0, b1, common; int fu, fi, fd; };  // common: the area the two outlines have in common; f*: the faces of A u B, A n B, A - B (-1: not asked)
  const double r5 = 5, lens = 2 * r5 * r5 * std::acos(3.0 / 5) - 3 * std::sqrt(4 * r5 * r5 - 36);  // two discs of radius 5, their centres 6 apart
  const double seg = 25 * std::acos(0.6) - 12;                                                       // the disc beyond the line x = 3
  std::vector<Case> cs;
  // (a prism is read as one only with a free-form wall: each gets a small free-form hole where the other is not)
  auto hole = [&](double dx, double dy) { return closedCubic(movedRing(RING, 0.3, dx, dy)); };
  const double aHole = area(hole(0, 0));
  cs.push_back({"two rounded plates, the walls cross in their straight parts", {roundedRect(-10, -8, 12, 9, 2), hole(-7, -5)}, {roundedRect(0, 0, 20, 15, 2), hole(15, 10)}, 0, 3, 1, 5, 12 * 9 - 2 * (4 - PI), 28, 8, 18});
  cs.push_back({"... the same heights", {roundedRect(-10, -8, 12, 9, 2), hole(-7, -5)}, {roundedRect(0, 0, 20, 15, 2), hole(15, 10)}, 0, 3, 0, 3, 12 * 9 - 2 * (4 - PI), 24, 8, 16});
  cs.push_back({"two discs, their centres 6 apart", {disc(0, 0, 5), hole(-3, 0)}, {disc(6, 0, 5), hole(8, 0)}, 0, 2, -1, 1, lens, 20, 6, 13});
  cs.push_back({"a disc and a square plate over the line x = 3", {disc(0, 0, 5), hole(-3, 0)}, {rect(3, -7, 9, 7), hole(6.5, 5)}, 0, 2, 0.5, 4, seg, 20, 5, 12});
  cs.push_back({"a square plate and a disc inside it, standing on it", {rect(-8, -8, 8, 8), hole(-6, -6)}, {disc(1, 0.5, 3), hole(0.5, 0.2)}, 0, 2, 2, 5, 9 * PI - aHole, 20, 0, 10});
  cs.push_back({"... sunk into it: a pocket", {rect(-8, -8, 8, 8), hole(-6, -6)}, {disc(1, 0.5, 3), hole(0.5, 0.2)}, 0, 2, 1, 2, 9 * PI - aHole, 10, 10, 20});
  cs.push_back({"... through it", {rect(-8, -8, 8, 8), hole(-6, -6)}, {disc(1, 0.5, 3), hole(0.5, 0.2)}, 0, 2, -1, 3, 9 * PI - aHole, 30, 10, 20});
  cs.push_back({"a free-form plate and a square plate over a part of it", {closedCubic(movedRing(RING, 2, 0, 0))}, {rect(-20, -20, 20, 20), hole(15, 15)}, 0, 2, 1, 3, 4 * area(closedCubic(RING)), 15, 6, 6});
  for (int place = 0; place < 4; ++place) for (const Case& c : cs) {
    try {
      const Placing P = turned(place); const MixedSolid A = prismOf(write(c.a, c.a0, c.a1, P)), B = prismOf(write(c.b, c.b0, c.b1, P));
      const double va = volume(A), vb = volume(B), h = overlap(c.a0, c.a1, c.b0, c.b1);
      const Three t = ops(A, B);
      if (!t.why.empty()) { std::printf("    place %d, %s: %.300s\n", place, c.what, t.why.c_str()); CHECK(false); continue; }
      solved += 4; const double d = against(t, va, vb, c.common * h); worst = std::max(worst, d); CHECK(d < 1e-9);
      if (!(d < 1e-9)) std::printf("    place %d, %s: off by %.3g of the first prism (u %.12g, n %.12g, - %.12g, -' %.12g; common by the formula %.12g)\n", place, c.what, d, volOf(t.u), volOf(t.i), volOf(t.d), volOf(t.e), c.common * h);
      worstId = std::max(worstId, std::fabs(volOf(t.u) + volOf(t.i) - va - vb) / va);
      for (const MixedSolid* r : {&t.u, &t.i, &t.d, &t.e}) if (!r->faces.empty()) CHECK(sound(*r, analyze(*r).S));
      // (the faces where the caps of the two are at one height: only where the test can say that height exactly)
      const bool flush = c.a0 == c.b0 || c.a1 == c.b1 || c.a1 == c.b0 || c.a0 == c.b1;
      if (!(flush && (place == 1 || place == 3))) {
        const int got[3] = {(int)t.u.faces.size(), (int)t.i.faces.size(), (int)t.d.faces.size()}, want[3] = {c.fu, c.fi, c.fd};
        if (place == 0 && std::getenv("GEONEL_PP_FACES")) std::printf("    %s: faces %d %d %d\n", c.what, got[0], got[1], got[2]);
        for (int k = 0; k < 3; ++k) if (want[k] >= 0) { CHECK(got[k] == want[k]); if (got[k] != want[k]) std::printf("    place %d, %s: result %d has %d faces, expected %d\n", place, c.what, k, got[k], want[k]); }
      }
    } catch (const BoolError& e) { std::printf("    place %d, %s: %.300s\n", place, c.what, e.what()); CHECK(false); }
  }
  CHECK(solved == 4 * 4 * (int)cs.size()); CHECK(prismbool_detail::solvedCount() >= before + (unsigned long long)solved);
  std::printf("  %d Booleans of two prisms with the volume by the formula: worst %.1e of the first prism; A u B + A n B = A + B: worst %.1e (%.0f s)\n", solved, worst, worstId, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
}

// The degenerate placings: the same outline, walls the two share (straight and free-form, on the same side and on
// opposite sides), walls through corners and knots of the other's outline, caps at the same heights, touching walls.
// Only where the file says the coincidence exactly (the placings 0 and 2: no rounding in the coordinates).
static void testPrismPairSpecial() {
  std::printf("[two prisms along one axis: the same outline, shared walls, corners and knots on the other's wall, touching]\n");
  using namespace prismpair;
  const auto t0 = std::chrono::steady_clock::now();
  auto hole = [&](double dx, double dy) { return closedCubic(movedRing(RING, 0.3, dx, dy)); };
  const double aHole = area(hole(0, 0)), seg = 25 * std::acos(0.6) - 12;
  const Outline FREE = {line(0, 0, 6, 0), line(6, 0, 6, 4), spline(3, {{{6, 4}}, {{5, 7}}, {{3, 3}}, {{1, 7}}, {{0, 4}}}), line(0, 4, 0, 0)};
  const Outline QUAD = {line(0, 0, 6, 0), line(6, 0, 6, 4), spline(2, {{{6, 4}}, {{5, 7}}, {{3, 3}}, {{1, 7}}, {{0, 4}}}), line(0, 4, 0, 0)};  // its knots: (4, 5) and (2, 5)
  const Outline OVER = {spline(3, {{{0, 4}}, {{1, 7}}, {{3, 3}}, {{5, 7}}, {{6, 4}}}), line(6, 4, 6, 9), line(6, 9, 0, 9), line(0, 9, 0, 4)};   // above FREE's free-form side
  const Outline UNDER = {line(0, 2, 6, 2), line(6, 2, 6, 4), spline(3, {{{6, 4}}, {{5, 7}}, {{3, 3}}, {{1, 7}}, {{0, 4}}}), line(0, 4, 0, 2)}; // FREE above y = 2
  const Outline INNER = {line(2, 0, 5, 0), line(5, 0, 5, 2), spline(3, {{{5, 2}}, {{4, 3}}, {{3, 1}}, {{2, 2}}}), line(2, 2, 2, 0)};            // in FREE, on its side y = 0
  const std::vector<Outline> BIG = {closedCubic(movedRing(RING, 2, 0, 0))};
  const double aFree = area(FREE), aBig = area(BIG);
  struct Case { const char* what; std::vector<Outline> a, b; double a0, a1, b0, b1, common; bool mayRefuse; };  // common < 0: by the judge of this file
  std::vector<Case> cs;
  cs.push_back({"the same outline, the same heights", BIG, BIG, 0, 2, 0, 2, aBig, false});
  cs.push_back({"the same outline, the heights overlap", BIG, BIG, 0, 2, 1, 3, aBig, false});
  cs.push_back({"the same outline, one on the other", BIG, BIG, 0, 2, 2, 5, aBig, false});
  cs.push_back({"the same outline, apart in height", BIG, BIG, 0, 2, 3, 5, aBig, false});
  cs.push_back({"side by side, a whole straight wall shared", {FREE}, {rect(6, 0, 12, 4), hole(9, 2)}, 0, 2, 0, 2, 0, false});
  cs.push_back({"... at other heights", {FREE}, {rect(6, 0, 12, 4), hole(9, 2)}, 0, 2, 1, 3, 0, false});
  cs.push_back({"side by side, a part of a straight wall shared", {FREE}, {rect(6, 1, 12, 9), hole(9, 5)}, 0, 2, 0, 2, 0, false});
  cs.push_back({"... at other heights", {FREE}, {rect(6, 1, 12, 9), hole(9, 5)}, 0, 2, -1, 1, 0, false});
  cs.push_back({"one in the other, flush with a straight wall", {FREE}, {INNER}, 0, 2, 0, 2, area(INNER), false});
  cs.push_back({"... standing out of it", {FREE}, {INNER}, 0, 2, 1, 4, area(INNER), false});
  cs.push_back({"the free-form wall shared, the two on its two sides", {FREE}, {OVER}, 0, 2, 0, 2, 0, false});
  cs.push_back({"... at other heights", {FREE}, {OVER}, 0, 2, 1, 3, 0, false});
  cs.push_back({"the free-form wall shared, the two on one side", {FREE}, {UNDER}, 0, 2, 0, 2, aFree - 12, false});
  cs.push_back({"... at other heights", {FREE}, {UNDER}, 0, 2, -1, 1, aFree - 12, false});
  cs.push_back({"one in the other, the same heights", {rect(-8, -8, 8, 8), hole(-6, -6)}, {disc(1, 0.5, 3), hole(0.5, 0.2)}, 0, 2, 0, 2, 9 * PI - aHole, false});
  cs.push_back({"a corner of the plate on the disc's wall", {disc(0, 0, 5), hole(-3, 0)}, {rect(3, -7, 9, 4), hole(6.5, -5)}, 0, 2, 0.5, 4, seg, false});
  cs.push_back({"a wall through two corners of the disc's outline", {disc(0, 0, 5), hole(-3, 1)}, {rect(-9, -7, 9, 0), hole(6.5, -5)}, 0, 2, 0.5, 4, 12.5 * PI, false});
  cs.push_back({"a wall through the seam of a free-form outline", BIG, {rect(-20, -20, 0, 20), hole(-15, -15)}, 0, 2, 1, 3, -1, false});
  cs.push_back({"a wall through a knot of a quadratic outline", {QUAD}, {rect(4, -3, 12, 9), hole(9, 2)}, 0, 2, 1, 3, -1, false});
  cs.push_back({"a wall through two knots of a quadratic outline", {QUAD}, {rect(-3, 5, 9, 12), hole(7, 9)}, 0, 2, 0, 2, -1, false});
  // (touching: the file says an arc as a circle, the prism's wall is the B-spline the reader makes of it - two arcs
  // touch exactly only in a corner both have; a straight wall touches a polynomial wall exactly)
  cs.push_back({"a straight wall that touches the free-form wall from outside (the two overlap on both sides of the point)", {QUAD}, {rect(1, 4, 5, 12), hole(3, 9)}, 0, 2, 0, 2, -1, true});
  cs.push_back({"a straight wall that touches the free-form wall from inside", {QUAD}, {rect(1, 1, 5, 4), hole(2.5, 2)}, 0, 2, 0, 2, 12 - aHole, true});
  cs.push_back({"a free-form wall that touches a straight wall from inside, in one of its knots", {roundedRect(-10, -8, 12, 9, 2), hole(-7, -5)}, {closedCubic(movedRing(RING, 2, 3, 1))}, 0, 3, 1, 5, -1, true});
  cs.push_back({"two discs that touch from outside", {disc(0, 0, 5), hole(-3, 0)}, {disc(6, 8, 5), hole(8, 8)}, 0, 2, 0, 2, 0, true});
  cs.push_back({"two discs that touch from outside, in a corner of both outlines", {disc(0, 0, 5), hole(-3, 0)}, {disc(10, 0, 5), hole(12, 0)}, 0, 2, 0, 2, 0, true});
  cs.push_back({"a disc that touches the other from inside", {disc(0, 0, 5), hole(-3.5, -2)}, {disc(1.2, 1.6, 3), hole(1, 1.5)}, 0, 2, 0, 2, 9 * PI - aHole, true});
  int solved = 0, refused = 0; double worst = 0;
  for (int place : {0, 2}) for (const Case& c : cs) {
    try {
      const Placing P = turned(place); const MixedSolid A = prismOf(write(c.a, c.a0, c.a1, P)), B = prismOf(write(c.b, c.b0, c.b1, P));
      const double va = volume(A), vb = volume(B), h = overlap(c.a0, c.a1, c.b0, c.b1), common = (c.common < 0 ? pairjudge::common(c.a, c.b) : c.common) * h;
      const Three t = ops(A, B);
      if (!t.why.empty()) { ++refused; if (place == 0 || !c.mayRefuse) std::printf("    place %d, %s: refused: %.200s\n", place, c.what, t.why.c_str()); CHECK(c.mayRefuse && t.why != "not taken"); continue; }
      solved += 4; const double d = against(t, va, vb, common), tol = c.common < 0 ? 1e-6 : 1e-9; worst = std::max(worst, d); CHECK(d < tol);
      if (!(d < tol)) std::printf("    place %d, %s: off by %.3g of the first prism (u %.12g, n %.12g, - %.12g, -' %.12g; common %.12g, the two %.12g %.12g)\n", place, c.what, d, volOf(t.u), volOf(t.i), volOf(t.d), volOf(t.e), common, va, vb);
      CHECK(std::fabs(volOf(t.u) + volOf(t.i) - va - vb) < 1e-9 * va);
      for (const MixedSolid* r : {&t.u, &t.i, &t.d, &t.e}) { if (!r->faces.empty()) { if (!(c.mayRefuse && std::fabs(volOf(*r)) < 1e-9 * va)) CHECK(sound(*r, analyze(*r).S)); } else CHECK(std::fabs(r == &t.i ? common : r == &t.d ? va - common : r == &t.e ? vb - common : 1.0) < 1e-9 * va); }
      if (c.mayRefuse && place == 0) std::printf("    %s: solved\n", c.what);
    } catch (const BoolError& e) { std::printf("    place %d, %s: %.300s\n", place, c.what, e.what()); CHECK(false); }
  }
  // two prisms whose axes are not parallel: not this way's
  { const MixedSolid A = prismOf(write(BIG, 0, 2, turned(0))), B = prismOf(write({FREE}, 0, 2, turned(1))); MixedSolid r; CHECK(ownOp(A, B, Op::Union, r) == "not taken"); }
  std::printf("  %d Booleans solved (worst %.1e of the first prism), %d pairs refused with the reason (%.0f s)\n", solved, worst, refused, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
}

// A result of two prisms is solved again: with a third prism, a box, a cylinder along the axis. The judge: the same
// volume reached another way (|(A u B) n C| = |A n C| + |B n C| - |(A n B) n C|, and the union of A n C and B n C,
// whose forms are over two different prisms), and R u C + R n C = R + C.
static void testPrismPairAgain() {
  std::printf("[two prisms along one axis: the result solved again (a third prism, a box, a cylinder)]\n");
  using namespace prismpair;
  const auto t0 = std::chrono::steady_clock::now(); int n = 0; double worst = 0;
  auto hole = [&](double dx, double dy) { return closedCubic(movedRing(RING, 0.3, dx, dy)); };
  for (int place = 0; place < 4; ++place) {
    try {
      const Placing P = turned(place);
      const MixedSolid A = prismOf(write({roundedRect(-10, -8, 12, 9, 2), hole(-7, -5)}, 0, 3, P)), B = prismOf(write({closedCubic(movedRing(RING, 2, 3, 0.5))}, 1, 5, P)), C = prismOf(write({closedCubic(movedRing(RING, 2.5, 6, -6, 0.7))}, -1, 2, P));
      auto own = [&](const MixedSolid& x, const MixedSolid& y, Op op) { MixedSolid r; const std::string w = ownOp(x, y, op, r); if (!w.empty()) throw BoolError("test", w); ++n; return r; };
      double tol = 1e-9; auto near = [&](double x, double y, const char* what) { const double d = std::fabs(x - y) / volume(A); worst = std::max(worst, d); CHECK(d < tol); if (!(d < tol)) std::printf("    place %d, %s: %.12g against %.12g\n", place, what, x, y); };
      const MixedSolid U = own(A, B, Op::Union), I = own(A, B, Op::Intersection), D = own(A, B, Op::Difference);
      auto again = [&](const MixedSolid& T, const char* what) {
        const MixedSolid AT = own(A, T, Op::Intersection), BT = own(B, T, Op::Intersection), IT = own(I, T, Op::Intersection), UT = own(U, T, Op::Intersection), UmT = own(U, T, Op::Difference), DT = own(D, T, Op::Intersection), DmT = own(D, T, Op::Difference);
        near(volOf(UT), volOf(AT) + volOf(BT) - volOf(IT), what); near(volOf(UT) + volOf(UmT), volOf(U), what); near(volOf(DT), volOf(AT) - volOf(IT), what); near(volOf(DT) + volOf(DmT), volOf(D), what);
        for (const MixedSolid* r : {&UT, &UmT, &DT, &DmT, &IT}) if (!r->faces.empty()) CHECK(sound(*r, analyze(*r).S));
        return std::array<MixedSolid, 3>{{AT, BT, UT}};
      };
      const auto c3 = again(C, "a third prism");
      { const MixedSolid UC = own(U, C, Op::Union); near(volOf(UC) + volOf(c3[2]), volOf(U) + volume(C), "R u C + R n C"); CHECK(sound(UC, analyze(UC).S));
        const MixedSolid two = own(c3[0], c3[1], Op::Union); near(volOf(two), volOf(c3[2]), "(A n C) u (B n C)"); CHECK(sound(two, analyze(two).S));
        const MixedSolid CmU = own(C, U, Op::Difference); near(volOf(CmU), volume(C) - volOf(c3[2]), "C - R"); }
      double lo[3], hi[3]; boundsOf(U, lo, hi); for (int k = 0; k < 3; ++k) { const double m = 0.5 * (lo[k] + hi[k]); lo[k] -= 1; hi[k] = m + 0.25 * (hi[k] - m) + 0.0625; }
      tol = 1e-6; again(boxD(lo, hi), "a box"); tol = 1e-9;   // (a box across the walls cuts them in curves: the volume for the checks is of sampled edges - 3e-8 for one prism alone)
      again(cylAlong(P, place, 3, 2, 4, -2, 2), "a cylinder along the axis");
      again(cylAlong(P, place, 11, 7, 3, 0.5, 4), "a cylinder along the axis over a corner of the first prism");
    } catch (const BoolError& e) { std::printf("    place %d: %.300s\n", place, e.what()); CHECK(false); }
  }
  std::printf("  %d Booleans, the volumes reached two ways: worst %.1e of the first prism (%.0f s)\n", n, worst, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
}

// Random pairs against the judge of this file (polygons; nothing shared with the kernel).
static void testPrismPairRandom() {
  std::printf("[two prisms along one axis: random pairs against the judge (the common area by polygons)]\n");
  using namespace prismpair;
#ifdef GENERIC_FAST
  const int N = 12;
#else
  const int N = 48;
#endif
  const auto t0 = std::chrono::steady_clock::now();
  std::mt19937 rng(20261207); auto pick = [&](int lo, int hi) { return lo + (int)(rng() % (unsigned)(hi - lo + 1)); }; auto real = [&](double lo, double hi) { return lo + (hi - lo) * (double)(rng() % 100000) / 100000.0; };
  auto star = [&](double x, double y, double s) { Ring ring; const int n = pick(5, 8); const double a0 = real(0, 6); for (int i = 0; i < n; ++i) { const double a = a0 + 2 * PI * i / n, rr = s * real(1.2, 2.8); ring.push_back({{x + rr * std::cos(a), y + rr * std::sin(a)}}); } return ring; };
  int solved = 0, refused = 0, again = 0, flushes = 0, others = 0, othersNot = 0; double worst = 0, worstId = 0, worstSym = 0, worstOther = 0;
  const FreeformBoolean own = prismBooleanWay();
  for (int it = 0; it < N; ++it) {
    std::vector<Outline> a, b; const int ka = pick(0, 2), kb = pick(0, 3); Ring ra;
    if (ka < 2) { ra = star(0, 0, 2); a = {closedCubic(ra)}; }
    else { const double W = 10, D = 6; a = {Outline{line(-5, -3, W - 5, -3), line(W - 5, -3, W - 5, D - 3), spline(pick(2, 3), {{{W - 5, D - 3}}, {{real(2, 4), D - 3 + real(-1.5, 3)}}, {{real(-1, 1), D - 3 + real(-1.5, 3)}}, {{real(-4, -2), D - 3 + real(-1.5, 3)}}, {{-5, D - 3}}}), line(-5, D - 3, -5, -3)}}; }
    const double dx = real(-4, 4), dy = real(-4, 4);
    if (kb == 0 || (kb == 1 && ra.empty())) b = {closedCubic(star(dx, dy, real(1, 2.5)))};
    else if (kb == 1) b = {closedCubic(movedRing(ra, real(0.6, 1.4), dx, dy, real(0.2, 6)))};   // the same outline, moved, turned and scaled
    else if (kb == 2) { const double w = real(4, 7), d = real(4, 7); b = {roundedRect(dx - w, dy - d, dx + w, dy + d, real(0.5, 2)), closedCubic(star(dx, dy, 0.9))}; }
    else b = {Outline{line(dx - 4, dy - 3, dx + 4, dy - 3), line(dx + 4, dy - 3, dx + 4, dy + 2), spline(pick(2, 3), {{{dx + 4, dy + 2}}, {{dx + real(1, 3), dy + real(1, 5)}}, {{dx + real(-1, 1), dy + real(1, 5)}}, {{dx + real(-3, -1), dy + real(1, 5)}}, {{dx - 4, dy + 2}}}), line(dx - 4, dy + 2, dx - 4, dy - 3)}};
    const double a0 = real(-3, 3), a1 = a0 + real(1, 5); double b0 = a0 + real(-2, 0.8 * (a1 - a0)), b1 = b0 + real(1, 5);
    const int hk = pick(0, 3); if (hk == 0) { b0 = a0; b1 = a1; } else if (hk == 1) b0 = a0; else if (hk == 2) b1 = a1;   // caps of the two at one height
    flushes += hk < 3;
    try {
      const Placing P = turned(it % 4); const MixedSolid A = prismOf(write(a, a0, a1, P)), B = prismOf(write(b, b0, b1, P));
      const double va = volume(A), vb = volume(B), common = pairjudge::common(a, b) * overlap(a0, a1, b0, b1);
      const Three t = ops(A, B);
      if (!t.why.empty()) { ++refused; std::printf("    pair %d (kinds %d %d, heights %d): refused: %.200s\n", it, ka, kb, hk, t.why.c_str()); CHECK(t.why != "not taken"); continue; }
      solved += 4; const double d = against(t, va, vb, common); worst = std::max(worst, d); CHECK(d < 1e-6);
      if (!(d < 1e-6)) std::printf("    pair %d (kinds %d %d, heights %d): off by %.3g of the first prism (u %.12g, n %.12g, - %.12g, -' %.12g; common %.12g, the two %.12g %.12g)\n", it, ka, kb, hk, d, volOf(t.u), volOf(t.i), volOf(t.d), volOf(t.e), common, va, vb);
      const double id = std::fabs(volOf(t.u) + volOf(t.i) - va - vb) / va, sym = std::fabs((volOf(t.d) + volOf(t.i) - va) - 0) / va + std::fabs(volOf(t.e) + volOf(t.i) - vb) / va; worstId = std::max(worstId, id); worstSym = std::max(worstSym, sym); CHECK(id < 1e-9); CHECK(sym < 1e-9);
      for (const MixedSolid* r : {&t.u, &t.i, &t.d, &t.e}) if (!r->faces.empty()) CHECK(sound(*r, analyze(*r).S));
      if (it % 4 == 1) {   // the other ways of the kernel (the arrangement of patches), where they solve the pair: the same volumes
        const MixedSolid* mine[3] = {&t.u, &t.i, &t.d}; const Op op3[3] = {Op::Union, Op::Intersection, Op::Difference};
        for (int k = 0; k < 3; ++k) {
          prismBooleanWay() = nullptr; MixedSolid g; bool ok = true; try { g = boolean(A, B, op3[k]); } catch (const BoolError&) { ok = false; } prismBooleanWay() = own;
          if (!ok) { ++othersNot; continue; }
          ++others; const double d = std::fabs(volOf(g) - volOf(*mine[k])) / va; worstOther = std::max(worstOther, d); CHECK(d < 1e-8);
          if (!(d < 1e-8)) std::printf("    pair %d, result %d: %.12g, the other ways %.12g\n", it, k, volOf(*mine[k]), volOf(g));
        }
      }
      if (it % 3 == 0 && !t.d.faces.empty()) {   // the result again: a box over a part of it, and the other prism once more
        double lo[3], hi[3]; boundsOf(t.u, lo, hi); for (int k = 0; k < 3; ++k) { const double m = 0.5 * (lo[k] + hi[k]); lo[k] -= 1; hi[k] = m + 0.3 * (hi[k] - m) + 0.0625; }
        const MixedSolid box = boxD(lo, hi); MixedSolid ub, ab, bb, ib, db, dd;
        for (const std::string& w : {ownOp(t.u, box, Op::Intersection, ub), ownOp(A, box, Op::Intersection, ab), ownOp(B, box, Op::Intersection, bb), ownOp(t.i, box, Op::Intersection, ib), ownOp(t.d, box, Op::Intersection, db), ownOp(t.d, B, Op::Difference, dd)}) { if (!w.empty()) std::printf("    pair %d, the result again: %.200s\n", it, w.c_str()); CHECK(w.empty()); }
        CHECK(std::fabs(volOf(ub) - (volOf(ab) + volOf(bb) - volOf(ib))) < 1e-6 * va); CHECK(std::fabs(volOf(db) - (volOf(ab) - volOf(ib))) < 1e-6 * va); CHECK(std::fabs(volOf(dd) - volOf(t.d)) < 1e-9 * va); again += 6;
      }
    } catch (const BoolError& e) { std::printf("    pair %d: %.300s\n", it, e.what()); CHECK(false); }
  }
  CHECK(solved >= 4 * (N - N / 6));
  std::printf("  %d pairs (%d with caps of the two at one height): %d Booleans solved, %d pairs refused; against the judge: worst %.1e of the first prism; A u B + A n B = A + B: worst %.1e; (A - B) + A n B = A and the same for B: worst %.1e; %d Booleans of the results again; the other ways of the kernel solved %d of %d of them: worst difference %.1e (%.0f s)\n",
              N, flushes, solved, refused, worst, worstId, worstSym, again, others, others + othersNot, worstOther, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
}

// A prism with steps (a plate with holes, pockets, bosses, a counterbore) and a free-form prism across its features.
// The judge: over every loop of the plate the common area with the other outline, times the common height, with the
// loop's sign (the polygons of this file).
static void testPrismPairStepped() {
  std::printf("[two prisms along one axis: a prism with steps and a free-form prism across its holes, pockets and bosses]\n");
  using namespace prismpair;
  const auto t0 = std::chrono::steady_clock::now(); int solved = 0; double worst = 0;
  const std::vector<double> z = {0, 0.75, 1.5, 3, 5}; const Outline plate = roundedRect(-20, -12, 20, 12, 2);
  const std::vector<Feature> fs = {{1, circleLoop(-15, -7, 2), {}}, {2, slot(-9, -5, -7, 1.5), {}}, {3, closedCubic(movedRing(RING, 0.8, -2, -9)), {}}, {4, roundedRect(5, -10, 11, -5, 1), {}},
                                   {5, closedCubic(movedRing(RING, 1.4, -15, 1)), circleLoop(-13, 4, 1)}, {6, circleLoop(-3, 6, 3), circleAsSpline(-3, 6, 1.5)}, {7, circleLoop(7, 5, 3), closedCubic(movedRing(RING, 0.4, 6, 4))}, {4, closedCubic(movedRing(RING, 0.7, 14, -3)), {}}};
  const Stepped S = plateWith(plate, fs, z); const std::vector<int> sg = signsOf(fs);
  struct Case { const char* what; std::vector<Outline> b; double b0, b1; bool exact; };  // exact: caps of the two at one height - only where the file says the heights exactly
  const std::vector<Case> cs = {{"across the pockets and the slot", {closedCubic(movedRing(RING, 3, -8, -9.5))}, 0.4, 2.2, false}, {"across the bosses and the counterbore, through the whole plate", {closedCubic(movedRing(RING, 3.5, 0, -5, 2.1))}, -1, 6, false},
                                {"its caps at levels of the plate", {closedCubic(movedRing(RING, 3, -8, -9.5))}, 0.75, 3, true}, {"on the plate, as high as a boss", {closedCubic(movedRing(RING, 2.5, -4, -2, 4))}, 3, 5, true}};
  for (int place = 0; place < 4; ++place) for (const Case& c : cs) {
    if (c.exact && (place == 1 || place == 3)) continue;
    try {
      const Placing P = turned(place); const MixedSolid A = steppedOf(writeStepped(S.loops, S.caps, z, P)), B = prismOf(write(c.b, c.b0, c.b1, P));
      const double va = volume(A), vb = volume(B); double common = 0;
      for (size_t i = 0; i < S.loops.size(); ++i) { const double h = overlap(z[(size_t)S.loops[i].za], z[(size_t)S.loops[i].zb], c.b0, c.b1); if (h > 0) common += sg[i] * h * pairjudge::common({S.loops[i].o}, c.b); }
      const Three t = ops(A, B);
      if (!t.why.empty()) { std::printf("    place %d, %s: %.300s\n", place, c.what, t.why.c_str()); CHECK(false); continue; }
      solved += 4; const double d = against(t, va, vb, common); worst = std::max(worst, d); CHECK(d < 1e-6);
      if (!(d < 1e-6)) std::printf("    place %d, %s: off by %.3g of the plate (u %.12g, n %.12g, - %.12g, -' %.12g; common %.12g, the two %.12g %.12g)\n", place, c.what, d, volOf(t.u), volOf(t.i), volOf(t.d), volOf(t.e), common, va, vb);
      CHECK(std::fabs(volOf(t.u) + volOf(t.i) - va - vb) < 1e-9 * va);
      for (const MixedSolid* r : {&t.u, &t.i, &t.d, &t.e}) if (!r->faces.empty()) CHECK(sound(*r, analyze(*r).S));
    } catch (const BoolError& e) { std::printf("    place %d, %s: %.300s\n", place, c.what, e.what()); CHECK(false); }
  }
  CHECK(solved == 4 * 12);
  std::printf("  %d Booleans against the judge: worst %.1e of the plate (%.0f s)\n", solved, worst, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
}

// (GEONEL_PRISMPAIR_PART = letters of k s a t r: only these parts - for work on this file)
static void testPrismPair() {
  const char* part = std::getenv("GEONEL_PRISMPAIR_PART"); auto on = [&](char c) { return !part || std::strchr(part, c); };
  if (on('k')) testPrismPairKnown(); if (on('s')) testPrismPairSpecial(); if (on('a')) testPrismPairAgain(); if (on('t')) testPrismPairStepped(); if (on('r')) testPrismPairRandom();
}
