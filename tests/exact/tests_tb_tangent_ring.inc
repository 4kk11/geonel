// ---- rings of surfaces that touch (2026-12-10): the equations of touching of step_tb_tangent.hpp, where the surfaces
// that touch close a ring -
//   (a) a small cylinder in a slot between two cylinders round ONE axis (a curved long hole): the two tangent lines of
//       the small cylinder lie in the plane of the two axes, and the reader must use ONE direction across them
//       (`oneAcross`); found from each tangent edge's own points, the two rational unit vectors differ by their rounding
//       and the equations have no solution near the file;
//   (b) a cylinder that two roundings join to one flat face (a boss on a plate): the last radius the equations decide
//       has a coefficient that is the difference of two rounded numbers; the reader's second choice of the numbers left
//       to the equations (`freeByPivoting`) leaves another.
// The solids are prisms on outlines of lines and arcs, written by hand as STEP files in a turned and scaled placement
// (in the placement of the outline the numbers are too simple to show either). Known answers: Green's formula for the
// area of the outline. Referee for the cuts: the outline as a polygon, clipped (areaBelow / slicesBelow) - not the kernel.
struct Seg2 { double x, y; bool arc = false; double cx = 0, cy = 0; bool ccw = true; };  // where the piece ends; an arc: its centre, and which way round it runs
struct Prof2 { double x0, y0; std::vector<Seg2> s; };  // counter-clockwise, closed (the last piece ends at (x0, y0))
static Seg2 line2(double x, double y) { Seg2 s; s.x = x; s.y = y; return s; }
static Seg2 arc2(double x, double y, double cx, double cy, bool ccw) { Seg2 s; s.x = x; s.y = y; s.arc = true; s.cx = cx; s.cy = cy; s.ccw = ccw; return s; }
static void arcSpan(const Prof2& p, size_t i, double& r, double& a0, double& a1) {  // the angles of the two ends of the arc i from its centre, a1 after a0 the way it runs
  const Seg2& s = p.s[i]; const double xa = i ? p.s[i - 1].x : p.x0, ya = i ? p.s[i - 1].y : p.y0;
  r = std::hypot(xa - s.cx, ya - s.cy); a0 = std::atan2(ya - s.cy, xa - s.cx); a1 = std::atan2(s.y - s.cy, s.x - s.cx);
  if (s.ccw) { while (a1 <= a0) a1 += 2 * PI; } else { while (a1 >= a0) a1 -= 2 * PI; }
}
static double profArea(const Prof2& p) {  // Green: the integral of (x dy - y dx) / 2 along the outline
  double A = 0, xa = p.x0, ya = p.y0;
  for (size_t i = 0; i < p.s.size(); ++i) { const Seg2& s = p.s[i];
    if (!s.arc) A += xa * s.y - s.x * ya;
    else { double r, a0, a1; arcSpan(p, i, r, a0, a1); A += r * r * (a1 - a0) + s.cx * r * (std::sin(a1) - std::sin(a0)) - s.cy * r * (std::cos(a1) - std::cos(a0)); }
    xa = s.x; ya = s.y; }
  return A / 2;
}
static Poly2 profPoly(const Prof2& p, int n = 3000) {
  Poly2 P; double xa = p.x0, ya = p.y0;
  for (size_t i = 0; i < p.s.size(); ++i) { const Seg2& s = p.s[i];
    if (!s.arc) P.push_back({xa, ya}); else { double r, a0, a1; arcSpan(p, i, r, a0, a1); arcPts(P, s.cx, s.cy, r, a0, a1, n); }
    xa = s.x; ya = s.y; }
  return P;
}
// the prism on the outline from z = 0 to z = H, moved by M. offSeg / radiusOff: the cylinder of that arc is written with
// a radius larger by radiusOff (its edges stay) - a file whose surfaces do not touch. lastSeg: the face of that piece (and
// its surface) is the last of the file - the reader gives the numbers of the surfaces their values in the file's order,
// and the last of a ring is what the equations decide.
static std::string prismFile(const Prof2& p, double H, const Move& M = Move(), int offSeg = -1, double radiusOff = 0, int lastSeg = -1) {
  Sf F; const size_t n = p.s.size(); std::vector<std::array<double, 2>> P(n); P[0] = {p.x0, p.y0}; for (size_t i = 0; i + 1 < n; ++i) P[i + 1] = {p.s[i].x, p.s[i].y};
  auto at3 = [&](size_t i, int t) { return M.at(P3{P[i % n][0], P[i % n][1], t ? H : 0.0}); };
  std::vector<std::array<int, 2>> v(n), e(n); std::vector<int> up(n); std::vector<char> along(n);
  for (size_t i = 0; i < n; ++i) { for (int t = 0; t < 2; ++t) v[i][(size_t)t] = F.vertex(at3(i, t)); up[i] = F.edge(v[i][0], v[i][1], F.line(at3(i, 0), at3(i, 1))); }
  for (size_t i = 0; i < n; ++i) { const Seg2& s = p.s[i]; const size_t j = (i + 1) % n; along[i] = !s.arc || s.ccw;
    for (int t = 0; t < 2; ++t) {
      if (!s.arc) { e[i][(size_t)t] = F.edge(v[i][(size_t)t], v[j][(size_t)t], F.line(at3(i, t), at3(j, t))); continue; }
      const double r = std::hypot(P[i][0] - s.cx, P[i][1] - s.cy); const int c = F.circle(M.at(P3{s.cx, s.cy, t ? H : 0.0}), M.dir(P3{0, 0, 1}), M.dir(P3{1, 0, 0}), M.s * r);
      e[i][(size_t)t] = s.ccw ? F.edge(v[i][(size_t)t], v[j][(size_t)t], c) : F.edge(v[j][(size_t)t], v[i][(size_t)t], c); } }  // (an edge runs counter-clockwise round its circle's axis)
  std::vector<int> faces; Sf::Loop top, bottom;
  for (size_t i = 0; i < n; ++i) top.push_back({e[i][1], (bool)along[i]});
  for (size_t i = n; i-- > 0;) bottom.push_back({e[i][0], !along[i]});
  faces.push_back(F.face(F.plane(M.at(P3{P[0][0], P[0][1], H}), M.dir(P3{0, 0, 1})), true, {top}));
  faces.push_back(F.face(F.plane(M.at(P3{P[0][0], P[0][1], 0}), M.dir(P3{0, 0, -1})), true, {bottom}));
  std::vector<std::pair<std::array<double, 3>, int>> flat;  // (two pieces of the outline on one line lie on ONE plane of the file)
  std::vector<size_t> order; for (size_t i = 0; i < n; ++i) if ((int)i != lastSeg) order.push_back(i); if (lastSeg >= 0) order.push_back((size_t)lastSeg);
  for (size_t i : order) { const Seg2& s = p.s[i]; const size_t j = (i + 1) % n; int surf = -1; bool same = true;
    if (!s.arc) { const double dx = P[j][0] - P[i][0], dy = P[j][1] - P[i][1], l = std::hypot(dx, dy); const std::array<double, 3> key{dy / l, -dx / l, (dy * P[i][0] - dx * P[i][1]) / l};
      for (const auto& f : flat) if (std::fabs(f.first[0] - key[0]) + std::fabs(f.first[1] - key[1]) + std::fabs(f.first[2] - key[2]) < 1e-9) surf = f.second;
      if (surf < 0) { surf = F.plane(at3(i, 0), M.dir(P3{dy, -dx, 0})); flat.push_back({key, surf}); } }
    else { const double r = std::hypot(P[i][0] - s.cx, P[i][1] - s.cy) + ((int)i == offSeg ? radiusOff : 0); surf = F.cylinder(M.at(P3{s.cx, s.cy, 0}), M.dir(P3{0, 0, 1}), M.s * r); same = s.ccw; }
    faces.push_back(F.face(surf, same, {{{e[i][0], (bool)along[i]}, {up[j], true}, {e[i][1], !along[i]}, {up[i], false}}})); }
  return F.solid(faces);
}
// a curved long hole's shape: between the cylinders r1 < r2 round the origin, from the angle t0 to t1, its two ends rounded
static Prof2 arcSlot(double r1, double r2, double t0, double t1) {
  const double rm = (r1 + r2) / 2, c0 = std::cos(t0), s0 = std::sin(t0), c1 = std::cos(t1), s1 = std::sin(t1);
  return Prof2{r2 * c0, r2 * s0, {arc2(r2 * c1, r2 * s1, 0, 0, true), arc2(r1 * c1, r1 * s1, rm * c1, rm * s1, true), arc2(r1 * c0, r1 * s0, 0, 0, false), arc2(r2 * c0, r2 * s0, rm * c0, rm * s0, true)}};
}
static double arcSlotArea(double r1, double r2, double t0, double t1) { const double rho = (r2 - r1) / 2; return (t1 - t0) * (r2 * r2 - r1 * r1) / 2 + PI * rho * rho; }
// a boss on a plate: the plate [-W, W] x [-Hb, 0], a disc of radius R round (0, c) on it, joined to the plate's top by
// two roundings of radius rho (their centres at (+-x0, rho), x0^2 = (R + rho)^2 - (c - rho)^2)
static Prof2 bossOnPlate(double W, double Hb, double R, double c, double rho) {
  const double x0 = std::sqrt((R + rho) * (R + rho) - (c - rho) * (c - rho)), tx = R * x0 / (R + rho), ty = c + R * (rho - c) / (R + rho);
  return Prof2{-W, -Hb, {line2(W, -Hb), line2(W, 0), line2(x0, 0), arc2(tx, ty, x0, rho, false), arc2(-tx, ty, 0, c, true), arc2(-x0, 0, -x0, rho, false), line2(-W, 0), line2(-W, -Hb)}};
}
// a placement no number of which is simple: turned by `ang` round the axis (ax, ay, az), enlarged, moved
static Move turnOf(double ax, double ay, double az, double ang, double s, const P3& t) {
  Move M; const double l = std::sqrt(ax * ax + ay * ay + az * az), x = ax / l, y = ay / l, z = az / l, c = std::cos(ang), k = 1 - c, sn = std::sin(ang);
  const double r[3][3] = {{c + x * x * k, x * y * k - z * sn, x * z * k + y * sn}, {y * x * k + z * sn, c + y * y * k, y * z * k - x * sn}, {z * x * k - y * sn, z * y * k + x * sn, c + z * z * k}};
  for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) M.R[i][j] = r[i][j]; M.s = s; M.t = t; return M;
}
struct RingTally { int cut = 0, refused = 0; double worstSum = 0, worstRef = 0; };
// the solid read from `text` against the outline: the volume, and `cuts` random planes through the box against the slices
static bool ringSolid(const char* name, const std::string& text, const Prof2& p, double H, const Move& M, size_t tangent, std::mt19937& rng, int cuts, RingTally& tally, bool print = true) {
  const double t0 = now(); const Read r = readText(text); CHECK(r.ok); if (!r.ok) { std::printf("  %s: NOT READ: %s\n", name, r.why.c_str()); return false; }
  const double A = profArea(p), V = M.s * M.s * M.s * A * H, v = vol(r.T); const TbCounts c = tbCounts(r.T);
  CHECK(near(v, V, 1e-9)); CHECK(twins(r.T) == tangent); CHECK(c.faces == p.s.size() + 2);
  const Poly2 poly = profPoly(p); double lo[2] = {1e300, 1e300}, hi[2] = {-1e300, -1e300}; for (const auto& x : poly) for (int k = 0; k < 2; ++k) { lo[k] = std::min(lo[k], x[(size_t)k]); hi[k] = std::max(hi[k], x[(size_t)k]); }
  std::uniform_real_distribution<double> U(0.0, 1.0); int done = 0, refused = 0; double worstSum = 0, worstRef = 0;
  for (int k = 0; k < cuts; ++k) {
    // a plane of the solid before the move, through a point of its box, as multiples of 1/16 (so that it is the same plane for the reader and the referee); moved: its numbers are what they are
    P3 n0{std::floor(U(rng) * 33 - 16) / 16, std::floor(U(rng) * 33 - 16) / 16, std::floor(U(rng) * 33 - 16) / 16}; if (lenP(n0) < 0.1) n0 = P3{1, 0, 0};
    const P3 at{lo[0] + (hi[0] - lo[0]) * (0.2 + 0.6 * U(rng)), lo[1] + (hi[1] - lo[1]) * (0.2 + 0.6 * U(rng)), H * (0.2 + 0.6 * U(rng))}; const double d0 = dotP(n0, at);
    // n0 . x < d0 before the move is n . y < d after it, with n = R n0 and d = s d0 + n . t
    const P3 n = M.dir(n0); const double d = M.s * d0 + dotP(n, M.t);
    std::array<TbSolid, 2> pc; try { pc = tbCut(r.T, V3(Q::fromDouble(n[0]), Q::fromDouble(n[1]), Q::fromDouble(n[2])), Q::fromDouble(d)); } catch (const BoolError& e) { if (std::string(e.stage) == "internal") { ++g_checks; ++g_fail; std::printf("  FAIL %s: a cut threw (internal): %s\n", name, e.what()); } ++refused; continue; }
    const double a = vol(pc[0]), b = vol(pc[1]), ref = M.s * M.s * M.s * slicesBelow([&](double) { return poly; }, 0, H, n0, d0); ++done;
    worstSum = std::max(worstSum, std::fabs(a + b - v) / V); worstRef = std::max(worstRef, std::fabs(a - ref) / V);
    CHECK(near(a + b, v, 1e-9)); CHECK(std::fabs(a - ref) <= 2e-6 * V);
    if (!(std::fabs(a - ref) <= 2e-6 * V)) std::printf("  %s: below the plane %.12g, the slices %.12g\n", name, a, ref); }
  tally.cut += done; tally.refused += refused; tally.worstSum = std::max(tally.worstSum, worstSum); tally.worstRef = std::max(tally.worstRef, worstRef);
  if (print) std::printf("  %s: %zu faces, %zu tangent edges; volume %.12g, expected %.12g; %d planes cut, %d refused, worst sum %.2g, worst against the slices %.2g of the volume  (%.1f s)\n", name, c.faces, twins(r.T), v, V, done, refused, worstSum, worstRef, now() - t0);
  return true;
}

static void testRing() {
  std::printf("[rings of surfaces that touch: one direction across two axes, the numbers left to the equations]\n"); std::mt19937 rng(20261210);
#ifndef GEONEL_RING_OLD_READER  // (defined to build this test against the reader of before, which has no freeByPivoting: (1)-(3) then show what it refused)
  // (0) the choice itself: one row with a coefficient that is a difference of roundings - the number with it is not left to the equations
  { stt_detail::Lin L; const int r6 = L.var(), r7 = L.var(), r11 = L.var(); stt_detail::Lin::Row row; const Q a = Q::fromDouble(0.39215686274509803), b = a + q(1, 1000000000000LL);
    row.c[r6] = q(1) + a; row.c[r7] = q(0) - (q(1) + b); row.c[r11] = a - b; CHECK(L.add(row));
    const std::vector<char> pv = stt_detail::freeByPivoting(L, std::vector<double>(3, 1.0)); CHECK(pv.size() == 3 && pv[(size_t)r11] == 0 && pv[(size_t)r6] + pv[(size_t)r7] == 1);
    // (two rows of rank one in doubles: one pivot; a system without rows: none)
    stt_detail::Lin L2; const int x = L2.var(), y = L2.var(); stt_detail::Lin::Row r1; r1.c[x] = q(1); r1.c[y] = q(2); CHECK(L2.add(r1)); stt_detail::Lin::Row r2; r2.c[x] = q(2); r2.c[y] = q(4); r2.rhs = q(0); CHECK(L2.add(r2));
    const std::vector<char> p2 = stt_detail::freeByPivoting(L2, std::vector<double>(2, 1.0)); CHECK(p2[0] + p2[1] == 1);
    stt_detail::Lin L3; L3.var(); CHECK(stt_detail::freeByPivoting(L3, std::vector<double>(1, 1.0))[0] == 0);
    // (the weight: of two equal coefficients the number with the larger weight is left to the equations)
    stt_detail::Lin L4; const int u = L4.var(), w = L4.var(); stt_detail::Lin::Row r4; r4.c[u] = q(1); r4.c[w] = q(1); CHECK(L4.add(r4)); const std::vector<char> p4 = stt_detail::freeByPivoting(L4, {0.25, 1.0}); CHECK(p4[(size_t)u] == 0 && p4[(size_t)w] == 1); }
#endif
  const Move T1 = turnOf(1, 2, 3, 0.7, 0.0254, P3{0.3, -0.2, 0.1}), T2 = turnOf(-2, 1, 5, 2.1, 1, P3{10, 20, -5}), T3 = turnOf(3, -1, 1, 1.234, 17.3, P3{-100, 3, 50});
  RingTally t;
  // (1) known answers
  { const Prof2 p = arcSlot(3, 4, 0.3, 1.9); CHECK(near(profArea(p), arcSlotArea(3, 4, 0.3, 1.9), 1e-12));  // (Green's formula against the sector's own)
    ringSolid("curved long hole's shape, as its outline lies", prismFile(p, 1.5), p, 1.5, Move(), 4, rng, 6, t);
    ringSolid("curved long hole's shape, turned (inches written in metres)", prismFile(p, 1.5, T1), p, 1.5, T1, 4, rng, 6, t);
    ringSolid("curved long hole's shape, turned another way", prismFile(p, 1.5, T2), p, 1.5, T2, 4, rng, 6, t); }
  { const Prof2 p = arcSlot(65.0875, 74.6125, -0.2, 0.9);  // (the numbers of the part this was found on: a slot 9.525 wide round a circle of radius 69.85)
    ringSolid("curved long hole's shape, wide and thin", prismFile(p, 6.35, T3), p, 6.35, T3, 4, rng, 4, t); }
  { const Prof2 p = bossOnPlate(6, 1, 2, 1.5, 0.5);
    ringSolid("boss on a plate, two roundings at its foot, as its outline lies", prismFile(p, 2), p, 2, Move(), 4, rng, 6, t);
    ringSolid("boss on a plate, turned (inches written in metres)", prismFile(p, 2, T1), p, 2, T1, 4, rng, 6, t);
    ringSolid("boss on a plate, turned another way", prismFile(p, 2, T3), p, 2, T3, 4, rng, 6, t);
    // (the boss's cylinder the last surface of the file: its radius is the last number of the ring plate - rounding - boss - rounding - plate)
    ringSolid("boss on a plate, the boss the last surface of the file, turned", prismFile(p, 2, T1, -1, 0, 4), p, 2, T1, 4, rng, 4, t);
    ringSolid("boss on a plate, the boss the last surface of the file, turned another way", prismFile(p, 2, T2, -1, 0, 4), p, 2, T2, 4, rng, 4, t); }
  CHECK(t.cut >= 20); std::printf("  known answers: %d planes cut, %d refused; worst sum %.2g, worst against the slices %.2g of the volume\n", t.cut, t.refused, t.worstSum, t.worstRef);
  // (2) degenerate placements
  { const Prof2 half = arcSlot(1, 2, 0, PI);  // (half a ring: the axes of the two ends and the middle axis in one plane)
    RingTally d; ringSolid("half a ring with rounded ends (the three axes in one plane)", prismFile(half, 1, T2), half, 1, T2, 4, rng, 4, d);
    const Prof2 nearly = arcSlot(1, 2, 0.1, 0.1 + 2 * PI - 1.1);  // (the gap is 1.1 of an angle between the ends' axes; each end reaches asin(0.5 / 1.5) = 0.34 into it)
    ringSolid("ring nearly closed (its two rounded ends 0.42 of an angle apart)", prismFile(nearly, 1, T1), nearly, 1, T1, 4, rng, 4, d);
    const Prof2 thin = bossOnPlate(6, 1, 2, 0.5, 0.5);  // (the centre of the disc at the height of the roundings' centres: the three axes in one plane, the tangent lines of the disc at its sides)
    ringSolid("boss whose centre is as high as the centres of its roundings", prismFile(thin, 2, T2), thin, 2, T2, 4, rng, 4, d);
    // a file whose surfaces do not touch: one end of the slot / one rounding of the boss written with a radius off by 1e-3 of the size - refused, by either choice
    const Prof2 p = arcSlot(3, 4, 0.3, 1.9); Read r = readText(prismFile(p, 1.5, T1, 1, 0.01)); CHECK(!r.ok); std::printf("  curved long hole, one end's cylinder 0.01 too large: %s\n", r.ok ? "READ" : r.why.c_str());
    const Prof2 b = bossOnPlate(6, 1, 2, 1.5, 0.5); r = readText(prismFile(b, 2, T1, 3, 0.01)); CHECK(!r.ok); std::printf("  boss on a plate, one rounding's cylinder 0.01 too large: %s\n", r.ok ? "READ" : r.why.c_str());
    r = readText(prismFile(b, 2, T1, 4, -0.02)); CHECK(!r.ok); std::printf("  boss on a plate, the boss's cylinder 0.02 too small: %s\n", r.ok ? "READ" : r.why.c_str());
    // off by less than the tolerance (1e-5 of the size): read, the surfaces moved onto each other
    r = readText(prismFile(p, 1.5, T2, 1, 2e-6)); CHECK(r.ok); if (r.ok) { CHECK(near(vol(r.T), profArea(p) * 1.5, 1e-4)); CHECK(twins(r.T) == 4); } else std::printf("  curved long hole, one end's cylinder 2e-6 too large: NOT READ: %s\n", r.why.c_str());
    // (the boss's own cylinder off by as little: the roundings would have to follow it, and the vertices of the file then lie 2e-6 off the curves - read or refused, but not read wrongly)
    r = readText(prismFile(b, 2, T2, 4, 2e-6)); CHECK(!r.ok || (near(vol(r.T), profArea(b) * 2, 1e-4) && twins(r.T) == 4)); std::printf("  boss on a plate, the boss's cylinder 2e-6 too large: %s\n", r.ok ? "read" : r.why.c_str()); }
  // (3) random shapes in random placements, against Green's formula and the slices
  { std::uniform_real_distribution<double> U(0.0, 1.0); RingTally rt; int read = 0; const int N = 10; const double t0 = now();
    for (int k = 0; k < N; ++k) { const Move M = turnOf(U(rng) - 0.5, U(rng) - 0.5, U(rng) + 0.1, 6 * U(rng), std::exp(8 * U(rng) - 5), P3{20 * U(rng) - 10, 20 * U(rng) - 10, 20 * U(rng) - 10}); const double H = 0.5 + 2 * U(rng); char name[64];
      if (k % 2 == 0) { const double r1 = 1 + 4 * U(rng), r2 = r1 + 0.2 + 2 * U(rng), a0 = 6 * U(rng), a1 = a0 + 0.3 + 3 * U(rng); const Prof2 p = arcSlot(r1, r2, a0, a1); std::snprintf(name, sizeof name, "random curved long hole %d", k / 2);
        if (ringSolid(name, prismFile(p, H, M), p, H, M, 4, rng, 3, rt, false)) ++read; }
      else { const double R = 1 + 2 * U(rng), rho = 0.2 + U(rng), c = rho + (R - rho) * (0.1 + 0.8 * U(rng)), x0 = std::sqrt((R + rho) * (R + rho) - (c - rho) * (c - rho)), W = x0 + 0.5 + 2 * U(rng); const Prof2 p = bossOnPlate(W, 0.5 + U(rng), R, c, rho); std::snprintf(name, sizeof name, "random boss on a plate %d", k / 2);
        if (ringSolid(name, prismFile(p, H, M, -1, 0, 4), p, H, M, 4, rng, 3, rt, false)) ++read; } }
    CHECK(read == N); CHECK(rt.cut >= N);
    std::printf("  random: %d of %d read; %d planes cut, %d refused; worst sum %.2g, worst against the slices %.2g of the volume  (%.1f s)\n", read, N, rt.cut, rt.refused, rt.worstSum, rt.worstRef, now() - t0); }
}

// ---- a ball in a cone (2026-12-10): a sphere that touches a cone round the cone's axis - the rounded tip of a cone, a
// ball-nosed tool. The centre of the sphere lies on the axis; in the half plane through the axis the cone's line lies at
// the sphere's radius from the centre. Solids of revolution from their outlines (outlineFile, above): known volumes by the
// closed formulas of a frustum and a cap, the cuts against the slices of the outline (outlineBelow - not the kernel).
// phi: the angle of the cone's normal above the plane across the axis (the tangent circle has the radius rs cos phi).
// up: the ball on top, its centre at the height zc, the cone widening down to z = 0; down: the ball at the bottom (its
// lowest point at z = 0), the cone widening up to the height rs + zc.
static Outline ballNose(double phi, double rs, double zc, bool down) {
  const double c = std::cos(phi), s = std::sin(phi), tr = rs * c;
  if (!down) { const double tz = zc + rs * s; return Outline{0, 0, {lineTo(tr + tz * s / c, 0), lineTo(tr, tz), arcTo(0, zc + rs, 0, zc, true), lineTo(0, 0)}}; }
  const double tz = rs - rs * s, top = rs + zc; return Outline{0, 0, {arcTo(tr, tz, 0, rs, true), lineTo(tr + (top - tz) * s / c, top), lineTo(0, top), lineTo(0, 0)}};
}
static double ballNoseVolume(double phi, double rs, double zc) {  // (the same for both: one is the other upside down)
  const double c = std::cos(phi), s = std::sin(phi), tr = rs * c, tz = zc + rs * s, r0 = tr + tz * s / c, cap = rs - rs * s;
  return PI * tz * (r0 * r0 + r0 * tr + tr * tr) / 3 + PI * cap * cap * (3 * rs - cap) / 3;
}
static void testBallCone() {
  std::printf("[a ball in a cone: a sphere that touches a cone round its axis]\n"); std::mt19937 rng(20261211);
  const double phi345 = std::asin(0.6);
  // (1) known answers
  { const Outline o = ballNose(phi345, 1, 2, false); const double V = outlineVolume(o); CHECK(near(V, ballNoseVolume(phi345, 1, 2), 1e-12));
    // (below z = 1.3: the frustum from the radius 2.75 to 2.75 - 1.3 x 3/4 = 1.775)
    handSolid("cone with a rounded tip (plane - cone - ball on the axis)", outlineFile(o), V, 1, {{P3{1, 0, 0}, 0, V / 2}, {P3{0, 0, 1}, 1.3, PI * 1.3 * (2.75 * 2.75 + 2.75 * 1.775 + 1.775 * 1.775) / 3}, {P3{0, 0, 1}, 2.8, -1}, {P3{1, 2, 3}, 6, -1}, {P3{3, 0, 4}, 9.5, -1}}, &o); }
  { const Outline o = ballNose(phi345, 1, 2, true); const double V = outlineVolume(o); CHECK(near(V, ballNoseVolume(phi345, 1, 2), 1e-12));
    handSolid("ball-nosed cone, the ball at the bottom (the cone the other way up)", outlineFile(o), V, 1, {{P3{0, 1, 0}, 0, V / 2}, {P3{0, 0, 1}, 0.2, PI * 0.04 * (3 - 0.2) / 3}, {P3{0, 0, 1}, 1.7, -1}, {P3{1, 2, 3}, 4, -1}, {P3{2, -1, 2}, 3, -1}}, &o); }
  // (2) degenerate shapes, and files that do not touch
  { const Outline flat = ballNose(0.08, 1, 2, false);  // (nearly a cylinder: the tangent circle nearly the ball's equator)
    handSolid("nearly a cylinder with half a ball on it", outlineFile(flat), outlineVolume(flat), 1, {{P3{1, 0, 0}, 0, outlineVolume(flat) / 2}, {P3{0, 0, 1}, 2.5, -1}, {P3{1, 1, 2}, 5, -1}}, &flat);  // (a plane across the axis below the ball, z = 1, is refused by the cut - "the surfaces touch, or the curve has a singular point": not the reading; seen 2026-12-10, not looked into)
    const Outline steep = ballNose(1.35, 1, 0.3, true);  // (nearly flat: a wide dish with a small ball's cap in its middle)
    handSolid("wide dish with a ball's cap in its middle", outlineFile(steep), outlineVolume(steep), 1, {{P3{0, 0, 1}, 0.5, -1}, {P3{1, 0, 0}, 0.3, -1}, {P3{1, 1, 4}, 4, -1}}, &steep);
    const Outline o = ballNose(phi345, 1, 2, false); const double V = outlineVolume(o);
    auto healed = [&](const char* name, const std::string& text) { const Read r = readText(text); CHECK(r.ok); if (!r.ok) { std::printf("  %s: NOT READ: %s\n", name, r.why.c_str()); return; } std::printf("  %s: read, volume off by %.2g\n", name, vol(r.T) - V); CHECK(near(vol(r.T), V, 1e-5)); CHECK(twins(r.T) == 1); };
    auto refused = [&](const char* name, const std::string& text) { const Read r = readText(text); std::printf("  %s: %s\n", name, r.ok ? "READ" : r.why.c_str()); CHECK(!r.ok); CHECK(r.why.find("THROWN") == std::string::npos); };
    healed("rounded tip: the ball's radius off by 2e-7", outlineFile(o, 2e-7, 2)); healed("rounded tip: the cone's radius off by 3e-7", outlineFile(o, 3e-7, 1)); healed("rounded tip: the cone's angle off by 1e-8", outlineFile(o, 0, 1, 1e-8));
    refused("rounded tip: the ball's radius off by 1e-3", outlineFile(o, 1e-3, 2)); refused("rounded tip: the cone's radius off by 1e-3", outlineFile(o, 1e-3, 1)); refused("rounded tip: the cone's angle off by 1e-3", outlineFile(o, 0, 1, 1e-3)); }
  // (3) random shapes, random planes against the slices
  { std::uniform_real_distribution<double> U(0.0, 1.0); const int N = 8; int read = 0, cut = 0, refusedN = 0; double worst = 0, worstSum = 0; const double t0 = now();
    for (int k = 0; k < N; ++k) { const double phi = 0.15 + 1.1 * U(rng), rs = 0.5 + 2 * U(rng), zc = 0.5 + 3 * U(rng); const bool down = k % 2 == 1; const Outline o = ballNose(phi, rs, zc, down); const double V = outlineVolume(o);
      CHECK(near(V, ballNoseVolume(phi, rs, zc), 1e-12)); const Read r = readText(outlineFile(o)); CHECK(r.ok); if (!r.ok) { std::printf("  random ball in a cone %d (phi %.6f, rs %.6f, zc %.6f, %s): NOT READ: %s\n", k, phi, rs, zc, down ? "down" : "up", r.why.c_str()); continue; }
      ++read; const double v = vol(r.T); CHECK(near(v, V, 1e-9)); CHECK(twins(r.T) == 1); double rmax = 0, zmax = 0; for (const PieceAt& q : piecesOf(o)) { rmax = std::max(rmax, std::max(q.ra, q.rb)); zmax = std::max(zmax, std::max(q.za, q.zb)); }
      for (int j = 0; j < 3; ++j) { P3 n{std::floor(U(rng) * 17 - 8) / 8, std::floor(U(rng) * 17 - 8) / 8, std::floor(U(rng) * 17 - 8) / 8}; if (lenP(n) < 0.1) n = P3{0, 0, 1};
        const P3 at{rmax * (U(rng) - 0.5), rmax * (U(rng) - 0.5), zmax * (0.2 + 0.6 * U(rng))}; const double d = std::floor(dotP(n, at) * 64) / 64;
        std::array<TbSolid, 2> pc; try { pc = tbCut(r.T, V3(Q::fromDouble(n[0]), Q::fromDouble(n[1]), Q::fromDouble(n[2])), Q::fromDouble(d)); } catch (const BoolError& e) { if (std::string(e.stage) == "internal") { ++g_checks; ++g_fail; std::printf("  FAIL: a cut of a random ball in a cone threw (internal): %s\n", e.what()); } ++refusedN; continue; }
        const double a = vol(pc[0]), b = vol(pc[1]), ref = outlineBelow(o, n, d); ++cut; worstSum = std::max(worstSum, std::fabs(a + b - v) / V); worst = std::max(worst, std::fabs(a - ref) / V);
        CHECK(near(a + b, v, 1e-9)); CHECK(std::fabs(a - ref) <= 2e-6 * V); if (!(std::fabs(a - ref) <= 2e-6 * V)) std::printf("  random ball in a cone %d: below the plane %.12g, the slices %.12g\n", k, a, ref); } }
    CHECK(read == N); CHECK(cut >= N);
    std::printf("  random: %d of %d read; %d planes cut, %d refused; worst sum %.2g, worst against the slices %.2g of the volume  (%.1f s)\n", read, N, cut, refusedN, worstSum, worst, now() - t0); }
}

// ---- the way in (tb_any.hpp, 2026-12-10): a solid that the first reader (tbSolidOfBrep) refuses for the points of an
// edge - "not on the surfaces of its two faces", "no branch ... lies along its points" - goes on to the second
// (ttSolidOfBrep), whose second reading takes the points of spline edges as hints within 16 tolerances. Until then only a
// refusal that said "tangent edge" went on, and a solid whose file writes an edge as a spline a few tolerances off its
// surfaces was refused by tbSolidOfBrepAny although ttSolidOfBrep reads it. The solids are those of
// tests_tb_tangent_hint.inc (a cylinder under a slanted plane, the upper edge in cubic pieces); the volume in closed
// form, and the same solid from the file with the exact ellipse - read by the FIRST reader - as the referee of the cuts.
static bool anyRead(const std::string& text, TbSolid& T, TbReadInfo& info) {
  const std::vector<LooseBrep> bs = readStep(text); if (bs.size() != 1) { info.why = "the file holds not one solid"; return false; }
  try { return tbSolidOfBrepAny(bs[0], 1e-5, T, info); } catch (const BoolError& e) { info.why = std::string("THROWN (") + e.stage + "): " + e.what(); return false; }
}
static bool offPointsSaid(const std::string& why) { return why.find("a point of an edge is not on the surfaces of its two faces") != std::string::npos || why.find("no branch of the intersection of its two surfaces lies along its points") != std::string::npos; }
static void testAnyGate() {
  std::printf("[the way in: refused by the first reader for the points of an edge, read by the second]\n"); std::mt19937 rng(20261212);
  // (1) known answers
  struct Case { const char* name; Hint h; };
  for (const Case& c : {Case{"cylinder under a slanted plane, the upper edge in 4 cubic pieces", Hint{1, 2, 0.5, false, 1, 0, false, 0}}, Case{"half a cylinder, the upper edge in 2 cubic pieces", Hint{1, 2, 0.5, true, 1, 0, false, 0}}, Case{"the same, the inner control points pushed out (about 12 tolerances)", Hint{1, 2, 0.5, true, 1, 3e-4, false, 0}}}) {
    TbSolid T; TbReadInfo info; const bool ok = anyRead(hintFile(c.h), T, info); CHECK(ok);
    std::printf("  %s (%.1f tolerances off): %s", c.name, hintOff(c.h) / hintTol(c.h), ok ? "read" : "NOT READ"); if (ok) std::printf(" by \"%s\", volume %.12f, expected %.12f\n", info.via.c_str(), vol(T), hintVolume(c.h)); else std::printf(": %s | %s\n", info.why.substr(0, 200).c_str(), info.whyTangent.substr(0, 200).c_str());
    if (ok) { CHECK(info.via == "tangent"); CHECK(offPointsSaid(info.why)); CHECK(near(vol(T), hintVolume(c.h), 1e-9)); } }
  // (2) what stays as it was: a file within the tolerance is read by the first reader; a spline far off, a vertex off are refused by both
  { TbSolid T; TbReadInfo info; const Hint exact{1, 2, 0.5, true, 1, 0, true, 0}; const bool ok = anyRead(hintFile(exact), T, info); CHECK(ok); if (ok) { CHECK(info.via == "tb"); CHECK(info.whyTangent.empty()); CHECK(near(vol(T), hintVolume(exact), 1e-9)); } else std::printf("  the exact ellipse: NOT READ: %s\n", info.why.substr(0, 300).c_str()); }
  for (const Case& c : {Case{"half a cylinder, the spline pushed far out", Hint{1, 2, 0.5, true, 1, 2e-3, false, 0}}, Case{"the whole cylinder, the spline pushed far in", Hint{1, 2, 0.5, false, 1, -3e-3, false, 0}}, Case{"half a cylinder, a vertex of the upper edge 5 tolerances off", Hint{1, 2, 0.5, true, 1, 0, false, 5 * hintTol(Hint{1, 2, 0.5, true, 1, 0, false, 0})}}}) {
    TbSolid T; TbReadInfo info; const bool ok = anyRead(hintFile(c.h), T, info); CHECK(!ok); CHECK(info.why.find("THROWN") == std::string::npos); CHECK(info.via.empty());
    std::printf("  %s: %s | with tangent edges: %s\n", c.name, ok ? "READ" : info.why.substr(0, 150).c_str(), info.whyTangent.substr(0, 150).c_str());
    if (!ok && offPointsSaid(info.why)) CHECK(!info.whyTangent.empty()); }  // (the second reader was tried, and said why not)
  // (3) random solids: against the closed formula, and against the solid of the file with the exact ellipse as the first reader reads it
  { int read = 0, cuts = 0, refusedN = 0, byTangent = 0; double worst = 0, worstSum = 0; const int N = std::max(4, RANDOM_N / 2); const double t0 = now(); std::uniform_real_distribution<double> U(0.0, 1.0);
    for (int it = 0; it < N; ++it) { const bool half = rng() % 2 != 0; const double r = (double)(2 + rng() % 7) / 4, s = (double)((int)(rng() % 9) - 4) / 8, H = r * std::fabs(s) + (double)(2 + rng() % 9) / 4, push = (double)(rng() % 5) * 5e-5;
      const Hint h{r, H, s, half, 1, push, false, 0}; Hint he = h; he.exact = true; he.push = 0;
      TbSolid T, E; TbReadInfo info, infoE; const bool ok = anyRead(hintFile(h), T, info), okE = anyRead(hintFile(he), E, infoE); CHECK(ok); CHECK(okE);
      if (!ok || !okE) { std::printf("  random %d (%s, r = %g, top z = %g + %g x, pushed by %g): NOT READ: %s | %s || the exact file: %s\n", it, half ? "half" : "whole", r, H, s, push, info.why.substr(0, 150).c_str(), info.whyTangent.substr(0, 150).c_str(), okE ? "read" : infoE.why.substr(0, 150).c_str()); continue; }
      ++read; if (info.via == "tangent") ++byTangent; CHECK(infoE.via == "tb"); const double v = vol(T); CHECK(near(v, hintVolume(h), 1e-9)); CHECK(near(v, vol(E), 1e-9));
      for (int j = 0; j < 2; ++j) { const V3 n(q((long long)(rng() % 9) - 4, 4), q((long long)(rng() % 9) - 4, 4), q(1 + (long long)(rng() % 4), 4)); const Q d = n[2] * Q::fromDouble(std::floor(H * (0.2 + 0.5 * U(rng)) * 16) / 16);
        std::array<TbSolid, 2> a, b; try { a = tbCut(T, n, d); b = tbCut(E, n, d); } catch (const BoolError& e) { if (std::string(e.stage) == "internal") { ++g_checks; ++g_fail; std::printf("  FAIL: a cut threw (internal): %s\n", e.what()); } ++refusedN; continue; }
        ++cuts; worstSum = std::max(worstSum, std::fabs(vol(a[0]) + vol(a[1]) - v)); worst = std::max(worst, std::fabs(vol(a[0]) - vol(b[0]))); CHECK(near(vol(a[0]) + vol(a[1]), v, 1e-9)); CHECK(near(vol(a[0]), vol(b[0]), 1e-9)); } }
    CHECK(read == N); CHECK(byTangent >= 1); CHECK(cuts >= N / 2);
    std::printf("  random: %d of %d read (%d by the second reader); %d planes cut, %d refused; worst sum %.2g, worst against the solid of the exact file %.2g  (%.1f s)\n", read, N, byTangent, cuts, refusedN, worstSum, worst, now() - t0); }
}
