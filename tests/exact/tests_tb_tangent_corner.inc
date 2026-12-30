// tests_tb_tangent_corner.inc — part of tests_tb_tangent.cpp (2026-12-08, the third round):
//   (1) the points where a circle touches a line (TbSpec::kiss) read from a file: the rim of a countersink, or the foot
//       of a boss, that touches the sides of the block it is in. The reader finds them, puts the surfaces so that
//       they touch exactly, and ttProve proves from the equations that the three surfaces have no other common point.
//   (2) vertices of four or more surfaces (TbCorner) in solids read by ttSolidOfBrep: the planes that touch nothing
//       are put through the corner's one point; the planes that touch a neighbour stay.
// Each with known solutions, degenerate arrangements (the rim a hair short of the side, or beyond it; a fourth plane
// that misses the corner by a rounding, or by more) and a referee that is not the kernel (slices across the axis;
// ops.hpp's exact solids and their cut by a Boolean).

// ---- (1) a prism over a regular polygon of N sides (the sides at the distance a from the axis, the side i across the
// angle turn + 2 pi i / N; from z = 0 to c) with
//   sink: a countersunk hole - a cone from the radius a + rimOff in the top down to the radius b at z = c - h, a
//         cylinder of radius b below. The rim touches every side in one point of the top.
//   boss (h < 0 is not used; boss = true): a round boss on the top - from the radius a + rimOff at z = c to the radius
//         b at z = c + h (b = a: a cylinder; else a cone). Its foot touches every side in one point.
// The top of the prism is left as N faces (the corners between the circle and two sides).
static std::string touchingPrismFile(int N, double a, double c, double h, double b, bool boss, double rimOff = 0, double turn = 0) {
  Sf F; const double R = a / std::cos(PI / N), ar = a + rimOff;
  auto ang = [&](int i) { return turn + 2 * PI * i / N; };
  auto K = [&](int i, double z) { return P3{a * std::cos(ang(i)), a * std::sin(ang(i)), z}; };
  auto C = [&](int i, double z) { return P3{R * std::cos(ang(i) + PI / N), R * std::sin(ang(i) + PI / N), z}; };
  std::vector<int> vb((size_t)N), vt((size_t)N), vk((size_t)N), bot((size_t)N), up((size_t)N), topA((size_t)N), topB((size_t)N), arc((size_t)N);
  for (int i = 0; i < N; ++i) { vb[(size_t)i] = F.vertex(C(i, 0)); vt[(size_t)i] = F.vertex(C(i, c)); vk[(size_t)i] = F.vertex(K(i, c)); }
  const P3 Z{0, 0, 1}, X{1, 0, 0};
  for (int i = 0; i < N; ++i) { const int j = (i + N - 1) % N;
    bot[(size_t)i] = F.edge(vb[(size_t)j], vb[(size_t)i], F.line(C(j, 0), C(i, 0)));
    up[(size_t)i] = F.edge(vb[(size_t)i], vt[(size_t)i], F.line(C(i, 0), C(i, c)));
    topB[(size_t)i] = F.edge(vt[(size_t)j], vk[(size_t)i], F.line(C(j, c), K(i, c)));
    topA[(size_t)i] = F.edge(vk[(size_t)i], vt[(size_t)i], F.line(K(i, c), C(i, c)));
    arc[(size_t)i] = F.edge(vk[(size_t)i], vk[(size_t)((i + 1) % N)], F.circle(P3{0, 0, c}, Z, X, ar)); }
  std::vector<int> faces;
  { Sf::Loop outer; outer.push_back({bot[0], false}); for (int i = N - 1; i >= 1; --i) outer.push_back({bot[(size_t)i], false});
    std::vector<Sf::Loop> loops{outer};
    if (!boss) { const int vl = F.vertex(P3{b, 0, 0}), low = F.edge(vl, vl, F.circle(P3{0, 0, 0}, Z, X, b)); loops.push_back({{low, true}});
      const int vm = F.vertex(P3{b, 0, c - h}), mid = F.edge(vm, vm, F.circle(P3{0, 0, c - h}, Z, X, b));
      Sf::Loop rim; for (int i = 0; i < N; ++i) rim.push_back({arc[(size_t)i], true});
      faces.push_back(F.face(F.cone(P3{0, 0, c - h}, Z, b, std::atan((ar - b) / h)), false, {rim, {{mid, false}}}));
      faces.push_back(F.face(F.cylinder(P3{0, 0, 0}, Z, b), false, {{{mid, true}}, {{low, false}}})); }
    else { const int vm = F.vertex(P3{b, 0, c + h}), topc = F.edge(vm, vm, F.circle(P3{0, 0, c + h}, Z, X, b));
      Sf::Loop foot; for (int i = 0; i < N; ++i) foot.push_back({arc[(size_t)i], true});
      const int side = b == ar ? F.cylinder(P3{0, 0, c}, Z, b) : F.cone(P3{0, 0, c + h}, P3{0, 0, -1}, b, std::atan((ar - b) / h));  // (the cone's axis downwards: the radius grows along it)
      faces.push_back(F.face(side, true, {foot, {{topc, false}}}));
      faces.push_back(F.face(F.plane(P3{0, 0, c + h}, Z), true, {{{topc, true}}})); }
    faces.push_back(F.face(F.plane(P3{0, 0, 0}, P3{0, 0, -1}), true, loops)); }
  const int top = F.plane(P3{0, 0, c}, Z);
  for (int i = 0; i < N; ++i) { const int j = (i + N - 1) % N;
    faces.push_back(F.face(F.plane(K(i, 0), P3{std::cos(ang(i)), std::sin(ang(i)), 0}), true, {{{bot[(size_t)i], true}, {up[(size_t)i], true}, {topA[(size_t)i], false}, {topB[(size_t)i], false}, {up[(size_t)j], false}}}));
    faces.push_back(F.face(top, true, {{{topA[(size_t)i], true}, {topB[(size_t)((i + 1) % N)], true}, {arc[(size_t)i], false}}})); }
  return F.solid(faces);
}
static double polygonArea(int N, double a) { return N * a * a * std::tan(PI / N); }
static double touchingPrismVolume(int N, double a, double c, double h, double b, bool boss) {
  const double frustum = PI * h * (a * a + a * b + b * b) / 3; return boss ? polygonArea(N, a) * c + frustum : polygonArea(N, a) * c - frustum - PI * b * b * (c - h); }
// the referee: the part with n . x < d - the prism by slices (a polygon clipped by a line), the round part (the plug of
// the hole, or the boss) by slices of discs cut by a line. Not the kernel.
static double touchingPrismBelow(int N, double a, double c, double h, double b, bool boss, double turn, const P3& n, double d) {
  const double R = a / std::cos(PI / N);
  auto poly = [&](double) { Poly2 P; for (int i = 0; i < N; ++i) { const double t = turn + 2 * PI * i / N + PI / N; P.push_back({R * std::cos(t), R * std::sin(t)}); } return P; };
  const double prism = slicesBelow(poly, 0, c, n, d);
  if (boss) { const Outline o{0, c, {lineTo(a, c), lineTo(b, c + h), lineTo(0, c + h), lineTo(0, c)}}; return prism + outlineBelow(o, n, d); }
  const Outline o{0, 0, {lineTo(b, 0), lineTo(b, c - h), lineTo(a, c), lineTo(0, c), lineTo(0, 0)}}; return prism - outlineBelow(o, n, d);
}
// ---- the second kind: a prism over a regular polygon of N sides (as above, from z = 0 to c) whose upper edges are cut
// off by a cone round the axis (a chamfered nut): the cone has the radius a at the top and grows by t per unit downwards.
// The top is one disc; its circle touches every side in the middle of the side's upper end - where the two halves of the
// side's hyperbola (the cone cut by a plane along its axis) meet. The cone is left as N faces, each between an arc of
// the circle and two halves of hyperbolas, down to the upright edge at z = c - (R - a) / t.
static std::string chamferedPrismFile(int N, double a, double c, double t, double turn = 0, double rimOff = 0) {
  Sf F; const double R = a / std::cos(PI / N), zc = c - (R - a) / t, ar = a + rimOff;
  auto ang = [&](int i) { return turn + 2 * PI * i / N; };
  auto K = [&](int i, double z) { return P3{a * std::cos(ang(i)), a * std::sin(ang(i)), z}; };
  auto C = [&](int i, double z) { return P3{R * std::cos(ang(i) + PI / N), R * std::sin(ang(i) + PI / N), z}; };
  std::vector<int> vb((size_t)N), vp((size_t)N), vk((size_t)N), bot((size_t)N), up((size_t)N), hypA((size_t)N), hypB((size_t)N), arc((size_t)N);
  for (int i = 0; i < N; ++i) { vb[(size_t)i] = F.vertex(C(i, 0)); vp[(size_t)i] = F.vertex(C(i, zc)); vk[(size_t)i] = F.vertex(K(i, c)); }
  const P3 Z{0, 0, 1}, X{1, 0, 0};
  for (int i = 0; i < N; ++i) { const int j = (i + N - 1) % N; const P3 n{std::cos(ang(i)), std::sin(ang(i)), 0};
    // (the two halves of the hyperbola of the side i, each one rational arc of degree 2 - exactly on the cone and the side: in the side's
    //  coordinates (s along it, z) the curve is W^2 - s^2 = a^2 with W = ar + (c - z) t. From the corner at s = sg sP to the curve's vertex
    //  at s = 0; the middle control point is where the two tangents meet, its weight puts the arc's middle on the curve)
    auto half = [&](int sg, bool fromCorner) { const double sP = sg * a * std::tan(PI / N), zV = c + (ar - a) / t, zP = c + (ar - R) / t, sT = sP + (zP - zV) / sP * R * t;
      auto at3 = [&](double sx, double z) { return P3{a * n[0] - sx * n[1], a * n[1] + sx * n[0], z}; };
      auto f = [&](double la) { const double sx = sP / 2 + la * (sT - sP / 2), z = (zP + zV) / 2 + la * (zV - (zP + zV) / 2), W = ar + (c - z) * t; return W * W - sx * sx - a * a; };
      double lo = 0, hi = 1; const bool up = f(0) < 0; for (int it = 0; it < 200; ++it) { const double m = (lo + hi) / 2; if ((f(m) < 0) == up) lo = m; else hi = m; }
      const double w = lo / (1 - lo); const int p0 = F.pt(at3(sP, zP)), p1 = F.pt(at3(sT, zV)), p2 = F.pt(at3(0, zV));
      const std::string pts = fromCorner ? F.ref(p0) + "," + F.ref(p1) + "," + F.ref(p2) : F.ref(p2) + "," + F.ref(p1) + "," + F.ref(p0);
      return F.add("(BOUNDED_CURVE() B_SPLINE_CURVE(2,(" + pts + "),.UNSPECIFIED.,.F.,.F.) B_SPLINE_CURVE_WITH_KNOTS((3,3),(0.,1.),.UNSPECIFIED.) CURVE() GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE((1.," + num(w) + ",1.)) REPRESENTATION_ITEM(''))"); };
    bot[(size_t)i] = F.edge(vb[(size_t)j], vb[(size_t)i], F.line(C(j, 0), C(i, 0)));
    up[(size_t)i] = F.edge(vb[(size_t)i], vp[(size_t)i], F.line(C(i, 0), C(i, zc)));
    hypB[(size_t)i] = F.edge(vp[(size_t)j], vk[(size_t)i], half(-1, true)); hypA[(size_t)i] = F.edge(vk[(size_t)i], vp[(size_t)i], half(1, false));
    arc[(size_t)i] = F.edge(vk[(size_t)i], vk[(size_t)((i + 1) % N)], F.circle(P3{0, 0, c}, Z, X, ar)); }
  std::vector<int> faces;
  { Sf::Loop outer; outer.push_back({bot[0], false}); for (int i = N - 1; i >= 1; --i) outer.push_back({bot[(size_t)i], false}); faces.push_back(F.face(F.plane(P3{0, 0, 0}, P3{0, 0, -1}), true, {outer})); }
  { Sf::Loop rim; for (int i = 0; i < N; ++i) rim.push_back({arc[(size_t)i], true}); faces.push_back(F.face(F.plane(P3{0, 0, c}, Z), true, {rim})); }
  const int cone = F.cone(P3{0, 0, c}, P3{0, 0, -1}, ar, std::atan(t));
  for (int i = 0; i < N; ++i) { const int j = (i + N - 1) % N, k = (i + 1) % N;
    faces.push_back(F.face(F.plane(K(i, 0), P3{std::cos(ang(i)), std::sin(ang(i)), 0}), true, {{{bot[(size_t)i], true}, {up[(size_t)i], true}, {hypA[(size_t)i], false}, {hypB[(size_t)i], false}, {up[(size_t)j], false}}}));
    faces.push_back(F.face(cone, true, {{{hypA[(size_t)i], true}, {hypB[(size_t)k], true}, {arc[(size_t)i], false}}})); }
  return F.solid(faces);
}
// the outline at the height z (counter-clockwise): the polygon, cut by the circle of the cone above z = c - (R - a) / t
static Poly2 chamferedPrismAt(int N, double a, double c, double t, double turn, double z) {
  const double R = a / std::cos(PI / N), rho = a + (c - z) * t; Poly2 P;
  if (rho >= R) { for (int i = 0; i < N; ++i) { const double th = turn + 2 * PI * i / N + PI / N; P.push_back({R * std::cos(th), R * std::sin(th)}); } return P; }
  const double de = rho > a ? std::acos(a / rho) : 0;
  for (int i = 0; i < N; ++i) { const double th = turn + 2 * PI * i / N; P.push_back({rho * std::cos(th - de), rho * std::sin(th - de)}); arcPts(P, 0, 0, rho, th + de, th + 2 * PI / N - de, 600); }
  return P;
}
// (in closed form but for one integral: the area cut off at the radius rho is N (a^2 tan(pi/N) - a sqrt(rho^2 - a^2) - rho^2 (pi/N - acos(a/rho)));
//  with rho = a + s^2 the integrand is smooth - Simpson's rule)
static double chamferedPrismVolume(int N, double a, double c, double t) {
  const double R = a / std::cos(PI / N), S = std::sqrt(R - a); const int M = 4000; double sum = 0;
  auto f = [&](double s) { const double rho = a + s * s, cut = N * (a * a * std::tan(PI / N) - a * s * std::sqrt(2 * a + s * s) - rho * rho * (PI / N - std::acos(std::min(1.0, a / rho)))); return cut * 2 * s / t; };
  for (int k = 0; k <= M; ++k) sum += f(S * k / M) * (k == 0 || k == M ? 1 : k % 2 ? 4 : 2);
  return polygonArea(N, a) * c - sum * S / M / 3;
}
static double chamferedPrismBelow(int N, double a, double c, double t, double turn, const P3& n, double d) {
  const double zc = c - (a / std::cos(PI / N) - a) / t; auto at = [=](double z) { return chamferedPrismAt(N, a, c, t, turn, z); };
  return slicesBelow(at, 0, zc, n, d) + slicesBelow(at, zc, c, n, d);
}
struct TouchCase { const char* name; int N; double a, c, h, b; bool boss; double turn; double eps; bool chamfer = false; };  // (chamfer: the second kind; h is the cone's growth t, b is not used)  // eps: how well the volume is expected (the directions of a file are put on rational unit vectors: they turn by up to 1e-8)
static void touchingSolid(const TouchCase& tc, std::mt19937& rng, bool referee) {
  const double t0 = now(); const Read r = readText(tc.chamfer ? chamferedPrismFile(tc.N, tc.a, tc.c, tc.h, tc.turn) : touchingPrismFile(tc.N, tc.a, tc.c, tc.h, tc.b, tc.boss, 0, tc.turn)); CHECK(r.ok);
  if (!r.ok) { std::printf("  %s: NOT READ: %s\n", tc.name, r.why.c_str()); return; }
  const double V = tc.chamfer ? chamferedPrismVolume(tc.N, tc.a, tc.c, tc.h) : touchingPrismVolume(tc.N, tc.a, tc.c, tc.h, tc.b, tc.boss), v = vol(r.T); const TbCounts cn = tbCounts(r.T);
  CHECK(r.T.kiss.size() == (size_t)tc.N); CHECK(near(v, V, tc.eps)); CHECK(cn.faces == (size_t)(2 * tc.N + (tc.chamfer ? 2 : 3))); CHECK(tbVolume(r.T).spread() < 1e-9 * V);
  std::printf("  %s: %zu faces, %zu edges, %zu vertices, %zu points where a circle touches a line; volume %.12f, expected %.12f", tc.name, cn.faces, cn.edges, cn.vertices, r.T.kiss.size(), v, V);
  if (!referee) { std::printf("  (%.1f s)\n", now() - t0); return; }
  auto ri = [&](int lo, int hi) { return (int)(lo + (int)(rng() % (unsigned)(hi - lo + 1))); };
  int cut = 0, refused = 0; double worstSum = 0, worstRef = 0; std::map<std::string, int> why; const double top = tc.c + (tc.boss && !tc.chamfer ? tc.h : 0);
  std::vector<std::pair<P3, double>> pls;
  pls.push_back({P3{0, 0, 1}, tc.c / 2}); pls.push_back({P3{std::cos(tc.turn), std::sin(tc.turn), 0}, 0.0});  // (the second: through the axis and two of the points where the rim touches, when N is even)
  pls.push_back({P3{0, 0, 1}, tc.chamfer ? tc.c - (tc.a / std::cos(PI / tc.N) - tc.a) / tc.h / 2 : tc.boss ? tc.c + tc.h / 2 : tc.c - tc.h / 2});
  for (int it = 0; it < RANDOM_N; ++it) { P3 nn{(double)ri(-4, 4), (double)ri(-4, 4), (double)ri(-4, 4)}; if (nn[0] == 0 && nn[1] == 0 && nn[2] == 0) nn = P3{1, 2, 3};
    const P3 x{tc.a * (ri(20, 77) / 97.0 * 2 - 1), tc.a * (ri(20, 77) / 97.0 * 2 - 1), top * ri(20, 77) / 97.0}; pls.push_back({nn, dotP(nn, x)}); }
  for (const auto& pl : pls) {
    const V3 n(Q::fromDouble(pl.first[0]), Q::fromDouble(pl.first[1]), Q::fromDouble(pl.first[2])); const Q d = Q::fromDouble(pl.second); std::array<TbSolid, 2> p;
    try { p = tbCut(r.T, n, d); } catch (const BoolError& e) { CHECK(std::string(e.stage) == "unsupported"); ++refused; ++why[e.what()]; continue; }
    ++cut; const double lo = vol(p[0]), hi = vol(p[1]); worstSum = std::max(worstSum, std::fabs(lo + hi - v)); CHECK(near(lo + hi, v, 1e-9));
    const P3 nd{n[0].toDouble(), n[1].toDouble(), n[2].toDouble()}; const double ref = tc.chamfer ? chamferedPrismBelow(tc.N, tc.a, tc.c, tc.h, tc.turn, nd, d.toDouble()) : touchingPrismBelow(tc.N, tc.a, tc.c, tc.h, tc.b, tc.boss, tc.turn, nd, d.toDouble());
    worstRef = std::max(worstRef, std::fabs(lo - ref)); CHECK(std::fabs(lo - ref) <= 3e-6 * V);
    if (std::fabs(lo - ref) > 3e-6 * V) std::printf("\n    the plane (%g %g %g) . x = %g: below %.9f, by slices %.9f", nd[0], nd[1], nd[2], d.toDouble(), lo, ref);
  }
  std::printf("; %d planes cut, %d refused, worst sum %.2g, worst against the slices %.2g  (%.1f s)\n", cut, refused, worstSum, worstRef, now() - t0);
  for (const auto& w : why) std::printf("    refused %d: %s\n", w.second, w.first.substr(0, 200).c_str());
  CHECK(2 * cut >= (int)pls.size());
}
static void testTouchKnown() {
  std::printf("[a circle that touches a line in a vertex, read from a file (TbSpec::kiss): known solutions]\n"); std::mt19937 rng(20261209);
  touchingSolid({"square block with a countersunk hole whose rim touches the four sides", 4, 2, 3, 1, 1, false, 0, 1e-9}, rng, false);
  touchingSolid({"hexagonal block with a countersunk hole whose rim touches the six sides (a nut)", 6, 2, 3, 1, 1, false, 0, 1e-7}, rng, false);
  touchingSolid({"square plate with a round boss whose foot touches the four sides (a cylinder)", 4, 2, 1, 2, 2, true, 0, 1e-9}, rng, false);
  touchingSolid({"square plate with a tapered boss whose foot touches the four sides (a cone, its axis downwards)", 4, 2, 1, 2, 1, true, 0, 1e-9}, rng, false);
  touchingSolid({"square block chamfered by a cone whose circle in the top touches the four sides (two halves of a hyperbola meet there)", 4, 2, 3, 1, 0, false, 0, 1e-9, true}, rng, false);
  touchingSolid({"hexagonal block chamfered by a cone (a chamfered nut)", 6, 2, 3, 0.5, 0, false, 0, 1e-7, true}, rng, false);
}
static void testTouchDegenerate() {
  std::printf("[a circle that touches a line in a vertex: degenerate arrangements, and what is refused]\n");
  // the rim a hair short of the sides, or a hair beyond them (the file's numbers; its vertices say that it touches): put right
  for (double off : {-2e-9, 2e-9, -1e-7, 1e-7}) { const Read r = readText(touchingPrismFile(4, 2, 3, 1, 1, false, off)); CHECK(r.ok); if (!r.ok) { std::printf("  the rim off by %g: NOT READ: %s\n", off, r.why.c_str()); continue; }
    const double V = touchingPrismVolume(4, 2, 3, 1, 1, false); CHECK(r.T.kiss.size() == 4 && near(vol(r.T), V, 1e-6)); std::printf("  the rim's radius off by %g in the file: read, 4 points of touching, volume %.12f (touching exactly: %.12f)\n", off, vol(r.T), V); }
  // far off (more than the tolerance of reading): the circle crosses the sides, or stays away - not this solid
  for (double off : {-1e-2, 1e-2}) { const Read r = readText(touchingPrismFile(4, 2, 3, 1, 1, false, off)); CHECK(!r.ok); std::printf("  the rim's radius off by %g: %s\n", off, r.ok ? "READ" : r.why.substr(0, 160).c_str()); }
  // the same for the second kind (a chamfering cone): its radius in the top a hair off is put right, far off is refused
  for (double off : {-2e-9, 2e-9, -1e-7, 1e-7}) { const Read r = readText(chamferedPrismFile(4, 2, 3, 1, 0, off)); CHECK(r.ok); if (!r.ok) { std::printf("  the chamfer's radius off by %g: NOT READ: %s\n", off, r.why.c_str()); continue; }
    const double V = chamferedPrismVolume(4, 2, 3, 1); CHECK(r.T.kiss.size() == 4 && near(vol(r.T), V, 1e-6)); std::printf("  the chamfer's radius off by %g in the file: read, 4 points of touching, volume %.12f (touching exactly: %.12f)\n", off, vol(r.T), V); }
  for (double off : {-1e-2, 1e-2}) { const Read r = readText(chamferedPrismFile(4, 2, 3, 1, 0, off)); CHECK(!r.ok); std::printf("  the chamfer's radius off by %g: %s\n", off, r.ok ? "READ" : r.why.substr(0, 160).c_str()); }
  // turned prisms: the sides' directions are no simple numbers - put on rational unit vectors across the axis
  { std::mt19937 rng(7); touchingSolid({"square block with a countersunk hole, turned by 0.3", 4, 2, 3, 1, 1, false, 0.3, 1e-7}, rng, false);
    touchingSolid({"hexagonal plate with a tapered boss, turned by 1.1", 6, 2, 1, 1.5, 1.25, true, 1.1, 1e-7}, rng, false); }
  // what ttProve proves, and what it refuses: the description of the square block, and its B-rep with the saying changed
  { const std::vector<LooseBrep> bs = readStep(touchingPrismFile(4, 2, 3, 1, 1, false)); double lo[3], hi[3]; tbBoxOfBrep(bs[0], lo, hi);
    const double tol = 1e-5 * std::sqrt((hi[0] - lo[0]) * (hi[0] - lo[0]) + (hi[1] - lo[1]) * (hi[1] - lo[1]) + (hi[2] - lo[2]) * (hi[2] - lo[2]));
    TtSpec sp; std::string why; const bool ok = ttSpecOfBrep(bs[0], tol, sp, why); CHECK(ok); if (!ok) { std::printf("  NOT DESCRIBED: %s\n", why.c_str()); return; }
    std::vector<int> em; const TbSolid T = tbBuild(sp.tb, SsiOptions(), &em); CHECK(!throwsBool([&] { ttProve(T, sp, em); })); CHECK(T.kiss.size() == 4);
    if (T.kiss.empty()) return;
    const std::array<int, 3> key = T.kiss.begin()->first; const TbKiss ks = T.kiss.begin()->second; int A = -1, Cs = -1, B = -1, M = -1;
    for (int s : key) { const TtForm& f = sp.forms[(size_t)s]; if (f.kind != 0) B = s; else if (f.pl.n[0].sign() == 0 && f.pl.n[1].sign() == 0) A = s; else Cs = s; }
    for (size_t w = 0; w < T.vertices.size(); ++w) if (tbSame(T, (int)w) == tbSame(T, ks.v)) for (int k = 0; k < 3; ++k) { const int s = T.vertices[w].s[k]; if (s != A && s != B && s != Cs) M = s; }
    CHECK(A >= 0 && B >= 0 && Cs >= 0 && M >= 0);
    // the point is exact, and the three equations vanish there; the line of the two planes along the side's upper edge
    { const V3 u = cross(sp.forms[(size_t)A].pl.n, sp.forms[(size_t)Cs].pl.n); TtCurve L; L.p = ks.X; L.d = u; const Poly g = tt_detail::formAlong(sp.forms[(size_t)B], L);
      CHECK(g.deg() == 2 && g.c[0].sign() == 0 && g.c[1].sign() == 0); std::printf("  the cone along the line of the top and a side, from the point where they touch: %s + %s t + %s t^2 (discriminant exactly 0)\n", g.c.size() > 0 ? g.c[0].str().c_str() : "0", g.c.size() > 1 ? g.c[1].str().c_str() : "0", g.c.size() > 2 ? g.c[2].str().c_str() : "0"); }
    auto with = [&](std::array<int, 3> k2, const V3& X) { TbSolid T2 = T; T2.kiss.erase(key); std::sort(k2.begin(), k2.end()); T2.kiss[k2] = TbKiss{ks.v, X}; return T2; };
    std::string w1, w2, w3;
    { const TbSolid T2 = with({A, B, M}, ks.X); CHECK(throwsBool([&] { ttProve(T2, sp, em); }, &w1)); CHECK(w1.find("does not touch") != std::string::npos); }  // (the plane through the axis crosses the rim)
    { const TbSolid T2 = with({A, Cs, M}, ks.X); CHECK(throwsBool([&] { ttProve(T2, sp, em); }, &w2)); CHECK(w2.find("not two planes and") != std::string::npos); }  // (three planes)
    { const TbSolid T2 = with({A, B, Cs}, ks.X + V3(Q(0), Q(0), Q(BigInt(1), BigInt(1000000000000LL)))); CHECK(throwsBool([&] { ttProve(T2, sp, em); }, &w3)); }  // (the point moved by 1e-12)
    std::printf("  said of the top, the cone and the plane through the axis: %s\n  said of three planes: %s\n  the point moved by 1e-12: %s\n", w1.substr(0, 150).c_str(), w2.substr(0, 150).c_str(), w3.substr(0, 150).c_str());
    // not said at all: tbBuild refuses the description (the two edges of the top's corner cannot be told apart otherwise)
    { TtSpec sp2 = sp; sp2.tb.kiss.clear(); std::string w4; CHECK(throwsBool([&] { ttBuild(sp2); }, &w4)); std::printf("  not said: %s\n", w4.substr(0, 150).c_str()); }
  }
}
static void testTouchReferees() {
  std::printf("[a circle that touches a line in a vertex: random planes against slices (not the kernel)]\n"); std::mt19937 rng(20261210);
  touchingSolid({"square block with a countersunk hole", 4, 2, 3, 1, 1, false, 0, 1e-9}, rng, true);
  touchingSolid({"hexagonal block with a countersunk hole (a nut)", 6, 2, 3, 1.5, 0.75, false, 0, 1e-7}, rng, true);
  touchingSolid({"square plate with a round boss", 4, 2, 1, 2, 2, true, 0, 1e-9}, rng, true);
  touchingSolid({"triangular plate with a tapered boss, turned by 0.7", 3, 2, 1, 2, 1, true, 0.7, 1e-7}, rng, true);
  touchingSolid({"square block chamfered by a cone", 4, 2, 3, 1, 0, false, 0, 1e-9, true}, rng, true);
  touchingSolid({"hexagonal block chamfered by a cone, turned by 0.4 (a chamfered nut)", 6, 2, 3, 0.5, 0, false, 0.4, 1e-7, true}, rng, true);
}

// ---- (2) vertices of four or more surfaces
// a box [0, 4] x [0, 4] x [0, 3] with its upright edge x = y = 0 rounded (radius 1: two tangent edges), and the two
// upper edges at x = 4 and at y = 4 chamfered by 1/2: the two chamfers meet the two walls in the vertex (4, 4, 5/2) - four planes
static MixedSolid chamferedRounded(const Q& ch = q(1, 2)) {
  MixedSolid m = roundedEdge(q(4), q(4), q(3), q(1));
  m = splitByPlane(m, Plane{v3(q(1), q(0), q(1)), q(7) - ch}).below; m = splitByPlane(m, Plane{v3(q(0), q(1), q(1)), q(7) - ch}).below; return m;
}
// a pyramid over a polygon, its tip at (0, 0, 2): the planes (x_i, y_i, 2) . (x - tip) = 0 - no simple unit normals; and the same cut off at z = 0 from a block
static MixedSolid pyramid(const std::vector<std::pair<int, int>>& xy) {
  MixedSolid m = toMixed(makeBox(q(-9), q(-9), q(0), q(9), q(9), q(3)));
  for (const auto& p : xy) m = splitByPlane(m, Plane{v3(q(p.first), q(p.second), q(2)), q(4)}).below;
  return m;
}
static void testCornersRead() {
  std::printf("[vertices of four or more surfaces in solids read with tangent edges (TbCorner from the reader)]\n"); std::mt19937 rng(20261211); double t0 = now();
  struct Case { std::string name; MixedSolid m; double V; size_t corners; };
  std::vector<Case> cs;
  cs.push_back({"box, one edge rounded, two upper edges chamfered (four planes in a vertex; two tangent edges)", chamferedRounded(), 48 - 3 * (1 - PI / 4) - 1 + 1.0 / 24, 1});
  cs.push_back({"pyramid of five sides (five planes in the tip, no simple normals)", pyramid({{3, 1}, {1, 3}, {-2, 2}, {-3, -1}, {1, -3}}), -1, 1});
  cs.push_back({"pyramid of four sides", pyramid({{2, 1}, {-1, 2}, {-2, -1}, {1, -2}}), -1, 1});
  cs.push_back({"pyramid of seven sides", pyramid({{3, 0}, {2, 2}, {0, 3}, {-2, 2}, {-3, -1}, {-1, -3}, {2, -2}}), -1, 1});
  for (const Case& c : cs) {
    const Read r = read(c.m); CHECK(r.ok); if (!r.ok) { std::printf("  %s: NOT READ: %s\n", c.name.c_str(), r.why.c_str()); continue; }
    const double V = volume(c.m); CHECK(near(vol(r.T), V, 1e-9)); if (c.V > 0) CHECK(near(V, c.V, 1e-12)); CHECK(r.T.corners.size() == c.corners); CHECK(tbCounts(r.T).faces == analyze(c.m).F);
    Tally t; planes(c.name.c_str(), c.m, r.T, rng, RANDOM_N, t);
    std::printf("  %s: volume %.12f (the other way %.12f), %zu faces, %zu vertices of four or more surfaces, %zu tangent edges; %d planes cut, %d refused, %d against the other way: worst difference %.2g, worst sum %.2g  (%.1f s)\n", c.name.c_str(), vol(r.T), V, tbCounts(r.T).faces, r.T.corners.size(), twins(r.T), t.cut, t.refused, t.refereed, t.worst, t.worstSum, now() - t0);
    for (const auto& w : t.why) std::printf("    refused %d: %s\n", w.second, w.first.substr(0, 200).c_str());
    CHECK(2 * t.cut >= RANDOM_N); CHECK(t.refereed > 0); t0 = now();
  }
}
// a pyramid over the square [-1, 1]^2 with its tip at (0, 0, 1), written by hand; the plane of the side 3 is moved by `off` along its normal
static std::string pyramidFile(double off) {
  Sf F; const P3 tip{0, 0, 1}; const double cx[4] = {1, -1, -1, 1}, cy[4] = {1, 1, -1, -1}; int v[4], base[4], rise[4]; const int vt = F.vertex(tip);
  for (int i = 0; i < 4; ++i) v[i] = F.vertex(P3{cx[i], cy[i], 0});
  for (int i = 0; i < 4; ++i) { base[i] = F.edge(v[i], v[(i + 1) % 4], F.line(P3{cx[i], cy[i], 0}, P3{cx[(i + 1) % 4], cy[(i + 1) % 4], 0})); rise[i] = F.edge(v[i], vt, F.line(P3{cx[i], cy[i], 0}, tip)); }
  std::vector<int> faces; faces.push_back(F.face(F.plane(P3{0, 0, 0}, P3{0, 0, -1}), true, {{{base[3], false}, {base[2], false}, {base[1], false}, {base[0], false}}}));
  const double nx[4] = {0, -1, 0, 1}, ny[4] = {1, 0, -1, 0};  // (the side i: over the edge from the corner i to i + 1)
  for (int i = 0; i < 4; ++i) { const double s = i == 3 ? off / std::sqrt(2.0) : 0; faces.push_back(F.face(F.plane(P3{nx[i] * s, ny[i] * s, 1 + s}, P3{nx[i], ny[i], 1}), true, {{{base[i], true}, {rise[(i + 1) % 4], true}, {rise[i], false}}})); }
  return F.solid(faces);
}
static void testCornersDegenerate() {
  std::printf("[vertices of four or more surfaces: a fourth plane that misses the corner; planes round one line]\n");
  for (double off : {0.0, 1e-13, -3e-12}) { const Read r = readText(pyramidFile(off)); CHECK(r.ok); if (!r.ok) { std::printf("  the fourth plane off by %g: NOT READ: %s\n", off, r.why.c_str()); continue; }
    CHECK(r.T.corners.size() == 1 && near(vol(r.T), 4.0 / 3, 1e-9)); std::printf("  the fourth plane of the tip off by %g in the file: read, volume %.15f\n", off, vol(r.T)); }
  for (double off : {1e-7, -1e-6}) { const Read r = readText(pyramidFile(off)); CHECK(!r.ok); CHECK(r.why.find("do not pass through one point") != std::string::npos); std::printf("  off by %g (more than a rounding, less than the tolerance of reading): %s\n", off, r.ok ? "READ" : r.why.substr(0, 170).c_str()); }
  // putPlanesThroughCorners itself: a quadrilateral in the plane z = 0, and through every side of it two more planes
  // (three planes round one line, at each corner five planes) - the numbers of all of them a little off; one of the
  // planes may not be moved. The planes come back through one exact point per corner, moved by a rounding.
  { using namespace stt_detail; std::mt19937 rng(11); auto noise = [&] { return ((double)(rng() % 2001) - 1000) * 1e-16; };
    const double px[4] = {0, 3, 4, -1}, py[4] = {0, -1, 3, 2};
    for (int fixedOne = 0; fixedOne < 2; ++fixedOne) {
      PlanePut P; auto add = [&](const D3& n, double d, bool fx) { const double l = lenD(n); P.N0.push_back(V3(Q::fromDouble(n[0] / l + noise()), Q::fromDouble(n[1] / l + noise()), Q::fromDouble(n[2] / l + noise()))); P.D0.push_back(Q::fromDouble(d / l + noise())); P.fixed.push_back(fx ? 1 : 0); return (int)P.N0.size() - 1; };
      const int base = add(D3{{0, 0, 1}}, 0, false); int side[4][2];
      for (int k = 0; k < 4; ++k) { const int j = (k + 1) % 4; const D3 e{{px[j] - px[k], py[j] - py[k], 0}}, out{{e[1], -e[0], 0}};  // (the side k: from the corner k to k + 1)
        for (int w = 0; w < 2; ++w) { const D3 n{{out[0], out[1], w ? 2.5 : 0.7}}; side[k][w] = add(n, n[0] * px[k] + n[1] * py[k], fixedOne && k == 1 && w == 0); } }
      for (int k = 0; k < 4; ++k) { PlanePut::Corner cn; const int j = (k + 3) % 4; cn.planes = {base, side[k][0], side[k][1], side[j][0], side[j][1]}; P.corners.push_back(cn); }
      const D3 lo{{-1, -1, 0}}, hi{{4, 3, 1}}; std::vector<V3> N; std::vector<Q> D; std::vector<V3> X; double moved = -1;
      const int way = putPlanesThroughCorners(P, lo, hi, 1e-9 * 5, N, D, X, &moved); CHECK(way >= 0); bool all = way >= 0;
      if (way >= 0) for (size_t c = 0; c < P.corners.size(); ++c) for (int k : P.corners[c].planes) if (dot(N[(size_t)k], X[c]) != D[(size_t)k]) all = false;
      CHECK(all); CHECK(moved >= 0 && moved < 1e-11); if (fixedOne && way >= 0) { const size_t k = (size_t)side[1][0]; CHECK(N[k][0] == P.N0[k][0] && N[k][1] == P.N0[k][1] && N[k][2] == P.N0[k][2] && D[k] == P.D0[k]); }
      std::printf("  nine planes, three round every side of a quadrilateral%s: way %d, every corner one exact point: %s, moved by %.2g at most\n", fixedOne ? " (one plane may not move)" : "", way, all ? "yes" : "NO", moved);
    }
    // a plane that may not move and misses the corner of three others that may not move either: no way
    { PlanePut P; const double n[4][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {1, 1, 1}}; for (int k = 0; k < 4; ++k) { P.N0.push_back(V3(Q::fromDouble(n[k][0]), Q::fromDouble(n[k][1]), Q::fromDouble(n[k][2]))); P.D0.push_back(k == 3 ? Q(BigInt(1), BigInt(1000000)) : Q(0)); P.fixed.push_back(1); }
      PlanePut::Corner cn; cn.planes = {0, 1, 2, 3}; P.corners.push_back(cn); std::vector<V3> N; std::vector<Q> D; std::vector<V3> X;
      CHECK(putPlanesThroughCorners(P, D3{{-1, -1, -1}}, D3{{1, 1, 1}}, 1e-9, N, D, X) == -2); }
  }
}
// ---- (3) the same shapes at the sizes 2^-20 ... 2^20. The lengths of a file are put on simple rational numbers within
// 1e-9 of the solid's own unit (a power of two, 1 at most): a small solid is read as its copy enlarged by a power of two
// would be. (With 1e-9 as an absolute length, a solid of the size 2^-20 had its numbers - about 1e-6 - moved by a
// thousandth of themselves, and was refused.)
static void testScales() {
  std::printf("[the same shapes at the sizes 2^-20 ... 2^20]\n"); double small[3] = {0, 0, 0};
  for (int k : {-20, -13, -7, -3, 0, 2, 7, 13, 20}) {
    const double t0 = now(); const Q s = k >= 0 ? q(1LL << k) : q(1, 1LL << -k); const double sd = std::ldexp(1.0, k), s3 = sd * sd * sd; double v[3] = {0, 0, 0};
    { const Read r = read(roundedEdge(q(4) * s, q(3) * s, q(2) * s, s)); CHECK(r.ok); if (!r.ok) std::printf("  2^%d: the box with a rounded edge NOT READ: %s\n", k, r.why.substr(0, 160).c_str());
      else { v[0] = vol(r.T) / s3; CHECK(std::fabs(v[0] / (24 - 2 * (1 - PI / 4)) - 1) < 1e-9); CHECK(twins(r.T) == 2); } }
    { const Read r = readText(touchingPrismFile(6, 2 * sd, 3 * sd, 1.5 * sd, 0.75 * sd, false)); CHECK(r.ok); if (!r.ok) std::printf("  2^%d: the nut NOT READ: %s\n", k, r.why.substr(0, 160).c_str());
      else { v[1] = vol(r.T) / s3; CHECK(std::fabs(v[1] / touchingPrismVolume(6, 2, 3, 1.5, 0.75, false) - 1) < 1e-7); CHECK(r.T.kiss.size() == 6); } }
    { Outline o = roundedFrustum(); o.r0 *= sd; o.z0 *= sd; for (Piece& p : o.ps) { p.r1 *= sd; p.z1 *= sd; p.cr *= sd; p.cz *= sd; }
      const Read r = readText(outlineFile(o)); CHECK(r.ok); if (!r.ok) std::printf("  2^%d: the frustum with a rounded rim NOT READ: %s\n", k, r.why.substr(0, 160).c_str());
      else { v[2] = vol(r.T) / s3; CHECK(std::fabs(v[2] / outlineVolume(roundedFrustum()) - 1) < 1e-9); CHECK(twins(r.T) == 2); } }
    std::printf("  2^%d: volumes by the cube of the size: box with a rounded edge %.15f, nut with a countersink %.15f, frustum with a rounded rim %.15f  (%.1f s)\n", k, v[0], v[1], v[2], now() - t0);
    // (two small sizes whose units are both below 1: the very same numbers, by a power of two)
    if (k == -13) for (int i = 0; i < 3; ++i) small[i] = v[i];
    if (k == -7 && small[0] > 0) for (int i = 0; i < 3; ++i) { CHECK(std::fabs(v[i] / small[i] - 1) < 1e-13); }
  }
}
static void testCorner() {
  try { testScales(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testTouchKnown(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testTouchDegenerate(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testTouchReferees(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testCornersRead(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testCornersDegenerate(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
}
