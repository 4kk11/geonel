// tests_tb_tangent_skew.inc — part of tests_tb_tangent.cpp (2026-12-09): roundings whose axis is no rational unit
// vector (ttCylinderSkew; TtCurve::s).
//   A pyramid over a square, its four slanted edges rounded with one radius, its tip a ball; the base sharp. The four
//   slanted faces have rational unit normals (+-sn, 0, cs), (0, +-sn, cs); two neighbours make an angle whose cosine is
//   cs^2 and whose sine, sqrt(1 - cs^4), is never rational (x^4 - y^4 = z^2 has no solutions). The axis of the rounding
//   between them - their cross product - has therefore no rational length: four planes and four axes, every one at a
//   right angle to its two neighbours, and no placing of all eight as rational unit vectors. The reader gives the axes
//   as they are (not of length one): the cylinder |(x - o) x a|^2 = r^2 a . a.
// Known solutions (the volume in closed form), degenerate arrangements (a radius a little off; descriptions that say
// what is not so) and a referee that is not the kernel (slices across z: polygons from the distance to the inner
// pyramid).

struct Pyr { double sn, cs, W, r; };  // the faces sn |x| + cs z = sn W (and y alike), z >= 0; the radius of the roundings
static P3 pyrN(const Pyr& p, int i) { switch (((i % 4) + 4) % 4) { case 0: return P3{p.sn, 0, p.cs}; case 1: return P3{0, p.sn, p.cs}; case 2: return P3{-p.sn, 0, p.cs}; default: return P3{0, -p.sn, p.cs}; } }
static P3 pyrA(const Pyr& p, int k) { return crossP(pyrN(p, k + 1), pyrN(p, k)); }  // the axis between the faces k and k + 1, downwards (not of length one)
static double pyrH(const Pyr& p) { return (p.sn * p.W - p.r) / p.cs; }  // the height of the point at the distance r from all four faces: where the four axes meet, the centre of the ball
static P3 pyrAt(const P3& o, const P3& v, double s) { return P3{o[0] + s * v[0], o[1] + s * v[1], o[2] + s * v[2]}; }
// radOff: the radius of the rounding 0 in the file is r + radOff; ballOff: the ball's is r + ballOff
static std::string pyrFile(const Pyr& p, double radOff = 0, double ballOff = 0) {
  Sf F; const double h = pyrH(p), r = p.r; const P3 A{0, 0, h}; int vS[4], vT[4][2], L[4][2], Bl[4], E[4], C[4]; P3 S[4], T[4][2];
  for (int i = 0; i < 4; ++i) { S[i] = pyrAt(A, pyrN(p, i), r); vS[i] = F.vertex(S[i]); }
  for (int k = 0; k < 4; ++k) for (int j = 0; j < 2; ++j) { const P3 b = S[(k + j) % 4], a = pyrA(p, k); T[k][j] = pyrAt(b, a, -b[2] / a[2]); T[k][j][2] = 0; vT[k][j] = F.vertex(T[k][j]); }
  for (int k = 0; k < 4; ++k) for (int j = 0; j < 2; ++j) L[k][j] = F.edge(vT[k][j], vS[(k + j) % 4], F.line(T[k][j], S[(k + j) % 4]));
  for (int i = 0; i < 4; ++i) Bl[i] = F.edge(vT[(i + 3) % 4][1], vT[i][0], F.line(T[(i + 3) % 4][1], T[i][0]));
  for (int k = 0; k < 4; ++k) { const P3 a = pyrA(p, k); P3 c0 = pyrAt(A, a, -h / a[2]); c0[2] = 0;
    E[k] = F.edge(vT[k][0], vT[k][1], F.add("ELLIPSE(''," + F.ref(F.axis(c0, P3{0, 0, 1}, P3{a[0], a[1], 0})) + "," + num(r * lenP(a) / std::fabs(a[2])) + "," + num(r) + ")"));
    C[k] = F.edge(vS[k], vS[(k + 1) % 4], F.circle(A, P3{-a[0], -a[1], -a[2]}, pyrN(p, k), r)); }
  std::vector<int> faces;
  { Sf::Loop l; for (int i = 4; i >= 1; --i) { l.push_back({Bl[i % 4], false}); l.push_back({E[i - 1], false}); } faces.push_back(F.face(F.plane(P3{0, 0, 0}, P3{0, 0, -1}), true, {l})); }
  for (int i = 0; i < 4; ++i) faces.push_back(F.face(F.plane(S[i], pyrN(p, i)), true, {{{Bl[i], true}, {L[i][0], true}, {L[(i + 3) % 4][1], false}}}));
  for (int k = 0; k < 4; ++k) faces.push_back(F.face(F.cylinder(A, pyrA(p, k), r + (k == 0 ? radOff : 0)), true, {{{E[k], true}, {L[k][1], true}, {C[k], false}, {L[k][0], false}}}));
  faces.push_back(F.face(F.sphere(A, r + ballOff), true, {{{C[0], true}, {C[1], true}, {C[2], true}, {C[3], true}}}));
  return F.solid(faces);
}
// The solid is the set of the points with z >= 0 at the distance <= r from the inner pyramid K (the faces moved inwards
// by r, its tip A at the height h, running on below z = 0). By the nearest point of K:
//   K itself over z = 0: a pyramid, base 2w x 2w (w = h cs / sn), height h;
//   over a face of K (its outward normal n, the points y + t n, 0 <= t <= r, with z >= 0): the triangle of the face down
//     to the height -t cs has the area A0 ((h + t cs) / h)^2, A0 = w sqrt(h^2 + w^2);
//   over an edge of K (the unit direction a downwards, the points A + s a + p, p in the sector of radius r between the two
//     normals, opening th): the length down to z = 0 is (h + p_z) / |a_z|;
//   over the tip: the sector of the ball in the cone of the four normals, solid angle Om: Om r^3 / 3.
static double pyrVolume(const Pyr& p) {
  const double h = pyrH(p), r = p.r, w = h * p.cs / p.sn, cs = p.cs; double V = 4 * w * w * h / 3;
  V += 4 * w * std::sqrt(h * h + w * w) / (h * h) * (std::pow(h + r * cs, 3) - h * h * h) / (3 * cs);
  const P3 a = pyrA(p, 0); const double az = std::fabs(a[2]) / lenP(a), th = std::acos(cs * cs), mz = cs * (1 - std::cos(th)) / std::sin(th);
  V += 4 * (h * th * r * r / 2 + r * r * r / 3 * (std::sin(th) * cs + (1 - std::cos(th)) * mz)) / az;
  // (the angle of the spherical quadrangle at n1, between the arcs to n0 and to n2)
  const P3 n0 = pyrN(p, 0), n1 = pyrN(p, 1), n2 = pyrN(p, 2); const P3 ta = pyrAt(n0, n1, -dotP(n0, n1)), tb = pyrAt(n2, n1, -dotP(n2, n1));
  const double ang = std::acos(dotP(ta, tb) / (lenP(ta) * lenP(tb)));
  return V + (4 * ang - 2 * PI) * r * r * r / 3;
}
// the part of it under z = z0 (z0 well under the ball): what is above is the same solid over a smaller base
static double pyrUnder(const Pyr& p, double z0) { Pyr q2 = p; q2.W = p.W - z0 * p.cs / p.sn; return pyrVolume(p) - pyrVolume(q2); }
// ---- the referee: the distance to K, and from it the outline at the height z (a polygon: many rays from the axis)
static double pyrDist(const Pyr& p, const P3& x) {
  const double h = pyrH(p); const P3 v{x[0], x[1], x[2] - h}; double g[4]; bool in = true; for (int i = 0; i < 4; ++i) { g[i] = dotP(pyrN(p, i), v); if (g[i] > 0) in = false; }
  if (in) return 0; double best = lenP(v);
  for (int k = 0; k < 4; ++k) { const P3 a = pyrA(p, k); const double s = dotP(v, a) / lenP(a); if (s > 0) best = std::min(best, std::sqrt(std::max(0.0, dotP(v, v) - s * s))); }
  for (int i = 0; i < 4; ++i) if (g[i] > 0) { const P3 y = pyrAt(v, pyrN(p, i), -g[i]); bool on = true; for (int j = 0; j < 4; ++j) if (j != i && dotP(pyrN(p, j), y) > 1e-13) on = false; if (on) best = std::min(best, g[i]); }
  return best;
}
// the outline at the height z: points on the four roundings (by the angle round each axis, where the point is beyond
// the tip of K along the axis) and on the ball (by the angle round z, where the point is in the cone of the four
// normals), put in order round the axis - the solid is convex; the straight sides are the chords between them
static Poly2 pyrOutline(const Pyr& p, double z) {
  Poly2 P; const double h = pyrH(p), r = p.r; if (z >= h + r) return P; const double th = std::acos(p.cs * p.cs); const int M = 700, B = 4000;
  for (int k = 0; k < 4; ++k) { const P3 a = pyrA(p, k), n = pyrN(p, k), n2 = pyrN(p, k + 1); const double la = lenP(a);
    for (int j = 0; j <= M; ++j) { const double f = th * j / M, c = std::cos(f), sf = std::sin(f); P3 dir; for (int t = 0; t < 3; ++t) dir[t] = c * n[t] + sf * (n2[t] - std::cos(th) * n[t]) / std::sin(th);
      const double s = (h + r * dir[2] - z) / (-a[2] / la); if (s < 0) continue; P.push_back({s * a[0] / la + r * dir[0], s * a[1] / la + r * dir[1]}); } }
  if (std::fabs(z - h) < r) { const double rho = std::sqrt(r * r - (z - h) * (z - h));
    for (int j = 0; j < B; ++j) { const double t = 2 * PI * j / B; const P3 u{rho * std::cos(t), rho * std::sin(t), z - h}; bool in = true; for (int k = 0; k < 4; ++k) if (dotP(u, pyrA(p, k)) > 0) in = false; if (in) P.push_back({u[0], u[1]}); } }
  std::sort(P.begin(), P.end(), [](const std::array<double, 2>& x, const std::array<double, 2>& y) { return std::atan2(x[1], x[0]) < std::atan2(y[1], y[0]); });
  return P;
}
struct PyrRef { Pyr p; std::map<double, Poly2> seen;
  double below(const P3& n, double d) { const double h = pyrH(p), zs[4] = {0, h, h + p.r * p.cs, h + p.r}; double V = 0;
    auto at = [&](double z) { auto it = seen.find(z); if (it == seen.end()) it = seen.emplace(z, pyrOutline(p, z)).first; return it->second; };
    for (int k = 0; k < 3; ++k) V += slicesBelow(at, zs[k], zs[k + 1], n, d);
    return V; } };
static size_t skewOf(const TtSpec& sp) { size_t n = 0; for (const TtForm& f : sp.forms) if (f.kind == 1 && dot(f.cy.a, f.cy.a) != Q(1)) ++n; return n; }

struct PyrCase { const char* name; Pyr p; double eps; };
static bool pyrSolid(const PyrCase& pc, std::mt19937& rng, int planesN) {
  const double t0 = now(); const Pyr& p = pc.p; const std::string file = pyrFile(p); const Read r = readText(file);
  CHECK(r.ok); if (!r.ok) { std::printf("  %s: NOT READ: %s\n", pc.name, r.why.substr(0, 300).c_str()); return false; }
  const double V = pyrVolume(p), v = vol(r.T); const TbCounts cn = tbCounts(r.T);
  CHECK(near(v, V, pc.eps)); CHECK(cn.faces == 10); CHECK(twins(r.T) == 12); CHECK(tbVolume(r.T).spread() < 1e-9 * V);
  { const std::vector<LooseBrep> bs = readStep(file); TtSpec sp; std::string why; double lo[3], hi[3]; const bool ok = bs.size() == 1 && tbBoxOfBrep(bs[0], lo, hi) && ttSpecOfBrep(bs[0], 1e-5 * std::sqrt((hi[0] - lo[0]) * (hi[0] - lo[0]) + (hi[1] - lo[1]) * (hi[1] - lo[1]) + (hi[2] - lo[2]) * (hi[2] - lo[2])), sp, why);
    CHECK(ok); if (ok) CHECK(skewOf(sp) == 4); }  // (the four roundings: axes that are not of length one)
  std::printf("  %s: %zu faces, %zu edges, %zu vertices, %zu tangent edges; volume %.12f, expected %.12f", pc.name, cn.faces, cn.edges, cn.vertices, twins(r.T), v, V);
  auto ri = [&](int lo, int hi) { return (int)(lo + (int)(rng() % (unsigned)(hi - lo + 1))); };
  const double h = pyrH(p); PyrRef ref{p, {}}; struct Pl { P3 n; double d, known; }; std::vector<Pl> pls;
  pls.push_back({P3{0, 0, 1}, h / 3, pyrUnder(p, h / 3)});  // (across the four roundings and the four faces)
  pls.push_back({P3{1, -1, 0}, 0, V / 2});  // (along two roundings, through the ball)
  pls.push_back({P3{3, 1, 0}, 0, V / 2});  // (through the axis: the solid turned by half a turn is itself)
  if (planesN > 0) { pls.push_back({P3{0, 0, 1}, h + p.r / 2, -1}); pls.push_back({P3{1, 2, 3}, 3 * h, -1}); }  // (the ball only; across the ball and the upper ends of the roundings)
  for (int it = 0; it < planesN; ++it) { P3 nn{(double)ri(-4, 4), (double)ri(-4, 4), (double)ri(-4, 4)}; if (nn[0] == 0 && nn[1] == 0) nn = P3{1, 2, 3};
    const double z = (h + p.r) * ri(5, 90) / 100.0, w = (h + p.r - z) * p.cs / p.sn; const P3 x{w * ri(-80, 80) / 100.0, w * ri(-80, 80) / 100.0, z}; pls.push_back({nn, dotP(nn, x), -1}); }
  int cut = 0, refused = 0; double worstSum = 0, worstRef = 0, worstKnown = 0; std::map<std::string, int> why;
  for (const Pl& pl : pls) {
    const V3 n(Q::fromDouble(pl.n[0]), Q::fromDouble(pl.n[1]), Q::fromDouble(pl.n[2])); const Q d = Q::fromDouble(pl.d); std::array<TbSolid, 2> parts;
    try { parts = tbCut(r.T, n, d); } catch (const BoolError& e) { CHECK(std::string(e.stage) == "unsupported"); ++refused; ++why[e.what()]; continue; }
    ++cut; const double lo = vol(parts[0]), hi = vol(parts[1]); worstSum = std::max(worstSum, std::fabs(lo + hi - v)); CHECK(near(lo + hi, v, 1e-9));
    if (pl.known >= 0) { worstKnown = std::max(worstKnown, std::fabs(lo - pl.known)); CHECK(near(lo, pl.known, pc.eps)); }
    if (planesN > 0) { const double rf = ref.below(pl.n, d.toDouble()); worstRef = std::max(worstRef, std::fabs(lo - rf)); CHECK(std::fabs(lo - rf) <= 3e-6 * V);
      if (std::fabs(lo - rf) > 3e-6 * V) std::printf("\n    the plane (%g %g %g) . x = %g: below %.9f, by slices %.9f", pl.n[0], pl.n[1], pl.n[2], pl.d, lo, rf); }
  }
  std::printf("; %d planes cut, %d refused, worst sum %.2g, worst against the closed formulas %.2g", cut, refused, worstSum, worstKnown);
  if (planesN > 0) std::printf(", worst against the slices %.2g", worstRef);
  std::printf("  (%.1f s)\n", now() - t0);
  for (const auto& w : why) std::printf("    refused %d: %s\n", w.second, w.first.substr(0, 200).c_str());
  CHECK(cut >= 2);  // (the cuts refused are refused for the search's budget - said above; never a wrong part)
  return true;
}
static void testSkewKnown() {
  std::printf("[roundings whose axis is no rational unit vector (a pyramid with rounded edges and a ball for its tip): known solutions]\n"); std::mt19937 rng(20261211);
  { const Pyr p{0.8, 0.6, 3, 0.5}; PyrRef ref{p, {}}; const double V = pyrVolume(p);
    for (double z : {0.0, 1.0, 3.0, 3.2, 3.45, 3.6}) { const Poly2 P = pyrOutline(p, z); CHECK(P.size() > 1000); double worst = 0; for (const auto& x : P) worst = std::max(worst, std::fabs(pyrDist(p, P3{x[0], x[1], z}) - p.r)); CHECK(worst < 1e-12); }  // (the points of the outline are at the distance r from the inner pyramid)
     // (the closed formula against the slices, and against itself: no rounding left - the pyramid)
    CHECK(std::fabs(ref.below(P3{0, 0, 1}, 100) - V) <= 2e-6 * V); CHECK(near(pyrVolume(Pyr{0.8, 0.6, 3, 1e-9}), 4 * 3 * 3 * 4 / 3.0, 1e-8)); CHECK(std::fabs(ref.below(P3{0, 0, 1}, 1) - pyrUnder(p, 1)) <= 2e-6 * V); }
  pyrSolid({"pyramid 3-4-5, base 6 x 6, r = 1/2", Pyr{0.8, 0.6, 3, 0.5}, 1e-9}, rng, 0);
  pyrSolid({"flat pyramid (normals 3/5, 4/5), base 8 x 8, r = 1/4", Pyr{0.6, 0.8, 4, 0.25}, 1e-9}, rng, 0);
  pyrSolid({"steep pyramid (normals 12/13, 5/13), base 4 x 4, r = 3/8", Pyr{12.0 / 13, 5.0 / 13, 2, 0.375}, 1e-9}, rng, 0);
  pyrSolid({"pyramid (normals 8/17, 15/17), base 10 x 10, a large radius", Pyr{8.0 / 17, 15.0 / 17, 5, 1.5}, 1e-9}, rng, 0);
}
static void testSkewDegenerate() {
  std::printf("[roundings whose axis is no rational unit vector: degenerate arrangements, and what is refused]\n"); const Pyr p{0.8, 0.6, 3, 0.5}; const double V = pyrVolume(p); std::string why;
  // a radius a hair off in the file: put right, or refused; off by more: refused. Never a solid with another volume.
  for (int what = 0; what < 2; ++what) for (double off : {1e-12, 1e-3, -2e-3}) {
    const Read r = readText(what ? pyrFile(p, 0, off) : pyrFile(p, off)); const bool small = std::fabs(off) < 1e-9;
    CHECK(r.why.find("THROWN (internal)") == std::string::npos); if (!small) CHECK(!r.ok); if (r.ok) CHECK(near(vol(r.T), V, 1e-9));
    std::printf("  the radius of %s off by %g in the file: %s\n", what ? "the ball" : "one rounding", off, r.ok ? "read, the volume as it should be" : r.why.substr(0, 200).c_str()); }
  // the faces not all of one slope (no point at the distance r from all four: the file's edges are not on its surfaces)
  { Pyr q2 = p; q2.cs = 0.6 + 1e-3; q2.sn = std::sqrt(1 - q2.cs * q2.cs); std::string f = pyrFile(p); const std::string g = pyrFile(q2); const Read r = readText(g); CHECK(r.why.find("THROWN (internal)") == std::string::npos); if (r.ok) CHECK(near(vol(r.T), pyrVolume(q2), 1e-4));
    std::printf("  normals that are no rational unit vectors (0.601): %s\n", r.ok ? "read (the directions moved within the tolerance)" : r.why.substr(0, 200).c_str()); }
  // descriptions that say what is not so
  const std::vector<LooseBrep> bs = readStep(pyrFile(p)); TtSpec sp; const bool ok = bs.size() == 1 && ttSpecOfBrep(bs[0], 1e-5 * 9, sp, why); CHECK(ok);
  if (!ok) { std::printf("  no description: %s\n", why.c_str()); return; }
  int line = -1, circ = -1, cyl = -1;
  for (size_t k = 0; k < sp.seams.size(); ++k) { const TtSeam& s = sp.seams[k]; const bool skewA = sp.forms[(size_t)s.sa].kind == 1 && dot(sp.forms[(size_t)s.sa].cy.a, sp.forms[(size_t)s.sa].cy.a) != Q(1), skewB = sp.forms[(size_t)s.sb].kind == 1 && dot(sp.forms[(size_t)s.sb].cy.a, sp.forms[(size_t)s.sb].cy.a) != Q(1);
    if (!(skewA || skewB)) continue; if (cyl < 0) cyl = skewA ? s.sa : s.sb; if (s.c.circle && circ < 0) circ = (int)k; if (!s.c.circle && line < 0) line = (int)k; }
  CHECK(line >= 0 && circ >= 0 && cyl >= 0); if (line < 0 || circ < 0 || cyl < 0) return;
  CHECK(sp.seams[(size_t)circ].c.s != Q(1));  // (the circle where the ball touches a rounding: in two half diameters of unlike lengths)
  { const TbSolid T = ttBuild(sp); CHECK(near(vol(T), V, 1e-9)); }
  { TtSpec x = sp; x.seams[(size_t)circ].c.s = Q(1); CHECK(throwsBool([&] { ttBuild(x); }, &why)); std::printf("  the circle of a ball and a rounding with s = 1 (an ellipse, not the circle): %s\n", why.substr(0, 200).c_str()); }
  { TtSpec x = sp; x.seams[(size_t)circ].c.s = x.seams[(size_t)circ].c.s * q(1001, 1000); CHECK(throwsBool([&] { ttBuild(x); }, &why)); std::printf("  the same with s a little off: %s\n", why.substr(0, 200).c_str()); }
  { TtSpec x = sp; x.seams[(size_t)circ].c.s = Q(0); CHECK(throwsBool([&] { ttBuild(x); }, &why)); std::printf("  the same with s = 0: %s\n", why.substr(0, 200).c_str()); }
  { TtSpec x = sp; x.seams[(size_t)circ].c.s = q(-1); CHECK(throwsBool([&] { ttBuild(x); }, &why)); std::printf("  the same with s = -1 (a hyperbola): %s\n", why.substr(0, 200).c_str()); }
  { TtSpec x = sp; x.seams[(size_t)circ].c.p = x.seams[(size_t)circ].c.p + v3(q(0), q(0), q(1, 1000)); CHECK(throwsBool([&] { ttBuild(x); }, &why)); std::printf("  the circle moved: %s\n", why.substr(0, 200).c_str()); }
  { TtSpec x = sp; x.seams[(size_t)line].c.p = x.seams[(size_t)line].c.p + v3(q(1, 1000), q(0), q(0)); CHECK(throwsBool([&] { ttBuild(x); }, &why)); std::printf("  the line where a face touches a rounding moved: %s\n", why.substr(0, 200).c_str()); }
  { TtSpec x = sp; x.seams[(size_t)line].c.d = x.seams[(size_t)line].c.d + v3(q(1, 1000), q(0), q(0)); CHECK(throwsBool([&] { ttBuild(x); }, &why)); std::printf("  the same line turned: %s\n", why.substr(0, 200).c_str()); }
  { TtSpec x = sp; x.forms[(size_t)cyl].cy.r2 = x.forms[(size_t)cyl].cy.r2 + q(1, 1000); bool threw = false; try { ttBuild(x); } catch (const BoolError& e) { threw = true; why = e.what(); } CHECK(threw); std::printf("  a rounding with another radius in its equation: %s\n", why.substr(0, 200).c_str()); }
  { TtSpec x = sp; x.forms[(size_t)cyl].cy.a = x.forms[(size_t)cyl].cy.a + v3(q(1, 1000), q(0), q(0)); bool threw = false; try { ttBuild(x); } catch (const BoolError& e) { threw = true; why = e.what(); } CHECK(threw); std::printf("  a rounding with another axis in its equation: %s\n", why.substr(0, 200).c_str()); }
  { TtSpec x = sp; x.seams.erase(x.seams.begin() + circ); CHECK(throwsBool([&] { ttBuild(x); }, &why)); std::printf("  the circle without its proof: %s\n", why.substr(0, 200).c_str()); }
}
static void testSkewReferees() {
  std::printf("[roundings whose axis is no rational unit vector: cut by planes, against slices (polygons; not the kernel)]\n"); std::mt19937 rng(20261212);
  pyrSolid({"pyramid 3-4-5, base 6 x 6, r = 1/2", Pyr{0.8, 0.6, 3, 0.5}, 1e-9}, rng, RANDOM_N);
  static const double tri[5][2] = {{0.8, 0.6}, {0.6, 0.8}, {12.0 / 13, 5.0 / 13}, {5.0 / 13, 12.0 / 13}, {15.0 / 17, 8.0 / 17}};
  for (int it = 0; it < 2; ++it) { const int t = (int)(rng() % 5); const double W = 2 + (double)(rng() % 9) / 4, r = W * tri[t][0] * (double)(1 + rng() % 4) / 16;
    char name[128]; std::snprintf(name, sizeof name, "pyramid, normals (%.4g, %.4g), base %g x %g, r = %g", tri[t][0], tri[t][1], 2 * W, 2 * W, r); pyrSolid({name, Pyr{tri[t][0], tri[t][1], W, r}, 1e-9}, rng, std::max(2, RANDOM_N / 2)); }
}
// ---- the ways on: the mesh, the file written and read again, the one entrance, Booleans with boxes
static double pyrInBox(PyrRef& ref, const double lo[3], const double hi[3]) {
  // (by the slices: the part under x = hi less the part under x = lo, for boxes that hold the solid in y and z)
  return ref.below(P3{1, 0, 0}, hi[0]) - ref.below(P3{1, 0, 0}, lo[0]);
}
static void testSkewDownstream() {
  std::printf("[roundings whose axis is no rational unit vector: the mesh, the file written and read again, the one entrance, Booleans with boxes]\n");
  const Pyr p{0.8, 0.6, 3, 0.5}; const std::string file = pyrFile(p); const Read rd = readText(file); CHECK(rd.ok); if (!rd.ok) { std::printf("  NOT READ: %s\n", rd.why.c_str()); return; }
  const TbSolid& T = rd.T; const double V = pyrVolume(p), v = vol(T); PyrRef ref{p, {}};
  { double err[2] = {0, 0}; size_t tris[2] = {0, 0}; bool ok = true;  // (convex: the mesh from below, nearer with more triangles)
    for (int k = 0; k < 2 && ok; ++k) { TbMesh M; try { M = tbMesh(T, k ? 16 : 8); } catch (const BoolError& e) { CHECK(false); std::printf("  no mesh: %s\n", e.what()); ok = false; break; }
      const TbMeshCheck c = tbMeshCheck(M); CHECK(c.closed && c.open == 0 && c.degenerate == 0); CHECK(M.forced == 0); CHECK(c.volume <= v * (1 + 1e-12) && c.volume > 0.9 * v); err[k] = (v - c.volume) / v; tris[k] = M.tri.size() / 3; }
    if (ok) { CHECK(err[1] <= 0.35 * err[0] + 1e-12); std::printf("  mesh of %zu triangles: volume below by %.2e; %zu: %.2e\n", tris[0], err[0], tris[1], err[1]); } }
  { TbStepReport R; std::string text; bool wrote = true; try { text = tbWriteStep(T, "pyramid", &R); } catch (const BoolError& e) { wrote = false; CHECK(false); std::printf("  not written: %s\n", e.what()); }
    if (wrote) { CHECK(R.faces == 10 && R.solids == 1);
      const std::vector<LooseBrep> bs = readStep(text); TbSolid B; TbReadInfo info; const bool back = bs.size() == 1 && tbSolidOfBrepAny(bs[0], 1e-5, B, info); CHECK(back);
      if (back) { CHECK(tbCounts(B).faces == tbCounts(T).faces); CHECK(near(vol(B), v, 1e-9)); CHECK(twins(B) == twins(T)); }
      std::printf("  written (%zu faces, %zu edges, %zu vertices) and read again: %s, volume %.12f (before %.12f)\n", R.faces, R.edges, R.vertices, back ? ("read (" + info.via + ")").c_str() : (info.whyTangent + " / " + info.why).substr(0, 240).c_str(), back ? vol(B) : 0.0, v); } }
  { const std::vector<AnyRead> rs = anySolidsOfStep(file); CHECK(rs.size() == 1 && rs[0].ok); if (rs.size() == 1 && rs[0].ok) CHECK(near(anyVolume(rs[0].solid), V, 1e-9));
    const std::vector<TbRead> ts = tbSolidsOfStepAny(file); const bool one = ts.size() == 1 && ts[0].ok; CHECK(one);
    if (!one) std::printf("  the one entrance: not read as trimmed faces: %s / %s\n", ts.empty() ? "" : ts[0].tb.why.substr(0, 200).c_str(), ts.empty() ? "" : ts[0].tb.whyTangent.substr(0, 200).c_str());
    if (one) { const AnySolid A(ts[0].solid); const char* other = rs.size() == 1 && rs[0].ok ? (rs[0].solid.isTb() ? "trimmed faces" : rs[0].way.c_str()) : "refused"; CHECK(ts[0].tb.via == "tangent"); CHECK(near(anyVolume(A), V, 1e-9));
      const double dz = pyrH(p) / 2; double sum = -1, lo = -1;
      try { const std::array<AnySolid, 2> parts = anyCut(A, V3(q(0), q(0), q(1)), Q::fromDouble(dz)); lo = anyVolume(parts[0]); sum = lo + anyVolume(parts[1]); CHECK(near(sum, V, 1e-9)); CHECK(near(lo, pyrUnder(p, dz), 1e-9)); }
      catch (const BoolError& e) { CHECK(false); std::printf("  anyCut: %s: %s\n", std::string(e.stage).c_str(), e.what()); }
      // (a slab: the half space x < 3/8 is refused for the search's budget - below)
      const double blo[3] = {-1.0 / 3, -9, -1}, bhi[3] = {0.75, 9, 9}; const double rf = pyrInBox(ref, blo, bhi); double got[2] = {-1, -1};
      for (int kind = 0; kind < 2; ++kind) { const AnySolid B = kind ? AnySolid(tbBox(v3(q(-1, 3), q(-9), q(-1)), v3(q(3, 4), q(9), q(9)))) : AnySolid(toMixed(makeBox(q(-1, 3), q(-9), q(-1), q(3, 4), q(9), q(9))));
        try { got[kind] = anyVolume(anyBoolean(A, B, Op::Intersection)); CHECK(std::fabs(got[kind] - rf) <= 3e-6 * V); const double df = anyVolume(anyBoolean(A, B, Op::Difference)); CHECK(near(got[kind] + df, V, 1e-9)); }
        catch (const BoolError& e) { CHECK(false); std::printf("  anyBoolean with a box (%s): %s: %s\n", kind ? "trimmed faces" : "the engine so far", std::string(e.stage).c_str(), e.what()); } }
      std::printf("  the one entrance: read by the reader so far (%s) and as trimmed faces (%s), volume %.12f; cut at z = %g: below %.9f, the sum %.12f; the part with -1/3 < x < 3/4: %.9f / %.9f (slices %.9f)\n", other, ts[0].tb.via.c_str(), anyVolume(A), dz, lo, sum, got[0], got[1], rf); } }
  // Booleans with boxes: right (against the slices) or refused, never anything else
  { struct Bx { const char* name; Q lo[3], hi[3]; };
    const std::vector<Bx> bs = {
      {"the half space x < 3/8 (across two roundings, the ball and two faces)", {q(-9), q(-9), q(-1)}, {q(3, 8), q(9), q(9)}},
      {"the half space x < 1/2 (the plane touches the ball: degenerate)", {q(-9), q(-9), q(-1)}, {q(1, 2), q(9), q(9)}},
      {"a slab -1/3 < x < 3/4", {q(-1, 3), q(-9), q(-1)}, {q(3, 4), q(9), q(9)}},
      {"the half space x < 2 (across two roundings near the base)", {q(-9), q(-9), q(-1)}, {q(2), q(9), q(9)}},
      {"the half space x < 0 (through two corners of the ball's face: degenerate)", {q(-9), q(-9), q(-1)}, {q(0), q(9), q(9)}},
    };
    int solved = 0, refusedN = 0; std::map<std::string, int> why;
    for (const Bx& b : bs) {
      const TbSolid B = tbBox(V3(b.lo[0], b.lo[1], b.lo[2]), V3(b.hi[0], b.hi[1], b.hi[2])); const double vB = vol(B); double lo[3], hi[3]; for (int k = 0; k < 3; ++k) { lo[k] = b.lo[k].toDouble(); hi[k] = b.hi[k].toDouble(); }
      const double rf = pyrInBox(ref, lo, hi), want[3] = {rf, v - rf, v + vB - rf}; double got[3] = {-1, -1, -1}; const Op ops[3] = {Op::Intersection, Op::Difference, Op::Union};
      for (int k = 0; k < 3; ++k) { try { got[k] = vol(tbBoolean(T, B, ops[k])); ++solved; CHECK(std::fabs(got[k] - want[k]) <= 3e-6 * (v + vB)); } catch (const BoolError& e) { ++refusedN; ++why[e.what()]; CHECK(std::string(e.stage) != "internal"); } }
      if (got[0] >= 0 && got[1] >= 0) CHECK(near(got[0] + got[1], v, 1e-9));
      std::printf("  %s: common %.9f (slices %.9f), difference %.9f, union %.9f\n", b.name, got[0], rf, got[1], got[2]);
    }
    std::printf("  %d operations solved, %d refused\n", solved, refusedN); for (const auto& w : why) std::printf("    refused %d: %s\n", w.second, w.first.substr(0, 220).c_str());
    CHECK(solved >= 6);
  }
}
static void testSkew() {
  try { testSkewKnown(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testSkewDegenerate(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testSkewReferees(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testSkewDownstream(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
}
