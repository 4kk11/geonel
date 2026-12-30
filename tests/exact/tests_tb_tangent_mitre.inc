// tests_tb_tangent_mitre.inc — part of tests_tb_tangent.cpp (2026-12-09): the ridge between two roundings that ends
// where the two roundings touch each other (TbTouch::cross, TtSeam::cross).
//   Two cylinders of one radius whose axes meet touch one plane along two lines; the lines meet in a point X, and the
//   two cylinders touch each other there. Their common curve has a node at X - no vertex of three surfaces in general
//   position is to be had from it. The curve is two ellipses in the two planes that halve the angle of the axes; the
//   ridge is an arc of one of them. It is held as two halves, (cylinder 1, that plane) and (cylinder 2, that plane),
//   twins; ttProve proves from the equations that the arc lies on all three, and that the two cylinders cross along it
//   but for its ends.
// The solid: a prism over a convex polygon (from z = 0 to c) whose upper edges are all rounded with the radius r, the
// roundings mitred: every upper corner is such a point X, every ridge runs from it down to the upright edge.
// Known solutions (the volume in closed form), degenerate arrangements (a radius or an axis a little off; descriptions
// that say what is not so) and a referee that is not the kernel (slices across z: polygons).

struct MitrePoly { std::vector<std::array<double, 2>> n; std::vector<double> d; };  // the sides n_i . (x, y) = d_i: unit normals outwards, counter-clockwise
// the corner i: where the sides i - 1 and i meet, both moved inwards by s
static std::array<double, 2> mitreCorner(const MitrePoly& M, int i, double s) {
  const int N = (int)M.n.size(), j = (i + N - 1) % N; const double a = M.d[(size_t)j] - s, b = M.d[(size_t)i] - s;
  const double det = M.n[(size_t)j][0] * M.n[(size_t)i][1] - M.n[(size_t)j][1] * M.n[(size_t)i][0];
  return {(a * M.n[(size_t)i][1] - M.n[(size_t)j][1] * b) / det, (M.n[(size_t)j][0] * b - a * M.n[(size_t)i][0]) / det};
}
static double mitreInset(double c, double r, double z) { if (z <= c - r) return 0; const double w = z - (c - r); return r - std::sqrt(std::max(0.0, r * r - w * w)); }
static Poly2 mitreAt(const MitrePoly& M, double c, double r, double z) { Poly2 P; for (int i = 0; i < (int)M.n.size(); ++i) P.push_back(mitreCorner(M, i, mitreInset(c, r, z))); return P; }
// radOff: the radius of the rounding 0 in the file is r + radOff; axisOff: its axis is lifted by that much
static std::string mitreFile(const MitrePoly& M, double c, double r, double radOff = 0, double axisOff = 0) {
  Sf F; const int N = (int)M.n.size(); const P3 Z{0, 0, 1};
  auto K = [&](int i, double s, double z) { const std::array<double, 2> p = mitreCorner(M, i, s); return P3{p[0], p[1], z}; };
  std::vector<int> vb((size_t)N), vm((size_t)N), vt((size_t)N), bot((size_t)N), up((size_t)N), low((size_t)N), high((size_t)N), ridge((size_t)N);
  for (int i = 0; i < N; ++i) { vb[(size_t)i] = F.vertex(K(i, 0, 0)); vm[(size_t)i] = F.vertex(K(i, 0, c - r)); vt[(size_t)i] = F.vertex(K(i, r, c)); }
  for (int i = 0; i < N; ++i) { const int j = (i + 1) % N;
    bot[(size_t)i] = F.edge(vb[(size_t)i], vb[(size_t)j], F.line(K(i, 0, 0), K(j, 0, 0)));
    up[(size_t)i] = F.edge(vb[(size_t)i], vm[(size_t)i], F.line(K(i, 0, 0), K(i, 0, c - r)));
    low[(size_t)i] = F.edge(vm[(size_t)i], vm[(size_t)j], F.line(K(i, 0, c - r), K(j, 0, c - r)));
    high[(size_t)i] = F.edge(vt[(size_t)i], vt[(size_t)j], F.line(K(i, r, c), K(j, r, c)));
    // (the ridge at the corner i: a quarter of an ellipse round the point where the two axes meet, from the upright edge up to the top)
    const P3 O = K(i, r, c - r), u = sub3(K(i, 0, c - r), O);
    ridge[(size_t)i] = F.edge(vm[(size_t)i], vt[(size_t)i], F.add("ELLIPSE(''," + F.ref(F.axis(O, crossP(u, Z), u)) + "," + num(lenP(u)) + "," + num(r) + ")")); }
  std::vector<int> faces;
  { Sf::Loop l; for (int i = N - 1; i >= 0; --i) l.push_back({bot[(size_t)i], false}); faces.push_back(F.face(F.plane(P3{0, 0, 0}, P3{0, 0, -1}), true, {l})); }
  { Sf::Loop l; for (int i = 0; i < N; ++i) l.push_back({high[(size_t)i], true}); faces.push_back(F.face(F.plane(P3{0, 0, c}, Z), true, {l})); }
  for (int i = 0; i < N; ++i) { const int j = (i + 1) % N; const P3 a = K(i, r, c - r), b = K(j, r, c - r);
    faces.push_back(F.face(F.plane(K(i, 0, 0), P3{M.n[(size_t)i][0], M.n[(size_t)i][1], 0}), true, {{{bot[(size_t)i], true}, {up[(size_t)j], true}, {low[(size_t)i], false}, {up[(size_t)i], false}}}));
    const P3 o{a[0], a[1], a[2] + (i == 0 ? axisOff : 0)};
    faces.push_back(F.face(F.cylinder(o, sub3(b, a), r + (i == 0 ? radOff : 0)), true, {{{low[(size_t)i], true}, {ridge[(size_t)j], true}, {high[(size_t)i], false}, {ridge[(size_t)i], false}}})); }
  return F.solid(faces);
}
// The area of the polygon moved inwards by s is A0 - P s + K s^2 (P the length round it, K the sum of tan(half the
// turn) over the corners); with s = r (1 - cos t), dz = r cos t dt over the rounded part:
//   V = A0 c - P r^2 (1 - pi/4) + K r^3 (5/3 - pi/2).
static double mitreVolume(const MitrePoly& M, double c, double r) {
  const int N = (int)M.n.size(); double A0 = 0, P = 0, K = 0;
  for (int i = 0; i < N; ++i) { const int j = (i + 1) % N, h = (i + N - 1) % N; const std::array<double, 2> p = mitreCorner(M, i, 0), q2 = mitreCorner(M, j, 0);
    A0 += (p[0] * q2[1] - p[1] * q2[0]) / 2; P += std::hypot(q2[0] - p[0], q2[1] - p[1]);
    const double cs = M.n[(size_t)h][0] * M.n[(size_t)i][0] + M.n[(size_t)h][1] * M.n[(size_t)i][1]; K += std::tan(std::acos(std::max(-1.0, std::min(1.0, cs))) / 2); }
  return A0 * c - P * r * r * (1 - PI / 4) + K * r * r * r * (5.0 / 3 - PI / 2);
}
static double mitreBelow(const MitrePoly& M, double c, double r, const P3& n, double d) {
  auto at = [&](double z) { return mitreAt(M, c, r, z); };
  // (the outline moves like a square root under the top: the heights there by t with z = c - r + r sin t, in pieces)
  double V = slicesBelow(at, 0, c - r, n, d); const int parts = 24;
  for (int k = 0; k < parts; ++k) V += slicesBelow(at, c - r + r * std::sin(PI / 2 * k / parts), c - r + r * std::sin(PI / 2 * (k + 1) / parts), n, d);
  return V;
}
static MitrePoly mitreRect(double a, double b) { return MitrePoly{{{1, 0}, {0, 1}, {-1, 0}, {0, -1}}, {a, b, a, b}}; }
// a pentagon whose sides have rational unit normals (3-4-5), no two at a right angle but for the last
static MitrePoly mitrePenta() { return MitrePoly{{{1, 0}, {0.6, 0.8}, {-0.8, 0.6}, {-1, 0}, {0, -1}}, {2, 2.5, 2.5, 2, 2}}; }
static MitrePoly mitreRegular(int N, double a, double turn) { MitrePoly M; for (int i = 0; i < N; ++i) { const double t = turn + 2 * PI * i / N; M.n.push_back({std::cos(t), std::sin(t)}); M.d.push_back(a); } return M; }

struct MitreCase { const char* name; MitrePoly M; double c, r, eps; bool must; };  // must: has to be read (else: read rightly, or refused - both are said)
static bool mitreSolid(const MitreCase& mc, std::mt19937& rng, int planesN) {
  const double t0 = now(); const int N = (int)mc.M.n.size(); const Read r = readText(mitreFile(mc.M, mc.c, mc.r));
  if (!r.ok) { if (mc.must) CHECK(r.ok); CHECK(r.why.find("THROWN (internal)") == std::string::npos); std::printf("  %s: %s: %s\n", mc.name, mc.must ? "NOT READ" : "refused", r.why.substr(0, 260).c_str()); return false; }
  const double V = mitreVolume(mc.M, mc.c, mc.r), v = vol(r.T); const TbCounts cn = tbCounts(r.T); size_t crossN = 0; for (const auto& kv : r.T.touch) if (kv.second.cross) ++crossN;
  CHECK(near(v, V, mc.eps)); CHECK(cn.faces == (size_t)(2 * N + 2)); CHECK(twins(r.T) == (size_t)(3 * N)); CHECK(crossN == (size_t)N); CHECK(tbVolume(r.T).spread() < 1e-9 * V);
  std::printf("  %s: %zu faces, %zu edges, %zu vertices, %zu pairs of halves (%zu ridges held as halves); volume %.12f, expected %.12f", mc.name, cn.faces, cn.edges, cn.vertices, twins(r.T), crossN, v, V);
  if (planesN == 0) { std::printf("  (%.1f s)\n", now() - t0); return true; }
  auto ri = [&](int lo, int hi) { return (int)(lo + (int)(rng() % (unsigned)(hi - lo + 1))); };
  int cut = 0, refused = 0; double worstSum = 0, worstRef = 0; std::map<std::string, int> why; std::vector<std::pair<P3, double>> pls;
  const std::array<double, 2> k0 = mitreCorner(mc.M, 0, mc.r);
  pls.push_back({P3{0, 0, 1}, mc.c - mc.r / 2});  // (across every rounding and every ridge)
  pls.push_back({P3{mc.M.n[0][0], mc.M.n[0][1], 0}, mc.M.d[0] - mc.r / 2});  // (along the rounding 0, across two ridges)
  pls.push_back({P3{0, 0, 1}, mc.c - mc.r});  // (through the lower ends of all the ridges: where the roundings touch the sides)
  pls.push_back({P3{1, 2, 3}, k0[0] + 2 * k0[1] + 3 * mc.c});  // (through an upper corner: the point where two roundings touch)
  for (int it = 0; it < planesN; ++it) { P3 nn{(double)ri(-4, 4), (double)ri(-4, 4), (double)ri(-4, 4)}; if (nn[0] == 0 && nn[1] == 0 && nn[2] == 0) nn = P3{1, 2, 3};
    const std::array<double, 2> k = mitreCorner(mc.M, ri(0, N - 1), mc.r * ri(0, 97) / 97.0); const P3 x{k[0] * ri(60, 100) / 100.0, k[1] * ri(60, 100) / 100.0, mc.c - mc.r * ri(0, 150) / 100.0}; pls.push_back({nn, dotP(nn, x)}); }
  for (const auto& pl : pls) {
    const V3 n(Q::fromDouble(pl.first[0]), Q::fromDouble(pl.first[1]), Q::fromDouble(pl.first[2])); const Q d = Q::fromDouble(pl.second); std::array<TbSolid, 2> p;
    try { p = tbCut(r.T, n, d); } catch (const BoolError& e) { CHECK(std::string(e.stage) == "unsupported"); ++refused; ++why[e.what()]; continue; }
    ++cut; const double lo = vol(p[0]), hi = vol(p[1]); worstSum = std::max(worstSum, std::fabs(lo + hi - v)); CHECK(near(lo + hi, v, 1e-9));
    const P3 nd{n[0].toDouble(), n[1].toDouble(), n[2].toDouble()}; const double ref = mitreBelow(mc.M, mc.c, mc.r, nd, d.toDouble());
    worstRef = std::max(worstRef, std::fabs(lo - ref)); CHECK(std::fabs(lo - ref) <= 3e-6 * V);
    if (std::fabs(lo - ref) > 3e-6 * V) std::printf("\n    the plane (%g %g %g) . x = %g: below %.9f, by slices %.9f", nd[0], nd[1], nd[2], d.toDouble(), lo, ref);
  }
  std::printf("; %d planes cut, %d refused, worst sum %.2g, worst against the slices %.2g  (%.1f s)\n", cut, refused, worstSum, worstRef, now() - t0);
  for (const auto& w : why) std::printf("    refused %d: %s\n", w.second, w.first.substr(0, 200).c_str());
  // the first two planes are in general position and have to cut; of the four planes above two go through points where the
  // cut is refused, so "half of all" is asked only when there are enough random planes (with RANDOM_N=2 a block had 2 cut of 6)
  CHECK(cut >= 2); if (planesN >= 8) CHECK(2 * cut >= (int)pls.size());
  return true;
}
static void testMitreKnown() {
  std::printf("[the ridge between two roundings that ends where they touch (two halves in the plane between the axes): known solutions]\n"); std::mt19937 rng(20261209);
  CHECK(near(mitreVolume(mitreRect(2, 2), 3, 1), 48 - 16 * (1 - PI / 4) + 4 * (5.0 / 3 - PI / 2), 1e-14));
  mitreSolid({"square block, its four upper edges rounded and mitred", mitreRect(2, 2), 3, 1, 1e-9, true}, rng, 0);
  mitreSolid({"oblong block, a small radius", mitreRect(3, 1.5), 2, 0.25, 1e-9, true}, rng, 0);
  mitreSolid({"oblong block, the rounding nearly as high as the block and as wide as half of it", mitreRect(2.5, 1.125), 1.25, 1, 1e-9, true}, rng, 0);
  mitreSolid({"block over a pentagon (rational unit normals; no right angles but two)", mitrePenta(), 2, 0.5, 1e-9, false}, rng, 0);
  mitreSolid({"block over a regular hexagon (the directions of the file are no rational unit vectors)", mitreRegular(6, 2, 0.3), 2, 0.5, 1e-7, false}, rng, 0);
  mitreSolid({"block over a regular triangle", mitreRegular(3, 2, 0.1), 2, 0.5, 1e-7, false}, rng, 0);
}
static void testMitreDegenerate() {
  std::printf("[the ridge between two roundings: degenerate arrangements, and what is refused]\n"); const MitrePoly M = mitreRect(2, 2); const double V = mitreVolume(M, 3, 1);
  // the radius of one rounding, or the height of its axis, a hair off in the file: the axis is put right; the radius is
  // put right when the file's number is a rounding of the other's (1e-12), and refused when it is another number (3e-11:
  // the two radii are then two numbers, and the ridge of two radii is no plane curve). Off by more: refused. Never a
  // solid with another volume.
  for (int what = 0; what < 2; ++what) for (double off : {1e-12, -3e-11, 1e-3, -2e-3}) {
    const Read r = readText(what ? mitreFile(M, 3, 1, 0, off) : mitreFile(M, 3, 1, off)); const bool small = std::fabs(off) < 1e-9;
    CHECK(r.why.find("THROWN (internal)") == std::string::npos); if (!small) CHECK(!r.ok); else if (what || std::fabs(off) < 2e-12) CHECK(r.ok); if (r.ok) CHECK(near(vol(r.T), V, 1e-9));
    std::printf("  %s of one rounding off by %g in the file: %s\n", what ? "the axis" : "the radius", off, r.ok ? "read, the volume as it should be" : r.why.substr(0, 200).c_str()); }
  // descriptions that say what is not so
  const std::vector<LooseBrep> bs = readStep(mitreFile(M, 3, 1)); TtSpec sp; std::string why; const bool ok = bs.size() == 1 && ttSpecOfBrep(bs[0], 1e-5 * 7, sp, why); CHECK(ok);
  if (!ok) { std::printf("  no description: %s\n", why.c_str()); return; }
  int ridge = -1, tangent = -1; for (size_t k = 0; k < sp.seams.size(); ++k) { if (sp.seams[k].cross && ridge < 0) ridge = (int)k; if (!sp.seams[k].cross && tangent < 0) tangent = (int)k; }
  CHECK(ridge >= 0 && tangent >= 0); if (ridge < 0 || tangent < 0) return;
  auto pairOf = [&](const TtSeam& s) { return std::make_pair(std::min(s.sa, s.sb), std::max(s.sa, s.sb)); };
  { const TbSolid T = ttBuild(sp); CHECK(near(vol(T), V, 1e-9)); }
  { TtSpec x = sp; x.seams[(size_t)ridge].cross = false; CHECK(throwsBool([&] { ttBuild(x); }, &why)); std::printf("  a ridge said to be a tangent edge (the proof): %s\n", why.substr(0, 200).c_str()); }
  { TtSpec x = sp; x.seams[(size_t)ridge].cross = false; x.tb.touch[pairOf(x.seams[(size_t)ridge])].cross = false; CHECK(throwsBool([&] { ttBuild(x); }, &why)); std::printf("  a ridge said to be a tangent edge (the proof and the solid): %s\n", why.substr(0, 200).c_str()); }
  { TtSpec x = sp; x.seams[(size_t)tangent].cross = true; x.tb.touch[pairOf(x.seams[(size_t)tangent])].cross = true; x.tb.touch[pairOf(x.seams[(size_t)tangent])].only = false; CHECK(throwsBool([&] { ttBuild(x); }, &why)); std::printf("  a tangent edge said to be a ridge: %s\n", why.substr(0, 200).c_str()); }
  { TtSpec x = sp; TbTouch& t = x.tb.touch[pairOf(x.seams[(size_t)ridge])]; t.nn = -t.nn; CHECK(throwsBool([&] { ttBuild(x); }, &why)); std::printf("  the two halves of a ridge said to run against each other: %s\n", why.substr(0, 200).c_str()); }
  { TtSpec x = sp; x.seams[(size_t)ridge].c.p = x.seams[(size_t)ridge].c.p + v3(q(0), q(0), q(1, 1000)); CHECK(throwsBool([&] { ttBuild(x); }, &why)); std::printf("  the curve of a ridge moved: %s\n", why.substr(0, 200).c_str()); }
  { TtSpec x = sp; x.seams[(size_t)ridge].c.d = x.seams[(size_t)ridge].c.d * q(1001, 1000); CHECK(throwsBool([&] { ttBuild(x); }, &why)); std::printf("  the curve of a ridge a little longer: %s\n", why.substr(0, 200).c_str()); }
  { TtSpec x = sp; x.seams.erase(x.seams.begin() + ridge); CHECK(throwsBool([&] { ttBuild(x); }, &why)); std::printf("  a ridge without its proof: %s\n", why.substr(0, 200).c_str()); }
  { TtSpec x = sp; x.tb.touch.erase(pairOf(x.seams[(size_t)ridge])); bool threw = false; try { ttBuild(x); } catch (const BoolError& e) { threw = true; why = e.what(); } CHECK(threw); std::printf("  a ridge held as two halves, not said in the solid: %s\n", why.substr(0, 200).c_str()); }
  { TtSpec x = sp; TtForm& f = x.forms[(size_t)x.seams[(size_t)ridge].sa]; CHECK(f.kind == 1); f.cy.r2 = f.cy.r2 + q(1, 1000); bool threw = false; try { ttBuild(x); } catch (const BoolError& e) { threw = true; why = e.what(); } CHECK(threw); std::printf("  one of the two roundings of a ridge with another radius in its equation: %s\n", why.substr(0, 200).c_str()); }
}
static void testMitreReferees() {
  std::printf("[the ridge between two roundings: cut by planes, against slices (polygons; not the kernel)]\n"); std::mt19937 rng(20261210);
  mitreSolid({"square block, r = 1", mitreRect(2, 2), 3, 1, 1e-9, true}, rng, RANDOM_N);
  // (families: the sizes, the height and the radius drawn)
  for (int it = 0; it < 3; ++it) { const double a = 1 + (double)(rng() % 9) / 4, b = 1 + (double)(rng() % 9) / 4, r = std::min(a, b) * (double)(1 + rng() % 6) / 8, c = r * (double)(4 + rng() % 9) / 4;
    char name[128]; std::snprintf(name, sizeof name, "block %g x %g x %g, r = %g", 2 * a, 2 * b, c, r); mitreSolid({name, mitreRect(a, b), c, r, 1e-9, true}, rng, std::max(2, RANDOM_N / 2)); }
}
// ---- the ways on from a solid with ridges held as two halves: the mesh, the file written and read again, the one
// entrance (tb_any.hpp), Booleans with boxes (tb_boolean.hpp - which reads of TbTouch only `only`, never set for a
// ridge). The referee of the Booleans: slices again, the polygon clipped by the box.
static Poly2 mitreClip(const Poly2& P, double a, double b, double c) {  // the part with a x + b y <= c
  Poly2 R; const size_t n = P.size();
  for (size_t i = 0; i < n; ++i) { const auto p = P[i], q2 = P[(i + 1) % n]; const double fp = a * p[0] + b * p[1] - c, fq = a * q2[0] + b * q2[1] - c;
    if (fp <= 0) R.push_back(p);
    if ((fp < 0 && fq > 0) || (fp > 0 && fq < 0)) { const double t = fp / (fp - fq); R.push_back({p[0] + (q2[0] - p[0]) * t, p[1] + (q2[1] - p[1]) * t}); } }
  return R;
}
static double mitreInBox(const MitrePoly& M, double c, double r, const double lo[3], const double hi[3]) {
  auto area = [&](double z) { Poly2 P = mitreAt(M, c, r, z); P = mitreClip(P, 1, 0, hi[0]); P = mitreClip(P, -1, 0, -lo[0]); P = mitreClip(P, 0, 1, hi[1]); P = mitreClip(P, 0, -1, -lo[1]); if (P.size() < 3) return 0.0;
    double A = 0; for (size_t i = 0; i < P.size(); ++i) { const auto p = P[i], q2 = P[(i + 1) % P.size()]; A += p[0] * q2[1] - p[1] * q2[0]; } return A / 2; };
  static const double gx[5] = {-0.9061798459386640, -0.5384693101056831, 0, 0.5384693101056831, 0.9061798459386640}, gw[5] = {0.2369268850561891, 0.4786286704993665, 0.5688888888888889, 0.4786286704993665, 0.2369268850561891};
  std::vector<double> zs{0.0, c - r}; const int parts = 200; for (int k = 1; k <= parts; ++k) zs.push_back(c - r + r * std::sin(PI / 2 * k / parts));
  double V = 0;
  for (size_t k = 0; k + 1 < zs.size(); ++k) { const double z0 = std::max(zs[k], lo[2]), z1 = std::min(zs[k + 1], hi[2]); if (!(z0 < z1)) continue; const int N = 40;
    for (int i = 0; i < N; ++i) for (int g = 0; g < 5; ++g) V += area(z0 + (z1 - z0) * (i + 0.5 + 0.5 * gx[g]) / N) * gw[g] * 0.5 * (z1 - z0) / N; }
  return V;
}
static size_t crossOf(const TbSolid& T) { size_t n = 0; for (const auto& kv : T.touch) if (kv.second.cross) ++n; return n; }
static void testMitreDownstream() {
  std::printf("[the ridge between two roundings: the mesh, the file written and read again, the one entrance, Booleans with boxes]\n");
  struct Sh { const char* name; MitrePoly M; double c, r; };
  const std::vector<Sh> shapes = {{"square block", mitreRect(2, 2), 3, 1}, {"block over a pentagon", mitrePenta(), 2, 0.5}};
  for (const Sh& sh : shapes) {
    const int N = (int)sh.M.n.size(); const std::string file = mitreFile(sh.M, sh.c, sh.r); const Read rd = readText(file); CHECK(rd.ok); if (!rd.ok) { std::printf("  %s: NOT READ: %s\n", sh.name, rd.why.c_str()); continue; }
    const TbSolid& T = rd.T; const double V = mitreVolume(sh.M, sh.c, sh.r), v = vol(T);
    // the mesh: closed, and (the solid is convex, the points of the mesh lie on its faces) its volume from below, nearer with more triangles
    { double err[2] = {0, 0}; size_t tris[2] = {0, 0}; bool ok = true;
      for (int k = 0; k < 2 && ok; ++k) { TbMesh M; try { M = tbMesh(T, k ? 16 : 8); } catch (const BoolError& e) { CHECK(false); std::printf("  %s: no mesh: %s\n", sh.name, e.what()); ok = false; break; }
        const TbMeshCheck c = tbMeshCheck(M); CHECK(c.closed && c.open == 0 && c.degenerate == 0); CHECK(M.face.size() == M.tri.size() / 3); CHECK(M.forced == 0); CHECK(c.volume <= v * (1 + 1e-12) && c.volume > 0.9 * v); err[k] = (v - c.volume) / v; tris[k] = M.tri.size() / 3; }
      if (ok) { CHECK(err[1] <= 0.35 * err[0] + 1e-12); std::printf("  %s: mesh of %zu triangles: volume below by %.2e; %zu: %.2e\n", sh.name, tris[0], err[0], tris[1], err[1]); } }
    // written and read again (by the one entrance): the same faces, the same volume, the ridges held as halves again
    { TbStepReport R; std::string text; bool wrote = true; try { text = tbWriteStep(T, "mitre", &R); } catch (const BoolError& e) { wrote = false; CHECK(false); std::printf("  %s: not written: %s\n", sh.name, e.what()); }
      if (wrote) { CHECK(R.faces == (size_t)(2 * N + 2) && R.edges == (size_t)(5 * N) && R.vertices == (size_t)(3 * N) && R.solids == 1); CHECK(R.curves[2] == (size_t)N);  // (every ridge one edge on an ellipse)
        const std::vector<LooseBrep> bs = readStep(text); TbSolid B; TbReadInfo info; const bool back = bs.size() == 1 && tbSolidOfBrepAny(bs[0], 1e-5, B, info); CHECK(back);
        if (back) { CHECK(info.via == "tangent"); CHECK(tbCounts(B).faces == tbCounts(T).faces); CHECK(near(vol(B), v, 1e-9)); CHECK(crossOf(B) == (size_t)N); CHECK(twins(B) == twins(T)); }
        std::printf("  %s: written (%zu faces, %zu edges, %zu vertices, %zu ellipses; curves off by %.1e of the size at most) and read again: %s, volume %.12f (before %.12f)\n", sh.name, R.faces, R.edges, R.vertices, R.curves[2], std::max(R.splineError, R.conicError) / R.size, back ? "read" : (info.whyTangent + " / " + info.why).substr(0, 200).c_str(), back ? vol(B) : 0.0, v); } }
    // the one entrance: the file, a cut, a Boolean with a box of either kind of solid
    // (anySolidsOfStep takes the reader so far first, and that one reads this file - planes and cylinders: the other engine, its volume one more referee.
    //  tbSolidsOfStepAny reads it as trimmed faces)
    { const std::vector<AnyRead> rs = anySolidsOfStep(file); CHECK(rs.size() == 1 && rs[0].ok); if (rs.size() == 1 && rs[0].ok) { CHECK(near(anyVolume(rs[0].solid), V, 1e-9)); if (!rs[0].solid.isTb()) CHECK(near(anyVolume(rs[0].solid), v, 1e-9)); }
      const std::vector<TbRead> ts = tbSolidsOfStepAny(file); const bool one = ts.size() == 1 && ts[0].ok; CHECK(one);
      if (!one) std::printf("  %s: the one entrance: not read as trimmed faces: %s / %s\n", sh.name, ts.empty() ? "" : ts[0].tb.why.substr(0, 200).c_str(), ts.empty() ? "" : ts[0].tb.whyTangent.substr(0, 200).c_str());
      if (one) { const AnySolid A(ts[0].solid); const TbReadInfo& ti = ts[0].tb; const char* other = rs.size() == 1 && rs[0].ok ? (rs[0].solid.isTb() ? "trimmed faces" : rs[0].way.c_str()) : "refused"; CHECK(ti.via == "tangent"); CHECK(near(anyVolume(A), V, 1e-9)); CHECK(crossOf(A.tb()) == (size_t)N); CHECK(tbCounts(A.tb()).faces == tbCounts(T).faces);
        const P3 nz{0, 0, 1}; const double dz = sh.c - sh.r / 2; double sum = -1, lo = -1;
        try { const std::array<AnySolid, 2> p = anyCut(A, V3(q(0), q(0), q(1)), Q::fromDouble(dz)); lo = anyVolume(p[0]); sum = lo + anyVolume(p[1]); CHECK(near(sum, V, 1e-9)); CHECK(std::fabs(lo - mitreBelow(sh.M, sh.c, sh.r, nz, dz)) <= 3e-6 * V); }
        catch (const BoolError& e) { CHECK(false); std::printf("  %s: anyCut: %s: %s\n", sh.name, std::string(e.stage).c_str(), e.what()); }
        const double blo[3] = {-9, -9, -1}, bhi[3] = {0.5, 9, 9}; const double ref = mitreInBox(sh.M, sh.c, sh.r, blo, bhi); double got[2] = {-1, -1};
        for (int kind = 0; kind < 2; ++kind) { const AnySolid B = kind ? AnySolid(tbBox(v3(q(-9), q(-9), q(-1)), v3(q(1, 2), q(9), q(9)))) : AnySolid(toMixed(makeBox(q(-9), q(-9), q(-1), q(1, 2), q(9), q(9))));
          try { got[kind] = anyVolume(anyBoolean(A, B, Op::Intersection)); CHECK(std::fabs(got[kind] - ref) <= 3e-6 * V); const double df = anyVolume(anyBoolean(A, B, Op::Difference)); CHECK(near(got[kind] + df, V, 1e-9)); }
          catch (const BoolError& e) { CHECK(false); std::printf("  %s: anyBoolean with a box (%s): %s: %s\n", sh.name, kind ? "trimmed faces" : "the engine so far", std::string(e.stage).c_str(), e.what()); } }
        std::printf("  %s: the one entrance: read by the reader so far (%s) and as trimmed faces (%s), volume %.12f; cut at z = %g: below %.9f, the sum %.12f; the part with x < 1/2: %.9f / %.9f (slices %.9f)\n", sh.name, other, ti.via.c_str(), anyVolume(A), dz, lo, sum, got[0], got[1], ref); } }
  }
  // Booleans of the square block with boxes: right (against the slices) or refused, never anything else
  { const MitrePoly M = mitreRect(2, 2); const double c = 3, r = 1; const Read rd = readText(mitreFile(M, c, r)); CHECK(rd.ok); if (!rd.ok) return; const TbSolid& A = rd.T; const double vA = vol(A);
    struct Bx { const char* name; Q lo[3], hi[3]; bool must; };
    const std::vector<Bx> bs = {
      {"the half space x < 1/2 (across two roundings and the top)", {q(-5), q(-5), q(-1)}, {q(1, 2), q(5), q(5)}, true},
      {"a box over one upper corner (a point where two roundings touch, and its ridge)", {q(1, 2), q(1, 3), q(3, 2)}, {q(5), q(5), q(5)}, true},
      {"a slab across all four ridges and roundings", {q(-5), q(-5), q(9, 4)}, {q(5), q(5), q(11, 4)}, true},
      {"a box inside, up through the top between the roundings", {q(-1, 2), q(-1, 3), q(1)}, {q(1, 2), q(2, 3), q(5)}, false},
      {"a box across one ridge, off the plane of the ridge", {q(5, 4), q(11, 8), q(9, 4)}, {q(5), q(5), q(14, 5)}, false},
      {"a box inside the block, its upright edges through the points where roundings touch (degenerate)", {q(-1), q(-1), q(-1)}, {q(1), q(1), q(5, 2)}, false},
      {"the face x = 1 through two of the points where roundings touch (degenerate)", {q(-5), q(-5), q(-1)}, {q(1), q(5), q(5)}, false},
      {"an upright edge of the box through a ridge (degenerate)", {q(3, 2), q(3, 2), q(1)}, {q(5), q(5), q(5)}, false},
    };
    int solved = 0, refusedN = 0; std::map<std::string, int> why;
    for (const Bx& b : bs) {
      const TbSolid B = tbBox(V3(b.lo[0], b.lo[1], b.lo[2]), V3(b.hi[0], b.hi[1], b.hi[2])); const double vB = vol(B); double lo[3], hi[3]; for (int k = 0; k < 3; ++k) { lo[k] = b.lo[k].toDouble(); hi[k] = b.hi[k].toDouble(); }
      const double ref = mitreInBox(M, c, r, lo, hi), want[3] = {ref, vA - ref, vA + vB - ref}; double v[3] = {-1, -1, -1}; const Op ops[3] = {Op::Intersection, Op::Difference, Op::Union};
      for (int k = 0; k < 3; ++k) { try { v[k] = vol(tbBoolean(A, B, ops[k])); ++solved; CHECK(std::fabs(v[k] - want[k]) <= 3e-6 * vA); } catch (const BoolError& e) { ++refusedN; ++why[e.what()]; CHECK(std::string(e.stage) != "internal"); if (b.must) CHECK(false); } }
      if (v[0] >= 0 && v[1] >= 0) CHECK(near(v[0] + v[1], vA, 1e-9));
      std::printf("  %s: common %.9f (slices %.9f), difference %.9f, union %.9f\n", b.name, v[0], ref, v[1], v[2]);
    }
    std::printf("  %d operations solved, %d refused\n", solved, refusedN); for (const auto& w : why) std::printf("    refused %d: %s\n", w.second, w.first.substr(0, 220).c_str());
    CHECK(solved >= 9);
  }
}
static void testMitre() {
  try { testMitreKnown(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testMitreDegenerate(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testMitreReferees(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testMitreDownstream(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
}
