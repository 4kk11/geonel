// tests_tb_tangent_touchcorner.inc — part of tests_tb_tangent.cpp (2026-12-18): a corner of a face between two edges
// whose other surfaces touch there, where the file gives the vertex a little off the line of touching
// (step_tb_tangent.hpp, touchCornerPass: the second reading of ttSolidOfBrep; docs/DESIGN.md, "なめらかにつながる角").
//   A block [0, L] x [0, W] x [0, H] with the edge along y at x = 0, z = H rounded (radius r): the top and the side
//   touch the rounding cylinder along two lines, and the two ends cut all three. In each end the corner between "the
//   end's line in the top" and "the end's arc on the cylinder" is a corner whose two other surfaces touch. The file
//   gives the four ends of the two tangent edges moved by an angle th round the cylinder's axis (th > 0: along the
//   cylinder; th < 0: along the plane) - on both surfaces within r th^2 / 2, off the line by r |th|. The determinant
//   of the three normals there is about |th|: above 1e-6 the reader so far gave the three surfaces themselves as the
//   corner, and tbBuild refused the solid ("two of the three curves touch").
//   The far end is the plane y = W + s x (end 0), or a cylinder round a vertical axis (end 1: the shape of the real
//   parts - a rounding that runs into a cylinder; its curve on the rounding is given in cubic pieces).
// Known solutions (the volume in closed form / by Gauss's rule over the section - neither enters the solid),
// degenerate arrangements (th = 0, th at the two sides of 1e-6, a vertex far off: refused; the switch) and referees
// that are not this reading: the same solid from the file with th = 0 (read at the first reading), cuts against the
// sum and against the cuts of that solid.

struct TC { double L, W, H, r; int end; double s, R; double th[4]; };  // th: the near end's vertex of the top's tangent line, the far end's; of the side's, near and far
static double tcYEnd(const TC& c, double x) { if (c.end == 0) return c.W + c.s * x; const double cx = c.L / 2, cy = c.W - std::sqrt(c.R * c.R - cx * cx); return cy + std::sqrt(c.R * c.R - (x - cx) * (x - cx)); }
static double tcDYEnd(const TC& c, double x) { if (c.end == 0) return c.s; const double cx = c.L / 2; return -(x - cx) / std::sqrt(c.R * c.R - (x - cx) * (x - cx)); }
// the vertex of the tangent line of the top (side = 0) / of the side (side = 1), moved by th; y is put by `far`
static P3 tcVertex(const TC& c, int side, bool far, double th) {
  double x, z;
  if (side == 0) { if (th >= 0) { x = c.r - c.r * std::sin(th); z = c.H - c.r + c.r * std::cos(th); } else { x = c.r - c.r * th; z = c.H; } }
  else { if (th >= 0) { x = c.r - c.r * std::cos(th); z = c.H - c.r + c.r * std::sin(th); } else { x = 0; z = c.H - c.r + c.r * th; } }
  return P3{x, far ? tcYEnd(c, x) : 0.0, z};
}
static std::string tcFile(const TC& c) {
  Sf F; const double L = c.L, W = c.W, H = c.H, r = c.r; const double yL = tcYEnd(c, L), y0 = tcYEnd(c, 0);
  const int A0 = F.vertex(P3{0, 0, 0}), A1 = F.vertex(P3{L, 0, 0}), A2 = F.vertex(P3{L, 0, H}), A3 = F.vertex(tcVertex(c, 0, false, c.th[0])), A4 = F.vertex(tcVertex(c, 1, false, c.th[2]));
  const P3 pB3 = tcVertex(c, 0, true, c.th[1]), pB4 = tcVertex(c, 1, true, c.th[3]);
  const int B0 = F.vertex(P3{0, y0, 0}), B1 = F.vertex(P3{L, yL, 0}), B2 = F.vertex(P3{L, yL, H}), B3 = F.vertex(pB3), B4 = F.vertex(pB4);
  auto ln = [&](int a, int b, const P3& pa, const P3& pb) { return F.edge(a, b, F.line(pa, pb)); };
  const P3 pA3 = tcVertex(c, 0, false, c.th[0]), pA4 = tcVertex(c, 1, false, c.th[2]);
  const int eBx0 = ln(A0, B0, P3{0, 0, 0}, P3{0, y0, 0}), eBxL = ln(A1, B1, P3{L, 0, 0}, P3{L, yL, 0}), eBnear = ln(A0, A1, P3{0, 0, 0}, P3{L, 0, 0});
  const int eLnear = ln(A1, A2, P3{L, 0, 0}, P3{L, 0, H}), eLfar = ln(B1, B2, P3{L, yL, 0}, P3{L, yL, H}), eLtop = ln(A2, B2, P3{L, 0, H}, P3{L, yL, H});
  const int eTnear = ln(A2, A3, P3{L, 0, H}, pA3), eTanTop = ln(A3, B3, pA3, pB3), eTanSide = ln(A4, B4, pA4, pB4), eSnear = ln(A4, A0, pA4, P3{0, 0, 0}), eSfar = ln(B4, B0, pB4, P3{0, y0, 0});
  const int eArcNear = F.edge(A3, A4, F.circle(P3{r, 0, H - r}, P3{0, -1, 0}, P3{0, 0, 1}, r));
  int eBfar, eTfar; std::vector<int> arcFar;  // arcFar: the far end's curve on the rounding, from B3 to B4, in one edge or in pieces
  int endSurf;
  if (c.end == 0) {
    eBfar = ln(B0, B1, P3{0, y0, 0}, P3{L, yL, 0}); eTfar = ln(B2, B3, P3{L, yL, H}, pB3);
    const P3 ctr{r, tcYEnd(c, r), H - r};
    if (c.s == 0) arcFar.push_back(F.edge(B3, B4, F.circle(ctr, P3{0, -1, 0}, P3{0, 0, 1}, r)));
    else arcFar.push_back(F.edge(B3, B4, F.add("ELLIPSE(''," + F.ref(F.axis(ctr, P3{c.s, -1, 0}, P3{1, c.s, 0})) + "," + num(r * std::sqrt(1 + c.s * c.s)) + "," + num(r) + ")")));
    endSurf = F.plane(P3{0, W, 0}, P3{-c.s, 1, 0});
  } else {
    const double cx = L / 2, cy = W - std::sqrt(c.R * c.R - cx * cx);
    eBfar = F.edge(B0, B1, F.circle(P3{cx, cy, 0}, P3{0, 0, -1}, P3{1, 0, 0}, c.R)); eTfar = F.edge(B2, B3, F.circle(P3{cx, cy, H}, P3{0, 0, 1}, P3{1, 0, 0}, c.R));
    // the curve of the two cylinders, by the angle round the rounding's axis: cubic pieces with the exact ends and tangents
    auto at = [&](double a) { const double x = r - r * std::sin(a); return P3{x, tcYEnd(c, x), H - r + r * std::cos(a)}; };
    auto tn = [&](double a) { const double x = r - r * std::sin(a), dx = -r * std::cos(a); return P3{dx, tcDYEnd(c, x) * dx, -r * std::sin(a)}; };
    const int n = 16; const double a0 = std::max(c.th[1], 0.0), a1 = PI / 2 - std::max(c.th[3], 0.0); int v = B3;
    for (int j = 0; j < n; ++j) { const double u = a0 + (a1 - a0) * j / n, w = a0 + (a1 - a0) * (j + 1) / n, k = (w - u) / 3; const P3 p0 = at(u), p3 = at(w), t0 = tn(u), t3 = tn(w);
      const int nv = j + 1 == n ? B4 : F.vertex(p3);
      arcFar.push_back(F.edge(v, nv, F.bezier({p0, P3{p0[0] + k * t0[0], p0[1] + k * t0[1], p0[2] + k * t0[2]}, P3{p3[0] - k * t3[0], p3[1] - k * t3[1], p3[2] - k * t3[2]}, p3}))); v = nv; }
    endSurf = F.cylinder(P3{cx, cy, 0}, P3{0, 0, 1}, c.R);
  }
  std::vector<int> faces;
  faces.push_back(F.face(F.plane(P3{0, 0, 0}, P3{0, 0, -1}), true, {{{eBx0, true}, {eBfar, true}, {eBxL, false}, {eBnear, false}}}));
  faces.push_back(F.face(F.plane(P3{L, 0, 0}, P3{1, 0, 0}), true, {{{eBxL, true}, {eLfar, true}, {eLtop, false}, {eLnear, false}}}));
  faces.push_back(F.face(F.plane(P3{0, 0, H}, P3{0, 0, 1}), true, {{{eTnear, false}, {eLtop, true}, {eTfar, true}, {eTanTop, false}}}));
  faces.push_back(F.face(F.plane(P3{0, 0, 0}, P3{-1, 0, 0}), true, {{{eSnear, false}, {eTanSide, true}, {eSfar, true}, {eBx0, false}}}));
  faces.push_back(F.face(F.plane(P3{0, 0, 0}, P3{0, -1, 0}), true, {{{eBnear, true}, {eLnear, true}, {eTnear, true}, {eArcNear, true}, {eSnear, true}}}));
  { Sf::Loop l{{eSfar, false}}; for (size_t j = arcFar.size(); j-- > 0;) l.push_back({arcFar[j], false}); l.push_back({eTfar, false}); l.push_back({eLfar, false}); l.push_back({eBfar, false}); faces.push_back(F.face(endSurf, true, {l})); }
  { Sf::Loop l{{eTanTop, true}}; for (int e : arcFar) l.push_back({e, true}); l.push_back({eTanSide, false}); l.push_back({eArcNear, false}); faces.push_back(F.face(F.cylinder(P3{r, 0, H - r}, P3{0, 1, 0}, r), true, {l})); }
  return F.solid(faces);
}
// the volume: the section's height at x times the length at x - in closed form for a flat end, by Gauss's rule
// (8 points on each of many pieces of [0, r] and of [r, L]) for the cylinder. The part with y <= yCut too (a cut across).
static double tcVolume(const TC& c, double yCut = -1) {
  const double L = c.L, H = c.H, r = c.r;
  if (c.end == 0 || yCut >= 0) { const double A = L * H - r * r * (1 - PI / 4), Mx = L * L * H / 2 - r * r * r * (5.0 / 6 - PI / 4); return yCut >= 0 ? A * yCut : A * c.W + c.s * Mx; }
  static const double gx[4] = {0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363}, gw[4] = {0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763};
  auto h = [&](double x) { return x < r ? H - r + std::sqrt(std::max(0.0, r * r - (x - r) * (x - r))) : H; };
  double V = 0; const int n = 400;
  // (the height has a square root at x = 0: x = r - r cos t on [0, r], so that the integrand is smooth)
  for (int i = 0; i < n; ++i) { const double a = (PI / 2) * i / n, b = (PI / 2) * (i + 1) / n; for (int k = 0; k < 4; ++k) for (int sg = -1; sg <= 1; sg += 2) { const double t = (a + b) / 2 + sg * gx[k] * (b - a) / 2, x = r - r * std::cos(t); V += gw[k] * (b - a) / 2 * h(x) * tcYEnd(c, x) * r * std::sin(t); } }
  for (int i = 0; i < n; ++i) { const double a = r + (L - r) * i / n, b = r + (L - r) * (i + 1) / n; for (int k = 0; k < 4; ++k) for (int sg = -1; sg <= 1; sg += 2) { const double x = (a + b) / 2 + sg * gx[k] * (b - a) / 2; V += gw[k] * (b - a) / 2 * h(x) * tcYEnd(c, x); } }
  return V;
}
static Read tcReadOld(const std::string& text) { const bool was = ttNoTouchCorners(); ttNoTouchCorners() = true; const Read r = readText(text); ttNoTouchCorners() = was; return r; }

static void tcSolid(const char* name, const TC& c, std::mt19937& rng, int planesN, int wantSecond) {  // wantSecond: 1 read only at the second reading, 0 at the first, -1 not said
  const double t0 = now(), V = tcVolume(c); const std::string file = tcFile(c); const Read r = readText(file), old = tcReadOld(file);
  CHECK(r.ok); if (!r.ok) { std::printf("  %s: NOT READ: %s\n", name, r.why.substr(0, 300).c_str()); return; }
  const double v = vol(r.T); CHECK(near(v, V, 1e-9)); CHECK(tbCounts(r.T).faces == 7);
  if (wantSecond >= 0) CHECK(old.ok == (wantSecond == 0));
  if (!old.ok) { CHECK(old.why.find("THROWN") == std::string::npos); CHECK(old.why.find("two of the three curves touch") != std::string::npos); }
  else CHECK(std::fabs(vol(old.T) - v) <= 1e-12 * V);  // (read at the first reading: the second is not made, the solid is the same)
  // the same solid from the file with the vertices on the lines: read at the first reading, the same counts, the same volume
  TC ex = c; for (double& t : ex.th) t = 0; const Read re = tcReadOld(tcFile(ex)); CHECK(re.ok); double dEx = -1;
  if (re.ok) { dEx = std::fabs(vol(re.T) - v); CHECK(dEx <= 1e-12 * V); CHECK(tbCounts(re.T).edges == tbCounts(r.T).edges && tbCounts(re.T).vertices == tbCounts(r.T).vertices && twins(re.T) == twins(r.T)); }
  auto ri = [&](int lo, int hi) { return (int)(lo + (int)(rng() % (unsigned)(hi - lo + 1))); };
  struct Pl { P3 n; double d, known; }; std::vector<Pl> pls;
  pls.push_back({P3{0, 1, 0}, c.W / 4, tcVolume(c, c.W / 4)});  // (across the two tangent edges)
  pls.push_back({P3{1, 0, 0}, c.r / 2, -1});                    // (along them, through the rounding)
  for (int it = 0; it < planesN; ++it) { P3 nn{(double)ri(-4, 4), (double)ri(-4, 4), (double)ri(-4, 4)}; if (nn[0] == 0 && nn[1] == 0 && nn[2] == 0) nn = P3{1, 2, 3}; const P3 x{c.L * ri(5, 95) / 100.0, c.W * ri(5, 95) / 100.0, c.H * ri(5, 95) / 100.0}; pls.push_back({nn, dotP(nn, x), -1}); }
  int cut = 0, refused = 0, against = 0; double worstSum = 0, worstKnown = 0, worstEx = 0;
  for (const Pl& pl : pls) { std::array<TbSolid, 2> parts; const V3 n(Q::fromDouble(pl.n[0]), Q::fromDouble(pl.n[1]), Q::fromDouble(pl.n[2])); const Q d = Q::fromDouble(pl.d);
    try { parts = tbCut(r.T, n, d); } catch (const BoolError& e) { CHECK(std::string(e.stage) == "unsupported"); ++refused; continue; }
    ++cut; const double lo = vol(parts[0]), hi = vol(parts[1]); worstSum = std::max(worstSum, std::fabs(lo + hi - v)); CHECK(near(lo + hi, v, 1e-9));
    if (pl.known >= 0) { worstKnown = std::max(worstKnown, std::fabs(lo - pl.known)); CHECK(near(lo, pl.known, 1e-9)); }
    else CHECK(g_pts.cut(r.T, n, d, parts, name, 3, 6));  // (no formula: points)
    if (re.ok) { try { const std::array<TbSolid, 2> pe = tbCut(re.T, n, d); ++against; worstEx = std::max(worstEx, std::fabs(vol(pe[0]) - lo)); CHECK(near(vol(pe[0]), lo, 1e-9)); } catch (const BoolError&) {} } }
  CHECK(cut >= 1); CHECK(against >= 1);
  std::printf("  %s: read at the %s reading; volume %.12f, expected %.12f; from the file with the vertices on the lines: off by %.1e; %d planes cut (%d against that solid's cuts, worst %.1e), %d refused, worst sum %.1e, worst against the closed formula %.1e  (%.1f s)\n",
              name, old.ok ? "first" : "second", v, V, dEx, cut, against, worstEx, refused, worstSum, worstKnown, now() - t0);
}
static void testTouchCornerKnown() {
  std::printf("[corners between two edges whose other surfaces touch there, the file's vertex off the line of touching (a second reading): known solutions]\n"); std::mt19937 rng(20261218);
  tcSolid("rounded block, the vertices on the lines", TC{3, 2, 2, 1, 0, 0, 0, {0, 0, 0, 0}}, rng, 0, 0);
  tcSolid("rounded block, the four vertices 1e-5 round the cylinder", TC{3, 2, 2, 1, 0, 0, 0, {1e-5, 1e-5, 1e-5, 1e-5}}, rng, 0, 1);
  tcSolid("the same, 1e-5 along the planes", TC{3, 2, 2, 1, 0, 0, 0, {-1e-5, -1e-5, -1e-5, -1e-5}}, rng, 0, 1);
  tcSolid("the same, one vertex only", TC{3, 2, 2, 1, 0, 0, 0, {0, 2e-5, 0, 0}}, rng, 0, 1);
  tcSolid("rounded block under a slanted end, 1e-5", TC{3, 2, 2, 0.75, 0, 0.5, 0, {1e-5, -1e-5, -1e-5, 1e-5}}, rng, 0, 1);
  tcSolid("rounded block that ends in a cylinder, the vertices on the lines", TC{3, 2, 2, 1, 1, 0, 2.5, {0, 0, 0, 0}}, rng, 0, 0);
  tcSolid("rounded block that ends in a cylinder, 1e-5", TC{3, 2, 2, 1, 1, 0, 2.5, {1e-5, 1e-5, -1e-5, 1e-5}}, rng, 0, 1);
}
static void testTouchCornerDegenerate() {
  std::printf("[corners between two edges whose other surfaces touch there: degenerate arrangements, and what is refused]\n"); std::mt19937 rng(20261219);
  // at the two sides of the 1e-6 of the determinant: below it the first reading reads as ever, above it the second
  tcSolid("the vertices 5e-7 round the cylinder (under the 1e-6 of the first reading)", TC{3, 2, 2, 1, 0, 0, 0, {5e-7, 5e-7, 5e-7, 5e-7}}, rng, 0, 0);
  tcSolid("the vertices 2e-6 round the cylinder (over it)", TC{3, 2, 2, 1, 0, 0, 0, {2e-6, 2e-6, 2e-6, 2e-6}}, rng, 0, 1);
  tcSolid("mixed: 5e-7, 2e-6, 0, -2e-6", TC{3, 2, 2, 1, 0, 0, 0, {5e-7, 2e-6, 0, -2e-6}}, rng, 0, 1);
  // far off: never read wrongly - refused, or read as the same solid
  for (double th : {1e-4, 1e-3, 1e-2, 5e-2, -1e-3, -5e-2}) { const TC c{3, 2, 2, 1, 0, 0, 0, {th, th, th, th}}; const Read r = readText(tcFile(c)); char say[400]; std::snprintf(say, sizeof say, "%s", r.ok ? "read" : r.why.substr(0, 300).c_str());
    std::printf("  the vertices %g round the cylinder: %s\n", th, say); CHECK(r.why.find("THROWN") == std::string::npos); if (r.ok) CHECK(near(vol(r.T), tcVolume(c), 1e-9)); if (std::fabs(th) >= 5e-2) CHECK(!r.ok); }
  // the switch: with it the solid is refused as before, in the words of before
  { const TC c{3, 2, 2, 1, 0, 0, 0, {1e-5, 1e-5, 1e-5, 1e-5}}; const std::string file = tcFile(c); const Read a = tcReadOld(file), b = readText(file); CHECK(!a.ok); CHECK(b.ok); CHECK(!stt_detail::touchCornerPass());
    std::printf("  with the switch (ttNoTouchCorners): %s\n", a.why.substr(0, 200).c_str()); CHECK(a.why.find("two of the three curves touch") != std::string::npos);
    // the description of the second reading: the corners of the two ends hold no triple of the end, the top (or the side) and the cylinder
    const std::vector<LooseBrep> bs = readStep(file); CHECK(bs.size() == 1); if (bs.size() != 1) return; double lo[3], hi[3]; tbBoxOfBrep(bs[0], lo, hi);
    const double tol = 1e-5 * std::sqrt((hi[0] - lo[0]) * (hi[0] - lo[0]) + (hi[1] - lo[1]) * (hi[1] - lo[1]) + (hi[2] - lo[2]) * (hi[2] - lo[2]));
    auto touching = [&](const TtSpec& sp) { int n = 0; for (const auto& t : sp.tb.triples) { int cyl = -1, pl = 0; for (int s : t) if (s >= 0 && s < (int)sp.forms.size()) { if (sp.forms[(size_t)s].kind == 1) cyl = s; else if (sp.forms[(size_t)s].kind == 0) ++pl; }
        if (cyl < 0 || pl != 2) continue; for (int s : t) if (s != cyl && sp.tb.touch.count({std::min(s, cyl), std::max(s, cyl)})) { ++n; break; } } return n; };
    std::string why; TtSpec first; CHECK(ttSpecOfBrep(bs[0], tol, first, why)); CHECK(stt_detail::touchCornerSeen()); stt_detail::touchCornerSeen() = false; CHECK(touching(first) == 4);
    stt_detail::touchCornerPass() = true; TtSpec second; const bool ok = ttSpecOfBrep(bs[0], tol, second, why); stt_detail::touchCornerPass() = false; CHECK(ok); CHECK(!stt_detail::touchCornerSeen()); CHECK(touching(second) == 0);
    std::printf("  corners given as an end, a plane and the cylinder it touches: %d at the first reading, %d at the second\n", touching(first), touching(second)); }
}
static void testTouchCornerReferees() {
  std::printf("[corners between two edges whose other surfaces touch there: families, against the closed formula / Gauss's rule, the file with the vertices on the lines, and cuts]\n"); std::mt19937 rng(20261220);
  for (int it = 0; it < std::max(3, RANDOM_N); ++it) {
    const int end = it % 3 == 2 ? 1 : 0; const double L = (double)(8 + rng() % 9) / 4, H = (double)(6 + rng() % 7) / 4, W = (double)(10 + rng() % 7) / 4, r = (double)(2 + rng() % 4) / 4;
    const double s = end == 0 && it % 3 == 1 ? (double)((int)(rng() % 7) - 3) / 8 : 0, R = L / 2 + (double)(2 + rng() % 8) / 4;
    TC c{L, W, H, r, end, s, R, {0, 0, 0, 0}}; for (double& t : c.th) t = (rng() % 2 ? 1 : -1) * (2e-6 + (double)(rng() % 19) * 1e-6);
    char name[200]; std::snprintf(name, sizeof name, "%g x %g x %g, r = %g, %s, th = %g %g %g %g", L, W, H, r, end ? "ends in a cylinder" : s != 0 ? "slanted end" : "flat end", c.th[0], c.th[1], c.th[2], c.th[3]);
    tcSolid(name, c, rng, std::max(2, RANDOM_N / 2), 1); }
}
static void testTouchCorner() {
  try { testTouchCornerKnown(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testTouchCornerDegenerate(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testTouchCornerReferees(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
}
