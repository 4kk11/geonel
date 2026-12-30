// tests_tb_tangent_hint.inc — part of tests_tb_tangent.cpp (2026-12-09): edges that the file gives as splines whose
// points stand off the exact curve of their two surfaces by more than the tolerance of reading (TbSpecEdge::guideTol,
// stt_detail::wideHints: the second reading of ttSolidOfBrep).
//   A cylinder round z (radius r) from z = 0 up to the plane z = H + s x: the upper edge is an ellipse. The file gives
//   it in cubic pieces - the usual approximation of an arc, which stands off the cylinder between its ends by 2.7e-4 r
//   for a quarter (a few tolerances), 1/64 of that for an eighth, and by as much as one likes with its inner control
//   points pushed out. `half`: only the part with x >= 0 (the upper edge then runs from one vertex of three surfaces to
//   another; the whole cylinder's is closed, through vertices of two surfaces).
// Known solutions (the volume in closed form - the points of the spline do not enter the solid), degenerate
// arrangements (far off: refused; a vertex off: refused; near: read at the first reading) and referees that are not
// this reading: the same solid from a file with the exact ellipse, the reader so far, cuts by planes against the sum.

struct Hint { double r, H, s; bool half; int pieces; double push; bool exact; double vertexOff; };  // pieces: per quarter turn; push: the inner control points moved outwards by that part of their arm; exact: ELLIPSE edges instead
static P3 hintAt(const Hint& h, double a) { return P3{h.r * std::cos(a), h.r * std::sin(a), h.H + h.s * h.r * std::cos(a)}; }
static P3 hintTan(const Hint& h, double a) { return P3{-h.r * std::sin(a), h.r * std::cos(a), -h.s * h.r * std::sin(a)}; }
static std::vector<P3> hintPiece(const Hint& h, double a0, double a1) { const double k = 4.0 / 3 * std::tan((a1 - a0) / 4) * (1 + h.push); const P3 p0 = hintAt(h, a0), p3 = hintAt(h, a1), t0 = hintTan(h, a0), t3 = hintTan(h, a1);
  return {p0, P3{p0[0] + k * t0[0], p0[1] + k * t0[1], p0[2] + k * t0[2]}, P3{p3[0] - k * t3[0], p3[1] - k * t3[1], p3[2] - k * t3[2]}, p3}; }
// how far the pieces stand off the cylinder (the largest of |rho - r| over their points)
static double hintOff(const Hint& h) { const std::vector<P3> c = hintPiece(h, 0, PI / 2 / h.pieces); double w = 0;
  for (int i = 0; i <= 200; ++i) { const double t = i / 200.0, u = 1 - t; double x[2]; for (int k = 0; k < 2; ++k) x[k] = u * u * u * c[0][(size_t)k] + 3 * u * u * t * c[1][(size_t)k] + 3 * u * t * t * c[2][(size_t)k] + t * t * t * c[3][(size_t)k]; w = std::max(w, std::fabs(std::hypot(x[0], x[1]) - h.r)); }
  return w; }
static double hintTol(const Hint& h) { const double zt = h.H + std::fabs(h.s) * h.r; return 1e-5 * std::sqrt((h.half ? h.r * h.r : 4 * h.r * h.r) + 4 * h.r * h.r + zt * zt); }  // (as readText: 1e-5 of the box of the vertices - near enough for what is said here)
static std::string hintFile(const Hint& h) {
  Sf F; const double r = h.r; const P3 Z{0, 0, 1}, nTop{-h.s, 0, 1}; std::vector<int> faces;
  const int n = (h.half ? 2 : 4) * h.pieces; const double a0 = h.half ? -PI / 2 : 0, da = PI / 2 / h.pieces; std::vector<int> tv((size_t)n + 1), te((size_t)n);
  for (int j = 0; j <= n; ++j) { if (!h.half && j == n) { tv[(size_t)j] = tv[0]; break; } P3 x = hintAt(h, a0 + j * da); if (j == 0) x[2] += h.vertexOff; tv[(size_t)j] = F.vertex(x); }
  const int ell = F.add("ELLIPSE(''," + F.ref(F.axis(P3{0, 0, h.H}, nTop, P3{1, 0, h.s})) + "," + num(r * std::sqrt(1 + h.s * h.s)) + "," + num(r) + ")");
  for (int j = 0; j < n; ++j) te[(size_t)j] = F.edge(tv[(size_t)j], tv[(size_t)j + 1], h.exact ? ell : F.bezier(hintPiece(h, a0 + j * da, a0 + (j + 1) * da)));
  if (!h.half) {
    const int vb = F.vertex(P3{r, 0, 0}), eb = F.edge(vb, vb, F.circle(P3{0, 0, 0}, Z, P3{1, 0, 0}, r));
    faces.push_back(F.face(F.plane(P3{0, 0, 0}, P3{0, 0, -1}), true, {{{eb, false}}}));
    { Sf::Loop l; for (int j = 0; j < n; ++j) l.push_back({te[(size_t)j], true}); faces.push_back(F.face(F.plane(P3{0, 0, h.H}, nTop), true, {l})); }
    { Sf::Loop l; for (int j = n - 1; j >= 0; --j) l.push_back({te[(size_t)j], false}); faces.push_back(F.face(F.cylinder(P3{0, 0, 0}, Z, r), true, {{{eb, true}}, l})); }
    return F.solid(faces);
  }
  const P3 Bm{0, -r, 0}, Bp{0, r, 0}, Um{0, -r, h.H}, Up{0, r, h.H}; const int vBm = F.vertex(Bm), vBp = F.vertex(Bp), vUm = tv[0], vUp = tv[(size_t)n];
  const int arc = F.edge(vBm, vBp, F.circle(P3{0, 0, 0}, Z, P3{1, 0, 0}, r)), bl = F.edge(vBp, vBm, F.line(Bp, Bm)), tl = F.edge(vUp, vUm, F.line(Up, Um)), um = F.edge(vBm, vUm, F.line(Bm, Um)), up = F.edge(vBp, vUp, F.line(Bp, Up));
  faces.push_back(F.face(F.plane(P3{0, 0, 0}, P3{0, 0, -1}), true, {{{bl, false}, {arc, false}}}));
  { Sf::Loop l; for (int j = 0; j < n; ++j) l.push_back({te[(size_t)j], true}); l.push_back({tl, true}); faces.push_back(F.face(F.plane(P3{0, 0, h.H}, nTop), true, {l})); }
  faces.push_back(F.face(F.plane(P3{0, 0, 0}, P3{-1, 0, 0}), true, {{{bl, true}, {um, true}, {tl, false}, {up, false}}}));
  { Sf::Loop l{{arc, true}, {up, true}}; for (int j = n - 1; j >= 0; --j) l.push_back({te[(size_t)j], false}); l.push_back({um, false}); faces.push_back(F.face(F.cylinder(P3{0, 0, 0}, Z, r), true, {l})); }
  return F.solid(faces);
}
static double hintVolume(const Hint& h) { return h.half ? h.H * PI * h.r * h.r / 2 + h.s * 2 * h.r * h.r * h.r / 3 : PI * h.r * h.r * h.H; }
// read at the first reading (no wide hints)?
static bool hintStrict(const std::string& text) { const std::vector<LooseBrep> bs = readStep(text); if (bs.size() != 1) return false; double lo[3], hi[3]; if (!tbBoxOfBrep(bs[0], lo, hi)) return false;
  const double tol = 1e-5 * std::sqrt((hi[0] - lo[0]) * (hi[0] - lo[0]) + (hi[1] - lo[1]) * (hi[1] - lo[1]) + (hi[2] - lo[2]) * (hi[2] - lo[2])); TbSolid T; std::string why;
  try { return stt_detail::solidOfBrepStrict(bs[0], tol, T, why, SsiOptions()); } catch (const BoolError&) { return false; } }

static void hintSolid(const char* name, const Hint& h, std::mt19937& rng, int planesN, bool wantStrict) {
  const double t0 = now(), V = hintVolume(h), off = hintOff(h) / hintTol(h); const std::string file = hintFile(h); const Read r = readText(file); const bool strict = hintStrict(file);
  CHECK(r.ok); if (!r.ok) { std::printf("  %s: NOT READ: %s\n", name, r.why.substr(0, 300).c_str()); return; }
  const double v = vol(r.T); CHECK(near(v, V, 1e-9)); CHECK(strict == wantStrict); CHECK(tbCounts(r.T).faces == (size_t)(h.half ? 4 : 3));
  // the same solid from the file with the exact ellipse: read at the first reading, the same counts, the same volume
  Hint ex = h; ex.exact = true; ex.push = 0; const Read re = readText(hintFile(ex)); CHECK(re.ok); double dEx = -1; if (re.ok) { dEx = std::fabs(vol(re.T) - v); CHECK(dEx <= 1e-12 * V); CHECK(tbCounts(re.T).edges == tbCounts(r.T).edges && tbCounts(re.T).vertices == tbCounts(r.T).vertices); }
  // the reader so far (another implementation; it fits its own curve to the spline): said, and held to 1e-6 when it reads
  double dOld = -1; { const std::vector<AnyRead> rs = anySolidsOfStep(file); if (rs.size() == 1 && rs[0].ok && !rs[0].solid.isTb()) { dOld = std::fabs(anyVolume(rs[0].solid) - V); CHECK(dOld <= 1e-6 * V); } }
  auto ri = [&](int lo, int hi) { return (int)(lo + (int)(rng() % (unsigned)(hi - lo + 1))); };
  struct Pl { P3 n; double d, known; }; std::vector<Pl> pls; const double zl = (h.H - std::fabs(h.s) * h.r) / 2;
  pls.push_back({P3{0, 0, 1}, zl, h.half ? PI * h.r * h.r * zl / 2 : PI * h.r * h.r * zl});
  pls.push_back({P3{0, 1, 0}, 0, V / 2});  // (across the upper edge)
  for (int it = 0; it < planesN; ++it) { P3 nn{(double)ri(-4, 4), (double)ri(-4, 4), (double)ri(-4, 4)}; if (nn[0] == 0 && nn[1] == 0 && nn[2] == 0) nn = P3{1, 2, 3}; const P3 x{h.r * ri(5, 60) / 100.0, h.r * ri(-60, 60) / 100.0, h.H * ri(20, 110) / 100.0}; pls.push_back({nn, dotP(nn, x), -1}); }
  int cut = 0, refused = 0; double worstSum = 0, worstKnown = 0;
  for (const Pl& pl : pls) { std::array<TbSolid, 2> parts;
    try { parts = tbCut(r.T, V3(Q::fromDouble(pl.n[0]), Q::fromDouble(pl.n[1]), Q::fromDouble(pl.n[2])), Q::fromDouble(pl.d)); } catch (const BoolError& e) { CHECK(std::string(e.stage) == "unsupported"); ++refused; continue; }
    ++cut; const double lo = vol(parts[0]), hi = vol(parts[1]); worstSum = std::max(worstSum, std::fabs(lo + hi - v)); CHECK(near(lo + hi, v, 1e-9));
    if (pl.known >= 0) { worstKnown = std::max(worstKnown, std::fabs(lo - pl.known)); CHECK(near(lo, pl.known, 1e-9)); }
    else CHECK(g_pts.cut(r.T, V3(Q::fromDouble(pl.n[0]), Q::fromDouble(pl.n[1]), Q::fromDouble(pl.n[2])), Q::fromDouble(pl.d), parts, name, 3, 6));  // (no formula: points)
    if (re.ok) { try { const std::array<TbSolid, 2> pe = tbCut(re.T, V3(Q::fromDouble(pl.n[0]), Q::fromDouble(pl.n[1]), Q::fromDouble(pl.n[2])), Q::fromDouble(pl.d)); CHECK(near(vol(pe[0]), lo, 1e-9)); } catch (const BoolError&) {} } }
  CHECK(cut >= 1);
  std::printf("  %s: the spline %.2f tolerances off the cylinder; read at the %s reading; volume %.12f, expected %.12f; from the exact file: off by %.1e; the reader so far: %s; %d planes cut, %d refused, worst sum %.1e, worst against the closed formulas %.1e  (%.1f s)\n",
              name, off, strict ? "first" : "second", v, V, dEx, dOld < 0 ? "not read" : ("off by " + std::to_string(dOld)).c_str(), cut, refused, worstSum, worstKnown, now() - t0);
}
static void testHintKnown() {
  std::printf("[edges given as splines that stand off their surfaces (hints within 16 tolerances, at a second reading): known solutions]\n"); std::mt19937 rng(20261213);
  hintSolid("cylinder under a slanted plane, the upper edge in 8 cubic pieces", Hint{1, 2, 0.5, false, 2, 0, false, 0}, rng, 0, true);
  hintSolid("the same in 4 cubic pieces", Hint{1, 2, 0.5, false, 1, 0, false, 0}, rng, 0, false);
  hintSolid("half a cylinder under a slanted plane, the upper edge in 4 cubic pieces", Hint{1, 2, 0.5, true, 2, 0, false, 0}, rng, 0, true);
  hintSolid("the same in 2 cubic pieces", Hint{1, 2, 0.5, true, 1, 0, false, 0}, rng, 0, false);
  hintSolid("the same, the inner control points pushed out (about 12 tolerances)", Hint{1, 2, 0.5, true, 1, 3e-4, false, 0}, rng, 0, false);
}
static void testHintDegenerate() {
  std::printf("[edges given as splines that stand off their surfaces: degenerate arrangements, and what is refused]\n");
  auto refused = [&](const char* name, const Hint& h, const char* say) { const Read r = readText(hintFile(h)); std::printf("  %s (%.1f tolerances off): %s\n", name, hintOff(h) / hintTol(h), r.ok ? "READ" : r.why.substr(0, 330).c_str()); CHECK(!r.ok); CHECK(r.why.find("THROWN") == std::string::npos); if (say) CHECK(r.why.find(say) != std::string::npos); };
  refused("half a cylinder, the spline pushed far out", Hint{1, 2, 0.5, true, 1, 2e-3, false, 0}, "hints within 16 tolerances");
  refused("the whole cylinder, the spline pushed far out", Hint{1, 2, 0.5, false, 1, 2e-3, false, 0}, "hints within 16 tolerances");
  refused("the whole cylinder, the spline pushed far in", Hint{1, 2, 0.5, false, 1, -3e-3, false, 0}, "hints within 16 tolerances");
  // a vertex of three surfaces off one of them: vertices are held to the tolerance at either reading
  refused("half a cylinder, a vertex of the upper edge 5 tolerances off", Hint{1, 2, 0.5, true, 1, 0, false, 5 * hintTol(Hint{1, 2, 0.5, true, 1, 0, false, 0})}, nullptr);
  refused("the same with the exact ellipse", Hint{1, 2, 0.5, true, 1, 0, true, 5 * hintTol(Hint{1, 2, 0.5, true, 1, 0, false, 0})}, nullptr);
  // the description: the wider tolerance is the edge's own, and the solid built is the exact one; a wide tolerance does not let an edge take a branch that is not along its points
  { const Hint h{1, 2, 0.5, true, 1, 0, false, 0}; const std::vector<LooseBrep> bs = readStep(hintFile(h)); TtSpec sp; std::string why; const double tol = hintTol(h); CHECK(bs.size() == 1);
    CHECK(!stt_detail::wideHints());
    { const bool ok = bs.size() == 1 && ttSpecOfBrep(bs[0], tol, sp, why); CHECK(!ok); std::printf("  the first reading of the spline 8 tolerances off: %s%c", why.substr(0, 200).c_str(), 10); }
    stt_detail::wideHints() = true; TtSpec sw; const bool ok = bs.size() == 1 && ttSpecOfBrep(bs[0], tol, sw, why); stt_detail::wideHints() = false; CHECK(ok); if (!ok) return;
    size_t wide = 0; for (const TbSpecEdge& e : sw.tb.edges) if (e.guideTol > 0) { ++wide; CHECK(near(e.guideTol, 16 * tol, 1e-12)); } CHECK(wide == 1);  // (the one chain of the spline; the circle, the lines: as ever)
    { const TbSolid T = ttBuild(sw); CHECK(near(vol(T), hintVolume(h), 1e-9)); }
    // the points of the spline edge moved off by 30 tolerances: no branch, wide or not
    { TtSpec x = sw; for (TbSpecEdge& e : x.tb.edges) if (e.guideTol > 0) for (auto& g : e.guide) g[2] += 30 * tol; CHECK(throwsBool([&] { ttBuild(x); }, &why)); std::printf("  the points of the edge moved by 30 tolerances: %s\n", why.substr(0, 200).c_str()); }
    // the points of the lower arc (not a spline: the strict tolerance) moved by 5 tolerances: refused
    { TtSpec x = sw; bool done = false; for (TbSpecEdge& e : x.tb.edges) if (!done && e.guideTol == 0 && e.guide.size() > 8 && std::fabs(e.guide[e.guide.size() / 2][2]) < 1e-9 && std::fabs(e.guide[e.guide.size() / 2][0]) > 0.5) { for (size_t q = 1; q + 1 < e.guide.size(); ++q) e.guide[q][0] += 5 * tol; done = true; }
      CHECK(done); CHECK(throwsBool([&] { ttBuild(x); }, &why)); std::printf("  the points of the arc (no spline) moved by 5 tolerances: %s\n", why.substr(0, 200).c_str()); }
  }
}
static void testHintReferees() {
  std::printf("[edges given as splines that stand off their surfaces: families, against the closed formulas, the exact file, the reader so far, and cuts]\n"); std::mt19937 rng(20261214);
  hintSolid("half a cylinder, 2 cubic pieces", Hint{1, 2, 0.5, true, 1, 0, false, 0}, rng, RANDOM_N, false);
  for (int it = 0; it < std::max(2, RANDOM_N / 2); ++it) { const bool half = rng() % 2 != 0; const double r = (double)(2 + rng() % 7) / 4, s = (double)((int)(rng() % 9) - 4) / 8, H = r * std::fabs(s) + (double)(2 + rng() % 9) / 4, push = (double)(rng() % 5) * 5e-5;
    char name[160]; std::snprintf(name, sizeof name, "%s, r = %g, top z = %g + %g x, pushed by %g", half ? "half a cylinder" : "cylinder", r, H, s, push); const Hint h{r, H, s, half, 1, push, false, 0};
    hintSolid(name, h, rng, std::max(2, RANDOM_N / 2), hintOff(h) < 0.9 * hintTol(h)); }
}
static void testHint() {
  try { testHintKnown(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testHintDegenerate(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testHintReferees(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
}
