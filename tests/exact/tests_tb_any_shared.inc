// tests_tb_any_shared.inc - part of tests_tb_any.cpp: the surfaces that two solids of one file share (2026-12-10).
// One unit of length (testOneUnit) makes a plane with a simple normal the same plane in two solids. A cylinder whose
// axis has no simple direction, a plane with any normal, a cone - and whatever the file writes with numbers that differ
// in the last digits - are read as two surfaces 1e-12 and more apart, and no operation solves the pair. The entrance
// for a whole file keeps the exact surfaces of the solids read so far (TbShared, step_tb.hpp) and gives them to the
// solids read after.
//   known answers: a block with a hole and the pin in it, a block with a hole below it - the axis of the second
//     1e-10 off, the two turned in space -, a block with a countersink and the plug in it: ONE surface, the three
//     operations against the closed formulas;
//   degenerate: the bound of what counts as one surface (below it one, above it two); two surfaces of the list within
//     the bound of a third (none taken); a list with a wrong surface (the solid refused with it is read without the
//     list, as it was: nothing wrong can come of a list); one solid alone is read as ever, bit for bit;
//   referees: the formulas; |A u B| + |A n B| = |A| + |B| and |A - B| + |A n B| = |A|; boolean() of the engine so far
//     on the same solids where their axes lie along z; a family at random.

// the cylinder of a solid whose axis passes nearest the point p (doubles) with a radius near rad: its quadric, exactly
static bool cylinderAt(const TbSolid& T, const P3& p, const P3& dir, double rad, tbf_detail::TbQuadric& at) {
  bool got = false; double bd = 1e300;
  for (const TbFace& F : T.faces) { const auto& S = T.surfaces[(size_t)F.surf]; if (S.empty()) continue; const tbf_detail::TbQuadric q = tbf_detail::quadricOf(S); tbf_detail::TbAxis cy; if (!q.ok || !tbf_detail::cylinderOf(q, cy)) continue;
    const P3 a{cy.a[0].toDouble(), cy.a[1].toDouble(), cy.a[2].toDouble()}, c{cy.c[0].toDouble(), cy.c[1].toDouble(), cy.c[2].toDouble()}; const double la = lenP(a);
    if (lenP(crossP(a, dir)) > 1e-6 * la * lenP(dir)) continue; const P3 w = sub3(p, c), x = crossP(w, a);
    const double d = lenP(x) / la + std::fabs(std::sqrt(cy.r2.toDouble()) - rad); if (d < bd) { bd = d; at = q; got = true; } }
  return got && bd < 1e-6;
}
// the cone of a solid (a quadric that is no cylinder and no sphere): exactly
static bool coneOf(const TbSolid& T, tbf_detail::TbQuadric& at) {
  for (const TbFace& F : T.faces) { const auto& S = T.surfaces[(size_t)F.surf]; if (S.empty() || nbool_detail::flatPatch(S[0]).flat) continue; const tbf_detail::TbQuadric q = tbf_detail::quadricOf(S); tbf_detail::TbAxis cy; if (!q.ok || tbf_detail::cylinderOf(q, cy)) continue; at = q; return true; }
  return false;
}
// the plane of a solid nearest the plane n . x = d (doubles; n a unit vector): its normal (made to look along n) and place, exactly
static bool planeAt(const TbSolid& T, const P3& n, double d, V3& N, Q& D) {
  bool got = false; double bd = 1e300;
  for (const TbFace& F : T.faces) { const auto& S = T.surfaces[(size_t)F.surf]; if (S.empty()) continue; const nbool_detail::FlatPatch f = nbool_detail::flatPatch(S[0]); if (!f.flat) continue;
    const P3 m{f.n[0].toDouble(), f.n[1].toDouble(), f.n[2].toDouble()}; const double lm = lenP(m); if (lenP(crossP(m, n)) > 1e-6 * lm) continue; const double sg = dotP(m, n) > 0 ? 1 : -1;
    const double e = std::fabs(sg * f.d.toDouble() / lm - d); if (e < bd) { bd = e; got = true; N = sg > 0 ? f.n : f.n * Q(-1); D = sg > 0 ? f.d : Q(0) - f.d; } }
  return got && bd < 1e-6;
}
static bool samePlaneQ(const V3& n1, const Q& d1, const V3& n2, const Q& d2) { if (!isZero(cross(n1, n2))) return false; int k = 0; while (k < 3 && n1[k].sign() == 0) ++k; return k < 3 && n2[k] * d1 == n1[k] * d2; }
// a solid cylinder (a pin) along z, from the height z0 of its bottom centre c up by h: three faces, two circles
static std::vector<int> pinInto(Sf& F, const P3& c, double h, double r, double axisAt = 0.25) {
  const P3 Z{0, 0, 1}, X{1, 0, 0}; int e[2];
  for (int t = 0; t < 2; ++t) { const double z = c[2] + (t ? h : 0); const int w = F.vertex(P3{c[0] + r, c[1], z}); e[t] = F.edge(w, w, F.circle(P3{c[0], c[1], z}, Z, X, r)); }
  std::vector<int> faces;
  faces.push_back(F.face(F.cylinder(P3{c[0], c[1], c[2] + axisAt * h}, Z, r), true, {{{e[0], true}}, {{e[1], false}}}));  // (the point of the axis the file gives: anywhere on it)
  faces.push_back(F.face(F.plane(P3{c[0] + 0.3 * r, c[1] - 0.2 * r, c[2]}, P3{0, 0, -1}), true, {{{e[0], false}}}));
  faces.push_back(F.face(F.plane(P3{c[0] - 0.1 * r, c[1] + 0.4 * r, c[2] + h}, Z), true, {{{e[1], true}}}));
  return faces;
}
// the frustum of a cone along z: the radius r0 at the height of c, r1 at c + h (a plug for a countersink; r1 > r0 or r1 < r0)
static std::vector<int> plugInto(SfK& F, const P3& c, double h, double r0, double r1, double coneAt = 0.5) {
  const P3 Z{0, 0, 1}, X{1, 0, 0}; int e[2]; const double rr[2] = {r0, r1};
  for (int t = 0; t < 2; ++t) { const double z = c[2] + (t ? h : 0); const int w = F.vertex(P3{c[0] + rr[t], c[1], z}); e[t] = F.edge(w, w, F.circle(P3{c[0], c[1], z}, Z, X, rr[t])); }
  std::vector<int> faces; const double ang = std::atan2(r1 - r0, h);
  faces.push_back(F.face(F.cone(P3{c[0], c[1], c[2] + coneAt * h}, Z, r0 + coneAt * (r1 - r0), ang), true, {{{e[0], true}}, {{e[1], false}}}));  // (the cone given at any height of its axis, with its radius there)
  faces.push_back(F.face(F.plane(P3{c[0], c[1], c[2]}, P3{0, 0, -1}), true, {{{e[0], false}}}));
  faces.push_back(F.face(F.plane(P3{c[0], c[1], c[2] + h}, Z), true, {{{e[1], true}}}));
  return faces;
}
// the box [lo, lo + (a, b, h)] with a conical hole through it along z at (hx, hy): the radius r0 in the bottom, r1 in the top
static std::vector<int> coneHoleBoxInto(SfK& F, const P3& lo, double a, double b, double h, double hx, double hy, double r0, double r1, double coneAt = 0.5) {
  const double xy[4][2] = {{0, 0}, {a, 0}, {a, b}, {0, b}}; auto P = [&](int i, int t) { return P3{lo[0] + xy[i % 4][0], lo[1] + xy[i % 4][1], lo[2] + (t ? h : 0)}; };
  int v[2][4], ring[2][4], up[4]; for (int t = 0; t < 2; ++t) for (int i = 0; i < 4; ++i) v[t][i] = F.vertex(P(i, t));
  for (int t = 0; t < 2; ++t) for (int i = 0; i < 4; ++i) ring[t][i] = F.edge(v[t][i], v[t][(i + 1) % 4], F.line(P(i, t), P(i + 1, t)));
  for (int i = 0; i < 4; ++i) up[i] = F.edge(v[0][i], v[1][i], F.line(P(i, 0), P(i, 1)));
  std::vector<int> faces; std::vector<Sf::Loop> bot(1), top(1);
  for (int i = 3; i >= 0; --i) bot[0].push_back({ring[0][i], false}); for (int i = 0; i < 4; ++i) top[0].push_back({ring[1][i], true});
  const P3 Z{0, 0, 1}, X{1, 0, 0}; int c[2]; const double rr[2] = {r0, r1};
  for (int t = 0; t < 2; ++t) { const double z = lo[2] + (t ? h : 0); const int w = F.vertex(P3{hx + rr[t], hy, z}); c[t] = F.edge(w, w, F.circle(P3{hx, hy, z}, Z, X, rr[t])); }
  bot.push_back({{c[0], true}}); top.push_back({{c[1], false}});
  faces.push_back(F.face(F.cone(P3{hx, hy, lo[2] + coneAt * h}, Z, r0 + coneAt * (r1 - r0), std::atan2(r1 - r0, h)), false, {{{c[1], true}}, {{c[0], false}}}));
  faces.push_back(F.face(F.plane(P(1, 0), P3{0, 0, -1}), true, bot)); faces.push_back(F.face(F.plane(P(1, 1), Z), true, top));
  const P3 nrm[4] = {P3{0, -1, 0}, P3{1, 0, 0}, P3{0, 1, 0}, P3{-1, 0, 0}};
  for (int i = 0; i < 4; ++i) faces.push_back(F.face(F.plane(P(i, 0), nrm[i]), true, {Sf::Loop{{ring[0][i], true}, {up[(i + 1) % 4], true}, {ring[1][i], false}, {up[i], false}}}));
  return faces;
}
// a rotation (doubles, as a file has it): by the angle `ang` about the unit vector along `ax`
static void turnBy(Sf& F, const P3& ax, double ang) {
  const double l = lenP(ax), x = ax[0] / l, y = ax[1] / l, z = ax[2] / l, c = std::cos(ang), s = std::sin(ang), t = 1 - c;
  const double R[3][3] = {{t * x * x + c, t * x * y - s * z, t * x * z + s * y}, {t * x * y + s * z, t * y * y + c, t * y * z - s * x}, {t * x * z - s * y, t * y * z + s * x, t * z * z + c}};
  for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) F.turn[i][j] = R[i][j]; F.turned = true;
}
static P3 turned(const Sf& F, const P3& p) { return F.tr(p); }
static void envSet(const char* name, bool on) {
#ifdef _WIN32
  _putenv_s(name, on ? "1" : "");
#else
  if (on) setenv(name, "1", 1); else unsetenv(name);
#endif
}

struct SharedTally { std::string via; int cases = 0, one = 0, planes = 0, planesOne = 0, ops = 0, solved = 0; double worstFormula = 0, worstIdentity = 0, worstEngine = 0; std::string lastWhy; };
// The three operations of two solids against the formulas (vU, vI, vD: the volumes of union, common part and difference),
// the two identities, and - where given - the solids of the engine so far. How many were solved.
static int sharedOps(const TbSolid& A, const TbSolid& B, double vU, double vI, double vD, SharedTally& t, const MixedSolid* mA = nullptr, const MixedSolid* mB = nullptr, double eps = 1e-9) {
  const double VA = tbVolume(A).mean(), VB = tbVolume(B).mean(), scale = std::max(VA, VB); double got[3] = {-1, -1, -1}; int solved = 0; const Op ops[3] = {Op::Union, Op::Intersection, Op::Difference}; const double want[3] = {vU, vI, vD};
  for (int k = 0; k < 3; ++k) { ++t.ops;
    try { const AnySolid R = anyBoolean(AnySolid(A), AnySolid(B), ops[k]); const double v = R.empty() ? 0 : vol(R); const bool right = std::fabs(v - want[k]) <= eps * scale && (R.empty() || anyClosed(R)); CHECK(right);
      if (!right) { t.lastWhy = "ANOTHER VOLUME"; std::printf("    ANOTHER VOLUME: operation %d gives %.15g, the formula %.15g\n", k, v, want[k]); continue; }
      got[k] = v; ++solved; ++t.solved; t.worstFormula = std::max(t.worstFormula, std::fabs(v - want[k]) / scale);
      if (mA && mB) { const double vm = volume(boolean(*mA, *mB, ops[k])); CHECK(std::fabs(v - vm) <= eps * scale); t.worstEngine = std::max(t.worstEngine, std::fabs(v - vm) / scale); } }
    catch (const BoolError& e) { CHECK(e.stage == "unsupported"); t.lastWhy = e.what(); } }
  if (got[0] >= 0 && got[1] >= 0) { const double d = std::fabs(got[0] + got[1] - VA - VB) / scale; CHECK(d <= eps); t.worstIdentity = std::max(t.worstIdentity, d); }
  if (got[2] >= 0 && got[1] >= 0) { const double d = std::fabs(got[2] + got[1] - VA) / scale; CHECK(d <= eps); t.worstIdentity = std::max(t.worstIdentity, d); }
  return solved;
}
// A block with a hole (solid 0) and a second solid on the same cylinder (kind 0: the pin in the hole, longer than the block at both
// ends; kind 1: a block with the same hole below the first), the axis of the second moved by `off` across it; all of it turned in
// space when `ang` is not 0. Read through the entrance for a file. one: the two cylinders are ONE surface. Returns the solved operations.
// rr0, rr1: an edge of the first and of the second block rounded with this radius (a solid with tangent edges: read by the second way).
struct SharedCase { int kind; double off; P3 ax; double ang; P3 at; double a, b, h, r; double rr0 = 0, rr1 = 0; };
static int sharedCase(const SharedCase& c, bool& one, SharedTally& t, bool withEngine, std::vector<TbRead>* keep = nullptr) {
  Sf F; if (c.ang != 0) turnBy(F, c.ax, c.ang); const P3 lo = c.at; const double hx = lo[0] + 0.4142135623730951 * c.a, hy = lo[1] + 0.5772156649015329 * c.b, d = 0.4 * c.h, H = c.h + 2 * d;
  F.shell(roundedBoxInto(F, lo, c.a, c.b, c.h, c.rr0, hx, hy, c.r));
  double VB = 0, vI = 0; const double VA = c.a * c.b * c.h - PI * c.r * c.r * c.h - (1 - PI / 4) * c.rr0 * c.rr0 * c.h;
  if (c.kind == 0) { F.shell(pinInto(F, P3{hx + c.off, hy, lo[2] - d}, H, c.r)); VB = PI * c.r * c.r * H; }
  else { const P3 blo{lo[0] + 0.1 * c.a, lo[1] + 0.05 * c.b, lo[2] - d}; F.shell(roundedBoxInto(F, blo, 0.8 * c.a, 0.9 * c.b, d, c.rr1, hx + c.off, hy, c.r)); VB = 0.8 * c.a * 0.9 * c.b * d - PI * c.r * c.r * d - (1 - PI / 4) * c.rr1 * c.rr1 * d; }
  const std::string text = F.text(); std::vector<TbRead> rs = tbSolidsOfStepAny(text); CHECK(rs.size() == 2 && rs[0].ok && rs[1].ok && tbReadUnit() == 0 && tbShared() == nullptr); one = false; ++t.cases;
  if (rs.size() != 2 || !rs[0].ok || !rs[1].ok) { t.lastWhy = rs.size() == 2 ? rs[0].tb.why + " / " + rs[1].tb.why : "not two solids"; return 0; }
  CHECK(relNear(tbVolume(rs[0].solid).mean(), VA, 1e-9) && relNear(tbVolume(rs[1].solid).mean(), VB, 1e-9));
  t.via = rs[0].tb.via + "/" + rs[1].tb.via; CHECK((rs[0].tb.via == "tangent") == (c.rr0 > 0) && (rs[1].tb.via == "tangent") == (c.rr1 > 0 && c.kind == 1));
  tbf_detail::TbQuadric qa, qb; const P3 p = turned(F, P3{hx, hy, lo[2]}), dir = turned(F, P3{0, 0, 1}); const bool g = cylinderAt(rs[0].solid, p, dir, c.r, qa) && cylinderAt(rs[1].solid, p, dir, c.r, qb); CHECK(g);
  one = g && qa.c == qb.c; if (one) ++t.one;
  // (the bottom of the first and the top of the second lie in one plane of the file - written with two points of it)
  if (c.kind == 1) { V3 n1, n2; Q d1, d2; const P3 n = turned(F, P3{0, 0, 1}); const double dd = dotP(n, turned(F, lo)); const bool gp = planeAt(rs[0].solid, n, dd, n1, d1) && planeAt(rs[1].solid, n, dd, n2, d2); CHECK(gp); ++t.planes; if (gp && samePlaneQ(n1, d1, n2, d2)) ++t.planesOne; }
  int solved = 0;
  if (one) { MixedSolid mA, mB; bool engine = false;
    if (withEngine && c.ang == 0 && c.off == 0 && c.rr0 == 0 && c.rr1 == 0) { auto Qd = [](double v) { return Q::fromDouble(v); };
      const MixedSolid hole = cylZ(Qd(hx), Qd(hy), Qd(c.r), Qd(lo[2] - 3 * d), Qd(lo[2] + c.h + 3 * d));
      mA = boolean(boxM(Qd(lo[0]), Qd(lo[1]), Qd(lo[2]), Qd(lo[0] + c.a), Qd(lo[1] + c.b), Qd(lo[2] + c.h)), hole, Op::Difference);
      if (c.kind == 0) mB = cylZ(Qd(hx), Qd(hy), Qd(c.r), Qd(lo[2] - d), Qd(lo[2] - d + H));
      else mB = boolean(boxM(Qd(lo[0] + 0.1 * c.a), Qd(lo[1] + 0.05 * c.b), Qd(lo[2] - d), Qd(lo[0] + 0.1 * c.a + 0.8 * c.a), Qd(lo[1] + 0.05 * c.b + 0.9 * c.b), Qd(lo[2])), hole, Op::Difference);
      engine = relNear(volume(mA), VA, 1e-9) && relNear(volume(mB), VB, 1e-9); CHECK(engine); }
    solved = sharedOps(rs[0].solid, rs[1].solid, VA + VB - vI, vI, VA - vI, t, engine ? &mA : nullptr, engine ? &mB : nullptr); }
  if (keep) *keep = std::move(rs);
  return solved;
}
static void testShared() {
  std::printf("[the surfaces two solids of one file share: taken from the solid read first (TbShared)]\n");
  const double gx = 0.6180339887498949, gy = 0.2718281828459045, gz = 0.1414213562373095, t0 = now(); const P3 at{gx, gy, gz}; const double a = 2, b = 1.5, h = 1, r = 0.31830988618379067;
  const P3 ax{0.2672612419124244, 0.5345224838248488, 0.8017837257372732}; const double ang = 0.7390851332151607;
  auto own = [&](const LooseBrep& bb, TbSolid& T, TbReadInfo& info) { try { return tbSolidOfBrepAny(bb, 1e-5, T, info); } catch (const BoolError& e) { CHECK(e.stage != "internal"); info.why = e.what(); return false; } };
  // ---- known answers
  struct Known { const char* name; SharedCase c; bool engine; };
  const Known known[] = {
    {"a block with a hole and the pin in it (the same numbers)", {0, 0, ax, 0, at, a, b, h, r}, true},
    {"the same, the axis of the pin 1e-10 off", {0, 1e-10, ax, 0, at, a, b, h, r}, false},
    {"the same, turned in space (the same axis from two of its points)", {0, 0, ax, ang, at, a, b, h, r}, false},
    {"turned, and the axis of the pin 1e-10 off", {0, 1e-10, ax, ang, at, a, b, h, r}, false},
    {"a block with a hole, a block with the same hole below it (the same numbers)", {1, 0, ax, 0, at, a, b, h, r}, true},
    {"the same, the axis of the second 1e-10 off", {1, 1e-10, ax, 0, at, a, b, h, r}, false},
    {"the two blocks turned in space", {1, 0, ax, ang, at, a, b, h, r}, false},
    {"turned, and the axis of the second 1e-10 off", {1, 1e-10, ax, ang, at, a, b, h, r}, false},
    // (an edge rounded: the solid is read by the way of tangent edges, which takes the surfaces of the list as known)
    {"two blocks with a rounded edge (the same numbers)", {1, 0, ax, 0, at, a, b, h, r, 0.15, 0.1}, false},
    {"two blocks with a rounded edge, turned, the axis of the second 1e-10 off", {1, 1e-10, ax, ang, at, a, b, h, r, 0.15, 0.1}, false},
    {"a block with a rounded edge, a plain block below it, turned", {1, 0, ax, ang, at, a, b, h, r, 0.15, 0}, false},
    {"a plain block, a block with a rounded edge below it, turned, 1e-10 off", {1, 1e-10, ax, ang, at, a, b, h, r, 0, 0.1}, false},
    {"a block with a rounded edge and the pin in its hole, turned, 1e-10 off", {0, 1e-10, ax, ang, at, a, b, h, r, 0.15, 0}, false},
  };
  SharedTally all; int knownSolved[13]; int ki = 0;
  for (const Known& k : known) { SharedTally t; bool one = false; const int solved = sharedCase(k.c, one, t, k.engine); CHECK(one && t.planesOne == t.planes); knownSolved[ki++] = solved;
    std::printf("  %s (read: %s): %s; union, common part and difference solved %d of 3%s%.150s\n", k.name, t.via.c_str(), one ? "one cylinder" : "TWO CYLINDERS", solved, solved == 3 ? "" : "; refused: ", solved == 3 ? "" : t.lastWhy.c_str());
    all.ops += t.ops; all.solved += t.solved; all.worstFormula = std::max(all.worstFormula, t.worstFormula); all.worstIdentity = std::max(all.worstIdentity, t.worstIdentity); all.worstEngine = std::max(all.worstEngine, t.worstEngine); }
  // (the blocks one below the other - the same cylinder, faces in one plane: every operation is solved)
  for (int k = 0; k < 8; ++k) CHECK(knownSolved[k] == 3);
  // (without the list - each solid read by itself in the unit of the file: the cylinders 1e-10 off are two, and so are the turned ones)
  { int two = 0, n = 0, planes = 0, planesTwo = 0; for (const Known& k : known) { if (k.c.off == 0 && k.c.ang == 0) continue; ++n; struct NoList { NoList() { envSet("GEONEL_TB_NOSHARED", true); } ~NoList() { envSet("GEONEL_TB_NOSHARED", false); } } off;
      SharedTally t; bool one = true; std::vector<TbRead> rs; sharedCase(k.c, one, t, false, &rs); if (!one) ++two; if (k.c.ang != 0) { planes += t.planes; planesTwo += t.planes - t.planesOne; } }
    std::printf("  without the list (GEONEL_TB_NOSHARED): two cylinders in %d of the %d cases that are turned or 1e-10 off; the plane between the turned blocks two planes in %d of %d\n", two, n, planesTwo, planes); CHECK(two == n && planesTwo == planes); }
  // ---- a cone: a block with a countersink through it and the plug in it - the same cone in the file, given at two heights of its axis
  for (int off = 0; off < 2; ++off) { SfK F; const double hx = gx + 0.83, hy = gy + 0.71, r0 = 0.21, r1 = 0.47, d = 0.3; F.shell(coneHoleBoxInto(F, at, a, b, h, hx, hy, r0, r1, 0.3));
    const double sl = (r1 - r0) / h, q0 = r0 - sl * d, q1 = r1 + sl * d; F.shell(plugInto(F, P3{hx + (off ? 1e-10 : 0), hy, gz - d}, h + 2 * d, q0, q1, 0.7));
    auto frustum = [](double x0, double x1, double hh) { return PI * hh * (x0 * x0 + x0 * x1 + x1 * x1) / 3; }; const double VA = a * b * h - frustum(r0, r1, h), VB = frustum(q0, q1, h + 2 * d);
    const std::vector<TbRead> rs = tbSolidsOfStepAny(F.text()); CHECK(rs.size() == 2 && rs[0].ok && rs[1].ok && tbReadUnit() == 0 && tbShared() == nullptr); if (rs.size() != 2 || !rs[0].ok || !rs[1].ok) continue;
    CHECK(relNear(tbVolume(rs[0].solid).mean(), VA, 1e-9) && relNear(tbVolume(rs[1].solid).mean(), VB, 1e-9));
    tbf_detail::TbQuadric qa, qb; const bool g = coneOf(rs[0].solid, qa) && coneOf(rs[1].solid, qb); CHECK(g); const bool one = g && qa.c == qb.c; CHECK(one);
    SharedTally t; const int solved = one ? sharedOps(rs[0].solid, rs[1].solid, VA + VB, 0, VA, t) : 0;
    // (each by itself: two cones - a cone is rounded at the two ends of its patches, which are as long as the faces of each solid)
    const std::vector<LooseBrep> bs = readStep(F.text()); TbSolid A, B; TbReadInfo ia, ib; bool oneOwn = false; if (bs.size() == 2 && own(bs[0], A, ia) && own(bs[1], B, ib)) { tbf_detail::TbQuadric x, y; oneOwn = coneOf(A, x) && coneOf(B, y) && x.c == y.c; }
    std::printf("  a block with a countersink and the plug in it%s: %s (each read by itself: %s); solved %d of 3%s%.150s\n", off ? ", the axis of the plug 1e-10 off" : "", one ? "one cone" : "TWO CONES", oneOwn ? "one cone" : "two cones", solved, solved == 3 ? "" : "; refused: ", solved == 3 ? "" : t.lastWhy.c_str());
    all.ops += t.ops; all.solved += t.solved; all.worstFormula = std::max(all.worstFormula, t.worstFormula); all.worstIdentity = std::max(all.worstIdentity, t.worstIdentity); }
  // ---- degenerate 1: the bound. The unit of this file is 2 (its size is between 2 and 4), the bound 1e-10 of it: an axis
  // half the bound off is the same cylinder, twice the bound off another one (and no wrong volume either way)
  { const double eps = tbSharedEps(2.0); CHECK(eps == 2e-10);
    for (double f : {0.5, 0.9, 1.5, 2.0, 10.0}) { SharedTally t; bool one = false; const int solved = sharedCase(SharedCase{1, f * eps, ax, 0, at, a, b, h, r}, one, t, false); CHECK(one == (f < 1)); CHECK(f > 1 || solved == 3);
      std::printf("  the axis of the second %.1f bounds off (%.1e): %s; solved %d of 3\n", f, f * eps, one ? "one cylinder" : "two cylinders", solved); } }
  // ---- degenerate 2: two surfaces of the list within the bound of a third - none is taken. Three blocks with the hole, one
  // below the other: the axis of the first at x, of the second 1.6 bounds off (not the first's: both on the list), of the third
  // 0.8 bounds off (within the bound of both). The third is read as by itself, bit for bit.
  { const double eps = tbSharedEps(2.0), hx = gx + 0.83, hy = gy + 0.87; Sf F; F.shell(roundedBoxInto(F, at, a, b, h, 0, hx, hy, r)); F.shell(roundedBoxInto(F, P3{gx, gy, gz - 0.4}, a, b, 0.4, 0, hx + 1.6 * eps, hy, r)); F.shell(roundedBoxInto(F, P3{gx, gy, gz - 0.7}, a, b, 0.3, 0, hx + 0.8 * eps, hy, r));
    const std::string text = F.text(); const std::vector<TbRead> rs = tbSolidsOfStepAny(text); CHECK(rs.size() == 3 && rs[0].ok && rs[1].ok && rs[2].ok);
    if (rs.size() == 3 && rs[0].ok && rs[1].ok && rs[2].ok) { tbf_detail::TbQuadric q0, q1, q2, qo; const P3 p{hx, hy, gz}, Z{0, 0, 1}; const bool g = cylinderAt(rs[0].solid, p, Z, r, q0) && cylinderAt(rs[1].solid, p, Z, r, q1) && cylinderAt(rs[2].solid, p, Z, r, q2); CHECK(g);
      const std::vector<LooseBrep> bs = readStep(text); TbSolid T; TbReadInfo info; tbReadUnit() = 2; const bool ok = own(bs[2], T, info); tbReadUnit() = 0; CHECK(ok && cylinderAt(T, p, Z, r, qo));
      CHECK(g && q0.c != q1.c && q2.c != q0.c && q2.c != q1.c && q2.c == qo.c && tbVolume(T).mean() == tbVolume(rs[2].solid).mean());
      std::printf("  two cylinders of the list within the bound of a third: the third takes %s\n", q2.c == qo.c ? "none (it is read as by itself)" : "ONE OF THEM"); } }
  // ---- degenerate 3: a list with a WRONG surface for the numbers of the file (a cylinder 1e-3 thinner, a plane 1e-3 off): the solid is
  // refused with it (its edges are not near the exact curves) and read once more without the list - as it is read by itself, bit for bit
  { Sf F; const double hx = gx + 0.83, hy = gy + 0.87; F.shell(roundedBoxInto(F, at, a, b, h, 0, hx, hy, r)); const std::vector<LooseBrep> bs = readStep(F.text()); CHECK(bs.size() == 1);
    if (bs.size() == 1) { TbSolid T0, T1, T2; TbReadInfo i0, i1, i2; tbReadUnit() = 2; const bool ok0 = own(bs[0], T0, i0);
      for (int which = 0; which < 2; ++which) { TbShared list; list.eps = tbSharedEps(2.0); int n = 0;
        for (const LooseSurface& ls : bs[0].surfs) { if (ls.kind != (which == 0 ? 1 : 0)) continue; TbSharedSurface s = TbShared::of(ls);
          if (which == 0) { s.c = V3(Q::fromDouble(ls.o[0]), Q::fromDouble(ls.o[1]), Q::fromDouble(ls.o[2])); s.e3 = V3(q(0), q(0), q(1)); s.rad = Q::fromDouble(ls.r) - q(1, 1000); }
          else { if (std::fabs(ls.a[2]) < 0.5) continue; s.n = V3(q(0), q(0), q(ls.a[2] > 0 ? 1 : -1)); s.d = Q::fromDouble(ls.a[2] > 0 ? ls.o[2] : -ls.o[2]) + q(1, 1000); }
          list.list.push_back(s); ++n; }
        CHECK(n >= 1); const size_t before = list.list.size(); tbShared() = &list; TbSolid& T = which == 0 ? T1 : T2; TbReadInfo& info = which == 0 ? i1 : i2; const bool ok = own(bs[0], T, info); const bool again = list.again; const int taken = list.taken; tbShared() = nullptr;
        CHECK(ok0 && ok && again && taken == 0 && list.take && list.made.empty() && list.list.size() > before);  // (read; refused with a surface of the list at first; the solid's own surfaces joined the list - not those the list has numbers for)
        if (ok0 && ok) { CHECK(tbVolume(T).mean() == tbVolume(T0).mean() && T.surfaces.size() == T0.surfaces.size()); bool same = T.surfaces.size() == T0.surfaces.size();
          for (size_t s = 0; same && s < T.surfaces.size(); ++s) { same = T.surfaces[s].size() == T0.surfaces[s].size(); for (size_t pp = 0; same && pp < T.surfaces[s].size(); ++pp) for (size_t i = 0; same && i < T.surfaces[s][pp].h.size(); ++i) for (int k = 0; k < 4; ++k) if (T.surfaces[s][pp].h[i][(size_t)k] != T0.surfaces[s][pp].h[i][(size_t)k]) same = false; }
          CHECK(same); std::printf("  a list with a wrong %s for the numbers of the file: the solid %s and read without the list - %s\n", which == 0 ? "cylinder (1e-3 thinner)" : "plane (1e-3 off)", again ? "refused with it" : "NOT REFUSED WITH IT", same ? "the same surfaces and volume as by itself" : "ANOTHER SOLID"); } }
      tbReadUnit() = 0; } }
  // ---- one solid alone, and the first solid of a file: read as ever (no list is made for one solid; the first has nothing to take)
  { Sf F; turnBy(F, ax, ang); const double hx = gx + 0.83, hy = gy + 0.87; F.shell(roundedBoxInto(F, at, a, b, h, 0, hx, hy, r)); const std::string one = F.text(); F.shell(pinInto(F, P3{hx, hy, gz - 0.4}, h + 0.8, r)); const std::string two = F.text();
    const std::vector<TbRead> r1 = tbSolidsOfStepAny(one), r2 = tbSolidsOfStepAny(two); TbSolid T; TbReadInfo info; const bool ok = own(readStep(one)[0], T, info); CHECK(ok && r1.size() == 1 && r1[0].ok && r2.size() == 2 && r2[0].ok && r2[1].ok);
    if (ok && r1.size() == 1 && r1[0].ok && r2.size() == 2 && r2[0].ok) { CHECK(tbVolume(T).mean() == tbVolume(r1[0].solid).mean()); tbf_detail::TbQuadric x, y, z; const P3 p = turned(F, P3{hx, hy, gz}), dir = turned(F, P3{0, 0, 1});
      CHECK(cylinderAt(T, p, dir, r, x) && cylinderAt(r1[0].solid, p, dir, r, y) && cylinderAt(r2[0].solid, p, dir, r, z) && x.c == y.c);
      // (the first of two: in the unit of the file - here the same unit as its own, so the same cylinder)
      CHECK(x.c == z.c); }
    // a caller's own list is kept and given back; the list is gone after a file that is refused
    TbShared mine; mine.eps = 1e-12; tbShared() = &mine; const std::vector<TbRead> r3 = tbSolidsOfStepAny(two); CHECK(tbShared() == &mine && r3.size() == 2 && r3[0].ok && r3[1].ok && !mine.list.empty()); tbShared() = nullptr;
    { bool thrown = false; try { tbSolidsOfStepAny("this is no STEP file"); } catch (const BoolError&) { thrown = true; } CHECK(thrown && tbShared() == nullptr && tbReadUnit() == 0); } }
  // ---- a family at random: sizes, the place and the turn (numbers of 16 digits), the kind, the axis of the second off by up to
  // half the bound - one cylinder every time; the operations against the formulas and the identities (and the engine so far when
  // nothing is turned or off)
  { std::mt19937 rng(20261210); std::uniform_real_distribution<double> U(0, 1); SharedTally t; const int n = std::max(4, RANDOM_N / 2); int ones = 0, allThree = 0;
    for (int it = 0; it < n; ++it) { const double A = 1.2 + 0.7 * U(rng), B = 1.1 + 0.6 * U(rng), H = 0.5 + 0.5 * U(rng), R = (0.12 + 0.1 * U(rng)) * std::min(A, B); const P3 L{2 * U(rng) - 1, 2 * U(rng) - 1, 2 * U(rng) - 1};
      const bool turn = it % 3 != 0; const P3 axis{U(rng) - 0.5, U(rng) - 0.5, U(rng) + 0.2}; const double angle = turn ? 0.2 + 2.5 * U(rng) : 0, off = it % 2 ? 0.5 * tbSharedEps(1.0) * U(rng) : 0;
      const double rr0 = it % 3 == 1 ? 0.08 * std::min(A, B) : 0, rr1 = it % 4 == 1 ? 0.06 * std::min(A, B) : 0;
      bool one = false; const int solved = sharedCase(SharedCase{it % 4 < 2 ? 1 : 0, off, axis, angle, L, A, B, H, R, rr0, rr1}, one, t, true); CHECK(one && t.planesOne == t.planes); if (one) ++ones; if (solved == 3) ++allThree; }
    std::printf("  at random: %d cases, one cylinder in %d; all three operations solved in %d (%d of %d operations)%s%.150s\n", n, ones, allThree, t.solved, t.ops, t.lastWhy.empty() ? "" : "; a refusal: ", t.lastWhy.c_str());
    CHECK(ones == n); all.ops += t.ops; all.solved += t.solved; all.worstFormula = std::max(all.worstFormula, t.worstFormula); all.worstIdentity = std::max(all.worstIdentity, t.worstIdentity); all.worstEngine = std::max(all.worstEngine, t.worstEngine); }
  std::printf("  operations solved %d of %d; the largest differences (relative): from the formulas %.2e, in the identities %.2e, from boolean() of the engine so far %.2e\n", all.solved, all.ops, all.worstFormula, all.worstIdentity, all.worstEngine);
  std::printf("  (%.1f s)\n", now() - t0);
}
