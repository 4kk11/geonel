// tests_tb_tangent_cusp.inc — files with CUSP edges (docs/DESIGN.md, "尖りの辺": two faces that touch along an edge on ONE
// side of its auxiliary surface, their outsides against each other - a groove or a blade of angle zero), read by
// ttSolidOfBrep since 2026-12-12. Included by tests_tb_tangent.cpp (its Sf, readText, handSolid, discBelow).
//   known answers     prisms written by hand whose volume is the area of their outline (lines and arcs: a closed
//                     formula, nothing of the kernel) times their height: a groove, a blade, both in one solid - and
//                     the same outline with a smooth tangent edge, for the difference; cuts with known parts; points
//                     in the wedge and beside it; the solid read as an operand, and written and read once more;
//   degenerate        the cusp edge ends in a vertex where the two end faces have a corner of angle zero (every one
//                     of them); the plane 1e-9 above the cylinder, 1e-9 into it, turned by 1e-9, the cylinder 1e-9
//                     wider or thinner (within the tolerance of reading: the surfaces are put so that they touch, as
//                     at every tangent edge - a cusp, the volume within what was moved); the same by more than the
//                     tolerance (refused); a face that looks the other way (no boundary: refused);
//   what is no solid  two bodies that lie against each other along the line (a rod on a plate, two bumps, four
//                     surfaces with one face each): refused, whether the file gives the line once or twice;
//   random            outlines of random sizes with a groove and a blade, against the formula.

// ---- prisms: a closed outline in the plane (x, y), counter-clockwise (the solid to the left), from z0 up to z1. A
// piece is a straight line to its end point (a plane), or an arc of a circle to it (a cylinder along z; ccw: the solid
// on the side of the centre). Every corner of the outline is a vertex of its own, also where the outline comes to
// one point twice (weld 1: such corners are ONE vertex; 2: and their upright edges one edge). off: the SURFACE of the
// piece is written that far out along its outward normal (a plane), or with that much more radius (a cylinder) - the
// vertices and the curves of the edges stay where they are; tilt: the normal of the piece's plane is turned by that
// angle about z; flip: the face of the piece is written looking the other way.
struct PrPiece { double x1, y1; bool arc = false; double cx = 0, cy = 0; bool ccw = true; double off = 0, tilt = 0; bool flip = false; };
struct PrOutline { double x0, y0; std::vector<PrPiece> ps; };
static PrPiece prLine(double x, double y, double off = 0, double tilt = 0) { PrPiece p; p.x1 = x; p.y1 = y; p.off = off; p.tilt = tilt; return p; }
static PrPiece prArc(double x, double y, double cx, double cy, bool ccw, double off = 0) { PrPiece p; p.x1 = x; p.y1 = y; p.arc = true; p.cx = cx; p.cy = cy; p.ccw = ccw; p.off = off; return p; }
static std::string prismFile(const PrOutline& o, double z0, double z1, int weld = 0) {
  Sf F; const size_t n = o.ps.size(); std::vector<P3> b(n); std::vector<int> vb(n), vt(n), up(n), eb(n), et(n);
  { double x = o.x0, y = o.y0; for (size_t i = 0; i < n; ++i) { b[i] = P3{x, y, z0}; x = o.ps[i].x1; y = o.ps[i].y1; } }
  auto top = [&](const P3& x) { return P3{x[0], x[1], z1}; };
  for (size_t i = 0; i < n; ++i) { size_t w = i; if (weld) for (size_t k = 0; k < i; ++k) if (b[k][0] == b[i][0] && b[k][1] == b[i][1]) { w = k; break; }
    if (w < i) { vb[i] = vb[w]; vt[i] = vt[w]; } else { vb[i] = F.vertex(b[i]); vt[i] = F.vertex(top(b[i])); }
    up[i] = w < i && weld == 2 ? up[w] : F.edge(vb[i], vt[i], F.line(b[i], top(b[i]))); }
  for (size_t i = 0; i < n; ++i) { const size_t j = (i + 1) % n; const PrPiece& p = o.ps[i];
    if (p.arc) { const double r = std::hypot(b[i][0] - p.cx, b[i][1] - p.cy);
      eb[i] = F.edge(vb[i], vb[j], F.circle(P3{p.cx, p.cy, z0}, P3{0, 0, 1}, P3{1, 0, 0}, r), p.ccw); et[i] = F.edge(vt[i], vt[j], F.circle(P3{p.cx, p.cy, z1}, P3{0, 0, 1}, P3{1, 0, 0}, r), p.ccw); }
    else { eb[i] = F.edge(vb[i], vb[j], F.line(b[i], b[j])); et[i] = F.edge(vt[i], vt[j], F.line(top(b[i]), top(b[j]))); } }
  std::vector<int> faces;
  { Sf::Loop l; for (size_t i = n; i-- > 0;) l.push_back({eb[i], false}); faces.push_back(F.face(F.plane(P3{0, 0, z0}, P3{0, 0, -1}), true, {l})); }
  { Sf::Loop l; for (size_t i = 0; i < n; ++i) l.push_back({et[i], true}); faces.push_back(F.face(F.plane(P3{0, 0, z1}, P3{0, 0, 1}), true, {l})); }
  for (size_t i = 0; i < n; ++i) { const size_t j = (i + 1) % n; const PrPiece& p = o.ps[i]; const Sf::Loop l{{eb[i], true}, {up[j], true}, {et[i], false}, {up[i], false}};
    if (p.arc) { const double r = std::hypot(b[i][0] - p.cx, b[i][1] - p.cy); faces.push_back(F.face(F.cylinder(P3{p.cx, p.cy, z0}, P3{0, 0, 1}, r + p.off), p.ccw != p.flip, {l})); }
    else { const double dx = b[j][0] - b[i][0], dy = b[j][1] - b[i][1], len = std::hypot(dx, dy), c = std::cos(p.tilt), s = std::sin(p.tilt); const P3 nr{(dy * c + dx * s) / len, (-dx * c + dy * s) / len, 0};
      faces.push_back(F.face(F.plane(P3{b[i][0] + nr[0] * p.off, b[i][1] + nr[1] * p.off, z0}, nr), !p.flip, {l})); } }
  return F.solid(faces);
}
// the area of the outline (the shoelace formula, and the segment of every arc)
static double prArea(const PrOutline& o) { double a = 0, x = o.x0, y = o.y0;
  for (const PrPiece& p : o.ps) { a += (x * p.y1 - p.x1 * y) / 2;
    if (p.arc) { const double r = std::hypot(x - p.cx, y - p.cy); double t = std::atan2(p.y1 - p.cy, p.x1 - p.cx) - std::atan2(y - p.cy, x - p.cx);
      if (p.ccw) { while (t <= 0) t += 2 * PI; } else { while (t >= 0) t -= 2 * PI; } a += r * r * (t - std::sin(t)) / 2; }
    x = p.x1; y = p.y1; }
  return a; }
// A GROOVE of angle zero: a plate [-w, 2] x [-1, 0] and on it the half disc x <= 0 of the circle of radius r round
// (0, r) with the block [0, 2] x [0, 2r] - the plate's top y = 0 (x < 0) and the cylinder touch along the line
// (0, 0, z), both on the side x < 0 of it, their outsides against each other. The area: (w + 2) + 4r + pi r^2 / 2.
// (the top of the block runs into the cylinder smoothly at (0, 2r): one more tangent edge, no cusp)
static PrOutline grooveOutline(double off = 0, double tilt = 0, double offCyl = 0, double r = 1, double w = 2) { return PrOutline{-w, -1, {prLine(2, -1), prLine(2, 2 * r), prLine(0, 2 * r), prArc(0, 0, 0, r, true, offCyl), prLine(-w, 0, off, tilt), prLine(-w, -1)}}; }
// A BLADE of angle zero: the box [-w, 0] x [0, r] without the disc of radius r round (0, r) - what a rounding takes
// away from a corner. The face y = 0 and the hollow cylinder touch along (0, 0, z); the solid is the wedge between
// them. The area: w r - pi r^2 / 4.
static PrOutline bladeOutline(double off = 0, double tilt = 0, double offCyl = 0, double r = 1, double w = 2) { return PrOutline{-w, 0, {prLine(0, 0, off, tilt), prArc(-r, r, 0, r, false, offCyl), prLine(-w, r), prLine(-w, 0)}}; }
// both in one solid: the plate [-3, 2] x [-1, 0] with the groove of grooveOutline() on it at (0, 0), and its left end
// hollowed by the disc round (-3, 0): what is left of the corner at (-3, -1) is a blade between the bottom y = -1 and
// the hollow cylinder, which touch along (-3, -1, z). The area: 5 - pi / 4 + 4 + pi / 2.
static PrOutline grooveAndBladeOutline() { return PrOutline{-3, -1, {prLine(2, -1), prLine(2, 2), prLine(0, 2), prArc(0, 0, 0, 1, true), prLine(-2, 0), prArc(-3, -1, -3, 0, false)}}; }
// the smooth one, for the difference: a slot's end - the box [-2, 0] x [0, 2] and the half disc x >= 0 round (0, 1)
static PrOutline smoothOutline() { return PrOutline{-2, 0, {prLine(0, 0), prArc(0, 2, 0, 1, true), prLine(-2, 2), prLine(-2, 0)}}; }
// NO solid: a rod (the whole disc round (0, 1)) lying on the plate [-2, 2] x [-1, 0] - the outline comes to (0, 0)
// twice; the plate and the rod touch along the line and have nothing else in common.
static PrOutline rodOnPlateOutline() { return PrOutline{-2, -1, {prLine(2, -1), prLine(2, 0), prLine(0, 0), prArc(0, 2, 0, 1, true), prArc(0, 0, 0, 1, true), prLine(-2, 0), prLine(-2, -1)}}; }
// NO solid, with two cylinders: on the plate the quarter disc of the circle of radius 2 round (0, 2) (x >= 0) and the
// half disc of the circle round (0, 1) (x <= 0) - both touch the plate along (0, 0, z), and nothing else joins them to it
static PrOutline twoOnPlateOutline() { return PrOutline{-2, -1, {prLine(2, -1), prLine(2, 0), prLine(0, 0), prArc(2, 2, 0, 2, true), prLine(0, 2), prArc(0, 0, 0, 1, true), prLine(-2, 0), prLine(-2, -1)}}; }
// NO solid, and no surface twice at the line: below, the block [0, 2] x [-3, 0] with the half disc x <= 0 of the circle
// round (0, -3/2); above, the quarter disc of the circle of radius 2 round (0, 2) with the half disc x <= 0 of the
// circle round (0, 1). The two touch along (0, 0, z) only: the plane y = 0 and three cylinders, each with ONE face there
// - every edge has its two faces, no curve of two surfaces carries two edges.
static PrOutline fourOnLineOutline() { return PrOutline{0, -3, {prLine(2, -3), prLine(2, 0), prLine(0, 0), prArc(2, 2, 0, 2, true), prLine(0, 2), prArc(0, 0, 0, 1, true), prArc(0, -3, 0, -1.5, true)}}; }

static int cuspsOf(const TbSolid& T) { return tbCusps(T); }
// one point: inside (1), outside (0), or not decided (-1: never the other answer)
static int pointIn(const TbSolid& T, double x, double y, double z) { try { return tbPointInSolid(T, V3(Q::fromDouble(x), Q::fromDouble(y), Q::fromDouble(z))); } catch (const BoolError& e) { CHECK(std::string(e.stage) == "unsupported"); return -1; } }

static void testCuspFiles() {
  std::printf("[files with cusp edges, written by hand: a groove and a blade of angle zero; what is all but one; what is no solid]\n");
  const double H = 3; double t0 = now();
  // ---- known answers
  { const PrOutline g = grooveOutline(); const double A = prArea(g), V = A * H; CHECK(near(A, 8 + PI / 2, 1e-13));
    // (cuts: across the edge; x = -1/2 through the plate, the wedge and the rod; y = 1/20 through the wedge itself - below it the plate, the strip of the block and what the disc has under that height, left of x = 0; a plane of no special kind)
    handSolid("a groove (plane - cylinder, both on one side of the line)", prismFile(g, 0, H), V, 2,
              {{P3{0, 0, 1}, 1, V / 3}, {P3{1, 0, 0}, -0.5, H * (1.5 + discBelow(1, -0.5))}, {P3{0, 1, 0}, 0.05, H * (4 + 2 * 0.05 + discBelow(1, -0.95) / 2)}, {P3{1, 2, 3}, 2.5, -1}});
    const Read r = readText(prismFile(g, 0, H)); CHECK(r.ok);
    if (r.ok) { CHECK(cuspsOf(r.T) == 1 && twins(r.T) == 2); try { tbCheck(r.T); } catch (const std::exception& e) { CHECK(false); std::printf("  the groove: tbCheck: %s\n", e.what()); }
      // points: in the wedge of the groove (outside), in the rod above it, in the plate below it - nearer and nearer to the line
      int in = 0, out = 0, no = 0;
      for (double x : {-0.5, -0.1, -0.02}) { const double yc = 1 - std::sqrt(1 - x * x);  // (the cylinder at this x: the wedge is 0 < y < yc)
        for (const auto& pw : {std::make_pair(yc / 2, 0), std::make_pair(yc * 1.5, 1), std::make_pair(-yc / 2, 1)}) { const int got = pointIn(r.T, x, pw.first, 1.3); if (got < 0) ++no; else { CHECK(got == pw.second); ++(got ? in : out); } } }
      std::printf("  the groove, points next to the line: %d inside, %d outside, %d not decided\n", in, out, no); CHECK(in >= 4 && out >= 2);
      // the solid read as an operand: a slab across the cusp edge, a box that fills the groove
      { const TbSolid slab = tbBox(V3(q(-3), q(-3), q(1)), V3(q(3), q(3), q(2)));
        try { const TbSolid X = tbBoolean(r.T, slab, Op::Intersection); CHECK(near(vol(X), A, 1e-9)); CHECK(cuspsOf(X) == 1); const TbSolid D = tbBoolean(r.T, slab, Op::Difference); CHECK(near(vol(D), 2 * A, 1e-9)); std::printf("  the groove and a slab across the line: the part inside %.12f (%.12f), outside %.12f\n", vol(X), A, vol(D)); }
        catch (const BoolError& e) { CHECK(std::string(e.stage) == "unsupported"); std::printf("  the groove and a slab across the line: refused: %s\n", e.what()); }
        const TbSolid fill = tbBox(V3(q(-3, 4), q(-1, 2), q(-1)), V3(q(1, 2), q(3, 4), q(4)));  // (round the line, over the wedge from x = -3/4 on: with it the cusp edge is gone)
        const double wedge = 0.75 - (0.375 * std::sqrt(1 - 0.5625) + std::asin(0.75) / 2), side = 1.25 * 1.25;  // (the part of the box's section outside the solid: under the circle, over y = 0, -3/4 < x < 0)
        try { const TbSolid U = tbBoolean(r.T, fill, Op::Union); CHECK(near(vol(U), V + 5 * side - H * (side - wedge), 1e-9)); CHECK(cuspsOf(U) == 0); std::printf("  the groove filled by a box: %.12f, %d cusp edges\n", vol(U), cuspsOf(U)); }
        catch (const BoolError& e) { CHECK(std::string(e.stage) == "unsupported"); std::printf("  the groove filled by a box: refused: %s\n", e.what()); } }
      // written and read once more: the same solid
      { const std::string text = tbWriteStep(r.T, "groove"); const Read r2 = readText(text); CHECK(r2.ok); if (r2.ok) { CHECK(near(vol(r2.T), vol(r.T), 1e-9)); CHECK(cuspsOf(r2.T) == 1 && twins(r2.T) == 2); } else std::printf("  the groove, written and read again: NOT READ: %s\n", r2.why.c_str()); } } }
  { const PrOutline b = bladeOutline(); const double A = prArea(b), V = A * H; CHECK(near(A, 2 - PI / 4, 1e-13));
    handSolid("a blade (plane - hollow cylinder, both on one side of the line)", prismFile(b, 0, H), V, 1,
              {{P3{0, 0, 1}, 1, V / 3}, {P3{1, 0, 0}, -0.5, H * (1.5 - discBelow(1, -0.5) / 2)}, {P3{0, 1, 0}, 0.05, H * (2 * 0.05 - discBelow(1, -0.95) / 2)}, {P3{1, 2, 3}, 0.5, -1}});
    const Read r = readText(prismFile(b, 0, H)); CHECK(r.ok);
    if (r.ok) { CHECK(cuspsOf(r.T) == 1 && twins(r.T) == 1); try { tbCheck(r.T); } catch (const std::exception& e) { CHECK(false); std::printf("  the blade: tbCheck: %s\n", e.what()); }
      int in = 0, out = 0, no = 0;
      for (double x : {-0.5, -0.1, -0.02}) { const double yc = 1 - std::sqrt(1 - x * x);
        for (const auto& pw : {std::make_pair(yc / 2, 1), std::make_pair(yc * 1.5, 0), std::make_pair(-yc / 2, 0)}) { const int got = pointIn(r.T, x, pw.first, 1.3); if (got < 0) ++no; else { CHECK(got == pw.second); ++(got ? in : out); } } }
      std::printf("  the blade, points next to the line: %d inside, %d outside, %d not decided\n", in, out, no); CHECK(in >= 2 && out >= 4);
      { const std::string text = tbWriteStep(r.T, "blade"); const Read r2 = readText(text); CHECK(r2.ok); if (r2.ok) { CHECK(near(vol(r2.T), vol(r.T), 1e-9)); CHECK(cuspsOf(r2.T) == 1); } else std::printf("  the blade, written and read again: NOT READ: %s\n", r2.why.c_str()); } } }
  { const PrOutline o = grooveAndBladeOutline(); const double A = prArea(o), V = A * H; CHECK(near(A, 5 - PI / 4 + 4 + PI / 2, 1e-13));  // (the plate [-3, 2] x [-1, 0] less the quarter disc; the block; the half disc)
    handSolid("a groove and a blade in one solid", prismFile(o, 0, H), V, 3, {{P3{0, 0, 1}, 2, 2 * V / 3}, {P3{1, 0, 0}, -2.5, -1}, {P3{2, 1, 1}, 0.25, -1}});
    const Read r = readText(prismFile(o, 0, H)); CHECK(r.ok); if (r.ok) CHECK(cuspsOf(r.T) == 2 && twins(r.T) == 3); }
  { const PrOutline s = smoothOutline(); const Read r = readText(prismFile(s, 0, H)); CHECK(r.ok); if (r.ok) { CHECK(near(vol(r.T), prArea(s) * H, 1e-9)); CHECK(cuspsOf(r.T) == 0 && twins(r.T) == 2); } }
  // (while cusps are not allowed - TbNoCusp - the same files are refused in the words there were until 2026-12-12)
  { const TbNoCusp guard; const Read r = readText(prismFile(grooveOutline(), 0, H)); CHECK(!r.ok && r.why.find("a cusp: not a tangent edge of a smooth boundary") != std::string::npos);
    const Read s = readText(prismFile(smoothOutline(), 0, H)); CHECK(s.ok); }
  std::printf("  (%.1f s)\n", now() - t0); t0 = now();
  // ---- all but a cusp: within the tolerance of reading the surfaces are put so that they touch (as at every tangent
  // edge: the only place of a tolerance) - the solid read is the cusp, its volume within what was moved; beyond the
  // tolerance the file is refused. Never anything else: no smooth edge, no other volume.
  { struct Var { const char* name; double off, tilt, offCyl; };
    const Var small[] = {{"the plane 1e-9 above the cylinder", 1e-9, 0, 0}, {"the plane 1e-9 into the cylinder", -1e-9, 0, 0}, {"the plane turned by 1e-9", 0, 1e-9, 0}, {"the plane turned by -1e-9", 0, -1e-9, 0}, {"the cylinder 1e-9 wider", 0, 0, 1e-9}, {"the cylinder 1e-9 thinner", 0, 0, -1e-9},
                         {"the plane 1e-6 above", 1e-6, 0, 0}, {"the plane 1e-6 into", -1e-6, 0, 0}, {"the plane turned by 1e-6", 0, 1e-6, 0}, {"the cylinder 1e-6 wider", 0, 0, 1e-6}};
    const Var large[] = {{"the plane 1e-2 above", 1e-2, 0, 0}, {"the plane 1e-2 into", -1e-2, 0, 0}, {"the plane turned by 5e-3", 0, 5e-3, 0}, {"the plane turned by -5e-3", 0, -5e-3, 0}, {"the cylinder 1e-2 wider", 0, 0, 1e-2}, {"the cylinder 1e-2 thinner", 0, 0, -1e-2}};
    for (int kind = 0; kind < 2; ++kind) { const double V = prArea(kind ? bladeOutline() : grooveOutline()) * H; int readN = 0, refN = 0; double worst = 0;
      for (const Var& v : small) { const Read r = readText(prismFile(kind ? bladeOutline(v.off, v.tilt, v.offCyl) : grooveOutline(v.off, v.tilt, v.offCyl), 0, H));
        const double moved = std::max(std::fabs(v.off), std::max(std::fabs(v.tilt), std::fabs(v.offCyl)));
        if (!r.ok) { ++refN; CHECK(r.why.find("THROWN") == std::string::npos); CHECK(moved > 1e-8); std::printf("    %s, %s: refused: %s\n", kind ? "blade" : "groove", v.name, r.why.substr(0, 200).c_str()); continue; }
        ++readN; CHECK(cuspsOf(r.T) == 1 && twins(r.T) == (kind ? 1u : 2u)); const double d = std::fabs(vol(r.T) - V); worst = std::max(worst, d / moved); CHECK(d <= 20 * moved); }  // (the faces are some 6 in area: a surface moved by m changes the volume by less than 20 m)
      for (const Var& v : large) { const Read r = readText(prismFile(kind ? bladeOutline(v.off, v.tilt, v.offCyl) : grooveOutline(v.off, v.tilt, v.offCyl), 0, H)); CHECK(!r.ok); CHECK(r.why.find("THROWN") == std::string::npos); if (r.ok) std::printf("    %s, %s: READ, volume %.12f\n", kind ? "blade" : "groove", v.name, vol(r.T)); }
      std::printf("  %s, the surfaces off by 1e-9 ... 1e-6: %d read as the cusp (the volume within %.2g times what was moved), %d refused; off by more than the tolerance: %d refused\n", kind ? "a blade" : "a groove", readN, worst, refN, (int)(sizeof large / sizeof large[0]));
      CHECK(readN >= 6); }
    // a face that looks the other way: the two faces would run the line the same way - no boundary of a solid
    for (int kind = 0; kind < 3; ++kind) for (int which = 0; which < 2; ++which) { PrOutline o = kind == 2 ? smoothOutline() : kind ? bladeOutline() : grooveOutline(); const size_t arcAt = kind ? 1 : 3; o.ps[which ? arcAt : (kind ? 0 : 4)].flip = true;
      const Read r = readText(prismFile(o, 0, H)); CHECK(!r.ok); CHECK(r.why.find("THROWN") == std::string::npos);
      std::printf("  %s, the %s written looking the other way: %s\n", kind == 2 ? "a smooth edge" : kind ? "a blade" : "a groove", which ? "cylinder" : "plane", r.ok ? "READ" : r.why.substr(0, 160).c_str()); if (r.ok) std::printf("    volume %.12f, %d cusps, %zu twins\n", vol(r.T), cuspsOf(r.T), twins(r.T)); } }
  std::printf("  (%.1f s)\n", now() - t0); t0 = now();
  // ---- what is no solid: two bodies that lie against each other along the line. The file may give the line as one
  // edge of four faces, as two edges between the same two vertices, or as two edges with vertices of their own.
  { struct No { const char* name; PrOutline o; };
    const No nos[] = {{"a rod on a plate", rodOnPlateOutline()}, {"two bumps on a plate, back to back", twoOnPlateOutline()}, {"two bodies, four surfaces with one face each at the line", fourOnLineOutline()}};
    for (const No& x : nos) for (int weld = 0; weld < 3; ++weld) { const Read r = readText(prismFile(x.o, 0, H, weld)); CHECK(!r.ok); CHECK(r.why.find("THROWN") == std::string::npos);
      std::printf("  %s (%s): %s\n", x.name, weld == 0 ? "two edges, four vertices" : weld == 1 ? "two edges, two vertices" : "one edge of four faces", r.ok ? "READ" : r.why.substr(0, 150).c_str()); }
    // the reasons that are about the line itself (the others above are about what else such a file has: a vertex twice on one curve, an edge round to its own vertex)
    { const Read r = readText(prismFile(twoOnPlateOutline(), 0, H, 1)); CHECK(!r.ok && r.why.find("two edges on one branch of an intersection") != std::string::npos); }  // (the plate's plane has a face on either side of the line: its curve with the auxiliary plane would carry two edges - tbBuild)
    { const Read r = readText(prismFile(fourOnLineOutline(), 0, H, 2)); CHECK(!r.ok && r.why.find("an edge with 4 faces") != std::string::npos); }
    { // four surfaces, each with one face at the line: every edge has its two faces and its own curves - refused by ttProve (two tangent edges along one another)
      const std::vector<LooseBrep> bs = readStep(prismFile(fourOnLineOutline(), 0, H, 0)); CHECK(bs.size() == 1);
      if (bs.size() == 1) { double lo[3], hi[3]; tbBoxOfBrep(bs[0], lo, hi); const double tol = 1e-5 * std::sqrt((hi[0] - lo[0]) * (hi[0] - lo[0]) + (hi[1] - lo[1]) * (hi[1] - lo[1]) + (hi[2] - lo[2]) * (hi[2] - lo[2]));
        TbSolid T; std::string why; bool ok = true; try { ok = stt_detail::solidOfBrepWith(bs[0], tol, T, why, SsiOptions(), true); } catch (const BoolError& e) { ok = false; why = std::string("THROWN: ") + e.what(); }
        CHECK(!ok); CHECK(why.find("two tangent edges run along one another") != std::string::npos); std::printf("  ... with the surfaces that touch said to touch: %s\n", why.substr(0, 200).c_str()); } } }
  std::printf("  (%.1f s)\n", now() - t0); t0 = now();
  // ---- random sizes: the radius, the width, the height, where the prism stands; a groove and a blade each time
  { std::mt19937 rng(20261213); auto ri = [&](int lo, int hi) { return (int)(rng() % (unsigned)(hi - lo + 1)) + lo; };
    int readN = 0, refN = 0; double worst = 0;
    for (int it = 0; it < RANDOM_N; ++it) for (int kind = 0; kind < 2; ++kind) {
      const double r = ri(3, 12) / 8.0, w = r + ri(1, 16) / 8.0, h = ri(4, 40) / 8.0, z0 = ri(-8, 8) / 4.0;
      const PrOutline o = kind ? bladeOutline(0, 0, 0, r, w) : grooveOutline(0, 0, 0, r, w); const double V = prArea(o) * h;
      const Read rd = readText(prismFile(o, z0, z0 + h));
      if (!rd.ok) { ++refN; CHECK(rd.why.find("THROWN") == std::string::npos); std::printf("    random %d (%s, r %.4g, w %.4g, h %.4g): refused: %s\n", it, kind ? "blade" : "groove", r, w, h, rd.why.substr(0, 200).c_str()); continue; }
      ++readN; CHECK(cuspsOf(rd.T) == 1); const double rel = std::fabs(vol(rd.T) - V) / V; worst = std::max(worst, rel); CHECK(rel <= 1e-9);
      // a cut across the cusp edge, at a random height: the part below by the formula
      const int kz = ri(1, 15); std::array<TbSolid, 2> p; bool cut = true; try { p = tbCut(rd.T, V3(q(0), q(0), q(1)), Q::fromDouble(z0) + Q::fromDouble(h) * q(kz, 16)); } catch (const BoolError& e) { cut = false; CHECK(std::string(e.stage) == "unsupported"); }
      if (cut) { CHECK(near(vol(p[0]), V * kz / 16, 1e-9)); CHECK(near(vol(p[0]) + vol(p[1]), V, 1e-9)); CHECK(cuspsOf(p[0]) == 1 && cuspsOf(p[1]) == 1); } }
    std::printf("  random grooves and blades: %d read (the worst difference to the formula %.1e), %d refused  (%.1f s)\n", readN, worst, refN, now() - t0);
    CHECK(readN >= 2 * RANDOM_N - 2); }
}
