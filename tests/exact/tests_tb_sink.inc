// ---------------------------------------------------------------- a cone through vertices of planes (2026-12-16)
// Shared by tests_tb_step.cpp (tbSolidOfBrep) and tests_tb_tangent.cpp (ttSolidOfBrep); needs Sf, P3, sub3, PI, num.
// A plate [-L, L]^2 x [0, H] with a hole through it whose section is a polygon with its corners on the circle of
// radius R round the axis (at the angles ang - a regular polygon, or a rectangle, or any other), and a countersink at
// the top: the cone round the axis whose circle in the top plane is that circle and whose radius shrinks by t per
// unit downwards. The countersink is one lune of the cone over every side of the hole, between the top plane and the
// plane of the side (the cone cuts the side in an arc of a hyperbola from corner to corner); in every corner of the
// polygon at the top the top plane, two planes of the hole and the cone meet. This is the hexagon socket of the real
// parts (abc 00000460, 00000535: the chamfer of a socket that reaches the corners of the hexagon) and, with a
// rectangle, the cone through the corners of a block (abc 00000253).
//   t2 > 0: a second countersink at the bottom (a cone round the same axis, written with its axis downwards) - every
//           side plane then passes through four of the points given.
//   fillet > 0: the edge of the plate at (L, L) is rounded (a tangent edge: tbSolidOfBrep refuses, ttSolidOfBrep reads).
//   slot: a second hole, an oblong one with round ends, whose flat sides lie in the planes of the sides 0 and 2 of a
//         rectangle (the same PLANE of the file): those planes then TOUCH a cylinder - they are not moved again, and
//         the points of the cone must lie in them (abc 00000253).
// Defects, for the files that must be read all the same, or refused: dR (the cone's radius is written R + dR), dTop
// (the top plane is written at H + dTop), flipLune (one lune looks into the solid), flipLunes (all of them), turnLune
// (one lune looks into the solid and its bounds run the other way round), flipAll (every face looks the other way).
struct Sink { std::vector<double> ang; double R = 1, H = 2, t = 1, t2 = 0, L = 3, fillet = 0, dR = 0, dTop = 0; bool slot = false, flipLune = false, flipLunes = false, turnLune = false, flipAll = false; };
static Sink sinkRegular(int n, double phi0 = 0.3) { Sink s; for (int i = 0; i < n; ++i) s.ang.push_back(phi0 + 2 * PI * i / n); return s; }
static Sink sinkRectangle(double phi) { Sink s; s.ang = {phi, PI - phi, PI + phi, 2 * PI - phi}; return s; }  // (the corners (+-R cos phi, +-R sin phi); the sides 0 and 2 are y = +-R sin phi)
static double sinkSide(const Sink& s, size_t i) { const size_t n = s.ang.size(); const double d = (i + 1 < n ? s.ang[i + 1] : s.ang[0] + 2 * PI) - s.ang[i]; return s.R * std::cos(d / 2); }  // (the distance of the side i from the axis)
static double sinkSlotA(const Sink& s) { return s.R * std::cos(s.ang[0]) + s.R * std::sin(s.ang[0]) + 0.3; }  // (the slot: round the points (x1, 0) and (x1 + 0.5, 0), its half width R sin phi)
// the volume: the plate, less the prism of the hole, less the lunes - over the side at the distance a the integral
// over the radius r of the cone, from a to R, of the segment of the disc beyond the side, by the growth t
// (r = a + (R - a) s^2: the integrand is smooth in s; Simpson's rule)
static double sinkVolume(const Sink& s) {
  const size_t n = s.ang.size(); double area = 0, lunes = 0;
  for (size_t i = 0; i < n; ++i) { const double d = (i + 1 < n ? s.ang[i + 1] : s.ang[0] + 2 * PI) - s.ang[i], a = sinkSide(s, i); area += 0.5 * s.R * s.R * std::sin(d);
    auto f = [&](double x) { const double r = a + (s.R - a) * x * x, r2 = r * r; const double seg = r2 > a * a ? r2 * std::acos(std::min(1.0, a / r)) - a * std::sqrt(r2 - a * a) : 0.0; return seg * 2 * (s.R - a) * x; };
    const int M = 20000; double sum = 0; for (int k = 0; k <= M; ++k) sum += f((double)k / M) * (k == 0 || k == M ? 1 : k % 2 ? 4 : 2);
    lunes += sum / (3.0 * M) * (1 / s.t + (s.t2 > 0 ? 1 / s.t2 : 0)); }
  double v = 4 * s.L * s.L * s.H - area * s.H - lunes - (s.fillet > 0 ? s.fillet * s.fillet * (1 - PI / 4) * s.H : 0);
  if (s.slot) { const double B = s.R * std::sin(s.ang[0]); v -= (2 * B * 0.5 + PI * B * B) * s.H; }
  return v;
}
static std::string sinkFile(const Sink& d) {
  Sf F; const int n = (int)d.ang.size(); const double L = d.L, H = d.H, f = d.fillet, R = d.R;
  auto face = [&](int surf, bool same, const std::vector<Sf::Loop>& loops) { return F.face(surf, same != d.flipAll, loops); };
  auto backL = [](const Sf::Loop& l) { Sf::Loop r; for (size_t i = l.size(); i-- > 0;) r.push_back({l[i].first, !l[i].second}); return r; };
  std::vector<int> faces;
  // ---- the outline of the plate, counter-clockwise seen from above
  struct Side { P3 a, b; bool arc; };
  std::vector<Side> out;
  if (f > 0) out = {{P3{L, -L, 0}, P3{L, L - f, 0}, false}, {P3{L, L - f, 0}, P3{L - f, L, 0}, true}, {P3{L - f, L, 0}, P3{-L, L, 0}, false}, {P3{-L, L, 0}, P3{-L, -L, 0}, false}, {P3{-L, -L, 0}, P3{L, -L, 0}, false}};
  else out = {{P3{L, -L, 0}, P3{L, L, 0}, false}, {P3{L, L, 0}, P3{-L, L, 0}, false}, {P3{-L, L, 0}, P3{-L, -L, 0}, false}, {P3{-L, -L, 0}, P3{L, -L, 0}, false}};
  const size_t m = out.size(); std::vector<int> vb(m), vt(m), eb(m), et(m), ev(m);
  auto up = [&](const P3& x, double z) { return P3{x[0], x[1], z}; };
  for (size_t j = 0; j < m; ++j) { vb[j] = F.vertex(out[j].a); vt[j] = F.vertex(up(out[j].a, H)); ev[j] = F.edge(vb[j], vt[j], F.line(out[j].a, up(out[j].a, H))); }
  for (size_t j = 0; j < m; ++j) { const size_t k = (j + 1) % m;
    if (out[j].arc) { const P3 c{L - f, L - f, 0}; eb[j] = F.edge(vb[j], vb[k], F.circle(c, P3{0, 0, 1}, P3{1, 0, 0}, f)); et[j] = F.edge(vt[j], vt[k], F.circle(up(c, H), P3{0, 0, 1}, P3{1, 0, 0}, f));
      faces.push_back(face(F.cylinder(c, P3{0, 0, 1}, f), true, {{{eb[j], true}, {ev[k], true}, {et[j], false}, {ev[j], false}}})); }
    else { eb[j] = F.edge(vb[j], vb[k], F.line(out[j].a, out[j].b)); et[j] = F.edge(vt[j], vt[k], F.line(up(out[j].a, H), up(out[j].b, H)));
      const P3 dd = sub3(out[j].b, out[j].a); faces.push_back(face(F.plane(out[j].a, P3{dd[1], -dd[0], 0}), true, {{{eb[j], true}, {ev[k], true}, {et[j], false}, {ev[j], false}}})); } }
  Sf::Loop topOut, botOut; for (size_t j = 0; j < m; ++j) { topOut.push_back({et[j], true}); botOut.push_back({eb[j], true}); }
  // ---- the hole and the countersinks
  std::vector<P3> c((size_t)n); for (int i = 0; i < n; ++i) c[(size_t)i] = P3{R * std::cos(d.ang[(size_t)i]), R * std::sin(d.ang[(size_t)i]), 0};
  std::vector<int> hb((size_t)n), ht((size_t)n), hv((size_t)n), hB((size_t)n), hT((size_t)n), hS((size_t)n), hS2((size_t)n), side((size_t)n);
  for (int i = 0; i < n; ++i) { hb[(size_t)i] = F.vertex(c[(size_t)i]); ht[(size_t)i] = F.vertex(up(c[(size_t)i], H)); hv[(size_t)i] = F.edge(hb[(size_t)i], ht[(size_t)i], F.line(c[(size_t)i], up(c[(size_t)i], H))); }
  const int cone = F.cone(P3{0, 0, H}, P3{0, 0, 1}, R + d.dR, std::atan(d.t));                                   // (the radius grows along the axis: it shrinks downwards)
  const int cone2 = d.t2 > 0 ? F.cone(P3{0, 0, 0}, P3{0, 0, -1}, R, std::atan(d.t2)) : -1;                         // (its axis downwards: the radius shrinks upwards)
  // the arc of the hyperbola of a cone in the plane of the side at the distance a (its middle direction mm), from the
  // corner p0 to the corner p2 at the height z0, the cone's radius R there and R - t |z - z0| at z (sg: -1 below z0,
  // +1 above): one rational arc of degree 2 - the tangents at the corners meet over the middle of the side at
  // z0 + sg (R^2 - a^2) / (R t), and the weight R / a puts the arc's middle at z0 + sg (R - a) / t
  auto hyper = [&](const P3& p0, const P3& p2, const P3& mm, double a, double z0, double sg, double t) {
    const int q0 = F.pt(up(p0, z0)), q1 = F.pt(P3{a * mm[0], a * mm[1], z0 + sg * (R * R - a * a) / (R * t)}), q2 = F.pt(up(p2, z0));
    return F.add("(BOUNDED_CURVE() B_SPLINE_CURVE(2,(" + F.ref(q0) + "," + F.ref(q1) + "," + F.ref(q2) + "),.UNSPECIFIED.,.F.,.F.) B_SPLINE_CURVE_WITH_KNOTS((3,3),(0.,1.),.UNSPECIFIED.) CURVE() GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE((1.," + num(R / a) + ",1.)) REPRESENTATION_ITEM(''))"); };
  Sf::Loop topIn, botIn;
  for (int i = 0; i < n; ++i) { const size_t s = (size_t)i, k = (size_t)((i + 1) % n); const double al = d.ang[s] + (std::fmod(d.ang[k] - d.ang[s] + 4 * PI, 2 * PI)) / 2, a = sinkSide(d, s); const P3 mm{std::cos(al), std::sin(al), 0};
    hT[s] = F.edge(ht[s], ht[k], F.circle(P3{0, 0, H}, P3{0, 0, 1}, P3{1, 0, 0}, R));                              // the circle of the cone in the top plane
    hS[s] = F.edge(ht[s], ht[k], hyper(c[s], c[k], mm, a, H, -1, d.t));                                            // the cone in the plane of the side: below the top
    if (d.t2 > 0) { hB[s] = F.edge(hb[s], hb[k], F.circle(P3{0, 0, 0}, P3{0, 0, 1}, P3{1, 0, 0}, R)); hS2[s] = F.edge(hb[s], hb[k], hyper(c[s], c[k], mm, a, 0, 1, d.t2)); }
    else hB[s] = F.edge(hb[s], hb[k], F.line(c[s], c[k]));
    topIn.push_back({hT[s], true}); botIn.push_back({hB[s], true}); side[s] = F.plane(c[s], P3{-mm[0], -mm[1], 0}); }
  for (int i = 0; i < n; ++i) { const size_t s = (size_t)i, k = (size_t)((i + 1) % n);
    faces.push_back(face(side[s], true, {{{d.t2 > 0 ? hS2[s] : hB[s], false}, {hv[s], true}, {hS[s], true}, {hv[k], false}}}));
    if (d.turnLune && i == 0) faces.push_back(face(cone, true, {{{hS[s], true}, {hT[s], false}}}));
    else faces.push_back(face(cone, (d.flipLune && i == 0) || d.flipLunes, {{{hT[s], true}, {hS[s], false}}}));
    if (d.t2 > 0) faces.push_back(face(cone2, false, {{{hB[s], false}, {hS2[s], true}}})); }
  std::vector<Sf::Loop> topLoops{topOut, backL(topIn)}, botLoops{backL(botOut), botIn};
  // ---- the oblong hole whose flat sides lie in the planes of the sides 0 (y = B) and 2 (y = -B) of the rectangle
  if (d.slot) { const double B = R * std::sin(d.ang[0]), x1 = sinkSlotA(d) + B, x2 = x1 + 0.5;
    const P3 p[4] = {P3{x1, -B, 0}, P3{x2, -B, 0}, P3{x2, B, 0}, P3{x1, B, 0}}; int sb[4], st[4], sv[4], eB[4], eT[4];
    for (int i = 0; i < 4; ++i) { sb[i] = F.vertex(p[i]); st[i] = F.vertex(up(p[i], H)); sv[i] = F.edge(sb[i], st[i], F.line(p[i], up(p[i], H))); }
    Sf::Loop sTop, sBot;
    for (int i = 0; i < 4; ++i) { const int k = (i + 1) % 4; const bool arc = i % 2 == 1; const P3 cc{i == 1 ? x2 : x1, 0, 0};
      eB[i] = F.edge(sb[i], sb[k], arc ? F.circle(cc, P3{0, 0, 1}, P3{1, 0, 0}, B) : F.line(p[i], p[k])); eT[i] = F.edge(st[i], st[k], arc ? F.circle(up(cc, H), P3{0, 0, 1}, P3{1, 0, 0}, B) : F.line(up(p[i], H), up(p[k], H)));
      const int surf = arc ? F.cylinder(cc, P3{0, 0, 1}, B) : side[(size_t)(i == 0 ? 2 : 0)];
      faces.push_back(face(surf, !arc, {{{eB[i], false}, {sv[i], true}, {eT[i], true}, {sv[k], false}}})); sTop.push_back({eT[i], true}); sBot.push_back({eB[i], true}); }
    topLoops.push_back(backL(sTop)); botLoops.push_back(sBot); }
  faces.push_back(face(F.plane(P3{0, 0, H + d.dTop}, P3{0, 0, 1}), true, topLoops));
  faces.push_back(face(F.plane(P3{0, 0, 0}, P3{0, 0, -1}), true, botLoops));
  return F.solid(faces);
}
static size_t sinkFaces(const Sink& d) { return 6 + (d.t2 > 0 ? 3 : 2) * d.ang.size() + (d.fillet > 0 ? 1 : 0) + (d.slot ? 4 : 0); }
