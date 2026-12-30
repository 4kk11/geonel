// ---------------------------------------------------------------- a sphere through vertices of planes (2026-12-12)
// Shared by tests_tb_step.cpp (tbSolidOfBrep) and tests_tb_tangent.cpp (ttSolidOfBrep); needs Sf, P3, sub3, PI.
// A plate [-L, L]^2 x [0, H] with a hole through it whose section is a regular polygon of n corners (circumradius rho,
// first corner at the angle phi0), and a dimple at the top: the ball round (0, 0, zc), zc >= H, whose circle in the
// top plane is the circumcircle of the polygon - R^2 = rho^2 + (zc - H)^2. The dimple is n lunes of the sphere, one
// over every side of the hole, between the top plane and the plane of the side; in every corner of the polygon at the
// top the top plane, two planes of the hole and the sphere meet (the edge of the two planes ends there, and four arcs
// of the sphere). This is the countersunk socket of the real parts (abc 00000550 ..: a sphere through the corners of a
// hexagon). fillet > 0: the edge of the plate at (L, L) is rounded with that radius (a cylinder that touches two
// planes: tbSolidOfBrep refuses the solid for the tangent edges, ttSolidOfBrep reads it).
// Defects, for the files that must be read all the same, or refused: dR (the sphere's radius is R + dR), dTop (the top
// plane is written at H + dTop), flipLune (one lune looks into the solid - by its bounds it is then the rest of the
// sphere), flipLunes (all of them), turnLune (one lune looks into the solid AND its bounds run the other way round:
// the same piece of the sphere, its edges used twice the same way), flipAll (every face looks the other way).
struct Dimple { int n = 6; double rho = 1, H = 2, zc = 2.5, L = 3, phi0 = 0.3, fillet = 0, dR = 0, dTop = 0; bool flipLune = false, flipLunes = false, turnLune = false, flipAll = false; };
static double dimpleR(const Dimple& d) { return std::sqrt(d.rho * d.rho + (d.zc - d.H) * (d.zc - d.H)); }
// the volume: the plate, less the prism of the hole, less the lunes - the integral over z of n segments of the disc of
// the ball beyond the sides of the polygon (Simpson's rule on z = H - (H - zlo) s^2 ... the integrand ends like a power 3/2)
static double dimpleVolume(const Dimple& d) {
  const double a = d.rho * std::cos(PI / d.n), R = dimpleR(d), zlo = d.zc - std::sqrt(R * R - a * a);
  auto seg = [&](double z) { const double r2 = R * R - (d.zc - z) * (d.zc - z); if (!(r2 > a * a)) return 0.0; const double r = std::sqrt(r2); return d.n * (r2 * std::acos(a / r) - a * std::sqrt(r2 - a * a)); };
  // z = zlo + (H - zlo) t^2: the end at zlo is then smooth in t
  const int M = 200000; double sum = 0; auto f = [&](double t) { return seg(zlo + (d.H - zlo) * t * t) * 2 * t * (d.H - zlo); };
  for (int i = 0; i <= M; ++i) sum += f((double)i / M) * (i == 0 || i == M ? 1 : i % 2 ? 4 : 2);
  const double lunes = sum / (3.0 * M);
  return 4 * d.L * d.L * d.H - 0.5 * d.n * d.rho * d.rho * std::sin(2 * PI / d.n) * d.H - lunes - (d.fillet > 0 ? d.fillet * d.fillet * (1 - PI / 4) * d.H : 0);
}
static std::string dimpleFile(const Dimple& d) {
  Sf F; const int n = d.n; const double a = d.rho * std::cos(PI / n), R = dimpleR(d), qr = std::sqrt(R * R - a * a), L = d.L, H = d.H, f = d.fillet;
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
  // ---- the hole and the dimple
  std::vector<P3> c((size_t)n); for (int i = 0; i < n; ++i) c[(size_t)i] = P3{d.rho * std::cos(d.phi0 + 2 * PI * i / n), d.rho * std::sin(d.phi0 + 2 * PI * i / n), 0};
  std::vector<int> hb((size_t)n), ht((size_t)n), hv((size_t)n), hB((size_t)n), hT((size_t)n), hS((size_t)n);
  for (int i = 0; i < n; ++i) { hb[(size_t)i] = F.vertex(c[(size_t)i]); ht[(size_t)i] = F.vertex(up(c[(size_t)i], H)); hv[(size_t)i] = F.edge(hb[(size_t)i], ht[(size_t)i], F.line(c[(size_t)i], up(c[(size_t)i], H))); }
  const int sph = F.sphere(P3{0, 0, d.zc}, R + d.dR);
  Sf::Loop topIn, botIn;
  for (int i = 0; i < n; ++i) { const size_t s = (size_t)i, k = (size_t)((i + 1) % n); const double al = d.phi0 + 2 * PI * i / n + PI / n; const P3 mm{std::cos(al), std::sin(al), 0}, tt{-std::sin(al), std::cos(al), 0};
    hB[s] = F.edge(hb[s], hb[k], F.line(c[s], c[k]));
    hT[s] = F.edge(ht[s], ht[k], F.circle(P3{0, 0, H}, P3{0, 0, 1}, P3{1, 0, 0}, d.rho));             // the circle of the sphere in the top plane
    hS[s] = F.edge(ht[s], ht[k], F.circle(P3{a * mm[0], a * mm[1], d.zc}, mm, tt, qr));              // the circle of the sphere in the plane of the side: below the top
    topIn.push_back({hT[s], true}); botIn.push_back({hB[s], true}); }
  for (int i = 0; i < n; ++i) { const size_t s = (size_t)i, k = (size_t)((i + 1) % n); const double al = d.phi0 + 2 * PI * i / n + PI / n; const P3 mm{std::cos(al), std::sin(al), 0};
    faces.push_back(face(F.plane(c[s], P3{-mm[0], -mm[1], 0}), true, {{{hB[s], false}, {hv[s], true}, {hS[s], true}, {hv[k], false}}}));
    if (d.turnLune && i == 0) faces.push_back(face(sph, true, {{{hS[s], true}, {hT[s], false}}}));
    else faces.push_back(face(sph, (d.flipLune && i == 0) || d.flipLunes, {{{hT[s], true}, {hS[s], false}}})); }
  faces.push_back(face(F.plane(P3{0, 0, H + d.dTop}, P3{0, 0, 1}), true, {topOut, backL(topIn)}));
  faces.push_back(face(F.plane(P3{0, 0, 0}, P3{0, 0, -1}), true, {backL(botOut), botIn}));
  return F.solid(faces);
}
