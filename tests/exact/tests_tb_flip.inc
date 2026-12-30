// ---------------------------------------------------------------- faces written the wrong way round (2026-12-13)
// Shared by tests_tb_step.cpp (tbSolidOfBrep) and tests_tb_tangent.cpp (ttSolidOfBrep); needs Sf (add, ref, pt,
// vertex, edge, line, circle, plane, cylinder, cone, sphere, torus, face, solid), P3, sub3, PI.
// Solids of planes and ONE curved surface each, with their volumes in closed form, and a way of turning one face of
// any STEP text round in the four ways a file can say it (docs/DESIGN.md, "面を逆向きに書いたファイル"):
//   SENSE  the flag of ADVANCED_FACE alone: by its bounds the face is then the REST of its surface, looking the other way
//   BOUND  the flag of every FACE_BOUND alone: the rest of the surface, looking the same way
//   LOOP   every EDGE_LOOP written backwards (the same as BOUND, said in the other place)
//   TURN   SENSE and BOUND: the same piece of the surface, looking the other way
enum FlipMode { FLIP_SENSE = 0, FLIP_BOUND = 1, FLIP_LOOP = 2, FLIP_TURN = 3 };
static const char* flipName(int m) { return m == FLIP_SENSE ? "sense" : m == FLIP_BOUND ? "bound" : m == FLIP_LOOP ? "loop" : "turn"; }
// how many ADVANCED_FACEs the text has; the kind of surface of the k-th
static std::vector<std::string> flipLines(const std::string& text) { std::vector<std::string> ls; size_t a = 0; while (a < text.size()) { size_t b = text.find('\n', a); if (b == std::string::npos) b = text.size(); ls.push_back(text.substr(a, b - a)); a = b + 1; } return ls; }
static int flipIdOf(const std::string& l) { return l.size() > 1 && l[0] == '#' ? std::atoi(l.c_str() + 1) : -1; }
static std::vector<int> flipRefs(const std::string& s) { std::vector<int> r; for (size_t i = 0; i < s.size(); ++i) if (s[i] == '#') r.push_back(std::atoi(s.c_str() + i + 1)); return r; }
static bool flipToggle(std::string& l) { const size_t t = l.rfind(",.T.)"), f = l.rfind(",.F.)"); if (t != std::string::npos && (f == std::string::npos || t > f)) { l[t + 2] = 'F'; return true; } if (f != std::string::npos) { l[f + 2] = 'T'; return true; } return false; }
static int flipFaceCount(const std::string& text) { int n = 0; for (const std::string& l : flipLines(text)) if (l.find("=ADVANCED_FACE(") != std::string::npos) ++n; return n; }
static std::string flipFaceKind(const std::string& text, int k) {
  const std::vector<std::string> ls = flipLines(text); std::map<int, size_t> at; for (size_t i = 0; i < ls.size(); ++i) at[flipIdOf(ls[i])] = i;
  int n = 0; for (const std::string& l : ls) if (l.find("=ADVANCED_FACE(") != std::string::npos && n++ == k) { const std::vector<int> r = flipRefs(l.substr(l.find('=')));
    const std::string& s = ls[at[r.back()]]; const size_t e = s.find('='), p = s.find('(', e); return s.substr(e + 1, p - e - 1); }
  return "?";
}
// the text with its k-th ADVANCED_FACE turned round in the way `mode`
static std::string flipFace(const std::string& text, int k, int mode) {
  std::vector<std::string> ls = flipLines(text); std::map<int, size_t> at; for (size_t i = 0; i < ls.size(); ++i) at[flipIdOf(ls[i])] = i;
  int n = 0; size_t fl = ls.size(); for (size_t i = 0; i < ls.size(); ++i) if (ls[i].find("=ADVANCED_FACE(") != std::string::npos && n++ == k) fl = i;
  if (fl == ls.size()) return text;
  std::vector<int> r = flipRefs(ls[fl].substr(ls[fl].find('='))); r.pop_back();  // (the bounds; the last reference is the surface)
  if (mode == FLIP_SENSE || mode == FLIP_TURN) flipToggle(ls[fl]);
  if (mode == FLIP_BOUND || mode == FLIP_TURN) for (int b : r) flipToggle(ls[at[b]]);
  if (mode == FLIP_LOOP) for (int b : r) { const std::vector<int> br = flipRefs(ls[at[b]].substr(ls[at[b]].find('='))); if (br.empty()) continue; std::string& el = ls[at[br[0]]]; if (el.find("=EDGE_LOOP(") == std::string::npos) continue;
    const std::vector<int> oe = flipRefs(el.substr(el.find('='))); std::string list; for (size_t i = oe.size(); i-- > 0;) { list += (list.empty() ? "#" : ",#") + std::to_string(oe[i]); flipToggle(ls[at[oe[i]]]); }
    el = el.substr(0, el.find('=')) + "=EDGE_LOOP('',(" + list + "));"; }
  std::string out; for (const std::string& l : ls) out += l + "\n"; return out;
}

// ---- the solids. `vol`: the volume; `closed`: the volume inside the curved surface when that is a closed one (a
// face of it written with the other SENSE is, read by the letter, the rest of the surface looking the other way: the
// solid with that much more or less in it - where that is a solid at all).
// letterFace >= 0: with the SENSE of that face turned the text IS the file of another solid (letterText, written by
// its own function: the slab with a ball in a socket, with a ring in a groove), of the volume letterVol - to be read
// as that solid, and as nothing else: it IS another valid solid, and the volume read is that of its own formula.
// crossFace >= 0: with the SENSE of that face turned the text is the file of no solid - the face is the only one of
// its sphere or torus, and the rest of that surface passes through another face (the cylinder under a dome, the
// bottom of a thin slab). Until 2026-12-13 nothing proved that: such a file was read, with the flux vol - closed,
// where that is positive. Now tbCheck proves that such a face passes through no other face (tbCrossScope;
// docs/DESIGN.md), and every such file is refused, whatever the sign of vol - closed.
struct FlipSolid { std::string name, text; double vol = 0, closed = 0; int letterFace = -1; std::string letterText; double letterVol = 0; int crossFace = -1; };
// the slab [-L, L]^2 x [0, H]: its four sides (faces pushed to `faces`), and the outer bounds of its top (counter-
// clockwise seen from above) and of its bottom (the same edges below; to be used backwards)
static void flipSlab(Sf& F, double L, double H, std::vector<int>& faces, Sf::Loop& topOut, Sf::Loop& botOut) {
  const double X[4] = {L, L, -L, -L}, Y[4] = {-L, L, L, -L}; int vb[4], vt[4], eb[4], et[4], ev[4];
  for (int j = 0; j < 4; ++j) { vb[j] = F.vertex(P3{X[j], Y[j], 0}); vt[j] = F.vertex(P3{X[j], Y[j], H}); ev[j] = F.edge(vb[j], vt[j], F.line(P3{X[j], Y[j], 0}, P3{X[j], Y[j], H})); }
  for (int j = 0; j < 4; ++j) { const int k = (j + 1) % 4; eb[j] = F.edge(vb[j], vb[k], F.line(P3{X[j], Y[j], 0}, P3{X[k], Y[k], 0})); et[j] = F.edge(vt[j], vt[k], F.line(P3{X[j], Y[j], H}, P3{X[k], Y[k], H}));
    faces.push_back(F.face(F.plane(P3{X[j], Y[j], 0}, P3{Y[k] - Y[j], -(X[k] - X[j]), 0}), true, {{{eb[j], true}, {ev[k], true}, {et[j], false}, {ev[j], false}}})); }
  for (int j = 0; j < 4; ++j) { topOut.push_back({et[j], true}); botOut.push_back({eb[j], true}); }
}
static Sf::Loop flipBack(const Sf::Loop& l) { Sf::Loop r; for (size_t i = l.size(); i-- > 0;) r.push_back({l[i].first, !l[i].second}); return r; }
static int flipRing(Sf& F, double rho, double z) { const int v = F.vertex(P3{rho, 0, z}); return F.edge(v, v, F.circle(P3{0, 0, z}, P3{0, 0, 1}, P3{1, 0, 0}, rho)); }  // a whole circle round the z axis, counter-clockwise seen from above
static double flipSegment(double r, double t) { return r * r * std::acos(t / r) - t * std::sqrt(r * r - t * t); }  // the part of a disc of radius r beyond a line at the distance t from its centre
static double flipCapVolume(double R, double t) { return PI * t * t * (3 * R - t) / 3; }  // the cap of the height t of a ball of radius R

// the part of the ball of radius R above z = c (one face of the sphere, convex)
static FlipSolid flipCap(double R, double c) {
  Sf F; const int e = flipRing(F, std::sqrt(R * R - c * c), c);
  FlipSolid s; s.name = "cap"; s.text = F.solid({F.face(F.sphere(P3{0, 0, 0}, R), true, {{{e, true}}}), F.face(F.plane(P3{0, 0, c}, P3{0, 0, -1}), true, {{{e, false}}})});
  s.vol = flipCapVolume(R, R - c); s.closed = 4 * PI * R * R * R / 3; return s;
}
// a cylinder of radius rho from z = 0 to z = h with a dome on it: the part above z = h of the ball round (0, 0, zc)
// through the top circle (zc < h; one face of the sphere, convex; the sphere is wider than the cylinder)
static FlipSolid flipDome(double rho, double h, double zc) {
  Sf F; const double R = std::sqrt(rho * rho + (h - zc) * (h - zc)); const int e0 = flipRing(F, rho, 0), e1 = flipRing(F, rho, h);
  std::vector<int> faces; const int cyl = F.cylinder(P3{0, 0, -1}, P3{0, 0, 1}, rho);
  faces.push_back(F.face(cyl, true, {{{e1, false}}, {{e0, true}}}));
  faces.push_back(F.face(F.plane(P3{0, 0, 0}, P3{0, 0, -1}), true, {{{e0, false}}}));
  faces.push_back(F.face(F.sphere(P3{0, 0, zc}, R), true, {{{e1, true}}}));
  FlipSolid s; s.name = "dome"; s.text = F.solid(faces); s.vol = PI * rho * rho * h + flipCapVolume(R, R - (h - zc)); s.closed = 4 * PI * R * R * R / 3; return s;
}
// the slab with a round dimple in its top: less the ball round (0, 0, zc) of radius R (one face of the sphere, concave)
// (other: the slab WITH the ball instead - the part of the sphere above the top plane, looking out: the same edges, the same bounds)
static FlipSolid flipDimple(double L, double H, double zc, double R, bool other = false) {
  Sf F; std::vector<int> faces; Sf::Loop topOut, botOut; flipSlab(F, L, H, faces, topOut, botOut); const int e = flipRing(F, std::sqrt(R * R - (zc - H) * (zc - H)), H);
  faces.push_back(F.face(F.plane(P3{0, 0, H}, P3{0, 0, 1}), true, {topOut, {{e, false}}}));
  faces.push_back(F.face(F.plane(P3{0, 0, 0}, P3{0, 0, -1}), true, {flipBack(botOut)}));
  faces.push_back(F.face(F.sphere(P3{0, 0, zc}, R), other, {{{e, true}}}));
  FlipSolid s; s.name = other ? "ball on a slab" : "dimple"; s.text = F.solid(faces); s.closed = 4 * PI * R * R * R / 3; s.vol = 4 * L * L * H - flipCapVolume(R, R - (zc - H)) + (other ? s.closed : 0);
  if (!other) { const FlipSolid o = flipDimple(L, H, zc, R, true); s.letterFace = 6; s.letterText = o.text; s.letterVol = o.vol; }
  return s;
}
// the thin slab with a ball on it close to its side x = L: the cap above the top of the ball round (cx, 0, H - d), whose
// top circle ends the small gap `gap` before the side. The rest of the sphere (the file with the sense of the cap
// turned) passes through the bottom of the slab AND through its side x = L, and crosses the edge between the two:
// the curves of the sphere with those planes are cut by edges of the faces they cross.
static FlipSolid flipBallSide(double L, double H, double R, double d, double gapPart) {
  Sf F; std::vector<int> faces; Sf::Loop topOut, botOut; flipSlab(F, L, H, faces, topOut, botOut); const double rho = std::sqrt(R * R - d * d), cx = L - rho - gapPart * (R - rho);
  const int v = F.vertex(P3{cx + rho, 0, H}), e = F.edge(v, v, F.circle(P3{cx, 0, H}, P3{0, 0, 1}, P3{1, 0, 0}, rho));
  faces.push_back(F.face(F.plane(P3{0, 0, H}, P3{0, 0, 1}), true, {topOut, {{e, false}}}));
  faces.push_back(F.face(F.plane(P3{0, 0, 0}, P3{0, 0, -1}), true, {flipBack(botOut)}));
  faces.push_back(F.face(F.sphere(P3{cx, 0, H - d}, R), true, {{{e, true}}}));
  FlipSolid s; s.name = "ball at the side"; s.text = F.solid(faces); s.closed = 4 * PI * R * R * R / 3; s.vol = 4 * L * L * H + flipCapVolume(R, R - d); s.crossFace = 6; return s;
}
// a pipe with a bend: a cylinder of radius r along y from (R, -L1, 0) to (R, 0, 0), a quarter of the torus round the z
// axis (R, r) from there to (0, R, 0), a cylinder along -x to (-L2, R, 0), two flat ends. The torus has ONE face, and
// its two edges are tangent edges (the pipes run on into the bend). With the sense of that face turned the file says
// the other three quarters of the torus: they pass through both pipes (a pipe's cylinder meets the torus in one more
// curve beside the circle along which they touch).
static FlipSolid flipElbow(double R, double r, double L1, double L2) {
  Sf F; const P3 up{0, 0, 1}, dy{0, 1, 0}, dx{-1, 0, 0}; const P3 o[4] = {P3{R, -L1, 0}, P3{R, 0, 0}, P3{0, R, 0}, P3{-L2, R, 0}}; const P3 d[4] = {dy, dy, dx, dx}; int c[4];
  for (int k = 0; k < 4; ++k) { const int v = F.vertex(P3{o[k][0], o[k][1], r}); c[k] = F.edge(v, v, F.circle(o[k], d[k], up, r)); }  // (each ring counter-clockwise round the way the pipe runs)
  std::vector<int> faces;
  faces.push_back(F.face(F.plane(o[0], P3{0, -1, 0}), true, {{{c[0], false}}}));
  faces.push_back(F.face(F.cylinder(o[0], dy, r), true, {{{c[1], false}}, {{c[0], true}}}));
  faces.push_back(F.face(F.torus(P3{0, 0, 0}, up, R, r), true, {{{c[2], false}}, {{c[1], true}}}));
  faces.push_back(F.face(F.cylinder(o[2], dx, r), true, {{{c[3], false}}, {{c[2], true}}}));
  faces.push_back(F.face(F.plane(o[3], dx), true, {{{c[3], true}}}));
  FlipSolid s; s.name = "pipe with a bend"; s.text = F.solid(faces); s.closed = 2 * PI * PI * R * r * r; s.vol = PI * r * r * (L1 + L2) + s.closed / 4; s.crossFace = 2; return s;
}
// the slab and the ball round its middle (0, 0, H / 2 + off), R larger than H / 2 + |off|: two caps, two faces of one sphere
static FlipSolid flipLens(double L, double H, double R, double off) {
  Sf F; std::vector<int> faces; Sf::Loop topOut, botOut; flipSlab(F, L, H, faces, topOut, botOut); const double zc = H / 2 + off, tT = H - zc, tB = zc;
  const int eT = flipRing(F, std::sqrt(R * R - tT * tT), H), eB = flipRing(F, std::sqrt(R * R - tB * tB), 0), sph = F.sphere(P3{0, 0, zc}, R);
  faces.push_back(F.face(F.plane(P3{0, 0, H}, P3{0, 0, 1}), true, {topOut, {{eT, false}}}));
  faces.push_back(F.face(F.plane(P3{0, 0, 0}, P3{0, 0, -1}), true, {flipBack(botOut), {{eB, true}}}));
  faces.push_back(F.face(sph, true, {{{eT, true}}}));
  faces.push_back(F.face(sph, true, {{{eB, false}}}));
  FlipSolid s; s.name = "lens"; s.text = F.solid(faces); s.vol = 4 * L * L * H + flipCapVolume(R, R - tT) + flipCapVolume(R, R - tB); s.closed = 4 * PI * R * R * R / 3; return s;
}
// the slab and the ball round its middle, with a round hole of radius rh through both along the z axis: the two faces
// of the sphere are rings (each with a hole), and a cylinder looks at the axis
static FlipSolid flipPiercedLens(double L, double H, double R, double rh) {
  Sf F; std::vector<int> faces; Sf::Loop topOut, botOut; flipSlab(F, L, H, faces, topOut, botOut); const double zc = H / 2, t = H / 2, zh = std::sqrt(R * R - rh * rh);
  const int eT = flipRing(F, std::sqrt(R * R - t * t), H), eB = flipRing(F, std::sqrt(R * R - t * t), 0), hT = flipRing(F, rh, zc + zh), hB = flipRing(F, rh, zc - zh), sph = F.sphere(P3{0, 0, zc}, R);
  faces.push_back(F.face(F.plane(P3{0, 0, H}, P3{0, 0, 1}), true, {topOut, {{eT, false}}}));
  faces.push_back(F.face(F.plane(P3{0, 0, 0}, P3{0, 0, -1}), true, {flipBack(botOut), {{eB, true}}}));
  faces.push_back(F.face(sph, true, {{{eT, true}}, {{hT, false}}}));
  faces.push_back(F.face(sph, true, {{{eB, false}}, {{hB, true}}}));
  faces.push_back(F.face(F.cylinder(P3{0, 0, zc - 2 * R}, P3{0, 0, 1}, rh), false, {{{hT, true}}, {{hB, false}}}));
  FlipSolid s; s.name = "pierced lens"; s.text = F.solid(faces); s.closed = 4 * PI * R * R * R / 3;
  s.vol = 4 * L * L * H + 2 * flipCapVolume(R, R - t) - PI * rh * rh * 2 * zh - 2 * flipCapVolume(R, R - zh); return s;
}
// the slab with a groove: less the torus round the z axis with its middle circle in the top plane (one face of the torus, concave)
// (other: the slab WITH the ring instead - the upper half of the torus, looking out)
static FlipSolid flipGroove(double L, double H, double R, double r, bool other = false) {
  Sf F; std::vector<int> faces; Sf::Loop topOut, botOut; flipSlab(F, L, H, faces, topOut, botOut); const int ci = flipRing(F, R - r, H), co = flipRing(F, R + r, H), top = F.plane(P3{0, 0, H}, P3{0, 0, 1});
  faces.push_back(F.face(top, true, {topOut, {{co, false}}}));
  faces.push_back(F.face(top, true, {{{ci, true}}}));
  faces.push_back(F.face(F.plane(P3{0, 0, 0}, P3{0, 0, -1}), true, {flipBack(botOut)}));
  faces.push_back(F.face(F.torus(P3{0, 0, H}, P3{0, 0, 1}, R, r), other, {{{co, true}}, {{ci, false}}}));
  FlipSolid s; s.name = other ? "ring on a slab" : "groove"; s.text = F.solid(faces); s.closed = 2 * PI * PI * R * r * r; s.vol = 4 * L * L * H + (other ? 1 : -1) * PI * PI * R * r * r;
  if (!other) { const FlipSolid o = flipGroove(L, H, R, r, true); s.letterFace = 7; s.letterText = o.text; s.letterVol = o.vol; }
  return s;
}
// the slab and the torus round the z axis with its middle circle at the height H / 2, r larger than H / 2: two faces of one torus
static FlipSolid flipTorusLens(double L, double H, double R, double r) {
  Sf F; std::vector<int> faces; Sf::Loop topOut, botOut; flipSlab(F, L, H, faces, topOut, botOut); const double t = H / 2, w = std::sqrt(r * r - t * t);
  const int ciT = flipRing(F, R - w, H), coT = flipRing(F, R + w, H), ciB = flipRing(F, R - w, 0), coB = flipRing(F, R + w, 0), top = F.plane(P3{0, 0, H}, P3{0, 0, 1}), bot = F.plane(P3{0, 0, 0}, P3{0, 0, -1}), tor = F.torus(P3{0, 0, t}, P3{0, 0, 1}, R, r);
  faces.push_back(F.face(top, true, {topOut, {{coT, false}}})); faces.push_back(F.face(top, true, {{{ciT, true}}}));
  faces.push_back(F.face(bot, true, {flipBack(botOut), {{coB, true}}})); faces.push_back(F.face(bot, true, {{{ciB, false}}}));
  faces.push_back(F.face(tor, true, {{{coT, true}}, {{ciT, false}}}));
  faces.push_back(F.face(tor, true, {{{coB, false}}, {{ciB, true}}}));
  FlipSolid s; s.name = "torus lens"; s.text = F.solid(faces); s.vol = 4 * L * L * H + 2 * 2 * PI * R * flipSegment(r, t); s.closed = 2 * PI * PI * R * r * r; return s;
}
// a cylinder of radius rho from z = 0 to z = h (its face with a seam edge, or with two bounds)
static FlipSolid flipCylinder(double rho, double h, bool seam) {
  Sf F; const int vA = F.vertex(P3{rho, 0, 0}), vB = F.vertex(P3{rho, 0, h}); const int e0 = F.edge(vA, vA, F.circle(P3{0, 0, 0}, P3{0, 0, 1}, P3{1, 0, 0}, rho)), e1 = F.edge(vB, vB, F.circle(P3{0, 0, h}, P3{0, 0, 1}, P3{1, 0, 0}, rho));
  const int cyl = F.cylinder(P3{0, 0, -1}, P3{0, 0, 1}, rho); std::vector<int> faces;
  if (seam) { const int eS = F.edge(vA, vB, F.line(P3{rho, 0, 0}, P3{rho, 0, h})); faces.push_back(F.face(cyl, true, {{{e0, true}, {eS, true}, {e1, false}, {eS, false}}})); }
  else faces.push_back(F.face(cyl, true, {{{e1, false}}, {{e0, true}}}));
  faces.push_back(F.face(F.plane(P3{0, 0, 0}, P3{0, 0, -1}), true, {{{e0, false}}})); faces.push_back(F.face(F.plane(P3{0, 0, h}, P3{0, 0, 1}), true, {{{e1, true}}}));
  FlipSolid s; s.name = seam ? "cylinder (seam)" : "cylinder"; s.text = F.solid(faces); s.vol = PI * rho * rho * h; return s;
}
// the slab with a round hole through it (the cylinder's face looks at its axis)
static FlipSolid flipHole(double L, double H, double rho) {
  Sf F; std::vector<int> faces; Sf::Loop topOut, botOut; flipSlab(F, L, H, faces, topOut, botOut); const int eT = flipRing(F, rho, H), eB = flipRing(F, rho, 0);
  faces.push_back(F.face(F.plane(P3{0, 0, H}, P3{0, 0, 1}), true, {topOut, {{eT, false}}}));
  faces.push_back(F.face(F.plane(P3{0, 0, 0}, P3{0, 0, -1}), true, {flipBack(botOut), {{eB, true}}}));
  faces.push_back(F.face(F.cylinder(P3{0, 0, -1}, P3{0, 0, 1}, rho), false, {{{eT, true}}, {{eB, false}}}));
  FlipSolid s; s.name = "hole"; s.text = F.solid(faces); s.vol = 4 * L * L * H - PI * rho * rho * H; return s;
}
// the frustum of the cone of the slope t between the circles of radius r0 (z = 0) and r0 + h t (z = h); pointed: the cone from its tip to the circle of radius r0
static FlipSolid flipCone(double r0, double t, double h, bool pointed) {
  Sf F; const double ang = std::atan(t); const int cone = F.cone(P3{0, 0, 0}, P3{0, 0, 1}, r0, ang); FlipSolid s;
  const P3 A{r0, 0, 0}; const int vA = F.vertex(A), e0 = F.edge(vA, vA, F.circle(P3{0, 0, 0}, P3{0, 0, 1}, P3{1, 0, 0}, r0));
  if (pointed) { const P3 T{0, 0, -r0 / t}; const int vT = F.vertex(T), eS = F.edge(vT, vA, F.line(T, A));
    s.name = "cone (pointed)"; s.text = F.solid({F.face(cone, true, {{{eS, true}, {e0, false}, {eS, false}}}), F.face(F.plane(P3{0, 0, 0}, P3{0, 0, 1}), true, {{{e0, true}}})}); s.vol = PI * r0 * r0 * (r0 / t) / 3; return s; }
  const double r1 = r0 + h * t; const P3 B{r1, 0, h}; const int vB = F.vertex(B), e1 = F.edge(vB, vB, F.circle(P3{0, 0, h}, P3{0, 0, 1}, P3{1, 0, 0}, r1)), eS = F.edge(vA, vB, F.line(A, B));
  s.name = "cone"; s.text = F.solid({F.face(cone, true, {{{e0, true}, {eS, true}, {e1, false}, {eS, false}}}), F.face(F.plane(P3{0, 0, 0}, P3{0, 0, -1}), true, {{{e0, false}}}), F.face(F.plane(P3{0, 0, h}, P3{0, 0, 1}), true, {{{e1, true}}})});
  s.vol = PI * h * (r0 * r0 + r0 * r1 + r1 * r1) / 3; return s;
}
// the block [-1, 1]^2 from z = 0 up to the paraboloid z = 2 - (x^2 + y^2) / 2 (a B-spline surface over [-2, 2]^2; its edges are parabolas): 8 - 4/3
static FlipSolid flipParaboloid() {
  Sf F; const double X[4] = {-1, 1, 1, -1}, Y[4] = {-1, -1, 1, 1}; int vb[4], vt[4], eb[4], et[4], ev[4]; P3 b[4], t[4];
  auto bez = [&](const std::vector<P3>& c) { std::string p; for (const P3& x : c) p += (p.empty() ? "" : ",") + Sf::ref(F.pt(x)); const std::string m = std::to_string(c.size());
    return F.add("B_SPLINE_CURVE_WITH_KNOTS(''," + std::to_string(c.size() - 1) + ",(" + p + "),.UNSPECIFIED.,.F.,.F.,(" + m + "," + m + "),(0.,1.),.UNSPECIFIED.)"); };
  for (int i = 0; i < 4; ++i) { b[i] = P3{X[i], Y[i], 0}; t[i] = P3{X[i], Y[i], 1}; vb[i] = F.vertex(b[i]); vt[i] = F.vertex(t[i]); }
  for (int i = 0; i < 4; ++i) { const int j = (i + 1) % 4; eb[i] = F.edge(vb[i], vb[j], F.line(b[i], b[j])); ev[i] = F.edge(vb[i], vt[i], F.line(b[i], t[i])); et[i] = F.edge(vt[i], vt[j], bez({t[i], P3{(X[i] + X[j]) / 2, (Y[i] + Y[j]) / 2, 2}, t[j]})); }
  const double G[3] = {-2, 0, 2}, S[3] = {4, -4, 4}; std::string rows;
  for (int i = 0; i < 3; ++i) { std::string row; for (int j = 0; j < 3; ++j) row += (row.empty() ? "" : ",") + Sf::ref(F.pt(P3{G[i], G[j], 2 - (S[i] + S[j]) / 2})); rows += (rows.empty() ? "(" : ",(") + row + ")"; }
  const int par = F.add("B_SPLINE_SURFACE_WITH_KNOTS('',2,2,(" + rows + "),.UNSPECIFIED.,.F.,.F.,.F.,(3,3),(3,3),(0.,1.),(0.,1.),.UNSPECIFIED.)");
  std::vector<int> faces{F.face(F.plane(P3{0, 0, 0}, P3{0, 0, -1}), true, {{{eb[3], false}, {eb[2], false}, {eb[1], false}, {eb[0], false}}}), F.face(par, true, {{{et[0], true}, {et[1], true}, {et[2], true}, {et[3], true}}})};
  for (int i = 0; i < 4; ++i) { const int j = (i + 1) % 4; const P3 n{(X[i] + X[j]) / 2, (Y[i] + Y[j]) / 2, 0}; faces.push_back(F.face(F.plane(b[i], n), true, {{{eb[i], true}, {ev[j], true}, {et[i], false}, {ev[i], false}}})); }
  FlipSolid s; s.name = "paraboloid block"; s.text = F.solid(faces); s.vol = 8 - 4.0 / 3; return s;
}
// all of them, of the sizes k = 0 (fixed) or drawn from `u` (a number in [0, 1) at every call)
static std::vector<FlipSolid> flipSolids(const std::function<double()>& u) {
  auto in = [&](double a, double b) { return a + (b - a) * u(); };
  std::vector<FlipSolid> v;
  v.push_back(flipCap(in(1, 2), in(-0.4, 0.6)));
  { FlipSolid s = flipDome(in(0.8, 1.2), in(2.5, 3.5), in(1.8, 2.3)); s.crossFace = 2; v.push_back(s); }  // (the rest of its sphere passes through the cylinder; vol - closed of either sign)
  { const double rho = in(0.9, 1.1), h = in(5.5, 6.5), dz = in(0.25, 0.4); FlipSolid s = flipDome(rho, h, h - dz); s.name = "long dome"; s.crossFace = 2; v.push_back(s); }
  { const double L = in(2.5, 3.5), H = in(1.5, 2.5), dz = in(0.2, 0.7), R = in(1.0, 1.4); v.push_back(flipDimple(L, H, H + dz, R)); }
  v.push_back(flipLens(in(2.5, 3.5), in(1.0, 1.4), in(1.0, 1.5), in(-0.15, 0.15)));
  v.push_back(flipPiercedLens(in(2.5, 3.5), in(1.0, 1.4), in(1.0, 1.5), in(0.25, 0.45)));
  v.push_back(flipGroove(in(3.0, 3.5), in(1.5, 2.0), in(1.4, 1.8), in(0.4, 0.7)));
  v.push_back(flipTorusLens(in(3.0, 3.5), in(0.6, 0.8), in(1.4, 1.8), in(0.5, 0.7)));
  v.push_back(flipCylinder(in(0.8, 1.5), in(1, 3), true));
  v.push_back(flipCylinder(in(0.8, 1.5), in(1, 3), false));
  v.push_back(flipHole(in(2.5, 3.5), in(1, 2), in(0.6, 1.4)));
  v.push_back(flipCone(in(0.8, 1.2), in(0.3, 0.6), in(1, 2), false));
  v.push_back(flipCone(in(0.8, 1.2), in(0.3, 0.6), 0, true));
  v.push_back(flipParaboloid());
  // (a face that is the only one of its sphere or torus, the rest of the surface through another face - with the two domes above)
  { const double rho = in(0.9, 1.1), h = in(3.0, 3.4); FlipSolid s = flipDome(rho, h, h * in(0.52, 0.56)); s.name = "fat dome"; s.crossFace = 2; v.push_back(s); }  // (vol - closed < 0 always; the long dome: > 0 always)
  { const double L = in(2.5, 3.5), H = in(0.4, 0.6), dz = in(0.2, 0.3), R = in(1.0, 1.4); FlipSolid s = flipDimple(L, H, H + dz, R, true); s.name = "ball on a thin slab"; s.crossFace = 6; v.push_back(s); }  // (the rest of the sphere passes through the bottom of the slab)
  { const double L = in(3.0, 3.5), H = in(0.25, 0.35), R = in(1.4, 1.8), r = in(0.4, 0.7); FlipSolid s = flipGroove(L, H, R, r, true); s.name = "ring on a thin slab"; s.crossFace = 7; v.push_back(s); }  // (the torus version: the lower half of the torus passes through the bottom)
  { const double d = in(0.3, 0.35), zc = in(0.02, 0.15); v.push_back(flipBallSide(in(2.8, 3.2), d + zc, in(0.98, 1.02), d, 0.2)); }  // (the rest of the sphere through two faces and across their common edge)
  v.push_back(flipElbow(in(2.6, 3.4), in(0.8, 1.1), in(8, 9), in(8, 9)));  // (vol - closed > 0)
  { FlipSolid s = flipElbow(in(2.6, 3.4), in(0.8, 1.1), in(1.5, 2.5), in(1.5, 2.5)); s.name = "short pipe with a bend"; v.push_back(s); }  // (vol - closed < 0)
  return v;
}

// the slab with n balls on it (2026-12-16): ball i round (c[i][0], c[i][1], H + dz[i]) of radius R[i] > dz[i] - the part of
// it above the top, one face of its sphere each; faces 6 .. 6 + n - 1. With R[i] - dz[i] > H the rest of sphere i (the
// file with the sense of face 6 + i turned) passes through the bottom of the slab. With more than 12 balls the check
// of that has more than 12 pairs of surfaces whose curve must be worked out (every sphere with the top, at least).
static FlipSolid flipBalls(double L, double H, const std::vector<std::array<double, 2>>& c, const std::vector<double>& R, const std::vector<double>& dz) {
  Sf F; std::vector<int> faces; Sf::Loop topOut, botOut; flipSlab(F, L, H, faces, topOut, botOut); std::vector<int> e; std::vector<Sf::Loop> top{topOut}; double balls = 0;
  for (size_t i = 0; i < c.size(); ++i) { const double rho = std::sqrt(R[i] * R[i] - dz[i] * dz[i]); const int v = F.vertex(P3{c[i][0] + rho, c[i][1], H});
    e.push_back(F.edge(v, v, F.circle(P3{c[i][0], c[i][1], H}, P3{0, 0, 1}, P3{1, 0, 0}, rho))); top.push_back({{e.back(), false}}); }
  faces.push_back(F.face(F.plane(P3{0, 0, H}, P3{0, 0, 1}), true, top));
  faces.push_back(F.face(F.plane(P3{0, 0, 0}, P3{0, 0, -1}), true, {flipBack(botOut)}));
  for (size_t i = 0; i < c.size(); ++i) { faces.push_back(F.face(F.sphere(P3{c[i][0], c[i][1], H + dz[i]}, R[i]), true, {{{e[i], true}}})); balls += 4 * PI * R[i] * R[i] * R[i] / 3 - flipCapVolume(R[i], R[i] - dz[i]); }
  FlipSolid s; s.name = std::to_string(c.size()) + " balls on a slab"; s.text = F.solid(faces); s.vol = 4 * L * L * H + balls; return s;
}
// (n balls on a grid of 4 columns, the sizes drawn from u)
static FlipSolid flipBallGrid(int n, const std::function<double()>& u, std::vector<double>* closed = nullptr) {
  auto in = [&](double a, double b) { return a + (b - a) * u(); }; const double H = in(0.18, 0.24), pitch = 1.5; const int rows = (n + 3) / 4; const double L = std::max(4, rows) * pitch / 2 + 0.5;
  std::vector<std::array<double, 2>> c; std::vector<double> R, dz;
  for (int i = 0; i < n; ++i) { c.push_back({(i % 4 - 1.5) * pitch + in(-0.1, 0.1), (i / 4 - (rows - 1) / 2.0) * pitch + in(-0.1, 0.1)}); R.push_back(in(0.45, 0.55)); dz.push_back(in(0.08, 0.14)); if (closed) closed->push_back(4 * PI * R.back() * R.back() * R.back() / 3); }
  return flipBalls(L, H, c, R, dz);
}
// the slab with a round dimple in its top whose lowest point is the height `gap` above the bottom (gap 0: the dimple
// touches the bottom in one point; gap < 0: by the letter the dimple passes through the bottom - no solid)
static FlipSolid flipDeepDimple(double L, double H, double R, double gap) {
  FlipSolid s = flipDimple(L, H, gap + R, R); s.name = "deep dimple"; s.letterFace = -1; return s;
}
// ---- the tests, for either reader (`read`: text -> solid, or the reason; a refusal thrown as "internal" is a failure).
// needs CHECK, now(), Dimple / dimpleFile (tests_tb_dimple.inc), Sink / sinkFile (tests_tb_sink.inc).
struct FlipTally { int files = 0, refused = 0, letter = 0, same = 0, wrong = 0, thrown = 0, cross = 0, crossRefused = 0, crossProof = 0, crossShown = 0, crossPos = 0, crossNeg = 0; };
typedef std::function<bool(const std::string&, TbSolid&, std::string&)> FlipRead;
static bool flipNear(double a, double b) { return std::fabs(a - b) <= 1e-8 * std::max(std::fabs(a), std::fabs(b)); }
// one file with a face turned: refused; or read as the other valid solid it is the file of, with the volume of that
// solid's formula (letter); `same`: read with the volume of the solid as it was; anything else is wrong.
// cross...: the files whose turned face is the only one of its closed surface and passes through another face (all
// must be refused; crossProof: by the check of that itself - crossShown of them: a piece of the curve of the two
// surfaces proved to lie in both faces, the others: not proved NOT to pass through (the bend of a pipe: no plane
// through its tangent edge parts the faces); crossPos / crossNeg: the sign of vol - closed)
static void flipJudge(const FlipRead& read, const FlipSolid& s, int k, int m, FlipTally& t, bool say) {
  const std::string text = flipFace(s.text, k, m); TbSolid T; std::string why; bool ok = false;
  try { ok = read(text, T, why); } catch (const BoolError& e) { why = e.what(); if (std::string(e.stage) == "internal") ++t.thrown; }
  const bool crossing = m == FLIP_SENSE && k == s.crossFace;
  if (crossing) { ++t.cross; ++(s.vol - s.closed > 0 ? t.crossPos : t.crossNeg); if (!ok) { ++t.crossRefused; if (why.find("through another face") != std::string::npos) ++t.crossProof; if (why.find("passes through another face") != std::string::npos) ++t.crossShown; } }
  ++t.files; if (!ok) { ++t.refused; return; }
  const double v = tbVolume(T).mean();
  if (m == FLIP_SENSE && k == s.letterFace && text == s.letterText && flipNear(v, s.letterVol)) { ++t.letter; return; }
  if (flipNear(v, s.vol)) ++t.same; else ++t.wrong;
  if (say) std::printf("    %s, face %d (%s), %s: READ with the volume %.12g (the solid's: %.12g)%c", s.name.c_str(), k, flipFaceKind(s.text, k).c_str(), flipName(m), v, s.vol, 10);
}
// ---- 2026-12-16: the check that the only face of a sphere or torus passes through no other face, with the faces
// covered by boxes first (tb.hpp, faceCover) and no limit on the pairs of surfaces whose curve is worked out
// (tbCrossPairs() was 12 until then: on a solid with more such pairs a face turned was read when its pair came late).
// All of it with tbCrossScope() == 2, the default.
static void flipManyTests(const FlipRead& read, const char* reader, const std::vector<char>& isRead, int randomN) {
  std::printf("[a face turned on a solid with more than 12 pairs of surfaces to ask; the covers of the faces (%s)]%c", reader, 10); const double t0 = now();
  const int scope0 = tbCrossScope(), pairs0 = tbCrossPairs(), cap0 = tbCrossCoverCap(); const bool sieve0 = tbFileSieves(); tbCrossScope() = 2; tbFileSieves() = false;
  struct Got { bool ok = false, internal = false; double v = 0; std::string why; };
  auto get = [&](const std::string& text) { Got g; TbSolid T; try { g.ok = read(text, T, g.why); } catch (const BoolError& e) { g.why = e.what(); if (std::string(e.stage) == "internal") g.internal = true; } if (g.ok) g.v = tbVolume(T).mean(); return g; };
  const char* const shown = "passes through another face";
  // (1) known: 14 balls on a slab. Read with the volume of the formula. The sense of the first, the 13th and the
  //     last ball turned: each refused, the passing through proved. And the same file as it was checked until
  //     2026-12-16 (12 pairs, no covers): the first refused, the last READ with the volume less its ball - the
  //     limit is what this test is about.
  { std::vector<double> closed; const FlipSolid s = flipBallGrid(14, [] { return 0.5; }, &closed); const Got base = get(s.text);
    CHECK(base.ok); CHECK(!base.internal); if (base.ok) CHECK(flipNear(base.v, s.vol));
    if (!base.ok) std::printf("    %s: not read by this reader: %s%c", s.name.c_str(), base.why.substr(0, 160).c_str(), 10);
    int refusedN = 0, shownN = 0, oldRead = 0, oldShown = 0;
    if (base.ok) for (int k : {0, 12, 13}) { const Got g = get(flipFace(s.text, 6 + k, FLIP_SENSE)); CHECK(!g.ok); CHECK(!g.internal); if (!g.ok) ++refusedN; if (g.why.find(shown) != std::string::npos) ++shownN; }
    if (base.ok) { CHECK(refusedN == 3); CHECK(shownN == 3); }
    if (base.ok) { tbCrossPairs() = 12; tbCrossCoverCap() = 0;
      { const Got g = get(flipFace(s.text, 6, FLIP_SENSE)); CHECK(!g.ok); if (g.why.find(shown) != std::string::npos) ++oldShown; }
      { const Got g = get(flipFace(s.text, 6 + 13, FLIP_SENSE)); if (g.ok) { ++oldRead; CHECK(flipNear(g.v, s.vol - closed[13])); } }
      { const Got g = get(s.text); CHECK(g.ok && flipNear(g.v, s.vol)); }
      tbCrossPairs() = pairs0; tbCrossCoverCap() = cap0; CHECK(oldShown == 1); CHECK(oldRead == 1); }
    std::printf("  14 balls on a slab: read %d (volume %.12g, formula %.12g); the first, 13th, 14th ball turned: %d of 3 refused, %d proved to pass through the bottom; with 12 pairs and no covers (the check until 2026-12-16): the first proved %d, the 14th READ with the volume less its ball %d%c", (int)base.ok, base.v, s.vol, refusedN, shownN, oldShown, oldRead, 10); }
  // (2) faces that touch, nearly touch, and pass through one another without any face turned: the dimple whose lowest
  //     point lies above the bottom of the slab (read: the covers or the curve say the two faces are apart), in it
  //     (one common point: the two faces do not pass through one another - never refused as passing through), below
  //     it by 0.1 and 0.2 (by the letter the dimple's face passes through the bottom: refused, by this check or an
  //     earlier one). Below it by 1e-3 and by 1e-6 the two surfaces meet at a small angle and their curve is not
  //     followed ("touch or nearly touch"): until 2026-12-16 that pair was "not proved", and with tbCrossScope() == 2
  //     the file was read (by tbSolidOfBrep; measured). Now one point where the two surfaces cross is proved to lie
  //     inside both faces (tbCrossWitness()): refused. Without that proof: reported, read or refused.
  { int readN = 0, wrong = 0, shownTouch = 0, deepRefused = 0, deepShown = 0, internalN = 0; const double L = 3, H = 1, R = 1.25;
    for (double gap : {0.25, 1e-3, 1e-6}) { const FlipSolid s = flipDeepDimple(L, H, R, gap); const Got g = get(s.text); if (g.internal) ++internalN; CHECK(g.ok); if (g.ok) { ++readN; if (!flipNear(g.v, s.vol)) ++wrong; } else std::printf("    deep dimple, gap %g: %s%c", gap, g.why.substr(0, 200).c_str(), 10); }
    { const FlipSolid s = flipDeepDimple(L, H, R, 0); const Got g = get(s.text); if (g.internal) ++internalN; if (g.why.find(shown) != std::string::npos) ++shownTouch; if (g.ok && !flipNear(g.v, s.vol)) ++wrong;
      std::printf("    the dimple that touches the bottom in one point: %s%c", g.ok ? "read (with the volume of the formula: the two faces touch, neither passes through the other)" : g.why.substr(0, 200).c_str(), 10); }
    int shallowShown = 0, shallowOld = 0;
    for (double gap : {-1e-3, -1e-6}) { const FlipSolid s = flipDeepDimple(L, H, R, gap); const Got g = get(s.text); if (g.internal) ++internalN; CHECK(!g.ok); if (g.why.find(shown) != std::string::npos) ++shallowShown;
      if (g.ok) std::printf("    the dimple %g below the bottom: READ with the volume %.12g%c", -gap, g.v, 10);
      const bool w0 = tbCrossWitness(); tbCrossWitness() = false; const Got o = get(s.text); tbCrossWitness() = w0; if (o.internal) ++internalN; if (o.ok) ++shallowOld; }
    CHECK(shallowShown == 2);
    std::printf("  the dimple 1e-3 and 1e-6 below the bottom (no solid; the surfaces meet at a small angle): %d of 2 proved to pass through; without the proof by one point: %d of 2 READ (not proved either way, and with tbCrossScope() == 2 that passes)%c", shallowShown, shallowOld, 10);
    for (double gap : {-0.1, -0.2}) { const FlipSolid s = flipDeepDimple(L, H, R, gap); const Got g = get(s.text); if (g.internal) ++internalN; CHECK(!g.ok); if (!g.ok) ++deepRefused; if (g.why.find(shown) != std::string::npos) ++deepShown;
      if (g.ok) std::printf("    deep dimple, gap %g: READ with the volume %.12g%c", gap, g.v, 10); else if (g.why.find(shown) == std::string::npos) std::printf("    deep dimple, gap %g: refused by another check: %s%c", gap, g.why.substr(0, 160).c_str(), 10); }
    CHECK(wrong == 0); CHECK(shownTouch == 0); CHECK(internalN == 0); CHECK(deepRefused == 2);
    std::printf("  the dimple above the bottom of its slab (gaps 0.25, 1e-3, 1e-6): %d of 3 read with the volume of the formula; touching it: never \"passes through\" (%d); below it (-0.1, -0.2): %d of 2 refused, %d by the proof of passing through%c", readN, shownTouch, deepRefused, deepShown, 10); }
  // (3) the covers against the check without them (two ways to the same answer): every solid of the list above and
  //     every file with the sense of a curved face turned, read with the covers and without - read or refused the
  //     same, the same volume, "passes through" proved for the same files. (Without the proof by one point, which
  //     needs the covers: the covers as a sieve only.) Then the proof by one point: it refuses no solid of the list,
  //     and the files it refuses beyond those are files with a face turned.
  { const std::vector<FlipSolid> fixed = flipSolids([] { return 0.5; }); int files = 0, differ = 0, shownBoth = 0; const bool w0 = tbCrossWitness(); tbCrossWitness() = false;
    for (size_t i = 0; i < fixed.size(); ++i) { if (i < isRead.size() && !isRead[i]) continue; const FlipSolid& s = fixed[i]; const int nf = flipFaceCount(s.text);
      for (int k = -1; k < nf; ++k) { if (k >= 0 && flipFaceKind(s.text, k) == "PLANE") continue; const std::string text = k < 0 ? s.text : flipFace(s.text, k, FLIP_SENSE);
        tbCrossCoverCap() = cap0; const Got a = get(text); tbCrossCoverCap() = 0; const Got b = get(text); tbCrossCoverCap() = cap0; ++files;
        const bool sa = a.why.find(shown) != std::string::npos, sb = b.why.find(shown) != std::string::npos;
        if (a.ok != b.ok || sa != sb || (a.ok && !flipNear(a.v, b.v))) { ++differ; std::printf("    %s, face %d: with the covers %s, without %s%c", s.name.c_str(), k, a.ok ? "read" : a.why.substr(0, 120).c_str(), b.ok ? "read" : b.why.substr(0, 120).c_str(), 10); }
        if (sa && sb) ++shownBoth; } }
    CHECK(differ == 0); CHECK(shownBoth >= 4);
    std::printf("  with the covers and without (no proof by one point): %d files (solids and curved faces turned), %d answered differently; proved to pass through either way: %d%c", files, differ, shownBoth, 10);
    int more = 0, lostSolid = 0, bent = 0, bentShown = 0;
    for (size_t i = 0; i < fixed.size(); ++i) { if (i < isRead.size() && !isRead[i]) continue; const FlipSolid& s = fixed[i]; const int nf = flipFaceCount(s.text);
      for (int k = -1; k < nf; ++k) { if (k >= 0 && flipFaceKind(s.text, k) == "PLANE") continue; const std::string text = k < 0 ? s.text : flipFace(s.text, k, FLIP_SENSE);
        tbCrossWitness() = false; const Got a = get(text); tbCrossWitness() = true; const Got b = get(text);
        if (k < 0) { if (!b.ok || !flipNear(b.v, s.vol)) ++lostSolid; continue; }
        if (a.ok && !b.ok) { ++more; CHECK(b.why.find(shown) != std::string::npos); CHECK(!flipNear(a.v, s.vol)); std::printf("    %s, face %d turned: read with the volume %.12g without the proof by one point (the solid's: %.12g), refused with it%c", s.name.c_str(), k, a.v, s.vol, 10); }
        if (!a.ok && b.ok) CHECK(false);
        if (k == s.crossFace && s.name.find("pipe with a bend") != std::string::npos) { ++bent; if (b.why.find(shown) != std::string::npos) ++bentShown; } } }
    tbCrossWitness() = w0; CHECK(lostSolid == 0); CHECK(bent == bentShown);
    std::printf("  the proof by one point: solids of the list refused by it %d; files with a face turned that were read without it and are refused with it: %d; pipes with a bend whose torus is turned: %d, proved to pass through the pipe: %d%c", lostSolid, more, bent, bentShown, 10); }
  // (4) random: 13 to 16 balls of random sizes and places; the solid read with the volume of its formula, a ball
  //     from the 13th on turned: refused, the passing through proved.
  { std::mt19937 rng(20261216); int baseRead = 0, refusedN = 0, shownN = 0, internalN = 0;
    for (int it = 0; it < randomN; ++it) { auto u = [&] { return (double)(rng() % 100000) / 100000.0; }; const int n = 13 + (int)(rng() % 4); const FlipSolid s = flipBallGrid(n, u); const int k = 12 + (int)(rng() % (unsigned)(n - 12));
      const Got base = get(s.text); if (base.internal) ++internalN; if (base.ok && flipNear(base.v, s.vol)) ++baseRead; else std::printf("    %s: %s%c", s.name.c_str(), base.ok ? "a wrong volume" : base.why.substr(0, 160).c_str(), 10);
      const Got g = get(flipFace(s.text, 6 + k, FLIP_SENSE)); if (g.internal) ++internalN; if (!g.ok) ++refusedN; if (g.why.find(shown) != std::string::npos) ++shownN;
      if (g.ok) std::printf("    %s, ball %d turned: READ with the volume %.12g (the solid's: %.12g)%c", s.name.c_str(), k, g.v, s.vol, 10); }
    CHECK(baseRead == randomN); CHECK(refusedN == randomN); CHECK(shownN == randomN); CHECK(internalN == 0);
    std::printf("  %d random slabs with 13 to 16 balls: %d read with the volume of their formulas; a ball from the 13th on turned: %d refused, %d proved to pass through%c", randomN, baseRead, refusedN, shownN, 10); }
  // (5) random: dimples of random sizes whose lowest point is a random small height above the bottom of the slab
  //     (a solid: read, with the volume of its formula - the proof by one point finds no point) or below it (no
  //     solid: refused).
  { std::mt19937 rng(20261217); int aboveRead = 0, belowRefused = 0, belowShown = 0, internalN = 0;
    for (int it = 0; it < randomN; ++it) { auto u = [&] { return (double)(rng() % 100000) / 100000.0; }; const double H = 0.5 + u(), R = H + 0.2 + u(), L = R + 1 + u(), gap = std::pow(10.0, -1.0 - 5.0 * u()) * std::min(H, 1.0);
      { const FlipSolid s = flipDeepDimple(L, H, R, gap); const Got g = get(s.text); if (g.internal) ++internalN; if (g.ok && flipNear(g.v, s.vol)) ++aboveRead; else std::printf("    dimple L %.6g H %.6g R %.6g, %.3g above the bottom: %s%c", L, H, R, gap, g.ok ? "a wrong volume" : g.why.substr(0, 160).c_str(), 10); }
      { const FlipSolid s = flipDeepDimple(L, H, R, -gap); const Got g = get(s.text); if (g.internal) ++internalN; if (!g.ok) ++belowRefused; else std::printf("    dimple L %.6g H %.6g R %.6g, %.3g below the bottom: READ with the volume %.12g%c", L, H, R, gap, g.v, 10); if (g.why.find(shown) != std::string::npos) ++belowShown; } }
    CHECK(aboveRead == randomN); CHECK(belowRefused == randomN); CHECK(internalN == 0);
    std::printf("  %d random dimples a small height (1e-6 .. 1e-1 of the slab) above the bottom: %d read with the volume of their formulas; the same below it: %d refused, %d proved to pass through%c", randomN, aboveRead, belowRefused, belowShown, 10); }
  tbCrossScope() = scope0; tbCrossPairs() = pairs0; tbCrossCoverCap() = cap0; tbFileSieves() = sieve0;
  std::printf("  (%.1f s)%c", now() - t0, 10);
}
static void flipTests(const FlipRead& read, const char* reader, int unreadAllowed, int randomN) {
  std::printf("[faces written the wrong way round (%s): the sense of a face, its bounds, its loops, both]%c", reader, 10); const double t0 = now();
  const int scope0 = tbOverlapScope(); const bool flat0 = tbFlatProof(), sieve0 = tbFileSieves();
  // (Everything below but the last part is asked with tbCrossScope() == 1: a solid of which it is not PROVED that the only
  //  face of a sphere or torus passes through no other face is refused. The default is 2 - refused only where the
  //  passing through is proved; the last part, (6), says what is still read with it.)
  const int crossDefault = tbCrossScope(); tbCrossScope() = 1;
  const std::vector<FlipSolid> fixed = flipSolids([] { return 0.5; });
  // (1) the solids as they are: read, the volume that of the formula; the two that are the files of a face turned: read as what they are
  int readN = 0; std::vector<char> isRead(fixed.size(), 0);
  for (size_t i = 0; i < fixed.size(); ++i) { const FlipSolid& s = fixed[i]; TbSolid T; std::string why; bool ok = false; try { ok = read(s.text, T, why); } catch (const BoolError& e) { why = std::string("THROWN: ") + e.what(); }
    if (ok) { const double v = tbVolume(T).mean(); CHECK(flipNear(v, s.vol)); if (flipNear(v, s.vol)) { ++readN; isRead[i] = 1; } else std::printf("    %s: volume %.15g, wanted %.15g%c", s.name.c_str(), v, s.vol, 10); }
    else { CHECK(why.find("THROWN") == std::string::npos); std::printf("    %s: not read by this reader: %s%c", s.name.c_str(), why.substr(0, 160).c_str(), 10); } }
  CHECK(readN >= (int)fixed.size() - unreadAllowed);
  int lettersRead = 0;
  for (const FlipSolid& s : fixed) if (s.letterFace >= 0) { CHECK(flipFace(s.text, s.letterFace, FLIP_SENSE) == s.letterText);  // (the file of the face turned IS the file of the other solid, sign for sign)
    TbSolid T; std::string why; bool ok = false; try { ok = read(s.letterText, T, why); } catch (const BoolError&) {} if (ok) { CHECK(flipNear(tbVolume(T).mean(), s.letterVol)); ++lettersRead; } }
  std::printf("  %d of %zu solids read with the volume of their formulas; %d files of another solid (a ball in a socket, a ring in a groove) read as that solid%c", readN, fixed.size(), lettersRead, 10);
  std::printf("  (the dimple and the groove with the sense of their curved face turned are, letter for letter, the files of those other VALID solids - checked above, text against text - and are read with the volume of the formula of that solid: right answers, no hole)%c", 10);
  // (2) every face of every solid turned in the four ways, with the looks at the file (doubles) and without them: nothing
  //     is read as a solid it is not the file of, and what the looks refuse the proofs refuse
  FlipTally with, without;
  for (int pass = 0; pass < 2; ++pass) { tbFileSieves() = pass == 0; FlipTally& t = pass == 0 ? with : without;
    for (size_t i = 0; i < fixed.size(); ++i) { if (!isRead[i]) continue; const int nf = flipFaceCount(fixed[i].text); for (int k = 0; k < nf; ++k) for (int m = 0; m < 4; ++m) flipJudge(read, fixed[i], k, m, t, true); }
    CHECK(t.wrong == 0); CHECK(t.same == 0); CHECK(t.thrown == 0); CHECK(t.refused + t.letter == t.files); CHECK(t.letter == lettersRead); CHECK(t.crossRefused == t.cross);
    if (pass == 1) CHECK(t.crossProof == t.cross);  // (without the looks: every one by the check itself)
    std::printf("  %s the looks at the file: %d files, %d refused, %d read as the other valid solid they are the file of (with that solid's volume), %d wrong; the only face of a sphere or torus turned so that it passes through another face: %d files, %d refused (%d by the check of that: %d proved to pass through, %d not proved not to), read: %d (the hole that was left until 2026-12-13)%c", pass == 0 ? "with" : "without", t.files, t.refused, t.letter, t.wrong + t.same, t.cross, t.crossRefused, t.crossProof, t.crossShown, t.crossProof - t.crossShown, t.cross - t.crossRefused, 10); }
  CHECK(with.refused == without.refused);
  // (the socket whose sphere passes through the corners of the hole: six faces of one sphere that meet in vertices only)
  { tbFileSieves() = false; int refusedN = 0, proofs = 0;
    const bool first = std::string(reader) == "tbSolidOfBrep"; int filesN = 0;  // (the first reader takes 25 s for one of these: it is given two of the four)
    for (int k = 0; k < 4; ++k) { if (first && (k == 1 || k == 2)) continue; ++filesN; Dimple d; if (!first) d.fillet = 0.5; if (k == 0) d.flipLune = true; if (k == 1) d.flipLunes = true; if (k == 2) d.turnLune = true; if (k == 3) d.flipAll = true;
      TbSolid T; std::string why; bool ok = false; try { ok = read(dimpleFile(d), T, why); } catch (const BoolError& e) { why = e.what(); CHECK(std::string(e.stage) != "internal"); }
      CHECK(!ok); if (!ok) ++refusedN; if (k < 2 && why.find("lie in one another") != std::string::npos) ++proofs; }
    CHECK(proofs == (first ? 1 : 2)); std::printf("  the socket with a lune, all lunes, a lune and its bounds, every face the wrong way, without the looks at the file: %d of %d refused (%d by \"two faces of one surface lie in one another\")%c", refusedN, filesN, proofs, 10); }
    // (2026-12-16: the socket whose countersink - a cone - passes through the corners of the hole: the lunes of one cone that meet in
    //  vertices only. Read at the second reading (step_tb.hpp, coneCornerPass); with a lune turned it must be refused there too.)
    { tbFileSieves() = false; const bool first = std::string(reader) == "tbSolidOfBrep"; int refusedC = 0, filesC = 0;
      for (int k = 0; k < 4; ++k) { if (first && (k == 1 || k == 2)) continue; ++filesC; Sink d = sinkRegular(6); if (!first) d.fillet = 0.5; if (k == 0) d.flipLune = true; if (k == 1) d.flipLunes = true; if (k == 2) d.turnLune = true; if (k == 3) d.flipAll = true;
        TbSolid T; std::string why; bool ok = false; try { ok = read(sinkFile(d), T, why); } catch (const BoolError& e) { why = e.what(); CHECK(std::string(e.stage) != "internal"); }
        CHECK(!ok); if (!ok) ++refusedC; }
      std::printf("  the socket with a countersink through its corners, a lune, all lunes, a lune and its bounds, every face the wrong way, without the looks at the file: %d of %d refused%c", refusedC, filesC, 10); }
  // (3) what the two proofs are for: without them (and without the looks) the same files are read
  // (Since 2026-12-19 the check asks every face for one connected part of its surface by default - tbRingOne: that
  //  alone refuses some of these files, where the turned face is the rest of its sphere in two parts. What the two
  //  proofs are for is measured as it was, without that; and then with it: never more wrong than without.)
  { tbFileSieves() = false; tbOverlapScope() = 0; tbFlatProof() = false; FlipTally t, t1; const bool one0 = tbRingOne();
    for (int pass = 0; pass < 2; ++pass) { tbRingOne() = pass == 1;
      for (size_t i = 0; i < fixed.size(); ++i) { if (!isRead[i]) continue; const int nf = flipFaceCount(fixed[i].text); for (int k = 0; k < nf; ++k) flipJudge(read, fixed[i], k, FLIP_SENSE, pass == 0 ? t : t1, false); } }
    tbRingOne() = one0; CHECK(t1.wrong <= t.wrong && t1.same <= t.same && t1.files == t.files);
    std::printf("  ... and asking every face for one connected part: %d and %d%c", t1.wrong, t1.same, 10);
    CHECK(t.wrong >= 6); CHECK(t.same >= 10);  // (two faces of the lens, of the pierced lens, of the torus lens: the solid less a ball or a ring; every flat face: "the same solid", its face held as the rest of the plane)
    std::printf("  without the proofs and the looks: of %d files with the sense of a face turned, %d are read with the volume of the solid less its sphere or torus, %d with the volume of the solid itself (a flat face held as the rest of its plane)%c", t.files, t.wrong, t.same, 10);
    tbOverlapScope() = scope0; tbFlatProof() = flat0; tbFileSieves() = sieve0; }
  // (4) the solid itself with a face turned, past any reader: the sign of the face and the side of each of its edges the
  //     other way round (the same edges, run the same way). tbCheck refuses it with the proofs and passes it without.
  { int turned = 0, refusedN = 0, passedOff = 0, sameFlux = 0;
    for (size_t i = 0; i < fixed.size(); ++i) { if (!isRead[i] || (fixed[i].name != "lens" && fixed[i].name != "torus lens" && fixed[i].name != "pierced lens")) continue;
      TbSolid T; std::string why; if (!read(fixed[i].text, T, why)) continue; const double v0 = tbVolume(T).mean();
      for (size_t f = 0; f < T.faces.size(); ++f) { TbSolid X = T; X.faces[f].sign = -X.faces[f].sign; for (TbUse& u : X.faces[f].uses) u.side = -u.side; ++turned;
        bool flat = true; for (const BezierPatch& bp : T.surfaces[(size_t)T.faces[f].surf]) if (!nbool_detail::flatPatch(bp).flat) flat = false;
        bool refusedNow = false; try { tbCheck(X); } catch (const BoolError& e) { refusedNow = std::string(e.stage) == "unsupported"; } CHECK(refusedNow); if (refusedNow) ++refusedN;
        tbOverlapScope() = 0; tbFlatProof() = false; bool passed = true; try { tbCheck(X); } catch (const BoolError&) { passed = false; } tbOverlapScope() = scope0; tbFlatProof() = flat0;
        if (passed) { ++passedOff; if (flat && flipNear(tbVolume(X).mean(), v0)) ++sameFlux; } } }
    CHECK(turned >= 20); CHECK(passedOff >= 6); CHECK(sameFlux >= 4);
    std::printf("  solids with one face turned in the books: %d, tbCheck refuses %d; without the proofs it passes %d of them (%d flat ones with the flux of the solid as it was)%c", turned, refusedN, passedOff, sameFlux, 10); }
  // (4c) the face that is the only one of its sphere or torus, turned in the books (past any reader, past the check of
  //      the volume): tbCheck refuses it by the proof that it passes through another face, whatever the sign of the
  //      flux that would be left; without that proof (tbCrossScope 0: what tbCheck was) it passes, with the flux
  //      vol - closed - the wrong volume that was read. And the solid as it is passes with the proof.
  { const int cross0 = tbCrossScope(); int solidsN = 0, refusedN = 0, shownN = 0, passedOff = 0, pos = 0, neg = 0;
    for (size_t i = 0; i < fixed.size(); ++i) { const FlipSolid& s = fixed[i]; if (!isRead[i] || s.crossFace < 0) continue;
      TbSolid T; std::string why; if (!read(s.text, T, why)) continue; ++solidsN; ++(s.vol - s.closed > 0 ? pos : neg);
      bool fine = true; try { tbCheck(T); } catch (const BoolError&) { fine = false; } CHECK(fine);
      int curved = -1, curvedN = 0; { tb_detail::Ctx C(T);  // (the face of the surface without a border: every side of every patch a seam or a pole)
        for (size_t f = 0; f < T.faces.size(); ++f) { bool border = false; for (const auto& sides : C.seam(T.faces[f].surf)) for (const auto& mt : sides) if (!mt.point && mt.patch < 0) border = true; if (!border) { curved = (int)f; ++curvedN; } } }
      CHECK(curvedN == 1); if (curvedN != 1) continue;  // (the dome, the ball, the ring)
      TbSolid X = T; X.faces[(size_t)curved].sign = -X.faces[(size_t)curved].sign; for (TbUse& u : X.faces[(size_t)curved].uses) u.side = -u.side;
      std::string msg; bool refusedNow = false; try { tbCheck(X); } catch (const BoolError& e) { refusedNow = std::string(e.stage) == "unsupported"; msg = e.what(); }
      CHECK(refusedNow); CHECK(msg.find("through another face") != std::string::npos); if (refusedNow && msg.find("through another face") != std::string::npos) ++refusedN; if (msg.find("passes through another face") != std::string::npos) ++shownN;
      tbCrossScope() = 0; bool passed = true; try { tbCheck(X); } catch (const BoolError&) { passed = false; } tbCrossScope() = cross0;
      CHECK(passed); if (passed) { const bool flux = flipNear(tbVolume(X).mean(), s.vol - s.closed); CHECK(flux); if (flux) ++passedOff; } }
    CHECK(solidsN >= 4); CHECK(pos >= 1); CHECK(neg >= 1);
    std::printf("  the only face of a sphere or torus turned in the books, the rest of the surface through another face: %d solids (the flux left positive: %d, negative: %d), tbCheck refuses %d by the check of that (%d proved to pass through, %d not proved not to); without that check it passes %d, each with the flux of the solid less its ball or ring%c", solidsN, pos, neg, refusedN, shownN, refusedN - shownN, passedOff, 10); }
  // (4b) the lines of the proof, one kind at a time: lines u = c only, lines v = c only (an edge that runs along a line
  //      u = c - a circle of latitude, a meridian - is crossed by lines of the other kind alone). Whatever the lines,
  //      a solid is read with the volume of its formula or refused, and a face turned is never read; and every solid
  //      with two faces on a sphere or a torus is read with the one kind or the other.
  { const int lines0 = tbOverlapLines(); int solidsN = 0, readU = 0, readV = 0, either = 0, turnedRead = 0;
    for (size_t i = 0; i < fixed.size(); ++i) { const FlipSolid& s = fixed[i]; if (!isRead[i] || (s.name != "lens" && s.name != "torus lens" && s.name != "pierced lens")) continue; ++solidsN; bool any = false;
      for (int kind = 0; kind < 2; ++kind) { tbOverlapLines() = kind == 0 ? 4 : 8; TbSolid T; std::string why; bool ok = false; try { ok = read(s.text, T, why); } catch (const BoolError&) { CHECK(false); }
        if (ok) { CHECK(flipNear(tbVolume(T).mean(), s.vol)); ++(kind == 0 ? readU : readV); any = true; }
        const int nf = flipFaceCount(s.text);
        for (int k = 0; k < nf; ++k) if (flipFaceKind(s.text, k) != "PLANE" && flipFaceKind(s.text, k) != "CYLINDRICAL_SURFACE") { TbSolid X; std::string w; bool r = false; try { r = read(flipFace(s.text, k, FLIP_SENSE), X, w); } catch (const BoolError&) {} CHECK(!r); if (r) ++turnedRead; } }
      tbOverlapLines() = lines0; CHECK(any); if (any) ++either; }
    std::printf("  the lines of the proof one kind at a time: of %d solids with two faces on a sphere or a torus, %d read with lines u = c alone, %d with lines v = c alone, %d with one or the other; faces turned that were read: %d%c", solidsN, readU, readV, either, turnedRead, 10); }
  // (5) random sizes, a random face turned in a random way: never read as a solid it is not the file of
  { std::mt19937 rng(20261213); FlipTally t; int baseRead = 0, baseN = 0;
    for (int it = 0; it < randomN; ++it) { auto u = [&] { return (double)(rng() % 100000) / 100000.0; }; const std::vector<FlipSolid> v = flipSolids(u);
      for (size_t i = 0; i < v.size(); ++i) { if (!isRead[i]) continue; const FlipSolid& s = v[i]; ++baseN; TbSolid T; std::string why; bool ok = false; try { ok = read(s.text, T, why); } catch (const BoolError&) {}
        CHECK(ok); if (ok) { const bool right = flipNear(tbVolume(T).mean(), s.vol); CHECK(right); if (right) ++baseRead; }
        tbFileSieves() = (rng() % 2) != 0; const int nf = flipFaceCount(s.text);
        flipJudge(read, s, (int)(rng() % (unsigned)nf), (int)(rng() % 4), t, true);
        for (int k = 0; k < nf; ++k) if (flipFaceKind(s.text, k) != "PLANE") flipJudge(read, s, k, FLIP_SENSE, t, true);  // (and the sense of every curved face)
        tbFileSieves() = sieve0; } }
    CHECK(t.wrong == 0); CHECK(t.same == 0); CHECK(t.thrown == 0); CHECK(baseRead == baseN); CHECK(t.refused + t.letter == t.files);
    CHECK(t.crossRefused == t.cross); if (randomN > 0) { CHECK(t.crossPos > 0); CHECK(t.crossNeg > 0); }
    std::printf("  %d random solids: %d read with the volume of their formulas; %d files with a face turned: %d refused, %d the file of another valid solid and read as it (with its volume), %d wrong; of them the only face of a sphere or torus through another face: %d (vol - closed positive: %d, negative: %d), refused %d, read (the hole that was left): %d%c", baseN, baseRead, t.files, t.refused, t.letter, t.wrong + t.same, t.cross, t.crossPos, t.crossNeg, t.crossRefused, t.cross - t.crossRefused, 10); }
  // (6) with tbCrossScope() == 2: the solids are read as before; a file whose turned face is PROVED to pass through another
  //     face is refused as above; one of which that is neither proved nor disproved (the bend of a pipe, refused above
  //     as "not proved") is READ, with the flux of the solid less its torus where that is positive: the hole that is
  //     left with this setting. Counted here, and each one checked to be one of those.
  for (int pass = 0; pass < 2; ++pass) { tbCrossScope() = 2; tbFileSieves() = pass == 0; int files = 0, refusedN = 0, left = 0, basesRead = 0, bases = 0;
    for (size_t i = 0; i < fixed.size(); ++i) { const FlipSolid& s = fixed[i]; if (!isRead[i]) continue;
      { ++bases; TbSolid T; std::string why; bool ok = false; try { ok = read(s.text, T, why); } catch (const BoolError&) {} CHECK(ok && flipNear(tbVolume(T).mean(), s.vol)); if (ok) ++basesRead; }
      if (s.crossFace < 0) continue; ++files; const std::string text = flipFace(s.text, s.crossFace, FLIP_SENSE);
      std::string strictWhy; { tbCrossScope() = 1; TbSolid T; bool ok = false; try { ok = read(text, T, strictWhy); } catch (const BoolError& e) { strictWhy = e.what(); } CHECK(!ok); tbCrossScope() = 2; }  // (refused with 1, with the looks at the file or without)
      TbSolid T; std::string why; bool ok = false; try { ok = read(text, T, why); } catch (const BoolError& e) { why = e.what(); CHECK(std::string(e.stage) != "internal"); }
      if (!ok) { ++refusedN; continue; }
      ++left; CHECK(strictWhy.find("passes through another face") == std::string::npos); CHECK(strictWhy.find("is not proved") != std::string::npos); CHECK(flipNear(tbVolume(T).mean(), s.vol - s.closed));
      std::printf("    %s, the sense of its %s turned: READ with the volume %.12g = the solid's %.12g less %.12g (tbCrossScope 2; with 1: %s)%c", s.name.c_str(), flipFaceKind(s.text, s.crossFace).c_str(), tbVolume(T).mean(), s.vol, s.closed, strictWhy.substr(0, 150).c_str(), 10); }
    CHECK(basesRead == bases);
    std::printf("  with tbCrossScope() == 2 (%s), %s the looks at the file: %d of %d solids read as before; of %d files with the only face of a sphere or torus turned so that it passes through another face, %d refused, %d READ WITH A WRONG VOLUME (the hole that is left with this setting: not proved either way)%c", crossDefault == 2 ? "the default" : "not the default", pass == 0 ? "with" : "without", basesRead, bases, files, refusedN, left, 10); }
  tbOverlapScope() = scope0; tbFlatProof() = flat0; tbFileSieves() = sieve0; tbCrossScope() = crossDefault;
  std::printf("  (%.1f s)%c", now() - t0, 10);
  flipManyTests(read, reader, isRead, randomN);
}
