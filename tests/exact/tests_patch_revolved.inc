// tests_patch_revolved.inc - a part of tests_patch.cpp (included there, before main).
// ---------------------------------------------------------------- STEP: solids of revolution, from the profile
// (step_trimmed.hpp: revolvedSolidOfBrep.) The files are written here by hand, the way CAD systems write a turned
// part: every face between one or two whole circles round the axis (each circle ONE closed edge with one vertex) - a
// PLANE across the axis, a CYLINDRICAL_SURFACE, a CONICAL_SURFACE (one edge: down to its apex), a SPHERICAL_SURFACE,
// a TOROIDAL_SURFACE (a rounded edge), a rational B-spline surface that is a curve turned round the axis. The kernel's
// own writer never writes such a file (it writes the kernel's quarter patches with their seams).
// The loops run as STEP says (the face to the left of its loop, seen from outside): which part of a sphere and which
// arc of a torus is meant is told by nothing else.
// The judge shares nothing with the reader: the volume the profile turns, from the pieces as they were made (frustums
// of polygons of 2000 and of 4000 points per piece, and what the two tend to), and closed formulas where there are any.
namespace revfile {
using P2 = std::array<double, 2>;
struct RPiece { int kind = 0; double r0 = 0, z0 = 0, r1 = 0, z1 = 0, cr = 0, cz = 0, rho = 0, f0 = 0, f1 = 0; int deg = 0; std::vector<double> knots; std::vector<P2> cp; std::vector<double> w; double ta = 0, tb = 0; bool angU = false; };  // 0 a line, 1 an arc of the circle round (cr, cz) from the angle f0 to f1, 2 a spline between its parameters ta and tb (the surface of the file: all of it)
using Profile = std::vector<RPiece>;  // the pieces in a row, each from (r0, z0) to (r1, z1): from the axis to the axis, or closed
struct Placing { double R[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}, t[3] = {0, 0, 0}, s = 1; };
struct Opt { bool flipPlanes = false, cwCircles = false, vertexLoops = false; };  // planes with their normals into the solid (the face says so); the circles of the edges run the other way round; a point as a second bound at a pole or an apex
static Placing turned(int which, double s = 1) {  // rigid placements with rational directions
  Placing P; P.s = s;
  if (which == 1) { const double R[3][3] = {{2, -1, 2}, {2, 2, -1}, {-1, 2, 2}}; for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) P.R[i][j] = R[i][j] / 3; P.t[0] = 7.25; P.t[1] = -3.5; P.t[2] = 11; }
  if (which == 2) { const double R[3][3] = {{0, 0, 1}, {1, 0, 0}, {0, 1, 0}}; for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) P.R[i][j] = R[i][j]; P.t[0] = -2; P.t[1] = 0.125; P.t[2] = 40; }
  if (which == 3) { const double R[3][3] = {{3, 0, 4}, {0, 5, 0}, {-4, 0, 3}}; for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) P.R[i][j] = R[i][j] / 5; P.t[0] = 0.3; P.t[1] = 0.7; P.t[2] = -1.9; }
  return P;
}
static RPiece ln(double r0, double z0, double r1, double z1) { RPiece p; p.kind = 0; p.r0 = r0; p.z0 = z0; p.r1 = r1; p.z1 = z1; return p; }
static RPiece arc(double cr, double cz, double rho, double f0, double f1) {
  RPiece p; p.kind = 1; p.cr = cr; p.cz = cz; p.rho = rho; p.f0 = f0; p.f1 = f1;
  p.r0 = cr + rho * std::cos(f0); p.z0 = cz + rho * std::sin(f0); p.r1 = cr + rho * std::cos(f1); p.z1 = cz + rho * std::sin(f1);
  if (cr == 0) { if (std::fabs(p.r0) < 1e-12 * rho) p.r0 = 0; if (std::fabs(p.r1) < 1e-12 * rho) p.r1 = 0; }  // (a pole)
  return p;
}
static P2 splAt(const RPiece& p, double t) {
  const int n = (int)p.cp.size(); int span; double B[8]; step_detail::Nurbs::basis(p.knots, p.deg, n, t, span, B); double h[3] = {0, 0, 0};
  for (int k = 0; k <= p.deg; ++k) { const size_t j = (size_t)(span - p.deg + k); const double w = p.w.empty() ? 1 : p.w[j]; h[0] += B[k] * w * p.cp[j][0]; h[1] += B[k] * w * p.cp[j][1]; h[2] += B[k] * w; }
  return P2{{h[0] / h[2], h[1] / h[2]}};
}
static RPiece spl(int deg, std::vector<P2> cp, std::vector<double> w = {}, double ta = -1, double tb = -1) {  // clamped, its knots 0, 1, 2...; ta < 0: the face is the whole surface
  RPiece p; p.kind = 2; p.deg = deg; const int n = (int)cp.size();
  for (int i = 0; i <= deg; ++i) p.knots.push_back(0); for (int i = 1; i < n - deg; ++i) p.knots.push_back(i); for (int i = 0; i <= deg; ++i) p.knots.push_back(n - deg);
  p.cp = std::move(cp); p.w = std::move(w); const bool whole = ta < 0; p.ta = whole ? 0 : ta; p.tb = whole ? n - deg : tb;
  if (whole) { p.r0 = p.cp.front()[0]; p.z0 = p.cp.front()[1]; p.r1 = p.cp.back()[0]; p.z1 = p.cp.back()[1]; }
  else { const P2 a = splAt(p, p.ta), b = splAt(p, p.tb); p.r0 = a[0]; p.z0 = a[1]; p.r1 = b[0]; p.z1 = b[1]; }
  return p;
}
// the direction the profile runs in at the start (end = false) or the end of a piece
static P2 runs(const RPiece& p, bool end) {
  if (p.kind == 0) return P2{{p.r1 - p.r0, p.z1 - p.z0}};
  if (p.kind == 1) { const double f = end ? p.f1 : p.f0, s = p.f1 > p.f0 ? 1 : -1; return P2{{-s * std::sin(f), s * std::cos(f)}}; }
  const double h = 1e-6 * (p.tb - p.ta); const P2 a = splAt(p, end ? p.tb - h : p.ta), b = splAt(p, end ? p.tb : p.ta + h); return P2{{b[0] - a[0], b[1] - a[1]}};
}
// points of a piece, from its start up to its end (the judge's own)
static void points(const RPiece& p, int fine, std::vector<P2>& out) {
  out.push_back(P2{{p.r0, p.z0}}); if (p.kind == 0) return;
  const int n = 2000 * fine;
  for (int i = 1; i < n; ++i) out.push_back(p.kind == 1 ? P2{{p.cr + p.rho * std::cos(p.f0 + (p.f1 - p.f0) * i / n), p.cz + p.rho * std::sin(p.f0 + (p.f1 - p.f0) * i / n)}} : splAt(p, p.ta + (p.tb - p.ta) * i / n));
}
static std::vector<P2> polygon(const Profile& pr, int fine) { std::vector<P2> p; for (const RPiece& x : pr) points(x, fine, p); p.push_back(P2{{pr.back().r1, pr.back().z1}}); return p; }
static double volume(const Profile& pr, int fine) { const std::vector<P2> p = polygon(pr, fine); double v = 0; for (size_t i = 0; i < p.size(); ++i) { const P2& a = p[i]; const P2& b = p[(i + 1) % p.size()]; v += (b[1] - a[1]) * (a[0] * a[0] + a[0] * b[0] + b[0] * b[0]) / 3; } return std::fabs(v) * PI; }
// (the error of a polygon falls as the square of its step: two polygons give the limit)
static double volume(const Profile& pr) { return (4 * volume(pr, 2) - volume(pr, 1)) / 3; }
static double signedArea(const Profile& pr) { const std::vector<P2> p = polygon(pr, 1); double a = 0; for (size_t i = 0; i < p.size(); ++i) { const P2& u = p[i]; const P2& v = p[(i + 1) % p.size()]; a += u[0] * v[1] - v[0] * u[1]; } return a / 2; }

// The file: the profile turned round the z axis, placed by P.
static std::string write(const Profile& pr, const Placing& P = Placing(), const Opt& o = Opt()) {
  std::string out = "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('turned.step','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));\nENDSEC;\nDATA;\n"; int next = 1; char buf[64];
  auto add = [&](const std::string& s) { out += "#" + std::to_string(next) + "=" + s + ";\n"; return next++; };
  auto num = [&](double v) { std::snprintf(buf, sizeof buf, "%.17g", v); std::string s = buf; if (s.find_first_of(".eEn") == std::string::npos) s += "."; else if (s.find('.') == std::string::npos) { const size_t e = s.find_first_of("eE"); s.insert(e, "."); } return s; };
  auto ref = [](int i) { return "#" + std::to_string(i); };
  auto pt = [&](double x, double y, double z) { double q3[3]; for (int k = 0; k < 3; ++k) q3[k] = P.s * (P.R[k][0] * x + P.R[k][1] * y + P.R[k][2] * z) + P.t[k]; return add("CARTESIAN_POINT('',(" + num(q3[0]) + "," + num(q3[1]) + "," + num(q3[2]) + "))"); };
  auto dr = [&](double x, double y, double z) { const double l = std::sqrt(x * x + y * y + z * z); double q3[3]; for (int k = 0; k < 3; ++k) q3[k] = (P.R[k][0] * x + P.R[k][1] * y + P.R[k][2] * z) / l; return add("DIRECTION('',(" + num(q3[0]) + "," + num(q3[1]) + "," + num(q3[2]) + "))"); };
  auto axis = [&](double z, double az) { const int a = pt(0, 0, z), b = dr(0, 0, az), c = dr(1, 0, 0); return add("AXIS2_PLACEMENT_3D(''," + ref(a) + "," + ref(b) + "," + ref(c) + ")"); };
  auto knotLists = [&](const std::vector<double>& k, std::string& mu, std::string& kn) { mu.clear(); kn.clear(); size_t i = 0; while (i < k.size()) { size_t j = i; while (j < k.size() && k[j] == k[i]) ++j; mu += (mu.empty() ? "" : ",") + std::to_string(j - i); kn += (kn.empty() ? "" : ",") + num(k[i]); i = j; } };
  const size_t n = pr.size(); const int sigma = signedArea(pr) > 0 ? 1 : -1;  // (1: the solid to the left of the way the profile runs)
  // the edges: the circle through the start of every piece that is off the axis
  std::vector<int> edge(n, -1);
  for (size_t j = 0; j < n; ++j) { if (pr[j].r0 == 0) continue;
    const int v = add("VERTEX_POINT(''," + ref(pt(pr[j].r0, 0, pr[j].z0)) + ")"), c = add("CIRCLE(''," + ref(axis(pr[j].z0, o.cwCircles ? -1 : 1)) + "," + num(P.s * pr[j].r0) + ")");
    edge[j] = add("EDGE_CURVE(''," + ref(v) + "," + ref(v) + "," + ref(c) + ",.T.)"); }
  std::vector<int> faces;
  for (size_t j = 0; j < n; ++j) {
    const RPiece& p = pr[j]; const size_t k = (j + 1) % n; const bool atEnd = p.r0 == 0;  // (the point where the face's side is worked out: off the axis)
    const P2 d = runs(p, atEnd), X{{atEnd ? p.r1 : p.r0, atEnd ? p.z1 : p.z0}}, N{{sigma * d[1], -sigma * d[0]}};  // N: out of the solid
    int surf = 0; P2 ns{{0, 0}};  // ns: the surface's own normal at X
    if (p.kind == 0 && p.z0 == p.z1) { const double az = (N[1] > 0 ? 1 : -1) * (o.flipPlanes ? -1 : 1); surf = add("PLANE(''," + ref(axis(p.z0, az)) + ")"); ns = P2{{0, az}}; }
    else if (p.kind == 0 && p.r0 == p.r1) { surf = add("CYLINDRICAL_SURFACE(''," + ref(axis(p.z0, 1)) + "," + num(P.s * p.r0) + ")"); ns = P2{{1, 0}}; }
    else if (p.kind == 0) { const double slope = (p.r1 - p.r0) / (p.z1 - p.z0), az = slope > 0 ? 1 : -1;
      surf = add("CONICAL_SURFACE(''," + ref(axis(X[1], az)) + "," + num(P.s * X[0]) + "," + num(std::atan(std::fabs(slope))) + ")"); ns = P2{{1, -slope}}; }
    else if (p.kind == 1 && p.cr == 0) { surf = add("SPHERICAL_SURFACE(''," + ref(axis(p.cz, 1)) + "," + num(P.s * p.rho) + ")"); ns = P2{{X[0], X[1] - p.cz}}; }
    else if (p.kind == 1) { surf = add("TOROIDAL_SURFACE(''," + ref(axis(p.cz, 1)) + "," + num(P.s * p.cr) + "," + num(P.s * p.rho) + ")"); ns = P2{{X[0] - p.cr, X[1] - p.cz}}; }
    else {  // the curve turned: nine control points round the axis (a rational quadratic circle) for each of the curve's
      const double s2 = std::sqrt(0.5), CX[9] = {1, 1, 0, -1, -1, -1, 0, 1, 1}, CY[9] = {0, 1, 1, 1, 0, -1, -1, -1, 0}; const size_t m = p.cp.size();
      std::vector<std::vector<int>> id(m, std::vector<int>(9)); for (size_t i = 0; i < m; ++i) for (size_t c = 0; c < 9; ++c) id[i][c] = pt(p.cp[i][0] * CX[c], p.cp[i][0] * CY[c], p.cp[i][1]);
      auto wt = [&](size_t i, size_t c) { return (p.w.empty() ? 1 : p.w[i]) * (c % 2 ? s2 : 1); };
      std::string cps, ws, mu, kn; knotLists(p.knots, mu, kn);
      const size_t nu = p.angU ? 9 : m, nv = p.angU ? m : 9;
      for (size_t a = 0; a < nu; ++a) { cps += std::string(a ? "," : "") + "("; ws += std::string(a ? "," : "") + "(";
        for (size_t b = 0; b < nv; ++b) { const size_t i = p.angU ? b : a, c = p.angU ? a : b; cps += (b ? "," : "") + ref(id[i][c]); ws += (b ? "," : "") + num(wt(i, c)); }
        cps += ")"; ws += ")"; }
      const std::string cm = "(3,2,2,2,3)", ck = "(0.,1.,2.,3.,4.)", deg = p.angU ? "2," + std::to_string(p.deg) : std::to_string(p.deg) + ",2";
      const std::string kk = p.angU ? cm + ",(" + mu + ")," + ck + ",(" + kn + ")" : "(" + mu + ")," + cm + ",(" + kn + ")," + ck;
      surf = add("(BOUNDED_SURFACE() B_SPLINE_SURFACE(" + deg + ",(" + cps + "),.UNSPECIFIED.,.F.,.F.,.F.) B_SPLINE_SURFACE_WITH_KNOTS(" + kk + ",.UNSPECIFIED.) GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE((" + ws + ")) REPRESENTATION_ITEM('') SURFACE())");
      const double way = (p.tb > p.ta ? 1 : -1) * (p.angU ? -1 : 1); ns = P2{{-way * d[1], way * d[0]}};  // (d/du x d/dv, the curve's parameter first: (-dz, dr))
    }
    const bool same = N[0] * ns[0] + N[1] * ns[1] > 0;
    // the bounds: the face lies to the left of its loop, seen from outside - the circle at the start of the piece runs
    // round the axis counterclockwise where the solid is to the left of the profile, the circle at its end the other way
    std::string bounds; const bool fwdStart = (sigma > 0) != o.cwCircles;
    auto bound = [&](int e, bool fwd) { const int oe = add("ORIENTED_EDGE('',*,*," + ref(e) + (fwd ? ",.T.)" : ",.F.)")), loop = add("EDGE_LOOP('',(" + ref(oe) + "))");
      bounds += (bounds.empty() ? "" : ",") + ref(add(std::string(bounds.empty() ? "FACE_OUTER_BOUND" : "FACE_BOUND") + "(''," + ref(loop) + ",.T.)")); };
    if (p.r0 != 0) bound(edge[j], fwdStart);
    if (p.r1 != 0) bound(edge[k], !fwdStart);
    if (o.vertexLoops && (p.r0 == 0 || p.r1 == 0) && !(p.kind == 0 && p.z0 == p.z1)) { const int v = add("VERTEX_POINT(''," + ref(pt(0, 0, p.r0 == 0 ? p.z0 : p.z1)) + ")"), vl = add("VERTEX_LOOP(''," + ref(v) + ")"); bounds += "," + ref(add("FACE_BOUND(''," + ref(vl) + ",.T.)")); }
    faces.push_back(add("ADVANCED_FACE('',(" + bounds + ")," + ref(surf) + (same ? ",.T.)" : ",.F.)")));
  }
  std::string fl; for (size_t i = 0; i < faces.size(); ++i) fl += (i ? "," : "") + ref(faces[i]);
  add("MANIFOLD_SOLID_BREP('turned'," + ref(add("CLOSED_SHELL('',(" + fl + "))")) + ")");
  return out + "ENDSEC;\nEND-ISO-10303-21;\n";
}
// a shaft with rounded edges: the disc, a quarter of a torus, the cylinder, a quarter of a torus, the disc
static Profile roundedShaft() { const double h = PI / 2; return {ln(0, 0, 2, 0), arc(2, 1, 1, -h, 0), ln(3, 1, 3, 3), arc(2, 3, 1, 0, h), ln(2, 4, 0, 4)}; }
static const double roundedShaftVolume = 26 * 3.14159265358979323846 + 2 * 3.14159265358979323846 * 3.14159265358979323846 + 4 * 3.14159265358979323846 / 3;
static std::vector<P2> vaseNet() { return {{{1, 0}}, {{3, 1}}, {{0.5, 2}}, {{2, 3}}, {{1, 4}}}; }
static Profile vase() { return {ln(0, 0, 1, 0), spl(3, vaseNet()), ln(1, 4, 0, 4)}; }
// one of every kind: disc, torus, cylinder, cone, free-form flank, a cap of a sphere
static Profile everyKind() { const double h = PI / 2; return {ln(0, 0, 2, 0), arc(2, 1, 1, -h, 0), ln(3, 1, 3, 3), ln(3, 3, 2.5, 4), spl(3, {{{2.5, 4}}, {{2.75, 4.5}}, {{1.5, 5.25}}, {{2, 6}}}), arc(0, 5, std::sqrt(5.0), std::atan2(1.0, 2.0), h)}; }
}  // namespace revfile

static bool relNear(double a, double b, double eps) { return std::fabs(a - b) <= eps * std::fabs(b); }
// reads the one solid of the text as a solid of revolution; -1: refused (why says it)
static double revVolume(const LooseBrep& b, double tol, std::string& why, long long* genus = nullptr, MixedSolid* keep = nullptr) {
  MixedSolid m; if (!revolvedSolidOfBrep(b, tol, m, why)) return -1;
  const MTopo t = analyze(m); if (!t.closed || !t.manifold || t.S != 1) { why = "read, but not one closed solid"; return -2; }
  if (genus) *genus = t.genus; if (keep) *keep = m; return volume(m);
}
static double revVolume(const std::string& txt, double tol, std::string& why, long long* genus = nullptr, MixedSolid* keep = nullptr) {
  const std::vector<LooseBrep> bs = readStep(txt); if (bs.size() != 1) { why = "not one solid in the file"; return -1; }
  return revVolume(bs[0], tol, why, genus, keep);
}

static void testRevolvedKnown() {
  std::printf("[STEP: solids of revolution from the profile - known solutions]\n");
  using namespace revfile; const double h = PI / 2, s3 = std::sqrt(3.0), f30 = PI / 6;
  struct K { const char* name; Profile pr; double known; long long genus; };  // known < 0: no closed formula (the polygons only)
  const std::vector<K> ks = {
    K{"a shaft with rounded edges (two quarters of tori)", roundedShaft(), roundedShaftVolume, 0},
    K{"a cone down to its apex", {ln(0, 0, 1.5, 0), ln(1.5, 0, 0, 2)}, PI * 2.25 * 2 / 3, 0},
    K{"half a ball", {ln(0, 0, 2, 0), arc(0, 0, 2, 0, h)}, 2 * PI * 8 / 3, 0},
    K{"a small cap of a ball", {ln(0, 0, s3, 0), arc(0, -1, 2, f30, h)}, 5 * PI / 3, 0},
    K{"a ball without a small cap (the same edge, the other side)", {ln(0, 0, s3, 0), arc(0, 1, 2, -f30, h)}, 9 * PI, 0},
    K{"a ball without a cap, upside down", {arc(0, -1, 2, -h, f30), ln(s3, 0, 0, 0)}, 9 * PI, 0},
    K{"a zone of a ball", {ln(0, -1, s3, -1), arc(0, 0, 2, -f30, f30), ln(s3, 1, 0, 1)}, 22 * PI / 3, 0},
    K{"a torus in two faces (outside, inside)", {arc(5, 0, 2, h, -h), arc(5, 0, 2, -h, -3 * h)}, 40 * PI * PI, 1},
    K{"a torus in four faces, run the other way", {arc(5, 0, 2, 0, h), arc(5, 0, 2, h, 2 * h), arc(5, 0, 2, 2 * h, 3 * h), arc(5, 0, 2, 3 * h, 4 * h)}, 40 * PI * PI, 1},
    K{"a ring (two flat rings, two cylinders)", {ln(1, 0, 3, 0), ln(3, 0, 3, 1), ln(3, 1, 1, 1), ln(1, 1, 1, 0)}, 8 * PI, 1},
    K{"a ring with a countersunk bore (a cone between two edges)", {ln(1, 0, 3, 0), ln(3, 0, 3, 2), ln(3, 2, 1.5, 2), ln(1.5, 2, 1, 1.5), ln(1, 1.5, 1, 0)}, PI * 18 - PI * 1.5 - PI * 0.5 * (1 + 1.5 + 2.25) / 3, 1},
    K{"a vase (a cubic flank)", vase(), -1, 0},
    K{"a vase whose surface has the angle as its first parameter", {ln(0, 0, 1, 0), [] { RPiece p = spl(3, vaseNet()); p.angU = true; return p; }(), ln(1, 4, 0, 4)}, -1, 0},
    K{"a nose (a cubic to the axis)", {ln(0, 0, 2, 0), spl(3, {{{2, 0}}, {{2, 2}}, {{1, 3}}, {{0, 3}}})}, -1, 0},
    K{"a part of a vase (the faces end inside the surface)", [] { const RPiece c = spl(3, vaseNet(), {}, 0.25, 1.5); return Profile{ln(0, c.z0, c.r0, c.z0), c, ln(c.r1, c.z1, 0, c.z1)}; }(), -1, 0},
    K{"a part of a vase, the profile run downwards", [] { const RPiece c = spl(3, vaseNet(), {}, 1.75, 0.5); return Profile{ln(0, c.z0, c.r0, c.z0), c, ln(c.r1, c.z1, 0, c.z1)}; }(), -1, 0},
    K{"a rational flank (an arc of a conic)", {ln(0, 0, 3, 0), spl(2, {{{3, 0}}, {{3, 2}}, {{1, 2}}}, {1, 0.625, 1}), ln(1, 2, 0, 2)}, -1, 0},
    K{"one of every kind", everyKind(), -1, 0}};
  const double tol = 1e-6; int read = 0, both = 0; double worst = 0, worstPoly = 0, worstHeal = 0;
  for (const K& k : ks) {
    const double poly = volume(k.pr), known = k.known > 0 ? k.known : poly;
    if (k.known > 0) { CHECK(relNear(poly, k.known, 1e-9)); worstPoly = std::max(worstPoly, std::fabs(poly - k.known) / k.known); }  // (the judge of the families against the formulas)
    for (int v = 0; v < 6; ++v) {  // as it is; placed and turned, in metres and in inches; the three ways to write the same file
      const double s = v == 2 ? 0.001 : v == 3 ? 25.4 : 1; Opt o; o.flipPlanes = v == 4; o.cwCircles = v == 5; o.vertexLoops = v == 1 || v == 5;
      std::string why; long long g = -1; const double got = revVolume(write(k.pr, turned(v < 4 ? v : v - 3, s), o), tol * (v == 2 ? 0.001 : 1), why, &g);
      // (the reader takes the numbers of a file as the simplest rationals within 1e-12: of a part of millimetres written in metres, 1e-9 of its size)
      const bool ok = got > 0 && relNear(got, known * s * s * s, s < 1 ? 1e-8 : 1e-9) && g == k.genus; CHECK(ok);
      if (ok) { ++read; if (s >= 1) worst = std::max(worst, std::fabs(got - known * s * s * s) / (known * s * s * s)); } else std::printf("    %s (way %d): volume %.12g, expected %.12g, genus %lld, \"%s\"\n", k.name, v, got, known * s * s * s, g, why.c_str());
    }
  }
  // the exact curve: the vase is the kernel's own solid of revolution of the same control points
  { std::string why; const double got = revVolume(write(vase()), tol, why);
    const double own = volume(toMixed(solidOfRevolution(NurbsCurve::make(3, qs({0, 0, 0, 0, 1, 2, 2, 2, 2}), {v3(q(1), q(0), q(0)), v3(q(3), q(0), q(1)), v3(q(1, 2), q(0), q(2)), v3(q(2), q(0), q(3)), v3(q(1), q(0), q(4))}), O, EZ)));
    CHECK(got > 0 && relNear(got, own, 1e-11)); }
  // the other reader: where healBrep takes the same file in (faces of planes, cylinders, cones, spheres, tori cut by one
  // another - an implementation that shares nothing with this one), the two volumes agree
  for (const K& k : ks) for (int v = 0; v < 2; ++v) {
    const std::string txt = write(k.pr, turned(v)); double heal = -1;
    try { heal = volume(healBrep(readStep(txt).at(0), tol)); } catch (const BoolError&) {}
    if (heal > 0) { std::string why; const double got = revVolume(txt, tol, why); const bool ok = got > 0 && relNear(got, heal, 1e-9); CHECK(ok); if (ok) { ++both; worstHeal = std::max(worstHeal, std::fabs(got - heal) / heal); } else std::printf("    %s: %.12g here, %.12g by healBrep\n", k.name, got, heal); }
  }
  // through solidsOfStep: what healBrep refuses (a free-form flank) comes this way
  { const std::vector<MixedSolid> vs = solidsOfStep(write(vase(), turned(1)), tol); CHECK(vs.size() == 1 && relNear(volume(vs.at(0)), volume(vase()), 1e-9));
    const std::vector<MixedSolid> es = solidsOfStep(write(everyKind()), tol); CHECK(es.size() == 1 && relNear(volume(es.at(0)), volume(everyKind()), 1e-9));
    std::printf("  %d files read (%zu shapes, 6 ways each), the worst volume against the formula or the polygons: %.1e (relative; parts of millimetres in metres aside: 1e-8); the polygons against the formulas: %.1e; %d files that healBrep reads too: %.1e between the two\n", read, ks.size(), worst, worstPoly, both, worstHeal); }
}

static void testRevolvedRefusals() {
  std::printf("[STEP: solids of revolution - what is none is refused, and what is nearly none]\n");
  using namespace revfile; const double tol = 1e-6, known = volume(everyKind());
  const std::vector<LooseBrep> bs = readStep(write(everyKind())); CHECK(bs.size() == 1); if (bs.size() != 1) return;
  { std::string why; CHECK(relNear(revVolume(bs[0], tol, why), known, 1e-9)); }
  int refused = 0, kept = 0;
  auto refusedWith = [&](const char* what, const LooseBrep& b, const char* reason) {
    std::string why; const double v = revVolume(b, tol, why); const bool ok = v == -1.0 && why.find(reason) != std::string::npos; CHECK(ok); if (ok) ++refused; else std::printf("    %s: volume %.9f, reason \"%s\"\n", what, v, why.c_str());
  };
  auto stillRead = [&](const char* what, const LooseBrep& b) { std::string why; const double v = revVolume(b, tol, why); const bool ok = v > 0 && relNear(v, known, 1e-5); CHECK(ok); if (ok) ++kept; else std::printf("    %s: volume %.9f (%.9f), reason \"%s\"\n", what, v, known, why.c_str()); };
  auto surfOfKind = [&](const LooseBrep& b, int kind) { for (size_t i = 0; i < b.surfs.size(); ++i) if (kind == 5 ? b.surfs[i].nurbs != nullptr : b.surfs[i].kind == kind) return i; CHECK(false); return (size_t)0; };
  auto faceOn = [&](const LooseBrep& b, size_t surf) { for (size_t i = 0; i < b.faces.size(); ++i) if (b.faces[i].surf == (int)surf) return i; CHECK(false); return (size_t)0; };
  // a corner moved away from the axis by three times the tolerance: its edge is no circle round the axis through it. By a third: read
  auto corner = [&](const LooseBrep& b, double r, double z) { for (size_t v = 0; v < b.verts.size(); ++v) if (std::fabs(b.verts[v][0] - r) < 1e-9 && std::fabs(b.verts[v][2] - z) < 1e-9) return v; CHECK(false); return (size_t)0; };
  // the corner between the cone and the free-form flank moved away from the axis by three times the tolerance: not where the flank ends. By a third: read
  { LooseBrep b = bs[0]; b.verts[corner(b, 2.5, 4)][0] += 3 * tol; refusedWith("a corner off the end of the flank", b, "not on the surface's profile"); }
  { LooseBrep b = bs[0]; b.verts[corner(b, 2.5, 4)][0] += tol / 3; stillRead("a corner a third of the tolerance off the end of the flank", b); }
  // a cylinder of another radius than its edges
  { LooseBrep b = bs[0]; b.surfs[surfOfKind(b, 1)].r += 3 * tol; refusedWith("a cylinder of another radius", b, "not within the tolerance of the point its edge's surfaces give"); }
  { LooseBrep b = bs[0]; b.surfs[surfOfKind(b, 1)].r += tol / 3; stillRead("a cylinder a third of the tolerance wider", b); }
  // surfaces that do not turn round the axis: a leaning plane, a leaning cylinder, a ball beside the axis, a cone beside it
  { LooseBrep b = bs[0]; b.surfs[surfOfKind(b, 0)].a[0] += 0.01; refusedWith("a leaning plane", b, "a plane that is not across the axis"); }
  { LooseBrep b = bs[0]; b.surfs[surfOfKind(b, 1)].a[0] += 0.01; refusedWith("a leaning cylinder", b, "whose axis is not along the axis"); }
  { LooseBrep b = bs[0]; b.surfs[surfOfKind(b, 2)].o[0] += 3 * tol; refusedWith("a ball beside the axis", b, "off the axis"); }
  { LooseBrep b = bs[0]; b.surfs[surfOfKind(b, 2)].o[0] += tol / 3; stillRead("a ball a third of the tolerance beside the axis", b); }
  { LooseBrep b = bs[0]; b.surfs[surfOfKind(b, 3)].o[1] += 3 * tol; refusedWith("a cone beside the axis", b, "off the axis"); }
  // a cone of another angle: its pieces leave it
  { LooseBrep b = bs[0]; b.surfs[surfOfKind(b, 3)].ang += 0.01; refusedWith("a cone of another angle", b, "farther from its surface of the file than the tolerance"); }
  // a torus that reaches the axis
  { LooseBrep b = bs[0]; LooseSurface& s = b.surfs[surfOfKind(b, 4)]; s.r = 0.9 * s.r2; refusedWith("a torus through the axis", b, "a torus that reaches the axis"); }
  // a free-form surface that is no turned curve: one control point moved by three times the tolerance; the whole net wider in x by a thousandth. Moved by a sixth of the tolerance: read
  auto movedNet = [&](double dx, double sx) { LooseBrep b = bs[0]; LooseSurface& s = b.surfs[surfOfKind(b, 5)]; auto nb = std::make_shared<step_detail::Nurbs>(*s.nurbs);
    if (sx != 1) { for (auto& p : nb->xyz) p[0] *= sx; for (auto& c : nb->cp) c[0] *= sx; } else { const size_t i = (size_t)nb->nv + 1; nb->xyz[i][0] += dx; nb->cp[i][0] += dx * nb->cp[i][3]; }
    s.nurbs = nb; return b; };
  refusedWith("a control point off its circle", movedNet(3 * tol, 1), "not a curve turned round the axis");
  refusedWith("a flank with ellipses for circles", movedNet(0, 1.001), "not a curve turned round the axis");
  stillRead("a control point a sixth of the tolerance off its circle", movedNet(tol / 6, 1));
  // which arc of the torus: one of its two edges turned round (the two say different things); an edge of the cylinder
  // turned round (what tells the arc cannot be believed in this file); an edge without a curve (it tells nothing)
  { LooseBrep b = bs[0]; LooseBFace& f = b.faces[faceOn(b, surfOfKind(b, 4))]; f.loops[0][0].fwd = !f.loops[0][0].fwd; refusedWith("a torus whose edges disagree", b, "does not say clearly which of the two arcs"); }
  { LooseBrep b = bs[0]; LooseBFace& f = b.faces[faceOn(b, surfOfKind(b, 1))]; f.loops[1][0].fwd = !f.loops[1][0].fwd; refusedWith("a cylinder whose edge runs the wrong way", b, "is told only by the way its edges run"); }
  { LooseBrep b = bs[0]; const LooseBFace& f = b.faces[faceOn(b, surfOfKind(b, 3))]; b.edges[(size_t)f.loops[1][0].edge].curve = -2; refusedWith("an edge without a curve", b, "is told only by the way its edges run"); }
  // the face of the ball told to be the other side of its edge (its one loop turned round): the profile would leave through the bottom
  { LooseBrep b = bs[0]; LooseBFace& f = b.faces[faceOn(b, surfOfKind(b, 2))]; f.loops[0][0].fwd = !f.loops[0][0].fwd; std::string why; const double v = revVolume(b, tol, why); CHECK(v == -1.0); if (v == -1.0) ++refused; else std::printf("    the other side of a ball: volume %.9f\n", v); }
  // both edges of the torus turned round: the other arc - the profile folds back on itself
  { LooseBrep b = bs[0]; LooseBFace& f = b.faces[faceOn(b, surfOfKind(b, 4))]; for (auto& l : f.loops) l[0].fwd = !l[0].fwd; refusedWith("the other arc of a torus", b, "the profile folds back on itself"); }
  // faces that are not between whole circles; a void
  { LooseBrep b = bs[0]; b.faces[2].loops[0].push_back(b.faces[2].loops[0][0]); refusedWith("a loop of two edges", b, "not whole circles"); }
  { LooseBrep b = bs[0]; b.faces[2].loops.push_back(b.faces[2].loops[0]); refusedWith("a face with three loops", b, "no face between whole circles"); }
  { LooseBrep b = bs[0]; b.faces[1].shell = 1; refusedWith("a void", b, "a void"); }
  // two pieces of the profile that are no neighbours nearer than the tolerance: a groove closed to half a millionth. Open by a thousandth: read
  auto groove = [&](double gap) { return Profile{ln(0, 0, 3, 0), ln(3, 0, 3, 1), ln(3, 1, 1, 1), ln(1, 1, 1, 1.5), ln(1, 1.5, 2.5, 1 + gap), ln(2.5, 1 + gap, 2.5, 3), ln(2.5, 3, 0, 3)}; };
  { const std::vector<LooseBrep> g = readStep(write(groove(5e-7))); CHECK(g.size() == 1); if (g.size() == 1) refusedWith("a groove closed to less than the tolerance", g[0], "two of its pieces come nearer than the tolerance"); }
  { std::string why; const double v = revVolume(write(groove(1e-3)), tol, why); CHECK(v > 0 && relNear(v, volume(groove(1e-3)), 1e-9)); if (v > 0) ++kept; }
  std::printf("  %d files refused with their reasons, %d that are within the tolerance read with the volume\n", refused, kept);
}

// Random turned parts: a stepped shaft - walls (cylinder, cone, cubic flank), shoulders (flat ring, rounded edge out
// or in), a top (flat, a cone to its apex, a cap of a ball, a cubic nose), with or without a bore through it - placed
// and scaled, written in one of the ways. The judge: the polygons of the profile as it was made.
static void testRevolvedRandom() {
  std::printf("[STEP: solids of revolution - random stepped shafts against the polygons of their profiles]\n");
  using namespace revfile; std::mt19937 rng(20261207); auto uni = [&](double a, double b) { return std::uniform_real_distribution<double>(a, b)(rng); }; auto pick = [&](int n) { return (int)(rng() % (unsigned)n); };
  const double tol = 1e-6, h = PI / 2; int read = 0, bored = 0, pieces = 0; double worst = 0, worstSmall = 0; const int N = 60;
  for (int it = 0; it < N; ++it) {
    const double rb = pick(3) == 0 ? uni(0.3, 0.8) : 0; Profile pr; double r = uni(1.8, 4), z = 0; pr.push_back(ln(rb, 0, r, 0));
    const int steps = 1 + pick(4);
    for (int st = 0; st < steps; ++st) {
      const double hh = uni(0.8, 2); const int wall = pick(3); double r2 = r;
      if (wall == 0) pr.push_back(ln(r, z, r, z + hh));
      else { r2 = std::max(rb + 0.9, r + uni(-0.6, 0.6)); if (std::fabs(r2 - r) < 0.05) r2 = r + 0.2;
        if (wall == 1) pr.push_back(ln(r, z, r2, z + hh)); else pr.push_back(spl(3, {{{r, z}}, {{std::max(rb + 0.5, r + uni(-0.4, 0.4)), z + hh / 3}}, {{std::max(rb + 0.5, r2 + uni(-0.4, 0.4)), z + 2 * hh / 3}}, {{r2, z + hh}}})); }
      z += hh; r = r2;
      if (st + 1 == steps) break;
      const int sh = pick(3);
      if (sh == 0) { double r3 = r + (pick(2) ? 1 : -1) * uni(0.4, 1.0); if (r3 < rb + 0.9) r3 = r + uni(0.4, 1.0); pr.push_back(ln(r, z, r3, z)); r = r3; }
      else if (sh == 1 && r / 2 - 0.2 > 0.3 && r - 0.5 > rb + 1.2) {  // rounded in: a quarter of a torus, then a flat ring inwards
        const double rho = uni(0.2, std::min(0.6, std::min(r / 2 - 0.2, r - rb - 1.4))); pr.push_back(arc(r - rho, z, rho, 0, h)); r -= rho; z += rho;
        const double r3 = std::max(rb + 0.9, r - uni(0.2, 0.8)); if (r - r3 > 0.05) { pr.push_back(ln(r, z, r3, z)); r = r3; } else pr.push_back(ln(r, z, r, z + 0.5)), z += 0.5; }
      else { const double rho = uni(0.2, 0.6); pr.push_back(arc(r + rho, z, rho, 2 * h, h)); r += rho; z += rho; }  // rounded out: a hollow quarter, the next wall starts wider
    }
    if (rb > 0) { pr.push_back(ln(r, z, rb, z)); pr.push_back(ln(rb, z, rb, 0)); ++bored; }
    else { const int top = pick(4);
      if (top == 0) pr.push_back(ln(r, z, 0, z));
      else if (top == 1) pr.push_back(ln(r, z, 0, z + uni(0.5, 2)));
      else if (top == 2) { const double c = uni(-0.5 * r, r); pr.push_back(arc(0, z - c, std::hypot(r, c), std::atan2(c, r), h)); }
      else { const double a = uni(0.4, 1.2), b = a + uni(0.3, 1); pr.push_back(spl(3, {{{r, z}}, {{r, z + a}}, {{r / 2, z + b}}, {{0, z + b}}})); } }
    const double s = it % 3 == 1 ? 0.001 : it % 3 == 2 ? 25.4 : 1; Opt o; o.flipPlanes = pick(2) == 0; o.cwCircles = pick(2) == 0; o.vertexLoops = pick(2) == 0;
    std::string why; long long g = -1; const double known = volume(pr) * s * s * s, got = revVolume(write(pr, turned(it % 4, s), o), tol * (s < 1 ? s : 1), why, &g);
    const bool ok = got > 0 && relNear(got, known, s < 1 ? 1e-8 : 1e-9) && g == (rb > 0 ? 1 : 0); CHECK(ok);
    if (ok) { ++read; pieces += (int)pr.size(); (s < 1 ? worstSmall : worst) = std::max(s < 1 ? worstSmall : worst, std::fabs(got - known) / known); } else std::printf("    shaft %d (%zu pieces, bore %.3f, scale %g): volume %.12g, expected %.12g, genus %lld, \"%s\"\n", it, pr.size(), rb, s, got, known, g, why.c_str());
  }
  std::printf("  %d of %d shafts read (%d with a bore, %d faces in all), the worst volume against the polygons: %.1e (relative; the parts of millimetres in metres: %.1e)\n", read, N, bored, pieces, worst, worstSmall);
}

// Operations with solids of revolution read from files. The judges: a plane through the axis halves the solid; a
// plane across the axis leaves below it what the profile below it turns (a formula for the rounded shaft); a box
// that holds everything on one side of a plane through the axis takes half; volumes of union, intersection and
// difference add up.
static void testRevolvedOps() {
  std::printf("[STEP: solids of revolution - cuts and boxes]\n");
  using namespace revfile; const double tol = 1e-6; int cuts = 0, bools = 0; double worst = 0; const auto t0 = std::chrono::steady_clock::now();
  auto solidOf = [&](const std::string& txt, double tl) { MixedSolid m; std::string why; const bool ok = revVolume(txt, tl, why, nullptr, &m) > 0; CHECK(ok); if (!ok) std::printf("    not read: %s\n", why.c_str()); return m; };
  auto see = [&](double got, double want) { const bool ok = relNear(got, want, 1e-9); CHECK(ok); worst = std::max(worst, std::fabs(got - want) / want); if (!ok) std::printf("    volume %.12g, expected %.12g\n", got, want); };
  auto cut = [&](const char* what, const MixedSolid& m, const Plane& pl, double below, double all) {
    try { const SolidSplit s = splitByPlane(m, pl); CHECK(analyze(s.below).closed && analyze(s.above).closed); see(volume(s.below), below); see(volume(s.above), all - below); ++cuts; }
    catch (const BoolError& e) { CHECK(false); std::printf("    %s: refused: %s: %s\n", what, e.stage.c_str(), e.what()); } };
  auto boxes = [&](const char* what, const MixedSolid& m, const MixedSolid& B, double all, double inter) {  // inter < 0: not known
    try { const double vb = volume(B), vi = volume(boolean(m, B, Op::Intersection)), vu = volume(boolean(m, B, Op::Union)), vd = volume(boolean(m, B, Op::Difference));
      if (inter > 0) see(vi, inter); see(vu + vi, all + vb); see(vd + vi, all); bools += 3; }
    catch (const BoolError& e) { CHECK(false); std::printf("    %s: refused: %s: %s\n", what, e.stage.c_str(), e.what()); } };
  { // the rounded shaft: through the axis, across it in the middle (its own mirror plane), across it at z = 3/2
    const MixedSolid m = solidOf(write(roundedShaft()), tol); const double V = roundedShaftVolume;
    cut("the rounded shaft through its axis", m, Plane{v3(q(1), q(0), q(0)), q(0)}, V / 2, V);
    cut("the rounded shaft through its axis, askew", m, Plane{v3(q(2), q(-5), q(0)), q(0)}, V / 2, V);
    cut("the rounded shaft across, in the middle", m, Plane{EZ, q(2)}, V / 2, V);
    cut("the rounded shaft across, at 3/2", m, Plane{EZ, q(3, 2)}, 6 * PI + 2.5 * PI + PI * PI + 2 * PI / 3, V);
    boxes("the rounded shaft and a box over one side of the axis", m, toMixed(makeBox(q(0), q(-4), q(-1), q(5), q(4), q(5))), V, V / 2);
    boxes("the rounded shaft and a box through its rounded edge", m, toMixed(makeBox(q(1), q(-1, 2), q(5, 2), q(4), q(7, 4), q(9, 2))), V, -1); }
  { // one of every kind (torus, cylinder, cone, free-form flank, cap of a ball) and the vase
    const MixedSolid m = solidOf(write(everyKind()), tol); const double V = volume(everyKind());
    // (a plane through its axis passes through the pole of the cap, where the patches of the ball end in a point: testRevolvedPlaced and testRevolvedPoles, below)
    cut("one of every kind across, through its cylinder", m, Plane{EZ, q(2)}, 8 * PI + 5 * PI + PI * PI + 2 * PI / 3, V);
    boxes("one of every kind and a box through its flank and its cone", m, toMixed(makeBox(q(3, 2), q(-2), q(7, 2), q(4), q(9, 4), q(11, 2))), V, -1);
    const MixedSolid w = solidOf(write(vase()), tol); const double W = volume(vase());
    cut("the vase through its axis", w, Plane{v3(q(1), q(1), q(0)), q(0)}, W / 2, W);
    boxes("the vase and a box across its flank", w, toMixed(makeBox(q(1, 4), q(-3), q(3, 4), q(4), q(3), q(13, 4))), W, -1); }
  { // a part in metres the size of a few millimetres: the block that cuts is made to the solid's size (ops.hpp: reachOf,
    // halfBlock - with the block of a unit's size these cuts were refused). The judge: the two halves are equal.
    Placing P; P.s = 0.001;
    const MixedSolid m = solidOf(write(roundedShaft(), P), tol * 0.001); const double V = volume(m); CHECK(relNear(V, roundedShaftVolume * 1e-9, 1e-8));
    cut("the small rounded shaft through its axis", m, Plane{v3(q(1), q(0), q(0)), q(0)}, V / 2, V);
    cut("the small rounded shaft across, in the middle", m, Plane{EZ, q(1, 500)}, V / 2, V);
    const MixedSolid w = solidOf(write(vase(), P), tol * 0.001); const double W = volume(w); CHECK(relNear(W, volume(vase()) * 1e-9, 1e-8));
    cut("the small vase through its axis", w, Plane{v3(q(1), q(0), q(0)), q(0)}, W / 2, W); }
  std::printf("  %d cuts and %d Booleans with boxes, the worst volume against its judge: %.1e (relative), %.1f s\n", cuts, bools, worst, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
}

// The same cut of the same solid, wherever the solid lies, however large it is and however it is turned. Moving,
// scaling by a power of two and turning by a rational rotation take the solid and the plane to another solid and
// plane in the same position to each other, so: the volumes change by the cube of the scale and by nothing else, and
// the two halves have the same numbers of faces as where the solid stands upright at the origin. (Before the frame
// of a pair of patches - nurbs_ssi.hpp: PairFrame - the rounded shaft with its axis along (2, -1, 2) / 3 took 75 s
// for the cut through its axis, and the cut across it was refused after 115 s.)
static void testRevolvedPlaced() {
  std::printf("[STEP: solids of revolution - the same cut wherever the solid lies, however large, however turned]\n");
  using namespace revfile; int cuts = 0, refused = 0; double worst = 0, slowest = 0; const auto t0 = std::chrono::steady_clock::now();
  struct Got { bool ok = false; double all = 0, below = 0, above = 0; size_t fb = 0, fa = 0; };
  // the plane n . x = d of the solid's own frame, where the solid is placed by P (15 R is a matrix of whole numbers)
  auto placed = [&](const Placing& P, const long long n[3], Q d) {
    V3 N(Q(0), Q(0), Q(0)), t(Q::fromDouble(P.t[0]), Q::fromDouble(P.t[1]), Q::fromDouble(P.t[2]));
    for (int r = 0; r < 3; ++r) { double x = 0; for (int c = 0; c < 3; ++c) x += 15 * P.R[r][c] * (double)n[c]; N[r] = Q::fromDouble(std::round(x)); }
    return Plane{N, dot(N, t) + q(15) * Q::fromDouble(P.s) * d}; };
  auto cutAt = [&](const char* what, const Profile& pr, const Placing& P, const long long n[3], Q d) {
    Got g; MixedSolid m; std::string why; const auto t1 = std::chrono::steady_clock::now();
    if (!(revVolume(write(pr, P), 1e-6 * std::min(1.0, P.s), why, nullptr, &m) > 0)) { CHECK(false); std::printf("    %s: not read: %s\n", what, why.c_str()); return g; }
    try { const SolidSplit s = splitByPlane(m, placed(P, n, d)); const MTopo a = analyze(s.below), b = analyze(s.above); CHECK(a.closed && b.closed);
      g.ok = true; g.all = volume(m); g.below = volume(s.below); g.above = volume(s.above); g.fb = a.F; g.fa = b.F; ++cuts; }
    catch (const BoolError& e) { CHECK(false); std::printf("    %s (turned %g %g %g, at %g %g %g, scale %g): refused: %s: %s\n", what, P.R[0][2], P.R[1][2], P.R[2][2], P.t[0], P.t[1], P.t[2], P.s, e.stage.c_str(), e.what()); }
    slowest = std::max(slowest, std::chrono::duration<double>(std::chrono::steady_clock::now() - t1).count());
    return g; };
  // (volumes are measured with doubles about the origin: a solid of size s at a distance D loses about D / s of
  // their digits - the bound follows that, the law itself is exact)
  auto same = [&](const char* what, const Got& g, const Got& ref, const Placing& P, double known) {
    if (!g.ok || !ref.ok) return;
    const double k = P.s * P.s * P.s, far = std::max({std::fabs(P.t[0]), std::fabs(P.t[1]), std::fabs(P.t[2])}) / (4 * P.s), eps = 1e-9 * std::max(1.0, far);
    const double e = std::max({std::fabs(g.below - k * ref.below) / (k * ref.below), std::fabs(g.above - k * ref.above) / (k * ref.above), std::fabs(g.below + g.above - k * known) / (k * known)});
    worst = std::max(worst, e / std::max(1.0, far));
    const bool ok = e <= eps && g.fb == ref.fb && g.fa == ref.fa; CHECK(ok);
    if (!ok) std::printf("    %s (turned %g %g %g, at %g %g %g, scale %g): volumes %.12g %.12g against %.12g %.12g (%.1e, allowed %.1e), faces %zu %zu against %zu %zu\n", what, P.R[0][2], P.R[1][2], P.R[2][2], P.t[0], P.t[1], P.t[2], P.s, g.below, g.above, k * ref.below, k * ref.above, e, eps, g.fb, g.fa, ref.fb, ref.fa); };
  const long long askew[3] = {2, -5, 0}, along[3] = {1, 0, 0}, across[3] = {0, 0, 1};
  { // known answers, in the placement that was slow and refused: the axis along (2, -1, 2) / 3, away from the origin
    const Placing P = turned(1); const double V = roundedShaftVolume;
    const Got a = cutAt("the turned shaft through its axis, askew", roundedShaft(), P, askew, q(0)); if (a.ok) { CHECK(relNear(a.below, V / 2, 1e-9)); CHECK(relNear(a.above, V / 2, 1e-9)); }
    const Got b = cutAt("the turned shaft across, at 3/2", roundedShaft(), P, across, q(3, 2)); if (b.ok) { CHECK(relNear(b.below, 6 * PI + 2.5 * PI + PI * PI + 2 * PI / 3, 1e-9)); CHECK(relNear(b.below + b.above, V, 1e-9)); } }
  { // degenerate: the plane through the axis that holds the seams of the patches (edges of the solid lie in the
    // plane), turned and away from the origin; and the plane across the axis at the height where the flank of the
    // shaft ends and its rounding begins (a ring of edges in the plane)
    const double V = roundedShaftVolume;
    for (int v = 1; v <= 3; ++v) {
      const Got a = cutAt("the turned shaft through its axis and its seams", roundedShaft(), turned(v), along, q(0)); if (a.ok) { CHECK(relNear(a.below, V / 2, 1e-9)); CHECK(relNear(a.above, V / 2, 1e-9)); }
      if (v == 3) continue;  // (below)
      const Got b = cutAt("the turned shaft across, where its rounding begins", roundedShaft(), turned(v), across, q(1)); if (b.ok) { CHECK(relNear(b.below, 4 * PI + PI * PI + 2 * PI / 3, 1e-9)); CHECK(relNear(b.below + b.above, V, 1e-9)); }
    }
    // Refused today, and said so (not a wrong solid): the same ring of edges with the axis along (4, 0, 3) / 5. There
    // the block that cuts has its sides along the solid's own x and y, and the points where the ring turns in the
    // block's face are the corners of the solid's patches: "a curve passes through a corner of a patch". (Upright,
    // and turned the two other ways, the same cut is made - above.) Solved one day, the volumes must be these.
    { MixedSolid m; std::string why; const Placing P = turned(3); CHECK(revVolume(write(roundedShaft(), P), 1e-6, why, nullptr, &m) > 0);
      try { const SolidSplit sp = splitByPlane(m, placed(P, across, q(1))); CHECK(relNear(volume(sp.below), 4 * PI + PI * PI + 2 * PI / 3, 1e-9) && relNear(volume(sp.below) + volume(sp.above), V, 1e-9)); std::printf("  (the ring of edges with the axis along (4, 0, 3) / 5: solved now)\n"); }
      catch (const BoolError& e) { CHECK(e.stage == "unsupported"); ++refused; } }
    // A plane through the pole of a cap of revolution (one of every kind ends in the cap of a ball; its patches end in
    // a point there) - upright, and turned and small and away from the origin. Refused until 2026-12-07 ("a pole of a
    // patch"); made now (testRevolvedPoles, below): half on either side.
    for (int v = 0; v < 2; ++v) {
      const Placing P = v ? turned(1, 0.125) : Placing(); const double Vk = volume(everyKind()) * P.s * P.s * P.s;
      const double far = std::max({std::fabs(P.t[0]), std::fabs(P.t[1]), std::fabs(P.t[2])}) / (4 * P.s), eps = 1e-9 * std::max(1.0, far);
      const Got g = cutAt("one of every kind through its axis and the pole of its cap", everyKind(), P, askew, q(0)); if (g.ok) { CHECK(relNear(g.below, Vk / 2, eps)); CHECK(relNear(g.above, Vk / 2, eps)); }
    } }
  { // a family: the shaft and the vase, each at random placements (turned by one of four rational rotations, scaled by
    // a power of two from 1 / 1024 to 16, moved by numbers with short binary expansions), against the same solid
    // upright at the origin
    std::mt19937 rng(20261207); int tried = 0;
    struct Kind { const char* name; Profile pr; double V; Q h; } kinds[2] = {{"the shaft", roundedShaft(), roundedShaftVolume, q(3, 2)}, {"the vase", vase(), volume(vase()), q(5, 4)}};
    for (const Kind& kd : kinds) {
      const Got r0 = cutAt(kd.name, kd.pr, Placing(), askew, q(0)), r1 = cutAt(kd.name, kd.pr, Placing(), across, kd.h);
      if (r0.ok) { CHECK(relNear(r0.below, kd.V / 2, 1e-9)); CHECK(relNear(r0.below + r0.above, kd.V, 1e-9)); }
      for (int it = 0; it < 6; ++it) {
        const int ks[6] = {-10, -3, 0, 4, -7, 2};
        Placing P = turned((int)(rng() % 4), std::ldexp(1.0, ks[(it + (&kd - kinds)) % 6]));
        for (int c = 0; c < 3; ++c) P.t[c] = ((double)(int)(rng() % 1025) - 512) / 32;  // (up to 16 away, in steps of 1 / 32)
        same(kd.name, cutAt(kd.name, kd.pr, P, askew, q(0)), r0, P, kd.V); same(kd.name, cutAt(kd.name, kd.pr, P, across, kd.h), r1, P, kd.V); tried += 2;
      }
    }
    std::printf("  %d placements of the family\n", tried); }
  std::printf("  %d cuts made, %d refused as expected, the worst volume against its judge: %.1e (relative, per unit of distance over size), the slowest cut %.1f s, %.1f s\n", cuts, refused, worst, slowest, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
}

// ---------------------------------------------------------------- a cutting plane through a pole of a patch
// (nurbs_ssi.hpp: blownUp; intersectSurfaces; booleanMany.) The cap of a ball, the apex of a cone, the two ends of a
// spindle: sides of patches that are single points. A plane through such a point - through the axis of a turned part,
// above all - used to be refused ("a pole of a patch ... lies on the other patch, and the curve runs through it").
// Judges that share nothing with the Boolean: closed formulas (half of a solid of revolution on either side of a
// plane through its axis; the cap that a plane through the pole of a ball cuts off, pi h^2 (3 R - h) / 3) and the
// volume the profile turns, from polygons (revfile::volume).
static void testRevolvedPoles() {
  std::printf("[a cutting plane through a pole of a patch: the cap of a ball, the apex of a cone, the ends of a spindle]\n");
  using namespace revfile; const auto t0 = std::chrono::steady_clock::now(); int cuts = 0, refused = 0, exact = 0; double worst = 0, slowest = 0;
  const double h = PI / 2;
  struct Kind { const char* name; Profile pr; double V; };
  const Profile dome{ln(0, 0, 2, 0), arc(0, 0, 2, 0, h)}, cone{ln(0, 0, 2, 0), ln(2, 0, 0, 3)}, pill{arc(0, 1, 1, -h, 0), ln(1, 1, 1, 2), arc(0, 2, 1, 0, h)},
    lemon{ln(0, 0, 2, 2), spl(3, {{{2, 2}}, {{2, 3}}, {{1, 4}}, {{0, 5}}})}, egg{arc(0, 2, 2, -h, 0), spl(3, {{{2, 2}}, {{2, 4}}, {{1, 5}}, {{0, 5}}})};
  const std::vector<Kind> kinds{{"the half ball", dome, 16 * PI / 3}, {"the cone", cone, 4 * PI}, {"the pill (two half balls)", pill, 7 * PI / 3}, {"the spindle with pointed ends", lemon, volume(lemon)}, {"the egg (round ends)", egg, volume(egg)}, {"one of every kind", everyKind(), volume(everyKind())}};
  auto placed = [&](const Placing& P, const long long n[3], Q d) {
    V3 N(Q(0), Q(0), Q(0)), t(Q::fromDouble(P.t[0]), Q::fromDouble(P.t[1]), Q::fromDouble(P.t[2]));
    for (int r = 0; r < 3; ++r) { double x = 0; for (int c = 0; c < 3; ++c) x += 15 * P.R[r][c] * (double)n[c]; N[r] = Q::fromDouble(std::round(x)); }
    return Plane{N, dot(N, t) + q(15) * Q::fromDouble(P.s) * d}; };
  auto read = [&](const Kind& k, const Placing& P, MixedSolid& m) { std::string why; const bool ok = revVolume(write(k.pr, P), 1e-6 * std::min(1.0, P.s), why, nullptr, &m) > 0; CHECK(ok); if (!ok) std::printf("    %s: not read: %s\n", k.name, why.c_str()); return ok; };
  // the cut; below < 0: only the sum is known
  auto cut = [&](const char* what, const MixedSolid& m, const Plane& pl, double below, double all) {
    const auto t1 = std::chrono::steady_clock::now();
    try { const SolidSplit s = splitByPlane(m, pl); const MTopo a = analyze(s.below), b = analyze(s.above); CHECK(a.closed && b.closed);
      const double vb = volume(s.below), va = volume(s.above); const double e = std::max(std::fabs(vb + va - all) / all, below < 0 ? 0.0 : std::max(std::fabs(vb - below) / below, std::fabs(va - (all - below)) / (all - below)));
      const bool ok = e <= 1e-9; CHECK(ok); worst = std::max(worst, e); ++cuts;
      if (!ok) std::printf("    %s: volumes %.12g and %.12g, expected %.12g of %.12g\n", what, vb, va, below, all); }
    catch (const BoolError& e) { CHECK(false); std::printf("    %s: refused: %s: %s\n", what, e.stage.c_str(), e.what()); }
    slowest = std::max(slowest, std::chrono::duration<double>(std::chrono::steady_clock::now() - t1).count()); };
  const long long askew[3] = {2, -5, 0}, along[3] = {1, 0, 0}, across[3] = {0, 0, 1};

  { // the patch blown up at its pole, itself (exact): the same weights; moved along the normal of the plane only; its
    // distance from the plane the old one divided by the parameter's distance from the pole - so the same zeros and
    // the same sides off the pole; and the side that was the pole no longer a point
    MixedSolid m; if (read(kinds[0], Placing(), m)) {
      NurbsExpr e; CHECK(freeformExprOf(m, e)); int poles = 0;
      const V3 n = v3(q(2), q(-5), q(0)); const Q d = q(0);
      // (the pole on each of the four sides in turn: the patch as it is, with one of its parameters reversed, with
      // the two exchanged, and that with one reversed)
      auto flipped = [](const BezierPatch& P, bool inS) { BezierPatch R = P; for (int i = 0; i <= P.du; ++i) for (int j = 0; j <= P.dv; ++j) R.h[(size_t)i * (P.dv + 1) + j] = inS ? P.at(P.du - i, j) : P.at(i, P.dv - j); return R; };
      bool seen[4] = {false, false, false, false};
      for (const NurbsSolid& S : e.solids) for (const BezierPatch& P0 : S.patches) for (int var = 0; var < 6; ++var) {
        const BezierPatch T0 = nbool_detail::transposed(P0), P = var == 0 ? P0 : var == 1 ? flipped(P0, false) : var == 2 ? flipped(P0, true) : var == 3 ? T0 : flipped(T0, var == 5);
        for (int k = 0; k < 4; ++k) {
          if (!nssi_detail::poleInPlane(P, k, n, d)) continue; ++poles; seen[k] = true;
          const BezierPatch B = nssi_detail::blownUp(P, k, n, d); bool same = B.du == P.du && B.dv == P.dv && B.h.size() == P.h.size();
          for (size_t i = 0; same && i < P.h.size(); ++i) same = B.h[i][3] == P.h[i][3];
          CHECK(same); CHECK(!nsolid_detail::isPoint(nsolid_detail::side(B, k)));
          for (int a = 1; a < 6 && same; ++a) for (int b = 1; b < 6; ++b) {
            const Q s = q(a, 7), t = q(b, 6); const H4 x = P.evalH(s, t), y = B.evalH(s, t);
            const Q off = (k == 2) ? q(1) - t : (k == 0) ? t : (k == 1) ? q(1) - s : s;  // (the parameter's distance from the side that is the pole)
            const Q g0 = n[0] * x[0] + n[1] * x[1] + n[2] * x[2] - d * x[3], g1 = n[0] * y[0] + n[1] * y[1] + n[2] * y[2] - d * y[3];
            const bool law = x[3] == y[3] && g1 * off == g0 && isZero(cross(v3(y[0] - x[0], y[1] - x[1], y[2] - x[2]), n));
            CHECK(law); if (law) ++exact;
          }
        }
      }
      CHECK(seen[0] && seen[1] && seen[2] && seen[3]);
      CHECK(poles >= 2);
    } }
  { // known answers: every kind cut through its axis - half on either side
    for (const Kind& k : kinds) { MixedSolid m; if (!read(k, Placing(), m)) continue; cut(k.name, m, placed(Placing(), askew, q(0)), k.V / 2, k.V); }
    // ... and a plane through the pole that is not through the axis: the cap it cuts off the half ball of radius 2
    // (the plane 3 x + 4 z = 8, at 8 / 5 from the centre: h = 2 / 5, the cap pi h^2 (3 R - h) / 3 = 112 pi / 375)
    { MixedSolid m; const long long tilt[3] = {3, 0, 4}; if (read(kinds[0], Placing(), m)) cut("the half ball, a cap cut off through its pole", m, placed(Placing(), tilt, q(8)), kinds[0].V - 112 * PI / 375, kinds[0].V); }
    // ... and off the top of the pill, a half ball of radius 1 round (0, 0, 2) (3 x + 4 z = 12: h = 1 / 5, the cap 14 pi / 375)
    { MixedSolid m; const long long tilt[3] = {3, 0, 4}; if (read(kinds[2], Placing(), m)) cut("the pill, a cap cut off through its pole", m, placed(Placing(), tilt, q(12)), kinds[2].V - 14 * PI / 375, kinds[2].V); }
    { MixedSolid m; const long long tilt[3] = {3, 2, 1}; if (read(kinds[0], Placing(), m)) cut("the half ball, a plane through its pole and its base", m, placed(Placing(), tilt, q(2)), -1, kinds[0].V); }
    { MixedSolid m; const long long tilt[3] = {3, 1, 1}; if (read(kinds[1], Placing(), m)) cut("the cone, a plane through its apex off the axis", m, placed(Placing(), tilt, q(3)), -1, kinds[1].V); } }
  { // degenerate positions
    // the plane through the pole that holds the seams of the patches (the meridians that end in the pole lie in it);
    // two poles in the plane at once (the pill, the spindle, the egg); turned and small and away from the origin
    for (const Kind& k : kinds) for (int v = 0; v < 2; ++v) { const Placing P = v ? turned(1, 0.125) : Placing(); MixedSolid m; if (!read(k, P, m)) continue;
      const double s3 = P.s * P.s * P.s; cut(k.name, m, placed(P, along, q(0)), s3 * k.V / 2, s3 * k.V); }
    // the plane that touches the solid in its pole only - the tangent plane of the half ball at its top, the plane
    // across the axis of the cone through its apex: no cut. Refused (the curve of the two does not pass through the
    // pole), or the whole solid below and nothing above; never a wrong solid.
    for (int w = 0; w < 2; ++w) { MixedSolid m; if (!read(kinds[(size_t)w], Placing(), m)) continue;
      try { const SolidSplit s = splitByPlane(m, placed(Placing(), across, w ? q(3) : q(2))); const bool whole = relNear(volume(s.below), kinds[(size_t)w].V, 1e-9) && s.above.faces.empty(); CHECK(whole); if (whole) ++cuts; else std::printf("    %s touched in its pole: volumes %.12g and %zu faces above\n", kinds[(size_t)w].name, volume(s.below), s.above.faces.size()); }
      catch (const BoolError& e) { CHECK(e.stage == "unsupported"); if (e.stage != "unsupported") std::printf("    %s touched in its pole: %s: %s\n", kinds[(size_t)w].name, e.stage.c_str(), e.what()); ++refused; } } }
  { // a family: planes through the axis, turned about it by angles with rational sines and cosines (and a few others),
    // the solid at random placements - half on either side, the two halves the whole
    std::mt19937 rng(20261207); int tried = 0;
    const long long dirs[10][2] = {{3, 4}, {5, 12}, {-8, 15}, {7, -24}, {20, 21}, {1, 1}, {2, 1}, {-1, 3}, {9, 40}, {0, 1}};
    for (size_t ki = 0; ki < 5; ++ki) for (int it = 0; it < 5; ++it) {
      const Kind& k = kinds[ki]; const int ks[5] = {0, -3, 2, -7, 4};
      Placing P = it == 0 ? Placing() : turned((int)(rng() % 4), std::ldexp(1.0, ks[(it + (int)ki) % 5]));
      if (it) for (int c = 0; c < 3; ++c) P.t[c] = ((double)(int)(rng() % 1025) - 512) / 32;
      MixedSolid m; if (!read(k, P, m)) continue;
      const long long* dxy = dirs[(size_t)((it * 2 + (int)ki) % 10)]; const long long n[3] = {dxy[0], dxy[1], 0};
      const double s3 = P.s * P.s * P.s, far = std::max({std::fabs(P.t[0]), std::fabs(P.t[1]), std::fabs(P.t[2])}) / (4 * P.s);
      const auto t1 = std::chrono::steady_clock::now();
      try { const SolidSplit s = splitByPlane(m, placed(P, n, q(0))); CHECK(analyze(s.below).closed && analyze(s.above).closed);
        const double vb = volume(s.below), va = volume(s.above), e = std::max({std::fabs(vb - s3 * k.V / 2) / (s3 * k.V / 2), std::fabs(va - s3 * k.V / 2) / (s3 * k.V / 2), std::fabs(vb + va - s3 * k.V) / (s3 * k.V)});
        const bool ok = e <= 1e-9 * std::max(1.0, far); CHECK(ok); worst = std::max(worst, e / std::max(1.0, far)); ++cuts; ++tried;
        if (!ok) std::printf("    %s, the plane (%lld, %lld, 0) (turned %g %g %g, at %g %g %g, scale %g): volumes %.12g %.12g, each expected %.12g (%.1e)\n", k.name, n[0], n[1], P.R[0][2], P.R[1][2], P.R[2][2], P.t[0], P.t[1], P.t[2], P.s, vb, va, s3 * k.V / 2, e); }
      catch (const BoolError& e) { CHECK(false); std::printf("    %s, the plane (%lld, %lld, 0) (turned %g %g %g, at %g %g %g, scale %g): refused: %s: %s\n", k.name, n[0], n[1], P.R[0][2], P.R[1][2], P.R[2][2], P.t[0], P.t[1], P.t[2], P.s, e.stage.c_str(), e.what()); }
      slowest = std::max(slowest, std::chrono::duration<double>(std::chrono::steady_clock::now() - t1).count());
    }
    std::printf("  %d planes of the family\n", tried); }
  std::printf("  %d cuts made, %d refused as expected, %d exact checks of the patch blown up; the worst volume against its judge: %.1e, the slowest cut %.1f s, %.1f s\n", cuts, refused, exact, worst, slowest, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
}

// ---------------------------------------------------------------- caps with two edges; closed curves narrow in the first parameter
// (nurbs_boolean.hpp: withoutCaps, variant 1; nurbs_csg.hpp: booleanMany - the second choice of the fans, the cut of a
// patch at a value of its second parameter. Asked of booleanMany itself: the kernel's boolean() takes another road
// for a tube as plain as this one.)
// The tube: the outline of two cubic arcs, (1, 0) (1, c) (-1, c) (-1, 0) and its mirror image, drawn along z. Its
// wall is two patches, each of its two caps has two edges - and the chord between the two corners of a cap is the
// line y = 0 of its plane. All its measures are closed formulas (x = 1 - 6 t^2 + 4 t^3, y = 3 c t (1 - t)): the area
// of the outline 12 c / 5; under a plane z = k y through the chord of the bottom cap, k (27 c^2 / 70).
static void testTubeEnds() {
  std::printf("[a tube whose caps have two edges, cut through the chord of a cap; closed curves that are narrow in a face]\n");
  const auto t0 = std::chrono::steady_clock::now(); int cuts = 0, bools = 0; double worst = 0;
  auto outline = [&](Q hx, Q c, Q z, bool turned) {  // (turned: the same outline with x and y exchanged)
    std::vector<V3> p{v3(hx, q(0), z), v3(hx, c, z), v3(q(0) - hx, c, z), v3(q(0) - hx, q(0), z), v3(q(0) - hx, q(0) - c, z), v3(hx, q(0) - c, z), v3(hx, q(0), z)};
    if (turned) { for (V3& x : p) x = v3(x[1], x[0], x[2]); std::reverse(p.begin(), p.end()); }
    return NurbsCurve::make(3, qs({0, 0, 0, 0, 1, 1, 1, 2, 2, 2, 2}), p); };
  auto see = [&](const char* what, double got, double want) { const bool ok = relNear(got, want, 1e-9); CHECK(ok); worst = std::max(worst, std::fabs(got - want) / want); if (!ok) std::printf("    %s: volume %.12g, expected %.12g\n", what, got, want); };
  const std::vector<std::function<bool(unsigned)>> both{[](unsigned b) { return b == 3; }, [](unsigned b) { return b == 1; }, [](unsigned b) { return b != 0; }};
  // the solid cut by the plane: the part in the block below the plane, and the rest (below < 0: only the sum is known)
  auto cut = [&](const char* what, const NurbsSolid& S, const Plane& pl, double below, double all) {
    const double c0[3] = {0, 0, 1}; NurbsSolid H; CHECK(nurbsSolidOfPlanar(toMixed(detail::halfBlock(pl, c0, 8)), H));
    try { const std::vector<NurbsCsg> R = booleanMany({S, H}, both); CHECK(R[0].closed && R[1].closed); const double vb = volume(toMixed(R[0])), va = volume(toMixed(R[1])); if (below < 0) see(what, vb + va, all); else { see(what, vb, below); see(what, va, all - below); } ++cuts; }
    catch (const ncut_detail::Unsupported& e) { CHECK(false); std::printf("    %s: refused: %s\n", what, e.what()); } };
  const Q c = q(4, 3); const double V = 2 * 12 * (4.0 / 3) / 5, wedge = 27 * (16.0 / 9) / 70;
  const NurbsSolid T = extrusionSolid(outline(q(1), c, q(0), false), v3(q(0), q(0), q(2)));
  { // the two choices of the point of the fans: the same solid; the first on the chord of the cap, the second off it
    CHECK(T.caps.size() == 2 && T.patches.size() == 2); for (const NurbsSolid::Cap& cap : T.caps) CHECK(cap.edges.size() == 2);
    const NurbsSolid f0 = withoutCaps(T, 0), f1 = withoutCaps(T, 1); int onChord[2] = {0, 0};
    for (int v = 0; v < 2; ++v) { const NurbsSolid& f = v ? f1 : f0; const NTopo t = analyze(f); CHECK(f.patches.size() == 6 && t.closed && t.oriented && t.genus == 0); CHECK(relNear(volume(f), V, 1e-12));
      for (size_t p = 2; p < f.patches.size(); ++p) for (int k = 0; k < 4; ++k) { const std::vector<H4> sd = nsolid_detail::side(f.patches[p], k); if (nsolid_detail::isPoint(sd) && fromH(sd[0])[1].sign() == 0) ++onChord[v]; } }
    CHECK(onChord[0] == 4 && onChord[1] == 0); }
  // known answers. The plane y = 0 holds the two seams of the wall and the chords of both caps; x = 0 is the other
  // plane of symmetry; z = y / 2 holds the chord of the bottom cap and leaves through the wall.
  cut("the tube along its seams (y = 0)", T, Plane{v3(q(0), q(1), q(0)), q(0)}, V / 2, V);
  cut("the tube across its seams (x = 0)", T, Plane{v3(q(1), q(0), q(0)), q(0)}, V / 2, V);
  cut("the tube under z = y / 2, through the chord of its bottom", T, Plane{v3(q(0), q(-1), q(2)), q(0)}, wedge / 2, V);
  cut("the tube across, in the middle", T, Plane{EZ, q(1)}, V / 2, V);
  { // a family: the planes z = k y and z = -k y through the chord of the bottom cap, and z = 2 - k y through the chord
    // of the top - the wedge under each k (27 c^2 / 70), by the formula
    const long long ks[7][2] = {{1, 1}, {3, 2}, {1, 3}, {2, 3}, {5, 4}, {7, 5}, {9, 8}};
    for (int i = 0; i < 7; ++i) { const double k = (double)ks[i][0] / (double)ks[i][1], w = k * wedge;
      const int kind = i % 3;
      if (kind == 0) cut("the tube under z = k y", T, Plane{v3(q(0), q(-ks[i][0]), q(ks[i][1])), q(0)}, w, V);
      if (kind == 1) cut("the tube under z = -k y", T, Plane{v3(q(0), q(ks[i][0]), q(ks[i][1])), q(0)}, w, V);
      if (kind == 2) cut("the tube above z = 2 - k y", T, Plane{v3(q(0), q(ks[i][0]), q(ks[i][1])), q(2 * ks[i][1])}, V - w, V); } }
  { // closed curves that are narrow in a face: a thin tube through a slab 600 wide. In the top and the bottom of the
    // slab the outline of the tube is a closed curve 2 wide and 6 long - 1 / 300 of the face one way (less than the
    // 1 / 256 a cut through it needs), 1 / 100 the other. Both ways round: whichever is the first parameter of the
    // face, one of the two is narrow in it. (Refused before: "a closed curve inside a patch that is too narrow to split".)
    NurbsSolid slab; CHECK(nurbsSolidOfPlanar(boxQ(q(-300), q(-300), q(0), q(300), q(300), q(1)), slab)); const double vs = 600.0 * 600.0, area = 12.0 * 4 / 5;
    for (int v = 0; v < 2; ++v) {
      const NurbsSolid thin = extrusionSolid(outline(q(1), q(4), q(-1), v == 1), v3(q(0), q(0), q(3))); CHECK(relNear(volume(thin), 3 * area, 1e-9));
      try { const std::vector<NurbsCsg> R = booleanMany({thin, slab}, both); CHECK(R[0].closed && R[1].closed && R[2].closed);
        see("a thin tube through a wide slab: the common part", volume(toMixed(R[0])), area); see("a thin tube through a wide slab: the difference", volume(toMixed(R[1])), 2 * area); see("a thin tube through a wide slab: the union", volume(toMixed(R[2])), vs + 2 * area); bools += 3; }
      catch (const ncut_detail::Unsupported& e) { CHECK(false); std::printf("    a thin tube through a wide slab (%s): refused: %s\n", v ? "long in x" : "long in y", e.what()); }
    } }
  { // a spindle whose patches run from pole to pole: one cubic arc (0, 0) (2, 1) (2, 3) (0, 4) turned round the z
    // axis (r = 6 t (1 - t), z = 3 t + 3 t^2 - 2 t^3: the volume 36 pi / 7). A plane through the axis has both
    // poles of the same patches in it - the patch is blown up at one and then at the other.
    const NurbsSolid lemon = solidOfRevolution(NurbsCurve::make(3, qs({0, 0, 0, 0, 1, 1, 1, 1}), {v3(q(0), q(0), q(0)), v3(q(2), q(0), q(1)), v3(q(2), q(0), q(3)), v3(q(0), q(0), q(4))}), O, EZ);
    const double VL = 36 * PI / 7; int twoPoles = 0;
    for (const BezierPatch& P : lemon.patches) { int n = 0; for (int k = 0; k < 4; ++k) if (nsolid_detail::isPoint(nsolid_detail::side(P, k))) ++n; if (n == 2) ++twoPoles; }
    CHECK(twoPoles == (int)lemon.patches.size() && twoPoles >= 2); CHECK(relNear(volume(lemon), VL, 1e-12));
    cut("the spindle through its axis, askew", lemon, Plane{v3(q(2), q(-5), q(0)), q(0)}, VL / 2, VL);
    cut("the spindle through its axis and its seams", lemon, Plane{v3(q(1), q(0), q(0)), q(0)}, VL / 2, VL);
    cut("the spindle through its axis, (3, 4, 0)", lemon, Plane{v3(q(3), q(4), q(0)), q(0)}, VL / 2, VL);
    cut("the spindle through one pole, off the axis", lemon, Plane{v3(q(4), q(1), q(1)), q(4)}, -1, VL); }
  std::printf("  %d cuts and %d Booleans, the worst volume against its formula: %.1e (relative), %.1f s\n", cuts, bools, worst, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
}

static void testRevolved() { testRevolvedKnown(); testRevolvedRefusals(); testRevolvedRandom(); testRevolvedOps(); testRevolvedPlaced(); testRevolvedPoles(); testTubeEnds(); }
