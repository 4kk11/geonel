// tests_tb_tangent_rail.inc — a free-form surface that touches a PLANE along a border that is no line and no circle
// (a spline of the plane): read as a RAIL (step_tb_tangent.hpp railPass, tb_tangent.hpp "a rail"; 2026-12-16).
// Included by tests_tb_tangent.cpp (`tests_tb_tangent rail`).
//   known answers: a slab whose flat top runs into a ramp along a cubic spline of one, two and four spans (the volume:
//                  Gauss' rule over the polynomial pieces - no kernel), the same written out and read back;
//   degenerate:    the border off the plane by parts of the tolerance (0.05: read, 0.5: refused as before), the row next
//                  to it lifted (the file's surfaces do not touch exactly), the border a straight line (the way of
//                  before: no rail), the reader of before (refused with the reason of before), every face turned round
//                  in the four ways (refused);
//   referees:      random rails, ramps, placements, parameters either way round: Gauss' rule, and for random planes the
//                  sum of the two parts and a rule of midpoints over the floor.
namespace railT {
struct Ramp {
  int du = 2; std::vector<double> kn{0, 1}; std::vector<double> cx{1, 1.25, 0.875, 1.125}; std::vector<double> Zr{0, 0, 0.5};  // kn: the knots along the rail (the inner ones once); cx: the rail's control values of x; Zr: the heights of the rows (two zeros first)
  double w = 0.5, X0 = 0, X1 = 1.75, Y0 = 0.125, Y1 = 0.875;
  std::vector<double> knots() const { std::vector<double> T(4, kn.front()); for (size_t i = 1; i + 1 < kn.size(); ++i) T.push_back(kn[i]); for (int i = 0; i < 4; ++i) T.push_back(kn.back()); return T; }
  std::vector<double> greville() const { const std::vector<double> T = knots(); std::vector<double> g; for (size_t b = 0; b < cx.size(); ++b) g.push_back((T[b + 1] + T[b + 2] + T[b + 3]) / 3); return g; }
};
static int spanOf(const std::vector<double>& T, int p, double x) { int j = p; const int n = (int)T.size() - p - 1; while (j + 1 < n && x >= T[(size_t)j + 1]) ++j; return j; }
// the blossom of the piece of span j of the spline (knots T, degree p, control values c) at the arguments a[0 .. p-1]
static double blossom(const std::vector<double>& T, int p, const std::vector<double>& c, int j, const double* a) {
  std::vector<double> d((size_t)p + 1); for (int i = 0; i <= p; ++i) d[(size_t)i] = c[(size_t)(j - p + i)];
  for (int r = 1; r <= p; ++r) for (int i = p; i >= r; --i) { const double lo = T[(size_t)(j - p + i)], hi = T[(size_t)(j + 1 + i - r)], t = (a[r - 1] - lo) / (hi - lo); d[(size_t)i] = (1 - t) * d[(size_t)i - 1] + t * d[(size_t)i]; }
  return d[(size_t)p];
}
static double splineAt(const std::vector<double>& T, int p, const std::vector<double>& c, double x) { const double a[3] = {x, x, x}; return blossom(T, p, c, spanOf(T, p, x), a); }
static double railX(const Ramp& R, double y) { return splineAt(R.knots(), 3, R.cx, y); }
static double bern(int n, int k, double t) { double b = 1; for (int i = 0; i < k; ++i) b = b * (n - i) / (i + 1); return b * std::pow(t, k) * std::pow(1 - t, n - k); }
static double rampZ(const Ramp& R, double t) { double z = 0; for (int a = 0; a <= R.du; ++a) z += bern(R.du, a, t) * R.Zr[(size_t)a]; return z; }
// the height of the top over (x, y): 0 before the rail, the ramp behind it
static double rampHeight(const Ramp& R, double x, double y) { const double c = railX(R, y); return x <= c ? 0 : rampZ(R, (x - c) / (R.du * R.w)); }
static const double G8x[8] = {-0.9602898564975363, -0.7966664774136267, -0.5255324099163290, -0.1834346424956498, 0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363};
static const double G8w[8] = {0.1012285362903763, 0.2223810344533745, 0.3137066458778873, 0.3626837833783620, 0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763};
// the volume: the slab of depth 1 under the floor, and under the ramp the integral over y of du w int_0^T z(t) dt,
// T = (X1 - c(y)) / (du w) - a polynomial of degree 3 (du + 1) <= 12 in y on every span: Gauss' rule of 8 points on halves of the spans
static double rampVolume(const Ramp& R) {
  std::vector<double> br{R.Y0}; for (size_t i = 1; i + 1 < R.kn.size(); ++i) if (R.kn[i] > R.Y0 && R.kn[i] < R.Y1) br.push_back(R.kn[i]); br.push_back(R.Y1);
  double v = (R.X1 - R.X0) * (R.Y1 - R.Y0);
  for (size_t s = 0; s + 1 < br.size(); ++s) for (int half = 0; half < 2; ++half) { const double a = br[s] + (br[s + 1] - br[s]) * half / 2, b = br[s] + (br[s + 1] - br[s]) * (half + 1) / 2;
    for (int g = 0; g < 8; ++g) { const double y = 0.5 * (a + b) + 0.5 * (b - a) * G8x[g], T = (R.X1 - railX(R, y)) / (R.du * R.w); double in = 0;
      for (int h = 0; h < 8; ++h) in += G8w[h] * rampZ(R, 0.5 * T + 0.5 * T * G8x[h]); v += G8w[g] * 0.5 * (b - a) * R.du * R.w * 0.5 * T * in; } }
  return v;
}
// the volume of the part with n . x < d: a rule of midpoints over the floor (no kernel)
static double rampBelow(const Ramp& R, const P3& n, double d) {
  const int NX = 1400, NY = 700; double v = 0;
  for (int i = 0; i < NX; ++i) for (int j = 0; j < NY; ++j) { const double x = R.X0 + (i + 0.5) * (R.X1 - R.X0) / NX, y = R.Y0 + (j + 0.5) * (R.Y1 - R.Y0) / NY, z1 = rampHeight(R, x, y), c = d - n[0] * x - n[1] * y;  // n_z z < c, -1 <= z <= z1
    double len; if (std::fabs(n[2]) < 1e-14) len = c > 0 ? z1 + 1 : 0; else { const double zc = std::min(z1, std::max(-1.0, c / n[2])); len = n[2] > 0 ? zc + 1 : z1 - zc; }
    v += len; }
  return v * (R.X1 - R.X0) * (R.Y1 - R.Y0) / NX / NY;
}
// a B-spline curve of the file: control points, degree, the text of its knots
static int splineCurve(Sf& F, const std::vector<P3>& c, int deg, const std::string& knots) { std::string p; for (const P3& x : c) p += (p.empty() ? "" : ",") + Sf::ref(F.pt(x)); return F.add("B_SPLINE_CURVE_WITH_KNOTS(''," + std::to_string(deg) + ",(" + p + "),.UNSPECIFIED.,.F.,.F.," + knots + ",.UNSPECIFIED.)"); }
// the Bezier points of the polynomial of degree D that takes the values f at D + 1 parameters spread evenly over [0, 1]
static std::vector<double> bezierThrough(const std::vector<double>& f) {
  const int D = (int)f.size() - 1; std::vector<std::vector<double>> A((size_t)D + 1, std::vector<double>((size_t)D + 2));
  for (int r = 0; r <= D; ++r) { for (int k = 0; k <= D; ++k) A[(size_t)r][(size_t)k] = bern(D, k, (double)r / D); A[(size_t)r][(size_t)D + 1] = f[(size_t)r]; }
  for (int k = 0; k <= D; ++k) { int pv = k; for (int r = k + 1; r <= D; ++r) if (std::fabs(A[(size_t)r][(size_t)k]) > std::fabs(A[(size_t)pv][(size_t)k])) pv = r; std::swap(A[(size_t)k], A[(size_t)pv]);
    for (int r = 0; r <= D; ++r) if (r != k) { const double m = A[(size_t)r][(size_t)k] / A[(size_t)k][(size_t)k]; for (int x = k; x <= D + 1; ++x) A[(size_t)r][(size_t)x] -= m * A[(size_t)k][(size_t)x]; } }
  std::vector<double> b; for (int k = 0; k <= D; ++k) b.push_back(A[(size_t)k][(size_t)D + 1] / A[(size_t)k][(size_t)k]); return b;
}
struct RampOpt { int var = 0; double off = 0, lift = 0, lastUp = 0; };  // var: bit 0 the surface's parameters exchanged, bit 1 u turned round, bit 2 v turned round; off: the border row above the floor by that much; lift: the row next to it; lastUp: the LAST control point of the border row alone (the last span of the border leaves the plane)
static std::string rampFile(const Ramp& R, const Move& M, const RampOpt& o = RampOpt()) {
  Sf F; auto at = [&](double x, double y, double z) { return M.at(P3{x, y, z}); };
  const std::vector<double> T = R.knots(), gv = R.greville(); const double ys[2] = {R.Y0, R.Y1}; double cy[2], Tj[2], zq[2];
  for (int j = 0; j < 2; ++j) { cy[j] = railX(R, ys[j]); Tj[j] = (R.X1 - cy[j]) / (R.du * R.w); zq[j] = rampZ(R, Tj[j]); }
  int b[4], p[2], r[2], q[2]; const double bx[4] = {R.X0, R.X1, R.X1, R.X0}, by[4] = {R.Y0, R.Y0, R.Y1, R.Y1};
  for (int k = 0; k < 4; ++k) b[k] = F.vertex(at(bx[k], by[k], -1));
  for (int j = 0; j < 2; ++j) { p[j] = F.vertex(at(R.X0, ys[j], 0)); r[j] = F.vertex(at(cy[j], ys[j], 0)); q[j] = F.vertex(at(R.X1, ys[j], zq[j])); }
  int eb[4]; for (int k = 0; k < 4; ++k) { const int j = (k + 1) % 4; eb[k] = F.edge(b[k], b[j], F.line(at(bx[k], by[k], -1), at(bx[j], by[j], -1))); }
  const int up0 = F.edge(b[0], p[0], F.line(at(R.X0, R.Y0, -1), at(R.X0, R.Y0, 0))), up3 = F.edge(b[3], p[1], F.line(at(R.X0, R.Y1, -1), at(R.X0, R.Y1, 0)));
  const int up1 = F.edge(b[1], q[0], F.line(at(R.X1, R.Y0, -1), at(R.X1, R.Y0, zq[0]))), up2 = F.edge(b[2], q[1], F.line(at(R.X1, R.Y1, -1), at(R.X1, R.Y1, zq[1])));
  const int lf = F.edge(p[0], p[1], F.line(at(R.X0, R.Y0, 0), at(R.X0, R.Y1, 0))); int fl[2], par[2];
  for (int j = 0; j < 2; ++j) { fl[j] = F.edge(p[j], r[j], F.line(at(R.X0, ys[j], 0), at(cy[j], ys[j], 0)));
    // the parabola (the curve of degree du) y = ys[j] of the ramp from t = 0 to Tj: the blossom of its heights
    std::vector<P3> c; for (int k = 0; k <= R.du; ++k) { std::vector<double> d = R.Zr; for (int lv = 0; lv < R.du; ++lv) { const double t = lv < k ? Tj[j] : 0; for (int i = 0; i + 1 < (int)d.size() - lv; ++i) d[(size_t)i] = (1 - t) * d[(size_t)i] + t * d[(size_t)i + 1]; }
      c.push_back(at(cy[j] + (R.X1 - cy[j]) * k / R.du, ys[j], d[0])); }
    par[j] = F.edge(r[j], q[j], F.bezier(c)); }
  // the rail from Y0 to Y1: the spline's piece, its control points the blossoms at the new knots
  std::vector<double> in; for (size_t i = 1; i + 1 < R.kn.size(); ++i) if (R.kn[i] > R.Y0 && R.kn[i] < R.Y1) in.push_back(R.kn[i]);
  int rail;
  { std::vector<double> N(4, R.Y0); for (double x : in) N.push_back(x); for (int i = 0; i < 4; ++i) N.push_back(R.Y1); const int n2 = (int)N.size() - 4; std::vector<P3> c;
    for (int i = 0; i < n2; ++i) { int k = i; while (k < i + 3 && !(N[(size_t)k] < N[(size_t)k + 1])) ++k; const int j = spanOf(T, 3, 0.5 * (N[(size_t)k] + N[(size_t)k + 1])); const double a[3] = {N[(size_t)i + 1], N[(size_t)i + 2], N[(size_t)i + 3]};
      c.push_back(at(blossom(T, 3, R.cx, j, a), blossom(T, 3, gv, j, a), 0)); }
    std::string mult = "(4", vals = "(" + num(R.Y0); for (double x : in) { mult += ",1"; vals += "," + num(x); } mult += ",4)"; vals += "," + num(R.Y1) + ")";
    rail = F.edge(r[0], r[1], splineCurve(F, c, 3, mult + "," + vals)); }
  // the ramp in the wall x = X1: pieces of degree 6 between the knots (the height is of degree 2 across, whatever du: rampOf), each through 7 of its points
  int fr;
  { const int D = 6; std::vector<double> br{R.Y0}; for (double x : in) br.push_back(x); br.push_back(R.Y1); std::vector<P3> c;
    for (size_t s = 0; s + 1 < br.size(); ++s) { std::vector<double> f; for (int k = 0; k <= D; ++k) { const double y = br[s] + (br[s + 1] - br[s]) * k / D; f.push_back(rampZ(R, (R.X1 - railX(R, y)) / (R.du * R.w))); }
      const std::vector<double> bz = bezierThrough(f); for (int k = (s ? 1 : 0); k <= D; ++k) c.push_back(at(R.X1, br[s] + (br[s + 1] - br[s]) * k / D, k == 0 ? zq[0] : (k == D && s + 2 == br.size()) ? zq[1] : bz[(size_t)k])); }
    std::string mult = "(" + std::to_string(D + 1), vals = "(" + num(R.Y0); for (double x : in) { mult += "," + std::to_string(D); vals += "," + num(x); } mult += "," + std::to_string(D + 1) + ")"; vals += "," + num(R.Y1) + ")";
    fr = F.edge(q[0], q[1], splineCurve(F, c, D, mult + "," + vals)); }
  std::vector<int> faces;
  { Sf::Loop l; for (int k = 3; k >= 0; --k) l.push_back({eb[k], false}); faces.push_back(F.face(F.plane(at(0, 0, -1), M.dir(P3{0, 0, -1})), true, {l})); }
  faces.push_back(F.face(F.plane(at(R.X0, R.Y0, 0), M.dir(P3{0, -1, 0})), true, {Sf::Loop{{eb[0], true}, {up1, true}, {par[0], false}, {fl[0], false}, {up0, false}}}));
  faces.push_back(F.face(F.plane(at(R.X1, R.Y0, 0), M.dir(P3{1, 0, 0})), true, {Sf::Loop{{eb[1], true}, {up2, true}, {fr, false}, {up1, false}}}));
  faces.push_back(F.face(F.plane(at(R.X0, R.Y1, 0), M.dir(P3{0, 1, 0})), true, {Sf::Loop{{eb[2], true}, {up3, true}, {fl[1], true}, {par[1], true}, {up2, false}}}));
  faces.push_back(F.face(F.plane(at(R.X0, R.Y0, 0), M.dir(P3{-1, 0, 0})), true, {Sf::Loop{{eb[3], true}, {up0, true}, {lf, true}, {up3, false}}}));
  faces.push_back(F.face(F.plane(at(0, 0, 0), M.dir(P3{0, 0, 1})), true, {Sf::Loop{{fl[0], true}, {rail, true}, {fl[1], false}, {lf, false}}}));
  // the ramp: rows a = 0 .. du at x = c + a w, the heights Zr[a]; along the rail the knots kn
  std::vector<std::vector<P3>> cp((size_t)R.du + 1, std::vector<P3>(R.cx.size()));
  for (int a = 0; a <= R.du; ++a) for (size_t k = 0; k < R.cx.size(); ++k) cp[(size_t)a][k] = P3{R.cx[k] + a * R.w, gv[k], R.Zr[(size_t)a] + (a == 0 ? o.off : a == 1 ? o.lift : 0) + (a == 0 && k + 1 == R.cx.size() ? o.lastUp : 0)};
  std::string ku = "(" + std::to_string(R.du + 1) + "," + std::to_string(R.du + 1) + ")", kuv = "(0.,1.)", kv = "(4", kvv = "(" + num(R.kn.front());
  for (size_t i = 1; i + 1 < R.kn.size(); ++i) { kv += ",1"; kvv += "," + num(R.kn[i]); } kv += ",4)"; kvv += "," + num(R.kn.back()) + ")";
  int du = R.du, dv = 3; bool same = true;
  auto transposeNet = [](const std::vector<std::vector<P3>>& c) { std::vector<std::vector<P3>> t(c[0].size(), std::vector<P3>(c.size())); for (size_t a = 0; a < c.size(); ++a) for (size_t k = 0; k < c[0].size(); ++k) t[k][a] = c[a][k]; return t; };
  if (o.var & 1) { cp = transposeNet(cp); std::swap(du, dv); std::swap(ku, kv); std::swap(kuv, kvv); same = !same; }
  if (o.var & 2) { std::reverse(cp.begin(), cp.end()); same = !same; if (o.var & 1) { /* the knots of the rail turned round */ std::vector<double> k2; for (size_t i = R.kn.size(); i-- > 0;) k2.push_back(R.kn.front() + R.kn.back() - R.kn[i]); kuv = "(" + num(k2[0]); for (size_t i = 1; i < k2.size(); ++i) kuv += "," + num(k2[i]); kuv += ")"; } }
  if (o.var & 4) { for (auto& row : cp) std::reverse(row.begin(), row.end()); same = !same; if (!(o.var & 1)) { std::vector<double> k2; for (size_t i = R.kn.size(); i-- > 0;) k2.push_back(R.kn.front() + R.kn.back() - R.kn[i]); kvv = "(" + num(k2[0]); for (size_t i = 1; i < k2.size(); ++i) kvv += "," + num(k2[i]); kvv += ")"; } }
  for (auto& row : cp) for (P3& x : row) x = M.at(x);
  faces.push_back(F.face(splineSurf(F, cp, {}, du, dv, ku + "," + kv + "," + kuv + "," + kvv), same, {Sf::Loop{{par[0], true}, {fr, true}, {par[1], false}, {rail, false}}}));
  return F.solid(faces);
}
static Ramp rampOf(std::mt19937& rng, int spans, int du) {
  Ramp R; R.du = du; std::uniform_int_distribution<int> c(-4, 4), h(4, 12); R.kn.clear(); for (int i = 0; i <= spans; ++i) R.kn.push_back((double)i / spans);
  if (spans == 3) R.kn = {0, 0.25, 0.625, 1};  // (spans of other lengths)
  R.cx.clear(); for (int k = 0; k < spans + 3; ++k) R.cx.push_back(1 + c(rng) / 16.0);
  { const double hh = h(rng) / 16.0; if (du == 2) R.Zr = {0, 0, hh}; else R.Zr = {0, 0, hh / 3, hh}; }  // (z = hh t^2 across, written with degree 2 or 3: the curve in the wall x = X1 is then of degree 6 - the reader takes the curves of edges up to degree 7) R.w = 1.0 / du; R.X1 = 1.625;  // (the rows from x = c to c + 1: the wall x = X1 inside them, whatever c in [3/4, 5/4])
  return R;
}
struct NoRail { bool was; NoRail() : was(ttNoRails()) { ttNoRails() = true; } ~NoRail() { ttNoRails() = was; } };  // (the reader of before 2026-12-16)
}  // namespace railT

static void testRailKnown() {
  using namespace railT; std::printf("[a free-form surface that touches a plane along a border that is a spline of the plane (a rail): known volumes]\n");
  { const Ramp R; const double V = rampVolume(R);
    handSolid("slab whose top runs into a ramp along a cubic of one span", rampFile(R, Move()), V, 1, {{P3{0, 0, 1}, -0.5, (R.X1 - R.X0) * (R.Y1 - R.Y0) * 0.5}, {P3{0, 1, 0}, 0.5, -1}, {P3{1, 0, 0}, 1.5, -1}, {P3{1, 2, 3}, 3, -1}}); }
  { std::mt19937 rng(20261216); const Ramp R = rampOf(rng, 2, 2); const double V = rampVolume(R);
    handSolid("the same along a spline of two spans (the rail crosses a seam of the ramp's patches)", rampFile(R, Move()), V, 1, {{P3{0, 0, 1}, -0.25, (R.X1 - R.X0) * (R.Y1 - R.Y0) * 0.75}, {P3{0, 1, 0}, 0.375, -1}, {P3{1, 1, 0}, 1.5, -1}, {P3{2, 1, 3}, 3, -1}}); }
  { std::mt19937 rng(7); const Ramp R = rampOf(rng, 4, 3); const double V = rampVolume(R); RampOpt o; o.var = 5;
    handSolid("along a spline of four spans, the ramp of degree 3 across, its parameters exchanged and turned", rampFile(R, moveOf(2), o), V, 1, {{P3{1, 2, 2}, 11, -1}, {P3{0, 1, 0}, 3.5, -1}}); }
  // written out and read back: the same solid
  { const Ramp R; const Read r = readText(rampFile(R, Move())); CHECK(r.ok);
    if (r.ok) { std::string text; bool wrote = true; try { text = tbWriteStep(r.T); } catch (const BoolError& e) { wrote = false; std::printf("  written out: refused: %s\n", std::string(e.what()).substr(0, 200).c_str()); CHECK(std::string(e.stage) != "internal"); }
      if (wrote) { const Read b = readText(text); std::printf("  written out and read back: %s", b.ok ? "read" : "refused"); if (b.ok) { std::printf(", volume off by %.2g of it\n", (vol(b.T) - vol(r.T)) / vol(r.T)); CHECK(near(vol(b.T), vol(r.T), 1e-9)); } else std::printf(": %s\n", b.why.substr(0, 200).c_str()); } } }
}
static void testRailRefused() {
  using namespace railT; std::printf("[rails: what is read, what is refused as before]\n"); const Ramp R; const double V = rampVolume(R); const Move M;
  const double tol = 1e-5 * std::sqrt((R.X1 - R.X0) * (R.X1 - R.X0) + (R.Y1 - R.Y0) * (R.Y1 - R.Y0) + (1 + rampZ(R, (R.X1 - 0.875) / (R.du * R.w))) * (1 + rampZ(R, (R.X1 - 0.875) / (R.du * R.w))));
  auto show = [&](const char* name, const std::string& text, int wantRead, double rel) {  // wantRead: 1 read, 0 refused, -1 either; never a wrong solid
    const Read r = readText(text); std::printf("  %s: %s", name, r.ok ? "read" : "refused"); if (r.ok) std::printf(", volume off by %.2g of it\n", (vol(r.T) - V) / V); else std::printf(": %s\n", r.why.substr(0, 200).c_str());
    CHECK(r.why.find("THROWN (internal") != 0); if (wantRead >= 0) CHECK(r.ok == (wantRead == 1)); if (r.ok) CHECK(std::fabs(vol(r.T) - V) <= rel * V); return r; };
  { NoRail off; const Read r = show("the reader of before", rampFile(R, M), 0, 0); CHECK(r.why.find("neither a line nor a circle, on a plane") != std::string::npos); }
  { RampOpt o; o.off = 0.05 * tol; show("the border 0.05 tolerances above the plane (put into it)", rampFile(R, M, o), 1, 1e-5); }
  { RampOpt o; o.off = 0.5 * tol; const Read r = show("the border half a tolerance above the plane (no curve of the plane: as before)", rampFile(R, M, o), 0, 0); CHECK(r.why.find("neither a line nor a circle, on a plane") != std::string::npos); }
  { RampOpt o; o.lift = 0.3 * tol; show("the row next to the border 0.3 tolerances above the plane (the file's surfaces do not touch exactly: put into the plane)", rampFile(R, M, o), 1, 1e-5); }
  { RampOpt o; o.lift = 40 * tol; show("the row next to the border 40 tolerances above the plane (the surface would move too far, or no tangent edge)", rampFile(R, M, o), -1, 1e-3); }
  { Ramp L = R; L.cx = {1, 1, 1, 1}; const double VL = rampVolume(L); const Read a = readText(rampFile(L, M)); Read b; { NoRail off; b = readText(rampFile(L, M)); } CHECK(a.ok && b.ok);
    if (a.ok && b.ok) { std::printf("  the border a straight line (the way of before - no rail): read, volume off by %.2g of it; the reader of before: by %.2g\n", (vol(a.T) - VL) / VL, (vol(b.T) - VL) / VL); CHECK(near(vol(a.T), VL, 1e-9)); CHECK(vol(a.T) == vol(b.T)); } else std::printf("  the border a straight line: %s / %s\n", a.why.c_str(), b.why.c_str()); }
  // the border in the plane along a part of it only (its last span leaves the plane, beyond the solid): as before
  { std::mt19937 rng(5); Ramp P = rampOf(rng, 3, 2); P.Y1 = 0.5; RampOpt o; o.lastUp = 0.125; const double VP = rampVolume(P); const Read r = readText(rampFile(P, M, o));
    std::printf("  the border in the plane along a part of it only (the rest of it, beyond the solid, leaves the plane): %s", r.ok ? "read" : "refused"); if (r.ok) std::printf(", volume off by %.2g of it\n", (vol(r.T) - VP) / VP); else std::printf(": %s\n", r.why.substr(0, 160).c_str());
    CHECK(r.why.find("THROWN (internal") != 0); CHECK(!r.ok); CHECK(r.why.find("neither a line nor a circle, on a plane") != std::string::npos);
    const Read whole = readText(rampFile(P, M)); CHECK(whole.ok); if (whole.ok) CHECK(near(vol(whole.T), VP, 1e-9)); }
  // planes through an end of the rail (a vertex of four surfaces in a part), along the rail's plane, across the rail: cut right, or refused
  { const Read r = readText(rampFile(R, M)); CHECK(r.ok); const double cy = railX(R, R.Y0); int cut = 0, refusedN = 0; double worst = 0;
    const std::vector<std::pair<P3, double>> planes{{P3{1, 0, 1}, cy}, {P3{1, 0, 0}, cy}, {P3{1, 1, 0}, cy + R.Y0}, {P3{1, 0, -2}, cy}, {P3{0, 0, 1}, 0}, {P3{0, 1, 0}, 0.5}, {P3{1, 0, 0}, 1.0625}, {P3{0, 0, 1}, 0.0625}, {P3{0, 0, 1}, -0.0625}};
    if (r.ok) for (const auto& pl : planes) { std::array<TbSolid, 2> pc; const P3& n = pl.first;
      try { pc = tbCut(r.T, V3(Q::fromDouble(n[0]), Q::fromDouble(n[1]), Q::fromDouble(n[2])), Q::fromDouble(pl.second)); } catch (const BoolError& e) { CHECK(std::string(e.stage) != "internal"); ++refusedN; std::printf("    (%g %g %g) . x = %g: refused: %s\n", n[0], n[1], n[2], pl.second, std::string(e.what()).substr(0, 130).c_str()); continue; }
      const double a = vol(pc[0]), b = vol(pc[1]), ra = rampBelow(R, n, pl.second); ++cut; worst = std::max(worst, std::fabs(a - ra) / V); CHECK(near(a + b, V, 1e-9)); CHECK(std::fabs(a - ra) <= 2e-5 * V); }
    std::printf("  planes through an end of the rail, along its plane and near it, across it: %d cut (worst against the midpoints %.2g of the volume), %d refused\n", cut, worst, refusedN); CHECK(cut >= 3); }
  // every face turned round, in the four ways: refused (with the looks at the file, and without them)
  { const std::string text = rampFile(R, M); const int nf = flipFaceCount(text); const bool sieve0 = tbFileSieves(); int files = 0, refusedN = 0, wrong = 0;
    for (int pass = 0; pass < 2; ++pass) { tbFileSieves() = pass == 0;
      for (int k = 0; k < nf; ++k) for (int m = 0; m < 4; ++m) { if (pass == 1 && k != 5 && k != 6) continue;  // (without the looks: the two faces of the rail)
        const Read r = readText(flipFace(text, k, m)); ++files; CHECK(r.why.find("THROWN (internal") != 0); if (!r.ok) ++refusedN; else { ++wrong; std::printf("    face %d turned (%s): READ, volume %.9g\n", k, flipName(m), vol(r.T)); } } }
    tbFileSieves() = sieve0; std::printf("  every face turned round in the four ways: %d files, %d refused, %d read\n", files, refusedN, wrong); CHECK(wrong == 0); CHECK(refusedN == files); }
}
static void testRailReferees() {
  using namespace railT; std::printf("[rails: random splines, ramps, placements, parameters either way round; against Gauss' rule, the midpoints, the sums]\n"); std::mt19937 rng(20261217);
  std::uniform_int_distribution<int> comp(-8, 8), var8(0, 7); std::uniform_real_distribution<double> unit(0.2, 0.8);
  const int N = std::max(3, RANDOM_N / 2); int read = 0, cuts = 0, refusedN = 0; double worstV = 0, worstMid = 0, worstSum = 0; std::map<std::string, int> whyN;
  for (int it = 0; it < N; ++it) {
    const double t0 = now(); const int spans = 1 + it % 3, du = 2 + (it / 2) % 2; const Ramp R = rampOf(rng, spans, du); const Move M = moveOf(it % 5); RampOpt o; o.var = var8(rng);
    const Read r = readText(rampFile(R, M, o)); CHECK(r.ok); if (!r.ok) { std::printf("  ramp %d: NOT READ: %s\n", it, r.why.c_str()); continue; }
    ++read; const double s3 = M.s * M.s * M.s, V = s3 * rampVolume(R), v = vol(r.T); CHECK(near(v, V, 1e-9)); CHECK(twins(r.T) == 1); worstV = std::max(worstV, std::fabs(v - V) / V);
    for (int k = 0; k < 2; ++k) {
      P3 n{0, 0, 0}; while (lenP(n) == 0) n = P3{(double)comp(rng), (double)comp(rng), (double)comp(rng)};
      const P3 x{0.3 + 1.4 * unit(rng), 0.125 + 0.75 * unit(rng), -0.8 + unit(rng)}; const double d = std::round(dotP(n, M.at(x)) * 64 / M.s) / 64 * M.s + M.s / 128;
      std::array<TbSolid, 2> pc; try { pc = tbCut(r.T, V3(Q::fromDouble(n[0]), Q::fromDouble(n[1]), Q::fromDouble(n[2])), Q::fromDouble(d)); }
      catch (const BoolError& e) { CHECK(std::string(e.stage) != "internal"); ++refusedN; ++whyN[std::string(e.what()).substr(0, 110)]; continue; }
      P3 n0; double d0; M.back(n, d, n0, d0); const double a = vol(pc[0]), b = vol(pc[1]), ra = s3 * rampBelow(R, n0, d0); ++cuts;
      worstSum = std::max(worstSum, std::fabs(a + b - v) / V); worstMid = std::max(worstMid, std::fabs(a - ra) / V); CHECK(near(a + b, v, 1e-9)); CHECK(std::fabs(a - ra) <= 2e-5 * V);
      if (!(std::fabs(a - ra) <= 2e-5 * V)) std::printf("    ramp %d, (%g %g %g) . x = %g: below %.9g, the midpoints say %.9g\n", it, n[0], n[1], n[2], d, a, ra);
    }
    std::printf("  ramp %d: %d spans, degree %d across, placement %d, written %d: volume off by %.2g of it  (%.1f s)\n", it, spans, du, it % 5, o.var, (v - V) / V, now() - t0);
  }
  std::printf("  %d ramps read of %d (worst volume against Gauss' rule %.2g); %d cuts, %d refused; worst against the midpoints %.2g, worst sum %.2g (parts of the volume)\n", read, N, worstV, cuts, refusedN, worstMid, worstSum);
  for (const auto& kv : whyN) std::printf("    refused %d: %s\n", kv.second, kv.first.c_str());
  CHECK(read == N);
}
static void testRail() {
  try { testRailKnown(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testRailRefused(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testRailReferees(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
}
