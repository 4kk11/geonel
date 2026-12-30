// tests_tb_tangent_join.inc — two B-spline surfaces of a file that share a whole border and touch along it are read as
// ONE surface (step_tb_tangent_join.hpp, ttJoinFree; 2026-12-10). Included by tests_tb_tangent.cpp (`tests_tb_tangent join`).
//   known answers: a block under a roof of two or three patches that are joined C1 (the volume: the mean of the control
//                  heights), the rod that flares out of its cylinder with its closed surface written as two halves;
//   degenerate:    a joint with a small crease (joined) and a larger one (read as an edge, or refused), a common row
//                  that is one row only within a part of the tolerance, patches with other knots / another degree
//                  across (not joined: refused as before), the reader of before (refused);
//   referees:      the same solid written with ONE surface (read by the reader of before), the volume under the roof
//                  below a plane by a rule of midpoints (no kernel), the sum of the two parts of a cut.
namespace joinT {
struct Roof { int L = 2; std::vector<std::array<std::array<double, 3>, 3>> H; };  // H[i][a][b]: the height at x = i + a / 2, y = b / 2 (control points of patch i, degree 2 x 2)
// heights in sixteenths between 5/4 and 7/4 (the mirrored rows: above 1/4); C1 across x = 1, 2, ...: the first row of a patch is the last of the one before, its second row the mirror of that one's second
static Roof roofOf(std::mt19937& rng, int L) {
  Roof R; R.L = L; R.H.resize((size_t)L); std::uniform_int_distribution<int> h(20, 28);
  for (int i = 0; i < L; ++i) for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) {
    if (i > 0 && a == 0) R.H[(size_t)i][0][(size_t)b] = R.H[(size_t)i - 1][2][(size_t)b];
    else if (i > 0 && a == 1) R.H[(size_t)i][1][(size_t)b] = 2 * R.H[(size_t)i - 1][2][(size_t)b] - R.H[(size_t)i - 1][1][(size_t)b];
    else R.H[(size_t)i][(size_t)a][(size_t)b] = h(rng) / 16.0; }
  return R;
}
static double bern2(int k, double t) { return k == 0 ? (1 - t) * (1 - t) : k == 1 ? 2 * t * (1 - t) : t * t; }
static double roofHeight(const Roof& R, double x, double y) { int i = std::min(R.L - 1, std::max(0, (int)std::floor(x))); const double t = x - i; double z = 0; for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) z += bern2(a, t) * bern2(b, y) * R.H[(size_t)i][(size_t)a][(size_t)b]; return z; }
// the block stands on [1/2, L - 1/2] x [1/4, 3/4]: inside the roof's patches (an edge along a border of a patch is not read)
static const double RY0 = 0.25, RY1 = 0.75;
static double roofX0(const Roof&) { return 0.5; }
static double roofX1(const Roof& R) { return R.L - 0.5; }
static double bern2Int(int k, double t) { return k == 0 ? -(1 - t) * (1 - t) * (1 - t) / 3 : k == 1 ? t * t - 2 * t * t * t / 3 : t * t * t / 3; }  // an antiderivative
static double roofVolume(const Roof& R) { double v = 0;
  for (int i = 0; i < R.L; ++i) { const double t0 = std::max(0.0, roofX0(R) - i), t1 = std::min(1.0, roofX1(R) - i); if (!(t0 < t1)) continue;
    for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) v += R.H[(size_t)i][(size_t)a][(size_t)b] * (bern2Int(a, t1) - bern2Int(a, t0)) * (bern2Int(b, RY1) - bern2Int(b, RY0)); }
  return v; }
// the control values of the piece [t0, t1] of a parabola with the control values c (its blossom)
static std::array<double, 3> sub2(const std::array<double, 3>& c, double t0, double t1) { auto bl = [&](double s, double t) { return c[0] * (1 - s) * (1 - t) + c[1] * ((1 - s) * t + s * (1 - t)) + c[2] * s * t; }; return {bl(t0, t0), bl(t0, t1), bl(t1, t1)}; }
// the volume of the part of the block under the roof with n . x < d: a rule of midpoints over the floor (no kernel)
static double roofBelow(const Roof& R, const P3& n, double d) {
  const double X0 = roofX0(R), X1 = roofX1(R); const int NX = (int)(1200 * (X1 - X0)), NY = 600; double v = 0;
  for (int i = 0; i < NX; ++i) for (int j = 0; j < NY; ++j) { const double x = X0 + (i + 0.5) * (X1 - X0) / NX, y = RY0 + (j + 0.5) * (RY1 - RY0) / NY, h = roofHeight(R, x, y), c = d - n[0] * x - n[1] * y;  // n_z z < c, 0 <= z <= h
    double len; if (std::fabs(n[2]) < 1e-14) len = c > 0 ? h : 0; else { const double z0 = c / n[2]; len = n[2] > 0 ? std::min(h, std::max(0.0, z0)) : h - std::min(h, std::max(0.0, z0)); }
    v += len; }
  return v * (X1 - X0) * (RY1 - RY0) / NX / NY;
}
struct RoofOpt { bool one = false; std::vector<int> var; double kink = 0, rowOff = 0; bool elevV = false, elevU = false; };  // var[i]: bit 0 the patch's parameters exchanged, bit 1 u turned round, bit 2 v turned round  // kink: added to the second row of patch 1; rowOff: added to the first row of patch 1; elevV / elevU: patch 1 written with degree 3 along / across the joint
static std::string roofFile(const Roof& R, const Move& M, const RoofOpt& o = RoofOpt()) {
  Sf F; const int L = R.L; auto at = [&](double x, double y, double z) { return M.at(P3{x, y, z}); };
  const double X0 = roofX0(R), X1 = roofX1(R), ys[2] = {RY0, RY1}; const double kk = o.one ? 0 : o.kink;
  auto Hk = [&](int i, int a, int b) { return R.H[(size_t)i][(size_t)a][(size_t)b] + (i == 1 && a == 1 ? kk : 0); };  // (the heights of the edges: of the surfaces as they are written, but for rowOff)
  auto alongX = [&](int i, double y) { std::array<double, 3> c{0, 0, 0}; for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) c[(size_t)a] += bern2(b, y) * Hk(i, a, b); return c; };  // the parabola y = const of patch i
  auto alongY = [&](int i, double t) { std::array<double, 3> c{0, 0, 0}; for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) c[(size_t)b] += bern2(a, t) * Hk(i, a, b); return c; };  // the parabola x = i + t of patch i
  // the sections x = xs[0] < ... < xs[L]: the two walls and the joints between them
  std::vector<double> xs{X0}; for (int i = 1; i < L; ++i) xs.push_back(i); xs.push_back(X1);
  auto crossAt = [&](int k) { const int i = k == 0 ? 0 : k == L ? L - 1 : k; const double t = xs[(size_t)k] - i; return sub2(alongY(i, t), RY0, RY1); };
  const double bx[4] = {X0, X1, X1, X0}, by[4] = {RY0, RY0, RY1, RY1}; int vb[4], vt[4], up[4], eb[4];
  std::vector<std::array<int, 2>> tv((size_t)L + 1);
  for (int k = 0; k <= L; ++k) { const std::array<double, 3> c = crossAt(k); for (int j = 0; j < 2; ++j) tv[(size_t)k][(size_t)j] = F.vertex(at(xs[(size_t)k], ys[j], c[(size_t)(2 * j)])); }
  for (int k = 0; k < 4; ++k) { const int sec = bx[k] > X0 ? L : 0, j = by[k] > RY0 ? 1 : 0; vb[k] = F.vertex(at(bx[k], by[k], 0)); vt[k] = tv[(size_t)sec][(size_t)j]; const double h = crossAt(sec)[(size_t)(2 * j)]; up[k] = F.edge(vb[k], vt[k], F.line(at(bx[k], by[k], 0), at(bx[k], by[k], h))); }
  for (int k = 0; k < 4; ++k) { const int j = (k + 1) % 4; eb[k] = F.edge(vb[k], vb[j], F.line(at(bx[k], by[k], 0), at(bx[j], by[j], 0))); }
  std::vector<std::array<int, 2>> ty((size_t)L); std::vector<int> cross((size_t)L + 1, -1);
  for (int i = 0; i < L; ++i) for (int j = 0; j < 2; ++j) { const double t0 = xs[(size_t)i] - i, t1 = xs[(size_t)i + 1] - i; const std::array<double, 3> c = sub2(alongX(i, ys[j]), t0, t1);
    ty[(size_t)i][(size_t)j] = F.edge(tv[(size_t)i][(size_t)j], tv[(size_t)i + 1][(size_t)j], F.bezier({at(xs[(size_t)i], ys[j], c[0]), at(0.5 * (xs[(size_t)i] + xs[(size_t)i + 1]), ys[j], c[1]), at(xs[(size_t)i + 1], ys[j], c[2])})); }
  for (int k = 0; k <= L; ++k) if (!o.one || k == 0 || k == L) { const std::array<double, 3> c = crossAt(k); cross[(size_t)k] = F.edge(tv[(size_t)k][0], tv[(size_t)k][1], F.bezier({at(xs[(size_t)k], RY0, c[0]), at(xs[(size_t)k], 0.5 * (RY0 + RY1), c[1]), at(xs[(size_t)k], RY1, c[2])})); }
  std::vector<int> faces;
  { Sf::Loop l; for (int k = 3; k >= 0; --k) l.push_back({eb[k], false}); faces.push_back(F.face(F.plane(at(0, 0, 0), M.dir(P3{0, 0, -1})), true, {l})); }
  { Sf::Loop l{{eb[0], true}, {up[1], true}}; for (int i = L - 1; i >= 0; --i) l.push_back({ty[(size_t)i][0], false}); l.push_back({up[0], false}); faces.push_back(F.face(F.plane(at(X0, RY0, 0), M.dir(P3{0, -1, 0})), true, {l})); }
  { const Sf::Loop l{{eb[1], true}, {up[2], true}, {cross[(size_t)L], false}, {up[1], false}}; faces.push_back(F.face(F.plane(at(X1, RY0, 0), M.dir(P3{1, 0, 0})), true, {l})); }
  { Sf::Loop l{{eb[2], true}, {up[3], true}}; for (int i = 0; i < L; ++i) l.push_back({ty[(size_t)i][1], true}); l.push_back({up[2], false}); faces.push_back(F.face(F.plane(at(X0, RY1, 0), M.dir(P3{0, 1, 0})), true, {l})); }
  { const Sf::Loop l{{eb[3], true}, {up[0], true}, {cross[0], true}, {up[3], false}}; faces.push_back(F.face(F.plane(at(X0, RY0, 0), M.dir(P3{-1, 0, 0})), true, {l})); }
  if (o.one) {  // one surface: rows at x = 0, 1/2, 1, 3/2, ... with knots of multiplicity 2 at 1, 2, ...
    std::vector<std::vector<P3>> cp; for (int i = 0; i < L; ++i) for (int a = (i ? 1 : 0); a < 3; ++a) { std::vector<P3> row; for (int b = 0; b < 3; ++b) row.push_back(at(i + a / 2.0, b / 2.0, R.H[(size_t)i][(size_t)a][(size_t)b])); cp.push_back(row); }
    std::string mult = "(3", vals = "(0."; for (int i = 1; i < L; ++i) { mult += ",2"; vals += "," + std::to_string(i) + "."; } mult += ",3)"; vals += "," + std::to_string(L) + ".)";
    Sf::Loop l; for (int i = 0; i < L; ++i) l.push_back({ty[(size_t)i][0], true}); l.push_back({cross[(size_t)L], true}); for (int i = L - 1; i >= 0; --i) l.push_back({ty[(size_t)i][1], false}); l.push_back({cross[0], false});
    faces.push_back(F.face(splineSurf(F, cp, {}, 2, 2, mult + ",(3,3)," + vals + ",(0.,1.)"), true, {l}));
    return F.solid(faces); }
  for (int i = 0; i < L; ++i) {
    std::vector<std::vector<double>> h(3, std::vector<double>(3)); for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) h[(size_t)a][(size_t)b] = R.H[(size_t)i][(size_t)a][(size_t)b] + (i == 1 && a == 1 ? o.kink : 0) + (i == 1 && a == 0 ? o.rowOff : 0);
    std::vector<std::vector<P3>> cp(3, std::vector<P3>(3)); for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) cp[(size_t)a][(size_t)b] = P3{i + a / 2.0, b / 2.0, h[(size_t)a][(size_t)b]};
    int du = 2, dv = 2;
    auto elevRows = [](const std::vector<std::vector<P3>>& c) { std::vector<std::vector<P3>> r(4, std::vector<P3>(c[0].size())); for (size_t b = 0; b < c[0].size(); ++b) for (int k = 0; k < 3; ++k) { r[0][b][(size_t)k] = c[0][b][(size_t)k]; r[1][b][(size_t)k] = (c[0][b][(size_t)k] + 2 * c[1][b][(size_t)k]) / 3; r[2][b][(size_t)k] = (2 * c[1][b][(size_t)k] + c[2][b][(size_t)k]) / 3; r[3][b][(size_t)k] = c[2][b][(size_t)k]; } return r; };
    auto transposeNet = [](const std::vector<std::vector<P3>>& c) { std::vector<std::vector<P3>> r(c[0].size(), std::vector<P3>(c.size())); for (size_t a = 0; a < c.size(); ++a) for (size_t b = 0; b < c[0].size(); ++b) r[b][a] = c[a][b]; return r; };
    if (i == 1 && o.elevU) { cp = elevRows(cp); du = 3; }
    if (i == 1 && o.elevV) { cp = transposeNet(elevRows(transposeNet(cp))); dv = 3; }
    const int var = i < (int)o.var.size() ? o.var[(size_t)i] : 0; bool same = true;
    if (var & 1) { cp = transposeNet(cp); std::swap(du, dv); same = !same; }
    if (var & 2) { std::reverse(cp.begin(), cp.end()); same = !same; }
    if (var & 4) { for (auto& r : cp) std::reverse(r.begin(), r.end()); same = !same; }
    for (auto& r : cp) for (P3& x : r) x = M.at(x);
    const std::string knots = "(" + std::to_string(du + 1) + "," + std::to_string(du + 1) + "),(" + std::to_string(dv + 1) + "," + std::to_string(dv + 1) + "),(0.,1.),(0.,1.)";
    const Sf::Loop l{{ty[(size_t)i][0], true}, {cross[(size_t)i + 1], true}, {ty[(size_t)i][1], false}, {cross[(size_t)i], false}};
    faces.push_back(F.face(splineSurf(F, cp, {}, du, dv, knots), same, {l})); }
  return F.solid(faces);
}
// The rod of flareFile with its closed free-form surface written as two halves (the half turns 0 - 180 and 180 - 360
// degrees): they share both of their borders along the axis' half planes. off: the second half's radii larger by that much.
static std::string flareHalvesFile(const Move& M = Move(), double off = 0) {
  Sf F; const double pr[3] = {1, 1, 1.25}, pz[3] = {1, 1.5, 2};
  const int v0 = F.vertex(M.at(P3{1, 0, 0})); const int c0 = F.edge(v0, v0, F.circle(M.at(P3{0, 0, 0}), M.dir(P3{0, 0, 1}), M.dir(P3{1, 0, 0}), M.s));
  int vx[2][2], half[2][2], seam[2];  // vx[level][side]: at z = 1 / 2, at the angle 0 / 180; half[level][k]: the half circle from side k on
  for (int lv = 0; lv < 2; ++lv) for (int sd = 0; sd < 2; ++sd) vx[lv][sd] = F.vertex(M.at(P3{(sd ? -1 : 1) * pr[2 * lv], 0, pz[2 * lv]}));
  for (int lv = 0; lv < 2; ++lv) for (int k = 0; k < 2; ++k) half[lv][k] = F.edge(vx[lv][k], vx[lv][1 - k], F.circle(M.at(P3{0, 0, pz[2 * lv]}), M.dir(P3{0, 0, 1}), M.dir(P3{1, 0, 0}), M.s * pr[2 * lv]));
  for (int sd = 0; sd < 2; ++sd) { const double g = sd ? -1 : 1; seam[sd] = F.edge(vx[0][sd], vx[1][sd], F.bezier({M.at(P3{g * pr[0], 0, pz[0]}), M.at(P3{g * pr[1], 0, pz[1]}), M.at(P3{g * pr[2], 0, pz[2]})})); }
  std::vector<int> faces;
  faces.push_back(F.face(F.plane(M.at(P3{0, 0, 0}), M.dir(P3{0, 0, -1})), true, {Sf::Loop{{c0, false}}}));
  faces.push_back(F.face(F.cylinder(M.at(P3{0, 0, 0}), M.dir(P3{0, 0, 1}), M.s), true, {Sf::Loop{{c0, true}}, Sf::Loop{{half[0][1], false}, {half[0][0], false}}}));
  const double w = std::sqrt(0.5), cx[9] = {1, 1, 0, -1, -1, -1, 0, 1, 1}, cy[9] = {0, 1, 1, 1, 0, -1, -1, -1, 0};
  for (int k = 0; k < 2; ++k) { std::vector<std::vector<P3>> cp(5, std::vector<P3>(3)); std::vector<std::vector<double>> W(5, std::vector<double>(3));
    for (int i = 0; i < 5; ++i) for (int j = 0; j < 3; ++j) { const double r = pr[j] + (k ? off : 0); cp[(size_t)i][(size_t)j] = M.at(P3{r * cx[4 * k + i], r * cy[4 * k + i], pz[j]}); W[(size_t)i][(size_t)j] = i % 2 ? w : 1.0; }
    faces.push_back(F.face(splineSurf(F, cp, W, 2, 2, "(3,2,3),(3,3),(0.,1.,2.),(0.,1.)"), true, {Sf::Loop{{half[0][k], true}, {seam[1 - k], true}, {half[1][k], false}, {seam[k], false}}})); }
  faces.push_back(F.face(F.plane(M.at(P3{0, 0, 2}), M.dir(P3{0, 0, 1})), true, {Sf::Loop{{half[1][0], true}, {half[1][1], true}}}));
  return F.solid(faces);
}
struct Apart { bool was; Apart() : was(ttKeepFreeFormApart()) { ttKeepFreeFormApart() = true; } ~Apart() { ttKeepFreeFormApart() = was; } };  // (the reader of before 2026-12-10)
static int jointsOf(const std::string& text) { const std::vector<LooseBrep> bs = readStep(text); double lo[3], hi[3]; if (bs.size() != 1 || !tbBoxOfBrep(bs[0], lo, hi)) return -1; LooseBrep one; return ttJoinFree(bs[0], 1e-5 * std::sqrt((hi[0] - lo[0]) * (hi[0] - lo[0]) + (hi[1] - lo[1]) * (hi[1] - lo[1]) + (hi[2] - lo[2]) * (hi[2] - lo[2])), one); }
}  // namespace joinT

static void testJoinKnown() {
  using namespace joinT; std::printf("[two B-spline surfaces that share a border and touch along it are one surface: known volumes]\n"); std::mt19937 rng(20261210);
  { const Roof R = roofOf(rng, 2); const double V = roofVolume(R);  // (the planes of the cuts: not through the joint x = 1 - a seam of the patches)
    handSolid("block under a roof of two patches joined C1", roofFile(R, Move()), V, 0, {{P3{0, 0, 1}, 0.5, 0.25}, {P3{0, 1, 0}, 0.5, -1}, {P3{1, 0, 0}, 0.75, -1}, {P3{1, 1, 0}, 1.625, -1}, {P3{1, 2, 3}, 4, -1}});
    CHECK(jointsOf(roofFile(R, Move())) == 1); }
  { const Roof R = roofOf(rng, 3); const double V = roofVolume(R); RoofOpt o; o.var = {5, 2, 7};
    handSolid("block under a roof of three patches, each written with its parameters another way round", roofFile(R, Move(), o), V, 0, {{P3{0, 0, 1}, 0.5, 0.5}, {P3{0, 1, 0}, 0.375, -1}, {P3{1, 0, 0}, 1.5, -1}, {P3{2, 1, 1}, 5, -1}});
    CHECK(jointsOf(roofFile(R, Move(), o)) == 2); }
  { KeepFree keep; const double V = flareVolume();
    handSolid("rod that flares out of its cylinder, the closed free-form surface written as two halves (two borders in common: closed again)", flareHalvesFile(), V, 1,
              {{P3{3, 1, 0}, 0, V / 2}, {P3{0, 0, 1}, 1.5, flareVolume(1.5)}, {P3{0, 0, 1}, 0.5, flareVolume(0.5)}, {P3{2, 1, 3}, 4.5, -1}});
    CHECK(jointsOf(flareHalvesFile()) == 1);
    const Read one = readText(flareFile()), two = readText(flareHalvesFile()); CHECK(one.ok && two.ok);
    if (one.ok && two.ok) { std::printf("  the same rod with one closed surface: volume %.15f, with two halves %.15f\n", vol(one.T), vol(two.T)); CHECK(near(vol(one.T), vol(two.T), 1e-12)); CHECK(tbCounts(one.T).faces == tbCounts(two.T).faces); } }
}
static void testJoinRefused() {
  using namespace joinT; std::printf("[joined surfaces: what is joined, what is left as it was]\n"); std::mt19937 rng(77); const Roof R = roofOf(rng, 2); const double V = roofVolume(R);
  // never a wrong solid: refused, or read with the volume of the shape that the file describes
  const double creaseShare = (bern2Int(1, 0.5) - bern2Int(1, 0)) * (bern2Int(0, RY1) - bern2Int(0, RY0) + bern2Int(1, RY1) - bern2Int(1, RY0) + bern2Int(2, RY1) - bern2Int(2, RY0));  // (the second row of patch 1 higher by k: k times the integral of its Bernstein polynomial over the block)
  auto show = [&](const char* name, const std::string& text, double Vx, int wantJoints, int wantRead) {  // wantRead: 1 read, 0 refused, -1 either
    const int j = jointsOf(text); const Read r = readText(text);
    std::printf("  %s: %d joint(s); %s", name, j, r.ok ? "read" : "refused"); if (r.ok) std::printf(", volume off by %.2g of it\n", (vol(r.T) - Vx) / Vx); else std::printf(": %s\n", r.why.substr(0, 230).c_str());
    CHECK(j == wantJoints); if (wantRead >= 0) CHECK(r.ok == (wantRead == 1)); if (r.ok) CHECK(near(vol(r.T), Vx, 1e-6)); return r; };
  { Apart apart; const Read r = readText(roofFile(R, Move())); CHECK(!r.ok); CHECK(r.why.find("between two free-form surfaces") != std::string::npos); std::printf("  the reader of before: %s\n", r.ok ? "READ" : r.why.substr(0, 120).c_str()); }
  { RoofOpt o; o.kink = 1.0 / 512; show("a crease of a part of a degree along the joint (the two still touch within a degree)", roofFile(R, Move(), o), V + o.kink * creaseShare, 1, -1); }  // (joined; the vertices on the crease of the one surface are refused today: read or refused, never wrong)  // (the second row of patch 1 higher by k: its three control heights, a ninth of the volume each)
  { RoofOpt o; o.kink = 1.0 / 8; show("a crease of several degrees (no tangent edge: an edge like any other)", roofFile(R, Move(), o), V + o.kink * creaseShare, 0, -1); }
  { const double tol = 1e-5 * std::sqrt(4 + 1 + 4.0); RoofOpt o; o.rowOff = 0.004 * tol; show("the common row written twice, 0.004 tolerances apart (one row: the first surface's)", roofFile(R, Move(), o), V, 1, 1);
    o.rowOff = 0.5 * tol; show("the common row written twice, half a tolerance apart (two rows: not joined)", roofFile(R, Move(), o), V, 0, -1); }
  { RoofOpt o; o.elevV = true; const Read r = show("the second patch of degree 3 along the joint (another row for the same curve: not joined)", roofFile(R, Move(), o), V, 0, 0); CHECK(r.why.find("between two free-form surfaces") != std::string::npos); }
  { RoofOpt o; o.elevU = true; const Read r = show("the second patch of degree 3 across the joint (no degree is raised: not joined)", roofFile(R, Move(), o), V, 0, 0); CHECK(r.why.find("between two free-form surfaces") != std::string::npos); }
  { KeepFree keep; const Read r = show("the rod of two halves, the second half's radii off by a thousandth (its borders are not the first half's)", flareHalvesFile(Move(), 1e-3), flareVolume(), 0, 0); (void)r; }
  // a plane along the joint: a seam of the patches of the one surface - refused or right, never wrong
  { const Read r = readText(roofFile(R, Move())); CHECK(r.ok);
    if (r.ok) { std::string why; std::array<TbSolid, 2> p; bool cut = true; try { p = tbCut(r.T, v3(q(1), q(0), q(0)), q(1)); } catch (const BoolError& e) { cut = false; why = e.what(); CHECK(std::string(e.stage) != "internal"); }
      if (cut) { CHECK(near(vol(p[0]) + vol(p[1]), V, 1e-9)); double a = 0; for (int ia = 0; ia < 3; ++ia) for (int ib = 0; ib < 3; ++ib) a += R.H[0][(size_t)ia][(size_t)ib] * (bern2Int(ia, 1) - bern2Int(ia, 0.5)) * (bern2Int(ib, RY1) - bern2Int(ib, RY0)); CHECK(near(vol(p[0]), a, 1e-9)); std::printf("  the plane of the joint: cut, the parts %.12f + %.12f\n", vol(p[0]), vol(p[1])); }
      else std::printf("  the plane of the joint: refused: %s\n", why.substr(0, 160).c_str()); } }
}
static void testJoinReferees() {
  using namespace joinT; std::printf("[joined surfaces: random roofs, placements, parameters either way round; against one surface, the midpoints, the sums]\n"); std::mt19937 rng(20261211);
  std::uniform_int_distribution<int> comp(-8, 8), var8(0, 7); std::uniform_real_distribution<double> unit(0.2, 0.8);
  const int N = std::max(3, RANDOM_N / 2); int read = 0, cuts = 0, refusedN = 0; double worstOne = 0, worstMid = 0, worstSum = 0; std::map<std::string, int> whyN;
  for (int it = 0; it < N; ++it) {
    const double t0 = now(); const int L = 2 + it % 2; const Roof R = roofOf(rng, L); const Move M = moveOf(it % 5); RoofOpt o; for (int i = 0; i < L; ++i) o.var.push_back(var8(rng));
    const std::string text = roofFile(R, M, o); const Read r = readText(text); CHECK(r.ok); if (!r.ok) { std::printf("  roof %d: NOT READ: %s\n", it, r.why.c_str()); continue; }
    ++read; const double s3 = M.s * M.s * M.s, V = s3 * roofVolume(R), v = vol(r.T); CHECK(near(v, V, 1e-9)); CHECK(twins(r.T) == 0); CHECK(jointsOf(text) == L - 1);
    RoofOpt o1; o1.one = true; const Read one = readText(roofFile(R, M, o1)); CHECK(one.ok);
    if (one.ok) { worstOne = std::max(worstOne, std::fabs(vol(one.T) - v) / V); CHECK(near(vol(one.T), v, 1e-12)); CHECK(tbCounts(one.T).faces == tbCounts(r.T).faces); CHECK(tbCounts(one.T).edges == tbCounts(r.T).edges); }
    for (int k = 0; k < 3; ++k) {
      P3 n{0, 0, 0}; while (lenP(n) == 0) n = P3{(double)comp(rng), (double)comp(rng), (double)comp(rng)};
      const P3 x{0.5 + (L - 1) * unit(rng), 0.25 + 0.5 * unit(rng), 1.2 * unit(rng)}; const double d = std::round(dotP(n, M.at(x)) * 64 / M.s) / 64 * M.s + M.s / 128;
      std::array<TbSolid, 2> pc; try { pc = tbCut(r.T, V3(Q::fromDouble(n[0]), Q::fromDouble(n[1]), Q::fromDouble(n[2])), Q::fromDouble(d)); }
      catch (const BoolError& e) { CHECK(std::string(e.stage) != "internal"); ++refusedN; ++whyN[std::string(e.what()).substr(0, 110)]; continue; }
      P3 n0; double d0; M.back(n, d, n0, d0); const double a = vol(pc[0]), b = vol(pc[1]), ra = s3 * roofBelow(R, n0, d0); ++cuts;
      worstSum = std::max(worstSum, std::fabs(a + b - v) / V); worstMid = std::max(worstMid, std::fabs(a - ra) / V); CHECK(near(a + b, v, 1e-9)); CHECK(std::fabs(a - ra) <= 2e-5 * V);
      if (!(std::fabs(a - ra) <= 2e-5 * V)) std::printf("    roof %d, (%g %g %g) . x = %g: below %.9g, the midpoints say %.9g\n", it, n[0], n[1], n[2], d, a, ra);
      if (one.ok) { try { const std::array<TbSolid, 2> p1 = tbCut(one.T, V3(Q::fromDouble(n[0]), Q::fromDouble(n[1]), Q::fromDouble(n[2])), Q::fromDouble(d)); CHECK(near(vol(p1[0]), a, 1e-12)); } catch (const BoolError& e) { CHECK(std::string(e.stage) != "internal"); } }
    }
    std::printf("  roof %d: %d patches, placement %d, volume off by %.2g of it  (%.1f s)\n", it, L, it % 5, (v - V) / V, now() - t0);
  }
  std::printf("  %d roofs read of %d; %d cuts, %d refused; worst against the one surface %.2g, against the midpoints %.2g, worst sum %.2g (parts of the volume)\n", read, N, cuts, refusedN, worstOne, worstMid, worstSum);
  for (const auto& kv : whyN) std::printf("    refused %d: %s\n", kv.second, kv.first.c_str());
  CHECK(read == N); CHECK(cuts >= N);
}
static void testJoin() {
  try { testJoinKnown(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testJoinRefused(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
  try { testJoinReferees(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL: %s\n", e.what()); }
}
