// tb_tool_step — one solid of a STEP file and a TOOL that digs into it (a hole, a notch, a ball, a moved copy of
// itself): one Boolean of the two (tb_boolean.hpp), in a process of its own. The measure of "a tool bites into a part"
// (docs/REALCORPUS.md, "食い込む演算"; docs/DECISIONS.md 2026-12-21). Prints one line of JSON. The file is only read as text.
//
//   tb_tool_step probe <file> <k> [noflat]
//       the box of the solid, a point inside it (the first of a fixed table of 16 points of the box that tbPointInSolid
//       tells to be inside), and what the flush tools need: a flat face in a plane across a coordinate axis with a point
//       where the solid is on one side of it, and a cylinder with a face whose axis is along a coordinate axis.
//   tb_tool_step run <file> <k> <tool> <op> <anchor> <feat> [--a <path>] [--b <path>] [--r <path>]
//       op: 0 solid u tool, 1 solid n tool, 2 solid - tool.  anchor: "x,y,z", the point `probe` told ("-": the first of the table).
//       (a thin solid with none of the 16 points inside: `probe` then tries points just under its faces.)
//       feat: "-" or what `probe` told for the flush tools ("surf,cand,sign" for fb0 / fb1, "surf" for fc0 / fc1 / fc2).
//       --a / --b / --r: the solid, the tool and the result written as STEP files (tb_step_out.hpp), for Rhino to judge.
//   tools (every length is a part of the box of the solid's edge points, lo..hi, e = hi - lo, m = the smallest of e,
//   snapped to a grid of 2^-16 of the largest of e; P = the anchor):
//     cx cy cz  a cylinder through P along x / y / z, radius 13/64 of the smaller of the two other sides, through the whole box
//     co        a cylinder through P along R ez, radius 13/64 m, through the whole box (R: 3-4-5 about z, then 5-12-13 about x)
//     bc        a box from outside the corner of the box nearest to P up to P
//     be        a box along the longest side of the box (beyond both ends), in the two other directions as bc
//     bf        a pocket: from outside the face of the box nearest to P up to P, round P in the two other directions
//     br        a block turned by R, through P: 11/32 m by 17/32 m across, through the whole box along R ez
//     s0 s1     a ball round P, radius 19/64 m and 45/64 m
//     m0 m1     a copy of the solid itself, moved (m1: and turned) - the two variants of tools/tb/tb_bool_step.cpp `moved`
//     fb0 fb1   a box with one face IN the plane of a flat face of the solid: into the solid (fb0), away from it (fb1)
//     fc0 fc1 fc2  a cylinder with the AXIS of a cylinder of the solid: 3/2 of its radius, 1/2, and the same radius
//   TB_ASK="x,y,z;x,y,z;...": after the Boolean, every such point is asked of the solid, the tool and the result
//   (tbPointInSolid, exact for the double given): "asked": [[in solid, in tool, in result], ...] - to judge points on
//   which Rhino's IsPointInside disagrees (tools/tb/tb_tool_corpus.py points).
//   TB_POINTS=n: the referee by points of tools/tb/tb_bool_step.cpp (n random rational points asked of the two operands and
//   of the result; it stops after TB_POINTS_LIMIT seconds, default 20).  TB_TOOL_LIMIT=s (default 90): reading the solid and the Boolean together may
//   take s seconds; then the process prints "status": "timeout" and ends. Making the tool has the same limit of its own
//   ("status": "tool timeout": a moved copy of a large solid is built and proved anew). Writing files and the referee are not counted.
//
// build (Windows, llvm-mingw):
//   clang++ -std=c++17 -O2 -Iinclude tools/tb/tb_tool_step.cpp -o build/tb_tool_step.exe -Wl,--stack,8388608
#include "geonel/exact/tb_step_out.hpp"
#include "geonel/exact/step_tb_tangent.hpp"
#include "geonel/exact/tb_boolean.hpp"
#include "geonel/exact/tb_any.hpp"
#include "geonel/exact/ops.hpp"
#include "geonel/exact/nurbs_csg.hpp"
#include "geonel/exact/tb_mesh.hpp"
#include <atomic>
#include <chrono>
#include <cstring>
#include <fstream>
#include <sstream>
#include <thread>
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wunused-function"
namespace pairout {  // (readSolid, sizeOf, moveOf, readMoved, samePlanes, measure of tools/tb/tb_bool_step.cpp; writeOne of tools/tb/tb_pair_out.cpp)
#include "tb_pair_out.cpp"
}
#pragma GCC diagnostic pop
using namespace geonel::exact;
namespace pairtool = pairout::pairtool;
using pairtool::esc; using pairtool::now; using pairout::writeOne;

static Q q(long long a, long long b = 1) { return Q(BigInt(a), BigInt(b)); }
static const V3 EX(Q(1), Q(0), Q(0)), EY(Q(0), Q(1), Q(0)), EZ(Q(0), Q(0), Q(1));
typedef std::array<double, 3> P3;
static P3 d3(const V3& v) { return {v[0].toDouble(), v[1].toDouble(), v[2].toDouble()}; }
static const double PI = std::acos(-1.0);

// ---- the limit of time: reading and the Boolean (the armed stretches) together
static std::atomic<double> g_used{0}, g_seg{-1}, g_limit{90}, g_tool{-1};  // g_tool: since when the tool is being made (-1: not now)
static void arm() { g_seg = now(); }
static void disarm() { const double s = g_seg; if (s >= 0) { g_used = g_used + (now() - s); g_seg = -1; } }
static void watch() {
  for (;;) { std::this_thread::sleep_for(std::chrono::milliseconds(50)); const double s = g_seg;
    const double tl = g_tool; if (tl >= 0 && now() - tl > g_limit) { std::printf(", \"status\": \"tool timeout\", \"limit\": %g}\n", (double)g_limit); std::fflush(stdout); std::_Exit(0); }
    if (s >= 0 && g_used + (now() - s) > g_limit) { std::printf(", \"status\": \"timeout\", \"limit\": %g}\n", (double)g_limit); std::fflush(stdout); std::_Exit(0); } }
}

// ---- the solids of the tools (as tools/tb/tb_attack37.cpp and tests/exact/tests_tb_boolean.cpp make them)
static NurbsCurve circleAt(const V3& c, const V3& e1, const V3& e2, const Q& r) {
  const long long X[9] = {1, 1, 0, -1, -1, -1, 0, 1, 1}, Y[9] = {0, 1, 1, 1, 0, -1, -1, -1, 0}, W[9] = {1, 1, 2, 2, 4, 4, 8, 8, 16};
  std::vector<V3> p; std::vector<Q> w; for (int i = 0; i < 9; ++i) { p.push_back(c + e1 * (r * q(X[i])) + e2 * (r * q(Y[i]))); w.push_back(q(W[i])); }
  std::vector<Q> k; for (int x : {0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4}) k.push_back(q(x));
  return NurbsCurve::make(2, k, p, w);
}
static int signFrom(const std::vector<BezierPatch>& S, const P3& in) {
  const tb_detail::PatchD D(S[0]); double X[3], Xu[3], Xv[3]; D.eval(0.4, 0.6, X, Xu, Xv);
  const double N[3] = {Xu[1] * Xv[2] - Xu[2] * Xv[1], Xu[2] * Xv[0] - Xu[0] * Xv[2], Xu[0] * Xv[1] - Xu[1] * Xv[0]};
  return N[0] * (X[0] - in[0]) + N[1] * (X[1] - in[1]) + N[2] * (X[2] - in[2]) > 0 ? 1 : -1;
}
static std::vector<P3> circlePts(const P3& c, const P3& e1, const P3& e2, double r, int n = 64) {
  std::vector<P3> g; for (int i = 0; i < n; ++i) { const double t = 2 * PI * i / n, cs = r * std::cos(t), sn = r * std::sin(t); g.push_back({c[0] + cs * e1[0] + sn * e2[0], c[1] + cs * e1[1] + sn * e2[1], c[2] + cs * e1[2] + sn * e2[2]}); }
  return g;
}
static TbSpecEdge closedEdge(int f0, int f1, int s0, int s1, const std::vector<P3>& g) { TbSpecEdge e; e.f0 = f0; e.f1 = f1; e.side0 = s0; e.side1 = s1; e.guide = g; return e; }
// the cylinder of radius r round the line through c along a, between the heights h0 and h1 from c; (e1, e2, a): unit vectors, right-handed
static TbSolid tbCylinderDir(const V3& c, const V3& a, const V3& e1, const V3& e2, const Q& r, const Q& h0, const Q& h1) {
  TbSpec sp; const double rd = r.toDouble();
  sp.surfaces.push_back(extrude(circleAt(c + a * (h0 - r), e1, e2, r), a * (h1 - h0 + r * q(2))).patches());
  sp.surfaces.push_back({tbPlane(a, dot(a, c) + h0, c + a * h0, 3 * rd, 1)}); sp.surfaces.push_back({tbPlane(a, dot(a, c) + h1, c + a * h1, 3 * rd, 2)});
  const int sg = signFrom(sp.surfaces[0], d3(c + a * ((h0 + h1) * q(1, 2))));
  sp.faces = {{0, sg}, {1, -1}, {2, 1}}; sp.tol = 1e-7 * rd;
  sp.edges.push_back(closedEdge(0, 1, 1, -sg, circlePts(d3(c + a * h0), d3(e1), d3(e2), rd)));
  sp.edges.push_back(closedEdge(0, 2, -1, -sg, circlePts(d3(c + a * h1), d3(e1), d3(e2), rd)));
  return tbBuild(sp);
}
static TbSolid tbBall(const V3& c, const Q& r) {  // a whole ball: one face without edges
  const long long X[5] = {0, 1, 1, 1, 0}, Z[5] = {-1, -1, 0, 1, 1}, W[5] = {1, 1, 2, 2, 4};
  std::vector<V3> p; std::vector<Q> w; for (int i = 0; i < 5; ++i) { p.push_back(c + EX * (r * q(X[i])) + EZ * (r * q(Z[i]))); w.push_back(q(W[i])); }
  std::vector<Q> k; for (int x : {0, 0, 0, 1, 1, 2, 2, 2}) k.push_back(q(x));
  TbSpec sp; sp.surfaces.push_back(revolve(NurbsCurve::make(2, k, p, w), c, EZ).patches()); sp.faces = {{0, signFrom(sp.surfaces[0], d3(c))}}; return tbBuild(sp);
}
static TbSolid tbBlock(const V3& o, const V3& U0, const V3& V0, const V3& W0) {
  const MixedSolid m = toMixed(dot(cross(U0, V0), W0).sign() > 0 ? detail::makeBlock(o, U0, V0, W0) : detail::makeBlock(o, V0, U0, W0));
  TbSolid T; std::string why; if (!tbOfMixed(m, T, why)) throw BoolError("input", "a block is not made: " + why); return T;
}

// ---- the box of the solid, the grid, the table of points
struct Frame { double lo[3], hi[3], e[3], m, big, diag, g; };
static Frame frameOf(const double lo[3], const double hi[3]) {
  Frame F; F.m = 1e300; F.big = 0; double d2 = 0;
  for (int c = 0; c < 3; ++c) { F.lo[c] = lo[c]; F.hi[c] = hi[c]; F.e[c] = hi[c] - lo[c]; F.m = std::min(F.m, F.e[c]); F.big = std::max(F.big, F.e[c]); d2 += F.e[c] * F.e[c]; }
  F.diag = std::sqrt(d2); F.g = std::ldexp(1.0, (int)std::floor(std::log2(F.big)) - 16); return F;
}
static double snap(const Frame& F, double x) { return std::round(x / F.g) * F.g; }
static Q sq(const Frame& F, double x) { return Q::fromDouble(snap(F, x)); }
static const int TABLE[16][3] = {{33, 31, 35}, {29, 37, 27}, {39, 25, 33}, {23, 35, 41}, {41, 41, 23}, {19, 21, 37}, {45, 29, 45}, {27, 47, 19},
                                 {35, 17, 29}, {17, 43, 43}, {47, 19, 25}, {21, 27, 47}, {43, 45, 39}, {25, 15, 21}, {15, 33, 17}, {49, 39, 31}};
static double tableAt(const Frame& F, int i, int c) { return snap(F, F.lo[c] + F.e[c] * TABLE[i][c] / 64.0); }
static int inSolid(const TbSolid& T, const double x[3]) {  // 1 in, 0 out, -1 not told
  try { return tbPointInSolid(T, V3(Q::fromDouble(x[0]), Q::fromDouble(x[1]), Q::fromDouble(x[2]))); } catch (const std::exception&) { return -1; }
}
static int axisOf(const V3& n) { int k = -1, nz = 0; for (int c = 0; c < 3; ++c) if (n[c].sign() != 0) { ++nz; k = c; } return nz == 1 ? k : -1; }
static void rotation(V3 R[3]) {  // the columns of Rz(3/5, 4/5) Rx(5/13, 12/13): R ex, R ey, R ez
  const Q c1 = q(3, 5), s1 = q(4, 5), c2 = q(5, 13), s2 = q(12, 13), o(0);
  const Q Z_[3][3] = {{c1, o - s1, o}, {s1, c1, o}, {o, o, Q(1)}}, X_[3][3] = {{Q(1), o, o}, {o, c2, o - s2}, {o, s2, c2}};
  for (int j = 0; j < 3; ++j) { Q col[3]; for (int i = 0; i < 3; ++i) { Q x(0); for (int k = 0; k < 3; ++k) x = x + Z_[i][k] * X_[k][j]; col[i] = x; } R[j] = V3(col[0], col[1], col[2]); }
}

// ---- probe
static int probe(const LooseBrep& b, bool flatToo) {
  double lo[3], hi[3]; if (!pairtool::sizeOf(b, lo, hi)) { std::printf("{\"status\": \"not read\", \"why\": \"nothing to measure\"}\n"); return 0; }
  const Frame F = frameOf(lo, hi); TbSolid T; std::string why; const char* via = "tb"; const double t0 = now();
  std::printf("{\"file_faces\": %zu, \"box\": [%.17g, %.17g, %.17g, %.17g, %.17g, %.17g]", b.faces.size(), lo[0], lo[1], lo[2], hi[0], hi[1], hi[2]); std::fflush(stdout);
  arm(); const bool ok = pairtool::readSolid(b, 1e-5 * F.diag, T, why, via); disarm();
  if (!ok) { std::printf(", \"status\": \"not read\", \"why\": \"%s\"}\n", esc(why).c_str()); return 0; }
  std::printf(", \"via\": \"%s\", \"read_seconds\": %.3f", via, now() - t0); pairtool::measure("solid", T); std::fflush(stdout);
  const double t1 = now(); int anchor = -1; double at[3] = {tableAt(F, 0, 0), tableAt(F, 0, 1), tableAt(F, 0, 2)};
  for (int i = 0; i < 16 && anchor < 0; ++i) { const double x[3] = {tableAt(F, i, 0), tableAt(F, i, 1), tableAt(F, i, 2)}; if (inSolid(T, x) == 1) { anchor = i; for (int c = 0; c < 3; ++c) at[c] = x[c]; } }
  if (anchor < 0) {  // (a thin solid: points just under its faces - the middle of the largest triangle of the display mesh of a face, moved along the normal by m/16, m/64, m/256 to either side)
    try { const TbMesh Mh = tbMesh(T, 4); std::vector<std::array<double, 7>> site(T.faces.size(), std::array<double, 7>{0, 0, 0, 0, 0, 0, -1});
      for (size_t t = 0; t + 2 < Mh.tri.size(); t += 3) { const double* p[3] = {&Mh.pos[(size_t)Mh.tri[t] * 3], &Mh.pos[(size_t)Mh.tri[t + 1] * 3], &Mh.pos[(size_t)Mh.tri[t + 2] * 3]};
        double u[3], v[3]; for (int c = 0; c < 3; ++c) { u[c] = p[1][c] - p[0][c]; v[c] = p[2][c] - p[0][c]; }
        const double nx = u[1] * v[2] - u[2] * v[1], ny = u[2] * v[0] - u[0] * v[2], nz = u[0] * v[1] - u[1] * v[0], len = std::sqrt(nx * nx + ny * ny + nz * nz);
        const size_t fi = (size_t)Mh.face[t / 3]; if (fi >= site.size() || !(len > site[fi][6]) || !(len > 0)) continue;
        site[fi] = {(p[0][0] + p[1][0] + p[2][0]) / 3, (p[0][1] + p[1][1] + p[2][1]) / 3, (p[0][2] + p[1][2] + p[2][2]) / 3, nx / len, ny / len, nz / len, len}; }
      int tries = 0;
      for (int dk = 0; dk < 3 && anchor < 0; ++dk) { const double dl = F.m / (dk == 0 ? 16.0 : dk == 1 ? 64.0 : 256.0); int nf = 0;
        for (size_t fi = 0; fi < site.size() && nf < 8 && anchor < 0; ++fi) { if (site[fi][6] < 0) continue; ++nf;
          for (int sd = -1; sd <= 1 && anchor < 0; sd += 2) { const double x[3] = {snap(F, site[fi][0] + sd * dl * site[fi][3]), snap(F, site[fi][1] + sd * dl * site[fi][4]), snap(F, site[fi][2] + sd * dl * site[fi][5])}; ++tries;
            if (inSolid(T, x) == 1) { anchor = 16 + tries; for (int c = 0; c < 3; ++c) at[c] = x[c]; } } } }
    } catch (const std::exception&) {} }
  std::printf(", \"anchor\": %d, \"anchor_at\": \"%.17g,%.17g,%.17g\", \"anchor_seconds\": %.2f", anchor, at[0], at[1], at[2], now() - t1); std::fflush(stdout);
  // (a flat face across a coordinate axis: the first surface with a face, in the order of the solid, for which a point of the table is told)
  std::set<int> withFace; for (const TbFace& Fc : T.faces) withFace.insert(Fc.surf);
  const double t2 = now(); int tried = 0; bool found = false;
  for (int s : withFace) { if (found || tried >= 8 || !flatToo) break; const auto& S = T.surfaces[(size_t)s]; if (S.empty()) continue;
    const geonel::exact::nbool_detail::FlatPatch fp = geonel::exact::nbool_detail::flatPatch(S[0]); bool flat = fp.flat; for (const BezierPatch& bp : S) if (!geonel::exact::nbool_detail::flatPatch(bp).flat) flat = false;
    if (!flat) continue; const int k = axisOf(fp.n); if (k < 0) continue; ++tried;
    const double P = (fp.d / fp.n[k]).toDouble(), dl = snap(F, F.m / 64.0);
    for (int i = 0; i < 6 && !found; ++i) { double x[3] = {tableAt(F, i, 0), tableAt(F, i, 1), tableAt(F, i, 2)}; x[k] = P + dl; const int up = inSolid(T, x); x[k] = P - dl; const int dn = inSolid(T, x);
      if (up < 0 || dn < 0 || up == dn) continue; found = true; std::printf(", \"flat\": {\"surf\": %d, \"axis\": %d, \"cand\": %d, \"sign\": %d, \"at\": %.17g}", s, k, i, up ? 1 : -1, P); } }
  std::printf(", \"flat_seconds\": %.2f", now() - t2);
  for (int s : withFace) { const auto& S = T.surfaces[(size_t)s]; if (S.empty()) continue; const geonel::exact::tbf_detail::TbQuadric qd = geonel::exact::tbf_detail::quadricOf(S); geonel::exact::tbf_detail::TbAxis cy; if (!qd.ok || !geonel::exact::tbf_detail::cylinderOf(qd, cy)) continue;
    const int k = axisOf(cy.a); if (k < 0) continue; const double r = std::sqrt(cy.r2.toDouble()); const Q rq = Q::fromDouble(r);
    std::printf(", \"cyl\": {\"surf\": %d, \"axis\": %d, \"r\": %.17g, \"r_exact\": %s}", s, k, r, rq * rq == cy.r2 ? "true" : "false"); break; }
  std::printf(", \"status\": \"probed\"}\n"); return 0;
}

// ---- the tool
struct Made { TbSolid B; double formula = -1; std::string params; };
static std::string nums(std::initializer_list<double> v) { std::string s = "["; char buf[40]; bool first = true; for (double x : v) { std::snprintf(buf, sizeof buf, "%s%.17g", first ? "" : ", ", x); s += buf; first = false; } return s + "]"; }
static bool makeTool(const std::string& tool, const LooseBrep& b, const TbSolid& T, const Frame& F, const std::string& anchor, const std::string& feat, bool tangent, Made& M, std::string& why) {
  double a[3] = {tableAt(F, 0, 0), tableAt(F, 0, 1), tableAt(F, 0, 2)}; { double x[3]; if (std::sscanf(anchor.c_str(), "%lf,%lf,%lf", &x[0], &x[1], &x[2]) == 3) for (int c = 0; c < 3; ++c) a[c] = x[c]; }
  const V3 A(Q::fromDouble(a[0]), Q::fromDouble(a[1]), Q::fromDouble(a[2])); const V3 E[3] = {EX, EY, EZ};
  int f[3] = {-1, -1, 0}; std::sscanf(feat.c_str(), "%d,%d,%d", &f[0], &f[1], &f[2]);
  auto nearLo = [&](int c) { return (a[c] - F.lo[c]) < 0.5 * F.e[c]; };
  static const int pad[3] = {9, 7, 11};
  auto fromOutside = [&](int c, double& x0, double& x1) { if (nearLo(c)) { x0 = snap(F, F.lo[c] - F.e[c] * pad[c] / 64.0); x1 = a[c]; } else { x0 = a[c]; x1 = snap(F, F.hi[c] + F.e[c] * pad[c] / 64.0); } };
  auto box = [&](const double x0[3], const double x1[3]) { M.B = tbBox(V3(Q::fromDouble(x0[0]), Q::fromDouble(x0[1]), Q::fromDouble(x0[2])), V3(Q::fromDouble(x1[0]), Q::fromDouble(x1[1]), Q::fromDouble(x1[2])));
    M.formula = (x1[0] - x0[0]) * (x1[1] - x0[1]) * (x1[2] - x0[2]); M.params = nums({x0[0], x0[1], x0[2], x1[0], x1[1], x1[2]}); };
  if (tool == "cx" || tool == "cy" || tool == "cz") { const int ax = tool[1] - 'x'; const double r = snap(F, std::min(F.e[(ax + 1) % 3], F.e[(ax + 2) % 3]) * 13 / 64.0);
    const double h0 = snap(F, F.lo[ax] - F.e[ax] * 9 / 64.0) - a[ax], h1 = snap(F, F.hi[ax] + F.e[ax] * 7 / 64.0) - a[ax];
    M.B = tbCylinderDir(A, E[ax], E[(ax + 1) % 3], E[(ax + 2) % 3], Q::fromDouble(r), Q::fromDouble(h0), Q::fromDouble(h1)); M.formula = PI * r * r * (h1 - h0); M.params = nums({a[0], a[1], a[2], (double)ax, r, h0, h1}); return true; }
  if (tool == "co") { V3 R[3]; rotation(R); const double r = snap(F, F.m * 13 / 64.0), h0 = -snap(F, F.diag * 35 / 32.0), h1 = snap(F, F.diag * 37 / 32.0);
    M.B = tbCylinderDir(A, R[2], R[0], R[1], Q::fromDouble(r), Q::fromDouble(h0), Q::fromDouble(h1)); M.formula = PI * r * r * (h1 - h0); M.params = nums({a[0], a[1], a[2], r, h0, h1}); return true; }
  if (tool == "bc" || tool == "be" || tool == "bf") { double x0[3], x1[3]; for (int c = 0; c < 3; ++c) fromOutside(c, x0[c], x1[c]);
    if (tool == "be") { int L = 0; for (int c = 1; c < 3; ++c) if (F.e[c] > F.e[L]) L = c; x0[L] = snap(F, F.lo[L] - F.e[L] * 9 / 64.0); x1[L] = snap(F, F.hi[L] + F.e[L] * 7 / 64.0); }
    if (tool == "bf") { int d0 = 0; double best = 1e300; for (int c = 0; c < 3; ++c) { const double rel = std::min(a[c] - F.lo[c], F.hi[c] - a[c]) / F.e[c]; if (rel < best) { best = rel; d0 = c; } }
      for (int c = 0; c < 3; ++c) if (c != d0) { x0[c] = a[c] - snap(F, F.e[c] * 11 / 64.0); x1[c] = a[c] + snap(F, F.e[c] * 13 / 64.0); } }
    box(x0, x1); return true; }
  if (tool == "br") { V3 R[3]; rotation(R); const double hx = snap(F, F.m * 11 / 64.0), hy = snap(F, F.m * 17 / 64.0), hz = snap(F, F.diag * 35 / 32.0);
    const V3 U = R[0] * Q::fromDouble(2 * hx), V = R[1] * Q::fromDouble(2 * hy), W = R[2] * Q::fromDouble(2 * hz);
    M.B = tbBlock(A - U * q(1, 2) - V * q(1, 2) - W * q(1, 2), U, V, W); M.formula = 8 * hx * hy * hz; M.params = nums({a[0], a[1], a[2], hx, hy, hz}); return true; }
  if (tool == "s0" || tool == "s1") { const double r = snap(F, F.m * (tool == "s0" ? 19 : 45) / 64.0); M.B = tbBall(A, Q::fromDouble(r)); M.formula = 4.0 / 3 * PI * r * r * r; M.params = nums({a[0], a[1], a[2], r}); return true; }
  if (tool == "m0" || tool == "m1") { const pairtool::Move m = pairtool::moveOf(tool[1] - '0', F.lo, F.hi); M.params = "[]";
    if (!pairtool::readMoved(b, 1e-5 * F.diag, tangent, m, M.B, why)) return false; return true; }
  if (tool == "fb0" || tool == "fb1") { const int s = f[0], cand = f[1], sign = f[2]; if (s < 0 || (size_t)s >= T.surfaces.size() || T.surfaces[(size_t)s].empty() || cand < 0 || cand >= 16 || !sign) { why = "no flat face told"; return false; }
    const geonel::exact::nbool_detail::FlatPatch fp = geonel::exact::nbool_detail::flatPatch(T.surfaces[(size_t)s][0]); const int k = fp.flat ? axisOf(fp.n) : -1; if (k < 0) { why = "the surface is no plane across an axis"; return false; }
    const Q P = fp.d / fp.n[k]; const Q depth = Q::fromDouble(snap(F, F.m * 21 / 64.0)); const int dir = tool == "fb0" ? sign : -sign;
    V3 x0(Q(0), Q(0), Q(0)), x1(Q(0), Q(0), Q(0));
    for (int c = 0; c < 3; ++c) { if (c == k) { x0[c] = dir > 0 ? P : P - depth; x1[c] = dir > 0 ? P + depth : P; } else { const double m = tableAt(F, cand, c); x0[c] = Q::fromDouble(m - snap(F, F.e[c] * 9 / 64.0)); x1[c] = Q::fromDouble(m + snap(F, F.e[c] * 11 / 64.0)); } }
    M.B = tbBox(x0, x1); const P3 l = d3(x0), h = d3(x1); M.formula = (h[0] - l[0]) * (h[1] - l[1]) * (h[2] - l[2]); M.params = nums({l[0], l[1], l[2], h[0], h[1], h[2], (double)k}); return true; }
  if (tool == "fc0" || tool == "fc1" || tool == "fc2") { const int s = f[0]; if (s < 0 || (size_t)s >= T.surfaces.size()) { why = "no cylinder told"; return false; }
    const geonel::exact::tbf_detail::TbQuadric qd = geonel::exact::tbf_detail::quadricOf(T.surfaces[(size_t)s]); geonel::exact::tbf_detail::TbAxis cy; if (!qd.ok || !geonel::exact::tbf_detail::cylinderOf(qd, cy)) { why = "the surface is no cylinder"; return false; }
    const int ax = axisOf(cy.a); if (ax < 0) { why = "the axis is along no coordinate axis"; return false; }
    const Q r0 = Q::fromDouble(std::sqrt(cy.r2.toDouble())); const bool exact = r0 * r0 == cy.r2; if (tool == "fc2" && !exact) { why = "the radius of the cylinder is no rational number"; return false; }
    const Q r = tool == "fc0" ? r0 * q(3, 2) : tool == "fc1" ? r0 * q(1, 2) : r0;
    V3 c = cy.c; c[ax] = Q::fromDouble(a[ax]);  // (a point of the same axis, at the height of the anchor)
    const Q h0 = Q::fromDouble(snap(F, F.lo[ax] - F.e[ax] * 9 / 64.0) - a[ax]), h1 = Q::fromDouble(snap(F, F.hi[ax] + F.e[ax] * 7 / 64.0) - a[ax]);
    M.B = tbCylinderDir(c, E[ax], E[(ax + 1) % 3], E[(ax + 2) % 3], r, h0, h1); const double rd = r.toDouble(); M.formula = PI * rd * rd * (h1 - h0).toDouble();
    const P3 cd = d3(c); M.params = nums({cd[0], cd[1], cd[2], (double)ax, rd, h0.toDouble(), h1.toDouble(), exact ? 1.0 : 0.0}); return true; }
  why = "no such tool"; return false;
}

int main(int argc, char** argv) {
  if (argc < 4) { std::printf("{\"status\": \"usage\"}\n"); return 2; }
  geonel::exact::tbProfFromEnv(); if (const char* l = std::getenv("TB_TOOL_LIMIT")) g_limit = std::atof(l);
  std::thread(watch).detach();
  const std::string mode = argv[1]; std::ifstream f(argv[2], std::ios::binary); if (!f) { std::printf("{\"status\": \"no file\"}\n"); return 2; }
  std::stringstream ss; ss << f.rdbuf();
  try {
    arm(); const std::vector<LooseBrep> bs = readStep(ss.str()); disarm();
    const size_t k = (size_t)std::atoi(argv[3]); if (k >= bs.size()) { std::printf("{\"status\": \"no such solid\"}\n"); return 2; }
    const LooseBrep& b = bs[k];
    if (mode == "probe") return probe(b, !(argc > 4 && !std::strcmp(argv[4], "noflat")));
    if (mode != "run" || argc < 8) { std::printf("{\"status\": \"usage\"}\n"); return 2; }
    const std::string tool = argv[4]; const int opArg = std::atoi(argv[5]); const Op op = opArg == 0 ? Op::Union : opArg == 1 ? Op::Intersection : Op::Difference;
    const std::string anchor = argv[6]; const std::string feat = argv[7]; std::string pa, pb, pr;
    for (int i = 8; i + 1 < argc; i += 2) { if (!std::strcmp(argv[i], "--a")) pa = argv[i + 1]; if (!std::strcmp(argv[i], "--b")) pb = argv[i + 1]; if (!std::strcmp(argv[i], "--r")) pr = argv[i + 1]; }
    double lo[3], hi[3]; if (!pairtool::sizeOf(b, lo, hi)) { std::printf("{\"status\": \"not read\", \"why\": \"nothing to measure\"}\n"); return 0; }
    const Frame F = frameOf(lo, hi); TbSolid T; std::string why; const char* via = "tb"; double t0 = now();
    std::printf("{\"file_faces\": %zu, \"tool\": \"%s\"", b.faces.size(), tool.c_str()); std::fflush(stdout);
    arm(); const bool ok = pairtool::readSolid(b, 1e-5 * F.diag, T, why, via); disarm();
    if (!ok) { std::printf(", \"status\": \"not read\", \"why\": \"%s\"}\n", esc(why).c_str()); return 0; }
    std::printf(", \"via\": \"%s\", \"read_seconds\": %.3f", via, now() - t0); pairtool::measure("solid", T); std::fflush(stdout);
    Made M; t0 = now(); bool made = false;
    g_tool = now();
    try { made = makeTool(tool, b, T, F, anchor, feat, std::string(via) == "tangent", M, why); }
    catch (const std::exception& e) { why = e.what(); }
    g_tool = -1;
    if (!made) { std::printf(", \"status\": \"no tool\", \"seconds\": %.3f, \"why\": \"%s\"}\n", now() - t0, esc(why).c_str()); return 0; }
    std::printf(", \"tool_seconds\": %.3f, \"tool_params\": %s, \"tool_formula\": %.17g", now() - t0, M.params.c_str(), M.formula); pairtool::measure("solid2", M.B);
    std::printf(", \"same_planes\": %d", pairtool::samePlanes(T, M.B)); std::fflush(stdout);
    const StepLength length = b.length;
    if (!pa.empty()) std::printf("%s", writeOne("a", T, pa, length, true).c_str());
    if (!pb.empty()) std::printf("%s", writeOne("b", M.B, pb, length, true).c_str());
    std::fflush(stdout);
    t0 = now(); TbSolid R; geonel::exact::tbFlushContact() = -1; arm();
    try { R = tbBoolean(T, M.B, op); }
    catch (const BoolError& e) { disarm(); std::printf(", \"status\": \"%s\", \"stage\": \"%s\", \"seconds\": %.3f, \"why\": \"%s\"}\n", e.stage == "internal" ? "error" : "refused", esc(e.stage).c_str(), now() - t0, esc(e.what()).c_str()); return 0; }
    disarm();
    std::printf(", \"seconds\": %.3f, \"contact\": %d", now() - t0, geonel::exact::tbFlushContact()); pairtool::measure("result", R); std::printf(", \"solved\": true"); std::fflush(stdout);
    if (!pr.empty()) { std::printf("%s", writeOne("written", R, pr, length, true).c_str()); std::fflush(stdout); }
    if (const char* pe = std::getenv("TB_POINTS")) {  // (the referee of tools/tb/tb_bool_step.cpp runOp, with a limit of time)
      const int n = std::max(1, std::atoi(pe)); const double tp = now(); int asked = 0, told = 0, wrong = 0; double l6[6], h6[6], small = 1e300; bool have = false;
      for (int i = 0; i < 6; ++i) { l6[i] = 1e300; h6[i] = -1e300; }
      for (const TbSolid* S : {&T, &M.B}) { geonel::exact::tb_detail::Ctx C(*S); double l[3], h[3]; if (!geonel::exact::tbb_detail::solidBox(C, l, h)) continue; have = true; for (int c = 0; c < 3; ++c) { l6[c] = std::min(l6[c], l[c]); h6[c] = std::max(h6[c], h[c]); }
        const double sz = (h[0] - l[0]) * (h[1] - l[1]) * (h[2] - l[2]); if (sz < small) { small = sz; for (int c = 0; c < 3; ++c) { l6[3 + c] = l[c]; h6[3 + c] = h[c]; } } }
      unsigned long long seed = 88172645463325252ULL; auto rnd = [&]() { seed ^= seed << 13; seed ^= seed >> 7; seed ^= seed << 17; return (double)(seed % 4095 + 1) / 4096.0; };
      bool cut = false; const double plim = std::getenv("TB_POINTS_LIMIT") ? std::atof(std::getenv("TB_POINTS_LIMIT")) : 20;
      if (have) for (int i = 0; i < n; ++i) { if (now() - tp > plim) { cut = true; break; } const double* l = i % 2 ? l6 + 3 : l6; const double* h = i % 2 ? h6 + 3 : h6; V3 pt(Q(0), Q(0), Q(0)); for (int c = 0; c < 3; ++c) pt[c] = Q::fromDouble(l[c] + rnd() * (h[c] - l[c]));
        ++asked;
        try { const int x = tbPointInSolid(T, pt), y = tbPointInSolid(M.B, pt), r = R.faces.empty() ? 0 : tbPointInSolid(R, pt); ++told; if (r != (op == Op::Union ? (x | y) : op == Op::Intersection ? (x & y) : (x & (1 - y)))) ++wrong; } catch (const std::exception&) {} }
      std::printf(", \"points\": {\"asked\": %d, \"told\": %d, \"wrong\": %d, \"seconds\": %.1f, \"cut\": %s}", asked, told, wrong, now() - tp, cut ? "true" : "false"); }
    if (const char* ask = std::getenv("TB_ASK")) {  // (given points "x,y,z;x,y,z;...": in the solid, in the tool, in the result - 1, 0, or -1 when tbPointInSolid does not tell)
      std::printf(", \"asked\": ["); bool first = true; const char* c = ask;
      while (*c) { double x[3]; int n = 0; if (std::sscanf(c, "%lf,%lf,%lf%n", &x[0], &x[1], &x[2], &n) != 3) break; c += n; if (*c == ';') ++c;
        const int ia = inSolid(T, x), ib = inSolid(M.B, x), ir = R.faces.empty() ? 0 : inSolid(R, x); std::printf("%s[%d, %d, %d]", first ? "" : ", ", ia, ib, ir); first = false; }
      std::printf("]"); }
    std::printf(", \"status\": \"solved\"}\n");
  } catch (const std::exception& e) { std::printf(", \"status\": \"error\", \"why\": \"%s\"}\n", esc(e.what()).c_str()); return 1; }
  return 0;
}
