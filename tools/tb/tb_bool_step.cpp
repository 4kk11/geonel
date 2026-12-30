// tb_bool_step — one solid of a STEP file as a B-rep of trimmed faces (step_tb.hpp; with tangent edges:
// step_tb_tangent.hpp) and a box, another solid of the file, or a moved copy of itself: one Boolean of the two
// (tb_boolean.hpp), in a process of its own. Prints one line of JSON. The file is only read as text.
//
//   tb_bool_step <file> <k> <op> [x0 y0 z0 x1 y1 z1] [reltol]
//   tb_bool_step pair <file> <k1> <k2> <op> [reltol]      solid k1 op solid k2 of the same file
//   tb_bool_step moved <file> <k> <op> <variant> [reltol] solid k op a copy of itself: variant 0 moved by 11/64, 13/64
//                                                         and 9/64 of its box in x, y and z; variant 1 also turned
//                                                         about the middle of its box by a rotation with rational
//                                                         entries (3-4-5 about z, then 5-12-13 about x). The copy is
//                                                         built and proved anew from the moved description.
//   tb_bool_step shared <file> <k1> <k2>                  the surfaces of the two solids that are all but one surface
//                                                         (within 1e-6 of their size), and whether they are one exactly
//   tb_bool_step boxes <file>                           the box of every solid of the file (doubles; to choose pairs)
//
// op: 0 solid u box, 1 solid n box, 2 solid - box. The box: the six numbers, or - when they are left out (or the first
// is "-") - the lower-x half of the box of the solid's edge points, moved by 0.0371, 0.0613 and 0.0457 of its size in
// x, y and z (the box of tools/corpus/realcorpus_step.cpp `bool`, there taken from the box of a display mesh).
// reltol: the tolerance of reading as a part of the size of the solid (default 1e-5).
// A solid is read by tbSolidOfBrep, and where that stops at a tangent edge (or the solid has a vertex in which three
// curves touch: ttKissInBrep, as tbSolidOfBrepAny chooses) by ttSolidOfBrep ("via").
#include "geonel/exact/step_tb_tangent.hpp"
#include "geonel/exact/tb_boolean.hpp"
#include <chrono>
#include <fstream>
#include <sstream>
using namespace geonel::exact;
static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
static std::string esc(const std::string& s) { std::string o; for (char c : s) { if (c == '"' || c == 92) o += (char)92; if ((unsigned char)c >= 32) o += c; } return o; }
static void measure(const char* name, const TbSolid& T) {
  if (T.faces.empty()) { std::printf(", \"%s\": {\"faces\": 0, \"volume\": 0, \"volume_spread\": 0}", name); return; }
  const TbCounts c = tbCounts(T); const TbVolume v = tbVolume(T);
  std::printf(", \"%s\": {\"faces\": %zu, \"edges\": %zu, \"vertices\": %zu, \"rings\": %zu, \"arcs\": %zu, \"volume\": %.17g, \"volume_spread\": %.3g}", name, c.faces, c.edges, c.vertices, c.rings, c.arcs, v.mean(), v.spread());
}
// ---- reading: tbSolidOfBrep, then (a tangent edge) ttSolidOfBrep
static bool sizeOf(const LooseBrep& b, double lo[3], double hi[3]) {
  for (int c = 0; c < 3; ++c) { lo[c] = 1e300; hi[c] = -1e300; }
  for (const LooseBFace& fc : b.faces) for (const auto& l : fc.loops) for (const LooseUse& u : l) { const LooseEdge& e = b.edges[(size_t)u.edge]; if (e.v0 < 0 || e.v1 < 0) continue; for (const auto& x : steptrim_detail::edgePoints(b, e, 32)) for (size_t c = 0; c < 3; ++c) { lo[c] = std::min(lo[c], x[c]); hi[c] = std::max(hi[c], x[c]); } }
  if (!(lo[0] <= hi[0])) return tbBoxOfBrep(b, lo, hi);  // (a solid without edges: a whole sphere or torus)
  return true;
}
static int sharedTaken = 0, sharedAgain = 0;  // (of the solid read last: were surfaces taken from the list of the file's surfaces - tbShared; was it refused with them and read once more without)
static bool readSolid(const LooseBrep& b, double tol, TbSolid& T, std::string& why, const char*& via) {
  // (with the list of the surfaces of the solid read before, as tbSolidOfBrepAny: each way with the list, then without)
  sharedTaken = sharedAgain = 0; geonel::exact::TbShared* const sh = geonel::exact::tbShared();
  auto told = [&](bool ok) { if (sh) { if (sh->again) sharedAgain = 1; if (ok) sharedTaken = sh->taken; } return ok; };
  via = "tb"; if (told(tbReadShared([&]() -> bool { why.clear(); return tbSolidOfBrep(b, tol, T, why); }))) return true;
  // (as tbSolidOfBrepAny chooses the way; since 2026-12-10 it also goes on for a solid refused for the points of an edge)
  const bool offPoints = why.find("a point of an edge is not on the surfaces of its two faces") != std::string::npos || why.find("no branch of the intersection of its two surfaces lies along its points") != std::string::npos;
  if (why.find("tangent edge") == std::string::npos && !offPoints && !ttKissInBrep(b, tol)) return false;
  std::string why2; via = "tangent"; if (told(tbReadShared([&]() -> bool { why2.clear(); return ttSolidOfBrep(b, tol, T, why2); }))) return true;
  why += " / " + why2; return false;
}
// ---- a rigid motion with rational entries, applied to the description of a solid (exact: patches, equations, curves)
struct Move { Q R[3][3]; V3 c, t; };  // x -> R (x - c) + c + t
static V3 turn(const Move& m, const V3& x) { return V3(m.R[0][0] * x[0] + m.R[0][1] * x[1] + m.R[0][2] * x[2], m.R[1][0] * x[0] + m.R[1][1] * x[1] + m.R[1][2] * x[2], m.R[2][0] * x[0] + m.R[2][1] * x[1] + m.R[2][2] * x[2]); }
static V3 moveP(const Move& m, const V3& x) { return turn(m, x - m.c) + m.c + m.t; }
static void moveD(const Move& m, std::array<double, 3>& x) {
  double r[3]; for (int i = 0; i < 3; ++i) { r[i] = m.c[i].toDouble() + m.t[i].toDouble(); for (int j = 0; j < 3; ++j) r[i] += m.R[i][j].toDouble() * (x[(size_t)j] - m.c[j].toDouble()); }
  for (int i = 0; i < 3; ++i) x[(size_t)i] = r[i];
}
static void moveSpec(const Move& m, TbSpec& sp) {
  const V3 sh0 = m.c + m.t - turn(m, m.c);
  for (auto& S : sp.surfaces) for (BezierPatch& bp : S) for (H4& h : bp.h) { const V3 x = turn(m, V3(h[0], h[1], h[2])), sh = sh0 * h[3]; h[0] = x[0] + sh[0]; h[1] = x[1] + sh[1]; h[2] = x[2] + sh[2]; }
  for (auto& v : sp.verts) moveD(m, v);
  for (TbSpecEdge& e : sp.edges) for (auto& g : e.guide) moveD(m, g);
}
static void moveForms(const Move& m, TtSpec& sp) {
  for (TtForm& f : sp.forms) {
    if (f.kind == 0) { f.pl.n = turn(m, f.pl.n); f.pl.d = f.pl.d + dot(f.pl.n, m.c + m.t - turn(m, m.c)); }
    if (f.kind == 1) { f.cy.c = moveP(m, f.cy.c); f.cy.a = turn(m, f.cy.a); }
    if (f.kind == 2) f.sp.c = moveP(m, f.sp.c);
    if (f.kind == 3) { f.co.v = moveP(m, f.co.v); f.co.a = turn(m, f.co.a); }
    if (f.kind == 4) { f.to.c = moveP(m, f.to.c); f.to.a = turn(m, f.to.a); }
  }
  for (TtSeam& sm : sp.seams) { sm.c.p = moveP(m, sm.c.p); sm.c.d = turn(m, sm.c.d); sm.c.e = turn(m, sm.c.e); }
}
static Move moveOf(int variant, const double lo[3], const double hi[3]) {
  Move m; for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) m.R[i][j] = Q(i == j ? 1 : 0);
  const long long num[3] = {11, 13, 9};
  V3 c(Q(0), Q(0), Q(0)), t(Q(0), Q(0), Q(0));
  for (int k = 0; k < 3; ++k) { c[k] = Q::fromDouble(0.5 * (lo[k] + hi[k])); t[k] = Q::fromDouble(hi[k] - lo[k]) * Q(BigInt(num[k]), BigInt(64)); }
  m.c = c; m.t = t;
  if (variant == 1) {  // Rz(3/5, 4/5) Rx(5/13, 12/13)
    const Q c1(BigInt(3), BigInt(5)), s1(BigInt(4), BigInt(5)), c2(BigInt(5), BigInt(13)), s2(BigInt(12), BigInt(13)), o(0);
    const Q Z_[3][3] = {{c1, o - s1, o}, {s1, c1, o}, {o, o, Q(1)}}, X_[3][3] = {{Q(1), o, o}, {o, c2, o - s2}, {o, s2, c2}};
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) { Q x(0); for (int k = 0; k < 3; ++k) x = x + Z_[i][k] * X_[k][j]; m.R[i][j] = x; }
  }
  return m;
}
// the moved copy of solid b, built and proved from the moved description (as tbSolidOfBrep / ttSolidOfBrep try it: other layouts when refused)
static bool readMoved(const LooseBrep& b, double tol, bool tangent, const Move& m, TbSolid& T, std::string& why) {
  for (int round = 0; round < 3; ++round) {
    try {
      if (tangent) { TtSpec sp; if (!ttSpecOfBrep(b, tol, sp, why, 11 * round)) return false; moveSpec(m, sp.tb); moveForms(m, sp); T = ttBuild(sp); }
      else { TbSpec sp; std::string w; if (!tbSpecOfBrep(b, tol, sp, w, nullptr, round)) { if (round == 0) why = w; return false; } moveSpec(m, sp); T = tbBuild(sp); }
      return true;
    } catch (const BoolError& e) { if (std::string(e.stage) == "internal") throw; if (round == 0) why = e.what(); }
  }
  return false;
}
// how many pairs of flat surfaces with a face, one of each solid, lie in one plane (exactly): flush faces if they overlap
static int samePlanes(const TbSolid& A, const TbSolid& B) {
  auto planes = [](const TbSolid& T) { std::set<int> withFace; for (const TbFace& F : T.faces) withFace.insert(F.surf); std::vector<geonel::exact::nbool_detail::FlatPatch> v;
    for (int s : withFace) { if (T.surfaces[(size_t)s].empty()) continue; const geonel::exact::nbool_detail::FlatPatch fp = geonel::exact::nbool_detail::flatPatch(T.surfaces[(size_t)s][0]); bool flat = fp.flat; for (const BezierPatch& bp : T.surfaces[(size_t)s]) if (!geonel::exact::nbool_detail::flatPatch(bp).flat) flat = false; if (flat) v.push_back(fp); }
    return v; };
  const std::vector<geonel::exact::nbool_detail::FlatPatch> a = planes(A), b = planes(B); int n = 0;
  for (const geonel::exact::nbool_detail::FlatPatch& x : a) for (const geonel::exact::nbool_detail::FlatPatch& y : b) { if (!isZero(cross(x.n, y.n))) continue; int k = 0; while (k < 3 && y.n[k].sign() == 0) ++k; if (k == 3) continue; V3 pt(Q(0), Q(0), Q(0)); pt[k] = y.d / y.n[k]; if (dot(x.n, pt) == x.d) ++n; }
  return n;
}
// A plane with a face of one solid that touches a cylinder with a face of the other (exactly): on which side of the
// plane its solid is - that of the cylinder ("with") or the other ("against") -, and whether the other solid is inside
// the cylinder ("shaft") or outside ("hole"). By the signs of the faces alone: whether the faces reach the line of
// contact is not asked. (For the tables: which tangent placements could have a result that is a solid.)
static std::string crossTouch(const TbSolid& A, const TbSolid& B) {
  using namespace geonel::exact::tbf_detail; std::string out;
  const TbSolid* T[2] = {&A, &B};
  for (int x = 0; x < 2; ++x) { const TbSolid& X = *T[x]; const TbSolid& Y = *T[1 - x];
    std::map<int, int> ps, cs; for (const TbFace& F : X.faces) ps[F.surf] = F.sign; for (const TbFace& F : Y.faces) cs[F.surf] = F.sign;
    for (const auto& pp : ps) { if (X.surfaces[(size_t)pp.first].size() != 1) continue; const geonel::exact::nbool_detail::FlatPatch fp = geonel::exact::nbool_detail::flatPatch(X.surfaces[(size_t)pp.first][0]); if (!fp.flat || fp.orient == 0) continue;
      for (const auto& cc : cs) { const TbQuadric qd = quadricOf(Y.surfaces[(size_t)cc.first]); TbAxis cy; if (!qd.ok || !cylinderOf(qd, cy)) continue;
        if (dot(fp.n, cy.a).sign() != 0) continue; const Q h = dot(fp.n, cy.c) - fp.d; if (h.sign() == 0 || !(h * h == cy.r2 * dot(fp.n, fp.n))) continue;
        const int sg = sideOfQuadric(qd, Y.surfaces[(size_t)cc.first]); if (sg == 0) continue;
        const bool with = -pp.second == h.sign() * fp.orient, shaft = -cc.second == -sg;
        if (!out.empty()) out += ", "; out += std::string("\"") + (x == 0 ? "plane of the first" : "plane of the second") + (with ? ", with" : ", against") + (shaft ? ", shaft" : ", hole") + "\""; } } }
  return out;
}
// what the three patches of the search that failed are, and how two of them lie to each other (exact; for the tables)
struct Kind3 { int kind = 0; geonel::exact::nbool_detail::FlatPatch fl; geonel::exact::tbf_detail::TbQuadric q; geonel::exact::tbf_detail::TbAxis cy; };  // 0 other, 1 plane, 2 cylinder, 3 sphere, 4 another quadric
static Kind3 kindOf(const BezierPatch& bp) {
  Kind3 k; k.fl = geonel::exact::nbool_detail::flatPatch(bp); if (k.fl.flat) { k.kind = 1; return k; }
  k.q = geonel::exact::tbf_detail::quadricOf({bp}); if (!k.q.ok) return k;
  if (geonel::exact::tbf_detail::cylinderOf(k.q, k.cy)) { k.kind = 2; return k; }
  const auto& c = k.q.c; k.kind = (c[3].sign() == 0 && c[4].sign() == 0 && c[5].sign() == 0 && c[0] == c[1] && c[1] == c[2]) ? 3 : 4; return k;
}
static std::string relation(const Kind3& x, const Kind3& y) {
  if (x.kind >= 2 && y.kind >= 2 && x.q.c == y.q.c) return x.kind == 2 ? "same cylinder" : x.kind == 3 ? "same sphere" : "same quadric";
  if (x.kind == 1 && y.kind == 1 && isZero(cross(x.fl.n, y.fl.n))) return "parallel planes";
  if (x.kind == 2 && y.kind == 2 && isZero(cross(x.cy.a, y.cy.a))) {
    const V3 d0 = x.cy.c - y.cy.c, d = d0 - x.cy.a * (dot(d0, x.cy.a) / dot(x.cy.a, x.cy.a)); const Q d2 = dot(d, d), e = d2 - x.cy.r2 - y.cy.r2;
    if (d2.sign() == 0) return "coaxial cylinders";
    if (e * e == Q(4) * x.cy.r2 * y.cy.r2) return "parallel cylinders that touch";
    return "parallel cylinders";
  }
  const Kind3 &pl = x.kind == 1 ? x : y, &cy = x.kind == 1 ? y : x;
  if (pl.kind == 1 && cy.kind == 2) {
    if (dot(pl.fl.n, cy.cy.a).sign() != 0) return "";
    const Q h = dot(pl.fl.n, cy.cy.c) - pl.fl.d; const Q lhs = h * h, rhs = cy.cy.r2 * dot(pl.fl.n, pl.fl.n);
    return lhs == rhs ? "plane touches cylinder" : h.sign() == 0 ? "plane through the axis of a cylinder" : "plane along a cylinder";
  }
  return "";
}
// ---- two surfaces that are all but one surface: how far the one is from the other (doubles; for the tables only).
// A surface by its kind (a plane, a quadric by its form; anything else by its patches) and the box of its points.
struct SurfK { int kind = 0; geonel::exact::nbool_detail::FlatPatch fl; geonel::exact::tbf_detail::TbQuadric q; geonel::exact::tbf_detail::TbAxis cy; std::vector<geonel::exact::tb_detail::PatchD> D; std::vector<BezierPatch> P; double lo[3], hi[3]; };  // kind as Kind3
static SurfK surfK(const std::vector<BezierPatch>& S) {
  SurfK k; k.P = S; for (int c = 0; c < 3; ++c) { k.lo[c] = 1e300; k.hi[c] = -1e300; }
  for (const BezierPatch& bp : S) { k.D.emplace_back(bp); for (const H4& h : bp.h) { const double w = h[3].toDouble(); for (int c = 0; c < 3; ++c) { const double x = h[(size_t)c].toDouble() / w; k.lo[c] = std::min(k.lo[c], x); k.hi[c] = std::max(k.hi[c], x); } } }
  if (S.empty()) return k;
  k.fl = geonel::exact::nbool_detail::flatPatch(S[0]); bool flat = k.fl.flat; for (const BezierPatch& bp : S) if (!geonel::exact::nbool_detail::flatPatch(bp).flat) flat = false;
  if (flat) { k.kind = 1; return k; }
  k.fl.flat = false; k.q = geonel::exact::tbf_detail::quadricOf(S); if (!k.q.ok) return k;
  if (geonel::exact::tbf_detail::cylinderOf(k.q, k.cy)) { k.kind = 2; return k; }
  const auto& c = k.q.c; k.kind = (c[3].sign() == 0 && c[4].sign() == 0 && c[5].sign() == 0 && c[0] == c[1] && c[1] == c[2]) ? 3 : 4; return k;
}
// the distance from x to the surface (a plane: exact up to rounding; a quadric: to first order, q / |grad q|; else the foot on its patches)
static double distTo(const SurfK& K, const double x[3]) {
  if (K.kind == 1) { const double n[3] = {K.fl.n[0].toDouble(), K.fl.n[1].toDouble(), K.fl.n[2].toDouble()}; return std::fabs(n[0] * x[0] + n[1] * x[1] + n[2] * x[2] - K.fl.d.toDouble()) / std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]); }
  if (K.kind >= 2) { double c[10]; for (int i = 0; i < 10; ++i) c[i] = K.q.c[(size_t)i].toDouble();
    const double q = c[0] * x[0] * x[0] + c[1] * x[1] * x[1] + c[2] * x[2] * x[2] + c[3] * x[0] * x[1] + c[4] * x[0] * x[2] + c[5] * x[1] * x[2] + c[6] * x[0] + c[7] * x[1] + c[8] * x[2] + c[9];
    const double g[3] = {2 * c[0] * x[0] + c[3] * x[1] + c[4] * x[2] + c[6], 2 * c[1] * x[1] + c[3] * x[0] + c[5] * x[2] + c[7], 2 * c[2] * x[2] + c[4] * x[0] + c[5] * x[1] + c[8]};
    const double gl = std::sqrt(g[0] * g[0] + g[1] * g[1] + g[2] * g[2]); return gl > 0 ? std::fabs(q) / gl : 1e300; }
  return geonel::exact::steptb_detail::footOn(K.D, {{x[0], x[1], x[2]}}).dist;
}
// the farthest of 9 points of every patch of A (those in the box lo..hi, when given) from B; -1: no point asked
static double devOf(const SurfK& A, const SurfK& B, const double* lo = nullptr, const double* hi = nullptr, double stopAt = 1e300) {
  double worst = -1; static const double at[3] = {0.2, 0.5, 0.8};
  for (const geonel::exact::tb_detail::PatchD& d : A.D) for (double u : at) for (double v : at) { double X[3]; d.eval(u, v, X);
    if (lo) { bool in = true; for (int c = 0; c < 3; ++c) if (X[c] < lo[c] || X[c] > hi[c]) in = false; if (!in) continue; }
    worst = std::max(worst, distTo(B, X)); if (worst > stopAt) return worst; }
  return worst;
}
// 1: the same surface (exact), 0: not, -1: not told (neither planes nor quadrics, and not the same patches)
static int sameExact(const SurfK& x, const SurfK& y) {
  if (x.kind != y.kind) return 0;
  if (x.kind == 1) { if (!isZero(cross(x.fl.n, y.fl.n))) return 0; int k = 0; while (k < 3 && y.fl.n[k].sign() == 0) ++k; if (k == 3) return 0; V3 pt(Q(0), Q(0), Q(0)); pt[k] = y.fl.d / y.fl.n[k]; return dot(x.fl.n, pt) == x.fl.d ? 1 : 0; }
  if (x.kind >= 2) return x.q.c == y.q.c ? 1 : 0;
  if (x.P.size() != y.P.size()) return -1;
  for (size_t p = 0; p < x.P.size(); ++p) { if (x.P[p].h.size() != y.P[p].h.size()) return -1; for (size_t i = 0; i < x.P[p].h.size(); ++i) for (int c = 0; c < 4; ++c) if (x.P[p].h[i][(size_t)c] != y.P[p].h[i][(size_t)c]) return -1; }
  return 1;
}
static const char* kindNames[5] = {"other", "plane", "cylinder", "sphere", "quadric"};
// `shared`: every pair of surfaces with a face, one of each solid, of one kind and within `nearRel` of the size of the two
// solids of each other (both ways, at the points of their patches in the box of the two solids, a tenth larger)
static void sayShared(const TbSolid& A, const TbSolid& B, double size, const double lo[3], const double hi[3], double nearRel) {
  auto withFace = [](const TbSolid& T) { std::set<int> s; for (const TbFace& F : T.faces) s.insert(F.surf); return s; };
  std::vector<std::pair<int, SurfK>> a, b; for (int s : withFace(A)) a.push_back({s, surfK(A.surfaces[(size_t)s])}); for (int s : withFace(B)) b.push_back({s, surfK(B.surfaces[(size_t)s])});
  int kinds[2][5] = {{0, 0, 0, 0, 0}, {0, 0, 0, 0, 0}}; for (const auto& x : a) ++kinds[0][x.second.kind]; for (const auto& x : b) ++kinds[1][x.second.kind];
  std::printf(", \"size\": %.6g, \"kinds0\": [%d, %d, %d, %d, %d], \"kinds1\": [%d, %d, %d, %d, %d], \"near\": [", size, kinds[0][0], kinds[0][1], kinds[0][2], kinds[0][3], kinds[0][4], kinds[1][0], kinds[1][1], kinds[1][2], kinds[1][3], kinds[1][4]);
  bool any = false;
  for (const auto& x : a) for (const auto& y : b) { if (x.second.kind != y.second.kind) continue;
    bool apart = false; for (int c = 0; c < 3; ++c) if (x.second.lo[c] > y.second.hi[c] || y.second.lo[c] > x.second.hi[c]) apart = true; if (apart) continue;
    const double stop = 100 * nearRel * size, d1 = devOf(x.second, y.second, lo, hi, stop); if (d1 > nearRel * size) continue;
    const double d2 = devOf(y.second, x.second, lo, hi, stop); if (d2 > nearRel * size || (d1 < 0 && d2 < 0)) continue;
    const int ex = sameExact(x.second, y.second); const double dev = std::max(d1, d2);
    std::printf("%s{\"a\": %d, \"b\": %d, \"kind\": \"%s\", \"exact\": %d, \"dev\": %.3g", any ? ", " : "", x.first, y.first, kindNames[x.second.kind], ex, dev); any = true;
    if (x.second.kind == 2) { const geonel::exact::tbf_detail::TbAxis &p = x.second.cy, &q = y.second.cy; const double pa[3] = {p.a[0].toDouble(), p.a[1].toDouble(), p.a[2].toDouble()}, qa[3] = {q.a[0].toDouble(), q.a[1].toDouble(), q.a[2].toDouble()};
      const double la = std::sqrt(pa[0] * pa[0] + pa[1] * pa[1] + pa[2] * pa[2]), lb = std::sqrt(qa[0] * qa[0] + qa[1] * qa[1] + qa[2] * qa[2]); const V3 cr = cross(p.a, q.a);
      const double sn = std::sqrt(dot(cr, cr).toDouble()) / (la * lb); const V3 d0 = q.c - p.c; double d[3] = {d0[0].toDouble(), d0[1].toDouble(), d0[2].toDouble()}; const double al = (d[0] * pa[0] + d[1] * pa[1] + d[2] * pa[2]) / (la * la);
      for (int c = 0; c < 3; ++c) d[c] -= al * pa[c];
      std::printf(", \"sin\": %.3g, \"axes\": %.3g, \"r\": %.6g, \"dr\": %.3g", sn, std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]), std::sqrt(p.r2.toDouble()), std::sqrt(q.r2.toDouble()) - std::sqrt(p.r2.toDouble())); }
    std::printf("}"); }
  std::printf("]");
}
// the same question of the FILE's own numbers: the planes, cylinders, spheres, cones and tori with a face, one of each
// solid, that are within nearRel of the size of each other - by how much the file's numbers differ (0: the same numbers)
static void sayFileShared(const LooseBrep& A, const LooseBrep& B, double size, double nearRel) {
  using namespace geonel::exact::steptrim_detail;
  auto used = [](const LooseBrep& b) { std::set<int> s; for (const LooseBFace& f : b.faces) if (f.surf >= 0 && f.surf < (int)b.surfs.size() && b.surfs[(size_t)f.surf].kind >= 0 && b.surfs[(size_t)f.surf].kind <= 4) s.insert(f.surf); return s; };
  static const char* fileKind[5] = {"plane", "cylinder", "sphere", "cone", "torus"};
  std::printf(", \"file_near\": ["); bool any = false; const double eps = nearRel * size;
  for (int sa : used(A)) for (int sb : used(B)) { const LooseSurface &x = A.surfs[(size_t)sa], &y = B.surfs[(size_t)sb]; if (x.kind != y.kind) continue;
    const D3 a = unitD(arr(x.a)), b = unitD(arr(y.a)), d = arr(y.o) - arr(x.o); const double ang = x.kind == 2 ? 0 : lenD(crossD(a, b)); double pos = 0, dr = std::fabs(x.r - y.r);
    if (ang > 1e-6) continue;
    switch (x.kind) {
      case 0: pos = std::fabs(dotD(d, a)); dr = 0; break;
      case 1: pos = lenD(d - a * dotD(d, a)); break;
      case 2: pos = lenD(d); break;
      case 3: { if (dotD(a, b) < 0) continue; const double tx = std::tan(x.ang), ty = std::tan(y.ang); if (!(std::fabs(tx) > 1e-9) || !(std::fabs(ty) > 1e-9)) continue; pos = lenD((arr(y.o) - b * (y.r / ty)) - (arr(x.o) - a * (x.r / tx))); dr = std::fabs(x.ang - y.ang) * size; break; }
      default: pos = lenD(d); dr = std::max(dr, std::fabs(x.r2 - y.r2)); }
    if (pos > eps || dr > eps) continue;
    std::printf("%s{\"a\": %d, \"b\": %d, \"kind\": \"%s\", \"ang\": %.3g, \"pos\": %.3g, \"dr\": %.3g, \"same_point\": %d}", any ? ", " : "", sa, sb, fileKind[x.kind], ang, pos, dr, (int)(lenD(d) == 0)); any = true; }
  std::printf("]");
}
static void sayTriple() {
  const std::vector<BezierPatch>& t = geonel::exact::tbb_detail::tbLastTriple(); if (t.size() != 3) return;
  static const char* names[5] = {"other", "plane", "cylinder", "sphere", "quadric"};
  Kind3 k[3]; for (int i = 0; i < 3; ++i) k[i] = kindOf(t[(size_t)i]);
  std::printf(", \"triple\": [\"%s\", \"%s\", \"%s\"], \"triple_rel\": [", names[k[0].kind], names[k[1].kind], names[k[2].kind]);
  bool any = false; for (int i = 0; i < 3; ++i) for (int j = i + 1; j < 3; ++j) { const std::string r = relation(k[i], k[j]); if (r.empty()) continue; std::printf("%s\"%s\"", any ? ", " : "", r.c_str()); any = true; }
  std::printf("]");
  // (two of the three that are all but one surface, and not one: [i, j, how far apart, the size of the patches])
  SurfK s[3]; for (int i = 0; i < 3; ++i) s[i] = surfK({t[(size_t)i]});
  // (with GEONEL_TBDBG - exact signs, doubles only for the size: a plane along a cylinder, by how much the plane is farther from
  //  the axis than the radius (> 0: no common point, < 0: the plane cuts the cylinder in two lines); two cylinders with
  //  parallel axes, by how much the axes are farther apart than r1 + r2 (outside each other) or nearer than |r1 - r2|)
  if (std::getenv("GEONEL_TBDBG")) { std::printf(", \"triple_gap\": ["); any = false;
    for (int i = 0; i < 3; ++i) for (int j = i + 1; j < 3; ++j) { const Kind3 &x = k[i], &y = k[j]; const Kind3 &pl = x.kind == 1 ? x : y, &cy = x.kind == 1 ? y : x;
      if (pl.kind == 1 && cy.kind == 2 && dot(pl.fl.n, cy.cy.a).sign() == 0) { const Q h = dot(pl.fl.n, cy.cy.c) - pl.fl.d, nn = dot(pl.fl.n, pl.fl.n); const int sg = (h * h - cy.cy.r2 * nn).sign();
        std::printf("%s[%d, %d, \"plane-cylinder\", %d, %.3g, %.6g]", any ? ", " : "", i, j, sg, std::sqrt((h * h / nn).toDouble()) - std::sqrt(cy.cy.r2.toDouble()), std::sqrt(cy.cy.r2.toDouble())); any = true; }
      if (x.kind == 2 && y.kind == 2 && isZero(cross(x.cy.a, y.cy.a))) { const V3 d0 = x.cy.c - y.cy.c, d = d0 - x.cy.a * (dot(d0, x.cy.a) / dot(x.cy.a, x.cy.a)); const Q d2 = dot(d, d), e = d2 - x.cy.r2 - y.cy.r2; const int sg = (e * e - Q(4) * x.cy.r2 * y.cy.r2).sign();
        const double D = std::sqrt(d2.toDouble()), r1 = std::sqrt(x.cy.r2.toDouble()), r2 = std::sqrt(y.cy.r2.toDouble());
        std::printf("%s[%d, %d, \"cylinder-cylinder\", %d, %.3g, %.3g, %.6g, %.6g]", any ? ", " : "", i, j, sg, D - (r1 + r2), std::fabs(r1 - r2) - D, r1, r2); any = true; } }
    std::printf("]"); }
  std::printf(", \"triple_near\": ["); any = false;
  for (int i = 0; i < 3; ++i) for (int j = i + 1; j < 3; ++j) { if (s[i].kind != s[j].kind || s[i].kind == 0 || sameExact(s[i], s[j]) == 1) continue;
    double size = 0; for (int c = 0; c < 3; ++c) size = std::max(size, std::max(s[i].hi[c] - s[i].lo[c], s[j].hi[c] - s[j].lo[c]));
    const double dev = std::max(devOf(s[i], s[j]), devOf(s[j], s[i])); if (dev > 1e-6 * size) continue;
    std::printf("%s[%d, %d, %.3g, %.3g]", any ? ", " : "", i, j, dev, size); any = true; }
  std::printf("]");
}
// ---- what touches at the triple of a search that failed (doubles; an observation for the tables, never a proof).
// The curve of two of the three patches (those of one solid, when the Boolean told which: tbLastTripleX) and the third:
// the point of the curve where it runs along the third (the three normals dependent), the signed distance g of that
// point from the third, and the bend k of that distance along the curve (g + k s^2 / 2). g = 0: they touch; g k > 0:
// apart by |g|; g k < 0: the curve passes through and back, 2 sqrt(2 |g / k|) apart. The sines of the angles of the
// normals at the point tell whether two of the SURFACES touch there (a sine of 0) or only the curve and the third.
static double fOf(const SurfK& K, const double x[3], double n[3]) {
  if (K.kind == 1) { double l = 0, f = -K.fl.d.toDouble(); for (int c = 0; c < 3; ++c) { n[c] = K.fl.n[c].toDouble(); l += n[c] * n[c]; f += n[c] * x[c]; } l = std::sqrt(l); for (int c = 0; c < 3; ++c) n[c] /= l; return f / l; }
  if (K.kind >= 2) { double c[10]; for (int i = 0; i < 10; ++i) c[i] = K.q.c[(size_t)i].toDouble();
    const double q = c[0] * x[0] * x[0] + c[1] * x[1] * x[1] + c[2] * x[2] * x[2] + c[3] * x[0] * x[1] + c[4] * x[0] * x[2] + c[5] * x[1] * x[2] + c[6] * x[0] + c[7] * x[1] + c[8] * x[2] + c[9];
    const double g[3] = {2 * c[0] * x[0] + c[3] * x[1] + c[4] * x[2] + c[6], 2 * c[1] * x[1] + c[3] * x[0] + c[5] * x[2] + c[7], 2 * c[2] * x[2] + c[4] * x[0] + c[5] * x[1] + c[8]};
    const double gl = std::sqrt(g[0] * g[0] + g[1] * g[1] + g[2] * g[2]); for (int k = 0; k < 3; ++k) n[k] = gl > 0 ? g[k] / gl : 0; return gl > 0 ? q / gl : 1e300; }
  const geonel::exact::steptb_detail::SFoot f = geonel::exact::steptb_detail::footOn(K.D, {{x[0], x[1], x[2]}}); if (f.patch < 0) { n[0] = n[1] = n[2] = 0; return 1e300; }
  double P[3]; K.D[(size_t)f.patch].eval(f.u, f.v, P); const double l = std::sqrt(f.N[0] * f.N[0] + f.N[1] * f.N[1] + f.N[2] * f.N[2]); double d = 0;
  for (int c = 0; c < 3; ++c) { n[c] = l > 0 ? f.N[(size_t)c] / l : 0; d += (x[c] - P[c]) * n[c]; } return d;
}
static bool solve3(double J[3][3], const double r[3], double lam, double dx[3]) {  // (J^T J + lam) dx = -J^T r
  double A[3][4]; for (int i = 0; i < 3; ++i) { for (int j = 0; j < 3; ++j) { A[i][j] = 0; for (int k = 0; k < 3; ++k) A[i][j] += J[k][i] * J[k][j]; } A[i][3] = 0; for (int k = 0; k < 3; ++k) A[i][3] -= J[k][i] * r[k]; }
  double tr = A[0][0] + A[1][1] + A[2][2]; for (int i = 0; i < 3; ++i) A[i][i] += lam * tr + 1e-300;
  for (int i = 0; i < 3; ++i) { int p = i; for (int k = i + 1; k < 3; ++k) if (std::fabs(A[k][i]) > std::fabs(A[p][i])) p = k; if (A[p][i] == 0) return false; for (int j = 0; j < 4; ++j) std::swap(A[i][j], A[p][j]);
    for (int k = 0; k < 3; ++k) if (k != i) { const double m = A[k][i] / A[i][i]; for (int j = 0; j < 4; ++j) A[k][j] -= m * A[i][j]; } }
  for (int i = 0; i < 3; ++i) dx[i] = A[i][3] / A[i][i]; return true;
}
static void sayTouch() {
  const std::vector<BezierPatch>& t = geonel::exact::tbb_detail::tbLastTriple(); if (t.size() != 3) return;
  SurfK s[3]; double ext[3]; for (int i = 0; i < 3; ++i) { s[i] = surfK({t[(size_t)i]}); ext[i] = 0; for (int c = 0; c < 3; ++c) ext[i] = std::max(ext[i], s[i].hi[c] - s[i].lo[c]); }
  const int xk = geonel::exact::tbb_detail::tbLastTripleX(); const int c3 = xk >= 0 && xk < 3 ? xk : 2, a3 = c3 == 0 ? 1 : 0, b3 = 3 - a3 - c3;
  const double scale = std::min(ext[0], std::min(ext[1], ext[2])), h = 1e-6 * scale;
  // G = (f_a, f_b, m): m = det(n_a, n_b, n_c) (mode 1) or f_c (mode 0)
  auto G = [&](const double x[3], int mode, double g[3]) { double na[3], nb[3], nc[3]; g[0] = fOf(s[a3], x, na); g[1] = fOf(s[b3], x, nb); const double fc = fOf(s[c3], x, nc);
    g[2] = mode ? scale * (na[0] * (nb[1] * nc[2] - nb[2] * nc[1]) - na[1] * (nb[0] * nc[2] - nb[2] * nc[0]) + na[2] * (nb[0] * nc[1] - nb[1] * nc[0])) : fc; };
  auto newton = [&](double x[3], int mode, int its) { double lam = 1e-6, g[3]; G(x, mode, g); double r2 = g[0] * g[0] + g[1] * g[1] + g[2] * g[2];
    for (int it = 0; it < its && r2 > 0; ++it) { double J[3][3]; for (int k = 0; k < 3; ++k) { double xp[3] = {x[0], x[1], x[2]}, xm[3] = {x[0], x[1], x[2]}, gp[3], gm[3]; xp[k] += h; xm[k] -= h; G(xp, mode, gp); G(xm, mode, gm); for (int i = 0; i < 3; ++i) J[i][k] = (gp[i] - gm[i]) / (2 * h); }
      double dx[3]; if (!solve3(J, g, lam, dx)) break; double y[3] = {x[0] + dx[0], x[1] + dx[1], x[2] + dx[2]}, gy[3]; G(y, mode, gy); const double ry = gy[0] * gy[0] + gy[1] * gy[1] + gy[2] * gy[2];
      if (ry < r2) { for (int k = 0; k < 3; ++k) { x[k] = y[k]; g[k] = gy[k]; } r2 = ry; lam = std::max(lam * 0.2, 1e-14); } else { lam *= 10; if (lam > 1e8) break; } }
    return std::sqrt(r2); };
  // starts: the points of a grid on the smallest patch nearest the other two
  int small = 0; for (int i = 1; i < 3; ++i) if (ext[i] < ext[small]) small = i;
  std::vector<std::pair<double, std::array<double, 3>>> st;
  for (int i = 0; i <= 12; ++i) for (int j = 0; j <= 12; ++j) { std::array<double, 3> X; s[small].D[0].eval(i / 12.0, j / 12.0, X.data()); double n[3], sc = 0; for (int k = 0; k < 3; ++k) if (k != small) { const double f = fOf(s[k], X.data(), n); sc += f * f; } st.push_back({sc, X}); }
  std::sort(st.begin(), st.end(), [](const std::pair<double, std::array<double, 3>>& p, const std::pair<double, std::array<double, 3>>& q) { return p.first < q.first; });
  bool have = false; double best[3] = {0, 0, 0}, bestG = 1e300, bestRes = 0;
  for (size_t k = 0; k < st.size() && k < 12; ++k) { double x[3] = {st[k].second[0], st[k].second[1], st[k].second[2]};
    newton(x, 0, 60); const double res = newton(x, 1, 200); double g[3]; G(x, 1, g); if (std::fabs(g[0]) > 1e-9 * scale || std::fabs(g[1]) > 1e-9 * scale || std::fabs(g[2]) > 1e-7 * scale) continue;
    bool in = true; for (int i = 0; i < 3; ++i) for (int c = 0; c < 3; ++c) if (x[c] < s[i].lo[c] - 1e-6 * scale || x[c] > s[i].hi[c] + 1e-6 * scale) in = false; if (!in) continue;
    double n[3]; const double fc = std::fabs(fOf(s[c3], x, n)); if (fc < bestG) { bestG = fc; for (int c = 0; c < 3; ++c) best[c] = x[c]; bestRes = res; have = true; } }
  if (!have) { std::printf(", \"touch\": null"); return; }
  double na[3], nb[3], nc[3]; fOf(s[a3], best, na); fOf(s[b3], best, nb); const double g0 = fOf(s[c3], best, nc);
  auto sn = [](const double* p, const double* q) { const double c[3] = {p[1] * q[2] - p[2] * q[1], p[2] * q[0] - p[0] * q[2], p[0] * q[1] - p[1] * q[0]}; return std::sqrt(c[0] * c[0] + c[1] * c[1] + c[2] * c[2]); };
  double tg[3] = {na[1] * nb[2] - na[2] * nb[1], na[2] * nb[0] - na[0] * nb[2], na[0] * nb[1] - na[1] * nb[0]}; const double tl = std::sqrt(tg[0] * tg[0] + tg[1] * tg[1] + tg[2] * tg[2]);
  // the bend: the distance from the third at +-step along the curve (back on the two surfaces by a few steps along their normals)
  double bend = 0; const double step = 1e-3 * scale;
  if (tl > 1e-9) { double fpm[2]; for (int sgn = 0; sgn < 2; ++sgn) { double x[3]; for (int c = 0; c < 3; ++c) x[c] = best[c] + (sgn ? -1 : 1) * step * tg[c] / tl;
      for (int it = 0; it < 30; ++it) { double p[3], q[3]; const double fa = fOf(s[a3], x, p), fb = fOf(s[b3], x, q); const double pq = p[0] * q[0] + p[1] * q[1] + p[2] * q[2], den = 1 - pq * pq; if (!(den > 1e-12)) break;
        const double al = (fa - pq * fb) / den, be = (fb - pq * fa) / den; for (int c = 0; c < 3; ++c) x[c] -= al * p[c] + be * q[c]; if (std::fabs(fa) + std::fabs(fb) < 1e-15 * scale) break; }
      double n[3]; fpm[sgn] = fOf(s[c3], x, n); }
    bend = (fpm[0] + fpm[1] - 2 * g0) / (step * step); }
  // how far the point is from the points along the edge (and the longest span between two neighbours of those)
  const std::vector<std::array<double, 3>>& ep = geonel::exact::tbb_detail::tbLastEdgePts(); double dEdge = -1, span = 0;
  for (size_t i = 0; i < ep.size(); ++i) { double d = 0; for (int c = 0; c < 3; ++c) d += (ep[i][(size_t)c] - best[c]) * (ep[i][(size_t)c] - best[c]); d = std::sqrt(d); if (dEdge < 0 || d < dEdge) dEdge = d;
    if (i) { double l = 0; for (int c = 0; c < 3; ++c) l += (ep[i][(size_t)c] - ep[i - 1][(size_t)c]) * (ep[i][(size_t)c] - ep[i - 1][(size_t)c]); span = std::max(span, std::sqrt(l)); } }
  std::printf(", \"touch\": {\"x\": %d, \"at\": [%.9g, %.9g, %.9g], \"scale\": %.4g, \"gap\": %.3g, \"bend\": %.3g, \"sin_ab\": %.3g, \"sin_ac\": %.3g, \"sin_bc\": %.3g, \"residual\": %.2g, \"edge_dist\": %.3g, \"edge_span\": %.3g}", xk, best[0], best[1], best[2], scale, g0, bend, sn(na, nb), sn(na, nc), sn(nb, nc), bestRes, dEdge, span);
}
static int runOp(const TbSolid& A, const TbSolid& B, Op op) {
  double t0 = now(); TbSolid R; geonel::exact::tbFlushContact() = -1;
  try { R = tbBoolean(A, B, op); }
  catch (const BoolError& e) { sayTriple(); if (std::getenv("GEONEL_TBDBG")) sayTouch(); std::printf(",\"status\": \"%s\", \"stage\": \"%s\", \"seconds\": %.3f, \"why\": \"%s\"}\n", e.stage == "internal" ? "error" : "refused", esc(e.stage).c_str(), now() - t0, esc(e.what()).c_str()); return 0; }
  // (contact: 1 the two solids overlap or lie against each other over an area, 0 they do not - by the pieces of the flush faces' Boolean; -1: the other way was taken, not asked)
  std::printf(", \"seconds\": %.3f, \"contact\": %d", now() - t0, geonel::exact::tbFlushContact()); std::fflush(stdout);
  // (2026-12-19: a curve of the two solids along a side of a patch - tb_detail::seamPieces - was met: told only then)
  { const geonel::exact::tb_detail::TbSeamStats& ss = geonel::exact::tb_detail::tbSeamStats(); if (ss.pieces) std::printf(", \"seam\": {\"pieces\": %d, \"outside\": %d, \"refused\": %d, \"moved\": %d}", ss.pieces, ss.outside, ss.refused, ss.moved); }
  // (TB_POINTS=n: a referee that knows nothing of the Boolean - n random rational points, half of them in the box of the
  //  smaller solid, asked of the two operands and of the result by tbPointInSolid; `wrong`: points where the result is not the operation)
  if (const char* pe = std::getenv("TB_POINTS")) { const int n = std::max(1, std::atoi(pe)); const double tp = now(); int told = 0, wrong = 0; double lo[6], hi[6], small = 1e300; bool have = false;
    for (int k = 0; k < 6; ++k) { lo[k] = 1e300; hi[k] = -1e300; }
    for (const TbSolid* T : {&A, &B}) { geonel::exact::tb_detail::Ctx C(*T); double l[3], h[3]; if (!geonel::exact::tbb_detail::solidBox(C, l, h)) continue; have = true; for (int k = 0; k < 3; ++k) { lo[k] = std::min(lo[k], l[k]); hi[k] = std::max(hi[k], h[k]); }
      const double sz = (h[0] - l[0]) * (h[1] - l[1]) * (h[2] - l[2]); if (sz < small) { small = sz; for (int k = 0; k < 3; ++k) { lo[3 + k] = l[k]; hi[3 + k] = h[k]; } } }
    unsigned long long seed = 88172645463325252ULL; auto rnd = [&]() { seed ^= seed << 13; seed ^= seed >> 7; seed ^= seed << 17; return (double)(seed % 4095 + 1) / 4096.0; };
    if (have) for (int i = 0; i < n; ++i) { const double* l = i % 2 ? lo + 3 : lo; const double* h = i % 2 ? hi + 3 : hi; V3 pt(Q(0), Q(0), Q(0)); for (int c = 0; c < 3; ++c) pt[c] = Q::fromDouble(l[c] + rnd() * (h[c] - l[c]));
      try { const int a = tbPointInSolid(A, pt), b = tbPointInSolid(B, pt), r = R.faces.empty() ? 0 : tbPointInSolid(R, pt); ++told; if (r != (op == Op::Union ? (a | b) : op == Op::Intersection ? (a & b) : (a & (1 - b)))) ++wrong; } catch (const std::exception&) {} }
    std::printf(", \"points\": {\"asked\": %d, \"told\": %d, \"wrong\": %d, \"seconds\": %.1f}", have ? n : 0, told, wrong, now() - tp); std::fflush(stdout); }
  measure("result", R);
  std::printf(", \"status\": \"solved\"}\n"); return 0;
}
static int twoSolids(const std::vector<LooseBrep>& bs, const std::string& mode, int argc, char** argv) {
  if (argc < (mode == "shared" ? 5 : 6)) { std::printf("{\"status\": \"usage\"}\n"); return 2; }
  const size_t k1 = (size_t)std::atoi(argv[3]); if (k1 >= bs.size()) { std::printf("{\"status\": \"no such solid\"}\n"); return 2; }
  const bool shared = mode == "shared", pair = mode == "pair" || shared; const size_t k2 = pair ? (size_t)std::atoi(argv[4]) : k1; if (k2 >= bs.size()) { std::printf("{\"status\": \"no such solid\"}\n"); return 2; }
  const int opArg = shared ? 0 : std::atoi(argv[pair ? 5 : 4]); const Op op = opArg == 0 ? Op::Union : opArg == 1 ? Op::Intersection : Op::Difference;
  const int variant = pair ? 0 : std::atoi(argv[5]); const double rel = shared ? 1e-5 : argc > 6 ? std::atof(argv[6]) : 1e-5;
  TbSolid T[2]; double lo[3], hi[3]; geonel::exact::TbShared fileSurfaces;
  std::printf("{\"mode\": \"%s\"", mode.c_str());
  // (two solids of one file: read in one unit of length, that of the larger - the planes they share in the file are then the same planes)
  if (pair) { double size = 0; for (int i = 0; i < 2; ++i) { if (!sizeOf(bs[i ? k2 : k1], lo, hi)) continue; size = std::max(size, std::sqrt((hi[0] - lo[0]) * (hi[0] - lo[0]) + (hi[1] - lo[1]) * (hi[1] - lo[1]) + (hi[2] - lo[2]) * (hi[2] - lo[2]))); }
    if (size > 0 && !std::getenv("GEONEL_TB_OWNUNIT")) geonel::exact::tbReadUnit() = geonel::exact::tbUnitOf(size);
    if (geonel::exact::tbReadUnit() > 0 && !std::getenv("GEONEL_TB_NOSHARED")) { fileSurfaces.eps = geonel::exact::tbSharedEps(geonel::exact::tbReadUnit()); geonel::exact::tbShared() = &fileSurfaces; } }  // (and with the list of the surfaces of the first for the second)
  for (int i = 0; i < (pair ? 2 : 1); ++i) {
    const LooseBrep& b = bs[i ? k2 : k1];
    if (!sizeOf(b, lo, hi)) { std::printf(", \"status\": \"not read\", \"which\": %d, \"why\": \"nothing to measure\"}\n", i); return 0; }
    const double diag = std::sqrt((hi[0] - lo[0]) * (hi[0] - lo[0]) + (hi[1] - lo[1]) * (hi[1] - lo[1]) + (hi[2] - lo[2]) * (hi[2] - lo[2]));
    std::string why; const char* via = "tb"; double t0 = now();
    if (!readSolid(b, rel * diag, T[i], why, via)) { std::printf(", \"status\": \"not read\", \"which\": %d, \"why\": \"%s\"}\n", i, esc(why).c_str()); return 0; }
    std::printf(", \"via%d\": \"%s\", \"read%d_seconds\": %.3f", i, via, i, now() - t0); if (i) std::printf(", \"shared_taken\": %d, \"shared_again\": %d", sharedTaken, sharedAgain); measure(i ? "solid2" : "solid", T[i]); std::fflush(stdout);
    if (!pair) {
      const Move m = moveOf(variant, lo, hi); t0 = now();
      if (!readMoved(b, rel * diag, std::string(via) == "tangent", m, T[1], why)) { std::printf(", \"status\": \"copy not read\", \"seconds\": %.3f, \"why\": \"%s\"}\n", now() - t0, esc(why).c_str()); return 0; }
      std::printf(", \"read1_seconds\": %.3f", now() - t0); measure("solid2", T[1]); std::fflush(stdout);
    }
  }
  geonel::exact::tbReadUnit() = 0; geonel::exact::tbShared() = nullptr;
  std::printf(", \"same_planes\": %d", samePlanes(T[0], T[1]));
  std::printf(", \"cross_touch\": [%s]", crossTouch(T[0], T[1]).c_str());
  if (shared) {  // (the box of the two solids, a tenth larger: the points of the patches asked)
    double l[3] = {1e300, 1e300, 1e300}, h[3] = {-1e300, -1e300, -1e300}, a[3], b[3];
    for (int i = 0; i < 2; ++i) if (sizeOf(bs[i ? k2 : k1], a, b)) for (int c = 0; c < 3; ++c) { l[c] = std::min(l[c], a[c]); h[c] = std::max(h[c], b[c]); }
    const double size = std::sqrt((h[0] - l[0]) * (h[0] - l[0]) + (h[1] - l[1]) * (h[1] - l[1]) + (h[2] - l[2]) * (h[2] - l[2]));
    for (int c = 0; c < 3; ++c) { l[c] -= 0.1 * size; h[c] += 0.1 * size; }
    sayShared(T[0], T[1], size, l, h, 1e-6); sayFileShared(bs[k1], bs[k2], size, 1e-6); std::printf(", \"status\": \"shared\"}\n"); return 0;
  }
  // (A referee for a pair that is independent of the Boolean: with TB_OVERLAP=n, n^3 rational points of a lattice in
  //  the common part of the two boxes are asked of each solid - tbPointInSolid, exact for a rational point - and the
  //  part of the box that is in both is told: an estimate of |A n B|, to hold against the volume of the result.)
  if (const char* ov = std::getenv("TB_OVERLAP")) {
    const int n = std::max(2, std::atoi(ov)); double l[3], h[3], a[3], b[3]; bool have = sizeOf(bs[k1], l, h) && sizeOf(bs[k2], a, b);
    // (the boxes are those of the points of the edges: a curved face may reach beyond - each box a tenth of its size larger)
    if (have) for (int c = 0; c < 3; ++c) { const double pa = 0.1 * (h[c] - l[c]), pb = 0.1 * (b[c] - a[c]); l[c] -= pa; h[c] += pa; a[c] -= pb; b[c] += pb; }
    if (have) for (int c = 0; c < 3; ++c) { l[c] = std::max(l[c], a[c]); h[c] = std::min(h[c], b[c]); if (!(l[c] < h[c])) have = false; }
    long long inA = 0, inB = 0, both = 0, undecided = 0, all = 0; const double t0 = now();
    if (have) for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) for (int k = 0; k < n; ++k) {
      const double f[3] = {(i + 0.371) / n, (j + 0.613) / n, (k + 0.457) / n}; V3 pt(Q(0), Q(0), Q(0)); for (int c = 0; c < 3; ++c) pt[c] = Q::fromDouble(l[c] + f[c] * (h[c] - l[c]));
      int wa, wb; ++all;
      try { wa = tbPointInSolid(T[0], pt); wb = tbPointInSolid(T[1], pt); } catch (const std::exception&) { ++undecided; continue; }
      if (wa > 0) ++inA; if (wb > 0) ++inB; if (wa > 0 && wb > 0) ++both; }
    const double vb = have ? (h[0] - l[0]) * (h[1] - l[1]) * (h[2] - l[2]) : 0;
    std::printf(", \"overlap\": {\"points\": %lld, \"in_first\": %lld, \"in_second\": %lld, \"in_both\": %lld, \"undecided\": %lld, \"box_volume\": %.6g, \"estimate\": %.6g, \"seconds\": %.1f}, \"status\": \"overlap\"}%c", all, inA, inB, both, undecided, vb, all > undecided ? vb * (double)both / (double)(all - undecided) : 0.0, now() - t0, 10);
    return 0;
  }
  // (TB_APART=1: only the question "are the two solids apart, proved?" - tbSolidsApart, tb_boolean.hpp - and how long it takes)
  if (std::getenv("TB_APART")) { std::string why; bool apart = false;
    // (TB_APART_BUDGET=cells,lines,points: other limits than tbApartBudget's, to measure what a proof needs)
    if (const char* b = std::getenv("TB_APART_BUDGET")) { geonel::exact::TbApartBudget& g = geonel::exact::tbApartBudget(); std::sscanf(b, "%d,%d,%d", &g.cells, &g.lines, &g.points); }
    const double t0 = now();
    try { apart = geonel::exact::tbSolidsApart(T[0], T[1], SsiOptions(), &why); } catch (const std::exception& e) { why = std::string("thrown: ") + e.what(); }
    { const geonel::exact::TbApartUsed& u = geonel::exact::tbApartUsed(); std::printf(", \"used\": {\"cells\": %lld, \"cells2\": %lld, \"lines\": %lld, \"points\": %lld, \"pairs_with_lines\": %lld, \"covers\": %lld}", u.cells, u.cells2, u.lines, u.points, u.pairsWithLines, u.covers); }
    std::printf(", \"apart\": %s, \"why\": \"%s\", \"seconds\": %.3f, \"status\": \"apart\"}%c", apart ? "true" : "false", esc(why).c_str(), now() - t0, 10);
    // (where the proof gave up at its deepest level: the distance of the two PATCHES near there, in doubles - a measurement, it decides nothing.
    //  Levenberg's steps on |S(u, v) - P(s, t)|^2 from the middles of the two rectangles, the parameters kept in [0, 1].)
    const geonel::exact::tb_detail::CoverDeepest& d = geonel::exact::tb_detail::tbCoverDeepest();
    if (!apart && d.have) { const geonel::exact::tb_detail::PatchD S(T[0].surfaces[(size_t)d.s[0]][(size_t)d.p[0]]), P(T[1].surfaces[(size_t)d.s[1]][(size_t)d.p[1]]);
      double x[4] = {d.u[0], d.v[0], d.u[1], d.v[1]}, lam = 1e-3, best = 1e300; double X0[3], Y0[3]; S.eval(x[0], x[1], X0); P.eval(x[2], x[3], Y0); const double start = std::sqrt((X0[0] - Y0[0]) * (X0[0] - Y0[0]) + (X0[1] - Y0[1]) * (X0[1] - Y0[1]) + (X0[2] - Y0[2]) * (X0[2] - Y0[2]));
      auto dist = [&](const double* y, double* r, double J[3][4]) { double X[3], Xu[3], Xv[3], Y[3], Ys[3], Yt[3]; S.eval(y[0], y[1], X, Xu, Xv); P.eval(y[2], y[3], Y, Ys, Yt); double q = 0; for (int c = 0; c < 3; ++c) { r[c] = X[c] - Y[c]; q += r[c] * r[c]; if (J) { J[c][0] = Xu[c]; J[c][1] = Xv[c]; J[c][2] = -Ys[c]; J[c][3] = -Yt[c]; } } return q; };
      for (int it = 0; it < 400; ++it) { double r[3], J[3][4]; const double q0 = dist(x, r, J); best = std::min(best, q0); double M[4][5];
        for (int i = 0; i < 4; ++i) { for (int j = 0; j < 4; ++j) { M[i][j] = 0; for (int c = 0; c < 3; ++c) M[i][j] += J[c][i] * J[c][j]; } M[i][4] = 0; for (int c = 0; c < 3; ++c) M[i][4] -= J[c][i] * r[c]; }
        double tr = M[0][0] + M[1][1] + M[2][2] + M[3][3]; for (int i = 0; i < 4; ++i) M[i][i] += lam * tr + 1e-300;
        bool ok = true; for (int i = 0; i < 4 && ok; ++i) { int pv = i; for (int k = i + 1; k < 4; ++k) if (std::fabs(M[k][i]) > std::fabs(M[pv][i])) pv = k; if (!(std::fabs(M[pv][i]) > 0)) { ok = false; break; } for (int j = 0; j < 5; ++j) std::swap(M[i][j], M[pv][j]);
          for (int k = 0; k < 4; ++k) if (k != i) { const double f = M[k][i] / M[i][i]; for (int j = i; j < 5; ++j) M[k][j] -= f * M[i][j]; } }
        if (!ok) break; double y[4]; for (int i = 0; i < 4; ++i) y[i] = std::min(1.0, std::max(0.0, x[i] + M[i][4] / M[i][i]));
        double r2[3]; const double q1 = dist(y, r2, nullptr); if (q1 < q0) { for (int i = 0; i < 4; ++i) x[i] = y[i]; lam = std::max(1e-12, lam * 0.3); } else { lam *= 10; if (lam > 1e8) break; } }
      double r[3]; best = std::min(best, dist(x, r, nullptr)); bool rim = false; for (int i = 0; i < 4; ++i) if (x[i] <= 0 || x[i] >= 1) rim = true;
      double X[3]; S.eval(x[0], x[1], X);
      std::printf("{\"gap\": %.6g, \"gap_start\": %.6g, \"at\": [%.9g, %.9g, %.9g], \"surfaces\": [%d, %d], \"patches\": [%d, %d], \"uv\": [%.9g, %.9g, %.9g, %.9g], \"on_a_side\": %s, \"box_sizes\": [%.3g, %.3g], \"free\": [%d, %d], \"status_in_face\": [%d, %d]}%c", std::sqrt(best), start, X[0], X[1], X[2], d.s[0], d.s[1], d.p[0], d.p[1], x[0], x[1], x[2], x[3], rim ? "true" : "false", d.size[0], d.size[1], (int)d.free[0], (int)d.free[1], d.status[0], d.status[1], 10); }
    return 0; }
  return runOp(T[0], T[1], op);
}
int main(int argc, char** argv) {
  if (argc < 3) { std::printf("{\"status\": \"usage\"}\n"); return 2; }
  geonel::exact::tbProfFromEnv();
  const std::string mode = argv[1]; const bool other = mode == "pair" || mode == "moved" || mode == "boxes" || mode == "shared";
  if (!other && argc < 4) { std::printf("{\"status\": \"usage\"}\n"); return 2; }
  std::ifstream f(argv[other ? 2 : 1], std::ios::binary); if (!f) { std::printf("{\"status\": \"no file\"}\n"); return 2; }
  std::stringstream ss; ss << f.rdbuf();
  try {
    const std::vector<LooseBrep> bs = readStep(ss.str());
    if (mode == "boxes") {
      std::printf("{\"status\": \"boxes\", \"boxes\": [");
      for (size_t k = 0; k < bs.size(); ++k) { double lo[3], hi[3]; const bool ok = sizeOf(bs[k], lo, hi); if (ok) std::printf("%s[%.9g, %.9g, %.9g, %.9g, %.9g, %.9g]", k ? ", " : "", lo[0], lo[1], lo[2], hi[0], hi[1], hi[2]); else std::printf("%snull", k ? ", " : ""); }
      std::printf("]}\n"); return 0;
    }
    if (other) return twoSolids(bs, mode, argc, argv);
    const size_t k = (size_t)std::atoi(argv[2]); if (k >= bs.size()) { std::printf("{\"status\": \"no such solid\"}\n"); return 2; }
    const int opArg = std::atoi(argv[3]); const Op op = opArg == 0 ? Op::Union : opArg == 1 ? Op::Intersection : Op::Difference;
    const bool given = argc >= 10 && std::string(argv[4]) != "-"; const int relArg = given ? 10 : (argc > 4 && std::string(argv[4]) == "-" ? 5 : 4);
    const double rel = argc > relArg ? std::atof(argv[relArg]) : 1e-5;
    const LooseBrep& b = bs[k];
    double lo[3], hi[3]; sizeOf(b, lo, hi);
    const double diag = std::sqrt((hi[0] - lo[0]) * (hi[0] - lo[0]) + (hi[1] - lo[1]) * (hi[1] - lo[1]) + (hi[2] - lo[2]) * (hi[2] - lo[2])), tol = rel * diag;
    if (!(lo[0] <= hi[0])) { std::printf("{\"file_faces\": %zu, \"status\": \"not read\", \"seconds\": 0, \"why\": \"no edges (a solid of faces without edges: not yet)\"}\n", b.faces.size()); return 0; }
    std::printf("{\"file_faces\": %zu, \"diag\": %.6g, \"tol\": %.3g", b.faces.size(), diag, tol); std::fflush(stdout);
    TbSolid T; std::string why; double t0 = now(); const char* via = "tb";
    if (!readSolid(b, tol, T, why, via)) { std::printf(", \"status\": \"not read\", \"seconds\": %.3f, \"why\": \"%s\"}\n", now() - t0, esc(why).c_str()); return 0; }
    std::printf(", \"via\": \"%s\", \"read_seconds\": %.3f", via, now() - t0); measure("solid", T); std::fflush(stdout);
    double b0[3], b1[3];
    if (given) { for (int c = 0; c < 3; ++c) { b0[c] = std::atof(argv[4 + c]); b1[c] = std::atof(argv[7 + c]); } }
    else { const double e[3] = {hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]}, sh[3] = {0.0371 * e[0], 0.0613 * e[1], 0.0457 * e[2]};
      for (int c = 0; c < 3; ++c) { b0[c] = lo[c] + sh[c]; b1[c] = (c == 0 ? 0.5 * (lo[0] + hi[0]) : hi[c]) + sh[c]; } }
    std::printf(", \"box\": [%.17g, %.17g, %.17g, %.17g, %.17g, %.17g], \"box_given\": %s", b0[0], b0[1], b0[2], b1[0], b1[1], b1[2], given ? "true" : "false");
    TbSolid B;
    try { B = tbBox(V3(Q::fromDouble(b0[0]), Q::fromDouble(b0[1]), Q::fromDouble(b0[2])), V3(Q::fromDouble(b1[0]), Q::fromDouble(b1[1]), Q::fromDouble(b1[2]))); }
    catch (const BoolError& e) { std::printf(", \"status\": \"box refused\", \"why\": \"%s\"}\n", esc(e.what()).c_str()); return 0; }
    std::printf(", \"volume_box\": %.17g", tbVolume(B).mean()); std::fflush(stdout);
    t0 = now(); TbSolid R;
    try { R = tbBoolean(T, B, op); }
    catch (const BoolError& e) { sayTriple(); std::printf(",\"status\": \"%s\", \"stage\": \"%s\", \"seconds\": %.3f, \"why\": \"%s\"}\n", e.stage == "internal" ? "error" : "refused", esc(e.stage).c_str(), now() - t0, esc(e.what()).c_str()); return 0; }
    std::printf(", \"seconds\": %.3f", now() - t0); std::fflush(stdout);
    measure("result", R);
    if (op == Op::Intersection) {  // another way to the same solid: six cuts by planes (tbCut of tb.hpp), one after the other
      t0 = now();
      try { TbSolid P = T;
        for (int c = 0; c < 3 && !P.faces.empty(); ++c) { V3 n(Q(0), Q(0), Q(0)); n[c] = Q(1); P = tbCut(P, n, Q::fromDouble(b0[c]))[1]; if (!P.faces.empty()) P = tbCut(P, n, Q::fromDouble(b1[c]))[0]; }
        std::printf(", \"cuts\": {\"volume\": %.17g, \"seconds\": %.3f}", P.faces.empty() ? 0.0 : tbVolume(P).mean(), now() - t0);
      } catch (const std::exception& e) { std::printf(", \"cuts\": {\"refused\": \"%s\", \"seconds\": %.3f}", esc(e.what()).c_str(), now() - t0); }
    }
    std::printf(", \"status\": \"solved\"}\n");
  } catch (const std::exception& e) { std::printf(", \"status\": \"error\", \"why\": \"%s\"}\n", esc(e.what()).c_str()); return 1; }
  return 0;
}
