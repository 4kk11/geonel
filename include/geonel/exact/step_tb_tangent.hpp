// step_tb_tangent.hpp — a solid of a STEP file whose faces touch along edges (rounded edges: fillets), as a B-rep of
// trimmed faces with tangent edges (tb_tangent.hpp). docs/DESIGN.md, "接する辺（tb_tangent.hpp）".
//
// The numbers of a file are doubles: its surfaces do not touch exactly. Here they are put so that they do - the only
// place of a tolerance:
//   1. directions (the normals of planes, the axes of cylinders and tori that take part in a tangent edge) become
//      rational UNIT vectors, exactly perpendicular / parallel where touching asks for it;
//   2. the lengths (where a plane lies, a point of every axis, the radii, the centres of spheres, the height of a torus
//      on its axis) are the unknowns of LINEAR equations with rational coefficients: "this plane touches that
//      cylinder" is n . o - d = +-r, and so on. Those are solved exactly, together with "every number is the file's
//      (to the nearest simple rational)" - taken in turn, and left out where it contradicts what was taken before;
//   3. no number may end further from the file's than the tolerance of reading - else the solid is refused.
// Then every tangent edge gets its exact curve (a line or a circle with rational points) and its auxiliary surface,
// and ttBuild proves all of it (or refuses). Nothing here is trusted: a mistake in the putting shows as a refusal.
//
// Read: solids of planes, cylinders, spheres, cones, tori whose tangent edges are plane-cylinder and
// cylinder-cylinder lines, plane-torus, cylinder-torus (round one axis, or where a bent tube goes on straight),
// cylinder-sphere and sphere-torus circles (the sphere on the circle of the torus, or on its axis), plane-cone and
// cone-cone lines (parallel axes, one angle), cone-torus and torus-torus circles round one axis, torus-torus circles
// where a bent tube bends on (parallel axes). A cone at a tangent edge gets a half angle with rational cosine and sine;
// where two circles touch in the half plane through an axis, the direction from centre to centre becomes a rational
// point of the unit circle. Free-form surfaces (no equation) may be anywhere in the solid but at a tangent edge; a
// tangent edge may end on one. A tangent edge along a BORDER of a free-form surface that is a line or a circle on the
// other surface (which has an equation) is read: step_tb_tangent_free.hpp. Not yet (refused with the reason): other
// tangent edges on free-form surfaces, between two
// spheres, between surfaces whose axes are neither parallel nor as above; whatever step_tb.hpp refuses.
#pragma once
#include "step_tb.hpp"
#include "tb_tangent.hpp"
#include "step_tb_tangent_free.hpp"
#include "step_tb_tangent_join.hpp"

namespace geonel::exact {
// (for tests: with this set, a B-spline surface that IS a plane, a cylinder, ... is not read as one - it stays a
// free-form surface, so that the same shape can be read both ways)
inline bool& ttKeepFreeForm() { static bool keep = false; return keep; }
namespace stt_detail {
using namespace steptrim_detail;
using steptb_detail::footOn; using steptb_detail::SFoot; using tb_detail::PatchD;

// Linear equations in rational numbers, taken in the order given: one that contradicts those before is not taken.
struct Lin {
  struct Row { std::map<int, Q> c; Q rhs; };
  std::vector<Row> rows; std::vector<int> pv; std::map<int, int> rowOf; int n = 0;
  int var() { return n++; }
  bool add(Row r) {
    for (;;) { int hit = -1; for (const auto& kv : r.c) if (rowOf.count(kv.first)) { hit = kv.first; break; }
      if (hit < 0) break;
      const Q f = r.c[hit]; const Row& p = rows[(size_t)rowOf[hit]];
      for (const auto& kv : p.c) { Q& x = r.c[kv.first]; x = x - f * kv.second; }
      r.rhs = r.rhs - f * p.rhs;
      for (auto it = r.c.begin(); it != r.c.end();) { if (it->second.sign() == 0) it = r.c.erase(it); else ++it; } }
    if (r.c.empty()) return r.rhs.sign() == 0;
    const int v = r.c.begin()->first; const Q f = Q(1) / r.c.begin()->second; for (auto& kv : r.c) kv.second = kv.second * f; r.rhs = r.rhs * f;
    rowOf[v] = (int)rows.size(); pv.push_back(v); rows.push_back(std::move(r)); return true;
  }
  bool solve(std::vector<Q>& x) const {
    if ((int)rows.size() != n) return false; x.assign((size_t)n, Q(0));
    for (size_t k = rows.size(); k-- > 0;) { Q v = rows[k].rhs; for (const auto& kv : rows[k].c) if (kv.first != pv[k]) v = v - kv.second * x[(size_t)kv.first]; x[(size_t)pv[k]] = v; }
    return true;
  }
};
// which unknowns to leave to the equations (the second choice of solidOfBrepStrict, below): the pivots of an elimination
// of the rows with complete pivoting, in doubles - the largest |coefficient| x weight of what is left, each time. It
// chooses only: the caller gives the others their values first and solves exactly, so a pivot misjudged here costs a
// number far from the file (and the refusal that was there before), never a wrong equation.
inline std::vector<char> freeByPivoting(const Lin& hard, const std::vector<double>& weight) {
  const size_t n = (size_t)hard.n, m = hard.rows.size(); std::vector<std::vector<double>> a(m, std::vector<double>(n, 0.0));
  for (size_t i = 0; i < m; ++i) for (const auto& kv : hard.rows[i].c) a[i][(size_t)kv.first] = kv.second.toDouble();
  std::vector<char> pivot(n, 0), done(m, 0);
  for (size_t step = 0; step < m; ++step) {
    double best = 1e-9; size_t bi = m, bj = n;
    for (size_t i = 0; i < m; ++i) if (!done[i]) for (size_t j = 0; j < n; ++j) if (!pivot[j]) { const double v = std::fabs(a[i][j]) * weight[j]; if (v > best) { best = v; bi = i; bj = j; } }
    if (bi == m) break;
    done[bi] = 1; pivot[bj] = 1;
    for (size_t i = 0; i < m; ++i) if (!done[i] && a[i][bj] != 0) { const double f = a[i][bj] / a[bi][bj]; for (size_t j = 0; j < n; ++j) a[i][j] -= f * a[bi][j]; a[i][bj] = 0; }
  }
  return pivot;
}
inline Q snapS(double x) { return heal_detail::simplestNear(x, 1e-9 * std::max(1.0, std::fabs(x))); }
inline D3 dOf(const V3& v) { return {v[0].toDouble(), v[1].toDouble(), v[2].toDouble()}; }
// a rational unit vector perpendicular to the unit vector a, next to `want`
inline V3 unitPerpNear(const V3& a, const D3& want0) {
  const TtFrame f = ttFrame(a, 0); const D3 e1 = dOf(f.e1), e2 = dOf(f.e2); double x = dotD(want0, e1), y = dotD(want0, e2); const double l = std::sqrt(x * x + y * y);
  if (!(l > 0)) return f.e1; x /= l; y /= l; const double sg = x < -0.5 ? -1 : 1; x *= sg; y *= sg;
  const Q t = heal_detail::simplestNear(y / (1 + x), 1e-10), den = Q(1) + t * t; const V3 u = f.e1 * ((Q(1) - t * t) / den) + f.e2 * (Q(2) * t / den);
  return sg < 0 ? u * Q(-1) : u;
}
// the rational point (C, S) of the unit circle next to (c, s) (doubles, c^2 + s^2 = 1)
inline std::pair<Q, Q> unitCircleNear(double c, double s) {
  if (c < -0.5) { const std::pair<Q, Q> r = unitCircleNear(-c, -s); return {Q(0) - r.first, Q(0) - r.second}; }
  const Q t = heal_detail::simplestNear(s / (1 + c), 1e-10), den = Q(1) + t * t; return {(Q(1) - t * t) / den, Q(2) * t / den};
}
// (doubles) the eigenvalues and eigenvectors of a symmetric matrix of n <= 6 rows (Jacobi's rotations): V[k] belongs to w[k]
inline void jacobiSym(int n, double A[6][6], double w[6], double V[6][6]) {
  for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) V[i][j] = i == j ? 1 : 0;
  for (int sweep = 0; sweep < 60; ++sweep) { double off = 0; for (int i = 0; i < n; ++i) for (int j = i + 1; j < n; ++j) off += A[i][j] * A[i][j]; if (!(off > 1e-300)) break;
    for (int a = 0; a < n; ++a) for (int b = a + 1; b < n; ++b) { if (A[a][b] == 0) continue;
      const double th = (A[b][b] - A[a][a]) / (2 * A[a][b]), t = (th >= 0 ? 1 : -1) / (std::fabs(th) + std::sqrt(th * th + 1)), c = 1 / std::sqrt(t * t + 1), sn = t * c;
      for (int k = 0; k < n; ++k) { const double x = A[k][a], y = A[k][b]; A[k][a] = c * x - sn * y; A[k][b] = sn * x + c * y; }
      for (int k = 0; k < n; ++k) { const double x = A[a][k], y = A[b][k]; A[a][k] = c * x - sn * y; A[b][k] = sn * x + c * y; }
      for (int k = 0; k < n; ++k) { const double x = V[a][k], y = V[b][k]; V[a][k] = c * x - sn * y; V[b][k] = sn * x + c * y; } } }
  for (int i = 0; i < n; ++i) w[i] = A[i][i];
}
// (doubles) the plane of the points q (through g, unit normal nz): false when they are off it by more than eps
inline bool planeOfPoints(const std::vector<D3>& q, double eps, D3& g, D3& nz) {
  g = D3{{0, 0, 0}}; for (const D3& x : q) g = g + x; g = g * (1.0 / (double)q.size());
  double A[6][6] = {}, w[6], V[6][6]; for (const D3& x : q) { const D3 d = x - g; for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) A[i][j] += d[(size_t)i] * d[(size_t)j]; }
  jacobiSym(3, A, w, V); int k = 0; for (int i = 1; i < 3; ++i) if (w[i] < w[k]) k = i; int k2 = (k + 1) % 3; if (w[(k + 2) % 3] < w[k2]) k2 = (k + 2) % 3;
  if (!(w[k2] > 1e-12 * (w[0] + w[1] + w[2]))) return false;  // (on one line)
  nz = unitD(D3{{V[k][0], V[k][1], V[k][2]}}); for (const D3& x : q) if (!(std::fabs(dotD(x - g, nz)) <= eps)) return false;
  return true;
}
// (doubles) the ellipse of the points q, which lie in the plane through g with the unit normal nz: its centre, the unit
// direction of its longer axis, its two half axes A >= B. false when the points are off every ellipse by more than eps.
inline bool ellipseOfPoints(const std::vector<D3>& q, const D3& g, const D3& nz, double eps, D3& ctr, D3& major, double& Ah, double& Bh) {
  D3 e1 = crossD(nz, std::fabs(nz[0]) < 0.6 ? D3{{1, 0, 0}} : D3{{0, 1, 0}}); e1 = unitD(e1); const D3 e2 = crossD(nz, e1);
  double sc = 0; for (const D3& x : q) sc = std::max(sc, lenD(x - g)); if (!(sc > 0)) return false;
  double S[6][6] = {}, w[6], V[6][6]; std::vector<std::array<double, 2>> xy;
  for (const D3& x : q) { const double X = dotD(x - g, e1) / sc, Y = dotD(x - g, e2) / sc; xy.push_back({X, Y}); const double r[6] = {X * X, X * Y, Y * Y, X, Y, 1}; for (int i = 0; i < 6; ++i) for (int j = 0; j < 6; ++j) S[i][j] += r[i] * r[j]; }
  jacobiSym(6, S, w, V); int k = 0; for (int i = 1; i < 6; ++i) if (w[i] < w[k]) k = i;
  double a = V[k][0], b = V[k][1], c = V[k][2], d = V[k][3], e = V[k][4], f = V[k][5]; const double disc = 4 * a * c - b * b; if (!(disc > 1e-12 * (a * a + b * b + c * c))) return false;
  const double xc = (b * e - 2 * c * d) / disc, yc = (b * d - 2 * a * e) / disc, f0 = f + 0.5 * (d * xc + e * yc); if (f0 == 0) return false;
  a /= -f0; b /= -f0; c /= -f0;  // a X^2 + b X Y + c Y^2 = 1 about the centre
  const double tr = a + c, df = std::sqrt((a - c) * (a - c) + b * b), l1 = 0.5 * (tr - df), l2 = 0.5 * (tr + df); if (!(l1 > 0)) return false;
  Ah = sc / std::sqrt(l1); Bh = sc / std::sqrt(l2); const double th = 0.5 * std::atan2(b, a - c) + std::acos(-1.0) / 2;  // (the direction of the smaller l)
  double mx = std::cos(th), my = std::sin(th); if (df < 1e-12 * tr) { mx = 1; my = 0; }
  ctr = g + e1 * (xc * sc) + e2 * (yc * sc); major = unitD(e1 * mx + e2 * my);
  for (const auto& p2 : xy) { const double X = p2[0] - xc, Y = p2[1] - yc, F = a * X * X + b * X * Y + c * Y * Y - 1, gx = 2 * a * X + b * Y, gy = b * X + 2 * c * Y, gn = std::sqrt(gx * gx + gy * gy); if (!(gn > 0) || !(std::fabs(F) / gn * sc <= eps)) return false; }
  return true;
}
// The patches of the free-form surface si of the file (a B-spline surface; a surface of extrusion or of revolution as
// the B-spline surface it is) - as step_tb.hpp's tbSpecOfBrep makes them (the same numbers: snapQ; a surface of
// extrusion as long along its rulings as the edges of its faces reach; closed rows and poles made exact).
inline bool freePatches(const LooseBrep& in, int si, const std::vector<std::vector<D3>>& pts, double tol, std::vector<BezierPatch>& P, std::string& why, double unit = 0) {  // unit: the unit of length of the reading (step_tb.hpp, snapL); 0: none (snapQ as it is)
  const LooseSurface& ls = in.surfs[(size_t)si]; if (!ls.nurbs) { why = "a surface of the file's own kind (not yet)"; return false; }
  const step_detail::Nurbs& nb = *ls.nurbs; const int nu = nb.nu, nv = nb.nv;
  if ((int)nb.xyz.size() != nu * nv) { why = "a B-spline surface without its points"; return false; }
  std::vector<Q> ku, kv, w; std::vector<V3> cp; bool rational = false;
  for (double x : nb.ku) ku.push_back(Q::fromDouble(x)); for (double x : nb.kv) kv.push_back(Q::fromDouble(x));
  { const Q uq = Q::fromDouble(unit > 0 ? unit : 1.0); auto sl = [&](double x) { return unit > 0 ? step_detail::snapQ(x / unit) * uq : step_detail::snapQ(x); };
    for (const auto& x : nb.xyz) cp.push_back(V3(sl(x[0]), sl(x[1]), sl(x[2]))); }
  for (double x : nb.w) { w.push_back(step_detail::snapQ(x)); if (x != 1) rational = true; }
  if (w.size() != cp.size()) { w.assign(cp.size(), Q(1)); rational = false; }
  auto at = [&](int i, int j) -> size_t { return (size_t)i * (size_t)nv + (size_t)j; };
  auto nearPt = [&](size_t a, size_t b) { double d = 0; for (int k = 0; k < 3; ++k) d = std::max(d, std::fabs((cp[a][k] - cp[b][k]).toDouble())); return d <= 0.01 * tol && std::fabs((w[a] - w[b]).toDouble()) <= 1e-9 * std::fabs(w[a].toDouble()); };
  if (ls.type == "SURFACE_OF_LINEAR_EXTRUSION" && nb.dv == 1 && nv == 2) {
    const V3 d = cp[at(0, 1)] - cp[at(0, 0)]; const double dd = dot(d, d).toDouble(); double t0 = 1e300, t1 = -1e300;
    const D3 dD{{d[0].toDouble(), d[1].toDouble(), d[2].toDouble()}}, aD{{cp[0][0].toDouble(), cp[0][1].toDouble(), cp[0][2].toDouble()}};
    for (size_t g = 0; g < in.faces.size(); ++g) if (in.faces[g].surf == si) for (const auto& l : in.faces[g].loops) for (const LooseUse& u : l) for (const D3& x : pts[(size_t)u.edge]) { const double t = dotD(x - aD, dD) / dd; t0 = std::min(t0, t); t1 = std::max(t1, t); }
    if (t0 <= t1) {
      const double pad = 0.25 * (t1 - t0) + 1e-3; const Q q0 = Q::fromDouble(std::floor((t0 - pad) * 64) / 64), q1 = Q::fromDouble(std::ceil((t1 + pad) * 64) / 64);
      for (int i = 0; i < nu; ++i) { const V3 a = cp[at(i, 0)], r = cp[at(i, 1)] - a; cp[at(i, 0)] = a + r * q0; cp[at(i, 1)] = a + r * q1; }
    }
  }
  { bool cu = true, cv = true; for (int j = 0; j < nv; ++j) if (!nearPt(at(0, j), at(nu - 1, j))) cu = false; for (int i = 0; i < nu; ++i) if (!nearPt(at(i, 0), at(i, nv - 1))) cv = false;
    if (cu) for (int j = 0; j < nv; ++j) { cp[at(nu - 1, j)] = cp[at(0, j)]; w[at(nu - 1, j)] = w[at(0, j)]; }
    if (cv) for (int i = 0; i < nu; ++i) { cp[at(i, nv - 1)] = cp[at(i, 0)]; w[at(i, nv - 1)] = w[at(i, 0)]; }
    for (int i : {0, nu - 1}) { bool pole = true; for (int j = 1; j < nv; ++j) if (!nearPt(at(i, 0), at(i, j))) pole = false; if (pole) for (int j = 1; j < nv; ++j) cp[at(i, j)] = cp[at(i, 0)]; }
    for (int j : {0, nv - 1}) { bool pole = true; for (int i = 1; i < nu; ++i) if (!nearPt(at(0, j), at(i, j))) pole = false; if (pole) for (int i = 1; i < nu; ++i) cp[at(i, j)] = cp[at(0, j)]; } }
  try { P = NurbsSurface::make(nb.du, nb.dv, ku, kv, cp, rational ? w : std::vector<Q>()).patches(); }
  catch (const BoolError& e) { why = std::string("a B-spline surface: ") + e.what(); return false; }
  return true;
}
// (PlanePut and putPlanesThroughCorners - planes put through the corners of four or more surfaces - are in step_tb.hpp
// since 2026-12-16: steptb_detail. The same code, used by both readers.)
using steptb_detail::PlanePut; using steptb_detail::putPlanesThroughCorners;
}  // namespace stt_detail

// The description of solid `in` for ttBuild. false with the reason in `why` when the solid is of a kind not read yet.
inline bool& ttKeepFreeFormApart() { static bool k = false; return k; }  // (tests: true - ttSolidOfBrep as until 2026-12-10, without ttJoinFree)
// (2026-12-16) A RAIL: a tangent edge along a border of a free-form surface that is no line and no circle, on a PLANE
// (the border of a free-form rounding on a flat face: a spline in the plane). Read only in a second reading
// (railPass, set by ttSolidOfBrep when the first reading was refused and such an edge was seen: railSeen) - what was
// read before is read as before. ttNoRails() = true (or GEONEL_TB_NORAIL): never (tests; the reader as until then).
namespace stt_detail { inline bool& railPass() { static bool on = false; return on; } inline bool& railSeen() { static bool seen = false; return seen; } }
inline bool& ttNoRails() { static bool off = std::getenv("GEONEL_TB_NORAIL") != nullptr; return off; }
// (for measuring only - tools/tb/tb_refusal_census.cpp: when set, the pass that tells which edges are tangent does not stop
//  at the first edge it cannot read; every reason is counted here, per edge, and the reading is refused after the pass
//  with the first of them. Null - always, but in that tool - changes nothing.)
namespace stt_detail { inline std::map<std::string, int>*& edgeCensus() { static std::map<std::string, int>* c = nullptr; return c; } }
// ---- A corner of a face between two edges whose other surfaces TOUCH there (2026-12-18, docs/DESIGN.md, "なめらかに
// つながる角" - "接する辺が終わる頂点での見分け"): a tangent edge between the two other surfaces ends in the vertex. Then the
// three surfaces are not in general position there - a fact of the solid, not of the numbers - and the corner is the
// point of the face's surface, the one other surface and a third surface across both curves (below, corner()).
// Until 2026-12-18 that was told ONLY by the determinant of the three normals at the file's vertex being under 1e-6,
// in doubles: a vertex that the file gives a little off the line of touching (where the surfaces touch, a point can lie
// on both within the tolerance and be far from that line) has a determinant above it, the three surfaces themselves
// were given as the corner, and tbBuild could not find their point ("two of the three curves touch").
// Only in a second reading (touchCornerPass, set by ttSolidOfBrep when a reading has refused the solid and has seen
// such a corner - touchCornerSeen); GEONEL_TB_NOTOUCHCORNER / ttNoTouchCorners() turns it off.
inline bool& ttNoTouchCorners() { static bool off = std::getenv("GEONEL_TB_NOTOUCHCORNER") != nullptr; return off; }
namespace stt_detail { inline bool& touchCornerPass() { static bool on = false; return on; } inline bool& touchCornerSeen() { static bool seen = false; return seen; } }
namespace stt_detail { inline bool& wideHints() { static bool w = false; return w; } }  // (set by ttSolidOfBrep for its second reading: the points of spline edges as hints within 16 tolerances - see "the edges" below)
inline bool ttSpecOfBrep(const LooseBrep& inFile, double tol, TtSpec& out, std::string& why, int salt0 = 0, int layout = 0, bool allTouches = false, bool oldRounding = false) {  // allTouches: see "the surfaces whose curves bound one face and that touch exactly", below; oldRounding: the numbers as until 2026-12-08 (see ttSolidOfBrep)
  using namespace stt_detail;
  out = TtSpec(); TbSpec& spec = out.tb; spec.tol = tol; const size_t nF = inFile.faces.size(), nE = inFile.edges.size();
  if (nF == 0) { why = "no faces"; return false; }
  // ---- a B-spline surface (or a surface of extrusion, of revolution) that IS a plane, a cylinder, a sphere, a cone or
  // a torus within a tenth of the tolerance of reading (step.hpp's recognize: every sampled point of it) is read as
  // that surface: it then has an equation, and may touch its neighbours along edges. (The surface moves by that tenth
  // at most; the tangent edges' surfaces may then move by nine tenths more - see below.)
  LooseBrep recognised; const LooseBrep* inR = &inFile; bool anyRecognised = false;
  { std::set<int> used; for (const LooseBFace& f : inFile.faces) if (f.surf >= 0 && f.surf < (int)inFile.surfs.size()) used.insert(f.surf);
    for (int si : used) { const LooseSurface& S0 = inFile.surfs[(size_t)si]; if (S0.kind >= 0 || !S0.nurbs || S0.pts.size() < 6 || ttKeepFreeForm()) continue;
      LooseSurface S = S0; bool flip = false; bool is = false; try { is = step_detail::recognize(S, 0.1 * tol, flip); } catch (const std::exception&) { is = false; }
      if (!is || S.kind < 0 || S.kind > 4) continue;
      if (!anyRecognised) { recognised = inFile; inR = &recognised; anyRecognised = true; }
      recognised.surfs[(size_t)si] = S; if (flip) for (LooseBFace& f : recognised.faces) if (f.surf == si) f.same = !f.same; } }
  const LooseBrep& in0 = *inR;
  for (const LooseBFace& f : in0.faces) if (f.shell != 0) { why = "a void (not yet)"; return false; }
  static const char* kindName[5] = {"plane", "cylinder", "sphere", "cone", "torus"};
  for (const LooseBFace& f : in0.faces) { if (f.surf < 0 || f.surf >= (int)in0.surfs.size()) { why = "a face without a surface"; return false; } const int k = in0.surfs[(size_t)f.surf].kind; if (k > 4 || (k < 0 && !in0.surfs[(size_t)f.surf].nurbs)) { why = "a surface of the file's own kind " + (in0.surfs[(size_t)f.surf].type.empty() ? std::string("?") : in0.surfs[(size_t)f.surf].type) + " (not yet)"; return false; } }
  // ---- 0. surfaces the file gives twice (two flat faces in one plane, two pieces of one cylinder: the same within a
  // tenth of the tolerance) are one surface - otherwise their faces' edges would be curves of two surfaces that coincide
  LooseBrep in = in0;
  { std::vector<int> first; std::set<std::pair<int, int>> adjacent;  // (pairs of file surfaces with an edge between two of their faces)
    { std::map<int, std::vector<int>> surfsOfEdge; for (const LooseBFace& f : in0.faces) for (const auto& l : f.loops) for (const LooseUse& u : l) surfsOfEdge[u.edge].push_back(f.surf);
      for (const auto& kv : surfsOfEdge) if (kv.second.size() == 2 && kv.second[0] != kv.second[1]) adjacent.insert({std::min(kv.second[0], kv.second[1]), std::max(kv.second[0], kv.second[1])});
      // (and two cones with faces that meet in a vertex only: the pieces of the chamfer of a nut, between the points where its rim touches the sides)
      std::map<int, std::set<int>> conesAt; for (const auto& kv : surfsOfEdge) { if (kv.first < 0 || kv.first >= (int)in0.edges.size()) continue; for (int v : {in0.edges[(size_t)kv.first].v0, in0.edges[(size_t)kv.first].v1}) for (int sf : kv.second) if (sf >= 0 && sf < (int)in0.surfs.size() && in0.surfs[(size_t)sf].kind == 3) conesAt[v].insert(sf); }
      for (const auto& kv : conesAt) for (int x : kv.second) for (int y : kv.second) if (x < y) adjacent.insert({x, y}); }
    // (the cones that are one: pairs that meet and have the same tip, axis and angle, and so on from piece to piece)
    std::map<int, int> coneClass; std::function<int(int)> coneOf = [&](int c) { const auto it = coneClass.find(c); return it == coneClass.end() || it->second == c ? c : (coneClass[c] = coneOf(it->second)); };
    for (const auto& pr : adjacent) { const LooseSurface &x = in0.surfs[(size_t)pr.first], &y = in0.surfs[(size_t)pr.second]; if (x.kind != 3 || y.kind != 3) continue;
      const D3 xa = unitD(arr(x.a)), ya3 = unitD(arr(y.a)); const double tx = std::tan(x.ang), ty = std::tan(y.ang);
      if (lenD(crossD(xa, ya3)) < 1e-9 && dotD(xa, ya3) > 0 && std::fabs(x.ang - y.ang) < 1e-9 && std::fabs(tx) > 1e-9 && std::fabs(ty) > 1e-9 && lenD((arr(x.o) - xa * (x.r / tx)) - (arr(y.o) - ya3 * (y.r / ty))) < 0.1 * tol) { const int a = coneOf(pr.first), b = coneOf(pr.second); if (a != b) coneClass[std::max(a, b)] = std::min(a, b); } }
    for (LooseBFace& f : in.faces) {
      const LooseSurface& x = in0.surfs[(size_t)f.surf]; if (x.kind < 0) continue;  // (a free-form surface: itself only)
      const D3 xo = arr(x.o), xa = unitD(arr(x.a)); int same = -1; bool flip = false; const double eps = 0.1 * tol;
      for (int s : first) {
        const LooseSurface& y = in0.surfs[(size_t)s]; if (s == f.surf) { same = s; break; } if (y.kind != x.kind) continue;
        if (x.kind == 3) { if (coneOf(s) == coneOf(f.surf)) { same = s; break; } continue; }  // (one cone written twice, where a face of the one meets a face of the other in an edge or in a vertex: the same tip, axis and angle - see coneClass)
        const D3 yo = arr(y.o), ya = unitD(arr(y.a)), w = xo - yo; const bool par = x.kind == 2 || lenD(crossD(xa, ya)) < 1e-9;
        if (x.kind == 0) { if (par && std::fabs(dotD(w, ya)) < eps) { same = s; flip = dotD(xa, ya) < 0; } }
        else if (x.kind == 1) { if (par && lenD(w - ya * dotD(w, ya)) < eps && std::fabs(x.r - y.r) < eps) same = s; }
        else if (par && lenD(w) < eps && std::fabs(x.r - y.r) < eps && (x.kind == 2 || std::fabs(x.r2 - y.r2) < eps)) same = s;
        if (same >= 0) break;
      }
      if (same < 0) first.push_back(f.surf); else { f.surf = same; if (flip) f.same = !f.same; }
    } }
  // ---- the faces of one surface that meet in an edge are one face
  std::vector<int> group(nF); for (size_t f = 0; f < nF; ++f) group[f] = (int)f;
  std::function<int(int)> find = [&](int x) { return group[(size_t)x] == x ? x : group[(size_t)x] = find(group[(size_t)x]); };
  struct Use { int face; bool fwd; };
  std::vector<std::vector<Use>> uses(nE);
  for (size_t f = 0; f < nF; ++f) for (const auto& l : in.faces[f].loops) for (const LooseUse& u : l) { if (u.edge < 0 || u.edge >= (int)nE) { why = "a face with an edge that is none"; return false; } uses[(size_t)u.edge].push_back(Use{(int)f, u.fwd}); }
  std::vector<char> keep(nE, 0);
  for (size_t e = 0; e < nE; ++e) {
    if (uses[e].empty()) continue;
    if (uses[e].size() != 2) { why = "an edge with " + std::to_string(uses[e].size()) + " faces (the boundary is not closed)"; return false; }
    const LooseBFace &a = in.faces[(size_t)uses[e][0].face], &b = in.faces[(size_t)uses[e][1].face];
    if (a.surf == b.surf) { if (a.same != b.same) { why = "two faces of one surface with different sides meet in an edge"; return false; } group[(size_t)find(uses[e][0].face)] = find(uses[e][1].face); }
    else keep[e] = 1;
  }
  D3 lo{{1e300, 1e300, 1e300}}, hi{{-1e300, -1e300, -1e300}};
  std::vector<std::vector<D3>> pts(nE);
  for (size_t e = 0; e < nE; ++e) if (!uses[e].empty()) { if (in.edges[e].v0 < 0 || in.edges[e].v1 < 0) { why = "an edge without its vertices"; return false; } pts[e] = tbEdgePoints(in, in.edges[e], 64, 2048); for (const D3& x : pts[e]) for (size_t k = 0; k < 3; ++k) { lo[k] = std::min(lo[k], x[k]); hi[k] = std::max(hi[k], x[k]); } }
  if (!(lo[0] <= hi[0])) { why = "no edges"; return false; }
  // ---- a flat face lies to the left of its bounds, seen from where it looks - as in step_tb.hpp's tbSpecOfBrep, and
  // for its reason: the patch of a plane is larger than the solid, so nothing later sees a flat face that looks the
  // wrong way. Until 2026-12-12 this was not asked here: a prism with a tangent edge whose flat face at that edge was
  // written looking the other way was read - as a solid with a smooth edge where the file has a cusp, as one with a
  // cusp (refused, while cusps were) where the file has a smooth edge. The side of a face at a tangent edge is what
  // tells a cusp from a smooth edge, so it must be the side the bounds give.
  for (size_t f = 0; f < nF && tbFileSieves(); ++f) { const LooseBFace& fc = in.faces[f]; if (fc.surf < 0 || fc.surf >= (int)in.surfs.size() || in.surfs[(size_t)fc.surf].kind != 0 || fc.loops.empty()) continue;
    D3 A{{0, 0, 0}}; double len = 0; bool whole = true;
    for (const auto& l : fc.loops) { std::vector<D3> poly; for (const LooseUse& u : l) { if (u.edge < 0 || u.edge >= (int)nE || pts[(size_t)u.edge].empty()) { whole = false; break; } std::vector<D3> q = pts[(size_t)u.edge]; if (!u.fwd) std::reverse(q.begin(), q.end()); poly.insert(poly.end(), q.begin(), q.end()); }
      if (!whole) break;
      for (size_t k = 0; k < poly.size(); ++k) { const D3 a = poly[k] - poly[0], b = poly[(k + 1) % poly.size()] - poly[0]; A = A + crossD(a, b) * 0.5; len += lenD(b - a); } }
    if (!whole) continue;  // (an edge that is not there: refused below, with its own reason)
    const double along = dotD(A, unitD(arr(in.surfs[(size_t)fc.surf].a))) * (fc.same ? 1.0 : -1.0);
    if (!(along > 1e-12 * len * len)) { why = "a flat face whose bounds do not run round it to the left (the face looks the wrong way, or its bounds run the wrong way round, or it has no area)"; return false; } }
  const double diag = lenD(hi - lo);
  // ---- The lengths of the file as rational numbers: EXACTLY as step_tb.hpp's tbSpecOfBrep rounds them (2026-12-09) - in
  // the unit of the reading (tbReadUnit, the caller's; 0: the solid's own, the power of two below its size), the
  // simplest rational within 1e-12 of the number in that unit (snapL). A plane, a radius, a point of an axis, a centre
  // that touching does not ask to move is then THE SAME rational number whichever of the two readers reads the solid:
  // faces that are flush in a file are flush between a solid with rounded edges and one without. What cannot be the
  // same is said in docs/DESIGN.md ("2 つの道の丸め"): what the equations of touching move (the axes of the rounding
  // cylinders, mostly), directions that touching makes rational unit vectors, planes put through a vertex of four.
  // (Until then: within 1e-9 of min(1, unit) - other rationals than step_tb.hpp's wherever a number is not short.)
  const double unitOfRead = tbReadUnit() > 0 ? tbReadUnit() : tbUnitOf(diag); const Q unitOfReadQ = Q::fromDouble(unitOfRead);
  auto snapL = [&](double x) { return step_detail::snapQ(x / unitOfRead) * unitOfReadQ; };
  auto snapL3 = [&](const double* x) { return V3(snapL(x[0]), snapL(x[1]), snapL(x[2])); };
  auto snapQ3 = [&](const double* x) { return V3(step_detail::snapQ(x[0]), step_detail::snapQ(x[1]), step_detail::snapQ(x[2])); };
  // ---- the free-form surfaces (B-spline surfaces; surfaces of extrusion and of revolution as the B-spline surface
  // they are): their patches as step_tb.hpp makes them. They have no equation here: no tangent edge may lie on them.
  std::map<int, std::vector<BezierPatch>> freeP; std::map<int, std::vector<PatchD>> freeD;
  for (size_t f = 0; f < nF; ++f) { const int si = in.faces[f].surf; const LooseSurface& ls = in.surfs[(size_t)si]; if (ls.kind >= 0 || freeP.count(si)) continue;
    std::string w; if (!stt_detail::freePatches(in, si, pts, tol, freeP[si], w, oldRounding ? 0.0 : unitOfRead)) { why = w; return false; }
    for (const BezierPatch& bp : freeP[si]) freeD[si].emplace_back(bp); }
  // ---- which edges are tangent (doubles: the file's own surfaces)
  auto normalD = [&](int si, const D3& p) { const LooseSurface& ls = in.surfs[(size_t)si]; if (ls.kind < 0) return unitD(footOn(freeD.at(si), p).N);
    const D3 o = arr(ls.o), a = unitD(arr(ls.a)), d = p - o, rad = unitD(d - a * dotD(d, a));
    return ls.kind == 0 ? a : ls.kind == 1 ? rad : ls.kind == 2 ? unitD(d) : ls.kind == 3 ? unitD(rad * std::cos(ls.ang) - a * std::sin(ls.ang)) : unitD(d - rad * ls.r); };
  // A tangent edge on a free-form surface (the other surface has an equation): read where it runs along a BORDER of the
  // free-form surface and is a line or a circle that can lie on the other surface with rational numbers
  // (step_tb_tangent_free.hpp). Found out here in doubles: which border, what curve, how it lies to the other surface.
  struct FreeTan { int sF = -1, sB = -1, side = -1; bool rail = false; bool circle = false; int sub = 0; D3 a{{0, 0, 0}}, b{{0, 0, 0}}; double R = 0; bool conic = false; D3 mj{{0, 0, 0}}; double hA = 0, hB = 0; };  // conic (with circle): an ellipse - on a cylinder its section by the plane through a with the unit normal b; on a plane the centre a, the unit direction mj of the longer axis, the half axes hA >= hB  // a: a point of the line / the centre; b: the unit direction / the unit normal; sub (a torus): 0 a circle round its axis, 1 a circle of its tube
  std::map<int, FreeTan> freeTan; std::map<int, std::vector<std::array<tb_detail::SideMate, 4>>> freeMates;
  auto classifyFree = [&](size_t e, int sa, int sb, FreeTan& ft) {
    const bool fa = in.surfs[(size_t)sa].kind < 0, fb = in.surfs[(size_t)sb].kind < 0;
    if (fa && fb) { why = "a tangent edge between two free-form surfaces (not yet)"; return false; }
    ft.sF = fa ? sa : sb; ft.sB = fa ? sb : sa; const LooseSurface& ls = in.surfs[(size_t)ft.sF]; const LooseSurface& bs = in.surfs[(size_t)ft.sB]; const step_detail::Nurbs& nb = *ls.nurbs;
    if (!freeMates.count(ft.sF)) freeMates[ft.sF] = tb_detail::seamsOf(freeP.at(ft.sF));
    const size_t m = pts[e].size();
    // the sides of the patch that the three probes lie on and that are borders of the surface (a probe in a corner of a patch lies on two sides): one side must be common to the three
    { bool can[4] = {true, true, true, true};
      for (int k = 0; k < 3; ++k) { const SFoot f = footOn(freeD.at(ft.sF), pts[e][m * (size_t)(k + 1) / 4]); const double ee = 1e-6; bool on[4] = {false, false, false, false};
        if (f.patch >= 0) { on[0] = f.v < ee; on[1] = f.u > 1 - ee; on[2] = f.v > 1 - ee; on[3] = f.u < ee; for (int sd = 0; sd < 4; ++sd) if (on[sd] && freeMates.at(ft.sF)[(size_t)f.patch][(size_t)sd].patch >= 0) on[sd] = false; }
        if (std::getenv("GEONEL_TBDBG") && !(on[0] || on[1] || on[2] || on[3])) std::printf("dbg: edge %zu on free-form file surface %d (other: %d, kind %d): probe %d at patch %d (u, v) = (%.9g, %.9g), distance %.3g\n", e, ft.sF, ft.sB, bs.kind, k, f.patch, f.u, f.v, f.dist);
        for (int sd = 0; sd < 4; ++sd) can[sd] = can[sd] && on[sd]; }
      ft.side = -1; for (int sd = 0; sd < 4 && ft.side < 0; ++sd) if (can[sd]) ft.side = sd;
      if (ft.side < 0) { why = "a tangent edge on a free-form surface, not along a border of it (not yet)"; return false; } }
    // the border curve (sampled) and its row of control points
    const bool alongV = ft.side == 3 || ft.side == 1; const int n = alongV ? nb.nv : nb.nu, mm = alongV ? nb.nu : nb.nv; const int da = alongV ? nb.dv : nb.du, db = alongV ? nb.du : nb.dv;
    const std::vector<double>& ka = alongV ? nb.kv : nb.ku; const std::vector<double>& kb = alongV ? nb.ku : nb.kv; const bool first = ft.side == 3 || ft.side == 0;
    const double t0 = ka[(size_t)da], t1 = ka[(size_t)n], s0 = first ? kb[(size_t)db] : kb[(size_t)mm];
    std::vector<D3> q; for (int i = 0; i <= 16; ++i) { double x[3]; const double t = t0 + (t1 - t0) * i / 16.0; if (alongV) nb.eval(s0, t, x); else nb.eval(t, s0, x); q.push_back({{x[0], x[1], x[2]}}); }
    // (points of the border inside every span of its knots, four each: a border that is a polynomial spline only
    // follows its circle or ellipse, and swings about it between its joints - the 17 points above may all be joints.
    // polyRow: no weights along the border - then it is no exact circle, and what is read below is what fits those points)
    std::vector<D3> dense; for (int sp = da; sp < n; ++sp) if (ka[(size_t)sp] < ka[(size_t)sp + 1]) for (int a4 = 0; a4 < 4 && dense.size() < 1024; ++a4) { double x[3]; const double t = ka[(size_t)sp] + (ka[(size_t)sp + 1] - ka[(size_t)sp]) * (a4 + 0.5) / 4; if (alongV) nb.eval(s0, t, x); else nb.eval(t, s0, x); dense.push_back({{x[0], x[1], x[2]}}); }
    bool polyRow = true; if (nb.w.size() == nb.xyz.size()) for (int j = 0; j < n; ++j) { const size_t i = alongV ? (size_t)((first ? 0 : mm - 1) * nb.nv + j) : (size_t)(j * nb.nv + (first ? 0 : mm - 1)); if (std::fabs(nb.w[i] - nb.w[alongV ? (size_t)((first ? 0 : mm - 1) * nb.nv) : (size_t)(first ? 0 : mm - 1)]) > 1e-12 * std::fabs(nb.w[i])) polyRow = false; }
    bool line = false;
    { const D3 d = q.back() - q.front(); const double L = lenD(d); if (L > 1e-9 * diag) { const D3 u = d * (1 / L); double dev = 0; for (int j = 0; j < n; ++j) { const auto& c = alongV ? nb.xyz[(size_t)((first ? 0 : mm - 1) * nb.nv + j)] : nb.xyz[(size_t)(j * nb.nv + (first ? 0 : mm - 1))]; const D3 w = D3{{c[0], c[1], c[2]}} - q.front(); dev = std::max(dev, lenD(w - u * dotD(w, u))); }
        if (dev <= 0.1 * tol) { line = true; ft.a = (q.front() + q.back()) * 0.5; ft.b = u; } } }
    if (!line) { const D3 a = q[0], b = q[5], c = q[11]; const D3 nn = crossD(b - a, c - a); const double ln = lenD(nn); bool circle = false;
      if (ln > 1e-12 * diag * diag) { const D3 nz = nn * (1 / ln), ab = b - a, ac = c - a; const D3 ctr = a + (crossD(nn, ab) * dotD(ac, ac) - crossD(nn, ac) * dotD(ab, ab)) * (1 / (2 * ln * ln)); const double R = lenD(a - ctr); double cd = 0;
        for (const D3& x : q) { const D3 w = x - ctr; cd = std::max(cd, std::max(std::fabs(dotD(w, nz)), std::fabs(lenD(w) - R))); }
        if (cd <= 0.1 * tol) { circle = true; ft.circle = true; ft.a = ctr; ft.b = nz; ft.R = R;
          if (polyRow && !dense.empty()) { double r0 = 1e300, r1 = -1e300; for (const D3& x : dense) { const D3 w = x - ctr; const double rr = lenD(w - nz * dotD(w, nz)); r0 = std::min(r0, rr); r1 = std::max(r1, rr); } ft.R = 0.5 * (r0 + r1); } } }
      // An ellipse (2026-12-08): on a cylinder the section by a plane, on a plane any ellipse - of the whole border (points inside every span of it)
      if (!circle && (bs.kind == 0 || bs.kind == 1)) { std::vector<D3> q2 = dense; for (const D3& x : q) q2.push_back(x);
        D3 g, nz; if (planeOfPoints(q2, 0.1 * tol, g, nz)) {
          if (bs.kind == 1) { circle = true; ft.circle = true; ft.conic = true; ft.a = g; ft.b = nz; }
          else { D3 ctr, mj; double hA = 0, hB = 0; if (ellipseOfPoints(q2, g, nz, 0.1 * tol, ctr, mj, hA, hB) && hB > 0.05 * hA) { circle = true; ft.circle = true; ft.conic = true; ft.a = ctr; ft.b = nz; ft.mj = mj; ft.hA = hA; ft.hB = hB; ft.R = hB; } } } }
      if (!circle) {
        // (2026-12-16) on a plane: a RAIL when every point of the border is in the file's plane (within a tenth of the
        // tolerance) - the border row is put into the exact plane, the row next to it too, and the curve of the tangent
        // edge is the border itself (freeChain; tb_tangent.hpp, "a rail"). Only in the second reading.
        bool inPlane = bs.kind == 0; if (inPlane) { const D3 po = arr(bs.o), pn = unitD(arr(bs.a)); for (const std::vector<D3>* v : {&q, &dense}) for (const D3& x : *v) if (std::fabs(dotD(x - po, pn)) > 0.1 * tol) inPlane = false; }
        if (std::getenv("GEONEL_TBDBG") && bs.kind == 0) { const D3 po = arr(bs.o), pn = unitD(arr(bs.a)); double w = 0; for (const std::vector<D3>* v : {&q, &dense}) for (const D3& x : *v) w = std::max(w, std::fabs(dotD(x - po, pn))); std::printf("dbg: rail? edge %zu, free-form file surface %d side %d on plane %d: off the plane by %.3g (tolerance %.3g), pass %d%c", e, ft.sF, ft.side, ft.sB, w, tol, (int)stt_detail::railPass(), 10); }
        if (inPlane && !ttNoRails()) { if (stt_detail::railPass()) { ft.rail = true; return true; } stt_detail::railSeen() = true; }
        why = std::string("a tangent edge along a border of a free-form surface that is neither a line nor a circle, on a ") + kindName[bs.kind] + " (not yet)"; return false; } }
    // how it lies to the other surface
    const D3 bo = arr(bs.o), ba = unitD(arr(bs.a)); const double par = std::fabs(dotD(ft.b, ba)); const D3 wc = ft.a - bo; const double off = lenD(wc - ba * dotD(wc, ba)); bool ok = true;
    // A circle round the axis of the other surface, or (a torus) in a half plane through its axis: told from the points of
    // the border themselves (the centre of a short arc is not known well) - then the centre is taken on the axis. It is
    // put on the exact circle afterwards, and what moves is measured.
    bool coax = false, merid = false;
    if (ft.circle && (bs.kind == 1 || bs.kind == 3 || bs.kind == 4)) {
      double h0 = 1e300, h1 = -1e300, r0 = 1e300, r1 = -1e300; for (const D3& x : (polyRow && !dense.empty() ? dense : q)) { const D3 w = x - bo; const double h = dotD(w, ba), rr = lenD(w - ba * h); h0 = std::min(h0, h); h1 = std::max(h1, h); r0 = std::min(r0, rr); r1 = std::max(r1, rr); }
      coax = h1 - h0 < tol && r1 - r0 < tol;
      if (coax) { ft.a = bo + ba * (0.5 * (h0 + h1)); ft.b = ba; ft.R = 0.5 * (r0 + r1); ft.conic = false; }
      else if (bs.kind == 4) { const D3 w = q[8] - bo; const D3 rad = w - ba * dotD(w, ba); const double l = lenD(rad);
        if (l > 1e-9 * diag) { const D3 u = rad * (1 / l), side = crossD(ba, u); merid = true; for (const D3& x : q) if (std::fabs(dotD(x - bo, side)) >= tol || dotD(x - bo, u) <= 0) merid = false; } }
    }
    if (std::getenv("GEONEL_TBDBG")) std::printf("dbg: edge %zu: border of free-form file surface %d, a %s (R %.6g) on file surface %d (kind %d): |cos| to its axis %.12g, off its axis %.3g, round the axis %d, in a half plane of the axis %d\n", e, ft.sF, ft.circle ? "circle" : "line", ft.R, ft.sB, bs.kind, par, off, (int)coax, (int)merid);
    if (bs.kind == 0) ok = ft.conic ? par > 1 - 1e-6 : ft.circle || par < 1e-6;
    else if (bs.kind == 1) ok = ft.conic ? par > 0.05 : ft.circle ? coax : par > 1 - 1e-9;
    else if (bs.kind == 2) ok = ft.circle;
    else if (bs.kind == 3) ok = !ft.circle || coax;
    else if (bs.kind == 4) { if (coax) ft.sub = 0; else if (merid) ft.sub = 1; else ok = false; }
    if (!ok) { why = std::string("a tangent edge along a border of a free-form surface: a ") + (ft.conic ? "plane curve" : ft.circle ? "circle" : "line") + " that lies on the " + kindName[bs.kind] + " in a way not read yet"; return false; }
    return true;
  };
  std::vector<char> tang(nE, 0); bool anyTangent = false; std::string censusWhy;
  for (size_t e = 0; e < nE; ++e) if (keep[e]) {
    const int sa = in.faces[(size_t)uses[e][0].face].surf, sb = in.faces[(size_t)uses[e][1].face].surf; const size_t m = pts[e].size(); int small = 0;
    for (int k = 0; k < 3; ++k) if (lenD(crossD(normalD(sa, pts[e][m * (size_t)(k + 1) / 4]), normalD(sb, pts[e][m * (size_t)(k + 1) / 4]))) < 1e-3) ++small;
    if (small == 3 && (in.surfs[(size_t)sa].kind < 0 || in.surfs[(size_t)sb].kind < 0)) { FreeTan ft; if (!classifyFree(e, sa, sb, ft)) { if (stt_detail::edgeCensus()) { if (censusWhy.empty()) censusWhy = why; ++(*stt_detail::edgeCensus())[why]; continue; } return false; } freeTan[(int)e] = ft; tang[e] = 2; continue; }
    if (small == 3) { tang[e] = 1; anyTangent = true; } else if (small) { why = "an edge along which its two faces touch in part (not yet)"; if (stt_detail::edgeCensus()) { if (censusWhy.empty()) censusWhy = why; ++(*stt_detail::edgeCensus())[why]; continue; } return false; }
  }
  if (!censusWhy.empty()) { why = censusWhy; return false; }
  (void)anyTangent;  // (none: the faces that touched were two pieces of one surface, or the solid has none - it is read all the same)
  // ---- 1. directions: rational unit vectors, perpendicular / parallel where touching asks for it
  struct Dir { D3 d; V3 q; bool fixed = false; std::set<int> perp; bool skew = false; V3 e1; };  // skew (2026-12-09): q is NO unit vector (the axis of cylinders across two planes whose sine to each other is not rational - see below); e1: a rational unit vector across q
  std::vector<Dir> dirs; std::map<int, std::pair<int, int>> dirOf;  // file surface -> (class, sign)
  auto dirClass = [&](const D3& d0) { const D3 d = unitD(d0); for (size_t k = 0; k < dirs.size(); ++k) if (lenD(crossD(d, dirs[k].d)) < 1e-7) return std::make_pair((int)k, dotD(d, dirs[k].d) > 0 ? 1 : -1); Dir x; x.d = d; dirs.push_back(x); return std::make_pair((int)dirs.size() - 1, 1); };
  std::set<int> usedSurf; for (const LooseBFace& f : in.faces) usedSurf.insert(f.surf);
  for (int s : usedSurf) if (in.surfs[(size_t)s].kind != 2 && in.surfs[(size_t)s].kind >= 0) dirOf[s] = dirClass(arr(in.surfs[(size_t)s].a));
  auto kindOf = [&](int s) { return in.surfs[(size_t)s].kind; };
  auto dD = [&](int s) { return dirs[(size_t)dirOf.at(s).first].d * (double)dirOf.at(s).second; };  // (the file's direction, as its class has it)
  auto ordered = [&](int a, int b) { return kindOf(a) < kindOf(b) || (kindOf(a) == kindOf(b) && a < b) ? std::make_pair(a, b) : std::make_pair(b, a); };  // (the pairs of file surfaces that touch: the lower kind first)
  std::set<std::pair<int, int>> tpairs;
  for (size_t e = 0; e < nE; ++e) if (tang[e] == 1) tpairs.insert(ordered(in.faces[(size_t)uses[e][0].face].surf, in.faces[(size_t)uses[e][1].face].surf));
  // (2026-12-09) allTouches: and a plane and a cylinder, or two cylinders of one direction, whose curves bound ONE face
  // and that touch in the file's numbers to within 1e-9 of the size of the solid, with no tangent edge between them
  // (a rounding that ends on the line where it touches the next surface: the circles of the two in the plane across
  // them touch). They join the equations of touching, so that they touch EXACTLY in the numbers made (they are then
  // found, and proved to touch, with the joints below). Asked for only after the solid was refused: see ttSolidOfBrep.
  std::map<std::pair<int, int>, D3> extraMid;  // (a point of the line where such a pair touches, in doubles: where the tangent edge would be)
  if (allTouches) { std::map<int, std::set<int>> around;
    for (size_t e = 0; e < nE; ++e) { const int fa = uses[e][0].face, fb = uses[e][1].face, sa = in.faces[(size_t)fa].surf, sb = in.faces[(size_t)fb].surf; if (sa == sb) continue; around[fa].insert(sb); around[fb].insert(sa); }
    const double eps = 1e-9 * diag;
    for (const auto& kv : around) for (int a0 : kv.second) for (int b0 : kv.second) { if (!(a0 < b0)) continue; const auto pr = ordered(a0, b0); if (tpairs.count(pr)) continue;
      const int a = pr.first, b = pr.second; const LooseSurface &A = in.surfs[(size_t)a], &B = in.surfs[(size_t)b]; const D3 aA = unitD(arr(A.a)), aB = unitD(arr(B.a)), oA = arr(A.o), oB = arr(B.o);
      if (A.kind == 0 && B.kind == 1) { const double h = dotD(aA, oB - oA); if (std::fabs(dotD(aA, aB)) < 1e-9 && std::fabs(std::fabs(h) - B.r) < eps) { tpairs.insert(pr); extraMid[pr] = oB - aA * h; } }
      else if (A.kind == 1 && B.kind == 1 && dirOf.at(a).first == dirOf.at(b).first) { const D3 w0 = oB - oA, w = w0 - aA * dotD(w0, aA); const double dist = lenD(w); if (!(dist > eps)) continue;
        if (std::fabs(dist - (A.r + B.r)) < eps) { tpairs.insert(pr); extraMid[pr] = oA + w * (A.r / dist); }
        else if (std::fabs(dist - std::fabs(A.r - B.r)) < eps) { tpairs.insert(pr); extraMid[pr] = oA + w * ((A.r > B.r ? A.r : -A.r) / dist); } } } }
  // ---- the points where a circle and a line of one plane touch (TbSpec::kiss): a vertex of three surfaces - a plane A
  // across the axis of a cylinder or a cone B, and a plane C along that axis - in which four edges end, two between A
  // and B (arcs of the circle of B in A) and two between A and C (pieces of the line of C in A: the rim of a
  // countersink that touches the side of a nut) or two between B and C (pieces of the curve of B in C, which turns
  // back there: the chamfer of a nut). The three surfaces are not in general position there.
  // Found here in doubles (the file's surfaces: the line touches the circle within the tolerance); then C is put
  // exactly along the axis (directions), at exactly the radius of the circle from it (lengths), and the point is the
  // point of A, C and the plane M through the axis and across C. That the three surfaces have NO OTHER common point
  // is proved by ttProve from their equations.
  struct KissAt { int A = -1, B = -1, C = -1, sg = 1, M = -1; V3 X, m; Q md; }; std::map<int, KissAt> kissAt;  // by file vertex
  { std::map<int, std::vector<int>> ev; for (size_t e = 0; e < nE; ++e) if (keep[e]) for (int v : {in.edges[e].v0, in.edges[e].v1}) if (v >= 0 && v < (int)in.verts.size()) ev[v].push_back((int)e);
    for (const auto& kv : ev) {
      if (kv.second.size() != 4) continue; bool tan = false; std::set<int> ss;
      for (int e : kv.second) { if (tang[(size_t)e]) tan = true; for (const Use& u : uses[(size_t)e]) ss.insert(in.faces[(size_t)u.face].surf); }
      if (tan || ss.size() != 3) continue;
      int B = -1, pl[2] = {-1, -1}, np = 0; bool other = false; for (int x : ss) { if (kindOf(x) == 0) { if (np < 2) pl[np] = x; ++np; } else if (kindOf(x) == 1 || kindOf(x) == 3) B = x; else other = true; }
      if (other || np != 2 || B < 0) continue;
      for (int w = 0; w < 2; ++w) {
        const int A = pl[w], C = pl[1 - w]; if (dirOf.at(A).first != dirOf.at(B).first || dirOf.at(C).first == dirOf.at(B).first || std::fabs(dotD(dD(C), dD(B))) > 1e-6) continue;
        int nAB = 0, nAC = 0, nBC = 0; for (int e : kv.second) { const int x = in.faces[(size_t)uses[(size_t)e][0].face].surf, y = in.faces[(size_t)uses[(size_t)e][1].face].surf; if ((x == A && y == B) || (x == B && y == A)) ++nAB; if ((x == A && y == C) || (x == C && y == A)) ++nAC; if ((x == B && y == C) || (x == C && y == B)) ++nBC; }
        if (nAB != 2 || !((nAC == 2 && nBC == 0) || (nAC == 0 && nBC == 2))) continue;  // (or two between B and C instead - pieces of the hyperbola of a cone in C, which has its vertex there: the chamfer of a nut)
        const LooseSurface &sa = in.surfs[(size_t)A], &sb = in.surfs[(size_t)B], &sc = in.surfs[(size_t)C]; const D3 a = unitD(arr(sb.a)), nC = unitD(arr(sc.a));
        const double tau = dotD(arr(sa.o) - arr(sb.o), a), rho = sb.kind == 1 ? sb.r : sb.r + tau * std::tan(sb.ang); const D3 c0 = arr(sb.o) + a * tau; const double dist = dotD(nC, c0 - arr(sc.o));
        if (!(rho > tol) || std::fabs(std::fabs(dist) - rho) > tol || lenD(in.verts[(size_t)kv.first] - (c0 - nC * dist)) > tol) continue;
        KissAt k; k.A = A; k.B = B; k.C = C; kissAt[kv.first] = k; break;
      }
    }
    for (const auto& kv : kissAt) { const int cb = dirOf.at(kv.second.B).first, cc = dirOf.at(kv.second.C).first; dirs[(size_t)cb].perp.insert(cc); dirs[(size_t)cc].perp.insert(cb); } }
  // (cones at tangent edges: the cosine and the sine of the half angle are rational - one point of the unit circle for
  //  every angle of the file; then the tangent planes of the cone have rational unit normals)
  struct AngPt { double ang; Q C, S; }; std::vector<AngPt> angPts; std::set<int> tcones; std::vector<std::pair<int, int>> planeCone;  // (plane, cone)
  auto angOf = [&](int s) -> const AngPt& { const double a = std::fabs(in.surfs[(size_t)s].ang); for (const AngPt& x : angPts) if (std::fabs(x.ang - a) < 1e-9) return x; const std::pair<Q, Q> cs = unitCircleNear(std::cos(a), std::sin(a)); angPts.push_back(AngPt{a, cs.first, cs.second}); return angPts.back(); };
  for (const auto& kv : freeTan) if (in.surfs[(size_t)kv.second.sB].kind == 3) tcones.insert(kv.second.sB);  // (a cone that a free-form surface touches: its angle rational too)
  auto slopeOwn = [&](int s) { const AngPt& x = angOf(s); return (in.surfs[(size_t)s].ang < 0 ? Q(0) - x.S : x.S) / x.C; };  // (the radius grows by this much per unit along the cone's own axis)
  auto mOwn = [&](int s) { return tcones.count(s) ? slopeOwn(s) : snapS(std::tan(in.surfs[(size_t)s].ang)); };  // (the slope a cone is made with: rational)
  auto simpleDir = [&](Dir& x) { const V3 v(heal_detail::simplestNear(x.d[0], 1e-9), heal_detail::simplestNear(x.d[1], 1e-9), heal_detail::simplestNear(x.d[2], 1e-9)); if (dot(v, v) == Q(1)) { x.q = v; x.fixed = true; } };
  // ---- the surfaces of the solids of the same file read before (step_tb.hpp, TbShared; 2026-12-10): a plane, a cylinder,
  // a sphere or a torus of this solid that is one of them takes its direction and its lengths from it - the direction
  // put before all others, the lengths as the first of the soft equations (below), so that they stand wherever touching
  // lets them. What touching moves all the same is not the surface of the list any more: nothing is lost by that, the
  // solid is the one this reader makes. (A cone is not taken: its angle is put on the unit circle here. A cylinder whose
  // axis is no unit vector - skew - is not put on the list.)
  TbShared* const shared = tbShared(); if (shared) shared->made.clear();
  std::map<int, const TbSharedSurface*> shOf;
  if (shared && shared->take) for (int s : usedSurf) { const int k = kindOf(s); if (k < 0 || k == 3) continue; const int at = shared->find(in.surfs[(size_t)s]); if (at < 0) continue; shOf[s] = &shared->list[(size_t)at]; ++shared->taken; }
  auto shAgainst = [&](int s) { return dotD(shOf.at(s)->a, unitD(arr(in.surfs[(size_t)s].a))) < 0; };  // (the surface of the list looks the other way than the file's surface s)
  auto shDir = [&](int s) { const TbSharedSurface* sh = shOf.at(s); const V3 v = kindOf(s) == 0 ? sh->n : sh->e3; return shAgainst(s) ? v * Q(-1) : v; };  // (the list's direction, along the file's direction of s)
  for (auto it = shOf.begin(); it != shOf.end();) { const int s = it->first; if (kindOf(s) == 2) { ++it; continue; }
    const V3 v = shDir(s) * Q(dirOf.at(s).second); Dir& x = dirs[(size_t)dirOf.at(s).first];
    if (dot(v, v) != Q(1)) { if (kindOf(s) == 0) ++it; else it = shOf.erase(it); continue; }  // (a plane whose normal is no unit vector: taken where it touches nothing - below)
    if (!x.fixed) { x.q = v; x.fixed = true; } else if (!isZero(x.q - v) && kindOf(s) != 0) { it = shOf.erase(it); continue; }  // (another surface of the list has put this direction otherwise)
    ++it; }
  // (a plane of the file that touches nothing: as step_tb.hpp reads it - or the plane of the list it is)
  auto filePlane = [&](int sf, V3& n, Q& d) { const auto it = shOf.find(sf); if (it != shOf.end()) { n = shDir(sf); d = shAgainst(sf) ? Q(0) - it->second->d : it->second->d; return; }
    const LooseSurface& ls = in.surfs[(size_t)sf]; n = snapQ3(ls.a); d = dot(n, snapL3(ls.o)); };
  for (Dir& x : dirs) if (!x.fixed) simpleDir(x);
  for (const auto& pr : tpairs) {
    const int ka = kindOf(pr.first), kb = kindOf(pr.second), ca = ka == 2 ? -1 : dirOf.at(pr.first).first, cb = kb == 2 ? -1 : dirOf.at(pr.second).first;
    auto unsupported = [&] { why = std::string("a tangent edge between a ") + kindName[ka] + " and a " + kindName[kb] + " (not yet)"; return false; };
    if (ka == 0 && kb == 1) { if (ca == cb) return unsupported(); dirs[(size_t)ca].perp.insert(cb); dirs[(size_t)cb].perp.insert(ca); }
    else if (ka == 1 && kb == 1) { if (ca != cb) return unsupported(); }
    else if (ka == 0 && kb == 4) { if (ca != cb) return unsupported(); }
    else if (ka == 1 && kb == 4) { if (ca != cb) { if (std::fabs(dotD(dirs[(size_t)ca].d, dirs[(size_t)cb].d)) > 1e-6) return unsupported(); dirs[(size_t)ca].perp.insert(cb); dirs[(size_t)cb].perp.insert(ca); } }
    else if ((ka == 1 && kb == 2) || (ka == 2 && kb == 4)) {}
    else if (ka == 2 && kb == 3) { if (!(std::fabs(in.surfs[(size_t)pr.second].ang) > 1e-6)) return unsupported(); tcones.insert(pr.second); }  // (a ball in a cone, 2026-12-10: the cone's angle rational, as where a torus touches it)
    else if (ka == 0 && kb == 3) { if (ca == cb || !(std::fabs(in.surfs[(size_t)pr.second].ang) > 1e-6)) return unsupported(); tcones.insert(pr.second); planeCone.push_back(pr); }
    else if (ka == 3 && kb == 3) { if (ca != cb) { why = "a tangent edge between two cones whose axes are not parallel (not yet)"; return false; } if (std::fabs(std::fabs(in.surfs[(size_t)pr.first].ang) - std::fabs(in.surfs[(size_t)pr.second].ang)) > 1e-9) { why = "a tangent edge between two cones of different angles (not yet)"; return false; } tcones.insert(pr.first); tcones.insert(pr.second); }
    else if (ka == 3 && kb == 4) { if (ca != cb) { why = "a tangent edge between a cone and a torus whose axes are not parallel (not yet)"; return false; } tcones.insert(pr.first); }
    else if (ka == 4 && kb == 4) { if (ca != cb) { why = "a tangent edge between two tori whose axes are not parallel (not yet)"; return false; } }
    else return unsupported();
  }
  std::map<int, std::vector<int>> conesOfPlaneClass; for (const auto& pc : planeCone) conesOfPlaneClass[dirOf.at(pc.first).first].push_back(pc.second);
  // (a plane and a cone whose directions are simple already: the sine of the cone's half angle is what they say - if that
  //  is the file's angle within 1e-8 and its cosine is rational; else the angle is put on the unit circle by itself and the check below refuses)
  for (const auto& pc : planeCone) { const Dir &dp = dirs[(size_t)dirOf.at(pc.first).first], &dc = dirs[(size_t)dirOf.at(pc.second).first]; if (!dp.fixed || !dc.fixed) continue;
    Q h = dot(dp.q, dc.q), C; if (h.sign() < 0) h = Q(0) - h; const double ang = std::fabs(in.surfs[(size_t)pc.second].ang);
    if (h.sign() == 0 || !rationalSqrt(Q(1) - h * h, C) || C.sign() == 0 || std::fabs(std::asin(h.toDouble()) - ang) > 1e-8) continue;
    if (C.sign() < 0) C = Q(0) - C; bool have = false; for (const AngPt& x : angPts) if (std::fabs(x.ang - ang) < 1e-9) have = true; if (!have) angPts.push_back(AngPt{ang, C, h}); }
  { // (the classes that touching speaks of; simple ones first, then one by one - each against those already put)
    std::set<int> need; for (const auto& pr : tpairs) for (int s : {pr.first, pr.second}) if (kindOf(s) != 2) need.insert(dirOf.at(s).first);
    for (const auto& kv : kissAt) { need.insert(dirOf.at(kv.second.B).first); need.insert(dirOf.at(kv.second.C).first); }
    // (2026-12-09) A direction that is to be across TWO directions put already is their cross product - a unit vector
    // only when the sine of the two is rational. Round a closed ring of planes and cylinders (the sides of a pyramid
    // and the roundings of its edges) the last one put finds a sine that is not: of four planes with rational unit
    // normals the four sines are all rational only on a surface without a rational parametrisation (for the pyramid
    // of four equal sides: nowhere - 1 - c^4 is no square, Fermat). What need NOT be a unit vector is the axis of a
    // cylinder: its equation |(x - o) x a|^2 = r^2 a . a and its patches (ttCylinderSkew) are rational for any
    // rational a that has ONE rational unit vector across it - the normal of a plane it touches. So, when the order
    // above ends in such a sine, the directions are put again: first every class that must be a unit vector (planes,
    // cones, tori, cylinders that touch another cylinder or a torus, ...), each against those put; then the classes
    // of cylinders that touch planes and spheres only (skewable) - across two planes put already: their cross
    // product, of nearly the length 1 (a rational factor), skew when the sine is not rational.
    std::set<int> skewable;
    { std::map<int, bool> ok; for (int s : usedSurf) { const int k = kindOf(s); if (k < 0 || k == 2) continue; const int c = dirOf.at(s).first; if (k != 1) ok[c] = false; else if (!ok.count(c)) ok[c] = true; }
      for (const auto& pr : tpairs) { const int ka = kindOf(pr.first), kb = kindOf(pr.second); if ((ka == 0 && kb == 1) || (ka == 1 && kb == 2)) continue; for (int s : {pr.first, pr.second}) if (kindOf(s) != 2) ok[dirOf.at(s).first] = false; }
      for (const auto& kv : kissAt) { ok[dirOf.at(kv.second.B).first] = false; ok[dirOf.at(kv.second.C).first] = false; }
      for (const auto& kv : freeTan) if (kindOf(kv.second.sB) != 2) ok[dirOf.at(kv.second.sB).first] = false;
      for (const auto& kv : ok) if (kv.second) skewable.insert(kv.first); }
    const std::vector<Dir> dirsBefore = dirs;
    auto place = [&](bool unitFirst) -> bool {
    for (;;) {
      int next = -1; size_t best = 0; bool left = false, unitLeft = false;
      if (unitFirst) for (int k : need) if (!dirs[(size_t)k].fixed && !skewable.count(k)) unitLeft = true;
      for (int k : need) { if (dirs[(size_t)k].fixed) continue; left = true; if (unitLeft && skewable.count(k)) continue;
        const auto cn = conesOfPlaneClass.find(k); if (cn != conesOfPlaneClass.end()) { bool ready = true; for (int cone : cn->second) if (!dirs[(size_t)dirOf.at(cone).first].fixed) ready = false; if (!ready) continue; }  // (a plane that touches a cone: after the cone's axis)
        size_t cnt = 0; for (int p : dirs[(size_t)k].perp) if (dirs[(size_t)p].fixed) ++cnt; if (next < 0 || cnt > best) { next = k; best = cnt; } }
      if (!left) break;
      if (next < 0) { why = "the directions of the surfaces that touch cannot all be made rational unit vectors (planes that touch cones, each waiting for the axis of the other's cone: not yet)"; return false; }
      Dir& x = dirs[(size_t)next]; std::vector<int> fp; for (int p : x.perp) if (dirs[(size_t)p].fixed) fp.push_back(p);
      const auto cn = conesOfPlaneClass.find(next);
      if (fp.size() >= 2) { V3 c = cross(dirs[(size_t)fp[0]].q, dirs[(size_t)fp[1]].q); Q len; const bool sq = !isZero(c) && rationalSqrt(dot(c, c), len);
        if (!sq && !isZero(c) && unitFirst && skewable.count(next)) { len = Q(1) / heal_detail::simplestNear(1 / std::sqrt(dot(c, c).toDouble()), 1e-12); x.skew = true; x.e1 = dirs[(size_t)fp[0]].q; }
        else if (!sq) {
        if (std::getenv("GEONEL_TBDBG")) { std::printf("dbg: directions: class %d (%.12g, %.12g, %.12g) is across %zu classes put already\n", next, x.d[0], x.d[1], x.d[2], fp.size());
          for (size_t k = 0; k < dirs.size(); ++k) { std::printf("dbg:   class %zu%s (%.12g, %.12g, %.12g) need %d fixed %d perp:", k, (int)k == next ? "*" : "", dirs[k].d[0], dirs[k].d[1], dirs[k].d[2], (int)need.count((int)k), (int)dirs[k].fixed); for (int p : dirs[k].perp) std::printf(" %d", p); std::printf(" surfaces:"); for (const auto& kv : dirOf) if (kv.second.first == (int)k) std::printf(" %d(kind %d)", kv.first, kindOf(kv.first)); if (dirs[k].fixed) std::printf(" q = %s %s %s", dirs[k].q[0].str().c_str(), dirs[k].q[1].str().c_str(), dirs[k].q[2].str().c_str()); std::printf("\n"); }
          for (const auto& pr : tpairs) std::printf("dbg:   touch %d(kind %d, class %d) - %d(kind %d, class %d)\n", pr.first, kindOf(pr.first), kindOf(pr.first) == 2 ? -1 : dirOf.at(pr.first).first, pr.second, kindOf(pr.second), kindOf(pr.second) == 2 ? -1 : dirOf.at(pr.second).first); }
        why = "the directions of the surfaces that touch cannot all be made rational unit vectors (a plane that touches cylinders of two directions which are not at a right angle: not yet)"; return false; } c = c * (Q(1) / len); x.q = dotD(dOf(c), x.d) > 0 ? c : c * Q(-1); }
      else if (cn != conesOfPlaneClass.end()) {
        // the normal of a plane that touches a cone (axis a, half angle with cosine C and sine S): C u +- S a, u a unit vector across a
        const int cone = cn->second[0]; const V3 a = dirs[(size_t)dirOf.at(cone).first].q; const D3 aD = dOf(a); const AngPt& ap = angOf(cone); const double del = dotD(x.d, aD); const D3 flat = x.d - aD * del; V3 u;
        if (fp.empty()) u = unitPerpNear(a, flat);
        else { const V3 b = dirs[(size_t)fp[0]].q; if (dot(a, b).sign() != 0) { why = "the directions of the surfaces that touch cannot all be made rational unit vectors (a plane that touches a cone, and a cylinder that is not at a right angle to the cone's axis: not yet)"; return false; } u = cross(a, b); if (dotD(dOf(u), flat) < 0) u = u * Q(-1); }
        x.q = u * ap.C + a * (del < 0 ? Q(0) - ap.S : ap.S);
      }
      else if (fp.empty()) x.q = rationalUnitNear(x.d);
      else x.q = unitPerpNear(dirs[(size_t)fp[0]].q, x.d);
      x.fixed = true;
    }
    return true; };
    if (!place(false)) { if (why.find("two directions which are not at a right angle") == std::string::npos || skewable.empty()) return false;
      why.clear(); dirs = dirsBefore; if (!place(true)) return false; }
    for (const auto& pc : planeCone) { const Q h = dot(dirs[(size_t)dirOf.at(pc.first).first].q, dirs[(size_t)dirOf.at(pc.second).first].q), S = angOf(pc.second).S; if (h * h != S * S) { why = "the directions of the surfaces that touch cannot all be made rational unit vectors (a plane that touches a cone: its normal's angle with the cone's axis is not the cone's)"; return false; } }
    for (int k : need) for (int p : dirs[(size_t)k].perp) if (dot(dirs[(size_t)k].q, dirs[(size_t)p].q).sign() != 0) { why = "the directions of the surfaces that touch cannot all be made exactly perpendicular (not yet)"; return false; }
    for (int k : need) if (lenD(unitD(dOf(dirs[(size_t)k].q)) - dirs[(size_t)k].d) > 1e-8) { why = "a direction of the file would have to turn by more than 1e-8 for its surfaces to touch"; return false; }
  }
  auto dirQ = [&](int s) { const auto& c = dirOf.at(s); if (!dirs[(size_t)c.first].fixed) { dirs[(size_t)c.first].q = rationalUnitNear(dirs[(size_t)c.first].d); dirs[(size_t)c.first].fixed = true; } return c.second > 0 ? dirs[(size_t)c.first].q : dirs[(size_t)c.first].q * Q(-1); };
  // ---- 2. lengths: linear equations
  Lin L; std::vector<double> fileVal; std::vector<Q> softVal; std::vector<std::vector<int>> softOrder(4);  // softVal: the file's number as a rational - what the unknown is where no equation of touching says otherwise
  auto newVarQ = [&](double v, int prio, const Q& soft) { const int x = L.var(); fileVal.push_back(v); softVal.push_back(soft); softOrder[(size_t)prio].push_back(x); return x; };
  // (oldRounding: the simplest fraction within 1e-9 of the unit, a power of two and 1 at most - what this reader did until 2026-12-08)
  const double lenUnitS = std::min(1.0, unitOfRead);
  auto snapLen = [&](double x) { return lenUnitS == 1.0 ? snapS(x) : snapS(x / lenUnitS) * Q::fromDouble(lenUnitS); };
  auto newVar = [&](double v, int prio) { return newVarQ(v, prio, oldRounding ? snapLen(v) : snapL(v)); };
  struct SV { int d = -1, axis = -1, r = -1, R = -1, h = -1, c[3] = {-1, -1, -1}; };  // the unknowns of a surface: a plane's offset; the axis (a cluster), the radius; a torus's large radius and height on its axis; a sphere's centre
  std::map<int, SV> sv; struct Axis { int cls; D3 o; int v[3]; }; std::vector<Axis> axes;
  for (int s : usedSurf) {
    const LooseSurface& ls = in.surfs[(size_t)s]; if (ls.kind < 0) continue; SV x; const D3 o = arr(ls.o);
    if (ls.kind == 0) {  // (a plane whose direction is the file's own, as step_tb.hpp reads it: its position is n . o of the rounded point, as there)
      const V3 nq = dirQ(s), nf = snapQ3(ls.a); const double dv = dotD(dOf(nq), o);
      x.d = newVarQ(dv, 0, oldRounding ? snapLen(dv) : isZero(nq - nf) || isZero(nq + nf) ? dot(nq, snapL3(ls.o)) : snapL(dv)); }
    else if (ls.kind == 2) { x.r = newVar(ls.r, 1); for (int k = 0; k < 3; ++k) x.c[k] = newVar(o[(size_t)k], 2); }
    else {
      const int cls = dirOf.at(s).first; const D3 a = dirs[(size_t)cls].d;
      for (size_t j = 0; j < axes.size() && x.axis < 0; ++j) if (axes[j].cls == cls) { const D3 w = o - axes[j].o; if (lenD(w - a * dotD(w, a)) < 0.1 * tol) x.axis = (int)j; }
      if (x.axis < 0) { Axis ax; ax.cls = cls; ax.o = o; for (int k = 0; k < 3; ++k) ax.v[k] = newVar(o[(size_t)k], 2); x.axis = (int)axes.size(); axes.push_back(ax); }
      if (ls.kind == 1) x.r = newVar(ls.r, 1);
      if (ls.kind == 4) { x.R = newVar(ls.r, 1); x.r = newVar(ls.r2, 1); x.h = newVar(dotD(o - axes[(size_t)x.axis].o, dD(s)) * dirOf.at(s).second, 3); }  // (the height along the class's direction)
      if (ls.kind == 3) { x.r = newVar(ls.r, 1); x.h = newVar(dotD(o - axes[(size_t)x.axis].o, dD(s)) * dirOf.at(s).second, 3); }
    }
    sv[s] = x;
  }
  auto clsQ = [&](int s) { return dirs[(size_t)dirOf.at(s).first].q; };  // (the direction of the class of s: what heights are measured along)
  auto axisPointD = [&](int s) { return axes[(size_t)sv.at(s).axis].o; };
  auto centreD = [&](int s) { return arr(in.surfs[(size_t)s].o); };
  typedef Lin::Row Row;
  auto addVec = [&](Row& r, const int v[3], const V3& w, const Q& f) { for (int k = 0; k < 3; ++k) if (w[k].sign() != 0) r.c[v[k]] = r.c[v[k]] + w[k] * f; };
  bool contradiction = false;
  auto hard = [&](Row r) { for (auto it = r.c.begin(); it != r.c.end();) { if (it->second.sign() == 0) it = r.c.erase(it); else ++it; } if (!L.add(r)) contradiction = true; };
  auto slopeCls = [&](int s) { return slopeOwn(s) * Q(dirOf.at(s).second); };  // (per unit along the direction of the cone's class)
  // what is found out (in doubles) about every pair that touches, for the equations and for the curves later
  struct Touch { int type = 0; int sg = 1, sg2 = 1; V3 u; Q C, S; };  // 8 plane-cone, 9 cone-cone, 10 cone-torus round one axis, 11 a sphere on the axis of a torus, 12 two tori round one axis, 13 two tori of one tube (a bent tube that bends on)  // 1 plane-cylinder, 2 cylinder-cylinder, 3 plane-torus, 4 cylinder-torus round one axis, 5 cylinder-torus across, 6 cylinder-sphere, 7 sphere-torus
  std::map<std::pair<int, int>, Touch> touchOf;
  // (2026-12-10: two surfaces round parallel axes that touch along a line or in a circle's point touch in the plane of
  //  the two axes - so every pair of surfaces round the SAME two axes touches along +- one direction across them. The
  //  rational unit vector for it was found from each tangent edge's own points; a small cylinder in a slot between two
  //  cylinders round one axis got two vectors that differ by their rounding, and the equations then had no solution near
  //  the file ("would have to move by 0.14"). The first vector found for two axes is the vector of the two axes.)
  std::map<std::pair<int, int>, V3> acrossAxes;
  auto oneAcross = [&](int axA, int axB, const V3& u) { const std::pair<int, int> key(std::min(axA, axB), std::max(axA, axB)); const auto it = acrossAxes.find(key); if (it == acrossAxes.end()) { acrossAxes[key] = u; return u; }
    return dotD(dOf(it->second), dOf(u)) > 0 ? it->second : it->second * Q(-1); };
  // (the centre of a sphere on the circle of a torus - the ball in the corner of two roundings: the line through the
  //  centre along the torus's axis stands for an axis. It is the axis of the cylinder the ball ends, where there is one.)
  std::vector<std::pair<int, D3>> moreLines;
  auto lineOf = [&](int cls, const D3& o) { const D3 a = dirs[(size_t)cls].d; auto off = [&](const D3& p) { const D3 w = o - p; return lenD(w - a * dotD(w, a)); };
    for (size_t j = 0; j < axes.size(); ++j) if (axes[j].cls == cls && off(axes[j].o) < 0.1 * tol) return (int)j;
    for (size_t j = 0; j < moreLines.size(); ++j) if (moreLines[j].first == cls && off(moreLines[j].second) < 0.1 * tol) return (int)(axes.size() + j);
    moreLines.push_back({cls, o}); return (int)(axes.size() + moreLines.size() - 1); };
  for (const auto& pr : tpairs) {
    const int a = pr.first, b = pr.second, ka = kindOf(a), kb = kindOf(b); const SV &xa = sv.at(a), &xb = sv.at(b); Touch t;
    D3 mid{{0, 0, 0}}; { bool got = false; for (size_t e = 0; e < nE && !got; ++e) if (tang[e] == 1) { int sa = in.faces[(size_t)uses[e][0].face].surf, sb = in.faces[(size_t)uses[e][1].face].surf; if ((sa == a && sb == b) || (sa == b && sb == a)) { mid = pts[e][pts[e].size() / 2]; got = true; } } if (!got && extraMid.count(pr)) mid = extraMid.at(pr); }
    if (ka == 0 && kb == 1) {  // n . o - d = sg r
      t.type = 1; const V3 n = dirQ(a); t.sg = dotD(dOf(n), axisPointD(b)) - fileVal[(size_t)xa.d] > 0 ? 1 : -1;
      Row r; addVec(r, axes[(size_t)xb.axis].v, n, Q(1)); r.c[xa.d] = Q(-1); r.c[xb.r] = Q(-t.sg); hard(r);
    } else if (ka == 1 && kb == 1) {  // the line they share: o_a + r_a u = o_b + sg r_b u (u: from a's axis to the line)
      if (xa.axis == xb.axis) { why = "two cylinders round one axis touch (not yet)"; return false; }
      t.type = 2; const V3 ax = clsQ(a); const D3 w = mid - axisPointD(a), w2 = mid - axisPointD(b), aD = dOf(ax); t.u = oneAcross(xa.axis, xb.axis, unitPerpNear(ax, w - aD * dotD(w, aD))); t.sg = dotD(dOf(t.u), w2 - aD * dotD(w2, aD)) > 0 ? 1 : -1;
      const TtFrame f = ttFrame(ax, 0);
      for (const V3& e : {f.e1, f.e2}) { Row r; addVec(r, axes[(size_t)xa.axis].v, e, Q(1)); addVec(r, axes[(size_t)xb.axis].v, e, Q(-1)); r.c[xa.r] = dot(t.u, e); r.c[xb.r] = dot(t.u, e) * Q(-t.sg); hard(r); }
    } else if (ka == 0 && kb == 4) {  // (height of the torus) - (height of the plane) = sg r, along the direction of the torus's class
      t.type = 3; const V3 ax = clsQ(b); const int s = dot(dirQ(a), ax).sign();  // (the plane's normal is +-ax)
      const double hp = fileVal[(size_t)xa.d] * s, ht = dotD(dOf(ax), centreD(b)); t.sg = ht > hp ? 1 : -1; t.sg2 = s;
      Row r; addVec(r, axes[(size_t)xb.axis].v, ax, Q(1)); r.c[xb.h] = Q(1); r.c[xa.d] = Q(-s); r.c[xb.r] = Q(-t.sg); hard(r);
    } else if (ka == 1 && kb == 4 && dirOf.at(a).first == dirOf.at(b).first) {  // r_c = R + sg r
      if (xa.axis != xb.axis) { why = "a cylinder and a torus with parallel axes touch, but not round one axis (not yet)"; return false; }
      t.type = 4; t.sg = in.surfs[(size_t)a].r > in.surfs[(size_t)b].r ? 1 : -1;
      Row r; r.c[xa.r] = Q(1); r.c[xb.R] = Q(-1); r.c[xb.r] = Q(-t.sg); hard(r);
    } else if (ka == 1 && kb == 4) {  // the cylinder's axis passes through the point c + R u of the torus's circle, along a x u
      t.type = 5; const V3 at = clsQ(b), bc = clsQ(a); V3 u = cross(at, bc); if (dot(u, u) != Q(1)) throw BoolError("internal", "trimmed B-rep from STEP: directions");
      if (dotD(dOf(u), mid - centreD(b)) < 0) u = u * Q(-1);
      t.u = u;
      { Row r; addVec(r, axes[(size_t)xb.axis].v, at, Q(1)); r.c[xb.h] = Q(1); addVec(r, axes[(size_t)xa.axis].v, at, Q(-1)); hard(r); }
      { Row r; addVec(r, axes[(size_t)xb.axis].v, u, Q(1)); r.c[xb.R] = Q(1); addVec(r, axes[(size_t)xa.axis].v, u, Q(-1)); hard(r); }
      { Row r; r.c[xa.r] = Q(1); r.c[xb.r] = Q(-1); hard(r); }
    } else if (ka == 1 && kb == 2) {  // the centre of the sphere on the axis, one radius
      t.type = 6; const Dir& da = dirs[(size_t)dirOf.at(a).first]; V3 p1, p2; if (da.skew) { p1 = da.e1; p2 = cross(da.q, da.e1); } else { const TtFrame f = ttFrame(clsQ(a), 0); p1 = f.e1; p2 = f.e2; }  // (two rational vectors across the axis)
      for (const V3& e : {p1, p2}) { Row r; addVec(r, xb.c, e, Q(1)); addVec(r, axes[(size_t)xa.axis].v, e, Q(-1)); hard(r); }
      { Row r; r.c[xa.r] = Q(1); r.c[xb.r] = Q(-1); hard(r); }
    } else if (ka == 0 && kb == 3) {  // the plane passes through the tip of the cone: n . tip = d
      t.type = 8; const V3 n = dirQ(a); const Q m = slopeOwn(b);
      Row r; addVec(r, axes[(size_t)xb.axis].v, n, Q(1)); r.c[xb.h] = dot(n, clsQ(b)); r.c[xb.r] = Q(0) - dot(n, dirQ(b)) / m; r.c[xa.d] = Q(-1); hard(r);
    } else if (ka == 3 && kb == 3) {  // the tips of the two lie on one ruling of both: tip_b - tip_a along a + mu u
      if (xa.axis == xb.axis) { why = "two cones round one axis touch (not yet)"; return false; }
      t.type = 9; const V3 ax = clsQ(a); const Q ma = slopeCls(a), mb = slopeCls(b); const D3 aD = dOf(ax);
      const D3 tipA = axisPointD(a) + aD * (fileVal[(size_t)xa.h] - fileVal[(size_t)xa.r] / ma.toDouble()), w = mid - axisPointD(a); const double zM = dotD(mid - tipA, aD);
      t.u = oneAcross(xa.axis, xb.axis, unitPerpNear(ax, (w - aD * dotD(w, aD)) * (ma.toDouble() * zM < 0 ? -1.0 : 1.0)));
      const V3 e = cross(ax, t.u), g = t.u - ax * ma;
      { Row r; addVec(r, axes[(size_t)xb.axis].v, e, Q(1)); addVec(r, axes[(size_t)xa.axis].v, e, Q(-1)); hard(r); }
      { Row r; addVec(r, axes[(size_t)xb.axis].v, g, Q(1)); addVec(r, axes[(size_t)xa.axis].v, g, Q(-1)); r.c[xb.h] = Q(0) - ma; r.c[xb.r] = ma / mb; r.c[xa.h] = ma; r.c[xa.r] = Q(-1); hard(r); }
    } else if (ka == 3 && kb == 4) {  // in the half plane through the axis: the line of the cone at the distance r from the centre of the tube
      if (xa.axis != xb.axis) { why = "a cone and a torus with parallel axes touch, but not round one axis (not yet)"; return false; }
      t.type = 10; const AngPt& ap = angOf(a); const Q mu = slopeCls(a), Sg = mu * ap.C; t.C = ap.C; t.S = Sg;
      const double zA = fileVal[(size_t)xa.h] - fileVal[(size_t)xa.r] / mu.toDouble(), H = fileVal[(size_t)xb.h] - zA, R = in.surfs[(size_t)b].r, r2 = in.surfs[(size_t)b].r2, C = ap.C.toDouble(), S = Sg.toDouble();
      const double D1 = C * R - S * H, D2 = C * R + S * H; t.sg2 = std::fabs(std::fabs(D1) - r2) <= std::fabs(std::fabs(D2) - r2) ? 1 : -1; t.sg = (t.sg2 > 0 ? D1 : D2) > 0 ? 1 : -1;
      Row r; r.c[xb.R] = ap.C; r.c[xb.h] = Q(0) - Sg * Q(t.sg2); r.c[xa.h] = Sg * Q(t.sg2); r.c[xa.r] = Q(0) - ap.C * Q(t.sg2); r.c[xb.r] = Q(-t.sg); hard(r);
    } else if (ka == 4 && kb == 4 && xa.axis == xb.axis) {  // round one axis: in the half plane through it the two circles of the tubes touch
      t.type = 12; const double dR = in.surfs[(size_t)b].r - in.surfs[(size_t)a].r, dh = fileVal[(size_t)xb.h] - fileVal[(size_t)xa.h], dist = std::sqrt(dR * dR + dh * dh), ra = in.surfs[(size_t)a].r2, rb = in.surfs[(size_t)b].r2;
      if (!(dist > 0)) { why = "two tori round one axis with one circle touch (not yet)"; return false; }
      double bestE = 1e300; for (const auto& ss : {std::make_pair(1, 1), std::make_pair(1, -1), std::make_pair(-1, 1)}) { const double e = std::fabs(dist - (ss.first * ra + ss.second * rb)); if (e < bestE) { bestE = e; t.sg = ss.first; t.sg2 = ss.second; } }
      const std::pair<Q, Q> cs = unitCircleNear(dR / dist, dh / dist); t.C = cs.first; t.S = cs.second;
      { Row r; r.c[xb.R] = Q(1); r.c[xa.R] = Q(-1); r.c[xa.r] = Q(0) - t.C * Q(t.sg); r.c[xb.r] = Q(0) - t.C * Q(t.sg2); hard(r); }
      { Row r; r.c[xb.h] = Q(1); r.c[xa.h] = Q(-1); r.c[xa.r] = Q(0) - t.S * Q(t.sg); r.c[xb.r] = Q(0) - t.S * Q(t.sg2); hard(r); }
    } else if (ka == 4 && kb == 4) {  // parallel axes, one tube: the circles of the two tori touch in q = c_a + R_a u = c_b - sg R_b u
      t.type = 13; const V3 ax = clsQ(a); const D3 aD = dOf(ax), w = mid - centreD(a), w2 = mid - centreD(b); t.u = oneAcross(xa.axis, xb.axis, unitPerpNear(ax, w - aD * dotD(w, aD))); t.sg = dotD(dOf(t.u), w2 - aD * dotD(w2, aD)) < 0 ? 1 : -1;
      const TtFrame f = ttFrame(ax, 0);
      for (const V3& e : {f.e1, f.e2}) { Row r; addVec(r, axes[(size_t)xb.axis].v, e, Q(1)); addVec(r, axes[(size_t)xa.axis].v, e, Q(-1)); r.c[xa.R] = Q(0) - dot(t.u, e); r.c[xb.R] = Q(0) - dot(t.u, e) * Q(t.sg); hard(r); }
      { Row r; addVec(r, axes[(size_t)xb.axis].v, ax, Q(1)); r.c[xb.h] = Q(1); addVec(r, axes[(size_t)xa.axis].v, ax, Q(-1)); r.c[xa.h] = Q(-1); hard(r); }
      { Row r; r.c[xa.r] = Q(1); r.c[xb.r] = Q(-1); hard(r); }
    } else if (ka == 2 && kb == 3) {
      // a sphere on the axis of a cone (2026-12-10): in the half plane through the axis the line of the cone, rho = r + mu (z - h),
      // lies at the sphere's radius from its centre (0, z_s): -C r - S (z_s - h) = sg r_s, with (C, -S) the line's unit normal
      const V3 ax = clsQ(b); const D3 aD = dOf(ax), w = centreD(a) - axisPointD(b);
      if (lenD(w - aD * dotD(w, aD)) > tol) { why = "a sphere touches a cone, its centre not on the cone's axis (not yet)"; return false; }
      t.type = 14; const AngPt& ap = angOf(b); const Q mu = slopeCls(b), Sg = mu * ap.C; t.C = ap.C; t.S = Sg;
      t.sg = -ap.C.toDouble() * fileVal[(size_t)xb.r] - Sg.toDouble() * (dotD(w, aD) - fileVal[(size_t)xb.h]) > 0 ? 1 : -1;
      const TtFrame f = ttFrame(ax, 0);
      for (const V3& e : {f.e1, f.e2}) { Row r; addVec(r, xa.c, e, Q(1)); addVec(r, axes[(size_t)xb.axis].v, e, Q(-1)); hard(r); }
      { Row r; addVec(r, xa.c, ax, Q(0) - Sg); addVec(r, axes[(size_t)xb.axis].v, ax, Sg); r.c[xb.h] = Sg; r.c[xb.r] = Q(0) - ap.C; r.c[xa.r] = Q(-t.sg); hard(r); }
    } else if (ka == 2 && kb == 4 && [&] { const D3 w = centreD(a) - centreD(b), aD = dOf(clsQ(b)); return lenD(w - aD * dotD(w, aD)) < 0.5 * in.surfs[(size_t)b].r; }()) {
      // a sphere on the axis of a torus: in the half plane through the axis the centre of the tube lies at (rs + sg r) (C, S) from the centre of the sphere
      t.type = 11; const V3 at = clsQ(b); const D3 aD = dOf(at); const double dh = fileVal[(size_t)xb.h] - dotD(centreD(a) - axisPointD(b), aD), R = in.surfs[(size_t)b].r, dist = std::sqrt(R * R + dh * dh), rs = in.surfs[(size_t)a].r, r2 = in.surfs[(size_t)b].r2;
      t.sg = std::fabs(dist - (rs + r2)) <= std::fabs(dist - (rs - r2)) ? 1 : -1; const std::pair<Q, Q> cs = unitCircleNear(R / dist, dh / dist); t.C = cs.first; t.S = cs.second;
      const TtFrame f = ttFrame(at, 0);
      for (const V3& e : {f.e1, f.e2}) { Row r; addVec(r, xa.c, e, Q(1)); addVec(r, axes[(size_t)xb.axis].v, e, Q(-1)); hard(r); }
      { Row r; r.c[xb.R] = Q(1); r.c[xa.r] = Q(0) - t.C; r.c[xb.r] = Q(0) - t.C * Q(t.sg); hard(r); }
      { Row r; addVec(r, axes[(size_t)xb.axis].v, at, Q(1)); r.c[xb.h] = Q(1); addVec(r, xa.c, at, Q(-1)); r.c[xa.r] = Q(0) - t.S; r.c[xb.r] = r.c[xb.r] - t.S * Q(t.sg); hard(r); }
    } else if (ka == 2 && kb == 4) {  // the centre of the sphere on the circle of the torus: s = c + R u, one radius
      const V3 at = clsQ(b); const D3 w = centreD(a) - centreD(b), aD = dOf(at), rad = w - aD * dotD(w, aD);
      t.type = 7; t.u = oneAcross(xb.axis, lineOf(dirOf.at(b).first, centreD(a)), unitPerpNear(at, rad));
      for (int k = 0; k < 3; ++k) { Row r; r.c[xa.c[k]] = Q(1); r.c[axes[(size_t)xb.axis].v[k]] = r.c[axes[(size_t)xb.axis].v[k]] - Q(1); if (at[k].sign() != 0) r.c[xb.h] = Q(0) - at[k]; if (t.u[k].sign() != 0) r.c[xb.R] = Q(0) - t.u[k]; hard(r); }
      { Row r; r.c[xa.r] = Q(1); r.c[xb.r] = Q(-1); hard(r); }
    }
    touchOf[pr] = t;
  }
  // (a circle of B in the plane A that touches the line of C in it: the axis is at the radius of that circle from C -
  //  n_C . o - d_C = sg rho; a cylinder: rho = r; a cone: rho = r + (its slope) x (the height of A above the cone's point of radius r))
  for (auto& kv : kissAt) { KissAt& k = kv.second; const SV &xa = sv.at(k.A), &xb = sv.at(k.B), &xc = sv.at(k.C); const V3 n = dirQ(k.C), cl = clsQ(k.B);
    k.sg = dotD(dOf(n), axisPointD(k.B)) - fileVal[(size_t)xc.d] > 0 ? 1 : -1; Row r; addVec(r, axes[(size_t)xb.axis].v, n, Q(1)); r.c[xc.d] = Q(-1); r.c[xb.r] = Q(-k.sg);
    if (kindOf(k.B) == 3) { const Q mc = mOwn(k.B) * Q(dirOf.at(k.B).second) * Q(k.sg); r.c[xa.d] = Q(0) - mc * Q(dirOf.at(k.A).second); addVec(r, axes[(size_t)xb.axis].v, cl, mc); r.c[xb.h] = mc; }
    hard(r); }
  // ---- (2026-12-16) vertices of ONE cone and three or more planes, where no tangent edge ends (the chamfer of a nut
  // that reaches the corners of the hexagon; a cone through the corners of a block). Each such vertex gets a rational
  // point of the cone: o + tau a + rho u (steptb_detail, "a vertex of ONE cone and three or more planes": tau and u are
  // chosen here, from the file; o and rho are what the equations give the cone). The planes that touch nothing are
  // put through the points afterwards (below, with the other corners). A plane there that TOUCHES a neighbour is not
  // moved again, so the point must lie in it: one more linear equation in the numbers of the cone and of the plane,
  //   n . o + tau n . a + (r + m (tau - h)) n . u = d,
  // beside the equations of touching (the frame of u is laid along such a plane, so that the corners of a rectangle
  // between two planes that touch get mirrored vectors). Only in the second reading (coneCornerPass), for a cone that
  // touches nothing itself.
  struct ConeCorner { int s, v; Q tau; V3 u; }; std::vector<ConeCorner> coneCorners;
  if (!steptb_detail::tbNoConeCorners()) { std::map<int, std::set<int>> sAt; std::set<int> tAt, touch;
    for (size_t e = 0; e < nE; ++e) if (keep[e]) for (int v : {in.edges[e].v0, in.edges[e].v1}) { if (v < 0 || v >= (int)in.verts.size()) continue; for (const Use& u : uses[e]) sAt[v].insert(in.faces[(size_t)u.face].surf); if (tang[e]) tAt.insert(v); }
    for (const auto& pr : tpairs) { touch.insert(pr.first); touch.insert(pr.second); } for (const auto& kv : freeTan) touch.insert(kv.second.sB);
    for (const auto& kv : kissAt) { touch.insert(kv.second.A); touch.insert(kv.second.C); }
    std::map<int, std::vector<int>> ofCone;
    for (const auto& kv : sAt) { const int v = kv.first; if (kv.second.size() < 4 || tAt.count(v)) continue; int cone = -1, curved = 0; bool ok = true;
      for (int sf : kv.second) { const int k = kindOf(sf); if (k == 0) continue; ++curved; if (k == 3) cone = sf; else ok = false; }
      if (ok && curved == 1 && cone >= 0 && !touch.count(cone) && !tcones.count(cone) && !dirs[(size_t)dirOf.at(cone).first].skew && dot(clsQ(cone), clsQ(cone)) == Q(1)) ofCone[cone].push_back(v); }
    if (!ofCone.empty()) steptb_detail::coneCornerSeen() = true;
    if (steptb_detail::coneCornerPass()) { std::vector<steptb_detail::ConeHeight> heights; std::map<int, steptb_detail::ConeFrame> frames;  // (a frame for every class of directions)
      for (const auto& kv : ofCone) { const int cls = dirOf.at(kv.first).first; const V3 a = clsQ(kv.first);
        for (int v : kv.second) for (int sj : sAt.at(v)) if (kindOf(sj) == 0 && touch.count(sj) && !frames.count(cls)) { const V3 n = dirQ(sj); if (dot(n, n) == Q(1) && dot(n, a).sign() == 0) { steptb_detail::ConeFrame f; f.e1 = n; f.e2 = cross(a, n); frames[cls] = f; } } }
      for (const auto& kv : ofCone) { const int cls = dirOf.at(kv.first).first; if (!frames.count(cls)) { steptb_detail::ConeFrame f; steptb_detail::acrossFrame(clsQ(kv.first), f.e1, f.e2); frames[cls] = f; } }
      for (const auto& kv : ofCone) { const int s = kv.first; const SV& x = sv.at(s); const Axis& ax = axes[(size_t)x.axis]; const V3 a = clsQ(s); const D3 aD = dOf(a); const Q m = mOwn(s) * Q(dirOf.at(s).second);
        std::vector<ConeCorner> mine; std::vector<Row> rows; bool good = true;
        for (int v : kv.second) { D3 p = in.verts[(size_t)v]; std::vector<std::pair<V3, Q>> pls;
          for (int sj : sAt.at(v)) if (sj != s) { V3 nj; Q dj; if (touch.count(sj)) { nj = dirQ(sj); dj = Q::fromDouble(fileVal[(size_t)sv.at(sj).d]); } else filePlane(sj, nj, dj); pls.push_back({nj, dj}); }
          if (!steptb_detail::cornerOfPlanesD(pls, p, 1e-9 * diag) || lenD(p - in.verts[(size_t)v]) > tol) { good = false; break; }
          const D3 w = p - ax.o; const double tauD = dotD(w, aD); const D3 flat = w - aD * tauD; if (!(lenD(flat) > 1e-9 * diag)) { good = false; break; }  // (the tip of the cone)
          ConeCorner cc; cc.s = s; cc.v = v; cc.tau = steptb_detail::coneHeightNear(heights, x.axis, tauD, 1e-9 * diag, snapL); cc.u = steptb_detail::coneDirNear(frames.at(dirOf.at(s).first), unitD(flat));
          if (dot(cc.u, cc.u) != Q(1) || dot(cc.u, a).sign() != 0) throw BoolError("internal", "trimmed B-rep from STEP: the direction of a point of a cone");
          for (int sj : sAt.at(v)) if (sj != s && touch.count(sj)) { const V3 n = dirQ(sj); const Q nu = dot(n, cc.u); Row r; addVec(r, ax.v, n, Q(1)); r.c[x.r] = r.c[x.r] + nu; r.c[x.h] = r.c[x.h] - m * nu; r.c[sv.at(sj).d] = r.c[sv.at(sj).d] - Q(1); r.rhs = Q(0) - cc.tau * dot(n, a) - m * cc.tau * nu; rows.push_back(r); }
          mine.push_back(cc); }
        if (!good) continue;
        for (const Row& r : rows) hard(r); coneCorners.insert(coneCorners.end(), mine.begin(), mine.end()); }
      if (coneCorners.empty()) { why = "a vertex of a cone and planes: the planes of the file do not pass through one point there (within 1e-9 of the size), or the vertex of the file is not that point"; return false; } } }
  if (contradiction) { why = "the equations of touching contradict each other (the rational numbers chosen for the surfaces that touch do not fit together: not yet)"; return false; }
  // (The lengths of the file are put on simple rational numbers within 1e-9 of the solid's own unit: a power of two,
  //  1 at most. A solid smaller than 1 is so read as its copy enlarged by a power of two would be - the same shape
  //  reads the same at every small size, where 1e-9 as an absolute length moved the surfaces of a part of a few
  //  millimetres, written in metres, by 1e-7 of its size. Solids of the size 1 and more are read as before.)
  // (tbReadUnit, step_tb.hpp: the solids of one file that are to be the operands of one operation are read in ONE unit -
  //  the caller's -, so that a plane or a cylinder that two of them share is rounded to the same numbers in both. 0: the
  //  solid's own unit, as before.)
  // (2026-12-09: the numbers are step_tb.hpp's - snapL, above; until then 1e-9 of min(1, unit).)
  // (the lengths of the surfaces of the list - TbShared, above: before the file's own numbers. An axis: the point of the
  //  list's axis next to the file's point.)
  // (2026-12-10, which numbers the equations decide. A number that no equation of touching fixes takes the file's value,
  //  in the order planes, radii, axes, heights; the LAST number of a ring of touching surfaces is then what the equations
  //  leave - whatever its coefficient. Where that coefficient is tiny - the radius of a cylinder between two cylinders
  //  that touch one plane: r (u_y - u'_y) = ..., and the rational unit vectors u, u' differ by their rounding only - the
  //  number lands far from the file, and the solid was refused ("would have to move by 0.03"). Every solution of the
  //  hard rows is an exact touching configuration; which one is taken is a choice, and the test of the choice is as
  //  before: no number further than the tolerance from the file. So, where the first choice fails that test, a second:
  //  the numbers left to the equations are the pivots of an elimination of the hard rows with complete pivoting (in
  //  doubles - it only chooses; the solving is exact as before), the others take the file's values. A solid that the
  //  first round reads is read as before.)
  const Lin Lhard = L; std::vector<int> promoted; std::vector<Q> val; std::string whyFirst;
  for (int round = 0;; ++round) {
  L = Lhard;
  for (int x : promoted) { Row r; r.c[x] = Q(1); r.rhs = softVal[(size_t)x]; L.add(r); }
  for (const auto& kv : shOf) { const int s = kv.first; const TbSharedSurface* sh = kv.second; const SV& x = sv.at(s); const int k = kindOf(s);
    auto soft = [&](int var, const Q& v) { Row r; r.c[var] = Q(1); r.rhs = v; L.add(r); };
    if (k == 0) { if (isZero(dirQ(s) - shDir(s))) soft(x.d, shAgainst(s) ? Q(0) - sh->d : sh->d); }
    else if (k == 2) { for (int c = 0; c < 3; ++c) soft(x.c[c], sh->c[c]); soft(x.r, sh->rad); }
    else { const V3 e = clsQ(s); if (!isZero(cross(e, sh->e3)) || dot(e, e) != Q(1)) continue;
      const Axis& ax = axes[(size_t)x.axis]; const V3 o = sh->c + sh->e3 * dot(snapL3(&ax.o[0]) - sh->c, sh->e3);
      for (int c = 0; c < 3; ++c) soft(ax.v[c], o[c]);
      if (k == 1) soft(x.r, sh->rad); else { soft(x.h, dot(sh->c - o, e)); soft(x.R, sh->rad); soft(x.r, sh->rad2); } } }
  for (const auto& order : softOrder) for (int x : order) { Row r; r.c[x] = Q(1); r.rhs = softVal[(size_t)x]; L.add(r); }
  if (!L.solve(val)) throw BoolError("internal", "trimmed B-rep from STEP: the equations of touching leave a number open");
  if (std::getenv("GEONEL_TBDBG")) { for (const auto& kv : sv) { const SV& x = kv.second; std::printf("dbg: file surface %d (kind %d):", kv.first, kindOf(kv.first)); auto show = [&](const char* n, int i) { if (i >= 0) std::printf(" %s %.9g -> %.9g", n, fileVal[(size_t)i], val[(size_t)i].toDouble()); }; show("d", x.d); show("r", x.r); show("R", x.R); show("h", x.h); for (int k = 0; k < 3; ++k) show("c", x.c[k]); if (x.axis >= 0) for (int k = 0; k < 3; ++k) show("axis", axes[(size_t)x.axis].v[k]); std::printf("\n"); }
    for (const auto& kv : touchOf) std::printf("dbg: file surfaces %d %d touch: type %d, sg %d %d\n", kv.first.first, kv.first.second, kv.second.type, kv.second.sg, kv.second.sg2); }
  { double worst = 0; for (size_t x = 0; x < val.size(); ++x) worst = std::max(worst, std::fabs(val[x].toDouble() - fileVal[x]));
    const double lim = (anyRecognised ? 0.9 : 1.0) * tol; if (!(worst > lim)) break;
    if (whyFirst.empty()) { char buf[160]; std::snprintf(buf, sizeof buf, "the surfaces along the tangent edges would have to move by %.3g to touch exactly (the tolerance is %.3g)", worst, tol); whyFirst = buf; }
    if (std::getenv("GEONEL_TBDBG")) std::printf("dbg: the equations of touching, round %d: worst %.3g (limit %.3g)\n", round, worst, lim);
    if (round >= 1) { why = whyFirst; return false; }
    std::vector<double> weight(val.size(), 1.0); for (int x : softOrder[0]) weight[(size_t)x] = 0.25; for (int x : softOrder[1]) weight[(size_t)x] = 0.5;  // (a plane or a radius is left to the equations only where an axis or a height has a coefficient four times, twice smaller)
    const std::vector<char> pivot = freeByPivoting(Lhard, weight);
    for (const auto& order : softOrder) for (int x : order) if (!pivot[(size_t)x]) promoted.push_back(x); }
  }
  auto V = [&](int x) { return val[(size_t)x]; };
  // ---- vertices of four or more surfaces where no tangent edge ends (a corner: tb.hpp, TbCorner). tbBuild proves
  // that every surface there passes through ONE exact point (cornerCheck); the numbers of a file miss that by a
  // rounding. Only a rounding is put right: the file's own surfaces must pass through one point within 1e-9 of the
  // size of the solid (as step_tb.hpp asks of four planes) - else the file means two vertices, or another solid.
  // The planes that touch nothing are put through the corners (putPlanesThroughCorners: as step_tb.hpp does), the
  // planes that touch a neighbour stay where the equations of touching have put them.
  std::map<int, int> cornerNo;  // file vertex -> its corner
  std::map<int, std::pair<V3, Q>> planeAt;  // (a plane of the file put elsewhere: n and d)
  { std::map<int, std::set<int>> surfsAt; std::set<int> tangentAt, touching;
    for (size_t e = 0; e < nE; ++e) if (keep[e]) for (int v : {in.edges[e].v0, in.edges[e].v1}) { if (v < 0 || v >= (int)in.verts.size()) continue; for (const Use& u : uses[e]) surfsAt[v].insert(in.faces[(size_t)u.face].surf); if (tang[e]) tangentAt.insert(v); }
    for (const auto& pr : tpairs) { touching.insert(pr.first); touching.insert(pr.second); } for (const auto& kv : freeTan) touching.insert(kv.second.sB);
    for (const auto& kv : kissAt) { touching.insert(kv.second.A); touching.insert(kv.second.C); }  // (the planes of a point where a circle touches a line: put by the equations too)
    PlanePut pp; std::map<int, int> col; std::vector<int> planeOfCol;
    // (2026-12-12) vertices of ONE sphere and three or more planes, where no tangent edge ends: as step_tb.hpp reads
    // them (sphereCornersInPlane, there) - the sphere gets the radius with which it passes through rational points of
    // its circle in the one plane all those vertices share, the points are GIVEN to the corners, and the other planes
    // are put through them below. Only for a sphere that touches nothing (its radius is no number of the equations
    // of touching), whose other planes at those vertices touch nothing either (they can be put); and only a
    // rounding: the radius moves by 1e-9 of the size at most. Otherwise all is left as it was (and refused as before).
    std::map<int, V3> givenAt;  // file vertex -> the point of its sphere
    { std::map<int, std::vector<int>> ofSphere;
      for (const auto& kv : surfsAt) { const int v = kv.first; if (kv.second.size() < 4 || tangentAt.count(v)) continue; int sph = -1, curved = 0; bool ok = true;
        for (int sf : kv.second) { const int k = kindOf(sf); if (k == 0) continue; ++curved; if (k == 2) sph = sf; else ok = false; }
        if (ok && curved == 1 && sph >= 0 && !touching.count(sph)) ofSphere[sph].push_back(v); }
      auto planeNow = [&](int sf, V3& n, Q& d) { if (touching.count(sf)) { n = dirQ(sf); d = V(sv.at(sf).d); } else filePlane(sf, n, d); };
      for (const auto& kv : ofSphere) { const int s = kv.first; std::set<int> base; bool first = true;
        for (int v : kv.second) { std::set<int> pl; for (int sj : surfsAt.at(v)) if (sj != s) pl.insert(sj); if (first) { base = pl; first = false; } else { std::set<int> both; for (int sj : base) if (pl.count(sj)) both.insert(sj); base = both; } }
        int b0 = -1; for (int sj : base) if (touching.count(sj)) { b0 = sj; break; } if (b0 < 0 && !base.empty()) b0 = *base.begin(); if (b0 < 0) continue;
        bool free = true; for (int v : kv.second) for (int sj : surfsAt.at(v)) if (sj != s && sj != b0 && touching.count(sj)) free = false; if (!free) continue;
        const SV& x = sv.at(s); const V3 c(V(x.c[0]), V(x.c[1]), V(x.c[2])); Q r = V(x.r); const double rD = r.toDouble(); const D3 cD = dOf(c); V3 n; Q d; planeNow(b0, n, d);
        std::vector<D3> want; bool near = true;
        for (int v : kv.second) { D3 p = in.verts[(size_t)v]; std::vector<std::pair<V3, Q>> pls; for (int sj : surfsAt.at(v)) if (sj != s) { V3 nj; Q dj; planeNow(sj, nj, dj); pls.push_back({nj, dj}); }
          if (!steptb_detail::cornerOfPlanesD(pls, p, 1e-9 * diag) || std::fabs(lenD(p - cD) - rD) > 1e-9 * diag || lenD(p - in.verts[(size_t)v]) > tol) near = false;
          want.push_back(p); }
        std::vector<V3> X; if (!near || !steptb_detail::sphereCornersInPlane(c, r, n, d, want, X) || std::fabs(r.toDouble() - rD) > 1e-9 * diag) continue;
        for (int v : kv.second) if (tbFileSieves() && steptb_detail::sphereFaceOverEdge(in, pts, keep, s, v)) { why = "a vertex of a sphere and planes: a face of the sphere opens over another edge of the sphere there (the face looks the wrong way, or its bounds run the wrong way round)"; return false; }
        if (std::getenv("GEONEL_TBDBG")) std::printf("dbg: file surface %d (a sphere) through %zu vertices of planes, in the plane of file surface %d: its radius %.17g -> %.17g%c", s, X.size(), b0, rD, r.toDouble(), 10);
        val[(size_t)x.r] = r; for (size_t i = 0; i < kv.second.size(); ++i) givenAt[kv.second[i]] = X[i]; } }
    // (2026-12-16) vertices of ONE cone and three or more planes (coneCorners, above): the point of the cone that was
    // chosen for each - with the numbers the equations have given the cone - is GIVEN to the corner, and the planes
    // that touch nothing are put through it below. Only a rounding: the point is within 1e-9 of the size of the point
    // of the file's planes, or the solid is refused.
    { auto planeNow = [&](int sf, V3& n, Q& d) { if (touching.count(sf)) { n = dirQ(sf); d = V(sv.at(sf).d); } else filePlane(sf, n, d); };
      for (const ConeCorner& cc : coneCorners) { const SV& x = sv.at(cc.s); const Axis& ax = axes[(size_t)x.axis]; const V3 cls = clsQ(cc.s), o(V(ax.v[0]), V(ax.v[1]), V(ax.v[2]));
        const Q m = mOwn(cc.s) * Q(dirOf.at(cc.s).second), rho = V(x.r) + m * (cc.tau - V(x.h)); if (rho.sign() <= 0) { why = "a vertex of a cone and planes: the cone has no radius there"; return false; }
        const V3 X = o + cls * cc.tau + cc.u * rho; D3 p = in.verts[(size_t)cc.v]; std::vector<std::pair<V3, Q>> pls;
        for (int sj : surfsAt.at(cc.v)) if (sj != cc.s) { V3 nj; Q dj; planeNow(sj, nj, dj); pls.push_back({nj, dj}); if (touching.count(sj) && dot(nj, X) != dj) throw BoolError("internal", "trimmed B-rep from STEP: the point of a cone in a plane that touches"); }
        const bool one = steptb_detail::cornerOfPlanesD(pls, p, 1e-9 * diag); const double off = lenD(dOf(X) - p);
        if (std::getenv("GEONEL_TBDBG")) std::printf("dbg: file vertex %d: a point of the cone (file surface %d) given, %.3g of the size from the point of the planes%s%c", cc.v, cc.s, off / diag, one ? "" : " (which do not pass through one point within 1e-9)", 10);
        if (!one || off > 1e-9 * diag) { char buf[240]; std::snprintf(buf, sizeof buf, "a vertex of a cone and planes: the point of the cone is %.3g of the size of the solid from the point of the planes (only a rounding - 1e-9 - is put right)", off / diag); why = buf; return false; }
        givenAt[cc.v] = X; } }
    // (a plane that touches nothing: as step_tb.hpp reads it - its direction as the file has it, lengths in the solid's own unit)
    double fixedMoved = 0;  // (how far the planes that touch a neighbour have been put from the file's, in the box of the solid)
    for (const auto& kv : surfsAt) {
      const int v = kv.first; if (kv.second.size() < 4 || tangentAt.count(v)) continue;
      bool analytic = true; for (int sf : kv.second) if (kindOf(sf) < 0) analytic = false;
      if (analytic) {  // the point nearest to all the file's surfaces (doubles), and how far they are from it
        auto dist = [&](int sf, const D3& p) { const LooseSurface& ls = in.surfs[(size_t)sf]; const D3 o = arr(ls.o), a = unitD(arr(ls.a)), d = p - o; const double h = dotD(d, a), rr = lenD(d - a * h);
          return ls.kind == 0 ? h : ls.kind == 1 ? rr - ls.r : ls.kind == 2 ? lenD(d) - ls.r : ls.kind == 3 ? (rr - (ls.r + h * std::tan(ls.ang))) * std::cos(ls.ang) : std::sqrt((rr - ls.r) * (rr - ls.r) + h * h) - ls.r2; };
        D3 Pt = in.verts[(size_t)v];
        for (int it = 0; it < 8; ++it) { double A[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}}, b[3] = {0, 0, 0};
          for (int sf : kv.second) { const D3 g = normalD(sf, Pt); const double r = dist(sf, Pt); for (int i = 0; i < 3; ++i) { b[i] -= g[(size_t)i] * r; for (int j = 0; j < 3; ++j) A[i][j] += g[(size_t)i] * g[(size_t)j]; } }
          for (int i = 0; i < 3; ++i) A[i][i] += 1e-9;  // (surfaces round one line leave the point open along it: it stays where it is)
          const double det = A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1]) - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0]) + A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0]); if (!(std::fabs(det) > 0)) break;
          D3 dx; for (int c = 0; c < 3; ++c) { double M[3][3]; for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) M[i][j] = j == c ? b[i] : A[i][j];
            dx[(size_t)c] = (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0]) + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0])) / det; }
          Pt = Pt + dx; if (lenD(dx) < 1e-15 * diag) break; }
        double worst = 0; for (int sf : kv.second) worst = std::max(worst, std::fabs(dist(sf, Pt)));
        if (std::getenv("GEONEL_TBDBG")) std::printf("dbg: file vertex %d: %zu surfaces, no tangent edge: the file's surfaces miss one point by %.3g of the size; the vertex of the file is %.3g from it\n", v, kv.second.size(), worst / diag, lenD(Pt - in.verts[(size_t)v]));
        if (lenD(Pt - in.verts[(size_t)v]) > tol) { why = "a vertex where " + std::to_string(kv.second.size()) + " surfaces meet: the surfaces of the file have no common point at the vertex of the file (within the tolerance)"; return false; }
        if (worst > 1e-9 * diag) { char buf[240]; std::snprintf(buf, sizeof buf, "a vertex where %zu surfaces meet: the surfaces of the file do not pass through one point (they miss one by %.3g of the size of the solid; only a rounding - 1e-9 - is put right)", kv.second.size(), worst / diag); why = buf; return false; }
      }
      PlanePut::Corner cn; { const auto gv = givenAt.find(v); if (gv != givenAt.end()) { cn.given = true; cn.X = gv->second; } }
      for (int sf : kv.second) { if (kindOf(sf) != 0) continue; auto it = col.find(sf);
        if (it == col.end()) { it = col.emplace(sf, (int)planeOfCol.size()).first; planeOfCol.push_back(sf); const bool fx = touching.count(sf) != 0; pp.fixed.push_back(fx ? 1 : 0);
          const LooseSurface& ls = in.surfs[(size_t)sf];
          if (fx) { pp.N0.push_back(dirQ(sf)); pp.D0.push_back(V(sv.at(sf).d)); const D3 n1 = dOf(dirQ(sf)), n0 = unitD(arr(ls.a)) * (dotD(n1, arr(ls.a)) < 0 ? -1.0 : 1.0); const double d1 = V(sv.at(sf).d).toDouble(), d0 = dotD(n0, arr(ls.o));
            for (int cn = 0; cn < 8; ++cn) { const D3 x{{(cn & 1) ? hi[0] : lo[0], (cn & 2) ? hi[1] : lo[1], (cn & 4) ? hi[2] : lo[2]}}; fixedMoved = std::max(fixedMoved, std::fabs((dotD(n1, x) - d1) - (dotD(n0, x) - d0))); } }
          else { V3 n; Q d; filePlane(sf, n, d); pp.N0.push_back(n); pp.D0.push_back(d); } }
        cn.planes.push_back(it->second); }
      cornerNo[v] = (int)pp.corners.size(); pp.corners.push_back(cn);
    }
    if (!pp.corners.empty()) {
      std::vector<V3> Np, cornerPoint; std::vector<Q> Dp; double moved = 0; const int way = putPlanesThroughCorners(pp, lo, hi, 1e-9 * diag + 4 * fixedMoved, Np, Dp, cornerPoint, &moved);
      if (std::getenv("GEONEL_TBDBG")) { std::printf("dbg: corners: way %d, the planes that touch were put %.3g from the file's; planes (file surface, * = it touches a neighbour):", way, fixedMoved); for (const auto& cv : cornerNo) { std::printf(" [v%d:", cv.first); for (int k : pp.corners[(size_t)cv.second].planes) std::printf(" %d%s", planeOfCol[(size_t)k], pp.fixed[(size_t)k] ? "*" : ""); std::printf("]"); } std::printf("%c", 10); }
      if (way == -2) { why = "a vertex where four or more surfaces meet: its planes cannot be put through one point without moving a plane by more than 1e-9 of the size of the solid beyond what touching has moved (five ways tried; planes that touch a neighbour are not moved again)"; return false; }
      for (size_t k = 0; k < planeOfCol.size(); ++k) if (!pp.fixed[k]) planeAt[planeOfCol[k]] = {Np[k], Dp[k]};
    }
    // (2026-12-09) Every other plane that touches nothing: as step_tb.hpp reads it too - the file's direction (not a
    // unit vector made for the class of its direction), n . o of the rounded point. The same plane as there.
    for (int sf : usedSurf) { if (oldRounding || kindOf(sf) != 0 || touching.count(sf) || planeAt.count(sf)) continue;
      V3 n; Q d; filePlane(sf, n, d); if (isZero(n)) { why = "a plane without a normal"; return false; } planeAt[sf] = {n, d}; } }
  auto plN = [&](int sf) { const auto it = planeAt.find(sf); return it != planeAt.end() ? it->second.first : dirQ(sf); };
  auto plD = [&](int sf) { const auto it = planeAt.find(sf); return it != planeAt.end() ? it->second.second : V(sv.at(sf).d); };
  auto axisO = [&](int s) { const Axis& ax = axes[(size_t)sv.at(s).axis]; return V3(V(ax.v[0]), V(ax.v[1]), V(ax.v[2])); };
  auto centreQ = [&](int s) { const SV& x = sv.at(s); return kindOf(s) == 2 ? V3(V(x.c[0]), V(x.c[1]), V(x.c[2])) : axisO(s) + clsQ(s) * V(x.h); };
  for (auto& kv : kissAt) { KissAt& k = kv.second; const SV& xb = sv.at(k.B); const V3 n = dirQ(k.C), cl = clsQ(k.B), o = axisO(k.B);
    const Q tau = Q(dirOf.at(k.A).second) * V(sv.at(k.A).d) - dot(cl, o); Q rho = V(xb.r); if (kindOf(k.B) == 3) rho = rho + mOwn(k.B) * Q(dirOf.at(k.B).second) * (tau - V(xb.h));
    if (rho.sign() <= 0) { why = "a circle that touches a line in a vertex: no radius"; return false; }
    k.X = o + cl * tau - n * (Q(k.sg) * rho); k.m = cross(cl, n); k.md = dot(k.m, o);
    if (dot(n, k.X) != V(sv.at(k.C).d) || dot(k.m, k.m) != Q(1)) throw BoolError("internal", "trimmed B-rep from STEP: the point where a circle touches a line"); }
  for (int s : usedSurf) { if (kindOf(s) < 0) continue; const SV& x = sv.at(s); if ((x.r >= 0 && V(x.r).sign() <= 0) || (x.R >= 0 && !(V(x.r) < V(x.R)))) { why = kindOf(s) == 4 ? "a torus that reaches its axis (not yet)" : "a surface without a radius"; return false; } }
  // ---- 3. the surfaces as patches, with their equations (the curved ones first: the planes are made larger than all of them)
  std::map<int, int> surfNo, normalSign; std::vector<std::vector<PatchD>> SD; std::vector<int> fileOf;
  auto push = [&](const std::vector<BezierPatch>& P, const TtForm& f, int file) { spec.surfaces.push_back(P); if (std::getenv("GEONEL_TBDBG")) std::printf("dbg: surface %zu: file surface %d, kind %d\n", spec.surfaces.size() - 1, file, f.kind); out.forms.push_back(f); fileOf.push_back(file); SD.emplace_back(); for (const BezierPatch& bp : P) SD.back().emplace_back(bp); return (int)spec.surfaces.size() - 1; };
  const double unit = std::pow(2.0, std::floor(std::log2(diag)) - 6);
  double spanT0 = 0, spanT1 = 0;  // (what the last call of span found: the heights of the faces' own points)
  auto span = [&](int s, const V3& o, const V3& e3, Q& q0, Q& q1) {
    double t0 = 1e300, t1 = -1e300; const D3 oD = dOf(o), a = dOf(e3);
    for (size_t g = 0; g < nF; ++g) if (in.faces[g].surf == s) for (const auto& l : in.faces[g].loops) for (const LooseUse& u : l) for (const D3& xx : pts[(size_t)u.edge]) { const double t = dotD(xx - oD, a); t0 = std::min(t0, t); t1 = std::max(t1, t); }
    if (!(t0 <= t1)) return false; spanT0 = t0; spanT1 = t1; const double pad = 0.25 * (t1 - t0) + 0.02 * diag;
    const int salt = salt0 + (int)spec.surfaces.size();  // (the ends at no round height: a plane across the axis there would lie along a side of the patches)
    q0 = Q::fromDouble(std::floor((t0 - pad) / unit) * unit) - Q::fromDouble(unit) * Q(BigInt(5 + salt % 7), BigInt(13)); q1 = Q::fromDouble(std::ceil((t1 + pad) / unit) * unit) + Q::fromDouble(unit) * Q(BigInt(3 + salt % 5), BigInt(11)); return true; };
  const V3 generic(Q(BigInt(2), BigInt(7)), Q(BigInt(3), BigInt(7)), Q(BigInt(6), BigInt(7)));
  for (int s : usedSurf) {
    const LooseSurface& ls = in.surfs[(size_t)s]; if (ls.kind == 0) continue;
    if (ls.kind < 0) { surfNo[s] = push(freeP.at(s), TtForm(), s); continue; }  // (no equation)
    const SV& x = sv.at(s); std::vector<BezierPatch> P; TtForm f; const int salt = salt0 + (int)spec.surfaces.size();
    try {
      if (ls.kind == 1) { Q q0, q1; const V3 o = axisO(s); if (!span(s, o, clsQ(s), q0, q1)) { why = "a face without edges (not yet)"; return false; } const Dir& dc = dirs[(size_t)dirOf.at(s).first]; P = dc.skew ? ttCylinderSkew(o, clsQ(s), dc.e1, V(x.r), q0, q1, f, salt) : ttCylinder(o, ttFrame(clsQ(s), salt), V(x.r), q0, q1, f); }
      else if (ls.kind == 2) P = ttSphere(centreQ(s), ttFrame(generic, salt), V(x.r), f);
      else if (ls.kind == 4) { std::vector<std::pair<Q, Q>> avoid; for (const auto& kv : touchOf) if ((kv.first.first == s || kv.first.second == s) && kv.second.type >= 10 && kv.second.type <= 12) avoid.push_back({kv.second.C, kv.second.S});
        P = ttTorus(centreQ(s), ttFrame(clsQ(s), salt), V(x.R), V(x.r), f, ttTubeFor(avoid)); }  // (the plane or the cylinder through a circle in which the torus touches meets the torus in a second circle, at the mirrored angle of the tube: no seam there)
      else {  // a cone: a line turned round the axis (step_tb.hpp), with its equation; never at a tangent edge here
        const TtFrame fr = ttFrame(dirQ(s), salt); const V3 o = centreQ(s); Q q0, q1; if (!span(s, o, fr.e3, q0, q1)) { why = "a face without edges (not yet)"; return false; }
        const double tn = std::tan(ls.ang); if (!(std::fabs(tn) > 1e-9)) { why = "a cone without an angle"; return false; }
        const Q m = mOwn(s), r0 = V(x.r); const Q apex = Q(0) - r0 / m; Q rho0 = r0 + q0 * m, rho1 = r0 + q1 * m;
        // (a cone at a tangent edge whose faces stay away from the tip: the patches stop half way to the tip - the plane through a
        //  tangent ruling meets the cone in two rulings, which cross at the tip)
        if (tcones.count(s) && apex > q0 && apex < q1) { const double ad = apex.toDouble(), away = 1e-3 * diag;
          if (ad < spanT0 - away) { q0 = (apex + Q::fromDouble(spanT0)) * Q(BigInt(1), BigInt(2)); rho0 = r0 + q0 * m; } else if (ad > spanT1 + away) { q1 = (apex + Q::fromDouble(spanT1)) * Q(BigInt(1), BigInt(2)); rho1 = r0 + q1 * m; } }
        if (layout > 0 && !tcones.count(s)) { if (apex <= q0) { q0 = apex; rho0 = Q(0); } else if (apex >= q1) { q1 = apex; rho1 = Q(0); } }  // (layout 1: as far as the tip - a face that goes on to the tip of its cone, like a countersink without a hole, has no edge there)
        if (apex > q0 && apex < q1) { if (rho0.sign() < 0) { q0 = apex; rho0 = Q(0); } else { q1 = apex; rho1 = Q(0); } }  // (from the tip: a pole; a face on both sides of the tip finds its edges on one side only and is refused)
        P = revolve(NurbsCurve::make(1, {Q(0), Q(0), Q(1), Q(1)}, {o + fr.e3 * q0 + fr.e1 * rho0, o + fr.e3 * q1 + fr.e1 * rho1}), o, fr.e3).patches();
        f.kind = 3; f.co = Cone{o + fr.e3 * apex, fr.e3, m * m};
      }
    } catch (const BoolError& e) { why = std::string("a surface of the file: ") + e.what(); return false; }
    { const PatchD D(P[0]); double X[3], Xu[3], Xv[3]; D.eval(0.37, 0.41, X, Xu, Xv); normalSign[s] = dotD(crossD({Xu[0], Xu[1], Xu[2]}, {Xv[0], Xv[1], Xv[2]}), normalD(s, {X[0], X[1], X[2]})) > 0 ? 1 : -1; }
    surfNo[s] = push(P, f, s);
  }
  // (the surfaces as they are made, for the list of the file - TbShared: kept when this solid is read)
  if (shared) for (int s : usedSurf) { const int k = kindOf(s); if (k < 0) continue; const SV& x = sv.at(s); TbSharedSurface e = TbShared::of(in.surfs[(size_t)s]);
    if (k == 0) { e.n = plN(s); e.d = plD(s); }
    else if (k == 2) { e.c = centreQ(s); e.rad = V(x.r); }
    else { e.e3 = dirQ(s); if (dot(e.e3, e.e3) != Q(1)) continue;
      if (k == 1) { e.c = axisO(s); e.rad = V(x.r); } else if (k == 4) { e.c = centreQ(s); e.rad = V(x.R); e.rad2 = V(x.r); } else { e.c = centreQ(s); e.rad = V(x.r); e.slope = mOwn(s); if (e.slope.sign() == 0) continue; } }
    shared->made.push_back(e); }
  // (the auxiliary cylinders - through a circle in which a plane touches a torus: made here, numbered after the planes:
  // an auxiliary surface comes after the two that touch)
  std::map<std::array<Q, 3>, int> auxCyl; std::map<std::array<Q, 4>, int> auxPlane; const int CYL = -(1 << 20);
  struct AuxCy { std::vector<BezierPatch> P; TtForm f; }; std::vector<AuxCy> auxCy;
  auto auxCylinder = [&](int torus, const Q& R, const V3& centre) {
    const std::array<Q, 3> key{Q(sv.at(torus).axis), R, dot(clsQ(torus), centre)}; const auto it = auxCyl.find(key); if (it != auxCyl.end()) return it->second;
    const double pad = 0.25 * R.toDouble() + 0.02 * diag; const Q q0 = Q::fromDouble(std::floor(-pad / unit) * unit), q1 = Q::fromDouble(std::ceil(pad / unit) * unit); TtForm f;
    const std::vector<BezierPatch> P = ttCylinder(centre, ttFrame(clsQ(torus), 3 + salt0 + (int)(spec.surfaces.size() + auxCy.size())), R, q0, q1, f); auxCy.push_back(AuxCy{P, f}); return auxCyl[key] = CYL - (int)(auxCy.size() - 1); };
  // ---- the faces
  std::map<int, int> faceNo; std::vector<int> faceGroupSurf;
  for (size_t f = 0; f < nF; ++f) { const int g = find((int)f); if (!faceNo.count(g)) { faceNo[g] = (int)faceGroupSurf.size(); faceGroupSurf.push_back(in.faces[(size_t)g].surf); } }
  auto faceOf = [&](int f) { return faceNo.at(find(f)); };
  // ---- the chains of edges between two faces (through the vertices where nothing else happens)
  const size_t nV = in.verts.size(); std::vector<std::vector<int>> edgesAt(nV);
  for (size_t e = 0; e < nE; ++e) if (keep[e]) for (int v : {in.edges[e].v0, in.edges[e].v1}) { if (v >= (int)nV) { why = "an edge to a vertex that is none"; return false; } edgesAt[(size_t)v].push_back((int)e); }
  auto facesOfEdge = [&](int e) { const int a = faceOf(uses[(size_t)e][0].face), b = faceOf(uses[(size_t)e][1].face); return std::make_pair(std::min(a, b), std::max(a, b)); };
  auto passes = [&](int v) { const auto& ea = edgesAt[(size_t)v]; return ea.size() == 2 && ea[0] != ea[1] && facesOfEdge(ea[0]) == facesOfEdge(ea[1]) && tang[(size_t)ea[0]] == tang[(size_t)ea[1]]; };
  struct Chain { int fa = -1, fb = -1; bool tangent = false, closed = false, fwdA = true, fwdB = true; int v0 = -1, v1 = -1, e0 = -1, e1 = -1; std::vector<D3> guide; D3 probe[3], dir[3]; bool spline = false; int aux = -1; TtCurve c; int iso = -1; Q isoAt; int isoSurf = -1, isoSide = -1; bool cross = false; bool rail = false; };  // cross: not tangent - a ridge held as two halves on an auxiliary plane all the same (below: "a ridge that ends where its two surfaces touch")
  std::vector<Chain> chains; std::vector<int> chainOf(nE, -1); std::vector<char> done(nE, 0);
  for (size_t e0 = 0; e0 < nE; ++e0) {
    if (!keep[e0] || done[e0]) continue;
    int e = (int)e0, v = in.edges[e0].v0; bool closed = false;
    for (size_t guard = 0; guard <= nE; ++guard) {
      if (!passes(v)) break;
      const int other = edgesAt[(size_t)v][0] == e ? edgesAt[(size_t)v][1] : edgesAt[(size_t)v][0];
      if (other == (int)e0 && guard > 0) { closed = true; break; }
      e = other; v = in.edges[(size_t)e].v0 == v ? in.edges[(size_t)e].v1 : in.edges[(size_t)e].v0;
      if (e == (int)e0) { closed = true; break; }
    }
    if (in.edges[e0].v0 == in.edges[e0].v1 && edgesAt[(size_t)in.edges[e0].v0].size() == 2) closed = true;  // (one edge from a vertex round to itself)
    if (closed) { e = (int)e0; v = in.edges[e0].v0; }
    Chain ch; ch.v0 = closed ? -1 : v; ch.e0 = e; ch.closed = closed; ch.tangent = tang[(size_t)e] != 0; const int fa = uses[(size_t)e][0].face, fb = uses[(size_t)e][1].face; ch.fa = faceOf(fa); ch.fb = faceOf(fb); bool first = true;
    for (size_t guard = 0; guard <= nE; ++guard) {
      if (done[(size_t)e]) { why = "the edges between two faces do not form a chain"; return false; }
      done[(size_t)e] = 1; chainOf[(size_t)e] = (int)chains.size(); ch.e1 = e; const LooseEdge& le = in.edges[(size_t)e]; if (le.curve >= 0 && le.curve < (int)in.curves.size() && in.curves[(size_t)le.curve].kind == 2) ch.spline = true; const bool along = le.v0 == v; std::vector<D3> p = pts[(size_t)e]; if (!along) std::reverse(p.begin(), p.end());
      if (facesOfEdge(e) != std::make_pair(std::min(ch.fa, ch.fb), std::max(ch.fa, ch.fb))) { why = "the edges through a vertex of two surfaces lie between different faces"; return false; }
      if (first) {
        for (const Use& u : uses[(size_t)e]) { const bool f = u.fwd == along; if (faceOf(u.face) == ch.fa) ch.fwdA = f; else ch.fwdB = f; }
        const size_t m = p.size(); for (int k = 0; k < 3; ++k) { const size_t i = m * (size_t)(k + 1) / 4; ch.probe[k] = p[i]; ch.dir[k] = unitD(p[std::min(m - 1, i + 1)] - p[i > 0 ? i - 1 : 0]); }
        first = false;
      }
      for (size_t i = ch.guide.empty() ? 0 : 1; i < p.size(); ++i) ch.guide.push_back(p[i]);
      v = along ? le.v1 : le.v0;
      if (!closed && !passes(v)) break;
      const int other = edgesAt[(size_t)v][0] == e ? edgesAt[(size_t)v][1] : edgesAt[(size_t)v][0];
      if (other == e || done[(size_t)other]) break;
      e = other;
    }
    ch.v1 = closed ? -1 : v;
    if (closed && ch.guide.size() > 1) ch.guide.pop_back();
    if (!closed && ch.v0 == ch.v1 && std::getenv("GEONEL_TBDBG")) { std::printf("dbg: round to itself: file vertex %d, chain of edges %d..%d between faces %d %d (kinds %d %d)%s; at the vertex:", ch.v0, ch.e0, ch.e1, ch.fa, ch.fb, kindOf(faceGroupSurf[(size_t)ch.fa]), kindOf(faceGroupSurf[(size_t)ch.fb]), ch.tangent ? " tangent" : "");
      for (int x : edgesAt[(size_t)ch.v0]) { const auto fe = facesOfEdge(x); std::printf(" [edge %d%s faces %d %d kinds %d %d]", x, tang[(size_t)x] ? " tangent" : "", fe.first, fe.second, kindOf(faceGroupSurf[(size_t)fe.first]), kindOf(faceGroupSurf[(size_t)fe.second])); } std::printf("%c", 10); }
    if (!closed && ch.v0 == ch.v1) { why = "an edge from a vertex of three surfaces round to itself (not yet)"; return false; }
    chains.push_back(std::move(ch));
  }
  // ---- every tangent chain: its exact curve and its auxiliary surface (planes are made below; here their equations)
  struct AuxPl { V3 n; Q d; }; std::vector<AuxPl> auxPl;
  auto auxPlaneOf = [&](V3 n, Q d) {  // (a unit normal; one index per plane)
    int k = 0; while (n[k].sign() == 0) ++k; if (n[k].sign() < 0) { n = n * Q(-1); d = Q(0) - d; }
    const std::array<Q, 4> key{n[0], n[1], n[2], d}; const auto it = auxPlane.find(key); if (it != auxPlane.end()) return it->second;
    auxPl.push_back(AuxPl{n, d}); return auxPlane[key] = -2 - (int)(auxPl.size() - 1); };  // (-2 - k: plane k of auxPl, numbered when the planes are made)
  auto circleOf = [&](const V3& centre, const V3& normal, const Q& radius, const D3& toward) { TtCurve c; c.circle = true; c.p = centre; c.d = unitPerpNear(normal, toward - dOf(centre)) * radius; c.e = cross(normal, c.d); return c; };
  // (the circle round an axis a that is no unit vector - TtCurve::s: e1 a rational unit vector across a; its first half diameter towards `toward`)
  auto circleOfSkew = [&](const V3& centre, const V3& a, const V3& e1, const Q& radius, const D3& toward) {
    const Q sg = dot(a, a); const V3 e2 = cross(a, e1); const D3 w = toward - dOf(centre); double X = dotD(w, dOf(e1)), Y = dotD(w, dOf(e2)) / sg.toDouble(); const double l = std::sqrt(X * X + sg.toDouble() * Y * Y);
    V3 b1 = e1; if (X < 0) { b1 = e1 * Q(-1); X = -X; Y = -Y; }
    TtCurve c; c.circle = true; c.p = centre; c.s = sg; c.d = ttSkewTurn(a, b1, l > 0 ? heal_detail::simplestNear(Y / (l + X), 1e-10) : Q(0)) * radius; c.e = cross(a, c.d); return c; };
  const Q lineLen = Q::fromDouble(std::pow(2.0, std::ceil(std::log2(diag))));
  // (a cylinder through a circle in which a free-form surface touches a plane or a torus: an auxiliary surface)
  std::map<std::vector<Q>, int> auxCylFree;
  auto auxCylAt = [&](const V3& axis, const Q& R, const V3& centre, double reach = 0) {  // (reach: how far along the axis the curve on it goes from the centre)
    const std::vector<Q> key{axis[0], axis[1], axis[2], R, centre[0], centre[1], centre[2]}; const auto it = auxCylFree.find(key); if (it != auxCylFree.end()) return it->second;
    const double pad = 0.25 * R.toDouble() + 0.02 * diag + reach; const Q q0 = Q::fromDouble(std::floor(-pad / unit) * unit) - Q::fromDouble(unit) * Q(BigInt(5), BigInt(13)), q1 = Q::fromDouble(std::ceil(pad / unit) * unit) + Q::fromDouble(unit) * Q(BigInt(3), BigInt(11)); TtForm f;
    const std::vector<BezierPatch> P = ttCylinder(centre, ttFrame(axis, 5 + salt0 + (int)(spec.surfaces.size() + auxCy.size())), R, q0, q1, f); auxCy.push_back(AuxCy{P, f}); return auxCylFree[key] = CYL - (int)(auxCy.size() - 1); };
  auto formOfFile = [&](int s) { if (kindOf(s) != 0) return out.forms[(size_t)surfNo.at(s)]; TtForm f; f.kind = 0; f.pl = Plane{dirQ(s), V(sv.at(s).d)}; return f; };
  std::map<int, std::vector<sttf_detail::FreeRow>> freeRows;
  const int RAIL = -(1 << 22); std::map<std::pair<int, int>, int> railNo;  // (file surface, side) -> the wall of that border, numbered RAIL - k until it is made
  // the exact curve of a tangent chain along a border of a free-form surface, on the other surface as it has been put
  auto freeChain = [&](Chain& ch) {
    const FreeTan& ft = freeTan.at(ch.e0); const FreeTan& ft1 = freeTan.at(ch.e1);
    if (ft1.sF != ft.sF || ft1.sB != ft.sB || ft1.side != ft.side || ft1.circle != ft.circle || ft1.conic != ft.conic || ft1.rail != ft.rail) { why = "a tangent edge along two borders of a free-form surface (not yet)"; return false; }
    if (ft.rail) {
      // A rail: no curve is made - the border of the free-form surface, put into the plane, is the curve; its wall (the
      // auxiliary surface) is made when the surface has been put (railWalls, below): one wall per border.
      const std::pair<int, int> key{ft.sF, ft.side}; if (!railNo.count(key)) { const int k = (int)railNo.size(); railNo[key] = k; }
      ch.rail = true; ch.aux = RAIL - railNo.at(key); ch.isoSurf = ft.sF; ch.isoSide = ft.side; ch.iso = (ft.side == 1 || ft.side == 3) ? 0 : 1;
      std::vector<sttf_detail::FreeRow>& rs = freeRows[ft.sF];
      for (const sttf_detail::FreeRow& r : rs) if (r.side == ft.side) { if (!r.rail || r.other != ft.sB) { why = "a border of a free-form surface touches two surfaces (not yet)"; return false; } return true; }
      sttf_detail::FreeRow r; r.side = ft.side; r.rail = true; r.form = formOfFile(ft.sB); r.other = ft.sB; rs.push_back(r); return true;
    }
    const int sB = ft.sB, kb = kindOf(sB); const SV& xb = sv.at(sB); const D3 mid = ch.guide[ch.guide.size() / 2];
    auto snapV = [&](const D3& x) { return V3(snapS(x[0]), snapS(x[1]), snapS(x[2])); };
    auto across = [&](const V3& ax, const D3& from, const D3& to) { const D3 aD = dOf(ax), w = to - from; return w - aD * dotD(w, aD); };
    if (kb == 0) { const V3 n = dirQ(sB); const Q d0 = V(xb.d); V3 P = snapV(ft.a); P = P - n * (dot(n, P) - d0);
      if (!ft.circle) { const V3 dl = unitPerpNear(n, ft.b), m = cross(n, dl); ch.c.p = P; ch.c.d = dl * lineLen; ch.aux = auxPlaneOf(m, dot(m, P)); }
      else if (ft.conic) {
        // An ellipse in the plane: the section of the plane by a circular cylinder of the radius of the shorter half
        // axis hB, whose axis leans from the plane's normal toward the longer axis by the angle with the cosine hB / hA
        // (a rational point of the unit circle next to it: the longer half axis becomes hB / C). The cylinder is the auxiliary surface.
        if (dot(n, n) != Q(1)) { why = "a free-form surface touches a plane along an ellipse, and the direction of the plane is no rational unit vector (not yet)"; return false; }
        const V3 mh = unitPerpNear(n, ft.mj), kh = cross(n, mh); const Q hb = snapS(ft.hB); const double cc = std::min(1.0, ft.hB / ft.hA); const std::pair<Q, Q> cs = unitCircleNear(cc, std::sqrt(1 - cc * cc));
        if (hb.sign() <= 0 || cs.first.sign() <= 0) { why = "a free-form surface touches a plane along an ellipse without a width"; return false; }
        const Q ha = hb / cs.first; const V3 Av = mh * ha, Bv = kh * hb; const D3 wm = mid - dOf(P); const double x = dotD(wm, dOf(mh)) / ha.toDouble(), y = dotD(wm, dOf(kh)) / hb.toDouble(), l = std::sqrt(x * x + y * y);
        const std::pair<Q, Q> r0 = l > 0 ? unitCircleNear(x / l, y / l) : std::make_pair(Q(1), Q(0));
        ch.c.circle = true; ch.c.p = P; ch.c.d = Av * r0.first + Bv * r0.second; ch.c.e = Bv * r0.first - Av * r0.second;
        ch.aux = auxCylAt(n * cs.first + mh * cs.second, hb, P, ha.toDouble() * std::fabs(cs.second.toDouble())); }
      else { if (dot(n, n) != Q(1)) { why = "a free-form surface touches a plane along a circle, and the direction of the plane is no rational unit vector (not yet)"; return false; }
        const Q rho = snapS(ft.R); ch.c = circleOf(P, n, rho, mid); ch.aux = auxCylAt(n, rho, P); } }
    else if (kb == 1) { const V3 o = axisO(sB), a = clsQ(sB); const Q r = V(xb.r);
      if (!ft.circle) { const V3 u = unitPerpNear(a, across(a, dOf(o), ft.a)), m = cross(a, u); ch.c.p = o + u * r; ch.c.d = a * lineLen; ch.aux = auxPlaneOf(m, dot(m, o)); }
      else if (ft.conic) {
        // The section of the cylinder by a plane (its normal a rational unit vector next to the file's): an ellipse,
        // centre on the axis, by two conjugate half diameters r (u + al a) - u1, u2 unit vectors across the axis, al so
        // that the point lies in the plane. The plane is the auxiliary surface.
        const V3 nP = rationalUnitNear(ft.b); const Q na = dot(nP, a); if (na.sign() == 0) { why = "a free-form surface touches a cylinder along a plane curve whose plane is along the axis"; return false; }
        const Q del = snapS(dotD(ft.a, dOf(nP))); const V3 pc = o + a * ((del - dot(nP, o)) / na);
        const V3 u1 = unitPerpNear(a, across(a, dOf(pc), mid)), u2 = cross(a, u1);
        ch.c.circle = true; ch.c.p = pc; ch.c.d = (u1 - a * (dot(nP, u1) / na)) * r; ch.c.e = (u2 - a * (dot(nP, u2) / na)) * r; ch.aux = auxPlaneOf(nP, del); }
      else { const V3 P = o + a * snapS(dotD(ft.a - dOf(o), dOf(a))); ch.c = circleOf(P, a, r, mid); ch.aux = auxPlaneOf(a, dot(a, P)); } }
    else if (kb == 2) { const V3 s = centreQ(sB), nu = rationalUnitNear(ft.b); const Q R = V(xb.r); const double h = dotD(ft.a - dOf(s), dOf(nu)) / R.toDouble();
      if (!(std::fabs(h) < 1 - 1e-9)) { why = "a free-form surface touches a sphere in a circle without a radius"; return false; }
      const std::pair<Q, Q> cs = unitCircleNear(std::sqrt(1 - h * h), h); const V3 P = s + nu * (R * cs.second); ch.c = circleOf(P, nu, R * cs.first, mid); ch.aux = auxPlaneOf(nu, dot(nu, P)); }
    else if (kb == 3) { const V3 A = dirQ(sB), o = centreQ(sB); const Q m = slopeOwn(sB), r0 = V(xb.r); const V3 tip = o - A * (r0 / m);
      if (ft.circle) { const Q q = snapS(dotD(ft.a - dOf(o), dOf(A))), rho = r0 + q * m; if (rho.sign() <= 0) { why = "a free-form surface touches a cone in a circle without a radius"; return false; }
        const V3 P = o + A * q; ch.c = circleOf(P, A, rho, mid); ch.aux = auxPlaneOf(A, dot(A, P)); }
      else { const double zM = dotD(mid - dOf(tip), dOf(A)); const V3 u = unitPerpNear(A, across(A, dOf(tip), mid) * (m.toDouble() * zM < 0 ? -1.0 : 1.0)), mm = cross(A, u); ch.c.p = tip; ch.c.d = (A + u * m) * lineLen; ch.aux = auxPlaneOf(mm, dot(mm, tip)); } }
    else if (kb == 4) { const V3 cT = centreQ(sB), a = clsQ(sB); const Q R = V(xb.R), r = V(xb.r);
      if (ft.sub == 1) { const V3 u = unitPerpNear(a, across(a, dOf(cT), ft.a)), q = cT + u * R, nu = cross(a, u); ch.c = circleOf(q, nu, r, mid); ch.aux = auxPlaneOf(nu, dot(nu, q)); }
      else { const double x = ft.R - R.toDouble(), z = dotD(ft.a - dOf(cT), dOf(a)), l = std::sqrt(x * x + z * z); if (!(l > 0)) { why = "a free-form surface touches a torus in a circle that is not on its tube"; return false; }
        const std::pair<Q, Q> cs = unitCircleNear(x / l, z / l); const Q rho = R + r * cs.first; const V3 P = cT + a * (r * cs.second); if (rho.sign() <= 0) { why = "a free-form surface touches a torus in a circle without a radius"; return false; }
        ch.c = circleOf(P, a, rho, mid); const Q aC = cs.first.sign() < 0 ? Q(0) - cs.first : cs.first, aS = cs.second.sign() < 0 ? Q(0) - cs.second : cs.second;
        if (aS < aC || aS == aC) ch.aux = auxPlaneOf(a, dot(a, P)); else ch.aux = auxCylAt(a, rho, P); } }
    else { why = "a tangent edge of a kind not read yet"; return false; }
    ch.isoSurf = ft.sF; ch.isoSide = ft.side; ch.iso = (ft.side == 1 || ft.side == 3) ? 0 : 1;
    std::vector<sttf_detail::FreeRow>& rs = freeRows[ft.sF]; bool have = false;
    for (const sttf_detail::FreeRow& r : rs) if (r.side == ft.side) { if (r.other != sB || r.rail) { why = "a border of a free-form surface touches two surfaces (not yet)"; return false; } have = true;
      // (the same border again, in another edge: the same curve - the one made first)
      const bool roundA = ch.c.circle && dot(ch.c.d, ch.c.e).sign() == 0 && dot(ch.c.d, ch.c.d) == dot(ch.c.e, ch.c.e), roundB = r.c.circle && dot(r.c.d, r.c.e).sign() == 0 && dot(r.c.d, r.c.d) == dot(r.c.e, r.c.e);
      if (ch.c.circle != r.c.circle) { why = "a border of a free-form surface touches along a line and a circle (not yet)"; return false; }
      if (ch.c.circle && !(roundA && roundB)) { bool same = isZero(ch.c.p - r.c.p);  // (ellipses: the same when the two half diameters of the one are points of the other)
        for (const V3* v : {&ch.c.d, &ch.c.e}) { Q al, be; tt_detail::conicCoords(r.c, *v, al, be); if (!isZero(*v - r.c.d * al - r.c.e * be) || al * al + be * be != Q(1)) same = false; }
        if (!same) { why = "a border of a free-form surface touches along two ellipses (not yet)"; return false; } }
      else if (ch.c.circle) { const Q rr = dot(r.c.d, r.c.d); if (!isZero(ch.c.p - r.c.p) || dot(ch.c.d, ch.c.d) != rr || !isZero(cross(cross(ch.c.d, ch.c.e), cross(r.c.d, r.c.e)))) { why = "a border of a free-form surface touches along two circles (not yet)"; return false; } }
      else if (!isZero(cross(ch.c.d, r.c.d)) || !isZero(cross(ch.c.p - r.c.p, r.c.d))) { why = "a border of a free-form surface touches along two lines (not yet)"; return false; } }
    if (!have) { sttf_detail::FreeRow r; r.side = ft.side; r.c = ch.c; r.form = formOfFile(sB); r.other = sB; rs.push_back(r); }
    return true;
  };
  for (Chain& ch : chains) {
    if (!ch.tangent) continue;
    if (tang[(size_t)ch.e0] == 2) { if (!freeChain(ch)) return false; continue; }
    const std::pair<int, int> ab = ordered(faceGroupSurf[(size_t)ch.fa], faceGroupSurf[(size_t)ch.fb]); const int a = ab.first, b = ab.second;
    const Touch& t = touchOf.at(ab); const SV &xa = sv.at(a), &xb = sv.at(b); const D3 mid = ch.guide[ch.guide.size() / 2];
    if (t.type == 1) { const V3 n = dirQ(a), ax = clsQ(b), o = axisO(b), m = cross(ax, n); ch.c.p = o - n * (V(xb.r) * Q(t.sg)); ch.c.d = ax * lineLen; ch.aux = auxPlaneOf(m, dot(m, o)); }
    else if (t.type == 2) { const V3 ax = clsQ(a), o = axisO(a), m = cross(ax, t.u); ch.c.p = o + t.u * V(xa.r); ch.c.d = ax * lineLen; ch.aux = auxPlaneOf(m, dot(m, o)); }
    else if (t.type == 3) { const V3 ax = clsQ(b), c0 = centreQ(b) - ax * (V(xb.r) * Q(t.sg)); ch.c = circleOf(c0, ax, V(xb.R), mid); ch.aux = auxCylinder(b, V(xb.R), c0); }
    else if (t.type == 4) { const V3 ax = clsQ(b), c0 = centreQ(b); ch.c = circleOf(c0, ax, V(xa.r), mid); ch.aux = auxPlaneOf(ax, dot(ax, c0)); }
    else if (t.type == 5) { const V3 bc = clsQ(a), q = centreQ(b) + t.u * V(xb.R); ch.c = circleOf(q, bc, V(xb.r), mid); ch.aux = auxPlaneOf(bc, dot(bc, q)); }
    else if (t.type == 6) { const V3 ax = clsQ(a), s = centreQ(b); const Dir& da = dirs[(size_t)dirOf.at(a).first]; ch.c = da.skew ? circleOfSkew(s, ax, da.e1, V(xb.r), mid) : circleOf(s, ax, V(xb.r), mid); ch.aux = auxPlaneOf(ax, dot(ax, s)); }
    else if (t.type == 7) { const V3 nu = cross(clsQ(b), t.u), s = centreQ(a); ch.c = circleOf(s, nu, V(xa.r), mid); ch.aux = auxPlaneOf(nu, dot(nu, s)); }
    else if (t.type == 8) {  // the ruling in which the plane touches: through the tip, along A + m u, the plane's normal being +-(C u - S A)
      const V3 n = dirQ(a), A = dirQ(b); const Q m = slopeOwn(b), C = angOf(b).C, Sm = m * C, tau = Q(0) - dot(n, A) / Sm; const V3 u = (n * tau + A * Sm) * (Q(1) / C), tip = centreQ(b) - A * (V(xb.r) / m);
      if (dot(u, u) != Q(1) || dot(u, A).sign() != 0) throw BoolError("internal", "trimmed B-rep from STEP: the ruling of a cone in a plane that touches it");
      const V3 mm = cross(A, u); ch.c.p = tip; ch.c.d = (A + u * m) * lineLen; ch.aux = auxPlaneOf(mm, dot(mm, tip)); }
    else if (t.type == 9) { const V3 ax = clsQ(a); const Q ma = slopeCls(a); const V3 tip = axisO(a) + ax * (V(xa.h) - V(xa.r) / ma), mm = cross(ax, t.u); ch.c.p = tip; ch.c.d = (ax + t.u * ma) * lineLen; ch.aux = auxPlaneOf(mm, dot(mm, tip)); }
    else if (t.type == 10) { const V3 ax = clsQ(b); const Q rho = V(xb.R) - V(xb.r) * t.C * Q(t.sg), z = V(xb.h) + V(xb.r) * t.S * Q(t.sg * t.sg2); const V3 c0 = axisO(b) + ax * z;
      if (rho.sign() <= 0) { why = "a cone and a torus touch in a circle without a radius"; return false; }
      ch.c = circleOf(c0, ax, rho, mid); ch.aux = auxPlaneOf(ax, dot(ax, c0)); }
    else if (t.type == 11) { const V3 ax = clsQ(b), c0 = centreQ(a) + ax * (V(xa.r) * t.S); const Q rho = V(xa.r) * t.C;
      if (rho.sign() <= 0) { why = "a sphere and a torus touch in a circle without a radius"; return false; }
      ch.c = circleOf(c0, ax, rho, mid); ch.aux = auxPlaneOf(ax, dot(ax, c0)); }
    else if (t.type == 14) { const V3 ax = clsQ(b), c0 = centreQ(a) + ax * (V(xa.r) * t.S * Q(t.sg)); const Q rho = V(xa.r) * t.C;  // (the foot of the sphere's centre on the cone's line: at r_s (C, sg S) from it)
      if (rho.sign() <= 0) { why = "a sphere and a cone touch in a circle without a radius"; return false; }
      ch.c = circleOf(c0, ax, rho, mid); ch.aux = auxPlaneOf(ax, dot(ax, c0)); }
    else if (t.type == 12) { const V3 ax = clsQ(a); const Q rho = V(xa.R) + V(xa.r) * t.C * Q(t.sg), z = V(xa.h) + V(xa.r) * t.S * Q(t.sg); const V3 c0 = axisO(a) + ax * z;
      if (rho.sign() <= 0) { why = "two tori touch in a circle without a radius"; return false; }
      ch.c = circleOf(c0, ax, rho, mid);
      const Q aC = t.C.sign() < 0 ? Q(0) - t.C : t.C, aS = t.S.sign() < 0 ? Q(0) - t.S : t.S;
      if (aS < aC || aS == aC) ch.aux = auxPlaneOf(ax, dot(ax, c0)); else ch.aux = auxCylinder(a, rho, c0); }  // (across the common normal there)
    else if (t.type == 13) { const V3 nu = cross(clsQ(a), t.u), q = centreQ(a) + t.u * V(xa.R); ch.c = circleOf(q, nu, V(xa.r), mid); ch.aux = auxPlaneOf(nu, dot(nu, q)); }
    else { why = "a tangent edge of a kind not read yet"; return false; }
  }
  // ---- A ridge that ends where its two surfaces touch each other (docs/DESIGN.md, "横切る対"): two roundings of one
  // plane (or of one ball) that run into each other - two cylinders of ONE radius whose axes MEET. The two touch in
  // the two points of the common perpendicular through the meeting point O of the axes, at the radius from it; their
  // curve has a double point in each, and an end of the ridge there is no point of three surfaces in general
  // position (the ridge's two surfaces and the auxiliary plane of either tangent edge touch there). But the curve of
  // two such cylinders is two ellipses, each in a plane through O: with w = x - O and unit axes a1, a2,
  //   (w.w - (w.a1)^2 - r^2) - (w.w - (w.a2)^2 - r^2) = (w.(a2 - a1)) (w.(a2 + a1)).
  // The ridge is a piece of the ellipse in one of the two planes, and that plane B crosses BOTH cylinders all along
  // it. So the ridge is held as a tangent edge is: two halves, the curve of B on the one cylinder and on the other
  // (TbTouch::cross, TtSeam::cross) - and every corner there is a point of three surfaces in general position (the
  // cylinder, the auxiliary plane of its tangent edge, B). Chosen here in doubles (which chains; which of the two
  // planes); that the numbers are so (one radius, axes that meet, the ellipse on both cylinders and on B, the two
  // cylinders crossing between the ends) is exact here and proved again by ttProve. Only for a ridge that ends in
  // such a point: every other edge of two cylinders is their own curve, as it was.
  for (Chain& ch : chains) {
    if (ch.tangent || ch.closed) continue;
    const int a = faceGroupSurf[(size_t)ch.fa], b = faceGroupSurf[(size_t)ch.fb]; if (kindOf(a) != 1 || kindOf(b) != 1) continue;
    const V3 a1 = clsQ(a), a2 = clsQ(b), o1 = axisO(a), o2 = axisO(b), cr = cross(a1, a2);
    { const D3 a1D = dOf(a1), a2D = dOf(a2), o1D = dOf(o1), o2D = dOf(o2); bool touchEnd = false;
      for (int v : {ch.v0, ch.v1}) { const D3 w1 = in.verts[(size_t)v] - o1D, w2 = in.verts[(size_t)v] - o2D; if (lenD(crossD(unitD(w1 - a1D * dotD(w1, a1D)), unitD(w2 - a2D * dotD(w2, a2D)))) < 1e-4) touchEnd = true; }
      if (!touchEnd) continue; }
    const Q r = V(sv.at(a).r);
    if (isZero(cr) || dot(a1, a1) != Q(1) || dot(a2, a2) != Q(1) || r != V(sv.at(b).r) || dot(o2 - o1, cr).sign() != 0) continue;  // (not that kind: refused below, as before, where the corner is looked for)
    const V3 O = o1 + a1 * (dot(cross(o2 - o1, a2), cr) / dot(cr, cr));  // (the point of both axes)
    const D3 OD = dOf(O); V3 nb = a1 - a2; { const V3 alt = a1 + a2; double w0 = 0, w1 = 0; for (const D3& x : ch.guide) { w0 = std::max(w0, std::fabs(dotD(x - OD, dOf(nb))) / lenD(dOf(nb))); w1 = std::max(w1, std::fabs(dotD(x - OD, dOf(alt))) / lenD(dOf(alt))); } if (w1 < w0) nb = alt; }
    const Q na = dot(nb, a1);  // (1 -+ a1 . a2: not zero, the axes are not parallel)
    const D3 mid = ch.guide[ch.guide.size() / 2], wm = mid - OD, a1D = dOf(a1);
    const V3 u1 = unitPerpNear(a1, wm - a1D * dotD(wm, a1D)), u2 = cross(a1, u1);  // (the middle of the ridge near the parameter 0: the point without a parameter is across the cylinder)
    ch.c.circle = true; ch.c.p = O; ch.c.d = (u1 - a1 * (dot(nb, u1) / na)) * r; ch.c.e = (u2 - a1 * (dot(nb, u2) / na)) * r;
    ch.aux = auxPlaneOf(nb, dot(nb, O)); ch.cross = true;
  }
  // ---- the free-form surfaces of a solid with tangent edges along their borders: made again - the borders put so that
  // the surfaces touch there exactly, every free-form surface continued beyond its borders (step_tb_tangent_free.hpp)
  if (!freeTan.empty()) for (const auto& kv : freeP) {
    std::vector<BezierPatch> P; std::string w; if (!sttf_detail::freePatchesTouching(in, kv.first, pts, anyRecognised ? 0.9 * tol : tol, freeRows[kv.first], P, w, oldRounding ? 0.0 : unitOfRead)) { why = w; return false; }
    for (Chain& ch : chains) if (ch.isoSurf == kv.first) sttf_detail::isoOfSide(P, ch.isoSide, ch.iso, ch.isoAt);
    const int no = surfNo.at(kv.first); spec.surfaces[(size_t)no] = P; SD[(size_t)no].clear(); for (const BezierPatch& bp : P) SD[(size_t)no].emplace_back(bp);
  }
  // ---- the walls of the rails: over the border (the line of constant parameter isoAt of every patch along it, as the
  // surface has been put and continued) a ruled surface along the plane's normal - one patch per patch of the border,
  // with the border's own control points and parameter: C(s) + mu n, mu from -5/13 to 8/13 of the wall's height (the
  // curve is no middle line of a patch). It has no equation; ttProve proves what it is from its control points.
  std::vector<std::vector<BezierPatch>> railWalls(railNo.size());
  for (const auto& kv : railNo) {
    const int sF = kv.first.first, side = kv.first.second; const std::vector<BezierPatch>& P = spec.surfaces[(size_t)surfNo.at(sF)]; int iso; Q at; sttf_detail::isoOfSide(P, side, iso, at);
    const sttf_detail::FreeRow* fr = nullptr; for (const sttf_detail::FreeRow& r : freeRows.at(sF)) if (r.side == side) fr = &r;
    const V3 n = fr->form.pl.n; const double nl = std::sqrt(dot(n, n).toDouble()); const Q H = Q::fromDouble(std::pow(2.0, std::round(std::log2(0.03 * diag / nl)))), m0 = Q(0) - H * Q(BigInt(5), BigInt(13)), m1 = H * Q(BigInt(8), BigInt(13));
    const std::vector<std::array<tb_detail::SideMate, 4>> mates = tb_detail::seamsOf(P); std::vector<BezierPatch>& W = railWalls[(size_t)kv.second];
    for (size_t p = 0; p < P.size(); ++p) { if (mates[p][(size_t)side].patch >= 0 || mates[p][(size_t)side].point) continue;
      const std::vector<H4> C = tt_detail::isoRowH(P[p], iso, at); BezierPatch M; M.du = (int)C.size() - 1; M.dv = 1; M.u0 = Q((long long)W.size()); M.u1 = Q((long long)W.size() + 1); M.v0 = Q(0); M.v1 = Q(1);
      for (const H4& c : C) for (const Q& mu : {m0, m1}) M.h.push_back(H4{c[0] + n[0] * mu * c[3], c[1] + n[1] * mu * c[3], c[2] + n[2] * mu * c[3], c[3]});
      W.push_back(std::move(M)); }
    if (W.empty()) { why = "a tangent edge along a border of a free-form surface that is neither a line nor a circle: the border has no patches"; return false; }
  }
  // ---- the planes: of the file, then the auxiliary ones (each larger than all the curved surfaces)
  std::map<std::array<Q, 4>, int> planeNoOf; V3 planeCentre(Q(0), Q(0), Q(0)); double planeReach = 0;  // (every plane made, by its equation with its normal's first entry positive; and what a later one is made with)
  { D3 l2 = lo, h2 = hi;
    std::vector<const std::vector<BezierPatch>*> curved; for (const auto& S : spec.surfaces) curved.push_back(&S); for (const AuxCy& ac : auxCy) curved.push_back(&ac.P);
    for (const auto* S : curved) for (const BezierPatch& bp : *S) for (const H4& c : bp.h) { const double w = c[3].toDouble(); for (size_t k = 0; k < 3; ++k) { const double x = c[(int)k].toDouble() / w; l2[k] = std::min(l2[k], x); h2[k] = std::max(h2[k], x); } }
    const double reach = lenD(h2 - l2); const D3 m2 = (l2 + h2) * 0.5; const V3 centre(Q::fromDouble(m2[0]), Q::fromDouble(m2[1]), Q::fromDouble(m2[2]));
    for (int s : usedSurf) if (kindOf(s) == 0) { TtForm f; const BezierPatch P = ttPlane(plN(s), plD(s), centre, reach, salt0 + (int)spec.surfaces.size(), f); surfNo[s] = push({P}, f, s); }
    std::vector<int> no; for (const AuxPl& ap : auxPl) { TtForm f; const BezierPatch P = ttPlane(ap.n, ap.d, centre, reach, salt0 + (int)spec.surfaces.size(), f); no.push_back(push({P}, f, -1)); }
    planeCentre = centre; planeReach = reach; for (const auto& kv : auxPlane) planeNoOf[kv.first] = no[(size_t)(-2 - kv.second)];
    for (int s : usedSurf) if (kindOf(s) == 0) { V3 n = plN(s); Q d = plD(s); int k = 0; while (n[k].sign() == 0) ++k; if (n[k].sign() < 0) { n = n * Q(-1); d = Q(0) - d; } planeNoOf[std::array<Q, 4>{n[0], n[1], n[2], d}] = surfNo.at(s); }
    std::vector<int> noCy; for (const AuxCy& ac : auxCy) noCy.push_back(push(ac.P, ac.f, -1));
    std::vector<int> noRail; for (const std::vector<BezierPatch>& W : railWalls) noRail.push_back(push(W, TtForm(), -1));
    for (Chain& ch : chains) { if (ch.aux <= RAIL) ch.aux = noRail[(size_t)(RAIL - ch.aux)]; else if (ch.aux <= CYL) ch.aux = noCy[(size_t)(CYL - ch.aux)]; else if (ch.aux <= -2) ch.aux = no[(size_t)(-2 - ch.aux)]; } }
  for (auto& kv : kissAt) { KissAt& k = kv.second; V3 m = k.m; Q md = k.md; { int i = 0; while (m[i].sign() == 0) ++i; if (m[i].sign() < 0) { m = m * Q(-1); md = Q(0) - md; } }
    const std::array<Q, 4> key{m[0], m[1], m[2], md}; const auto it = planeNoOf.find(key);
    if (it != planeNoOf.end()) k.M = it->second; else { TtForm f; const BezierPatch P = ttPlane(m, md, planeCentre, planeReach, salt0 + (int)spec.surfaces.size(), f); k.M = push({P}, f, -1); planeNoOf[key] = k.M; } }
  for (int g : faceGroupSurf) spec.faces.push_back({surfNo.at(g), 0});
  for (size_t f = 0; f < nF; ++f) { const int g = find((int)f); spec.faces[(size_t)faceNo.at(g)].second = (in.faces[(size_t)g].same ? 1 : -1) * (normalSign.count(in.faces[(size_t)g].surf) ? normalSign.at(in.faces[(size_t)g].surf) : 1); }
  // ---- which surfaces touch (as the spec numbers them)
  for (const Chain& ch : chains) if (ch.cross) {  // (a ridge held as two halves: whether the halves N_aux x N_a and N_aux x N_b run the same way - doubles; ttProve proves it)
    const int sa = spec.faces[(size_t)ch.fa].first, sb = spec.faces[(size_t)ch.fb].first; const std::pair<int, int> key{std::min(sa, sb), std::max(sa, sb)};
    const SFoot fa = footOn(SD[(size_t)sa], ch.probe[1]), fb = footOn(SD[(size_t)sb], ch.probe[1]), fm = footOn(SD[(size_t)ch.aux], ch.probe[1]);
    TbTouch tc; tc.aux = ch.aux; tc.cross = true; tc.only = false; tc.nn = dotD(crossD(fm.N, fa.N), crossD(fm.N, fb.N)) > 0 ? 1 : -1;
    const auto it = spec.touch.find(key); if (it != spec.touch.end() && (it->second.aux != tc.aux || !it->second.cross || it->second.nn != tc.nn)) { why = "two cylinders with two ridges that end where the two touch, in two planes or the two not alike (not yet)"; return false; }
    spec.touch[key] = tc;
  }
  for (const Chain& ch : chains) if (ch.tangent) {
    const int sa = spec.faces[(size_t)ch.fa].first, sb = spec.faces[(size_t)ch.fb].first; const std::pair<int, int> key{std::min(sa, sb), std::max(sa, sb)};
    const SFoot fa = footOn(SD[(size_t)sa], ch.probe[1]), fb = footOn(SD[(size_t)sb], ch.probe[1]);
    TbTouch tc; tc.aux = ch.aux; tc.nn = dotD(fa.N, fb.N) > 0 ? 1 : -1;
    const auto it = spec.touch.find(key); if (it != spec.touch.end() && (it->second.aux != tc.aux || it->second.cross)) { why = "two surfaces touch along two curves (not yet)"; return false; }
    if (it != spec.touch.end()) tc.only = it->second.only;
    else if (ch.iso >= 0) { const bool freeA = out.forms[(size_t)sa].kind < 0; tc.only = tt_detail::isoTouchOnly(spec.surfaces[(size_t)(freeA ? sa : sb)], ch.iso, ch.isoAt, out.forms[(size_t)(freeA ? sb : sa)]); }
    else tc.only = tt_detail::touchOnly(out.forms[(size_t)sa], out.forms[(size_t)sb]);
    if (std::getenv("GEONEL_TBDBG")) std::fprintf(stderr, "dbg: touch %d (kind %d) %d (kind %d): iso %d only %d\n", sa, out.forms[(size_t)sa].kind, sb, out.forms[(size_t)sb].kind, ch.iso, (int)tc.only);
    spec.touch[key] = tc;
  }
  // ---- the vertices: for every face its corner there - a point of its surface and of the two surfaces its two edges there are curves of
  auto otherOf = [&](int e, int face) { const Chain& ch = chains[(size_t)chainOf[(size_t)e]]; return ch.tangent || ch.cross ? ch.aux : spec.faces[(size_t)(ch.fa == face ? ch.fb : ch.fa)].first; };
  std::map<std::pair<int, std::array<int, 3>>, int> vertNo; std::vector<int> firstAt(nV, -1);
  auto vertexOfTriple = [&](int v, std::array<int, 3> t) { std::sort(t.begin(), t.end()); const auto key = std::make_pair(v, t); const auto it = vertNo.find(key); if (it != vertNo.end()) return it->second;
    const int id = (int)spec.verts.size(); spec.verts.push_back(in.verts[(size_t)v]); spec.triples.push_back(t);
    if (std::getenv("GEONEL_TBDBG")) std::printf("dbg: vertex %d of the description: file vertex %d, surfaces %d %d %d%c", id, v, t[0], t[1], t[2], 10); spec.same.push_back(firstAt[(size_t)v] < 0 ? id : firstAt[(size_t)v]); if (firstAt[(size_t)v] < 0) firstAt[(size_t)v] = id; return vertNo[key] = id; };
  // (doubles, to choose only: how far three surfaces are from touching at the vertex v - the determinant of their unit normals)
  std::map<std::pair<int, int>, D3> normalAt;
  auto nrm = [&](int s, int v) { const auto key = std::make_pair(s, v); const auto it = normalAt.find(key); if (it != normalAt.end()) return it->second; return normalAt[key] = unitD(footOn(SD[(size_t)s], in.verts[(size_t)v]).N); };
  auto det3 = [&](int a, int b, int c, int v) { return std::fabs(dotD(nrm(a, v), crossD(nrm(b, v), nrm(c, v)))); };
  std::set<std::pair<int, int>> joints;  // pairs of surfaces whose curves on a face meet without crossing in a corner of it
  // the corner of `face` at v, at the end of edge e: (its surface, the other surface of e, the other surface of its other edge there); false: none
  auto corner = [&](int v, int face, int e, std::array<int, 3>& t) {
    { const auto kq = kissAt.find(v);  // (a circle touches a line here: the point of the face's surface, the edge's other surface and the plane through the axis)
      if (kq != kissAt.end()) { t = {spec.faces[(size_t)face].first, otherOf(e, face), kq->second.M};
        // (a cylinder: the plane along its axis touches it along a whole line - said below, as of the surfaces whose curves meet without crossing, so that a cut across both is known to cross that line once)
        if (kindOf(kq->second.B) == 1) { const int sb = surfNo.at(kq->second.B), sc = surfNo.at(kq->second.C); joints.insert({std::min(sb, sc), std::max(sb, sc)}); }
        return t[0] != t[1] && t[0] != t[2] && t[1] != t[2]; } }
    int other = -1, cnt = 0; for (int x : edgesAt[(size_t)v]) { const auto fe = facesOfEdge(x); if (fe.first != face && fe.second != face) continue; ++cnt; if (x != e) other = x; }
    if (cnt != 2 || other < 0) { if (std::getenv("GEONEL_TBDBG")) std::printf("dbg: corner: file vertex %d, face %d, edge %d: the face has %d edges there%c", v, face, e, cnt, 10); return false; }
    t = {spec.faces[(size_t)face].first, otherOf(e, face), otherOf(other, face)}; if (t[0] == t[1] || t[0] == t[2]) return false;
    if (std::getenv("GEONEL_TBDBG") && (t[1] == t[2] || det3(t[0], t[1], t[2], v) < 1e-6)) { std::printf("dbg: corner: file vertex %d, face %d (surface %d), edges %d %d: surfaces %d %d, det %.3g; candidates:", v, face, t[0], e, other, t[1], t[2], t[1] == t[2] ? 0.0 : det3(t[0], t[1], t[2], v));
      for (int x : edgesAt[(size_t)v]) { const Chain& ch = chains[(size_t)chainOf[(size_t)x]]; for (int s : {spec.faces[(size_t)ch.fa].first, spec.faces[(size_t)ch.fb].first, ch.tangent || ch.cross ? ch.aux : -1}) if (s >= 0 && s != t[0] && s != t[1] && s != t[2]) std::printf(" %d (%.3g, %.3g)", s, det3(t[0], t[1], s, v), det3(t[0], t[2], s, v)); } std::printf("%c", 10); }
    // (2026-12-18: a tangent edge between the two other surfaces ends here - they touch in this vertex whatever the
    //  determinant of the file's numbers says. Read so in the second reading only: see touchCornerPass.)
    bool touchHere = false;
    if (t[1] != t[2] && !ttNoTouchCorners()) for (int x : edgesAt[(size_t)v]) { const Chain& cx = chains[(size_t)chainOf[(size_t)x]]; if (!cx.tangent) continue;
      const int sa = spec.faces[(size_t)cx.fa].first, sb = spec.faces[(size_t)cx.fb].first; if ((sa == t[1] && sb == t[2]) || (sa == t[2] && sb == t[1])) touchHere = true; }
    if (touchHere && !(det3(t[0], t[1], t[2], v) < 1e-6)) { if (touchCornerPass()) { if (std::getenv("GEONEL_TBDBG")) std::printf("dbg: corner: file vertex %d, face %d: surfaces %d %d touch here along a tangent edge (det %.3g)%c", v, face, t[1], t[2], det3(t[0], t[1], t[2], v), 10); } else { touchCornerSeen() = true; touchHere = false; } }
    if (t[1] == t[2] || touchHere || det3(t[0], t[1], t[2], v) < 1e-6) {
      // The two edges of the face meet here without crossing (a rounding that goes on round a corner: a line into a
      // circle; or one curve in two edges): the corner is the point of the face's surface, this edge's other surface
      // and a third surface through the vertex that crosses both curves - the same one for the two edges.
      int best = -1; double bd = 0.05;
      for (int x : edgesAt[(size_t)v]) { const Chain& ch = chains[(size_t)chainOf[(size_t)x]];
        for (int s : {spec.faces[(size_t)ch.fa].first, spec.faces[(size_t)ch.fb].first, ch.tangent || ch.cross ? ch.aux : -1}) { if (s < 0 || s == t[0] || s == t[1] || s == t[2]) continue;
          const double d = std::min(det3(t[0], t[1], s, v), det3(t[0], t[2], s, v)); if (d > bd || (d == bd && best >= 0 && s < best)) { bd = d; best = s; } } }
      if (best < 0) return false;
      if (t[1] != t[2]) joints.insert({std::min(t[1], t[2]), std::max(t[1], t[2])});
      t[2] = best;
    }
    return true;
  };
  // (a vertex of four or more surfaces where no tangent edge ends: ONE vertex of the description, without its three
  //  surfaces - tbBuild makes the vertices of the corner, finds its exact point and proves that they are that point)
  std::map<int, int> cornerVert;
  auto cornerVertex = [&](int v) { const auto it = cornerVert.find(v); if (it != cornerVert.end()) return it->second;
    const int id = (int)spec.verts.size(); spec.verts.push_back(in.verts[(size_t)v]); spec.triples.push_back({-1, -1, -1}); spec.same.push_back(id);
    return cornerVert[v] = id; };
  auto endVertex = [&](const Chain& ch, bool second, int face, int& id) {  // the vertex in which the chain (its half on `face`, for a tangent one) ends
    const int v = second ? ch.v1 : ch.v0, e = second ? ch.e1 : ch.e0; std::array<int, 3> t, t2;
    if (cornerNo.count(v)) { id = cornerVertex(v); return true; }
    if (ch.tangent) { if (!corner(v, face, e, t)) { why = "a tangent edge ends where its face has no corner of two edges whose surfaces cross, and no third surface across them (not yet)"; return false; } id = vertexOfTriple(v, t); return true; }
    if (ch.cross) { if (!corner(v, face, e, t)) { why = "a ridge of two roundings ends where its face has no corner of two edges whose surfaces cross, and no third surface across them (not yet)"; return false; } id = vertexOfTriple(v, t); return true; }
    const bool okA = corner(v, ch.fa, e, t), okB = corner(v, ch.fb, e, t2);
    if (!okA && !okB && std::getenv("GEONEL_TBDBG")) { std::printf("dbg: no corner at file vertex %d (%g %g %g), edge %d between faces %d %d (file surfaces %d %d):", v, in.verts[(size_t)v][0], in.verts[(size_t)v][1], in.verts[(size_t)v][2], e, ch.fa, ch.fb, faceGroupSurf[(size_t)ch.fa], faceGroupSurf[(size_t)ch.fb]);
      for (int x : edgesAt[(size_t)v]) { const auto fe = facesOfEdge(x); std::printf(" [edge %d%s faces %d %d kinds %d %d]", x, tang[(size_t)x] ? " tangent" : "", fe.first, fe.second, kindOf(faceGroupSurf[(size_t)fe.first]), kindOf(faceGroupSurf[(size_t)fe.second])); } std::printf("\n"); }
    if (!okA && !okB) { why = "an edge ends where neither of its faces has a corner of two edges whose surfaces cross, and no third surface across them (not yet)"; return false; }
    id = vertexOfTriple(v, okA ? t : t2); if (okA && okB) vertexOfTriple(v, t2);
    return true;
  };
  // ---- A tangent edge along a border of a free-form surface, whose points in the file stand off the exact curve by
  // more than half the tolerance: where two surfaces touch, a point can lie on both within the tolerance and still be
  // far from the curve in which they touch (the gap between them grows with the square of the distance only) - the
  // files' edges swing about it. When every point of the edge is on both surfaces as they have been put (within the
  // tolerance), its points are taken to their nearest points of the exact curve: they only guide (which branch, which way).
  for (Chain& ch : chains) if (ch.tangent && ch.iso >= 0 && !ch.rail) {
    const D3 cp0 = dOf(ch.c.p), cd = dOf(ch.c.d), ce = dOf(ch.c.e); const double dd = dotD(cd, cd), ee = dotD(ce, ce), de = dotD(cd, ce), det = dd * ee - de * de;
    auto nearOn = [&](const D3& x, D3& pt, D3& tn) { const D3 w = x - cp0; if (!ch.c.circle) { pt = cp0 + cd * (dotD(w, cd) / dd); tn = unitD(cd); return; }
      const double al = (ee * dotD(w, cd) - de * dotD(w, ce)) / det, be = (dd * dotD(w, ce) - de * dotD(w, cd)) / det, l = std::sqrt(al * al + be * be); if (!(l > 0)) { pt = x; tn = unitD(ce); return; }
      pt = cp0 + cd * (al / l) + ce * (be / l); tn = unitD(ce * (al / l) - cd * (be / l)); };
    double worst = 0; for (const D3& x : ch.guide) { D3 pt, tn; nearOn(x, pt, tn); worst = std::max(worst, lenD(x - pt)); }
    if (!(worst > 0.5 * tol)) continue;
    const int sA = spec.faces[(size_t)ch.fa].first, sB = spec.faces[(size_t)ch.fb].first; bool on = true;
    for (const D3& x : ch.guide) if (footOn(SD[(size_t)sA], x).dist > tol || footOn(SD[(size_t)sB], x).dist > tol) { on = false; break; }
    if (!on) continue;  // (refused below, with the reason)
    if (std::getenv("GEONEL_TBDBG")) std::printf("dbg: a tangent edge along a border of a free-form surface: its points in the file are up to %.3g from the exact curve (tolerance %.3g), all on both surfaces - taken to the curve\n", worst, tol);
    for (D3& x : ch.guide) { D3 pt, tn; nearOn(x, pt, tn); x = pt; }
    for (int k = 0; k < 3; ++k) { D3 pt, tn; nearOn(ch.probe[k], pt, tn); ch.probe[k] = pt; ch.dir[k] = dotD(tn, ch.dir[k]) < 0 ? tn * -1.0 : tn; }
  }
  // (GEONEL_TBPREC: a census, printed - for every chain how far the points of the file's edge are from its two surfaces as
  //  they have been put, and from the same two surfaces as the file gives them (those with an equation); nothing is decided by it)
  if (std::getenv("GEONEL_TBPREC")) {
    auto fileDist = [&](int file, const D3& x) -> double { if (file < 0 || file >= (int)in.surfs.size()) return -1; const LooseSurface& ls = in.surfs[(size_t)file]; const D3 o{{ls.o[0], ls.o[1], ls.o[2]}}, ax = unitD(D3{{ls.a[0], ls.a[1], ls.a[2]}}), w = x - o; const double h = dotD(w, ax), rho = lenD(w - ax * h);
      if (ls.kind == 0) return std::fabs(h); if (ls.kind == 1) return std::fabs(rho - ls.r); if (ls.kind == 2) return std::fabs(lenD(w) - ls.r); if (ls.kind == 3) return std::fabs(rho - ls.r - h * std::tan(ls.ang)) * std::cos(ls.ang); if (ls.kind == 4) return std::fabs(std::hypot(rho - ls.r, h) - ls.r2); return -1; };
    for (size_t ci = 0; ci < chains.size(); ++ci) { const Chain& ch = chains[ci]; const int sA = spec.faces[(size_t)ch.fa].first, sB = spec.faces[(size_t)ch.fb].first, fA = sA < (int)fileOf.size() ? fileOf[(size_t)sA] : -1, fB = sB < (int)fileOf.size() ? fileOf[(size_t)sB] : -1;
      double pa = 0, pb = 0, oa = -1, ob = -1, px = 0; size_t wi = 0;
      for (size_t i = 0; i < ch.guide.size(); ++i) { const double da = footOn(SD[(size_t)sA], ch.guide[i]).dist, db = footOn(SD[(size_t)sB], ch.guide[i]).dist; if (std::max(da, db) > std::max(pa, pb)) wi = i; pa = std::max(pa, da); pb = std::max(pb, db); oa = std::max(oa, fileDist(fA, ch.guide[i])); ob = std::max(ob, fileDist(fB, ch.guide[i])); if (ch.aux >= 0) px = std::max(px, footOn(SD[(size_t)ch.aux], ch.guide[i]).dist); }
      double ea = 0, eb = 0; if (!ch.guide.empty()) for (const D3& x : {ch.guide.front(), ch.guide.back()}) { ea = std::max(ea, footOn(SD[(size_t)sA], x).dist); eb = std::max(eb, footOn(SD[(size_t)sB], x).dist); }
      std::printf("prec: chain %zu tangent %d cross %d closed %d files %d %d kinds %d %d curve %d points %zu placed %.3e %.3e worstAt %zu ends %.3e %.3e file %.3e %.3e aux %.3e tol %.3e%c", ci, (int)ch.tangent, (int)ch.cross, (int)ch.closed, fA, fB, fA >= 0 ? in.surfs[(size_t)fA].kind : -9, fB >= 0 ? in.surfs[(size_t)fB].kind : -9, in.edges[(size_t)ch.e0].curve >= 0 ? in.curves[(size_t)in.edges[(size_t)ch.e0].curve].kind : -2, ch.guide.size(), pa, pb, wi, ea, eb, oa, ob, px, tol, 10); }
  }
  // ---- the edges
  // (2026-12-09) The points of an edge that the file gives as a SPLINE are the file's own approximation of the curve of
  // its two surfaces: measured on the real parts they stand off the file's own surfaces by up to 16 times the tolerance
  // of reading between the edge's ends (the ends themselves are exact to 1e-11). They are hints only - on which side
  // of the other surface a face lies, which branch of the exact curve is meant (TbSpecEdge::guideTol; the branch is
  // then proved like any other, and two branches that near are refused). With wideHints() - ttSolidOfBrep, when the
  // strict reading was refused for such points - they may be that far off. Vertices are held to the tolerance as ever.
  auto hintTolOf = [&](const Chain& ch) { return wideHints() && ch.spline ? 16 * tol : tol; };
  for (const Chain& ch : chains) {
    const int sA = spec.faces[(size_t)ch.fa].first, sB = spec.faces[(size_t)ch.fb].first;
    auto sideOf = [&](int face, bool fwd, int own, int other, int& side) {  // on which side of `other` the face lies along the chain (the face lies to the left of its own way round, seen from outside)
      side = 0;
      for (int k = 0; k < 3; ++k) {
        const SFoot a = footOn(SD[(size_t)own], ch.probe[k]), b = footOn(SD[(size_t)other], ch.probe[k]);
        const double ptol = hintTolOf(ch);
        if (a.dist > ptol || b.dist > ptol) { char buf[200]; std::snprintf(buf, sizeof buf, " (distances %.2e and %.2e, tolerance %.2e)", a.dist, b.dist, tol); why = std::string("a point of an edge is not on the surfaces of its two faces (within the tolerance)") + buf; return false; }
        const D3 nA = unitD(a.N), nB = unitD(b.N); if (lenD(crossD(nA, nB)) < 1e-4) { why = "an edge where its two surfaces touch, and no tangent edge of a kind that is read"; return false; }
        const D3 mA = crossD(nA * (double)spec.faces[(size_t)face].second, ch.dir[k] * (fwd ? 1.0 : -1.0)); const int s = dotD(mA, nB) > 0 ? 1 : -1;
        if (k > 0 && s != side) { why = "along an edge the side of a face changes (the edge touches, or the file's loop is not one)"; return false; }
        side = s;
      }
      return true;
    };
    if (!ch.tangent && !ch.cross) {
      TbSpecEdge se; se.f0 = ch.fa; se.f1 = ch.fb; se.guide = ch.guide; se.guideTol = hintTolOf(ch) > tol ? hintTolOf(ch) : 0;
      if (!sideOf(ch.fa, ch.fwdA, sA, sB, se.side0) || !sideOf(ch.fb, ch.fwdB, sB, sA, se.side1)) return false;
      if (!ch.closed && (!endVertex(ch, false, -1, se.v0) || !endVertex(ch, true, -1, se.v1))) return false;
      spec.edges.push_back(std::move(se)); continue;
    }
    TtSeam sm; sm.sa = sA; sm.sb = sB; sm.aux = ch.aux; sm.c = ch.c; sm.iso = ch.iso; sm.isoAt = ch.isoAt; sm.cross = ch.cross; sm.rail = ch.rail;
    for (int half = 0; half < 2; ++half) {
      TbSpecEdge se; se.f0 = half ? ch.fb : ch.fa; se.f1 = -1; se.aux = ch.aux; se.guide = ch.guide; se.guideTol = hintTolOf(ch) > tol ? hintTolOf(ch) : 0; se.twin = (int)spec.edges.size() + (half ? -1 : 1);
      if (!sideOf(se.f0, half ? ch.fwdB : ch.fwdA, half ? sB : sA, ch.aux, se.side0)) return false;
      if (!ch.closed && (!endVertex(ch, false, se.f0, se.v0) || !endVertex(ch, true, se.f0, se.v1))) return false;
      (half ? sm.eb : sm.ea) = (int)spec.edges.size(); spec.edges.push_back(std::move(se));
    }
    out.seams.push_back(sm);
  }
  if (spec.edges.empty()) { why = "no edge between two surfaces"; return false; }
  for (const auto& kv : kissAt) { const KissAt& k = kv.second; const int id = firstAt[(size_t)kv.first]; if (id < 0) continue;
    std::array<int, 3> key{surfNo.at(k.A), surfNo.at(k.B), surfNo.at(k.C)}; std::sort(key.begin(), key.end());
    if (spec.kiss.count(key)) { why = "three surfaces whose curves touch in two vertices (not yet)"; return false; }
    spec.kiss[key] = id; spec.points[id] = k.X; }
  // ---- the surfaces whose curves meet without crossing in a corner of a face touch each other (an auxiliary plane and
  // an auxiliary cylinder, or one of them and a surface of the solid): along a line, when they are a plane and a
  // cylinder or two cylinders - said here with its line and a plane through it across both, for ttProve; with that the
  // two edges are known not to cross elsewhere (tb.hpp, touchApart). Of other kinds nothing is said: tbCheck then refuses.
  // (2026-12-09) allTouches: and every plane and cylinder, and every two cylinders, whose curves bound ONE face and that
  // touch EXACTLY (rational numbers: the axis in the plane's direction and at the radius from it; parallel axes at the
  // sum or the difference of the radii) - a hole of the width of a slot, in line with it: the circle of the hole in the
  // top plane touches the line of the slot's wall there, away from both edges. The search for the points where two
  // edges of a face could cross finds that point and cannot prove it; with the two surfaces said to touch (and proved
  // to, by ttProve) the edges are told apart by the auxiliary plane instead (tb.hpp, touchApart). Asked for by
  // ttSolidOfBrep only after the solid was refused for such a point: what was read without it is read as before.
  // (Until 2026-12-09 lengths were rounded to within 1e-9 of the unit: that moved such surfaces apart by a rounding,
  //  and the solid was read with two curves that all but touch. Now the numbers are the file's, and they touch.)
  if (allTouches) { std::map<int, std::set<int>> othersOf;
    for (const TbSpecEdge& se : spec.edges) { const int s0 = spec.faces[(size_t)se.f0].first; if (se.aux >= 0) { othersOf[se.f0].insert(se.aux); continue; } const int s1 = spec.faces[(size_t)se.f1].first; othersOf[se.f0].insert(s1); othersOf[se.f1].insert(s0); }
    for (const auto& kv : othersOf) for (int a : kv.second) for (int b : kv.second) { if (!(a < b) || joints.count({a, b}) || spec.touch.count({a, b})) continue;
      const TtForm *fa = &out.forms[(size_t)a], *fb = &out.forms[(size_t)b]; if (fa->kind > fb->kind) std::swap(fa, fb); bool exact = false;
      if (fa->kind == 0 && fb->kind == 1) { const V3 n = fa->pl.n, ax = fb->cy.a; const Q h = dot(n, fb->cy.c) - fa->pl.d; exact = dot(n, n) == Q(1) && dot(ax, ax) == Q(1) && dot(n, ax).sign() == 0 && h * h == fb->cy.r2; }
      else if (fa->kind == 1 && fb->kind == 1) { const V3 ax = fa->cy.a; if (dot(ax, ax) == Q(1) && isZero(cross(ax, fb->cy.a))) { const V3 w0 = fb->cy.c - fa->cy.c, w = w0 - ax * dot(w0, ax); const Q ww = dot(w, w), sq = ww - fa->cy.r2 - fb->cy.r2; Q len; exact = ww.sign() != 0 && sq * sq == Q(4) * fa->cy.r2 * fb->cy.r2 && rationalSqrt(ww, len); } }
      if (exact) joints.insert({a, b}); } }
  for (const auto& jt : joints) {
    if (spec.touch.count(jt)) continue;
    const TtForm *fa = &out.forms[(size_t)jt.first], *fb = &out.forms[(size_t)jt.second]; int a = jt.first, b = jt.second; if (fa->kind > fb->kind) { std::swap(fa, fb); std::swap(a, b); }
    TtSeam sm; sm.sa = a; sm.sb = b; V3 m; Q md;
    if (fa->kind == 0 && fb->kind == 1) {  // the line of the plane under the axis; the plane through it and the axis
      const V3 n = fa->pl.n, ax = fb->cy.a; if (dot(n, n) != Q(1) || dot(ax, ax) != Q(1) || dot(n, ax).sign() != 0) continue;
      sm.c.p = fb->cy.c - n * (dot(n, fb->cy.c) - fa->pl.d); sm.c.d = ax * lineLen; m = cross(ax, n); md = dot(m, fb->cy.c);
    } else if (fa->kind == 1 && fb->kind == 1) {  // parallel axes: the line between them (or beyond both), in the plane of the two axes
      const V3 ax = fa->cy.a; if (dot(ax, ax) != Q(1) || !isZero(cross(ax, fb->cy.a))) continue;
      const V3 w0 = fb->cy.c - fa->cy.c, w = w0 - ax * dot(w0, ax); const Q ww = dot(w, w); Q len; if (ww.sign() == 0 || !rationalSqrt(ww, len)) continue;
      const Q lam = (Q(1) + (fa->cy.r2 - fb->cy.r2) / ww) / Q(2); sm.c.p = fa->cy.c + w * lam; sm.c.d = ax * lineLen; m = cross(ax, w * (Q(1) / len)); md = dot(m, fa->cy.c);
    } else continue;
    { int k = 0; while (m[k].sign() == 0) ++k; if (m[k].sign() < 0) { m = m * Q(-1); md = Q(0) - md; } }
    const std::array<Q, 4> key{m[0], m[1], m[2], md}; const auto it = planeNoOf.find(key);
    if (it != planeNoOf.end()) sm.aux = it->second; else { TtForm f; const BezierPatch P = ttPlane(m, md, planeCentre, planeReach, salt0 + (int)spec.surfaces.size(), f); sm.aux = push({P}, f, -1); planeNoOf[key] = sm.aux; }
    D3 at{{0, 0, 0}}; bool got = false;  // (a vertex where the two meet: whether their normals agree there)
    for (const auto& kv : vertNo) { const auto& t = kv.first.second; if (std::count(t.begin(), t.end(), a) + std::count(t.begin(), t.end(), b) >= 1 && footOn(SD[(size_t)a], in.verts[(size_t)kv.first.first]).dist < tol && footOn(SD[(size_t)b], in.verts[(size_t)kv.first.first]).dist < tol) { at = in.verts[(size_t)kv.first.first]; got = true; break; } }
    if (!got && allTouches) { at = dOf(sm.c.p); got = true; }  // (no vertex on both: a point of their line - the normal of a plane, of a cylinder along its axis, is the same all along it)
    if (!got) continue;
    TbTouch tc; tc.aux = sm.aux; tc.nn = dotD(footOn(SD[(size_t)a], at).N, footOn(SD[(size_t)b], at).N) > 0 ? 1 : -1; tc.only = true;
    spec.touch[jt] = tc; out.seams.push_back(sm);
  }
  return true;
}

// Solid `in` as a B-rep of trimmed faces with tangent edges, proved (ttBuild). false with the reason when it is not read.
namespace stt_detail {
inline bool solidOfBrepWith(const LooseBrep& in, double tol, TbSolid& out, std::string& why, const SsiOptions& opt, bool allTouches, bool oldRounding = false) {
  // (the patches of the curved surfaces and of the planes are laid in frames of no special kind; when a vertex or a
  // curve still falls on a side of a patch, other frames are taken: twice. And when a face goes on beyond the patches
  // of its surface - the face of a cone that reaches the tip, where it has no edge - once more with the cones made as
  // far as their tips: layout 1.)
  // (2026-12-12: a file with a CUSP edge - two faces that touch along an edge on ONE side of its auxiliary surface, the
  //  outsides against each other: a groove or a blade of angle zero - is read like any other tangent edge; until then
  //  TbNoCusp stood here. Nothing of the reading asks on which sides the two faces lie: the surfaces are put to touch
  //  by what they are, each half gets its side from its own face's loop, ttProve proves the curve, its ends and whether
  //  the normals agree, and twinCheck decides smooth / cusp / no boundary from the signs. docs/DESIGN.md, "尖りの辺".)
  const TbOldOrder oldOrder;  // (what is tried next is decided by the words of a refusal, here and in ttSolidOfBrep: the words of the old order of tbBuild - tb.hpp, tbShortcutOrder)
  for (int layout = 0; layout < 2; ++layout) {
    bool tip = false;
    for (int round = 0; round < 3 && !tip; ++round) {
      TtSpec spec;
      try { if (!ttSpecOfBrep(in, tol, spec, why, 11 * round, layout, allTouches, oldRounding)) return false; TbFromFile fromFile; out = ttBuild(spec, opt); return true; }
      catch (const BoolError& e) { if (std::string(e.stage) == "internal") throw; why = e.what(); bool again = false; for (const char* w : {"on an edge of a patch", "a side of a patch", "a seam of", "a corner of a patch"}) if (why.find(w) != std::string::npos) again = true;
        if (!again) { if (layout == 0 && why.find("a face reaches beyond the border of its surface") != std::string::npos) tip = true; else return false; } }
    }
    if (!tip) return false;
  }
  return false;
}
}  // namespace stt_detail
namespace stt_detail { inline bool solidOfBrepStrict(const LooseBrep& in, double tol, TbSolid& out, std::string& why, const SsiOptions& opt); }
namespace stt_detail { inline bool solidOfBrepAsWritten(const LooseBrep& in, double tol, TbSolid& out, std::string& why, const SsiOptions& opt); }
namespace stt_detail { inline bool solidOfBrepJoined(const LooseBrep& in, double tol, TbSolid& out, std::string& why, const SsiOptions& opt); }
inline bool ttSolidOfBrep(const LooseBrep& in, double tol, TbSolid& out, std::string& why, const SsiOptions& opt = SsiOptions()) {
  steptb_detail::coneCornerSeen() = false; stt_detail::railSeen() = false; stt_detail::touchCornerSeen() = false;
  if (stt_detail::solidOfBrepJoined(in, tol, out, why, opt)) return true;
  // (2026-12-18, the reading just made refused the solid, and saw a corner of a face between two edges whose other
  //  surfaces touch there along a tangent edge, with a determinant of the normals not under 1e-6: the same reading
  //  once more, with such corners read as corners where the edges meet without crossing - touchCornerPass. A solid
  //  read before is never read this way; the first reason stays.)
  auto touchAgain = [&]() -> bool {
    if (!stt_detail::touchCornerSeen() || ttNoTouchCorners() || stt_detail::touchCornerPass()) return false;
    struct Touch { Touch() { stt_detail::touchCornerPass() = true; } ~Touch() { stt_detail::touchCornerPass() = false; stt_detail::touchCornerSeen() = false; } } touch;
    std::string why2; TbSolid second; if (stt_detail::solidOfBrepJoined(in, tol, second, why2, opt)) { out = std::move(second); why.clear(); return true; }
    if (std::getenv("GEONEL_TBDBG")) std::printf("dbg: with the corners between two edges whose other surfaces touch there read so: %s%c", why2.c_str(), 10);
    return false; };
  if (touchAgain()) return true;
  // (2026-12-16, refused, and a tangent edge along a border of a free-form surface that is a curve of a plane - no
  //  line, no circle - was seen: once more, with such borders read as rails (railPass). A solid read at the first
  //  reading is never read this way; the first reason stays.)
  if (stt_detail::railSeen() && !ttNoRails() && !stt_detail::railPass() && !steptb_detail::coneCornerPass()) {
    struct Rails { Rails() { stt_detail::railPass() = true; stt_detail::touchCornerSeen() = false; } ~Rails() { stt_detail::railPass() = false; } } rails;
    std::string why2; TbSolid second; if (stt_detail::solidOfBrepJoined(in, tol, second, why2, opt)) { out = std::move(second); why.clear(); return true; }
    if (std::getenv("GEONEL_TBDBG")) std::printf("dbg: with the borders of free-form surfaces in planes read as rails: %s%c", why2.c_str(), 10);
    if (touchAgain()) return true;
  }
  // (2026-12-16, refused, and the solid has a vertex of one cone and three or more planes: once more, with a rational
  //  point of the cone given to every such vertex and the planes put through the points - ttSpecOfBrep, coneCornerPass.
  //  A solid read at the first reading is never read this way; the first reason stays.)
  if (!steptb_detail::coneCornerSeen() || steptb_detail::tbNoConeCorners() || steptb_detail::coneCornerPass()) return false;
  struct Pass { Pass() { steptb_detail::coneCornerPass() = true; stt_detail::touchCornerSeen() = false; } ~Pass() { steptb_detail::coneCornerPass() = false; } } pass;
  std::string why2; TbSolid second; if (stt_detail::solidOfBrepJoined(in, tol, second, why2, opt)) { out = std::move(second); why.clear(); return true; }
  if (std::getenv("GEONEL_TBDBG")) std::printf("dbg: with points of the cones given to the vertices of a cone and planes: %s%c", why2.c_str(), 10);
  return touchAgain();
}
inline bool stt_detail::solidOfBrepJoined(const LooseBrep& in, double tol, TbSolid& out, std::string& why, const SsiOptions& opt) {
  if (stt_detail::solidOfBrepAsWritten(in, tol, out, why, opt)) return true;
  // (2026-12-10, refused for a tangent edge on a free-form surface: once more, with the B-spline surfaces that share a
  //  whole border and touch along it made one surface each - step_tb_tangent_join.hpp, ttJoinFree: the tangent edges
  //  between them are then no edges. A solid read at the first reading is never read this way; where nothing can be
  //  joined nothing is tried; the first reason stays, the second is put after it.)
  if (why.find("free-form surface") == std::string::npos || ttKeepFreeFormApart()) return false;
  LooseBrep one; const int joints = ttJoinFree(in, tol, one); if (joints == 0) return false;
  std::string why2; if (stt_detail::solidOfBrepAsWritten(one, tol, out, why2, opt)) return true;
  why += " / with the B-spline surfaces that share a border made one surface (" + std::to_string(joints) + (joints == 1 ? " joint): " : " joints): ") + why2; return false;
}
inline bool stt_detail::solidOfBrepAsWritten(const LooseBrep& in, double tol, TbSolid& out, std::string& why, const SsiOptions& opt) {
  if (stt_detail::solidOfBrepStrict(in, tol, out, why, opt)) return true;
  // (refused for points of an edge that are not near enough to its surfaces or to the exact curve: once more, with the
  //  points of the edges the file gives as splines taken as hints within 16 tolerances - wideHints(). A solid read at
  //  the first reading is never read this way; the first reason stays, the second is put after it.)
  if (why.find("a point of an edge is not on the surfaces of its two faces") == std::string::npos && why.find("no branch of the intersection of its two surfaces lies along its points") == std::string::npos) return false;
  struct Wide { Wide() { stt_detail::wideHints() = true; } ~Wide() { stt_detail::wideHints() = false; } } wide;
  std::string why2; if (stt_detail::solidOfBrepStrict(in, tol, out, why2, opt)) return true;
  why += " / with the points of spline edges as hints within 16 tolerances: " + why2; return false;
}
inline bool stt_detail::solidOfBrepStrict(const LooseBrep& in, double tol, TbSolid& out, std::string& why, const SsiOptions& opt) {
  if (stt_detail::solidOfBrepWith(in, tol, out, why, opt, false)) return true;
  // (refused for a point in which two curves of three surfaces touch - or, among the points where two edges of a face
  //  could cross, for two surfaces that touch or all but touch along their curve: once more, with every plane and cylinder whose
  //  curves bound one face and that touch exactly said to touch - ttSpecOfBrep, allTouches. The first reason stays.)
  if (why.find("two of the three curves touch") == std::string::npos && !(why.find("the points where two edges of a face could cross") != std::string::npos && why.find("touch") != std::string::npos)) return false;
  std::string why2; if (stt_detail::solidOfBrepWith(in, tol, out, why2, opt, true)) return true;
  if (std::getenv("GEONEL_TBDBG")) std::printf("dbg: with the surfaces that touch exactly said to touch: %s%c", why2.c_str(), 10);
  // (and refused again: a last time with the numbers rounded as until 2026-12-08 - within 1e-9 of the unit, which moves
  //  two surfaces that all but touch apart. A solid read so is proved like any other, but its planes and cylinders are
  //  NOT the rational numbers the first way (step_tb.hpp) would read from the same file. Measured on the real parts,
  //  2026-12-09: one solid - of 303 faces, in three files - is read only so.)
  std::string why3; return stt_detail::solidOfBrepWith(in, tol, out, why3, opt, false, true);
}

// Whether solid `in` has a vertex in which the circle of a cylinder or a cone in a plane across its axis touches the
// line of a plane along the axis (the file's surfaces, in doubles: a hint only). tbSolidOfBrep does not read such a
// solid (the three surfaces are not in general position there; no tangent EDGE says so): ttSolidOfBrep is for it too
// (TbSpec::kiss, proved by ttProve) - whoever reads a solid tries it when this says true.
inline bool ttKissInBrep(const LooseBrep& in, double tol) {
  using namespace stt_detail; std::map<int, std::set<int>> at;
  for (const LooseBFace& f : in.faces) { if (f.surf < 0 || f.surf >= (int)in.surfs.size()) return false; for (const auto& l : f.loops) for (const LooseUse& u : l) { if (u.edge < 0 || u.edge >= (int)in.edges.size()) return false; for (int v : {in.edges[(size_t)u.edge].v0, in.edges[(size_t)u.edge].v1}) if (v >= 0 && v < (int)in.verts.size()) at[v].insert(f.surf); } }
  for (const auto& kv : at) for (int B : kv.second) { const LooseSurface& sb = in.surfs[(size_t)B]; if (sb.kind != 1 && sb.kind != 3) continue; const D3 a = unitD(arr(sb.a));
    for (int A : kv.second) { const LooseSurface& sa = in.surfs[(size_t)A]; if (sa.kind != 0 || lenD(crossD(unitD(arr(sa.a)), a)) > 1e-7) continue;
      const double tau = dotD(arr(sa.o) - arr(sb.o), a), rho = sb.kind == 1 ? sb.r : sb.r + tau * std::tan(sb.ang); const D3 c0 = arr(sb.o) + a * tau; if (!(rho > tol)) continue;
      for (int C : kv.second) { const LooseSurface& sc = in.surfs[(size_t)C]; if (sc.kind != 0 || C == A) continue; const D3 nC = unitD(arr(sc.a)); if (std::fabs(dotD(nC, a)) > 1e-6) continue;
        const double dist = dotD(nC, c0 - arr(sc.o)); if (std::fabs(std::fabs(dist) - rho) <= tol && lenD(in.verts[(size_t)kv.first] - (c0 - nC * dist)) <= tol) return true; } } }
  return false;
}

}  // namespace geonel::exact
