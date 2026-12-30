// step_tb_tangent_free.hpp — a free-form surface of a STEP file (a B-spline surface) that touches a plane, a cylinder,
// a sphere, a cone or a torus along one of its BORDERS, put so that it does so exactly (for tb_tangent.hpp's proof of
// a tangent edge on a surface without an equation). docs/DESIGN.md, "自由曲面の端が解析曲面に接する辺".
//
// What is read: the border is a straight line or a circle (an arc) that can lie on the other surface with rational
// numbers - any line or circle of a plane, a ruling or a circle round the axis of a cylinder or a cone, a circle of a
// sphere, a circle round the axis of a torus or a circle of its tube. The control points of the file are doubles; the
// surface is put - the only place of a tolerance, as in step_tb_tangent.hpp:
//   1. the border row of control points onto the exact curve c: a line - every point to its foot on c; a circle - the
//      row must be a chain of rational quadratic Bezier arcs (or cubic ones that are such arcs with their degree
//      raised): its joints become points (a, b) of the half angle with rational a, b, and every arc the one between
//      its joints (exactly on the circle, weights and all: the quadratic form in (a, b));
//   2. the row next to it so that the surface touches: g(v) . (N1(v) W0(v) - N0(v) W1(v)) = 0 for all v (g: the gradient
//      of the other surface's equation at the border point; N, W: the homogeneous rows) - linear equations with rational
//      coefficients in the homogeneous control points of that row, taken at enough parameters of every knot span; the
//      row becomes the nearest one to the file's that satisfies them (x0 - A^T y with (A A^T) y = A x0: rational numbers);
//   3. the surface must not have moved by more than the tolerance (sampled points of the B-spline surface before and
//      after) - else the solid is refused;
//   4. the patches are CONTINUED beyond every border of the surface (the same patch over [-del, 1], or [-del, 1 + del] when it reaches both borders: exact),
//      so that the border runs inside its patches as the line u = isoAt (or v = isoAt): there the auxiliary surface
//      crosses the surface transversally, and tb.hpp's edges of faces that end at a border are curves inside patches.
// Nothing here is trusted: ttProve checks the identities on the patches made here, or refuses.
// Borders that are ELLIPSES (2026-12-08, the rails of a rolling-ball fillet between a cylinder and a slanted plane: on
// the cylinder the section by a plane, on the plane an ellipse - in the files mostly polynomial splines that follow the
// ellipse within a hundredth of the tolerance), and circles whose rows are no chains of Bezier arcs: the knots along the
// border are first raised to full multiplicity (the same surface, exactly: a chain of Bezier patches), then every span
// of the border row becomes the arc of the ellipse between its two joints, with the parameter that passes the middle
// of the file's span at its middle (the scale of the joints' homogeneous half-angle points: the one freedom a conic
// arc has), and the row next to it is solved span by span (the joints first, each by its own condition). The weights
// of the border row are then other ones than the file's (an arc of a conic has its own); every other row's homogeneous
// control points are multiplied by the same numbers, control point by control point along the border: in the main that
// is the same surface with another parameter along the border (the factors g^k of a span: t -> g t / (1 - t + g t)),
// and what is left of it moves the surface a little - measured: how far sampled points of the new surface are from
// the file's surface (from its point at the parameter that change of parameter gives, then a few steps toward the
// nearest point - a point may slide along the surface, the border row having an arc's own parameter).
// Not read (refused with the reason): borders that are other curves (a spline on a cylinder that is no section by a
// plane: a polynomial curve does not lie on a cylinder at all - the file's surface only comes near), tangent edges
// inside a free-form surface, tangent edges between two free-form surfaces.
#pragma once
#include "step_tb.hpp"
#include "tb_tangent.hpp"

namespace geonel::exact {
namespace sttf_detail {
using namespace steptrim_detail;
using tb_detail::PatchD;

inline Q absQ(const Q& x) { return x.sign() < 0 ? Q(0) - x : x; }
// Linear equations in rational numbers, taken in the order given; one that contradicts those before is not taken.
// (As stt_detail::Lin, but the unknown an equation is solved for is the one with the largest coefficient left.)
struct LinP {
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
    for (auto it = r.c.begin(); it != r.c.end();) { if (it->second.sign() == 0) it = r.c.erase(it); else ++it; }
    if (r.c.empty()) return r.rhs.sign() == 0;
    int v = r.c.begin()->first; Q best = absQ(r.c.begin()->second); for (const auto& kv : r.c) if (best < absQ(kv.second)) { best = absQ(kv.second); v = kv.first; }
    const Q f = Q(1) / r.c[v]; for (auto& kv : r.c) kv.second = kv.second * f; r.rhs = r.rhs * f;
    // (the rows before must not hold v: put this row into them)
    for (Row& p : rows) { const auto it = p.c.find(v); if (it == p.c.end()) continue; const Q g = it->second; p.c.erase(it); for (const auto& kv : r.c) if (kv.first != v) { Q& x = p.c[kv.first]; x = x - g * kv.second; if (x.sign() == 0) p.c.erase(kv.first); } p.rhs = p.rhs - g * r.rhs; }
    rowOf[v] = (int)rows.size(); pv.push_back(v); rows.push_back(std::move(r)); return true;
  }
  // (every row holds its own unknown and unknowns no row is solved for: with the soft equations last, those are all taken)
  bool solve(std::vector<Q>& x) const {
    if ((int)rows.size() != n) return false; x.assign((size_t)n, Q(0));
    for (size_t k = rows.size(); k-- > 0;) if (rows[k].c.size() == 1) x[(size_t)pv[k]] = rows[k].rhs;
    for (size_t k = 0; k < rows.size(); ++k) if (rows[k].c.size() != 1) { Q v = rows[k].rhs; for (const auto& kv : rows[k].c) if (kv.first != pv[k]) { if (rows[(size_t)rowOf.at(kv.first)].c.size() != 1) return false; v = v - kv.second * x[(size_t)kv.first]; } x[(size_t)pv[k]] = v; }
    return true;
  }
};
// the B-spline functions of degree p that are not zero at t (knots k, n control points): N[0..p], of the control points span - p ... span
inline void basisQ(const std::vector<Q>& k, int p, int n, const Q& t, int& span, std::vector<Q>& N) {
  span = p; while (span < n - 1 && !(t < k[(size_t)span + 1])) ++span;
  N.assign((size_t)p + 1, Q(0)); std::vector<Q> left((size_t)p + 1), right((size_t)p + 1); N[0] = Q(1);
  for (int j = 1; j <= p; ++j) { left[(size_t)j] = t - k[(size_t)(span + 1 - j)]; right[(size_t)j] = k[(size_t)(span + j)] - t; Q saved(0);
    for (int r = 0; r < j; ++r) { const Q den = right[(size_t)r + 1] + left[(size_t)(j - r)]; const Q tmp = den.sign() != 0 ? N[(size_t)r] / den : Q(0); N[(size_t)r] = saved + right[(size_t)r + 1] * tmp; saved = left[(size_t)(j - r)] * tmp; }
    N[(size_t)j] = saved; }
}
// the same polynomial patch over [a, b] of u (dir 0) or of v (dir 1) instead of [0, 1] (the blossom: exact; a < 0 or b > 1 continues the patch)
inline BezierPatch reparam(const BezierPatch& B, int dir, const Q& a, const Q& b) {
  BezierPatch R = B; const int n = dir == 0 ? B.du : B.dv, m = dir == 0 ? B.dv : B.du;
  for (int l = 0; l <= m; ++l) {
    std::vector<H4> c((size_t)n + 1); for (int k = 0; k <= n; ++k) c[(size_t)k] = dir == 0 ? B.at(k, l) : B.at(l, k);
    for (int k = 0; k <= n; ++k) {
      std::vector<H4> r = c;
      for (int s = 0; s < n; ++s) { const Q& t = s < n - k ? a : b; for (size_t i = 0; i + 1 < r.size(); ++i) for (int x = 0; x < 4; ++x) r[i][x] = r[i][x] * (Q(1) - t) + r[i + 1][x] * t; r.pop_back(); }
      (dir == 0 ? R.h[(size_t)k * (size_t)(B.dv + 1) + (size_t)l] : R.h[(size_t)l * (size_t)(B.dv + 1) + (size_t)k]) = r[0];
    }
  }
  return R;
}
// Continue the patches of one surface beyond every border of it (a side without a partner that is not a point) by del.
inline bool continueBorders(std::vector<BezierPatch>& P, const Q& del, std::string& why) {
  const std::vector<std::array<tb_detail::SideMate, 4>> mates = tb_detail::seamsOf(P);
  for (size_t p = 0; p < P.size(); ++p) for (int dir = 0; dir < 2; ++dir) {  // one change of the parameter per direction: both ends at once
    const int sLo = dir == 0 ? 3 : 0, sHi = dir == 0 ? 1 : 2;
    const bool lo = mates[p][(size_t)sLo].patch < 0 && !mates[p][(size_t)sLo].point, hi = mates[p][(size_t)sHi].patch < 0 && !mates[p][(size_t)sHi].point;
    if (lo || hi) P[p] = reparam(P[p], dir, lo ? Q(0) - del : Q(0), hi ? Q(1) + del : Q(1));
  }
  for (const BezierPatch& b : P) for (const H4& h : b.h) if (h[3].sign() <= 0) { why = "a free-form surface cannot be continued beyond its border (a weight that is not positive)"; return false; }
  return true;
}
inline Q continuedBy() { return Q(BigInt(3), BigInt(16)); }
// where the border `side` of the surface runs in its continued patches: u = at (iso 0) or v = at (iso 1)
inline void isoOfSide(const std::vector<BezierPatch>& P, int side, int& iso, Q& at) {
  const Q del = continuedBy(); iso = (side == 1 || side == 3) ? 0 : 1; const bool low = side == 3 || side == 0;
  const std::vector<std::array<tb_detail::SideMate, 4>> mates = tb_detail::seamsOf(P); bool both = false;  // a patch that reaches both borders: continued at both ends
  for (size_t p = 0; p < P.size(); ++p) { const auto& a = mates[p][(size_t)side]; const auto& b = mates[p][(size_t)((side + 2) % 4)]; if (a.patch < 0 && !a.point && b.patch < 0 && !b.point) both = true; }
  const Q len = both ? Q(1) + del + del : Q(1) + del; at = low ? del / len : (both ? Q(1) + del : Q(1)) / len;
}

// A border of the surface (side as nsolid_detail::side numbers the sides of a patch: 0 v first, 1 u last, 2 v last,
// 3 u first) that is to lie on the curve c and along which the surface is to touch the surface with the equation `form`.
struct FreeRow { int side = 0; TtCurve c; TtForm form; int other = -1; bool rail = false; };  // rail (2026-12-16): no curve c - the border is put into the PLANE `form` as it is, and is the curve itself (step_tb_tangent.hpp, freeChain)

// The patches of the free-form surface si of the file as stt_detail::freePatches makes them (the same numbers), with
// the borders `rows` put so that the surface touches there (see the head of this file), continued beyond its borders.
// (split: every span along a border that is a circle or an ellipse is cut into 2^split spans first; movedTooFar: refused because the surface would move too far)
inline bool freePatchesTouchingAt(const LooseBrep& in, int si, const std::vector<std::vector<D3>>& pts, double tol, const std::vector<FreeRow>& rows, std::vector<BezierPatch>& P, std::string& why, int split, bool& movedTooFar, bool& chained, double unit = 0) {  // unit: the unit of length of the reading (0: none) - the control points are rounded in it, as step_tb.hpp rounds them
  movedTooFar = false; chained = false;
  const LooseSurface& ls = in.surfs[(size_t)si]; if (!ls.nurbs) { why = "a surface of the file's own kind (not yet)"; return false; }
  const step_detail::Nurbs& nb = *ls.nurbs; int nu = nb.nu, nv = nb.nv;  // (nu, nv, ku, kv: of the surface as it is worked on - knots may be put in below)
  int du = nb.du, dv = nb.dv;  // (the degrees: the one across two borders that touch may be raised below)
  if ((int)nb.xyz.size() != nu * nv) { why = "a B-spline surface without its points"; return false; }
  std::vector<Q> ku, kv, w; std::vector<V3> cp; bool rational = false;
  for (double x : nb.ku) ku.push_back(Q::fromDouble(x)); for (double x : nb.kv) kv.push_back(Q::fromDouble(x));
  { const Q uq = Q::fromDouble(unit > 0 ? unit : 1.0); auto sl = [&](double x) { return unit > 0 ? step_detail::snapQ(x / unit) * uq : step_detail::snapQ(x); };
    for (const auto& x : nb.xyz) cp.push_back(V3(sl(x[0]), sl(x[1]), sl(x[2]))); }
  for (double x : nb.w) { w.push_back(step_detail::snapQ(x)); if (x != 1) rational = true; }
  if (w.size() != cp.size()) { w.assign(cp.size(), Q(1)); rational = false; }
  auto at = [&](int i, int j) -> size_t { return (size_t)i * (size_t)nv + (size_t)j; };
  auto nearPt = [&](size_t a, size_t b) { double d = 0; for (int k = 0; k < 3; ++k) d = std::max(d, std::fabs((cp[a][k] - cp[b][k]).toDouble())); return d <= 0.01 * tol && std::fabs((w[a] - w[b]).toDouble()) <= 1e-9 * std::fabs(w[a].toDouble()); };
  if (ls.type == "SURFACE_OF_LINEAR_EXTRUSION" && dv == 1 && nv == 2) {
    const V3 d = cp[at(0, 1)] - cp[at(0, 0)]; const double dd = dot(d, d).toDouble(); double t0 = 1e300, t1 = -1e300;
    const D3 dD{{d[0].toDouble(), d[1].toDouble(), d[2].toDouble()}}, aD{{cp[0][0].toDouble(), cp[0][1].toDouble(), cp[0][2].toDouble()}};
    for (size_t g = 0; g < in.faces.size(); ++g) if (in.faces[g].surf == si) for (const auto& l : in.faces[g].loops) for (const LooseUse& u : l) for (const D3& x : pts[(size_t)u.edge]) { const double t = dotD(x - aD, dD) / dd; t0 = std::min(t0, t); t1 = std::max(t1, t); }
    if (t0 <= t1) {
      const double pad = 0.25 * (t1 - t0) + 1e-3; const Q q0 = Q::fromDouble(std::floor((t0 - pad) * 64) / 64), q1 = Q::fromDouble(std::ceil((t1 + pad) * 64) / 64);
      for (int i = 0; i < nu; ++i) { const V3 a = cp[at(i, 0)], r = cp[at(i, 1)] - a; cp[at(i, 0)] = a + r * q0; cp[at(i, 1)] = a + r * q1; }
    }
  }
  bool closedU = true, closedV = true;
  { for (int j = 0; j < nv; ++j) if (!nearPt(at(0, j), at(nu - 1, j))) closedU = false; for (int i = 0; i < nu; ++i) if (!nearPt(at(i, 0), at(i, nv - 1))) closedV = false;
    if (closedU) for (int j = 0; j < nv; ++j) { cp[at(nu - 1, j)] = cp[at(0, j)]; w[at(nu - 1, j)] = w[at(0, j)]; }
    if (closedV) for (int i = 0; i < nu; ++i) { cp[at(i, nv - 1)] = cp[at(i, 0)]; w[at(i, nv - 1)] = w[at(i, 0)]; }
    for (int i : {0, nu - 1}) { bool pole = true; for (int j = 1; j < nv; ++j) if (!nearPt(at(i, 0), at(i, j))) pole = false; if (pole) for (int j = 1; j < nv; ++j) cp[at(i, j)] = cp[at(i, 0)]; }
    for (int j : {0, nv - 1}) { bool pole = true; for (int i = 1; i < nu; ++i) if (!nearPt(at(0, j), at(i, j))) pole = false; if (pole) for (int i = 1; i < nu; ++i) cp[at(i, j)] = cp[at(0, j)]; } }
  // ---- the borders that touch
  auto idx = [&](int side, int row, int k) -> size_t { return side == 3 ? at(row, k) : side == 1 ? at(nu - 1 - row, k) : side == 0 ? at(k, row) : at(k, nv - 1 - row); };
  struct Geo { bool alongV; int n, m, p; const std::vector<Q>* K; bool closed; };
  auto geo = [&](int side) { Geo g; g.alongV = side == 3 || side == 1; g.n = g.alongV ? nv : nu; g.m = g.alongV ? nu : nv; g.p = g.alongV ? dv : du; g.K = g.alongV ? &kv : &ku; g.closed = g.alongV ? closedV : closedU; return g; };
  // is the row along a border a chain of Bezier arcs of degree 2 or 3 (every inner knot of full multiplicity)?
  auto arcsChain = [&](const Geo& G) { const int p = G.p; const std::vector<Q>& K = *G.K; if ((p != 2 && p != 3) || (G.n - 1) % p != 0) return false; const int M = (G.n - 1) / p;
    for (int m = 1; m < M; ++m) for (int j = 0; j < p; ++j) if (K[(size_t)(p + 1 + (m - 1) * p + j)] != K[(size_t)(p + 1 + (m - 1) * p)] || (j == 0 && m > 1 && K[(size_t)(p + 1 + (m - 1) * p)] == K[(size_t)(p + (m - 1) * p)])) return false;
    return true; };
  // A border that is an ellipse, or a circle whose row is no chain of Bezier arcs: the knots along it are raised to full
  // multiplicity (Boehm's knot insertion in homogeneous coordinates: the same surface, exactly), and its row and the
  // row next to it are made span by span (chainDir[0]: along u, [1]: along v). Borders read before go the way of before.
  bool chainDir[2] = {false, false};
  for (const FreeRow& fr : rows) if (fr.c.circle) { const Geo G = geo(fr.side); const bool round = dot(fr.c.d, fr.c.e).sign() == 0 && dot(fr.c.d, fr.c.d) == dot(fr.c.e, fr.c.e); if (!round || !arcsChain(G)) chainDir[G.alongV ? 1 : 0] = true; }
  for (int dir = 0; dir < 2; ++dir) if (chainDir[dir]) {
    const bool alongV = dir == 1; const int p = alongV ? dv : du; std::vector<Q>& K = alongV ? kv : ku; int n = alongV ? nv : nu; const int mo = alongV ? nu : nv;
    if (p < 2) { why = "a free-form surface that touches along a border that is a circle or an ellipse, of degree 1 along it"; return false; }
    if ((int)K.size() != n + p + 1 || K[0] != K[(size_t)p] || K[(size_t)n] != K[(size_t)(n + p)]) { why = "a free-form surface that touches along a border that is a circle or an ellipse: its knots do not hold the ends (not yet)"; return false; }
    std::vector<std::vector<H4>> L((size_t)mo); for (int i = 0; i < mo; ++i) for (int j = 0; j < n; ++j) { const size_t a = alongV ? at(i, j) : at(j, i); L[(size_t)i].push_back(toH(cp[a], w[a])); }
    // (the spans cut: the new knots once each here, raised to full multiplicity below)
    if (split > 0) { std::vector<Q> add; for (int k = p; k < n; ++k) if (K[(size_t)k] < K[(size_t)k + 1]) for (int a = 1; a < (1 << split); ++a) add.push_back(K[(size_t)k] + (K[(size_t)k + 1] - K[(size_t)k]) * Q(BigInt(a), BigInt(1 << split)));
      for (const Q& t : add) { int s = p; while (s < n - 1 && !(t < K[(size_t)s + 1])) ++s;
        for (auto& row : L) { std::vector<H4> N2((size_t)n + 1);
          for (int j = 0; j <= n; ++j) { if (j <= s - p) N2[(size_t)j] = row[(size_t)j]; else if (j > s) N2[(size_t)j] = row[(size_t)j - 1];
            else { const Q al = (t - K[(size_t)j]) / (K[(size_t)(j + p)] - K[(size_t)j]); for (int x = 0; x < 4; ++x) N2[(size_t)j][x] = row[(size_t)j][x] * al + row[(size_t)j - 1][x] * (Q(1) - al); } }
          row = std::move(N2); }
        K.insert(K.begin() + s + 1, t); ++n; } }
    for (;;) {
      int s = -1; for (int k = p + 1; k < n;) { int m = 1; while (k + m < n && K[(size_t)(k + m)] == K[(size_t)k]) ++m; if (m < p) { s = k + m - 1; break; } k += m; }
      if (s < 0) break;
      const Q t = K[(size_t)s];  // once more: K[s] <= t < K[s + 1]
      for (auto& row : L) { std::vector<H4> N2((size_t)n + 1);
        for (int j = 0; j <= n; ++j) { if (j <= s - p) N2[(size_t)j] = row[(size_t)j]; else if (j > s) N2[(size_t)j] = row[(size_t)j - 1];
          else { const Q al = (t - K[(size_t)j]) / (K[(size_t)(j + p)] - K[(size_t)j]); for (int x = 0; x < 4; ++x) N2[(size_t)j][x] = row[(size_t)j][x] * al + row[(size_t)j - 1][x] * (Q(1) - al); } }
        row = std::move(N2); }
      K.insert(K.begin() + s + 1, t); ++n;
    }
    std::vector<V3> c2((size_t)(alongV ? nu * n : n * nv)); std::vector<Q> w2(c2.size());
    for (int i = 0; i < mo; ++i) for (int j = 0; j < n; ++j) { const size_t a = alongV ? (size_t)i * (size_t)n + (size_t)j : (size_t)j * (size_t)nv + (size_t)i; const H4& h = L[(size_t)i][(size_t)j]; if (h[3].sign() <= 0) { why = "a B-spline surface with a weight that is not positive"; return false; } c2[a] = fromH(h); w2[a] = h[3]; }
    cp = std::move(c2); w = std::move(w2); (alongV ? nv : nu) = n;
  }
  // A surface of three rows between two such borders (the rounding between two surfaces, degree 2 across): its middle
  // row would have to serve both borders, and no row of the degree along the borders does (the equations contradict
  // each other). The degree across is raised by one - the same surface, exactly - and each border has its own next row.
  for (int dir = 0; dir < 2; ++dir) if (chainDir[dir]) {
    const bool alongV = dir == 1; const int sF = alongV ? 3 : 0, sL = alongV ? 1 : 2; bool hasF = false, hasL = false; for (const FreeRow& fr : rows) { if (fr.side == sF) hasF = true; if (fr.side == sL) hasL = true; }
    int& dAc = alongV ? du : dv; int& nAc = alongV ? nu : nv; std::vector<Q>& KAc = alongV ? ku : kv; const int nAl = alongV ? nv : nu;
    if (!hasF || !hasL || nAc != 3 || dAc != 2 || KAc.size() != 6 || KAc[0] != KAc[2] || KAc[3] != KAc[5]) continue;
    std::vector<V3> c2((size_t)(4 * nAl)); std::vector<Q> w2(c2.size()); const Q third(BigInt(1), BigInt(3)), two3(BigInt(2), BigInt(3));
    for (int k = 0; k < nAl; ++k) { H4 h[3], q[4]; for (int j = 0; j < 3; ++j) { const size_t i = alongV ? at(j, k) : at(k, j); h[j] = toH(cp[i], w[i]); }
      q[0] = h[0]; q[3] = h[2]; for (int x = 0; x < 4; ++x) { q[1][x] = h[0][x] * third + h[1][x] * two3; q[2][x] = h[1][x] * two3 + h[2][x] * third; }
      for (int j = 0; j < 4; ++j) { const size_t i = alongV ? (size_t)j * (size_t)nAl + (size_t)k : (size_t)k * 4 + (size_t)j; c2[i] = fromH(q[j]); w2[i] = q[j][3]; } }
    cp = std::move(c2); w = std::move(w2); const Q a = KAc[0], b = KAc[5]; KAc = {a, a, a, a, b, b, b, b}; dAc = 3; nAc = 4; rational = true;
  }
  chained = chainDir[0] || chainDir[1];
  if (chainDir[0] && chainDir[1]) { why = "a free-form surface that touches along borders that are circles or ellipses, in both of its directions (not yet)"; return false; }
  const std::vector<V3> cp0 = cp; const std::vector<Q> w0 = w;
  std::map<int, std::vector<Q>> scaleOf;  // side -> for every control point along it: its new weight / its weight before
  auto endsOf = [&]() { std::vector<std::pair<V3, V3>> e; for (const FreeRow& fr : rows) { const Geo G = geo(fr.side); if (fr.c.circle && chainDir[G.alongV ? 1 : 0]) e.push_back({cp[idx(fr.side, 0, 0)], cp[idx(fr.side, 0, G.n - 1)]}); } return e; };
  for (int pass = 0; pass < 2; ++pass) {
   if (pass == 1) for (int dir = 0; dir < 2; ++dir) if (chainDir[dir]) {
     // the other rows: the same factors (between two such borders: from the one's to the other's, row by row)
     const bool alongV = dir == 1; const int n = alongV ? nv : nu, mo = alongV ? nu : nv; const int sF = alongV ? 3 : 0, sL = alongV ? 1 : 2;
     const std::vector<Q>* a = scaleOf.count(sF) ? &scaleOf.at(sF) : nullptr; const std::vector<Q>* b = scaleOf.count(sL) ? &scaleOf.at(sL) : nullptr; if (!a && !b) continue;
     for (int j = 0; j < mo; ++j) { if ((a && j == 0) || (b && j == mo - 1)) continue;
       for (int k = 0; k < n; ++k) { const Q f = a && b ? (*a)[(size_t)k] + ((*b)[(size_t)k] - (*a)[(size_t)k]) * Q(BigInt(j), BigInt(mo - 1)) : a ? (*a)[(size_t)k] : (*b)[(size_t)k]; const size_t i = alongV ? at(j, k) : at(k, j); w[i] = w[i] * f; } }
     rational = true; }
   for (const FreeRow& fr : rows) {
    if (fr.rail) continue;  // (below, after the others)
    const Geo G = geo(fr.side); if ((fr.c.circle && chainDir[G.alongV ? 1 : 0]) != (pass == 0)) continue;
    if (G.m < 2 || G.n < 2) { why = "a free-form surface that touches along a border, with one row of control points"; return false; }
    if (!fr.c.circle) { const Q dd = dot(fr.c.d, fr.c.d); for (int k = 0; k < G.n; ++k) { V3& X = cp[idx(fr.side, 0, k)]; X = fr.c.p + fr.c.d * (dot(X - fr.c.p, fr.c.d) / dd); } continue; }
    // a circle: a chain of Bezier arcs of degree 2, or of degree 3 that are arcs of degree 2 raised
    const int p = G.p; const std::vector<Q>& K = *G.K;
    if (chainDir[G.alongV ? 1 : 0]) {
      // (the new way: a circle or an ellipse p + cos d + sin e; a chain of Bezier arcs of any degree >= 2 after the knots were put in)
      if ((G.n - 1) % p != 0) { why = "a free-form surface that touches along a border that is a circle or an ellipse: its border row is no chain of Bezier arcs"; return false; }
      const int M = (G.n - 1) / p; const double PI2 = 2 * std::acos(-1.0);
      double dd = 0, ee = 0, de = 0; for (int k = 0; k < 3; ++k) { dd += fr.c.d[k].toDouble() * fr.c.d[k].toDouble(); ee += fr.c.e[k].toDouble() * fr.c.e[k].toDouble(); de += fr.c.d[k].toDouble() * fr.c.e[k].toDouble(); }
      const double det = dd * ee - de * de;
      auto angleOf = [&](const double x[3]) { double wd = 0, we = 0; for (int k = 0; k < 3; ++k) { const double wk = x[k] - fr.c.p[k].toDouble(); wd += wk * fr.c.d[k].toDouble(); we += wk * fr.c.e[k].toDouble(); } return std::atan2((dd * we - de * wd) / det, (ee * wd - de * we) / det); };
      double prev = 0; auto after = [&](double th) { while (th - prev > PI2 / 2) th -= PI2; while (th - prev < -PI2 / 2) th += PI2; prev = th; return th; };
      std::vector<double> bin((size_t)p + 1, 1.0); for (int a = 1; a <= p; ++a) bin[(size_t)a] = bin[(size_t)a - 1] * (p - a + 1) / a;
      std::vector<double> th((size_t)M + 1), tm((size_t)M), lam((size_t)M + 1);
      for (int m = 0; m <= M; ++m) { const size_t i = idx(fr.side, 0, m * p); const double x[3] = {cp[i][0].toDouble(), cp[i][1].toDouble(), cp[i][2].toDouble()};
        if (m > 0) { double hm[4] = {0, 0, 0, 0}; for (int a = 0; a <= p; ++a) { const size_t ia = idx(fr.side, 0, (m - 1) * p + a); const double bw = bin[(size_t)a] * std::ldexp(1.0, -p) * w[ia].toDouble(); for (int k = 0; k < 3; ++k) hm[k] += bw * cp[ia][k].toDouble(); hm[3] += bw; }
          const double xm[3] = {hm[0] / hm[3], hm[1] / hm[3], hm[2] / hm[3]}; tm[(size_t)m - 1] = after(angleOf(xm)); th[(size_t)m] = after(angleOf(x)); }
        else { th[0] = angleOf(x); prev = th[0]; } }
      // the scales of the joints: the arc from joint m to m + 1 passes the angle tm[m] at its middle
      lam[0] = std::sqrt(w[idx(fr.side, 0, 0)].toDouble());
      for (int m = 0; m < M; ++m) { const double s0 = std::sin(0.5 * (tm[(size_t)m] - th[(size_t)m])), s1 = std::sin(0.5 * (th[(size_t)m + 1] - tm[(size_t)m]));
        if (!(s0 * s1 > 0) || std::fabs(th[(size_t)m + 1] - th[(size_t)m]) > 0.9 * PI2 / 2) { why = "a free-form surface that touches along a border that is a circle or an ellipse: a span of its border row is no short arc that runs one way (not yet)"; return false; }
        lam[(size_t)m + 1] = lam[(size_t)m] * s0 / s1; }
      const bool round1 = isZero(cp0[idx(fr.side, 0, 0)] - cp0[idx(fr.side, 0, G.n - 1)]) && std::fabs(std::fabs(th[(size_t)M] - th[0]) - PI2) < 1e-6;  // once round: the same point again
      if (round1) { const double f = std::pow(lam[0] / lam[(size_t)M], 1.0 / M); double g = 1; for (int m = 0; m <= M; ++m) { lam[(size_t)m] *= g; g *= f; } }
      std::vector<Q> ja, jb; for (int m = 0; m <= M; ++m) { ja.push_back(Q::fromDouble(lam[(size_t)m] * std::sin(th[(size_t)m] / 2))); jb.push_back(Q::fromDouble(lam[(size_t)m] * std::cos(th[(size_t)m] / 2))); }
      if (round1) { ja.back() = Q(0) - ja[0]; jb.back() = Q(0) - jb[0]; }
      auto quad = [&](const Q& a0, const Q& b0, const Q& a1, const Q& b1) -> H4 { const Q W = a0 * a1 + b0 * b1; const V3 N = fr.c.p * W + fr.c.d * (b0 * b1 - a0 * a1) + fr.c.e * (a0 * b1 + a1 * b0); return H4{N[0], N[1], N[2], W}; };
      std::vector<Q> binQ((size_t)p + 1, Q(1)); for (int a = 1; a <= p; ++a) binQ[(size_t)a] = binQ[(size_t)a - 1] * Q(BigInt(p - a + 1), BigInt(a));
      const Q b2[3] = {Q(1), Q(2), Q(1)}; std::vector<Q> bl((size_t)std::max(p - 1, 1), Q(1)); for (int a = 1; a <= p - 2; ++a) bl[(size_t)a] = bl[(size_t)a - 1] * Q(BigInt(p - 2 - a + 1), BigInt(a));
      for (int m = 0; m < M; ++m) {
        const H4 q[3] = {quad(ja[(size_t)m], jb[(size_t)m], ja[(size_t)m], jb[(size_t)m]), quad(ja[(size_t)m], jb[(size_t)m], ja[(size_t)m + 1], jb[(size_t)m + 1]), quad(ja[(size_t)m + 1], jb[(size_t)m + 1], ja[(size_t)m + 1], jb[(size_t)m + 1])};
        for (int k = 0; k <= p; ++k) { H4 h{Q(0), Q(0), Q(0), Q(0)};  // the arc of degree 2 with its degree raised to p
          for (int j = std::max(0, k - (p - 2)); j <= std::min(2, k); ++j) { const Q f = b2[j] * bl[(size_t)(k - j)] / binQ[(size_t)k]; for (int x = 0; x < 4; ++x) h[x] = h[x] + q[j][x] * f; }
          if (h[3].sign() <= 0) { why = "a free-form surface that touches along a border that is a circle or an ellipse: too long an arc between two joints of its border row (not yet)"; return false; }
          const size_t i = idx(fr.side, 0, m * p + k); std::vector<Q>& sc = scaleOf[fr.side]; if (sc.empty()) sc.assign((size_t)G.n, Q(1)); sc[(size_t)(m * p + k)] = h[3] / w0[i]; cp[i] = fromH(h); w[i] = h[3]; }
      }
      rational = true; continue;
    }
    if ((p != 2 && p != 3) || (G.n - 1) % p != 0) { why = "a free-form surface that touches along a border that is a circle, whose border row is not a chain of rational Bezier arcs of degree 2 or 3 (not yet)"; return false; }
    const int M = (G.n - 1) / p;
    for (int m = 1; m < M; ++m) for (int j = 0; j < p; ++j) if (K[(size_t)(p + 1 + (m - 1) * p + j)] != K[(size_t)(p + 1 + (m - 1) * p)] || (j == 0 && m > 1 && K[(size_t)(p + 1 + (m - 1) * p)] == K[(size_t)(p + (m - 1) * p)])) { why = "a free-form surface that touches along a border that is a circle, whose border row is not a chain of rational Bezier arcs (its knots are not all of full multiplicity: not yet)"; return false; }
    const double rr = dot(fr.c.d, fr.c.d).toDouble(); std::vector<Q> ja, jb; double prev = 0; const double PI2 = 2 * std::acos(-1.0);
    auto angleOf = [&](const double x[3]) { double dx = 0, dy = 0; for (int k = 0; k < 3; ++k) { const double wk = x[k] - fr.c.p[k].toDouble(); dx += wk * fr.c.d[k].toDouble(); dy += wk * fr.c.e[k].toDouble(); } return std::atan2(dy / rr, dx / rr); };
    auto after = [&](double th) { while (th - prev > PI2 / 2) th -= PI2; while (th - prev < -PI2 / 2) th += PI2; prev = th; return th; };
    for (int m = 0; m <= M; ++m) { const size_t i = idx(fr.side, 0, m * p); const double x[3] = {cp[i][0].toDouble(), cp[i][1].toDouble(), cp[i][2].toDouble()}; double th = angleOf(x);
      if (m > 0) {  // (through the middle of the arc before: an arc may be half a turn)
        double hm[4] = {0, 0, 0, 0}; for (int a = 0; a <= p; ++a) { const size_t ia = idx(fr.side, 0, (m - 1) * p + a); const double bw = (p == 2 ? (a == 1 ? 0.5 : 0.25) : (a == 0 || a == 3 ? 0.125 : 0.375)) * w[ia].toDouble(); for (int k = 0; k < 3; ++k) hm[k] += bw * cp[ia][k].toDouble(); hm[3] += bw; }
        const double xm[3] = {hm[0] / hm[3], hm[1] / hm[3], hm[2] / hm[3]}; after(angleOf(xm)); th = after(th); } else prev = th;
      const double s = std::sqrt(w[i].toDouble()); ja.push_back(Q::fromDouble(s * std::sin(th / 2))); jb.push_back(Q::fromDouble(s * std::cos(th / 2))); }
    if (isZero(cp0[idx(fr.side, 0, 0)] - cp0[idx(fr.side, 0, G.n - 1)]) && ((ja[0] + ja.back()).toDouble() < 1e-6 && (ja[0] + ja.back()).toDouble() > -1e-6) && ((jb[0] + jb.back()).toDouble() < 1e-6 && (jb[0] + jb.back()).toDouble() > -1e-6)) { ja.back() = Q(0) - ja[0]; jb.back() = Q(0) - jb[0]; }  // (once round: the same point again)
    auto quad = [&](const Q& a0, const Q& b0, const Q& a1, const Q& b1) -> H4 { const Q W = a0 * a1 + b0 * b1; const V3 N = fr.c.p * W + fr.c.d * (b0 * b1 - a0 * a1) + fr.c.e * (a0 * b1 + a1 * b0); return H4{N[0], N[1], N[2], W}; };
    bool badWeight = false;
    auto put = [&](int k, const H4& h) { const size_t i = idx(fr.side, 0, k); if (h[3].sign() <= 0) { badWeight = true; return; } cp[i] = fromH(h); w[i] = h[3]; };
    for (int m = 0; m < M; ++m) {
      const H4 q0 = quad(ja[(size_t)m], jb[(size_t)m], ja[(size_t)m], jb[(size_t)m]), q1 = quad(ja[(size_t)m], jb[(size_t)m], ja[(size_t)m + 1], jb[(size_t)m + 1]), q2 = quad(ja[(size_t)m + 1], jb[(size_t)m + 1], ja[(size_t)m + 1], jb[(size_t)m + 1]);
      if (p == 2) { put(2 * m, q0); put(2 * m + 1, q1); put(2 * m + 2, q2); }
      else { const Q third(BigInt(1), BigInt(3)), two3(BigInt(2), BigInt(3)); H4 b1, b2; for (int x = 0; x < 4; ++x) { b1[x] = q0[x] * third + q1[x] * two3; b2[x] = q1[x] * two3 + q2[x] * third; } put(3 * m, q0); put(3 * m + 1, b1); put(3 * m + 2, b2); put(3 * m + 3, q2); }
    }
    if (badWeight) { why = "a free-form surface that touches along a border that is a circle: too long an arc between two joints of its border row (not yet)"; return false; }
    rational = true;
   }
   // (two borders that touch meet in a corner of the surface: each has put the corner on its own curve - they must agree)
   static thread_local std::vector<std::pair<V3, V3>> ends0; if (pass == 0) ends0 = endsOf();
   else { const std::vector<std::pair<V3, V3>> e1 = endsOf(); for (size_t k = 0; k < e1.size(); ++k) if (!isZero(e1[k].first - ends0[k].first) || !isZero(e1[k].second - ends0[k].second)) { why = "two borders of a free-form surface along which it touches meet in a corner of it, and their exact curves do not meet there (a circle or an ellipse and another curve: not yet)"; return false; } }
  }
  // ---- the rails (2026-12-16): the border row and the row next to it into the plane, control point by control point
  // (the foot of each; the weights stay). With both rows in the plane n . x = d the surface touches it along the
  // border: n . (N1 W0 - N0 W1) = d W1 W0 - d W0 W1 = 0 for every parameter, whatever the weights. A row next to two
  // rails (three rows between two planes) goes onto the line of the two planes.
  { std::map<std::pair<bool, int>, std::vector<const FreeRow*>> nextTo; bool any = false;
    for (const FreeRow& fr : rows) { const Geo G = geo(fr.side); nextTo[{G.alongV, (fr.side == 3 || fr.side == 0) ? 1 : G.m - 2}].push_back(&fr); if (fr.rail) any = true; }
    if (any) for (const FreeRow& fr : rows) {
      const Geo G = geo(fr.side); if (!fr.rail) continue;
      if (fr.form.kind != 0 || G.m < 3 || G.n < 2) { why = "a free-form surface that touches a plane along a border that is no line and no circle: too few rows of control points"; return false; }
      const V3 n = fr.form.pl.n; const Q nn = dot(n, n), d = fr.form.pl.d;
      for (int k = 0; k < G.n; ++k) { V3& X = cp[idx(fr.side, 0, k)]; X = X - n * ((dot(n, X) - d) / nn); }
      const std::vector<const FreeRow*>& sh = nextTo.at({G.alongV, (fr.side == 3 || fr.side == 0) ? 1 : G.m - 2});
      const FreeRow* other = nullptr; for (const FreeRow* o : sh) if (o != &fr) other = o;
      if (other && !other->rail) { why = "a free-form surface of three rows that touches a plane along a border that is no line and no circle, and another surface along the border across (not yet)"; return false; }
      for (int k = 0; k < G.n; ++k) { V3& X = cp[idx(fr.side, 1, k)];
        if (!other) { X = X - n * ((dot(n, X) - d) / nn); continue; }
        const V3 m = other->form.pl.n, dir = cross(n, m); const Q dd = dot(dir, dir); if (dd.sign() == 0) { why = "a free-form surface of three rows that touches two parallel planes along its borders"; return false; }
        // (the point of the line of the two planes nearest to X: P0 + dir t, P0 = (d (m x dir) + e (dir x n)) / dd)
        const V3 P0 = (cross(m, dir) * d + cross(dir, n) * other->form.pl.d) * (Q(1) / dd); X = P0 + dir * (dot(X - P0, dir) / dd); }
    }
  }
  // ---- the rows next to them: the equations of touching, one system per row (a row may be next to two borders)
  { std::map<std::pair<bool, int>, std::vector<const FreeRow*>> byRow;
    for (const FreeRow& fr : rows) { if (fr.rail) continue; const Geo G = geo(fr.side); byRow[{G.alongV, (fr.side == 3 || fr.side == 0) ? 1 : G.m - 2}].push_back(&fr); }
    for (const auto& kv : byRow) {
      const Geo G = geo(kv.second[0]->side); const int p = G.p, n = G.n; const std::vector<Q>& K = *G.K; const int s1 = kv.second[0]->side;
      if (chainDir[G.alongV ? 1 : 0]) {
        // A chain of Bezier spans (the knots were put in): first every joint by its own conditions (at a joint's
        // parameter only that control point counts), then the inner control points of every span - the nearest to the
        // file's that satisfy the conditions of touching taken at enough parameters of the span (rational numbers).
        if (p < 2 || (n - 1) % p != 0) { why = "a free-form surface that touches along a border: its rows are no chain of Bezier arcs"; return false; }
        const int M = (n - 1) / p; std::vector<H4> val((size_t)n); for (int k = 0; k < n; ++k) { const size_t i = idx(s1, 1, k); val[(size_t)k] = toH(cp[i], w[i]); }
        auto cond = [&](const FreeRow* fr, const Q& t, int& span, std::vector<std::array<Q, 4>>& cf) { std::vector<Q> N; basisQ(K, p, n, t, span, N);
          H4 h0{Q(0), Q(0), Q(0), Q(0)}; for (int a = 0; a <= p; ++a) { const size_t i = idx(fr->side, 0, span - p + a); const H4 h = toH(cp[i], w[i]); for (int x = 0; x < 4; ++x) h0[x] = h0[x] + N[(size_t)a] * h[x]; }
          const V3 x0 = fromH(h0); const tt_detail::A3<Q> g = tt_detail::formGrad<Q>(fr->form, {x0[0], x0[1], x0[2]}); const Q gN = g[0] * h0[0] + g[1] * h0[1] + g[2] * h0[2];
          cf.assign((size_t)p + 1, std::array<Q, 4>()); for (int a = 0; a <= p; ++a) cf[(size_t)a] = {N[(size_t)a] * h0[3] * g[0], N[(size_t)a] * h0[3] * g[1], N[(size_t)a] * h0[3] * g[2], Q(0) - N[(size_t)a] * gN}; };
        auto dot4 = [](const std::array<Q, 4>& a, const H4& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3]; };
        for (int m = 0; m <= M; ++m) {
          if (m == M && G.closed) { val[(size_t)n - 1] = val[0]; break; }
          const Q t = m == 0 ? K[(size_t)p] : m == M ? K[(size_t)n] : K[(size_t)(m * p + 1)]; std::vector<std::array<Q, 4>> us;
          for (const FreeRow* fr : kv.second) { int span; std::vector<std::array<Q, 4>> cf; cond(fr, t, span, cf); const int a = m * p - (span - p); if (a < 0 || a > p) throw BoolError("internal", "trimmed B-rep from STEP: a joint of a chain of spans");
            std::array<Q, 4> c = cf[(size_t)a];
            for (const auto& u : us) { const Q f = (c[0] * u[0] + c[1] * u[1] + c[2] * u[2] + c[3] * u[3]) / (u[0] * u[0] + u[1] * u[1] + u[2] * u[2] + u[3] * u[3]); for (int x = 0; x < 4; ++x) c[(size_t)x] = c[(size_t)x] - f * u[(size_t)x]; }
            if (c[0].sign() != 0 || c[1].sign() != 0 || c[2].sign() != 0 || c[3].sign() != 0) us.push_back(c); }
          for (const auto& u : us) { const Q f = dot4(u, val[(size_t)(m * p)]) / (u[0] * u[0] + u[1] * u[1] + u[2] * u[2] + u[3] * u[3]); for (int x = 0; x < 4; ++x) val[(size_t)(m * p)][x] = val[(size_t)(m * p)][x] - f * u[(size_t)x]; }
        }
        for (int m = 0; m < M && p > 1; ++m) {
          const int nx = 4 * (p - 1); LinP L; for (int x = 0; x < nx; ++x) L.var(); std::vector<LinP::Row> kept; const Q k0 = K[(size_t)(m * p + p)], k1 = K[(size_t)(m * p + p + 1)];
          for (const FreeRow* fr : kv.second) { const int cnt = (tt_detail::formDegree(fr->form) + 1) * p + 1;
            for (int q = 0; q < cnt; ++q) { const Q t = k0 + (k1 - k0) * Q(BigInt(q + 1), BigInt(cnt + 1)); int span; std::vector<std::array<Q, 4>> cf; cond(fr, t, span, cf); if (span != m * p + p) throw BoolError("internal", "trimmed B-rep from STEP: a span of a chain of spans");
              LinP::Row r; for (int a = 1; a < p; ++a) for (int x = 0; x < 4; ++x) if (cf[(size_t)a][(size_t)x].sign() != 0) r.c[4 * (a - 1) + x] = cf[(size_t)a][(size_t)x];
              r.rhs = Q(0) - dot4(cf[0], val[(size_t)(m * p)]) - dot4(cf[(size_t)p], val[(size_t)(m * p + p)]);
              const size_t before = L.rows.size(); if (!L.add(r)) { why = "a free-form surface that touches along a border: the equations of touching contradict each other (a span of its rows has too few control points for its borders)"; return false; }
              if (L.rows.size() > before) kept.push_back(r); } }
          std::vector<Q> x0((size_t)nx); for (int a = 1; a < p; ++a) for (int x = 0; x < 4; ++x) x0[(size_t)(4 * (a - 1) + x)] = val[(size_t)(m * p + a)][x];
          const size_t r = kept.size(); std::vector<std::vector<Q>> Gm(r, std::vector<Q>(r + 1, Q(0)));
          for (size_t a = 0; a < r; ++a) { for (size_t b = a; b < r; ++b) { Q sum(0); for (const auto& kv2 : kept[a].c) { const auto it = kept[b].c.find(kv2.first); if (it != kept[b].c.end()) sum = sum + kv2.second * it->second; } Gm[a][b] = sum; Gm[b][a] = sum; }
            Q sum(0); for (const auto& kv2 : kept[a].c) sum = sum + kv2.second * x0[(size_t)kv2.first]; Gm[a][r] = sum - kept[a].rhs; }
          for (size_t c = 0; c < r; ++c) { size_t pv = c; Q best(0); for (size_t a = c; a < r; ++a) if (best < absQ(Gm[a][c])) { best = absQ(Gm[a][c]); pv = a; }
            if (best.sign() == 0) throw BoolError("internal", "trimmed B-rep from STEP: the equations of touching along a border are not independent");
            std::swap(Gm[c], Gm[pv]); const Q f = Q(1) / Gm[c][c]; for (size_t b = c; b <= r; ++b) Gm[c][b] = Gm[c][b] * f;
            for (size_t a = 0; a < r; ++a) if (a != c && Gm[a][c].sign() != 0) { const Q g = Gm[a][c]; for (size_t b = c; b <= r; ++b) Gm[a][b] = Gm[a][b] - g * Gm[c][b]; } }
          for (size_t a = 0; a < r; ++a) for (const auto& kv2 : kept[a].c) x0[(size_t)kv2.first] = x0[(size_t)kv2.first] - kv2.second * Gm[a][r];
          for (int a = 1; a < p; ++a) for (int x = 0; x < 4; ++x) val[(size_t)(m * p + a)][x] = x0[(size_t)(4 * (a - 1) + x)];
        }
        for (int k = 0; k < n; ++k) { const size_t i = idx(s1, 1, k); const Q W = val[(size_t)k][3]; if (W.sign() <= 0) { why = "a free-form surface that touches along a border: a weight would not be positive"; return false; }
          if (W != w[i]) rational = true; cp[i] = fromH(val[(size_t)k]); w[i] = W; }
        continue;
      }
      LinP L; std::vector<int> var((size_t)4 * (size_t)n); for (int& v : var) v = L.var(); std::vector<LinP::Row> kept;
      for (const FreeRow* fr : kv.second) {
        const int cnt = (tt_detail::formDegree(fr->form) + 1) * p + 1;
        for (int s = p; s < n; ++s) { if (!(K[(size_t)s] < K[(size_t)s + 1])) continue;
          for (int q = 0; q < cnt; ++q) {
            const Q t = K[(size_t)s] + (K[(size_t)s + 1] - K[(size_t)s]) * Q(BigInt(q + 1), BigInt(cnt + 1)); int span; std::vector<Q> N; basisQ(K, p, n, t, span, N);
            H4 h0{Q(0), Q(0), Q(0), Q(0)}; for (int a = 0; a <= p; ++a) { const size_t i = idx(fr->side, 0, span - p + a); const H4 h = toH(cp[i], w[i]); for (int x = 0; x < 4; ++x) h0[x] = h0[x] + N[(size_t)a] * h[x]; }
            const V3 x0 = fromH(h0); const tt_detail::A3<Q> g = tt_detail::formGrad<Q>(fr->form, {x0[0], x0[1], x0[2]}); const Q gN = g[0] * h0[0] + g[1] * h0[1] + g[2] * h0[2];
            LinP::Row r; for (int a = 0; a <= p; ++a) { const int k = span - p + a; for (int x = 0; x < 3; ++x) r.c[var[(size_t)(4 * k + x)]] = N[(size_t)a] * h0[3] * g[(size_t)x]; r.c[var[(size_t)(4 * k + 3)]] = Q(0) - N[(size_t)a] * gN; }
            const size_t before = L.rows.size(); if (!L.add(r)) { why = "a free-form surface that touches along a border: the equations of touching contradict each other"; return false; }
            if (L.rows.size() > before) kept.push_back(r);
          } }
      }
      if (G.closed) for (int x = 0; x < 4; ++x) { LinP::Row r; r.c[var[(size_t)x]] = Q(1); r.c[var[(size_t)(4 * (n - 1) + x)]] = Q(-1); const size_t before = L.rows.size(); if (!L.add(r)) { why = "a free-form surface that touches along a border: the equations of touching contradict each other (a closed row)"; return false; } if (L.rows.size() > before) kept.push_back(r); }
      // The solution nearest to the file's numbers x0 (all the equations are A x = 0; `kept`: independent rows of A):
      // x = x0 - A^T y with (A A^T) y = A x0, solved exactly.
      std::vector<Q> val((size_t)4 * (size_t)n);
      for (int k = 0; k < n; ++k) { const size_t i = idx(s1, 1, k); const H4 h = toH(cp[i], w[i]); for (int x = 0; x < 4; ++x) val[(size_t)(4 * k + x)] = h[x]; }
      { const size_t r = kept.size(); std::vector<std::vector<Q>> G(r, std::vector<Q>(r + 1, Q(0)));
        for (size_t a = 0; a < r; ++a) { for (size_t b = a; b < r; ++b) { Q s(0); const auto &ra = kept[a].c, &rb = kept[b].c; for (const auto& kv2 : ra) { const auto it = rb.find(kv2.first); if (it != rb.end()) s = s + kv2.second * it->second; } G[a][b] = s; G[b][a] = s; }
          Q s(0); for (const auto& kv2 : kept[a].c) s = s + kv2.second * val[(size_t)kv2.first]; G[a][r] = s; }
        for (size_t c = 0; c < r; ++c) { size_t pv = c; Q best(0); for (size_t a = c; a < r; ++a) if (best < absQ(G[a][c])) { best = absQ(G[a][c]); pv = a; }
          if (best.sign() == 0) throw BoolError("internal", "trimmed B-rep from STEP: the equations of touching along a border are not independent");
          std::swap(G[c], G[pv]); const Q f = Q(1) / G[c][c]; for (size_t b = c; b <= r; ++b) G[c][b] = G[c][b] * f;
          for (size_t a = 0; a < r; ++a) if (a != c && G[a][c].sign() != 0) { const Q g = G[a][c]; for (size_t b = c; b <= r; ++b) G[a][b] = G[a][b] - g * G[c][b]; } }
        for (size_t a = 0; a < r; ++a) for (const auto& kv2 : kept[a].c) val[(size_t)kv2.first] = val[(size_t)kv2.first] - kv2.second * G[a][r]; }
      for (int k = 0; k < n; ++k) { const size_t i = idx(s1, 1, k); const Q W = val[(size_t)(4 * k + 3)]; if (W.sign() <= 0) { why = "a free-form surface that touches along a border: a weight would not be positive"; return false; }
        if (W != w[i]) rational = true; cp[i] = V3(val[(size_t)(4 * k)] / W, val[(size_t)(4 * k + 1)] / W, val[(size_t)(4 * k + 2)] / W); w[i] = W; }
    } }
  // ---- how far the surface has moved (sampled points, doubles)
  if (!rows.empty()) {
    std::vector<double> kuD, kvD; for (const Q& x : ku) kuD.push_back(x.toDouble()); for (const Q& x : kv) kvD.push_back(x.toDouble());
    auto asNurbs = [&](const std::vector<V3>& c, const std::vector<Q>& ww) { step_detail::Nurbs z; z.du = du; z.dv = dv; z.nu = nu; z.nv = nv; z.ku = kuD; z.kv = kvD; for (size_t i = 0; i < c.size(); ++i) { const double W = ww[i].toDouble(); z.cp.push_back({c[i][0].toDouble() * W, c[i][1].toDouble() * W, c[i][2].toDouble() * W, W}); } return z; };
    const step_detail::Nurbs A = asNurbs(cp0, w0), B = asNurbs(cp, w); const int gu = std::min(64, 4 * nu), gv = std::min(64, 4 * nv); double worst = 0;
    const double u0 = kuD[(size_t)du], u1 = kuD[(size_t)nu], v0 = kvD[(size_t)dv], v1 = kvD[(size_t)nv];
    const bool chain = chainDir[0] || chainDir[1];
    if (chain) {
      // Spans of Bezier patches whose rows were multiplied by the factors of the border: a point of the new surface at
      // the parameter t of its span against the file's at g t / (1 - t + g t), g^p the factor of the span's end over
      // that of its start (with two such borders: the nearer of the two, or of their mean) - how far every sampled
      // point of the new surface is from a point of the file's surface.
      const bool alongV = chainDir[1]; const int p = alongV ? dv : du, n = alongV ? nv : nu, M = (n - 1) / p; const std::vector<double>& K = alongV ? kvD : kuD; const int go = alongV ? gu : gv;
      const double o0 = alongV ? u0 : v0, o1 = alongV ? u1 : v1;
      for (int m = 0; m < M; ++m) { std::vector<double> gs{1.0}; double prod = 1; int cnt = 0;
        for (int sd : {alongV ? 3 : 0, alongV ? 1 : 2}) if (scaleOf.count(sd)) { const double g = std::pow(scaleOf.at(sd)[(size_t)(m * p + p)].toDouble() / scaleOf.at(sd)[(size_t)(m * p)].toDouble(), 1.0 / p); gs.push_back(g); prod *= g; ++cnt; }
        if (cnt == 2) gs.push_back(std::sqrt(prod));
        const double k0 = K[(size_t)(m * p + p)], k1 = K[(size_t)(m * p + p + 1)];
        for (int a4 = 0; a4 <= 8; ++a4) for (int j = 0; j <= go; ++j) { const double t = a4 / 8.0, o = o0 + (o1 - o0) * j / go; double b[3], best = 1e300; if (alongV) B.eval(o, k0 + (k1 - k0) * t, b); else B.eval(k0 + (k1 - k0) * t, o, b);
          double bc = k0, bo = o;  // (the file's parameters of the nearest point found: along the border, across)
          for (double g : gs) { const double tau = g * t / (1 - t + g * t); double a[3]; if (alongV) A.eval(o, k0 + (k1 - k0) * tau, a); else A.eval(k0 + (k1 - k0) * tau, o, a); const double d = std::sqrt((a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]) + (a[2] - b[2]) * (a[2] - b[2])); if (d < best) { best = d; bc = k0 + (k1 - k0) * tau; } }
          // The border row has an arc's own parameter, the other rows the file's: the point may have slid along the
          // surface. A few steps toward the nearest point of the file's surface (any point found bounds the distance).
          const double c0 = K[(size_t)p], c1 = K[(size_t)n], hc = 1e-6 * (c1 - c0), ho = 1e-6 * (o1 - o0);
          auto evalA = [&](double c, double oo, double x[3]) { if (alongV) A.eval(oo, c, x); else A.eval(c, oo, x); };
          for (int it = 0; it < 4 && best > 0; ++it) { double a[3], ac[3], ao[3]; evalA(bc, bo, a); const double cc = bc + hc <= c1 ? bc + hc : bc - hc, oc = bo + ho <= o1 ? bo + ho : bo - ho; evalA(cc, bo, ac); evalA(bc, oc, ao);
            double E = 0, Fm = 0, Gm = 0, r1 = 0, r2 = 0; for (int x = 0; x < 3; ++x) { const double dc = (ac[x] - a[x]) / (cc - bc), dv = (ao[x] - a[x]) / (oc - bo), r = b[x] - a[x]; E += dc * dc; Fm += dc * dv; Gm += dv * dv; r1 += r * dc; r2 += r * dv; }
            const double det = E * Gm - Fm * Fm; if (!(det > 1e-30 * E * Gm) || !(det > 0)) break;
            const double nc = std::min(c1, std::max(c0, bc + (Gm * r1 - Fm * r2) / det)), no = std::min(o1, std::max(o0, bo + (E * r2 - Fm * r1) / det)); evalA(nc, no, a);
            const double d = std::sqrt((a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]) + (a[2] - b[2]) * (a[2] - b[2])); if (!(d < best)) break; best = d; bc = nc; bo = no; }
          worst = std::max(worst, best); } }
    }
    else for (int i = 0; i <= gu; ++i) for (int j = 0; j <= gv; ++j) { double a[3], b[3]; const double u = u0 + (u1 - u0) * i / gu, v = v0 + (v1 - v0) * j / gv; A.eval(u, v, a); B.eval(u, v, b); worst = std::max(worst, std::sqrt((a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]) + (a[2] - b[2]) * (a[2] - b[2]))); }
    if (!chain) for (size_t i = 0; i < cp.size(); ++i) { double d = 0; for (int k = 0; k < 3; ++k) d += (cp[i][k] - cp0[i][k]).toDouble() * (cp[i][k] - cp0[i][k]).toDouble(); worst = std::max(worst, std::sqrt(d)); }
    if (std::getenv("GEONEL_TBDBG")) std::printf("dbg: free-form file surface %d: %zu borders put to touch, moved by %.3g (tolerance %.3g)\n", si, rows.size(), worst, tol);
    if (!(worst <= tol)) { char buf[200]; std::snprintf(buf, sizeof buf, "a free-form surface would have to move by %.3g to touch exactly along its border (the tolerance is %.3g)", worst, tol); why = buf; movedTooFar = true; return false; }
  }
  try { P = NurbsSurface::make(du, dv, ku, kv, cp, rational ? w : std::vector<Q>()).patches(); }
  catch (const BoolError& e) { why = std::string("a B-spline surface: ") + e.what(); return false; }
  return continueBorders(P, continuedBy(), why);
}
inline bool freePatchesTouching(const LooseBrep& in, int si, const std::vector<std::vector<D3>>& pts, double tol, const std::vector<FreeRow>& rows, std::vector<BezierPatch>& P, std::string& why, double unit = 0) {
  // (a border that is a circle or an ellipse, put span by span: when the surface would move too far, its spans are cut in two, and in two again - shorter arcs follow the file's parameter better)
  for (int split = 0;; ++split) { bool far = false, chained = false; std::string w; if (freePatchesTouchingAt(in, si, pts, tol, rows, P, w, split, far, chained, unit)) return true; if (!far || !chained || split == 2) { why = w; return false; } }
}
}  // namespace sttf_detail
}  // namespace geonel::exact
