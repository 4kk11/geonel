// tb_flush.hpp — the Boolean of two B-reps of trimmed faces (tb.hpp) that have faces in one plane (flush faces:
// two parts that lie against each other, or share a side) - docs/DESIGN.md, "面一（同じ平面の面）を持つ立体どうしの演算".
//
// tb_boolean.hpp decides everything by the sign of one determinant at a point of THREE surfaces. Two faces in one
// plane on two patches are two surfaces through every point of the plane, and nothing there tells them apart. Here:
//
//   one surface   every plane that carries a face of A and one of B (decided exactly: rational normals and offsets)
//                 is ONE surface - one patch round both - and both solids are built again on the common list of
//                 surfaces (tbBuild: every curve and vertex proved anew). A vertex of A and one of B that are the
//                 point of the same three planes are one vertex. An edge of A and one of B on the same two planes
//                 are pieces of one curve, cut at each other's vertices: the order along the curve is the tracing's.
//   pieces        every curve of two surfaces (with an edge on it, or with a face of A on the one and a face of B on
//                 the other) is cut at every vertex on it. For a face on one of its two surfaces a piece is its
//                 edge, inside it or outside: at a point on an edge of the face that leaves this curve, by the sign
//                 of the determinant there (the side of that edge's other surface on which the face lies) - the rule
//                 of tb_boolean.hpp, which holds at the end of an edge as it does within it; handed on along the
//                 curve through the points that are not on the face's boundary; otherwise by a line across a patch.
//   quadrants     the two surfaces of a curve cut the space round a piece in four quadrants. Each solid is in a
//                 quadrant or not: from its edge on the piece (the two faces and their sides: one quadrant in, or one
//                 out), from its face through the piece (the side against its normal), or - where the piece is
//                 neither - the same in all four: inside the solid or outside. That last is told at an end of the
//                 piece on the solid's boundary by the same quadrants of the solid's edge there, or by the face it
//                 passes through (tb_boolean.hpp), handed on through the vertices that are not on the boundary, or
//                 asked of a point (tbPointInSolid).
//   the result    the quadrants of the result follow by the operation. Where exactly one half of each surface
//                 separates in from out the piece is an edge of the result, with the face on each surface: its sign
//                 (which side is in) and its side along the edge. Two halves of one surface: the piece lies within a
//                 face (two flush faces that look the same way become one). All four: two parts of the result touch
//                 along an edge - refused. A face of the result is a surface and a sign with all such edges.
//                 Pieces that follow one another through a point where nothing else ends are one edge.
//                 tbCheck proves the result closed; a vertex in which two parts of the result touch is refused.
//
// Proved: every vertex and arc (tb.hpp), the order along every curve, every sign. Exact and rational: which planes
// are one. Refused: four surfaces through one point that are not planes put together here (an edge through a vertex
// of the other solid in general position, a corner on an edge), edges that touch within the common plane, a tangent
// edge in a plane that carries a face of the other solid, flush curved faces, whatever tb_boolean.hpp refuses.
#pragma once
#include "tb_boolean.hpp"

namespace geonel::exact {
inline int& tbFlushContact();
// Where the pieces of the result are put together into edges, the ends are counted by point: the vertices of a solid
// with tangent edges that are one point (TbSolid::same) count as one (2026-12-17; before, by the entry of the table:
// an edge could pass through the point in which two edges of a face touch). GEONEL_TB_FLUSH_JOIN=0 or false: as before.
// the vertices of four or more surfaces of which one is curved, taken as the exact points the solids hold (2026-12-20);
// off (GEONEL_TB_NOCURVEDCORNER, or the tests): as before - such an operation is refused
inline bool& tbFlushCurvedCorners() { static bool on = !std::getenv("GEONEL_TB_NOCURVEDCORNER"); return on; }
inline bool& tbFlushJoinBySame() { static bool on = [] { const char* e = std::getenv("GEONEL_TB_FLUSH_JOIN"); return !(e && *e == '0'); }(); return on; }
namespace tbf_detail {
using namespace tbb_detail;

// ---- which surface a list of patches lies on, where that is a quadric (a cylinder, a sphere, a cone, ...): exact.
// The quadric through a patch: the ten coefficients c with c . m(H(s, t)) = 0, m the ten products of two of the four
// homogeneous coordinates. That form has degree 2 du in s and 2 dv in t, so it vanishes on the whole patch as soon as
// it vanishes on a grid of (2 du + 1) x (2 dv + 1) rational points of it: the null space of the matrix of m at those
// points, by elimination in rationals. One dimension: the patch lies on that one quadric and on no other (a flat patch
// has four and more; a patch of a torus or of a free surface none). An irreducible quadric and a patch of a surface on
// it: two patches with the same form (the first coefficient that is not zero made 1) lie on the same surface.
struct TbQuadric { bool ok = false; std::array<Q, 10> c; };  // xx yy zz xy xz yz x y z 1
inline std::array<Q, 10> quadricRow(const H4& h) { return {h[0] * h[0], h[1] * h[1], h[2] * h[2], h[0] * h[1], h[0] * h[2], h[1] * h[2], h[0] * h[3], h[1] * h[3], h[2] * h[3], h[3] * h[3]}; }
inline bool onQuadric(const TbQuadric& q, const BezierPatch& B) {
  for (int i = 0; i <= 2 * B.du; ++i) for (int j = 0; j <= 2 * B.dv; ++j) {
    const std::array<Q, 10> r = quadricRow(B.evalH(Q(BigInt(i), BigInt(2 * B.du)), Q(BigInt(j), BigInt(2 * B.dv))));
    Q s(0); for (size_t k = 0; k < 10; ++k) s = s + r[k] * q.c[k];
    if (s.sign() != 0) return false;
  }
  return true;
}
inline TbQuadric quadricOf(const std::vector<BezierPatch>& S) {
  TbQuadric q; if (S.empty()) return q; const BezierPatch& B = S[0];
  if (B.du > 6 || B.dv > 6) return q;  // (no quadric is looked for on patches of high degree: they are not asked)
  std::vector<std::array<Q, 10>> piv; std::vector<int> col;  // rows in echelon form, each with its leading column (made 1)
  for (int i = 0; i <= 2 * B.du; ++i) for (int j = 0; j <= 2 * B.dv; ++j) {
    std::array<Q, 10> r = quadricRow(B.evalH(Q(BigInt(i), BigInt(2 * B.du)), Q(BigInt(j), BigInt(2 * B.dv))));
    for (size_t p = 0; p < piv.size(); ++p) { const Q f = r[(size_t)col[p]]; if (f.sign() == 0) continue; for (size_t k = 0; k < 10; ++k) r[k] = r[k] - f * piv[p][k]; }
    int lead = -1; for (int k = 0; k < 10 && lead < 0; ++k) if (r[(size_t)k].sign() != 0) lead = k;
    if (lead < 0) continue;
    const Q f = r[(size_t)lead]; for (size_t k = 0; k < 10; ++k) r[k] = r[k] / f;
    for (size_t p = 0; p < piv.size(); ++p) { const Q g = piv[p][(size_t)lead]; if (g.sign() == 0) continue; for (size_t k = 0; k < 10; ++k) piv[p][k] = piv[p][k] - g * r[k]; }
    piv.push_back(r); col.push_back(lead);
    if (piv.size() == 10) return q;
  }
  if (piv.size() != 9) return q;
  int freeCol = -1; for (int k = 0; k < 10; ++k) { bool lead = false; for (int c : col) if (c == k) lead = true; if (!lead) freeCol = k; }
  for (size_t k = 0; k < 10; ++k) q.c[k] = Q(0);
  q.c[(size_t)freeCol] = Q(1); for (size_t p = 0; p < piv.size(); ++p) q.c[(size_t)col[p]] = Q(0) - piv[p][(size_t)freeCol];
  int first = 0; while (q.c[(size_t)first].sign() == 0) ++first;
  const Q f = q.c[(size_t)first]; for (size_t k = 0; k < 10; ++k) q.c[k] = q.c[k] / f;
  for (size_t p = 1; p < S.size(); ++p) if (!onQuadric(q, S[p])) return q;
  q.ok = true; return q;
}
inline V3 quadricGrad(const TbQuadric& q, const V3& x) {
  return V3(Q(2) * q.c[0] * x[0] + q.c[3] * x[1] + q.c[4] * x[2] + q.c[6], Q(2) * q.c[1] * x[1] + q.c[3] * x[0] + q.c[5] * x[2] + q.c[7], Q(2) * q.c[2] * x[2] + q.c[4] * x[0] + q.c[5] * x[1] + q.c[8]);
}
// A circular cylinder among the quadrics: x'Mx + 2b'x + k with M = l (I - a a' / a'a) - the direction a of its axis
// (M a = 0), a point c of the axis (M c = -b) and the square of its radius, all rational. false: another quadric.
struct TbAxis { V3 a, c; Q r2; };
inline bool cylinderOf(const TbQuadric& q, TbAxis& cy) {
  const Q h(BigInt(1), BigInt(2)); const Q M[3][3] = {{q.c[0], q.c[3] * h, q.c[4] * h}, {q.c[3] * h, q.c[1], q.c[5] * h}, {q.c[4] * h, q.c[5] * h, q.c[2]}}; const V3 b(q.c[6] * h, q.c[7] * h, q.c[8] * h);
  const V3 rows[3] = {V3(M[0][0], M[0][1], M[0][2]), V3(M[1][0], M[1][1], M[1][2]), V3(M[2][0], M[2][1], M[2][2])};
  V3 a(Q(0), Q(0), Q(0)); for (int i = 0; i < 3 && isZero(a); ++i) for (int j = i + 1; j < 3 && isZero(a); ++j) a = cross(rows[i], rows[j]);
  if (isZero(a)) return false;
  for (int i = 0; i < 3; ++i) if (dot(rows[i], a).sign() != 0) return false;
  const Q l = (M[0][0] + M[1][1] + M[2][2]) * h, aa = dot(a, a); if (l.sign() == 0) return false;
  for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) if (M[i][j] * aa != l * ((i == j ? aa : Q(0)) - a[i] * a[j])) return false;
  // M c = -b with c across the axis: M c = l c for such a c, so c = -b / l - and b must be across the axis
  if (dot(b, a).sign() != 0) return false;
  cy.a = a; cy.c = b * (Q(0) - Q(1) / l); cy.r2 = dot(cy.c, cy.c) - q.c[9] / l;
  return cy.r2.sign() > 0;
}
// On which side of a quadric the normals X_u x X_v of a surface on it point: the sign of N . grad q at a rational
// point of its first patch (exact; N up to a positive factor from the homogeneous point and its two derivatives).
// The sign is the same all over a connected surface without singular points. 0: not decided at the points tried.
inline int sideOfQuadric(const TbQuadric& q, const std::vector<BezierPatch>& S) {
  const BezierPatch& B = S[0]; const std::array<std::vector<std::vector<Q>>, 4> pw = B.power();
  static const long long at[3][4] = {{1, 2, 1, 2}, {1, 3, 2, 5}, {3, 7, 1, 4}};
  for (int k = 0; k < 3; ++k) {
    const Q s = Q(BigInt(at[k][0]), BigInt(at[k][1])), t = Q(BigInt(at[k][2]), BigInt(at[k][3])); Q H[4], Hu[4], Hv[4];
    for (int c = 0; c < 4; ++c) { H[c] = Hu[c] = Hv[c] = Q(0); Q sa(1);
      for (int a2 = 0; a2 <= B.du; ++a2) { Q tb(1); Q sPrev = a2 > 0 ? sa / s : Q(0);
        for (int b2 = 0; b2 <= B.dv; ++b2) { const Q& cf = pw[(size_t)c][(size_t)a2][(size_t)b2]; H[c] = H[c] + cf * sa * tb; if (a2 > 0) Hu[c] = Hu[c] + cf * Q(a2) * sPrev * tb; if (b2 > 0) Hv[c] = Hv[c] + cf * Q(b2) * sa * (tb / t); tb = tb * t; }
        sa = sa * s; } }
    if (H[3].sign() <= 0) continue;
    const V3 P(H[0], H[1], H[2]), Pu(Hu[0], Hu[1], Hu[2]), Pv(Hv[0], Hv[1], Hv[2]);
    const V3 N = cross(Pu, Pv) * H[3] - cross(Pu, P) * Hv[3] - cross(P, Pv) * Hu[3];
    const int sg = dot(N, quadricGrad(q, P * (Q(1) / H[3]))).sign(); if (sg != 0) return sg;
  }
  return 0;
}
}  // namespace tbf_detail
namespace tbb_detail {
// what a patch lies on, for tbShapesApart (tb_boolean.hpp): a plane, a circular cylinder, a sphere, or none of them - exact
inline int tbLineOnPatch(const BezierPatch& B, const V3& t0, const V3& a, Q f[3]) {
  const V3 at3[3] = {t0, t0 + a, t0 - a}; const FlatPatch fp = flatPatch(B);
  if (fp.flat) { for (int k = 0; k < 3; ++k) f[k] = dot(fp.n, at3[k]) - fp.d; }
  else { const tbf_detail::TbQuadric qd = tbf_detail::quadricOf({B}); if (!qd.ok) return -1;
    for (int k = 0; k < 3; ++k) { const V3& x = at3[k]; const auto& c = qd.c; f[k] = c[0] * x[0] * x[0] + c[1] * x[1] * x[1] + c[2] * x[2] * x[2] + c[3] * x[0] * x[1] + c[4] * x[0] * x[2] + c[5] * x[1] * x[2] + c[6] * x[0] + c[7] * x[1] + c[8] * x[2] + c[9]; } }
  return f[0].sign() == 0 && f[1].sign() == 0 && f[2].sign() == 0 ? 1 : 0;
}
inline TbShape tbShapeOf(const BezierPatch& B) {
  TbShape sh; const FlatPatch f = flatPatch(B);
  if (f.flat) { sh.kind = 1; sh.n = f.n; sh.d = f.d; return sh; }
  const tbf_detail::TbQuadric qd = tbf_detail::quadricOf({B}); if (!qd.ok) return sh;
  tbf_detail::TbAxis cy; if (tbf_detail::cylinderOf(qd, cy)) { sh.kind = 2; sh.a = cy.a; sh.c = cy.c; sh.r2 = cy.r2; return sh; }
  // (a sphere: l (x . x) + 2 b . x + k with l != 0 - its centre -b / l, the square of its radius |b / l|^2 - k / l; exact)
  const auto& c = qd.c;
  if (c[3].sign() == 0 && c[4].sign() == 0 && c[5].sign() == 0 && c[0].sign() != 0 && c[0] == c[1] && c[1] == c[2]) {
    const Q h(BigInt(1), BigInt(2)); const V3 ce(Q(0) - c[6] * h / c[0], Q(0) - c[7] * h / c[0], Q(0) - c[8] * h / c[0]); const Q r2 = dot(ce, ce) - c[9] / c[0];
    if (r2.sign() > 0) { sh.kind = 3; sh.c = ce; sh.r2 = r2; } }
  return sh;
}
}  // namespace tbb_detail
namespace tbf_detail {
// A surface ruled along one direction - every patch of degree 1 in v, its second row of control points the first one
// moved by the same vector T, with the same weights (an extrusion: a cylinder as this kernel makes it) - made longer:
// the same patches over v in [lo, hi] instead of [0, 1], so far that every point of `reach` (a box, doubles) has its
// v within. The part of a patch over another range of its parameter is the same polynomial (de Casteljau: exact, also
// outside [0, 1]), so the surface is the same and only longer. false: not such a surface (it is left as it is).
inline bool lengthen(std::vector<BezierPatch>& S, const double lo3[3], const double hi3[3], int salt) {
  if (S.empty()) return false; V3 T(Q(0), Q(0), Q(0)); bool first = true;
  for (const BezierPatch& B : S) { if (B.dv != 1) return false;
    for (int i = 0; i <= B.du; ++i) { const H4 &x = B.at(i, 0), &y = B.at(i, 1); if (x[3] != y[3] || x[3].sign() <= 0) return false; const V3 d = fromH(y) - fromH(x); if (first) { T = d; first = false; } else if (!(d[0] == T[0] && d[1] == T[1] && d[2] == T[2])) return false; } }
  if (isZero(T)) return false;
  const double t[3] = {T[0].toDouble(), T[1].toDouble(), T[2].toDouble()}, tt = t[0] * t[0] + t[1] * t[1] + t[2] * t[2];
  double b0 = 1e300, b1 = -1e300, r0 = 1e300, r1 = -1e300;  // along T, in units of T: the first rows of control points; the box
  for (const BezierPatch& B : S) for (int i = 0; i <= B.du; ++i) { const H4& x = B.at(i, 0); const double w = x[3].toDouble(), sv = (x[0].toDouble() * t[0] + x[1].toDouble() * t[1] + x[2].toDouble() * t[2]) / w / tt; b0 = std::min(b0, sv); b1 = std::max(b1, sv); }
  for (int c = 0; c < 8; ++c) { const double sv = (((c & 1) ? hi3[0] : lo3[0]) * t[0] + ((c & 2) ? hi3[1] : lo3[1]) * t[1] + ((c & 4) ? hi3[2] : lo3[2]) * t[2]) / tt; r0 = std::min(r0, sv); r1 = std::max(r1, sv); }
  // (a point at s along T on the ruling through a point of the first row at b: v = s - b)
  const double need0 = r0 - b1, need1 = r1 - b0; if (need0 >= 0 && need1 <= 1) return true;
  const double span = std::max(1.0, need1) - std::min(0.0, need0), pad = span * (29 + salt % 7) / 256.0;
  auto dyadic = [](double x, bool up) { const double g = 1024; return Q::fromDouble((up ? std::ceil(x * g) : std::floor(x * g)) / g); };
  const Q lo[2] = {Q(0), need0 < 0 ? dyadic(need0 - pad, false) : Q(0)}, hi[2] = {Q(1), need1 > 1 ? dyadic(need1 + pad, true) : Q(1)};
  for (BezierPatch& B : S) B = partOf(B, lo, hi);
  return true;
}

// T built again on another list of surfaces: surface s is now newS[s], with its normal the same way (turn +1) or the
// other way (-1). Faces that come to lie on one surface with one sign are one face. (As tbMergePlanes.)
inline TbSolid rebuildOn(const TbSolid& T, const std::vector<std::vector<BezierPatch>>& surfaces, const std::vector<int>& newS, const std::vector<int>& turn, const SsiOptions& opt) {
  const int nF = (int)T.faces.size(); Ctx C(T); TbSpec sp; sp.surfaces = surfaces;
  // (Faces of T on ONE of its surfaces with one sign - the parts of a face that narrows to a point, Flush::splitFace -
  //  stay apart: the first of them goes with the faces of the other surfaces of the plane, every further one is a face of its own.)
  std::map<std::array<int, 3>, int> faceOf; std::vector<int> newF((size_t)nF); std::map<std::pair<int, int>, int> nth;
  for (int f = 0; f < nF; ++f) { const int s = T.faces[(size_t)f].surf; const std::pair<int, int> key{newS[(size_t)s], T.faces[(size_t)f].sign * turn[(size_t)s]};
    const std::array<int, 3> key3{key.first, key.second, nth[{s, T.faces[(size_t)f].sign}]++};
    const auto it = faceOf.find(key3); if (it != faceOf.end()) { newF[(size_t)f] = it->second; continue; }
    newF[(size_t)f] = faceOf[key3] = (int)sp.faces.size(); sp.faces.push_back(key); }
  double lo[3] = {1e300, 1e300, 1e300}, hi[3] = {-1e300, -1e300, -1e300};
  for (const auto& S : T.surfaces) for (const BezierPatch& bp : S) for (const H4& c : bp.h) { const double w = c[3].toDouble(); for (int k = 0; k < 3; ++k) { lo[k] = std::min(lo[k], c[(size_t)k].toDouble() / w); hi[k] = std::max(hi[k], c[(size_t)k].toDouble() / w); } }
  std::vector<int> newV(T.vertices.size(), -1);
  // (A solid with vertices of four or more surfaces and no tangent edges: the vertices of a corner are one vertex of
  //  the description, and tbBuild plans the corner again - its point is that of three of its planes, proved there.)
  const bool cornerOnly = !T.corners.empty() && T.twin.empty() && T.touch.empty() && T.kiss.empty();
  std::vector<int> members(T.vertices.size(), 1);
  if (cornerOnly) { std::fill(members.begin(), members.end(), 0); for (size_t v = 0; v < T.vertices.size(); ++v) ++members[(size_t)tbSame(T, (int)v)]; }
  auto vert = [&](int v0) { if (v0 < 0) return -1; const int v = cornerOnly ? tbSame(T, v0) : v0; if (newV[(size_t)v] < 0) { newV[(size_t)v] = (int)sp.verts.size(); sp.verts.push_back(pointOf(C, T.vertices[(size_t)v])); } return newV[(size_t)v]; };
  std::vector<std::vector<std::pair<int, int>>> usedBy(T.edges.size());
  for (int f = 0; f < nF; ++f) for (const TbUse& u : T.faces[(size_t)f].uses) usedBy[(size_t)u.edge].push_back({f, u.side});
  for (size_t e = 0; e < T.edges.size(); ++e) {
    const TbEdge& E = T.edges[e]; TbSpecEdge se;
    if (tbTwin(T, (int)e) >= 0) {
      if (usedBy[e].size() != 1) throw BoolError("internal", "trimmed B-rep: one half of a tangent edge that is not of one face");
      const int fa = usedBy[e][0].first; const int ax = otherSurface(E, T.faces[(size_t)fa].surf); if (newS[(size_t)ax] < newS[(size_t)T.faces[(size_t)fa].surf]) throw refuse("flush faces: the auxiliary surface of a tangent edge is a surface that comes before the surface of its face (not yet)"); se.f0 = newF[(size_t)fa]; se.side0 = usedBy[e][0].second * turn[(size_t)ax]; se.aux = newS[(size_t)ax]; se.twin = tbTwin(T, (int)e);
    } else {
      if (usedBy[e].size() != 2) throw BoolError("internal", "trimmed B-rep: an edge that is not of two faces");
      const int fa = usedBy[e][0].first, fb = usedBy[e][1].first;
      se.f0 = newF[(size_t)fa]; se.side0 = usedBy[e][0].second * turn[(size_t)T.faces[(size_t)fb].surf];
      se.f1 = newF[(size_t)fb]; se.side1 = usedBy[e][1].second * turn[(size_t)T.faces[(size_t)fa].surf];
    }
    for (const EdgePt& p : edgePts(C, E)) se.guide.push_back(p.X);
    se.v0 = vert(E.v0); se.v1 = vert(E.v1); sp.edges.push_back(se);
  }
  sp.tol = 1e-7 * std::sqrt((hi[0] - lo[0]) * (hi[0] - lo[0]) + (hi[1] - lo[1]) * (hi[1] - lo[1]) + (hi[2] - lo[2]) * (hi[2] - lo[2]));
  sp.triples.assign(sp.verts.size(), std::array<int, 3>{{-1, -1, -1}});
  for (size_t v = 0; v < T.vertices.size(); ++v) { if (newV[v] < 0 || members[v] > 1) continue; const TbVertex& V = T.vertices[v]; sp.triples[(size_t)newV[v]] = {{newS[(size_t)V.s[0]], newS[(size_t)V.s[1]], newS[(size_t)V.s[2]]}}; }
  if (!cornerOnly && (!T.twin.empty() || !T.touch.empty() || !T.same.empty())) {
    sp.same.resize(sp.verts.size()); for (size_t v = 0; v < sp.same.size(); ++v) sp.same[v] = (int)v;
    for (size_t v = 0; v < T.vertices.size(); ++v) { if (newV[v] < 0) continue; const int w = tbSame(T, (int)v); if (w != (int)v && newV[(size_t)w] >= 0) sp.same[(size_t)newV[v]] = newV[(size_t)w]; }
    for (const auto& kv : T.touch) {
      const int a = kv.first.first, b = kv.first.second; TbTouch tc = kv.second; tc.aux = newS[(size_t)tc.aux]; tc.nn *= turn[(size_t)a] * turn[(size_t)b];
      const std::pair<int, int> key{std::min(newS[(size_t)a], newS[(size_t)b]), std::max(newS[(size_t)a], newS[(size_t)b])};
      const auto it = sp.touch.find(key);
      if (it != sp.touch.end() && (it->second.aux != tc.aux || it->second.nn != tc.nn || it->second.only != tc.only)) throw refuse("flush faces: two tangent edges come to lie on one pair of surfaces with different auxiliary surfaces");
      sp.touch[key] = tc;
    }
  }
  const TbManyRegions many; return tbBuild(sp, opt);  // (faces that come to lie on one surface with one sign are ONE face, in as many parts as they are: tbRingOne is not asked)
}

// The common list of surfaces of two solids: every plane that carries a face of both (or two faces of one) once.
// A curved surface that carries a face of both: the same quadric (quadricOf: exact) - the same cylinder, sphere, cone.
// It is one surface too: the patches of one of the two solids (`prefer`: of which), made longer along its rulings
// where it is an extrusion, so that the faces of both lie on it (a face that does not is refused by tbBuild: its
// edges are not found, or it runs over the free rim of the surface). turn: the sides of the quadric to which the
// normals of the two point, compared (exact). Surfaces of ONE solid on one quadric are put together only where the
// other solid has a face on it too.
struct Common { std::vector<std::vector<BezierPatch>> surfaces; std::vector<int> sA, tA, sB, tB; int shared = 0, curved = 0, aux = 0; };  // (aux: the planes that are the auxiliary plane of a tangent edge of one solid and a plane of the other)
inline Common commonSurfaces(const TbSolid& A, const TbSolid& B, int prefer0 = 0) {
  const int prefer = prefer0 & 1; const bool again = (prefer0 & 2) != 0;  // (again: the planes of B that are not put together with another, on patches of another size - tbBooleanFlushTry)
  Common cm; const int nA = (int)A.surfaces.size(), nB = (int)B.surfaces.size(), n = nA + nB;
  std::vector<FlatPatch> fl((size_t)n); std::vector<char> face((size_t)n, 0);
  for (const TbFace& F : A.faces) face[(size_t)F.surf] = 1; for (const TbFace& F : B.faces) face[(size_t)(nA + F.surf)] = 1;
  auto patches = [&](int s) -> const std::vector<BezierPatch>& { return s < nA ? A.surfaces[(size_t)s] : B.surfaces[(size_t)(s - nA)]; };
  // (The auxiliary planes of tangent edges - planes without a face - are planes like any other where the OTHER solid has
  //  the same plane: as the auxiliary plane of a tangent edge of its own along the same curve, or with a face on it (a
  //  part that ends where the rounding begins). They are one surface then - with every face of either solid in that
  //  plane -, so that the two tangent edges, or the tangent edge and the other solid's edge, are edges of the same two
  //  surfaces. An auxiliary plane that only its own solid has surfaces in stays apart. GEONEL_TB_NOAUX: all stay apart, as before.)
  const bool auxOn = !std::getenv("GEONEL_TB_NOAUX"); std::vector<char> aux((size_t)n, 0);
  if (auxOn) { for (const auto& kv : A.touch) if (kv.second.aux >= 0 && kv.second.aux < nA && !face[(size_t)kv.second.aux]) aux[(size_t)kv.second.aux] = 1; for (const auto& kv : B.touch) if (kv.second.aux >= 0 && kv.second.aux < nB && !face[(size_t)(nA + kv.second.aux)]) aux[(size_t)(nA + kv.second.aux)] = 1; }
  for (int s = 0; s < n; ++s) if ((face[(size_t)s] || aux[(size_t)s]) && patches(s).size() == 1) { fl[(size_t)s] = flatPatch(patches(s)[0]); if (fl[(size_t)s].orient == 0) fl[(size_t)s].flat = false; }
  std::vector<int> lead((size_t)n), turn((size_t)n, 1), members((size_t)n, 1); std::vector<char> withAux((size_t)n, 0);
  auto onePlane = [&](int l, int s) { const FlatPatch &a = fl[(size_t)l], &b = fl[(size_t)s]; return isZero(cross(a.n, b.n)) && dot(a.n, fromH(patches(s)[0].h[0])) == a.d; };
  for (int s = 0; s < n; ++s) { lead[(size_t)s] = s; if (!fl[(size_t)s].flat || aux[(size_t)s]) continue;
    for (int l = 0; l < s; ++l) { if (!fl[(size_t)l].flat || aux[(size_t)l] || lead[(size_t)l] != l) continue;
      if (!onePlane(l, s)) continue;
      const FlatPatch &a = fl[(size_t)l], &b = fl[(size_t)s];
      lead[(size_t)s] = l; turn[(size_t)s] = a.orient * b.orient * dot(a.n, b.n).sign(); ++members[(size_t)l]; if (l < nA && s >= nA) ++cm.shared; break; } }
  { std::vector<char> seen((size_t)n, 0);
    for (int s = 0; s < n; ++s) { if (!aux[(size_t)s] || !fl[(size_t)s].flat || seen[(size_t)s]) continue;
      // (all the surfaces in the plane of s: the auxiliary ones, and the group of those with a face. One surface where both solids are among them.)
      std::vector<int> auxs; int L = -1; bool inA = false, inB = false;
      for (int m = 0; m < n; ++m) { if (!fl[(size_t)m].flat || !onePlane(s, m)) continue; if (aux[(size_t)m]) { auxs.push_back(m); seen[(size_t)m] = 1; } else if (lead[(size_t)m] == m) L = m; (m < nA ? inA : inB) = true; }
      if (!inA || !inB) continue;
      const int lx = L >= 0 ? L : auxs[0]; const FlatPatch& a = fl[(size_t)lx];
      for (int m : auxs) { if (m == lx) continue; const FlatPatch& b = fl[(size_t)m]; lead[(size_t)m] = lx; turn[(size_t)m] = a.orient * b.orient * dot(a.n, b.n).sign(); ++members[(size_t)lx]; }
      withAux[(size_t)lx] = 1; } }
  // ---- the curved surfaces: the same quadric, with a face of each solid
  std::vector<TbQuadric> qd((size_t)n); std::map<int, int> baseOf;  // (lead -> the member whose patches are taken)
  if (!std::getenv("GEONEL_TB_NOCURVED")) {
    for (int s = 0; s < n; ++s) if (face[(size_t)s] && !patches(s).empty() && !flatPatch(patches(s)[0]).flat) qd[(size_t)s] = quadricOf(patches(s));
    std::vector<char> done((size_t)n, 0);
    for (int s = 0; s < n; ++s) { if (!qd[(size_t)s].ok || done[(size_t)s]) continue;
      std::vector<int> grp; for (int m = s; m < n; ++m) if (qd[(size_t)m].ok && !done[(size_t)m] && qd[(size_t)m].c == qd[(size_t)s].c) { grp.push_back(m); done[(size_t)m] = 1; }
      if (grp.front() >= nA || grp.back() < nA) continue;  // (of one solid only)
      int base = grp.front(); if (prefer == 1) for (int m : grp) if (m >= nA) { base = m; break; }
      std::vector<int> sd; bool ok = true; for (int m : grp) { sd.push_back(sideOfQuadric(qd[(size_t)s], patches(m))); if (sd.back() == 0) ok = false; }
      if (!ok) continue;
      const int sb = sideOfQuadric(qd[(size_t)s], patches(base));
      for (size_t k = 0; k < grp.size(); ++k) { lead[(size_t)grp[k]] = s; turn[(size_t)grp[k]] = sd[k] * sb; }
      members[(size_t)s] = (int)grp.size(); baseOf[s] = base; ++cm.curved;
    }
  }
  // the list: the surfaces of A in their places (one that is put on another keeps its place, without a face), then those of B that are not put on another
  std::vector<int> place((size_t)n, -1);
  for (int s = 0; s < nA; ++s) { place[(size_t)s] = s; cm.surfaces.push_back(A.surfaces[(size_t)s]); }
  for (int s = nA; s < n; ++s) if (lead[(size_t)s] == s) { place[(size_t)s] = (int)cm.surfaces.size(); cm.surfaces.push_back(B.surfaces[(size_t)(s - nA)]); }
  // (a plane that is the auxiliary surface of a tangent edge comes after every other surface: one half of a tangent edge is an edge of its face's surface and, second, the auxiliary one - tb.hpp)
  for (int s = 0; s < n; ++s) if (lead[(size_t)s] == s && withAux[(size_t)s]) { place[(size_t)s] = (int)cm.surfaces.size(); cm.surfaces.push_back(patches(s)); ++cm.aux; }
  double fbLo[3] = {1e300, 1e300, 1e300}, fbHi[3] = {-1e300, -1e300, -1e300}; const bool fbA = tbb_detail::tbFacesBox(A, fbLo, fbHi), fbB = tbb_detail::tbFacesBox(B, fbLo, fbHi), facesBox = fbA && fbB;
  for (int s = 0; s < n; ++s) { if (lead[(size_t)s] != s || members[(size_t)s] < 2) continue;
    // one patch for this plane (a curved surface: round all its patches)
    double a[3] = {1e300, 1e300, 1e300}, b[3] = {-1e300, -1e300, -1e300};
    // (an auxiliary plane is as large as whoever made it chose; here it is to hold the faces in its plane and the tangent edges, which lie within the box of the patches of the surfaces with a face)
    // (a plane: round the faces of the two solids - tbFacesBox, tb_boolean.hpp, and why -, not round the patches the plane had)
    const auto bo = baseOf.find(s);
    if (facesBox && bo == baseOf.end()) for (int k = 0; k < 3; ++k) { a[k] = fbLo[k]; b[k] = fbHi[k]; }
    else for (int m = 0; m < n; ++m) if (withAux[(size_t)s] ? (face[(size_t)m] && (lead[(size_t)m] == s || !fl[(size_t)m].flat)) : lead[(size_t)m] == s) for (const BezierPatch& bp : patches(m)) for (const H4& c : bp.h) { const double w = c[3].toDouble(); for (int k = 0; k < 3; ++k) { a[k] = std::min(a[k], c[(size_t)k].toDouble() / w); b[k] = std::max(b[k], c[(size_t)k].toDouble() / w); } }
    if (bo != baseOf.end()) {  // (a curved surface: the patches of one of the solids, long enough for the faces of all)
      std::vector<BezierPatch> P = patches(bo->second); lengthen(P, a, b, s); cm.surfaces[(size_t)place[(size_t)s]] = P; continue; }
    const double reach = 0.5 * std::sqrt((b[0] - a[0]) * (b[0] - a[0]) + (b[1] - a[1]) * (b[1] - a[1]) + (b[2] - a[2]) * (b[2] - a[2]));
    const FlatPatch& f = fl[(size_t)s];
    cm.surfaces[(size_t)place[(size_t)s]] = {tbPlane(f.n * Q(f.orient), f.d * Q(f.orient), V3(Q::fromDouble(0.5 * (a[0] + b[0])), Q::fromDouble(0.5 * (a[1] + b[1])), Q::fromDouble(0.5 * (a[2] + b[2]))), reach, 19 + 5 * s)};
  }
  if (again) for (int s = nA; s < n; ++s) { if (lead[(size_t)s] != s || members[(size_t)s] != 1 || patches(s).size() != 1) continue; const FlatPatch f = flatPatch(patches(s)[0]); if (!f.flat || f.orient == 0) continue;
    double a[3] = {1e300, 1e300, 1e300}, b[3] = {-1e300, -1e300, -1e300};
    for (const H4& c : patches(s)[0].h) { const double w = c[3].toDouble(); for (int k = 0; k < 3; ++k) { a[k] = std::min(a[k], c[(size_t)k].toDouble() / w); b[k] = std::max(b[k], c[(size_t)k].toDouble() / w); } }
    const double reach = 0.5 * std::sqrt((b[0] - a[0]) * (b[0] - a[0]) + (b[1] - a[1]) * (b[1] - a[1]) + (b[2] - a[2]) * (b[2] - a[2])), sh = reach * (3 + s % 5) / 61.0;
    cm.surfaces[(size_t)place[(size_t)s]] = {tbPlane(f.n * Q(f.orient), f.d * Q(f.orient), V3(Q::fromDouble(0.5 * (a[0] + b[0]) + sh), Q::fromDouble(0.5 * (a[1] + b[1]) - sh * 0.5), Q::fromDouble(0.5 * (a[2] + b[2]) + sh * 0.25)), reach * (1 + (5 + s % 7) / 53.0), 31 + 7 * s)}; }
  for (int s = 0; s < n; ++s) { const int p = place[(size_t)lead[(size_t)s]]; if (s < nA) { cm.sA.push_back(p); cm.tA.push_back(turn[(size_t)s]); } else { cm.sB.push_back(p); cm.tB.push_back(turn[(size_t)s]); } }
  return cm;
}

inline int ix(int side) { return side > 0 ? 1 : 0; }
struct Quad { int q[2][2]; };  // [side of the first surface][side of the second]: 1 in the solid, 0 not (index 0: against the normal, 1: the side the normal points to)
struct Kind { int k = 0; Quad q{}; int e = -1; };  // 0: neither (the same in all four quadrants), 1: an edge of the solid, 2: in a face on the first surface, 3: in a face on the second, 4: one half of a tangent edge
struct Cross { XCurve cv; std::map<std::array<int, 3>, int> stepChain; std::vector<std::array<int, 2>> edgeOf; std::map<int, FaceStatus> fs; };

struct Flush : Mix {
  std::vector<std::vector<std::pair<int, int>>> at;  // per vertex: the edges through it (edge; 0 it starts there, 1 it passes, 2 it ends there)
  std::vector<char> vertexOfPart[2];                 // per vertex: a vertex of A, of B
  std::vector<char> hasF[2]; std::map<int, std::vector<int>> facesOn;
  std::map<std::array<int, 6>, std::vector<int>> byKey; std::set<std::array<int, 6>> searched; std::set<std::array<int, 5>> queued;
  std::map<std::pair<int, int>, Cross> X;

  bool flatS(int s) const { return W.surfaces[(size_t)s].size() == 1 && flatPatch(W.surfaces[(size_t)s][0]).flat; }
  // ---- points of four or more planes (corners): docs/DESIGN.md, "頂点を通る配置".
  // A vertex of three planes is a rational point, known exactly: two such vertices are one point exactly when their
  // points are equal. All the vertices at one point are a class; a curve of two planes through the point has ONE of
  // them as its node there (repOn: two nodes at one place cannot be put on a curve), and every edge ends in the node
  // of its own curve. What is asked at such a point is asked of the class (cornerStatus), never of one vertex alone.
  std::map<int, FlatPatch> flatP; std::vector<int> ptId; std::vector<V3> pts; std::map<V3, int, V3Less> ptAt; std::vector<std::vector<int>> ptV;
  std::map<std::array<int, 3>, int> repOn;   // {i, j, point}: the vertex that is the node of the curve of the planes i < j at that point
  std::vector<int> cls, clsRep, clsPt; std::vector<std::set<int>> clsS; std::vector<std::vector<std::pair<int, int>>> atC; std::vector<char> forced; bool cornersOn = true;
  const FlatPatch* plane(int s) { auto it = flatP.find(s); if (it == flatP.end()) { FlatPatch f; if (W.surfaces[(size_t)s].size() == 1) f = flatPatch(W.surfaces[(size_t)s][0]); if (f.orient == 0) f.flat = false; it = flatP.emplace(s, f).first; } return it->second.flat ? &it->second : nullptr; }
  // the exact point of a vertex of three planes (its number in pts), -1 for any other vertex. Proved to be the vertex:
  // the point of the three planes, inside the boxes in which the vertex is the only common point of its patches.
  int pointOfVertex(int v) {
    if (!cornersOn) return -1;
    if ((size_t)v >= ptId.size()) ptId.resize((size_t)v + 1, -2);
    if (ptId[(size_t)v] != -2) return ptId[(size_t)v];
    const TbVertex& V = W.vertices[(size_t)v]; const FlatPatch* f[3]; for (int k = 0; k < 3; ++k) if (!(f[k] = plane(V.s[k]))) return ptId[(size_t)v] = -1;
    const Q det = dot(f[0]->n, cross(f[1]->n, f[2]->n)); if (det.sign() == 0) return ptId[(size_t)v] = -1;
    const V3 X = (cross(f[1]->n, f[2]->n) * f[0]->d + cross(f[2]->n, f[0]->n) * f[1]->d + cross(f[0]->n, f[1]->n) * f[2]->d) * (Q(1) / det);
    for (int k = 0; k < 3; ++k) if (!pointInPatchBox(W.surfaces[(size_t)V.s[k]][(size_t)V.p[k]], X, V.pt.unique[2 * k], V.pt.unique[2 * k + 1])) throw BoolError("internal", "trimmed B-rep: a vertex of three planes that is not their point");
    auto it = ptAt.find(X); if (it == ptAt.end()) { it = ptAt.emplace(X, (int)pts.size()).first; pts.push_back(X); ptV.emplace_back(); }
    ptV[(size_t)it->second].push_back(v); return ptId[(size_t)v] = it->second;
  }
  // ---- a corner of one of the two solids with a curved surface among its surfaces (2026-12-20; docs/DESIGN.md,
  // "曲面を含む角"): a cone or a sphere and three or more planes through one point. The solid knows the point X exactly
  // (TbCorner::X, a rational point) and holds one vertex for each of some triples of the corner's surfaces. Here it is
  // proved again that each of those vertices IS X (X lies on each of the vertex's three patches, inside the box in
  // which the vertex is their only common point: pointInPatchBox, exact), so they are one point - by an equality of
  // rational points, never by boxes that overlap. Round X every surface of the corner is, to first order, its tangent
  // plane: a plane's own normal, or the gradient of the quadric at X (rational; not zero - the apex of a cone is
  // refused), turned to the side the patch's normal X_u x X_v points to. Three such normals with a determinant that
  // is not zero: the curve of two of the surfaces leaves X to a strict side of the third (the derivative of the
  // third's equation along the curve is that determinant, up to a positive factor) - the signs cornerStatus asks for.
  // The side to which a curved surface's normal is turned is checked against the vertices: det(N, N, N) of every
  // vertex of the corner, proved where the vertex was made (TbVertex::det), must be the sign of the determinant of
  // the rational normals, and every curved surface must be in a vertex whose other two normals are known.
  // A corner for which any of this is not so is not taken as a point (as before: refused where two of its vertices
  // come to lie on one curve).
  std::map<int, int> cornerPt; std::set<int> curvedPt;  // cornerPt: a vertex (not of three planes) of such a corner -> its point; curvedPt: those points
  struct QuadS { TbQuadric q; int side = 0; }; std::map<int, QuadS> quadS; bool curvedOn = true;
  int ptOf(int v) { const int p = pointOfVertex(v); if (p >= 0) return p; const auto it = cornerPt.find(v); return it == cornerPt.end() ? -1 : it->second; }
  // the normal of the surface s at the rational point X of it, as the patch's own normal points (exact). false: not known
  bool normalAtX(int s, const V3& X, V3& n) {
    if (const FlatPatch* f = plane(s)) { n = f->n * Q(f->orient); return true; }
    auto it = quadS.find(s);
    if (it == quadS.end()) { QuadS z; z.q = quadricOf(W.surfaces[(size_t)s]); if (z.q.ok) z.side = sideOfQuadric(z.q, W.surfaces[(size_t)s]); it = quadS.emplace(s, z).first; }
    const QuadS& z = it->second; if (!z.q.ok || z.side == 0) return false;
    Q val = z.q.c[9]; { const Q m[9] = {X[0] * X[0], X[1] * X[1], X[2] * X[2], X[0] * X[1], X[0] * X[2], X[1] * X[2], X[0], X[1], X[2]}; for (int k = 0; k < 9; ++k) val = val + z.q.c[(size_t)k] * m[k]; }
    if (val.sign() != 0) return false;  // (X is not on the quadric)
    n = quadricGrad(z.q, X) * Q(z.side); return !isZero(n);
  }
  int detAtX(const V3& X, const int s[3]) { V3 n[3]; for (int k = 0; k < 3; ++k) if (!normalAtX(s[k], X, n[k])) return 0; return dot(n[0], cross(n[1], n[2])).sign(); }
  int detAt(int pt, const int s[3]) { return curvedPt.count(pt) ? detAtX(pts[(size_t)pt], s) : planeDet(s); }
  // The exact point X of a corner of one of the two solids as they were given (TbCorner::X), and the vertices of W
  // that may be at it (`near`: chosen by doubles, which decide nothing): those proved to be X are taken as one point
  // when all of the above is proved, and when no other vertex is one point with them by the books (`same`).
  std::vector<V3> cornerX; std::map<int, std::set<int>> pinnedAt; double extent = 0; std::vector<std::array<double, 3>> oldAt;  // pinnedAt: per point, the surfaces whose normal there is checked against a vertex
  void noteCorner(const V3& X, const std::vector<int>& near) {
    if (!cornersOn || !curvedOn) return;
    const bool dbg = std::getenv("GEONEL_TBDBG") != nullptr; auto no = [&](const char* why) { if (dbg) std::printf("dbg: flush: the corner at (%.12g %.12g %.12g), %zu vertices near it, is not taken as one point: %s%c", X[0].toDouble(), X[1].toDouble(), X[2].toDouble(), near.size(), why, 10); };
    std::set<int> known, all, classes; std::vector<int> open; bool curved = false;
    try {
      for (int v : near) { const TbVertex& V = W.vertices[(size_t)v]; bool in = true;
        for (int k = 0; k < 3 && in; ++k) if (!pointInPatchBox(W.surfaces[(size_t)V.s[k]][(size_t)V.p[k]], X, V.pt.unique[2 * k], V.pt.unique[2 * k + 1])) in = false;
        if (!in) continue;
        if (V.det == 0 || detAtX(X, V.s) != V.det) { no("the normals of its surfaces there are not known, or two of the surfaces touch (the apex of a cone, a surface that is no quadric)"); return; }
        open.push_back(v); classes.insert(W.same[(size_t)v]); for (int k = 0; k < 3; ++k) { all.insert(V.s[k]); if (!plane(V.s[k])) curved = true; } }
    } catch (const BoolError& e) { if (e.stage == "internal") throw; no(e.what()); return; }
    if (!curved || all.size() < 4) return;  // (planes only: pointOfVertex, as before)
    { std::set<int> in(open.begin(), open.end()); for (int v = 0; v < (int)W.vertices.size(); ++v) if (classes.count(W.same[(size_t)v]) && !in.count(v)) { no("a vertex that is one point with them by the books is not proved to be the point"); return; } }
    for (int s : all) if (plane(s)) known.insert(s);
    for (bool more = true; more;) { more = false;
      for (int v : open) { const TbVertex& V = W.vertices[(size_t)v]; int un = 0, which = -1; for (int k = 0; k < 3; ++k) if (!known.count(V.s[k])) { ++un; which = V.s[k]; }
        if (un == 1) { known.insert(which); more = true; } } }
    if (known.size() != all.size()) { no("the side of a curved surface's normal is not fixed by a vertex with two known surfaces"); return; }
    auto it = ptAt.find(X); if (it == ptAt.end()) { it = ptAt.emplace(X, (int)pts.size()).first; pts.push_back(X); ptV.emplace_back(); }
    const int id = it->second;
    for (int v : open) { const int p = pointOfVertex(v);
      if (p >= 0) { if (p != id) throw BoolError("internal", "trimmed B-rep: a vertex of three planes at a corner is another point than the corner's"); continue; }
      if (cornerPt.emplace(v, id).second) ptV[(size_t)id].push_back(v); }
    curvedPt.insert(id); pinnedAt[id].insert(all.begin(), all.end());
    if (std::getenv("GEONEL_TBDBG")) std::printf("dbg: flush: a corner with a curved surface at (%.12g %.12g %.12g): %zu vertices, %zu surfaces - one point%c", X[0].toDouble(), X[1].toDouble(), X[2].toDouble(), open.size(), all.size(), 10);
  }
  void noteCorners() {
    if (!cornersOn || !curvedOn) return;
    Ctx CW(W); std::vector<std::array<double, 3>> at_; for (const TbVertex& V : W.vertices) at_.push_back(pointOf(CW, V));
    { double lo[3] = {1e300, 1e300, 1e300}, hi[3] = {-1e300, -1e300, -1e300}; for (const auto& a : at_) for (int k = 0; k < 3; ++k) { lo[k] = std::min(lo[k], a[(size_t)k]); hi[k] = std::max(hi[k], a[(size_t)k]); } for (int k = 0; k < 3; ++k) extent = std::max(extent, hi[k] - lo[k]); }
    oldAt = at_;
    std::set<V3, V3Less> done;
    for (const V3& X : cornerX) { if (!done.insert(X).second) continue; const double x[3] = {X[0].toDouble(), X[1].toDouble(), X[2].toDouble()}; std::vector<int> near;
      for (size_t v = 0; v < at_.size(); ++v) { double d = 0; for (int k = 0; k < 3; ++k) d = std::max(d, std::fabs(at_[v][(size_t)k] - x[k])); if (d <= 1e-6 * extent) near.push_back((int)v); }
      noteCorner(X, near); }
  }
  // A point of three surfaces, not all planes, found where an edge is cut (triple): is it a point that is known
  // exactly - a vertex of three planes, or a corner? (A cone of one solid through a vertex of planes of the other;
  // a plane of one solid through a corner of the other.) Proved as for a corner: the known point X lies on each of
  // the vertex's three patches inside the box in which the vertex is their only common point, the determinant of the
  // rational normals at X is the vertex's own, and at most one of its surfaces has a normal not yet checked there.
  // Not proved: nothing is done (the vertex is a point of its own, and refused where it cannot be told apart).
  void lateCorner(int v) {
    if (!cornersOn || !curvedOn || ptOf(v) >= 0 || !C) return;
    const TbVertex V = W.vertices[(size_t)v]; const std::array<double, 3> x = pointOf(*C, V);
    // (the vertices of three planes of the two solids near it: their points are known exactly - candidates)
    for (size_t u = 0; u < oldAt.size(); ++u) { double d = 0; for (int k = 0; k < 3; ++k) d = std::max(d, std::fabs(oldAt[u][(size_t)k] - x[(size_t)k])); if (d <= 1e-6 * extent) pointOfVertex((int)u); }
    for (int p = 0; p < (int)pts.size(); ++p) { const V3 X = pts[(size_t)p]; double d = 0; for (int k = 0; k < 3; ++k) d = std::max(d, std::fabs(X[k].toDouble() - x[(size_t)k])); if (d > 1e-6 * extent) continue;
      bool in = true;
      try { for (int k = 0; k < 3 && in; ++k) if (!pointInPatchBox(W.surfaces[(size_t)V.s[k]][(size_t)V.p[k]], X, V.pt.unique[2 * k], V.pt.unique[2 * k + 1])) in = false; } catch (const BoolError& e) { if (e.stage == "internal") throw; in = false; }
      if (!in) continue;
      if (V.det == 0 || detAtX(X, V.s) != V.det) return;
      std::set<int>& pin = pinnedAt[p]; int un = 0; for (int k = 0; k < 3; ++k) if (!plane(V.s[k]) && !pin.count(V.s[k])) ++un;
      if (un > 1) return;
      // (every three of the surfaces known at the point, one of them curved, must have independent normals there: where
      //  two surfaces touch in the point the first order decides nothing - the vertex stays a point of its own, as before)
      { std::set<int> at(V.s, V.s + 3); for (int m : ptV[(size_t)p]) for (int k = 0; k < 3; ++k) at.insert(W.vertices[(size_t)m].s[k]);
        const std::vector<int> a(at.begin(), at.end());
        for (size_t i = 0; i < a.size(); ++i) for (size_t j = i + 1; j < a.size(); ++j) for (size_t k = j + 1; k < a.size(); ++k) { if (plane(a[i]) && plane(a[j]) && plane(a[k])) continue; const int t[3] = {a[i], a[j], a[k]}; if (detAtX(X, t) == 0) return; } }
      cornerPt[v] = p; ptV[(size_t)p].push_back(v); curvedPt.insert(p); for (int k = 0; k < 3; ++k) pin.insert(V.s[k]);
      if (std::getenv("GEONEL_TBDBG")) std::printf("dbg: flush: the new point %d of surfaces %d %d %d is the known point (%.12g %.12g %.12g)%c", v, V.s[0], V.s[1], V.s[2], x[0], x[1], x[2], 10);
      return; }
  }
  // the sign of det(N_a, N_b, N_c) of three planes (their patches' own normals), exact; s rising
  int planeDet(const int s[3]) { const FlatPatch* f[3]; for (int k = 0; k < 3; ++k) if (!(f[k] = plane(s[k]))) return 0; return dot(f[0]->n, cross(f[1]->n, f[2]->n)).sign() * f[0]->orient * f[1]->orient * f[2]->orient; }
  // Leaving a point of the planes x, y and k along the curve of x and y - in its direction (sigma +1) or against it
  // (-1): the side of k one comes to (+1: the side its normal points to). 0: the curve lies in k, or k is x or y.
  int raySide(int pt, int x, int y, int sigma, int k) {
    if (k == x || k == y) return 0; if (x > y) std::swap(x, y);
    TbVertex V; V.s[0] = x; V.s[1] = y; V.s[2] = k; std::sort(V.s, V.s + 3); V.det = detAt(pt, V.s);
    // (three planes: the curve lies in k. With a curved surface among them the first order does not say where the curve goes: refused)
    if (V.det == 0 && curvedPt.count(pt) && !(plane(x) && plane(y) && plane(k))) throw refuse("two of the surfaces through a vertex of four or more surfaces touch there, or the normal of one is not known (not yet)");
    if (V.det == 0) return 0;
    return sigma * crossSign(x, y, V);
  }
  int crep(int v) const { return v >= 0 && (size_t)v < cls.size() && cls[(size_t)v] >= 0 ? clsRep[(size_t)cls[(size_t)v]] : v; }
  int clsOf(int v) const { return v >= 0 && (size_t)v < cls.size() ? cls[(size_t)v] : -1; }
  // a vertex of the three planes t (rising) at the point pt: one that is there, or a new one (exact: flatTriplePoints). -1: none
  int vertexAt(const std::array<int, 3>& t, int pt) {
    for (int m : ptV[(size_t)pt]) { const TbVertex& V = W.vertices[(size_t)m]; if (V.s[0] == t[0] && V.s[1] == t[1] && V.s[2] == t[2]) return m; }
    bool flat3 = true; for (int k = 0; k < 3; ++k) if (!plane(t[(size_t)k])) flat3 = false;
    if (!flat3 && !curvedPt.count(pt)) return -1;
    std::vector<TriplePoint> tp; TbVertex V; for (int k = 0; k < 3; ++k) { V.s[k] = t[(size_t)k]; V.p[k] = 0; }
    if (flat3) { try { if (!flatTriplePoints(W.surfaces[(size_t)t[0]][0], W.surfaces[(size_t)t[1]][0], W.surfaces[(size_t)t[2]][0], tp) || tp.size() != 1) return -1; } catch (const BoolError&) { throw; } catch (const std::runtime_error&) { return -1; } V.pt = tp[0]; }
    else {
      // (a corner with a curved surface: the points of the three patches there - a curved surface on the patch of a vertex
      //  of the corner -, and of them the one that is the corner's point: X on each of the three patches, inside the box
      //  in which the point found is their only common point - exact)
      const V3& X0 = pts[(size_t)pt]; std::vector<int> cand[3];
      for (int k = 0; k < 3; ++k) { if (plane(t[(size_t)k])) { cand[k].push_back(0); continue; }
        for (int m : ptV[(size_t)pt]) { const TbVertex& O = W.vertices[(size_t)m]; for (int q = 0; q < 3; ++q) if (O.s[q] == t[(size_t)k] && std::find(cand[k].begin(), cand[k].end(), O.p[q]) == cand[k].end()) cand[k].push_back(O.p[q]); }
        if (cand[k].empty()) return -1; }
      bool got = false;
      for (int p0 : cand[0]) for (int p1 : cand[1]) for (int p2 : cand[2]) { if (got) break; const int pp[3] = {p0, p1, p2};
        try { tp = tbTriples(tangent, W.surfaces[(size_t)t[0]][(size_t)p0], W.surfaces[(size_t)t[1]][(size_t)p1], W.surfaces[(size_t)t[2]][(size_t)p2], opt); } catch (const BoolError& e) { if (e.stage == "internal") throw; continue; } catch (const std::runtime_error&) { continue; }
        for (const TriplePoint& c : tp) { bool in = true;
          try { for (int k = 0; k < 3 && in; ++k) if (!pointInPatchBox(W.surfaces[(size_t)t[(size_t)k]][(size_t)pp[k]], X0, c.unique[2 * k], c.unique[2 * k + 1])) in = false; } catch (const BoolError& e) { if (e.stage == "internal") throw; in = false; }
          if (in) { for (int k = 0; k < 3; ++k) V.p[k] = pp[k]; V.pt = c; got = true; break; } } }
      if (!got) return -1;
    }
    V.det = vertexDet(*C, V);
    const int id = newVertex(V, false); vertexOfPart[0].push_back(0); vertexOfPart[1].push_back(0); if (at.size() < W.vertices.size()) at.resize(W.vertices.size());
    if (!flat3) { if (V.det != detAt(pt, V.s)) throw BoolError("internal", "trimmed B-rep: the determinant of a vertex at a corner is not that of the normals there"); cornerPt[id] = pt; ptV[(size_t)pt].push_back(id); }
    if (ptOf(id) != pt) throw BoolError("internal", "trimmed B-rep: the point of three planes at a corner is another point");
    if (!cls.empty()) { cls.resize(W.vertices.size(), -1); forced.resize(W.vertices.size(), 0); const int K = cls[(size_t)ptV[(size_t)pt][0]]; cls[(size_t)id] = K; if (K >= 0) { W.same[(size_t)id] = W.same[(size_t)clsRep[(size_t)K]]; for (int k = 0; k < 3; ++k) clsS[(size_t)K].insert(V.s[k]); } }
    return id;
  }
  // The classes, when every edge has been traced through every point on it: a point with two or more vertices, or with
  // one vertex and a fourth plane with a face through it (exact; doubles only say which planes are far from the point).
  void corners() {
    cls.assign(W.vertices.size(), -1); forced.assign(W.vertices.size(), 0); if (!cornersOn) return;
    for (int v = 0; v < (int)W.vertices.size(); ++v) if (v < oldV || !at[(size_t)v].empty()) pointOfVertex(v);
    struct PD { int s; double n[3], d, scale; }; std::vector<PD> pd;
    for (int s = 0; s < (int)W.surfaces.size(); ++s) { if (!(hasF[0][(size_t)s] || hasF[1][(size_t)s])) continue; const FlatPatch* f = plane(s); if (!f) continue; PD x; x.s = s; x.d = f->d.toDouble(); x.scale = std::fabs(x.d); for (int k = 0; k < 3; ++k) { x.n[k] = f->n[k].toDouble(); x.scale += std::fabs(x.n[k]); } pd.push_back(x); }
    for (int p = 0; p < (int)pts.size(); ++p) {
      std::set<int> ss; for (int m : ptV[(size_t)p]) for (int k = 0; k < 3; ++k) ss.insert(W.vertices[(size_t)m].s[k]);
      const V3& X = pts[(size_t)p]; const double x[3] = {X[0].toDouble(), X[1].toDouble(), X[2].toDouble()}, xs = 1 + std::fabs(x[0]) + std::fabs(x[1]) + std::fabs(x[2]);
      for (const PD& q : pd) { if (ss.count(q.s)) continue; if (std::fabs(q.n[0] * x[0] + q.n[1] * x[1] + q.n[2] * x[2] - q.d) > 1e-9 * q.scale * xs) continue;
        const FlatPatch* f = plane(q.s); if (dot(f->n, X) != f->d) continue;
        if (pointInPatchBox(W.surfaces[(size_t)q.s][0], X, Iv{0.0, 1.0}, Iv{0.0, 1.0})) ss.insert(q.s); }
      if (ss.size() < 4) continue;
      // (a corner with a curved surface: any other curved surface with a face that passes through the point is refused -
      //  exact for a quadric, its equation at the point; a patch of any other surface by pointOnPatchExact, asked only
      //  where the patch's box holds the point. Planes through it are in `ss` by now.)
      if (curvedPt.count(p)) for (int s = 0; s < (int)W.surfaces.size(); ++s) { if (ss.count(s) || !(hasF[0][(size_t)s] || hasF[1][(size_t)s]) || plane(s)) continue;
        const char* const no = "a curved surface through a vertex of four or more surfaces of which one is curved (not yet)";
        V3 n; normalAtX(s, X, n); const QuadS& z = quadS.at(s);
        if (z.q.ok) { Q val = z.q.c[9]; const Q m[9] = {X[0] * X[0], X[1] * X[1], X[2] * X[2], X[0] * X[1], X[0] * X[2], X[1] * X[2], X[0], X[1], X[2]}; for (int k = 0; k < 9; ++k) val = val + z.q.c[(size_t)k] * m[k]; if (val.sign() != 0) continue; }
        for (size_t q = 0; q < W.surfaces[(size_t)s].size(); ++q) { const auto& b = box[(size_t)s][q]; bool in = true; for (int k = 0; k < 3; ++k) { const double w = 1e-9 * (1 + std::fabs(b[(size_t)k]) + std::fabs(b[(size_t)k + 3])); if (x[k] < b[(size_t)k] - w || x[k] > b[(size_t)k + 3] + w) in = false; }
          if (!in) continue;
          std::vector<Pt2> on; try { on = pointOnPatchExact(W.surfaces[(size_t)s][q], toH(X, Q(1))); } catch (const BoolError& e) { if (e.stage == "internal") throw; throw refuse(no); } catch (const std::runtime_error&) { throw refuse(no); }
          if (!on.empty()) throw refuse(no); } }
      const int K = (int)clsRep.size(); int r = ptV[(size_t)p][0]; for (int m : ptV[(size_t)p]) r = std::min(r, m);
      std::vector<std::pair<int, int>> all;
      for (int m : ptV[(size_t)p]) { cls[(size_t)m] = K;
        if (W.same[(size_t)m] != m && ptOf(W.same[(size_t)m]) != p) throw refuse("the end of a tangent edge at a point of four or more planes (not yet)");
        if ((size_t)m < at.size()) for (const auto& er : at[(size_t)m]) { if (twinOf(er.first) >= 0) throw refuse("a tangent edge through a point of four or more planes (not yet)"); all.push_back(er); } }
      for (int v = 0; v < (int)W.vertices.size(); ++v) if (W.same[(size_t)v] != v && cls[(size_t)v] < 0 && cls[(size_t)W.same[(size_t)v]] == K) throw refuse("the end of a tangent edge at a point of four or more planes (not yet)");
      for (int m : ptV[(size_t)p]) W.same[(size_t)m] = r;
      clsRep.push_back(r); clsPt.push_back(p); clsS.push_back(ss); atC.push_back(all);
    }
    // (a corner with a curved surface: every curve through it is cut there - at its one node of that point, whether an
    //  edge ends in that vertex or not: what a face is along the curve can change in the corner)
    for (const auto& kv : repOn) if (curvedPt.count(kv.first[2]) && kv.second >= 0 && (size_t)kv.second < forced.size() && cls[(size_t)kv.second] >= 0) forced[(size_t)kv.second] = 1;
  }
  // The curves of two surfaces of a corner with a curved surface that are there (the solids' own: of their edges) and
  // have no vertex of the corner on them: a vertex of the two and a third surface of the corner is made (vertexAt:
  // proved to be the corner's point) and put on the curve, so that the curve is cut in the corner.
  void cornerNodes() {
    for (int p : std::set<int>(curvedPt)) {
      std::set<int> ss; for (int m : ptV[(size_t)p]) for (int k = 0; k < 3; ++k) ss.insert(W.vertices[(size_t)m].s[k]);
      for (int i : ss) for (int j : ss) { if (i >= j || !W.pairs.count({i, j}) || repOn.count({i, j, p})) continue;
        bool have = false; for (int m : ptV[(size_t)p]) { const TbVertex& V = W.vertices[(size_t)m]; if ((V.s[0] == i || V.s[1] == i || V.s[2] == i) && (V.s[0] == j || V.s[1] == j || V.s[2] == j)) have = true; }
        if (have) continue;  // (ensureOn has seen it: on the curve, or its patches are not those of the curve)
        // (is the curve traced on patches that hold the point at all? by the patches of the corner's vertices)
        const TbPair& pr = *W.pairs.at({i, j}); std::set<int> pi, pj; for (int m : ptV[(size_t)p]) { const TbVertex& V = W.vertices[(size_t)m]; for (int k = 0; k < 3; ++k) { if (V.s[k] == i) pi.insert(V.p[k]); if (V.s[k] == j) pj.insert(V.p[k]); } }
        bool onI = false, onJ = false; for (int a : pr.pa) if (pi.count(a)) onI = true; for (int b : pr.pb) if (pj.count(b)) onJ = true;
        if (!onI || !onJ) continue;
        int got = -1; for (int z : ss) { if (got >= 0) break; if (z == i || z == j) continue; std::array<int, 3> t{i, j, z}; std::sort(t.begin(), t.end()); if (detAt(p, t.data()) == 0) continue; got = vertexAt(t, p); }
        if (got < 0) throw refuse("the curve of two surfaces through a vertex of four or more surfaces of which one is curved: no third surface there gives the point on it");
        ensureOn(got); } }
  }
  // Where the curve of the planes cv.i and cv.j, leaving a corner (in its direction: end 0; against it: end 1), lies
  // for the face f on one of the two: 1 inside, 0 outside, -1 the face has no edge at the corner (nothing changes
  // for it there). The face has two edges there (refused otherwise: it touches itself), each with the side of its
  // other plane on which the face lies; the curve leaves to one side of each of the two planes. Where both say the
  // same, that is it (the face is, near the point, the part of its plane on those sides of both - a corner of less
  // than two right angles - or on those sides of either: both in is in, both out is out, either way). Where they
  // differ, the corner decides: less than a straight angle (the one edge lies on the face's side of the other's
  // plane): outside; more: inside. Every sign is that of a determinant of three rational normals.
  int cornerStatus(int f, const XCurve& cv, int end, int v) {
    const int K = cls[(size_t)v], s = W.faces[(size_t)f].surf, sigma = end ? -1 : 1;
    struct HE { int e, k, dir, sd; bool own; }; std::vector<HE> H;
    for (const auto& er : atC[(size_t)K]) { const int sd = sideIn(f, er.first); if (!sd) continue; const TbEdge& e = W.edges[(size_t)er.first]; const int k = otherSurface(e, s); const bool own = e.si == cv.i && e.sj == cv.j;
      if (er.second != 2) H.push_back(HE{er.first, k, 1, sd, own}); if (er.second != 0) H.push_back(HE{er.first, k, -1, sd, own}); }
    if (H.empty()) return -1;
    if (H.size() != 2) throw refuse("a face with " + std::to_string(H.size()) + " edges at a point of four or more planes (the face touches itself there: two are asked)");
    int n = 0, in[2] = {0, 0}, which[2] = {0, 0};
    for (int h = 0; h < 2; ++h) { if (H[(size_t)h].own) { if (H[(size_t)h].dir == sigma) throw BoolError("internal", "trimmed B-rep: a piece of a curve at a corner that is an edge of the face, and not known as one"); continue; }
      const int side = raySide(clsPt[(size_t)K], cv.i, cv.j, sigma, H[(size_t)h].k);
      if (side == 0) throw refuse("a curve leaves a point of four or more planes within the plane of an edge of a face there (three planes through one line: not yet)");
      in[n] = side == H[(size_t)h].sd ? 1 : 0; which[n++] = h; }
    if (n == 0) throw BoolError("internal", "trimmed B-rep: a piece of a curve at a corner between two edges of its own curve");
    // (a corner with a curved surface: the face is, near the point, what its two edges bound in the coordinates their
    //  two other surfaces give on its surface - when the three normals are independent. Edges that touch: refused.)
    if (n == 2 && curvedPt.count(clsPt[(size_t)K]) && H[(size_t)which[0]].k != H[(size_t)which[1]].k) { int t[3] = {s, H[(size_t)which[0]].k, H[(size_t)which[1]].k}; std::sort(t, t + 3);
      if (detAt(clsPt[(size_t)K], t) == 0) throw refuse("two edges of a face touch in a vertex of four or more surfaces of which one is curved (not yet)"); }
    if (n == 1 || in[0] == in[1]) return in[0];
    const HE &h1 = H[(size_t)which[0]], &h2 = H[(size_t)which[1]]; const TbEdge& e1 = W.edges[(size_t)h1.e];
    const int side = raySide(clsPt[(size_t)K], e1.si, e1.sj, h1.dir, h2.k);
    if (side == 0) throw refuse("the two edges of a face at a point of four or more planes lie on one line, and the face is on different sides of it (not a region)");
    return side == h2.sd ? 0 : 1;
  }
  // ---- lines of three or more planes (docs/DESIGN.md, "3 平面が 1 直線を通る配置"). An edge of one solid in the plane
  // of a face of the other, or edges of both on one line between different planes: three or more planes with faces
  // through one line L. The points of three surfaces say nothing along L (three planes round a line have no point of
  // their own), and the four quadrants of ONE pair of planes are not what is round L. Here L is taken as a whole:
  //   cut       at every rational point of it in which a vertex lies that cuts a curve (all of them vertices of three
  //             planes: a curved surface through a point where L is cut is refused);
  //   a face    on a plane of L is, along a piece between two cuts, its edge (on one half of its plane), inside (both
  //             halves) or outside - at a cut from the two edges of the face there, by the signs of determinants of
  //             three rational normals (as cornerStatus), handed on through the cuts where the face has no edge; for a
  //             face with straight edges only also by counting the crossings of a ray from the middle of the piece in
  //             the face's plane with its edges (rational; the two ways must agree, and no edge of the face may meet the
  //             open piece);
  //   a solid   has no half plane of L in its boundary along a piece (then it is asked by the middle of the piece, a
  //             rational point), or two: the 2k half planes of the k planes, in their order round L (exact: signs of
  //             rational determinants), cut the space round the piece in 2k sectors, and the solid is in a sector or
  //             not - from the side its faces look to;
  //   the result is in a sector or not by the operation. No half plane between in and out: nothing there. Two of one
  //             plane: the piece lies within a face. Two of two planes: an edge of the result on the curve of those
  //             two planes, with the sign and the side of each face. More: two parts of the result touch along the
  //             piece - refused.
  // Every number is rational; no box and no search is used for the line itself.
  bool linesOn = false;
  struct LineRes { bool done = false, unknown = false, claimed = false; int i = -1, j = -1; std::array<int, 3> use[2]; std::set<int> within; };
  struct Line { std::vector<int> planes; V3 d, x0; std::vector<int> pt; std::map<int, int> ix;  // pt: the points where it is cut, along d; ix: the place of a point in pt
    std::map<int, std::vector<int>> st, eps;  // per face on a plane of the line, per piece (0: before the first point, q: between the points q - 1 and q, n: after the last): 2 its edge, on the half eps of its plane; 1 inside; 0 outside
    struct Ray { int p, eps; V3 u; }; std::vector<Ray> rays; std::vector<V3> rep; std::map<std::pair<int, int>, int> rayIx;
    std::vector<LineRes> res; };
  std::vector<Line> lines; std::map<std::pair<int, int>, int> lineOf;
  V3 Nn(int s) { const FlatPatch* f = plane(s); if (!f) throw BoolError("internal", "trimmed B-rep: the normal of a surface that is not a plane"); return f->n * Q(f->orient); }
  static bool lineHas(const Line& L, int s) { return std::binary_search(L.planes.begin(), L.planes.end(), s); }
  const Line* lineOfCurve(int i, int j) const { const auto it = lineOf.find({std::min(i, j), std::max(i, j)}); return it == lineOf.end() ? nullptr : &lines[(size_t)it->second]; }
  // The lines, when every curve is made (X): of the curves of two planes with faces, those that lie in a third.
  void findLines() {
    if (!linesOn) return;
    std::map<std::vector<int>, int> known;
    for (const auto& kv : X) {
      const int i = kv.first.first, j = kv.first.second; const FlatPatch *fi = plane(i), *fj = plane(j); if (!fi || !fj) continue;
      if (!(hasF[0][(size_t)i] || hasF[1][(size_t)i]) || !(hasF[0][(size_t)j] || hasF[1][(size_t)j])) continue;
      const V3 c = cross(fi->n, fj->n); const Q cc = dot(c, c); if (cc.sign() == 0) continue;
      Line L; L.d = cross(Nn(j), Nn(i)); L.x0 = cross(fj->n * fi->d - fi->n * fj->d, c) * (Q(1) / cc);
      if (dot(fi->n, L.x0) != fi->d || dot(fj->n, L.x0) != fj->d) throw BoolError("internal", "trimmed B-rep: the point of the line of two planes is not in them");
      for (int s = 0; s < (int)W.surfaces.size(); ++s) { if (!(hasF[0][(size_t)s] || hasF[1][(size_t)s])) continue; const FlatPatch* f = plane(s); if (f && dot(f->n, L.d).sign() == 0 && dot(f->n, L.x0) == f->d) L.planes.push_back(s); }
      if (L.planes.size() < 3) continue;
      auto it = known.find(L.planes); if (it == known.end()) { it = known.emplace(L.planes, (int)lines.size()).first; lines.push_back(L); }
      lineOf[kv.first] = it->second;
    }
    for (Line& L : lines) {
      const FlatPatch *f0 = plane(L.planes[0]), *f1 = plane(L.planes[1]); std::vector<std::pair<Q, int>> on;
      for (int p = 0; p < (int)pts.size(); ++p) { const V3& P = pts[(size_t)p]; if (dot(f0->n, P) != f0->d || dot(f1->n, P) != f1->d) continue;
        if (curvedPt.count(p)) throw refuse("a line of three or more planes through a vertex of four or more surfaces of which one is curved (not yet)");
        bool cutHere = false; for (int v : ptV[(size_t)p]) if ((size_t)v < at.size() && stop(v)) cutHere = true;
        if (cutHere) on.push_back({dot(L.d, P), p}); }
      std::sort(on.begin(), on.end(), [](const std::pair<Q, int>& a, const std::pair<Q, int>& b) { return a.first < b.first; });
      for (const auto& o : on) { L.ix[o.second] = (int)L.pt.size(); L.pt.push_back(o.second); }
      L.res.resize(L.pt.size() + 1);
      // the half planes in their order round the line, and a direction within every sector (between a half plane and the next: less than a straight angle, as every plane has two halves)
      for (int p : L.planes) for (int e : {1, -1}) L.rays.push_back(Line::Ray{p, e, cross(L.d, Nn(p)) * Q(e)});
      const V3 u0 = L.rays[0].u;
      auto half = [&](const V3& u) { const int c = dot(cross(u0, u), L.d).sign(); return c > 0 || (c == 0 && dot(u0, u).sign() > 0) ? 0 : 1; };
      std::sort(L.rays.begin(), L.rays.end(), [&](const Line::Ray& a, const Line::Ray& b) { const int ha = half(a.u), hb = half(b.u); if (ha != hb) return ha < hb; return dot(cross(a.u, b.u), L.d).sign() > 0; });
      const size_t n = L.rays.size();
      for (size_t k = 0; k < n; ++k) { L.rayIx[{L.rays[k].p, L.rays[k].eps}] = (int)k; L.rep.push_back(L.rays[k].u + L.rays[(k + 1) % n].u);
        if (dot(cross(L.rays[k].u, L.rays[(k + 1) % n].u), L.d).sign() <= 0) throw BoolError("internal", "trimmed B-rep: the half planes round a line are not in order"); }
    }
    for (const auto& kv : lineOf) { const Cross& x = X.at(kv.first); const Line& L = lines[(size_t)kv.second];
      const auto eo = edgesOfPair.find(kv.first); if (eo != edgesOfPair.end()) for (int ei : eo->second) if (twinOf(ei) >= 0) throw refuse("a tangent edge on a line of three or more planes (not yet)");
      for (const Chain& ch : x.cv.ch) { if (ch.closed) throw BoolError("internal", "trimmed B-rep: a closed piece of the line of two planes");
        for (int v : {ch.v0, ch.v1}) { if (v < 0) continue; const int pv = pointOfVertex(v);
          if (pv < 0) throw refuse("a line of three or more planes is cut by a surface that is not a plane (not yet)");
          if (!L.ix.count(pv)) throw BoolError("internal", "trimmed B-rep: a point where the curve of two planes is cut is not on their line"); } } }
  }
  // the pieces of the line that a piece of the curve of two of its planes runs over: lo .. hi - 1 (see Line::st)
  void piecesOver(const Line& L, const XCurve& cv, const Chain& ch, int& lo, int& hi) {
    const int n = (int)L.pt.size(), sg = dot(cross(Nn(cv.j), Nn(cv.i)), L.d).sign();
    const int a = ch.v0 >= 0 ? L.ix.at(pointOfVertex(ch.v0)) : -1, b = ch.v1 >= 0 ? L.ix.at(pointOfVertex(ch.v1)) : -1;
    if (sg == 0 || (a >= 0 && b >= 0 && (a == b || (b > a) != (sg > 0)))) throw BoolError("internal", "trimmed B-rep: a piece of the line of two planes does not run along it as its direction says");
    const int from = sg > 0 ? a : b, to = sg > 0 ? b : a;  // (along d: from the point `from` to the point `to`; -1: from, or to, beyond every point)
    lo = from >= 0 ? from + 1 : 0; hi = to >= 0 ? to + 1 : n + 1;
  }
  struct HalfEdge { int e, k, sd; V3 D; };  // an edge of a face that leaves a point along D; k: its other surface, sd: the side of k on which the face lies
  std::vector<HalfEdge> halfEdges(int f, int p) {
    std::vector<HalfEdge> H; const int s = W.faces[(size_t)f].surf;
    for (int v : ptV[(size_t)p]) { if ((size_t)v >= at.size()) continue;
      for (const auto& er : at[(size_t)v]) { const int sd = sideIn(f, er.first); if (!sd) continue; const TbEdge& e = W.edges[(size_t)er.first];
        const V3 D = cross(Nn(e.sj), Nn(e.si));
        if (er.second != 2) H.push_back(HalfEdge{er.first, otherSurface(e, s), sd, D}); if (er.second != 0) H.push_back(HalfEdge{er.first, otherSurface(e, s), sd, D * Q(-1)}); } }
    return H;
  }
  // Leaving the point p of the line along it (delta +1: along d): where that is for the face f on a plane of the line.
  // 2: along an edge of the face (ed), 1: inside it, 0: outside, -1: the face has no edge at the point.
  int lineInfo(const Line& L, int f, int p, int delta, int& ed) {
    const std::vector<HalfEdge> H = halfEdges(f, p); if (H.empty()) return -1;
    const V3 dir = L.d * Q(delta); int along = -1, nAlong = 0; std::vector<int> oth;
    for (int h = 0; h < (int)H.size(); ++h) { if (lineHas(L, H[(size_t)h].k)) { if (dot(H[(size_t)h].D, dir).sign() > 0) { along = h; ++nAlong; } } else oth.push_back(h); }
    if (nAlong > 1) throw refuse("two edges of a face on one piece of a line of three or more planes (the face overlaps itself)");
    if (nAlong == 1) { ed = H[(size_t)along].e; return 2; }
    if (H.size() != 2) throw refuse("a face with " + std::to_string(H.size()) + " edges at a point of a line of three or more planes (the face touches itself there: two are asked)");
    if (oth.empty()) throw refuse("the two edges of a face at a point of a line of three or more planes both run along the line the same way");
    int in[2] = {0, 0};
    for (size_t n = 0; n < oth.size(); ++n) { const HalfEdge& h = H[(size_t)oth[n]]; const int side = dot(Nn(h.k), dir).sign(); if (side == 0) throw BoolError("internal", "trimmed B-rep: a plane along a line that is not one of its planes"); in[n] = side == h.sd ? 1 : 0; }
    if (oth.size() == 1 || in[0] == in[1]) return in[0];
    const HalfEdge &h1 = H[(size_t)oth[0]], &h2 = H[(size_t)oth[1]]; const int side = dot(Nn(h2.k), h1.D).sign();
    if (side == 0) throw refuse("the two edges of a face at a point of four or more planes lie on one line, and the face is on different sides of it (not a region)");
    return side == h2.sd ? 0 : 1;
  }
  // the edges of a face as straight pieces between rational points; false: it has an edge that is not one
  bool facePolygon(int f, std::vector<std::array<V3, 2>>& poly) {
    for (const TbUse& u : W.faces[(size_t)f].uses) { const TbEdge& e = W.edges[(size_t)u.edge]; if (e.closed || !plane(e.si) || !plane(e.sj)) return false;
      const int p0 = pointOfVertex(e.v0), p1 = pointOfVertex(e.v1); if (p0 < 0 || p1 < 0 || p0 == p1) return false;
      poly.push_back({pts[(size_t)p0], pts[(size_t)p1]}); }
    return !poly.empty();
  }
  // The middle of the piece k of the line (a point one d beyond the last point, for the two pieces without an end): in
  // the face with those straight edges (1) or not (0)? No edge may meet the open piece (refused: the face's boundary
  // crosses the line where it is not cut). By the crossings of a ray in the face's plane with the edges, exactly.
  int polyStatus(const Line& L, int f, const std::vector<std::array<V3, 2>>& poly, int k) {
    const int n = (int)L.pt.size(), s = W.faces[(size_t)f].surf; const V3 N = Nn(s);
    const bool hasLo = k > 0, hasHi = k < n; const V3 P0 = n == 0 ? L.x0 : pts[(size_t)L.pt[(size_t)(hasLo ? k - 1 : 0)]], P1 = n == 0 ? L.x0 : pts[(size_t)L.pt[(size_t)(hasHi ? k : n - 1)]];
    const Q tLo = dot(L.d, P0), tHi = dot(L.d, P1);
    const V3 Xm = hasLo && hasHi ? (P0 + P1) * Q(BigInt(1), BigInt(2)) : hasLo ? P0 + L.d : hasHi ? P1 - L.d : P0;
    for (const auto& ed : poly) {
      const Q a0 = dot(N, cross(L.d, ed[0] - P0)), a1 = dot(N, cross(L.d, ed[1] - P0)); const int s0 = a0.sign(), s1 = a1.sign();
      if (s0 * s1 > 0) continue;
      const Q tA = dot(L.d, ed[0]), tB = dot(L.d, ed[1]);
      if (s0 == 0 && s1 == 0) { const Q lo = tA < tB ? tA : tB, hi = tA < tB ? tB : tA;
        if ((!hasHi || lo < tHi) && (!hasLo || tLo < hi)) throw refuse("an edge of a face along a line of three or more planes, on a piece of it where the face has no edge at the points of the line");
        continue; }
      const Q tY = (tA * a1 - tB * a0) / (a1 - a0);
      if ((!hasLo || tLo < tY) && (!hasHi || tY < tHi)) throw refuse("an edge of a face crosses a line of three or more planes between two points where the line is cut");
    }
    static const long long dirs[6][4] = {{1, 1, 1, 3}, {1, 1, -2, 7}, {-1, 1, 3, 11}, {-1, 1, -5, 13}, {1, 1, 7, 5}, {-1, 1, 9, 4}};
    const V3 tp = cross(L.d, N);
    for (int t = 0; t < 6; ++t) {
      const V3 r = tp * Q(BigInt(dirs[t][0]), BigInt(dirs[t][1])) + L.d * Q(BigInt(dirs[t][2]), BigInt(dirs[t][3])); bool ok = true; int cnt = 0;
      for (const auto& ed : poly) { const int sa = dot(N, cross(r, ed[0] - Xm)).sign(), sb = dot(N, cross(r, ed[1] - Xm)).sign(); if (sa == 0 || sb == 0) { ok = false; break; }
        if (sa == sb) continue; const V3 E = ed[1] - ed[0]; const int sg = dot(N, cross(ed[0] - Xm, E)).sign() * dot(N, cross(r, E)).sign();
        if (sg == 0) throw BoolError("internal", "trimmed B-rep: the middle of a piece of a line on an edge of a face");
        if (sg > 0) ++cnt; }
      if (ok) return cnt & 1;
    }
    throw refuse("a piece of a line of three or more planes: inside a face or not is not told by a ray in the face's plane (every ray tried passes through a vertex)");
  }
  // where the pieces of a line are for a face on one of its planes (Line::st, Line::eps)
  const std::vector<int>& faceLine(Line& L, int f) {
    const auto known = L.st.find(f); if (known != L.st.end()) return known->second;
    const int n = (int)L.pt.size(), s = W.faces[(size_t)f].surf; std::vector<int> st((size_t)n + 1, -1), ep((size_t)n + 1, 0); std::vector<char> rimAt((size_t)n, 0);
    const V3 tp = cross(L.d, Nn(s));
    for (int q = 0; q < n; ++q) for (int delta : {-1, 1}) {
      const int k = delta > 0 ? q + 1 : q; int ed = -1; const int r = lineInfo(L, f, L.pt[(size_t)q], delta, ed); if (r < 0) continue; rimAt[(size_t)q] = 1; int e = 0;
      if (r == 2) { const int kk = otherSurface(W.edges[(size_t)ed], s); e = sideIn(f, ed) * dot(tp, Nn(kk)).sign(); if (e == 0) throw BoolError("internal", "trimmed B-rep: an edge along a line between two planes that are one"); }
      if (st[(size_t)k] < 0) { st[(size_t)k] = r; ep[(size_t)k] = e; }
      else if (st[(size_t)k] != r || ep[(size_t)k] != e) throw refuse("a piece of a line of three or more planes is inside a face at one end and outside at the other, or along its edge at one end only (the line touches the face's boundary)");
    }
    for (bool more = true; more;) { more = false;
      for (int q = 0; q < n; ++q) { if (rimAt[(size_t)q]) continue; int &a = st[(size_t)q], &b = st[(size_t)q + 1]; if ((a < 0) == (b < 0)) { if (a >= 0 && a != b) throw BoolError("internal", "trimmed B-rep: a face changes along a line at a point where it has no edge"); continue; }
        const int x = a < 0 ? b : a; if (x == 2) throw BoolError("internal", "trimmed B-rep: an edge of a face along a line passes a point where the face has no edge"); a = b = x; more = true; } }
    std::vector<std::array<V3, 2>> poly; const bool straight = facePolygon(f, poly);
    for (int k = 0; k <= n; ++k) { int& x = st[(size_t)k]; if (x == 2) continue;
      if (W.faces[(size_t)f].uses.empty()) throw refuse("a face without edges on a plane of a line of three or more planes");
      if (straight) { const int d = polyStatus(L, f, poly, k); if (x < 0) x = d; else if (x != d) throw BoolError("internal", "trimmed B-rep: a piece of a line is inside a face by its edges at the points of the line and outside by a ray, or the other way round"); }
      else if (x < 0) throw refuse("a piece of a line of three or more planes: inside a face with curved edges or not is not decided (the face has no edge at the points of the line next to it)"); }
    L.eps[f] = ep; return L.st[f] = st;
  }
  // What is round the piece k of a line (between its points k - 1 and k) in the result: nothing, the inside of a face
  // (within), or an edge between two of its planes (i < j, with the sign and the side of the face on each).
  LineRes& solveLine(Line& L, int k, Op op) {
    LineRes& R = L.res[(size_t)k]; if (R.done) return R; R.done = true;
    const int n2 = (int)L.rays.size(); std::vector<int> bd[2], occ[2]; int m[2] = {0, 0}; bool edge[2] = {false, false};
    for (int part = 0; part < 2; ++part) { bd[part].assign((size_t)n2, 0);
      auto put = [&](int p, int e, int sign) { int& b = bd[part][(size_t)L.rayIx.at({p, e})]; if (b != 0) throw refuse("two faces of one solid on one half plane of a line of three or more planes (its faces overlap, or lie back to back)"); b = sign; ++m[part]; };
      for (int p : L.planes) { if (!hasF[part][(size_t)p]) continue;
        for (int f : facesOn[p]) { if (partOfFace(f) != part) continue; const int st = faceLine(L, f)[(size_t)k];
          if (st == 2) { put(p, L.eps.at(f)[(size_t)k], W.faces[(size_t)f].sign); edge[part] = true; } else if (st == 1) { put(p, 1, W.faces[(size_t)f].sign); put(p, -1, W.faces[(size_t)f].sign); } } }
      if (m[part] != 0 && m[part] != 2) throw refuse("a solid with " + std::to_string(m[part]) + " faces along a piece of a line of three or more planes (it touches itself along the line)");
    }
    if (m[0] == 0 && m[1] == 0) return R;
    const V3 mid = (pts[(size_t)L.pt[(size_t)k - 1]] + pts[(size_t)L.pt[(size_t)k]]) * Q(BigInt(1), BigInt(2));
    for (int part = 0; part < 2; ++part) { occ[part].assign((size_t)n2, 0);
      if (m[part] == 0) {  // (no face of the solid along the piece: all round it the solid is there or is not - by its middle. Asked where the other solid has an edge: that is cut by every surface of this one, so the piece does not meet this solid's boundary)
        int w = -1;
        try { w = tbPointInSolid(*parts[(size_t)part].T, mid, opt); } catch (const BoolError& er) { if (er.stage == "internal" || edge[1 - part]) throw; }
        if (w < 0) { R.unknown = true; return R; }
        std::fill(occ[part].begin(), occ[part].end(), w); continue; }
      int b = 0; while (bd[part][(size_t)b] == 0) ++b;
      auto inAfter = [&](int idx) { const int sg = dot(Nn(L.rays[(size_t)idx].p) * Q(bd[part][(size_t)idx]), L.rep[(size_t)idx]).sign(); if (sg == 0) throw BoolError("internal", "trimmed B-rep: a direction within a sector lies in a plane of the line"); return sg < 0 ? 1 : 0; };
      occ[part][(size_t)b] = inAfter(b);
      for (int t = 1; t < n2; ++t) { const int idx = (b + t) % n2, prev = (idx + n2 - 1) % n2; occ[part][(size_t)idx] = bd[part][(size_t)idx] ? 1 - occ[part][(size_t)prev] : occ[part][(size_t)prev];
        if (bd[part][(size_t)idx] && inAfter(idx) != occ[part][(size_t)idx]) throw refuse("the two faces of a solid along a line of three or more planes do not bound it (their outsides do not agree)"); }
    }
    bool anyA = false, anyB = false; for (int s = 0; s < n2; ++s) { if (occ[0][(size_t)s]) anyA = true; if (occ[1][(size_t)s]) anyB = true; }
    if (anyA && anyB) tbFlushContact() = 1;
    std::vector<int> r((size_t)n2), cut;
    for (int s = 0; s < n2; ++s) { const int a = occ[0][(size_t)s], b = occ[1][(size_t)s]; r[(size_t)s] = op == Op::Union ? (a | b) : op == Op::Intersection ? (a & b) : (a & (1 - b)); }
    for (int s = 0; s < n2; ++s) if (r[(size_t)s] != r[(size_t)((s + n2 - 1) % n2)]) cut.push_back(s);
    if (cut.empty()) return R;
    if (cut.size() != 2) throw refuse("two parts of the result touch along an edge (the result is not a solid there)");
    const Line::Ray &ra = L.rays[(size_t)cut[0]], &rb = L.rays[(size_t)cut[1]];
    if (ra.p == rb.p) { R.within.insert(ra.p); return R; }
    for (int t = 0; t < 2; ++t) { const int idx = cut[(size_t)t]; const Line::Ray& me = L.rays[(size_t)idx]; const Line::Ray& ot = L.rays[(size_t)cut[(size_t)(1 - t)]];
      const int inSec = r[(size_t)idx] ? idx : (idx + n2 - 1) % n2; const int sg = dot(Nn(me.p), L.rep[(size_t)inSec]).sign(), side = dot(me.u, Nn(ot.p)).sign();
      if (sg == 0 || side == 0) throw BoolError("internal", "trimmed B-rep: a half plane of a line in another plane of it");
      R.use[me.p < ot.p ? 0 : 1] = {me.p, sg < 0 ? 1 : -1, side}; }
    R.i = std::min(ra.p, rb.p); R.j = std::max(ra.p, rb.p);
    return R;
  }
  static std::array<int, 6> keyOf(const TbVertex& V) { return {V.s[0], V.s[1], V.s[2], V.p[0], V.p[1], V.p[2]}; }
  // ---- a tangent edge of a plane P and a circular cylinder C with a plane M through the cylinder's axis as its
  // auxiliary surface (a rounded edge as it is read from a file): docs/DESIGN.md, "接する辺に沿う相手の面・辺".
  // Exact, in rationals: P touches C (the axis is parallel to P, at the distance of the radius), M holds the axis and
  // is perpendicular to P. Then C n M is two lines: the line of contact L1 = P n M, and the line L2 across the axis, at
  // twice the radius from P. cP: the side of P's own normal on which the cylinder lies. iC: the side of C's own normal
  // that is the inside of the cylinder.
  struct TanGeo { bool ok = false; int P = -1, C = -1, Mx = -1, cP = 0, iC = 0; V3 nP; Q dP; double nPd[3] = {0, 0, 0}, dPd = 0, r2nn = 0; };
  std::map<std::pair<int, int>, TanGeo> tanGeo;
  const TanGeo& geoOf(const std::pair<int, int>& key) {
    const auto it = tanGeo.find(key); if (it != tanGeo.end()) return it->second;
    TanGeo& G = tanGeo[key]; const auto tc = W.touch.find(key); if (tc == W.touch.end() || tc->second.cross || std::getenv("GEONEL_TB_NOAUX")) return G;
    const int a = key.first, b = key.second; const FlatPatch *fa = plane(a), *fb = plane(b); if ((fa != nullptr) == (fb != nullptr)) return G;
    G.P = fa ? a : b; G.C = fa ? b : a; G.Mx = tc->second.aux; const FlatPatch* fp = fa ? fa : fb; const FlatPatch* fm = G.Mx >= 0 ? plane(G.Mx) : nullptr; if (!fm) return G;
    const TbQuadric qd = quadricOf(W.surfaces[(size_t)G.C]); TbAxis cy; if (!qd.ok || !cylinderOf(qd, cy)) return G;
    const Q h = dot(fp->n, cy.c) - fp->d;
    if (dot(fp->n, cy.a).sign() != 0 || h.sign() == 0 || !(h * h == cy.r2 * dot(fp->n, fp->n))) return G;
    if (dot(fm->n, cy.a).sign() != 0 || !(dot(fm->n, cy.c) == fm->d) || dot(fm->n, fp->n).sign() != 0) return G;
    const int sg = sideOfQuadric(qd, W.surfaces[(size_t)G.C]); if (sg == 0) return G;
    // (the form of quadricOf has its first coefficient that is not zero made 1: for a cylinder it is positive outside, and its gradient points outwards)
    G.cP = h.sign() * fp->orient; G.iC = -sg; G.nP = fp->n; G.dP = fp->d; for (int k = 0; k < 3; ++k) G.nPd[k] = fp->n[k].toDouble(); G.dPd = fp->d.toDouble(); G.r2nn = (cy.r2 * dot(fp->n, fp->n)).toDouble();
    G.ok = true; return G;
  }
  bool spaceBox(int v, Z X[3]) { const TbVertex& V = W.vertices[(size_t)v]; return boxInSpace(C->I(V.s[0], V.p[0]).f, zOf(V.pt.x[0]), zOf(V.pt.x[1]), X); }
  std::set<int> linked;  // (the vertices put together with another by unite: the two points of a tangent edge's line of contact)
  void unite(int a, int b) { linked.insert(a); linked.insert(b); const int ra = W.same[(size_t)a], rb = W.same[(size_t)b]; if (ra == rb) return; const int r = std::min(ra, rb), o = std::max(ra, rb); for (int& x : W.same) if (x == o) x = r; }
  // the other vertices that are the same point as v, where v was put together with another on a line of contact
  std::vector<int> linkedWith(int v) const { std::vector<int> r; if (!linked.count(v)) return r; for (int w : linked) if (w != v && W.same[(size_t)w] == W.same[(size_t)v]) r.push_back(w); return r; }
  // A point of C, M and a third surface k that lies on the line of contact (not on L2: its box is nearer to P than
  // the square root of 3 times the radius - a bound in doubles with room to spare for 2 radii) is a point of P, M and
  // k too: four surfaces through one point, two of which touch. On the curve of M and k it is ONE node - that of P, M
  // and k; the point of C, M and k is put on its curves with C only (dupOf: the cylinder, or -1) and the two are one
  // point (W.same: linkDups, which refuses where the point of P is not on the curve).
  std::map<int, std::array<int, 2>> dupMemo; std::vector<std::array<int, 3>> dupSkipped;
  int dupOf(int v, int* plane_ = nullptr) {
    auto it = dupMemo.find(v);
    if (it == dupMemo.end()) { std::array<int, 2> r{{-1, -1}}; const TbVertex& V = W.vertices[(size_t)v];
      for (const auto& kv : W.touch) { const TanGeo& G = geoOf(kv.first); if (!G.ok) continue;
        bool hasC = false, hasM = false, hasP = false; for (int k = 0; k < 3; ++k) { if (V.s[k] == G.C) hasC = true; if (V.s[k] == G.Mx) hasM = true; if (V.s[k] == G.P) hasP = true; }
        if (!hasC || !hasM || hasP) continue;
        Z X[3]; if (!spaceBox(v, X)) continue;
        double hi = std::fabs(G.dPd) * 1e-12; for (int k = 0; k < 3; ++k) hi += std::max(std::fabs(X[k].lo), std::fabs(X[k].hi)) * std::fabs(G.nPd[k]) * 1e-12;  // (room for the rounding of the sum below)
        double mid = -G.dPd, rad = 0; for (int k = 0; k < 3; ++k) { mid += 0.5 * (X[k].lo + X[k].hi) * G.nPd[k]; rad += 0.5 * (X[k].hi - X[k].lo) * std::fabs(G.nPd[k]); }
        const double far_ = std::fabs(mid) + rad + hi; if (far_ * far_ < 3 * G.r2nn) { r = {{G.C, G.P}}; break; } }
      it = dupMemo.emplace(v, r).first; }
    if (plane_) *plane_ = it->second[1]; return it->second[0];
  }
  std::set<std::array<int, 3>> dupFree;  // (the point of C, M and k on the curve of M and k where the list has NO point of P, M and k there: linkDups)
  bool dupSkip(int v, int i, int j) { const int c = dupOf(v); if (c < 0 || i == c || j == c) return false; if (dupFree.count({{v, std::min(i, j), std::max(i, j)}})) return false; dupSkipped.push_back({{v, std::min(i, j), std::max(i, j)}}); return true; }
  void linkDups() {
    std::vector<int> freed;
    for (const auto& d : dupSkipped) { const int v = d[0]; int P = -1; const int Cc = dupOf(v, &P); const TbVertex& V = W.vertices[(size_t)v]; Z A[3]; if (!spaceBox(v, A)) throw refuse("a point on a tangent edge: its place is not enclosed");
      std::array<int, 3> want{{P, -1, -1}}; int n = 1; for (int k = 0; k < 3; ++k) if (V.s[k] != Cc) want[(size_t)n++] = V.s[k]; std::sort(want.begin(), want.end());
      const auto pt = W.pairs.find({d[1], d[2]}); int hit = -1;
      if (pt != W.pairs.end()) for (const auto& ex : pt->second->extras) for (const SsiNode& nd : ex.second) { if (nd.kind != 2 || nd.coord < 0) continue; const TbVertex& O = W.vertices[(size_t)nd.coord]; if (O.s[0] != want[0] || O.s[1] != want[1] || O.s[2] != want[2]) continue;
        Z B[3]; if (!spaceBox(nd.coord, B)) continue; bool meet = true; for (int c = 0; c < 3; ++c) if (A[c].hi < B[c].lo || B[c].hi < A[c].lo) meet = false; if (!meet) continue;
        if (hit >= 0 && hit != nd.coord) throw refuse("two points of a curve at a tangent edge cannot be told apart"); hit = nd.coord; }
      if (hit < 0) {
        // (2026-12-18) No vertex of P, M and k there is a node of this curve, and none of them lies on an edge: the
        // list has no such point at all, or one that no edge passes through (the plane P goes on past its faces - the
        // line of contact above a boss that touches the side of a plate in one point: nothing of P was cut there, or
        // an edge of P and M was cut by k beyond its end). Then the point of C, M and k is put on the curve of M and
        // k itself: the only node of that point there, as any point of three surfaces is. docs/DESIGN.md, "接する線
        // の上の点で、平面の側の点がどの辺にも無いとき". (A vertex of P, M and k that an edge passes through and that
        // is not on this curve: refused, as before. Two nodes of one point on a curve are refused where the curve is
        // traced - nodesMeet, retrace.)
        bool there = false;
        for (size_t w = 0; w < W.vertices.size() && !there; ++w) { const TbVertex& O = W.vertices[w]; if (O.s[0] != want[0] || O.s[1] != want[1] || O.s[2] != want[2]) continue;
          Z B[3]; if (!spaceBox((int)w, B)) { there = true; break; } bool meet = true; for (int c = 0; c < 3; ++c) if (A[c].hi < B[c].lo || B[c].hi < A[c].lo) meet = false; if (meet && stop((int)w)) there = true; }
        if (there && std::getenv("GEONEL_TBDBG")) { std::fprintf(stderr, "dbg: linkDups: vertex %d [%d %d %d] at %.9g %.9g %.9g (cylinder %d, plane %d) is not on the curve of %d %d by a vertex of %d %d %d%c", v, V.s[0], V.s[1], V.s[2], A[0].lo, A[1].lo, A[2].lo, Cc, P, d[1], d[2], want[0], want[1], want[2], 10);
          for (size_t w = 0; w < W.vertices.size(); ++w) { const TbVertex& O = W.vertices[w]; Z B[3]; if (!spaceBox((int)w, B)) continue; bool meet = true; for (int c = 0; c < 3; ++c) if (A[c].hi < B[c].lo || B[c].hi < A[c].lo) meet = false; if (meet) std::fprintf(stderr, "dbg:   vertex %d [%d %d %d] is there (class %d, stop %d)%c", (int)w, O.s[0], O.s[1], O.s[2], W.same[w], stop((int)w) ? 1 : 0, 10); } }
        if (there) throw refuse("a curve through a tangent edge of the other solid: the point where it passes the line of contact was not found on it (four surfaces through one point)");
        dupFree.insert(d); freed.push_back(v); continue; }
      unite(v, hit); }
    dupSkipped.clear();
    if (!freed.empty()) { for (int v : freed) ensureOn(v); retraceAll2(); }
  }
  // Mix::pairTwins, for every point through which one half of a tangent edge passes - also a vertex that a solid came
  // with (a corner of the other solid on the tangent edge): the points on the two halves, by their third surfaces and
  // their boxes, are one point each.
  void pairTwins2() {
    if (!tangent) return;
    std::map<int, std::vector<int>> on; for (int v = 0; v < (int)W.vertices.size(); ++v) for (const auto& er : at[(size_t)v]) if (er.second == 1 && twinOf(er.first) >= 0) on[er.first].push_back(v);
    auto third = [&](int v, int e) { const TbVertex& V = W.vertices[(size_t)v]; for (int k = 0; k < 3; ++k) if (V.s[k] != W.edges[(size_t)e].si && V.s[k] != W.edges[(size_t)e].sj) return V.s[k]; return -1; };
    auto boxOf = [&](int v, Z X[3]) { if (!spaceBox(v, X)) throw refuse("a point of the other solid's surface on a tangent edge: its place is not enclosed"); };
    for (const auto& kv : on) {
      const int k = kv.first, t = twinOf(k); const auto ot = on.find(t);
      if (ot == on.end() || ot->second.size() != kv.second.size()) throw refuse("a surface of the other solid meets the two halves of a tangent edge in different numbers of points");
      if (t < k) continue;
      std::set<int> taken;
      for (int a : kv.second) { Z A[3]; boxOf(a, A); int hit = -1;
        for (int b : ot->second) { if (third(a, k) != third(b, t)) continue; Z B[3]; boxOf(b, B); bool meet = true; for (int c = 0; c < 3; ++c) if (A[c].hi < B[c].lo || B[c].hi < A[c].lo) meet = false; if (!meet) continue; if (hit >= 0) throw refuse("two points of the other solid's surfaces on a tangent edge cannot be told apart"); hit = b; }
        if (hit < 0 || !taken.insert(hit).second) throw refuse("the points of the other solid's surfaces on the two halves of a tangent edge do not pair up");
        unite(a, hit); }
    }
  }
  // the second solid, on the same list of surfaces as the first
  void addSecond(const TbSolid& T) {
    Part P; P.T = &T; P.s0 = 0; P.v0 = (int)W.vertices.size(); P.e0 = (int)W.edges.size(); P.f0 = (int)W.faces.size();
    if (T.surfaces.size() != W.surfaces.size()) throw BoolError("internal", "trimmed B-rep: two solids on different lists of surfaces");
    for (int v = 0; v < P.v0; ++v) byKey[keyOf(W.vertices[(size_t)v])].push_back(v);
    vertexOfPart[0].assign((size_t)P.v0, 1); vertexOfPart[1].assign((size_t)P.v0, 0);
    std::vector<int> vmap(T.vertices.size(), -1);
    for (size_t v = 0; v < T.vertices.size(); ++v) {
      const TbVertex& V = T.vertices[v]; const auto it = byKey.find(keyOf(V));
      if (it != byKey.end()) {  // (the point of the same three surfaces: of three planes there is one)
        if (flatS(V.s[0]) && flatS(V.s[1]) && flatS(V.s[2])) {
          if (it->second.size() != 1) throw refuse("flush faces: a vertex of each solid on the same three surfaces, which are not three planes");
          vmap[v] = it->second[0]; vertexOfPart[1][(size_t)vmap[v]] = 1; continue;
        }
        // (three surfaces that are not all planes may have several common points on the same three patches: the same
        //  point where the box of the one lies in the box in which the other is the only one; another where the boxes are apart)
        int hit = -1;
        for (int ov : it->second) { const TbVertex& O = W.vertices[(size_t)ov]; bool in1 = true, in2 = true, meet = true;
          for (int c = 0; c < 6; ++c) { if (V.pt.x[c].lo < O.pt.unique[c].lo || V.pt.x[c].hi > O.pt.unique[c].hi) in1 = false; if (O.pt.x[c].lo < V.pt.unique[c].lo || O.pt.x[c].hi > V.pt.unique[c].hi) in2 = false; if (O.pt.x[c].hi < V.pt.x[c].lo || V.pt.x[c].hi < O.pt.x[c].lo) meet = false; }
          if (in1 || in2) { hit = ov; break; }
          if (meet) throw refuse("flush faces: a vertex of each solid on the same three surfaces, and the two cannot be told apart"); }
        if (hit >= 0) { vmap[v] = hit; vertexOfPart[1][(size_t)hit] = 1; continue; }
      }
      vmap[v] = (int)W.vertices.size(); W.vertices.push_back(V); W.same.push_back(vmap[v]); vertexOfPart[0].push_back(0); vertexOfPart[1].push_back(1);
    }
    for (size_t v = 0; v < T.vertices.size(); ++v) if (vmap[v] >= P.v0) { const int w = vmap[(size_t)tbSame(T, (int)v)]; W.same[(size_t)vmap[v]] = w < P.v0 ? vmap[v] : std::min(w, vmap[v]); }
    for (int v = P.v0; v < (int)W.vertices.size(); ++v) byKey[keyOf(W.vertices[(size_t)v])].push_back(v);
    // (the corners of the two solids that have a curved surface: each one point - noteCorner)
    noteCorners();
    for (TbEdge e : T.edges) { if (e.v0 >= 0) e.v0 = vmap[(size_t)e.v0]; if (e.v1 >= 0) e.v1 = vmap[(size_t)e.v1]; W.edges.push_back(std::move(e)); }
    for (TbFace F : T.faces) { for (TbUse& u : F.uses) u.edge += P.e0; W.faces.push_back(std::move(F)); }
    std::set<std::pair<int, int>> both;
    for (const auto& kv : T.pairs) {
      auto pr = std::make_shared<TbPair>(*kv.second);
      for (auto& row : pr->I.pairs) for (PatchIntersection& PI : row) for (SsiNode& n : PI.nodes) if (n.kind == 2 && n.coord >= 0) n.coord = vmap[(size_t)n.coord];
      for (auto& ex : pr->extras) for (SsiNode& n : ex.second) if (n.kind == 2 && n.coord >= 0) n.coord = vmap[(size_t)n.coord];
      if (!W.pairs.count(kv.first)) { W.pairs[kv.first] = pr; own.insert(kv.first); continue; }
      // the curve of two surfaces with edges of both solids: two planes; traced again with the vertices of both on it
      if (!flatS(kv.first.first) || !flatS(kv.first.second)) { mergeCurves(kv.first, *pr, P.e0); continue; }
      TbPair& base = mut(kv.first.first, kv.first.second);
      if (base.pa.size() != 1 || base.pb.size() != 1 || pr->pa != base.pa || pr->pb != base.pb) throw refuse("flush faces: edges of both solids on the curve of two surfaces that are not two planes");
      std::vector<SsiNode> ex = base.extras[{0, 0}];
      // (a vertex of B at the point of a vertex of A on this line - a point of four or more planes: the node is A's, and B's edges on the line end in it)
      for (const SsiNode& n : pr->extras[{0, 0}]) { bool have = false; for (const SsiNode& o : ex) if (o.coord == n.coord) have = true;
        if (!have && n.coord >= 0) { const int pn = ptOf(n.coord); if (pn >= 0) for (const SsiNode& o : ex) if (o.coord >= 0 && ptOf(o.coord) == pn) have = true; }
        if (!have) ex.push_back(n); }
      PatchIntersection now;
      try { now = retrace(W, kv.first.first, kv.first.second, base, 0, 0, ex, opt); } catch (const BoolError&) { if (std::getenv("GEONEL_TBDBG")) { C.reset(new Ctx(W)); for (const SsiNode& x : ex) for (const SsiNode& o : base.I.pairs[0][0].nodes) if (o.kind == 2 && o.coord != x.coord && nodesMeet(x, o)) dbgVertices(kv.first.first, kv.first.second, x.coord, o.coord); } throw; } catch (const std::runtime_error& er) { throw wrapErr(er, "flush faces: the line of two planes through the vertices of both solids on it"); }
      base.extras[{0, 0}] = ex; base.I.pairs[0][0] = std::move(now); both.insert(kv.first);
    }
    for (int k = 0; k < (int)T.edges.size(); ++k) { const int t = tbTwin(T, k); W.twin.push_back(t < 0 ? -1 : t + P.e0); }
    for (const auto& kv : T.touch) { const auto it = W.touch.find(kv.first);
      if (it != W.touch.end() && (it->second.aux != kv.second.aux || it->second.nn != kv.second.nn || it->second.only != kv.second.only || it->second.cross != kv.second.cross)) throw refuse("flush faces: a tangent edge of each solid between the same two surfaces, with different auxiliary surfaces");
      W.touch[kv.first] = kv.second; }
    if (!T.twin.empty() || !T.touch.empty()) tangent = true;
    // the edges on those lines: from their first vertex to their second along the line as it is traced now
    for (const auto& key : both) {
      const PatchIntersection& PI = W.pairs.at(key)->I.pairs[0][0]; const Arcs A = arcsOf(PI);
      auto nodeOf = [&](int v) { for (int n = 0; n < (int)PI.nodes.size(); ++n) if (PI.nodes[(size_t)n].kind == 2 && PI.nodes[(size_t)n].coord == v) return n;
        const int pv = ptOf(v); if (pv >= 0) for (int n = 0; n < (int)PI.nodes.size(); ++n) if (PI.nodes[(size_t)n].kind == 2 && PI.nodes[(size_t)n].coord >= 0 && ptOf(PI.nodes[(size_t)n].coord) == pv) return n;
        throw BoolError("internal", "trimmed B-rep: a vertex that is not on the line of its two planes"); };
      for (TbEdge& e : W.edges) { if (e.si != key.first || e.sj != key.second) continue;
        if (e.closed) throw BoolError("internal", "trimmed B-rep: a closed edge of two planes");
        e.steps.clear(); int n = nodeOf(e.v0); const int end = nodeOf(e.v1); e.v0 = PI.nodes[(size_t)n].coord; e.v1 = PI.nodes[(size_t)end].coord;
        for (int guard = 0;; ++guard) { const int to = A.nxt[(size_t)n]; if (to < 0 || guard > 100000) throw BoolError("internal", "trimmed B-rep: an edge of two planes does not reach its second vertex along their line"); e.steps.push_back(TbStep{0, 0, n, to}); if (to == end) break; n = to; } }
    }
    P.s1 = (int)W.surfaces.size(); P.e1 = (int)W.edges.size(); P.f1 = (int)W.faces.size();
    P.C = std::make_shared<Ctx>(T); P.C->opt = opt; parts.push_back(P);
  }
  // The curves of two surfaces - not two planes - that carry edges of both solids (the rim of a hole and the rim of
  // the shaft in it, where a cap of the shaft lies in the face of the plate: one circle). Each solid has traced them on
  // the patches near its own edges, through its own vertices: here on the patches of both, through the vertices of
  // both. A pair of patches traced again has the same points on the sides of the patches, in the same order (checked:
  // refused otherwise), and its vertices by their numbers: every arc of an edge is found again, from its first point
  // through the vertices of the other solid on it to its second.
  void mergeCurves(const std::pair<int, int>& key, const TbPair& ob, int e0B) {
    const int i = key.first, j = key.second; const TbPair oa = *W.pairs.at(key);
    auto pr = std::make_shared<TbPair>(); pr->pa = oa.pa; pr->pa.insert(pr->pa.end(), ob.pa.begin(), ob.pa.end()); pr->pb = oa.pb; pr->pb.insert(pr->pb.end(), ob.pb.begin(), ob.pb.end());
    std::sort(pr->pa.begin(), pr->pa.end()); pr->pa.erase(std::unique(pr->pa.begin(), pr->pa.end()), pr->pa.end()); std::sort(pr->pb.begin(), pr->pb.end()); pr->pb.erase(std::unique(pr->pb.begin(), pr->pb.end()), pr->pb.end());
    std::map<int, int> posA, posB; for (size_t k = 0; k < pr->pa.size(); ++k) posA[pr->pa[k]] = (int)k; for (size_t k = 0; k < pr->pb.size(); ++k) posB[pr->pb[k]] = (int)k;
    for (const TbPair* o : {&oa, &ob}) for (const auto& kv : o->extras) { std::vector<SsiNode>& ex = pr->extras[{posA[o->pa[(size_t)kv.first.first]], posB[o->pb[(size_t)kv.first.second]]}];
      for (const SsiNode& nd : kv.second) { bool have = false; for (const SsiNode& x : ex) if (x.coord == nd.coord) have = true; if (!have) ex.push_back(nd); } }
    for (const auto& kv : pr->extras) for (size_t x = 0; x < kv.second.size(); ++x) for (size_t y = x + 1; y < kv.second.size(); ++y) if (nodesMeet(kv.second[x], kv.second[y])) { throw refuse("flush faces: a vertex of each solid on one curve, and the two cannot be told apart (four surfaces through one point)"); }
    std::vector<BezierPatch> SA, SB; for (int p : pr->pa) SA.push_back(W.surfaces[(size_t)i][(size_t)p]); for (int p : pr->pb) SB.push_back(W.surfaces[(size_t)j][(size_t)p]);
    try { pr->I = intersectSurfaces(SA, SB, opt, [&](int a, int b) { const auto it = pr->extras.find({a, b}); return it == pr->extras.end() ? std::vector<SsiNode>() : it->second; }); }
    catch (const BoolError&) { throw; } catch (const std::runtime_error& er) { throw wrapErr(er, "flush faces: the curve of two surfaces with edges of both solids on it"); }
    for (const auto& row : pr->I.coplanar) for (int c : row) if (c != 0) throw refuse("two surfaces of one solid lie in one plane");
    if (!pr->I.blown.empty()) throw refuse("a pole of a surface of one solid in a plane of the other (not yet)");
    std::map<std::array<int, 3>, std::vector<int>> nodeMap; std::map<std::pair<int, int>, Arcs> arcs;
    auto mapOf = [&](int which, const TbPair& o, int a, int b, int na, int nb) -> const std::vector<int>& {
      const auto it = nodeMap.find({which, a, b}); if (it != nodeMap.end()) return it->second;
      const PatchIntersection &old = o.I.pairs[(size_t)a][(size_t)b], &nw = pr->I.pairs[(size_t)na][(size_t)nb]; std::vector<int> m(old.nodes.size(), -1);
      size_t plainOld = 0, plainNew = 0; for (const SsiNode& n : old.nodes) if (n.kind != 2) ++plainOld; for (const SsiNode& n : nw.nodes) if (n.kind != 2) ++plainNew;
      bool same = plainOld == plainNew;
      for (size_t k = 0; k < old.nodes.size() && same; ++k) { const SsiNode& x = old.nodes[k];
        if (x.kind != 2) { if (k >= nw.nodes.size()) { same = false; break; } const SsiNode& y = nw.nodes[k]; same = x.kind == y.kind && x.coord == y.coord && x.side == y.side; for (int c = 0; c < 4 && same; ++c) if (x.x[c].hi < y.x[c].lo || y.x[c].hi < x.x[c].lo) same = false; m[k] = (int)k; }
        else { for (size_t q = 0; q < nw.nodes.size(); ++q) if (nw.nodes[q].kind == 2 && nw.nodes[q].coord == x.coord) m[k] = (int)q; if (m[k] < 0) same = false; } }
      if (!same) throw refuse("flush faces: the curve of two surfaces with edges of both solids, traced on the patches of both, comes out with other points on the patches it had");
      return nodeMap[{which, a, b}] = m;
    };
    for (int ei = 0; ei < (int)W.edges.size(); ++ei) { TbEdge& e = W.edges[(size_t)ei]; if (e.si != i || e.sj != j) continue;
      const int which = ei >= e0B ? 1 : 0; const TbPair& o = which ? ob : oa; std::vector<TbStep> steps;
      for (const TbStep& st : e.steps) { const int na = posA[o.pa[(size_t)st.a]], nb = posB[o.pb[(size_t)st.b]]; const std::vector<int>& m = mapOf(which, o, st.a, st.b, na, nb);
        auto at = arcs.find({na, nb}); if (at == arcs.end()) at = arcs.emplace(std::make_pair(na, nb), arcsOf(pr->I.pairs[(size_t)na][(size_t)nb])).first;
        const std::vector<TbStep> r = remap(at->second, pr->I.pairs[(size_t)na][(size_t)nb], TbStep{na, nb, m[(size_t)st.n0], m[(size_t)st.n1]}); steps.insert(steps.end(), r.begin(), r.end()); }
      e.steps = std::move(steps); }
    W.pairs[key] = pr; own.insert(key); seamSeen.erase(key);
  }
  // (two surfaces that touch along a curve and nowhere else have no curve in which they cross: the two halves of the tangent edge are all they share)
  bool needed(int i, int j) const { const auto tc = W.touch.find({i, j}); if (tc != W.touch.end() && tc->second.only) return false; return (hasF[0][(size_t)i] && hasF[1][(size_t)j]) || (hasF[1][(size_t)i] && hasF[0][(size_t)j]); }
  // the patches of two surfaces whose boxes meet
  void meeting(int i, int j, std::vector<int>& pa, std::vector<int>& pb) const {
    for (int p = 0; p < (int)W.surfaces[(size_t)i].size(); ++p) for (const auto& bq : box[(size_t)j]) if (boxesMeet(box[(size_t)i][(size_t)p], bq)) { pa.push_back(p); break; }
    for (int p = 0; p < (int)W.surfaces[(size_t)j].size(); ++p) for (const auto& bq : box[(size_t)i]) if (boxesMeet(box[(size_t)j][(size_t)p], bq)) { pb.push_back(p); break; }
  }
  // The curves of two surfaces that a solid was built with are those of the patches near its edges (tbBuild). Here a
  // face of the other solid lies on one of the two: the curves of all the patches whose boxes meet, traced again; the
  // patches that were there must come out as they were (the same points in the same order: the arcs of the edges stay).
  void widen(int i, int j) {
    const TbPair old = *W.pairs.at({i, j}); std::vector<int> pa, pb; meeting(i, j, pa, pb);
    pa.insert(pa.end(), old.pa.begin(), old.pa.end()); pb.insert(pb.end(), old.pb.begin(), old.pb.end());
    std::sort(pa.begin(), pa.end()); pa.erase(std::unique(pa.begin(), pa.end()), pa.end()); std::sort(pb.begin(), pb.end()); pb.erase(std::unique(pb.begin(), pb.end()), pb.end());
    if (pa == old.pa && pb == old.pb) return;
    auto pr = std::make_shared<TbPair>(); pr->pa = pa; pr->pb = pb; std::map<int, int> posA, posB;
    for (size_t k = 0; k < pa.size(); ++k) posA[pa[k]] = (int)k; for (size_t k = 0; k < pb.size(); ++k) posB[pb[k]] = (int)k;
    for (const auto& kv : old.extras) pr->extras[{posA[old.pa[(size_t)kv.first.first]], posB[old.pb[(size_t)kv.first.second]]}] = kv.second;
    std::vector<BezierPatch> SA, SB; for (int p : pa) SA.push_back(W.surfaces[(size_t)i][(size_t)p]); for (int p : pb) SB.push_back(W.surfaces[(size_t)j][(size_t)p]);
    try { pr->I = intersectSurfaces(SA, SB, opt, [&](int a, int b) { const auto it = pr->extras.find({a, b}); return it == pr->extras.end() ? std::vector<SsiNode>() : it->second; }); }
    catch (const BoolError&) { throw; } catch (const std::runtime_error& er) { throw wrapErr(er, "flush faces: the whole curve of a plane with a face of both solids and another surface"); }
    for (const auto& row : pr->I.coplanar) for (int c : row) if (c != 0) throw refuse("two surfaces of one solid lie in one plane");
    if (!pr->I.blown.empty()) throw refuse("a pole of a surface of one solid in a plane of the other (not yet)");
    for (size_t a = 0; a < old.pa.size(); ++a) for (size_t b = 0; b < old.pb.size(); ++b) {
      const PatchIntersection &o = old.I.pairs[a][b], &nw = pr->I.pairs[(size_t)posA[old.pa[a]]][(size_t)posB[old.pb[b]]]; bool same = o.nodes.size() == nw.nodes.size();
      for (size_t k = 0; k < o.nodes.size() && same; ++k) { const SsiNode &x = o.nodes[k], &y = nw.nodes[k]; same = x.kind == y.kind && x.coord == y.coord && x.side == y.side; for (int c = 0; c < 4 && same; ++c) if (x.x[c].hi < y.x[c].lo || y.x[c].hi < x.x[c].lo) same = false; }
      if (same) { const Arcs A0 = arcsOf(o), A1 = arcsOf(nw); same = A0.nxt == A1.nxt; }
      if (!same) throw refuse("flush faces: the curve of two surfaces traced on more patches comes out with other points on the patches it had");
    }
    for (int ei : edgesOfPair[{i, j}]) for (TbStep& st : W.edges[(size_t)ei].steps) { st.a = posA[old.pa[(size_t)st.a]]; st.b = posB[old.pb[(size_t)st.b]]; }
    W.pairs[{i, j}] = pr; own.insert({i, j}); C->arcs.clear(); seamSeen.erase({i, j});
  }
  // a vertex is put on every curve through it that is there (to be traced through it)
  void ensureOn(int v) {
    const TbVertex V = W.vertices[(size_t)v];
    for (int k = 0; k < 3; ++k) for (int l = k + 1; l < 3; ++l) {
      const auto it = W.pairs.find({V.s[k], V.s[l]}); if (it == W.pairs.end()) continue;
      const TbPair& pr = *it->second; int a = -1, b = -1;
      for (size_t q = 0; q < pr.pa.size(); ++q) if (pr.pa[q] == V.p[k]) a = (int)q; for (size_t q = 0; q < pr.pb.size(); ++q) if (pr.pb[q] == V.p[l]) b = (int)q;
      if (a < 0 || b < 0) continue;
      bool have = false; const auto ex = pr.extras.find({a, b}); if (ex != pr.extras.end()) for (const SsiNode& n : ex->second) if (n.coord == v) have = true;
      if (!have && dupSkip(v, V.s[k], V.s[l])) continue;
      // (a point of four or more planes: one node on a curve - the first vertex of that point that came to it)
      const int pv = ptOf(v);
      if (pv >= 0) { const std::array<int, 3> rk{V.s[k], V.s[l], pv}; const auto rt = repOn.find(rk); if (have) repOn[rk] = v; else if (rt != repOn.end() && rt->second != v) continue; else repOn[rk] = v; }
      if (have || !queued.insert({V.s[k], V.s[l], a, b, v}).second) continue;
      newOn[{V.s[k], V.s[l], a, b}].push_back(v);
    }
  }
  // the points of three patches, each a vertex: one that is there (the same three surfaces and patches, and its box within the box in which the point found is the only one), or a new one
  std::set<std::array<int, 6>> touchKeys;  // (the searches that gave up where a plane touches a cylinder: Mix::touchTriple)
  void triple(int s[3], int p[3], int x = -1, int ei = -1) {
    for (int a = 0; a < 3; ++a) for (int b = a + 1; b < 3; ++b) if (s[b] < s[a]) { std::swap(s[a], s[b]); std::swap(p[a], p[b]); }
    const std::array<int, 6> key{s[0], s[1], s[2], p[0], p[1], p[2]}; if (!searched.insert(key).second) { if (x >= 0 && touchKeys.count(key)) touchTriple(s, p, x); return; }
    const auto &b0 = box[(size_t)s[0]][(size_t)p[0]], &b1 = box[(size_t)s[1]][(size_t)p[1]], &b2 = box[(size_t)s[2]][(size_t)p[2]];
    for (size_t k = 0; k < 3; ++k) if (std::max(b0[k], std::max(b1[k], b2[k])) > std::min(b0[k + 3], std::min(b1[k + 3], b2[k + 3]))) return;
    std::vector<TriplePoint> tp;
    if (apart3(s, p)) return;  // (planes and cylinders without a common point: exact)
    // (three planes whose normals are dependent - exact - have a line in common, or nothing: no point of the three. The line is taken as a whole: findLines)
    if (linesOn && plane(s[0]) && plane(s[1]) && plane(s[2]) && planeDet(s) == 0) return;
    try { tp = tbTriples(tangent, W.surfaces[(size_t)s[0]][(size_t)p[0]], W.surfaces[(size_t)s[1]][(size_t)p[1]], W.surfaces[(size_t)s[2]][(size_t)p[2]], opt); }
    catch (const BoolError&) { throw; } catch (const std::runtime_error& er) { if (std::getenv("GEONEL_TBDBG")) std::printf("dbg: flush: triple of surfaces %d %d %d, patches %d %d %d: %s%c", s[0], s[1], s[2], p[0], p[1], p[2], er.what(), 10); dbgTriple(s, p);
      if (x >= 0 && touchTriple(s, p, x)) { touchKeys.insert(key); return; }  // (a plane and a cylinder that touch along a line: the edge on the one touches the other where it meets it - no cut; tb_boolean.hpp)
      // (docs/DECISIONS.md, 2026-12-13: the three have no common point at all - exact -, or two of them are planes whose
      // line meets the third only outside the boxes of the patches and of the edge's solid: no point of this solid)
      if (nearOk && tbShapesApartMore(shapeOf(s[0], p[0]), shapeOf(s[1], p[1]), shapeOf(s[2], p[2]))) { ++tbNearStats().apart; if (std::getenv("GEONEL_TBDBG")) std::printf("dbg:   the three surfaces have no common point (exact)%c", 10); return; }
      if (x >= 0 && lineTriple(s, p, ei, false)) return;
      searched.erase(key); throw tripleErr(W.surfaces, s, er, p); }
    const bool planes = flatS(s[0]) && flatS(s[1]) && flatS(s[2]); const std::vector<int> olds = byKey.count(key) ? byKey[key] : std::vector<int>();
    for (const TriplePoint& t : tp) {
      int id = -1;
      for (int ov : olds) { const TbVertex& O = W.vertices[(size_t)ov]; bool within = true, meet = true;
        for (int c = 0; c < 6; ++c) { if (O.pt.x[c].lo < t.unique[c].lo || O.pt.x[c].hi > t.unique[c].hi) within = false; if (O.pt.x[c].hi < t.x[c].lo || t.x[c].hi < O.pt.x[c].lo) meet = false; }
        if (planes || within) { id = ov; break; }
        if (meet) throw refuse("flush faces: a point of three surfaces cannot be told apart from a vertex of the same three surfaces"); }
      if (id < 0) { TbVertex V; for (int k = 0; k < 3; ++k) { V.s[k] = s[k]; V.p[k] = p[k]; } V.pt = t; V.det = vertexDet(*C, V); id = newVertex(V, false); vertexOfPart[0].push_back(0); vertexOfPart[1].push_back(0); if (!planes) lateCorner(id); }
      ensureOn(id);
    }
  }
  void cut(int ei, int x) {
    const TbEdge& e = W.edges[(size_t)ei]; if (x == e.si || x == e.sj) return; const TbPair& pr = C->pair(e.si, e.sj);
    // (x touches one of the edge's surfaces along a curve, and nowhere else: their common points are that curve - the
    // two halves of a tangent edge, which are cut as edges themselves - and no point of three surfaces that cross)
    for (int a : {e.si, e.sj}) { const auto tc = W.touch.find({std::min(a, x), std::max(a, x)}); if (tc != W.touch.end() && tc->second.only) return; }
    std::set<std::pair<int, int>> ab; for (const TbStep& st : e.steps) ab.insert({st.a, st.b});
    for (const auto& q : ab) for (int px = 0; px < (int)W.surfaces[(size_t)x].size(); ++px) { int s[3] = {e.si, e.sj, x}, p[3] = {pr.pa[(size_t)q.first], pr.pb[(size_t)q.second], px};
      try { triple(s, p, x, ei); } catch (const BoolError&) { dbgEdgeOn(ei, x); throw; } }
  }
  // Mix::retraceAll, and then every edge through every vertex on it (of either solid, old or new)
  void retraceAll2() {
    for (const auto& kv : newOn) {
      const int i = kv.first[0], j = kv.first[1], a = kv.first[2], b = kv.first[3];
      TbPair& pr = mut(i, j); std::vector<SsiNode>& ex = pr.extras[{a, b}]; const size_t had = ex.size();
      for (int v : kv.second) ex.push_back(vertexNode(W.vertices[(size_t)v], v, i, j));
      for (size_t x = had; x < ex.size(); ++x) for (size_t y = x + 1; y < ex.size(); ++y) if (nodesMeet(ex[x], ex[y])) { dbgVertices(i, j, ex[x].coord, ex[y].coord); throw refuse("two points on one curve cannot be told apart (four surfaces through one point that are not planes of both solids: an edge of one solid through an edge or a vertex of the other)"); }
      PatchIntersection now;
      try { now = retrace(W, i, j, pr, a, b, ex, opt); } catch (const BoolError&) { if (std::getenv("GEONEL_TBDBG")) for (const SsiNode& x : ex) for (const SsiNode& o : pr.I.pairs[(size_t)a][(size_t)b].nodes) if (o.kind == 2 && o.coord != x.coord && nodesMeet(x, o)) dbgVertices(i, j, x.coord, o.coord); throw; } catch (const std::runtime_error& er) { throw wrapErr(er, "an edge through the points of the other solid's surfaces on it"); }
      const Arcs A = arcsOf(now);
      for (int ei : edgesOfPair[{i, j}]) { TbEdge& e = W.edges[(size_t)ei]; std::vector<TbStep> steps;
        for (const TbStep& st : e.steps) { if (st.a != a || st.b != b) { steps.push_back(st); continue; } const std::vector<TbStep> r = remap(A, now, st); steps.insert(steps.end(), r.begin(), r.end()); }
        e.steps = std::move(steps); }
      pr.I.pairs[(size_t)a][(size_t)b] = std::move(now);
    }
    newOn.clear(); C->arcs.clear();
    at.assign(W.vertices.size(), {}); onEdge.assign(W.vertices.size(), -1);
    for (size_t ei = 0; ei < W.edges.size(); ++ei) { const TbEdge& e = W.edges[ei]; const TbPair& pr = C->pair(e.si, e.sj);
      if (!e.closed) { at[(size_t)e.v0].push_back({(int)ei, 0}); at[(size_t)e.v1].push_back({(int)ei, 2}); }
      for (size_t s = 0; s + (e.closed ? 0 : 1) < e.steps.size(); ++s) { const SsiNode& nd = pr.I.pairs[(size_t)e.steps[s].a][(size_t)e.steps[s].b].nodes[(size_t)e.steps[s].n1]; if (nd.kind != 2 || nd.coord < 0) continue;
        at[(size_t)nd.coord].push_back({(int)ei, 1}); if (nd.coord >= oldV && onEdge[(size_t)nd.coord] < 0) onEdge[(size_t)nd.coord] = (int)ei; } }
  }
  bool stop(int v) const { return v >= 0 && (!at[(size_t)v].empty() || ((size_t)v < forced.size() && forced[(size_t)v])); }
  // the nodes that are on the curves as the solids came (before any vertex is put on another curve)
  void nodesAsGiven() { if (!cornersOn) return;
    for (const auto& kv : W.pairs) for (const auto& ex : kv.second->extras) for (const SsiNode& n : ex.second) { if (n.kind != 2 || n.coord < 0) continue; const int pv = ptOf(n.coord); if (pv < 0) continue;
      const std::array<int, 3> rk{kv.first.first, kv.first.second, pv}; const auto rt = repOn.find(rk); if (rt != repOn.end() && rt->second != n.coord) throw refuse("two vertices of one solid at one point of a curve"); repOn[rk] = n.coord; } }
  // Mix::makePair, through every vertex that is on an edge
  bool makePair2(int i, int j) {
    auto pr = std::make_shared<TbPair>(); meeting(i, j, pr->pa, pr->pb); if (pr->pa.empty() || pr->pb.empty()) return false;
    { bool apart = true; for (int a : pr->pa) for (int b : pr->pb) if (apart && !tbShapesApart(shapeOf(i, a), shapeOf(j, b))) apart = false; if (apart) return false; }  // (planes and cylinders without a common point: exact - no curve)
    std::map<int, int> posA, posB; for (size_t k = 0; k < pr->pa.size(); ++k) posA[pr->pa[k]] = (int)k; for (size_t k = 0; k < pr->pb.size(); ++k) posB[pr->pb[k]] = (int)k;
    for (int v = 0; v < (int)W.vertices.size(); ++v) {
      if (!stop(v)) continue;
      const TbVertex& V = W.vertices[(size_t)v]; int ki = -1, kj = -1; for (int k = 0; k < 3; ++k) { if (V.s[k] == i) ki = k; if (V.s[k] == j) kj = k; }
      if (ki < 0 || kj < 0) continue;
      const auto ia = posA.find(V.p[ki]), ib = posB.find(V.p[kj]); if (ia == posA.end() || ib == posB.end()) throw BoolError("internal", "trimmed B-rep: a point of three surfaces on patches whose boxes do not meet");
      const int pv = ptOf(v);
      if (pv >= 0) { const std::array<int, 3> rk{i, j, pv}; const auto rt = repOn.find(rk); if (rt != repOn.end() && rt->second != v) continue; repOn[rk] = v; }
      if (dupSkip(v, i, j)) continue;
      pr->extras[{ia->second, ib->second}].push_back(vertexNode(V, v, i, j));
    }
    // (a corner with both planes among its own, and no vertex of the two that an edge passes through: the curve is cut there all the same - a face on either plane may have its boundary in that point)
    for (size_t K = 0; K < clsRep.size(); ++K) {
      if (!(plane(i) && plane(j)) && !curvedPt.count(clsPt[K])) continue;
      if (!clsS[K].count(i) || !clsS[K].count(j) || repOn.count({i, j, clsPt[K]})) continue;
      int got = -1; for (int m : ptV[(size_t)clsPt[K]]) { const TbVertex& V = W.vertices[(size_t)m]; if ((V.s[0] == i || V.s[1] == i || V.s[2] == i) && (V.s[0] == j || V.s[1] == j || V.s[2] == j)) { got = m; break; } }
      const std::set<int> ss = clsS[K];
      for (int z : ss) { if (got >= 0) break; if (z == i || z == j) continue; std::array<int, 3> t{i, j, z}; std::sort(t.begin(), t.end()); if (detAt(clsPt[K], t.data()) == 0) continue; got = vertexAt(t, clsPt[K]); }
      if (got < 0) throw refuse("the curve of two planes through a point of four or more planes: no third plane there gives the point on it");
      forced[(size_t)got] = 1; repOn[{i, j, clsPt[K]}] = got; const TbVertex& V = W.vertices[(size_t)got]; int ki = -1, kj = -1; for (int k = 0; k < 3; ++k) { if (V.s[k] == i) ki = k; if (V.s[k] == j) kj = k; }
      const auto ia = posA.find(V.p[ki]), ib = posB.find(V.p[kj]); if (ia == posA.end() || ib == posB.end()) throw BoolError("internal", "trimmed B-rep: a corner on patches whose boxes do not meet");
      pr->extras[{ia->second, ib->second}].push_back(vertexNode(V, got, i, j));
    }
    for (const auto& kv : pr->extras) for (size_t x = 0; x < kv.second.size(); ++x) for (size_t y = x + 1; y < kv.second.size(); ++y) if (nodesMeet(kv.second[x], kv.second[y])) throw refuse("two points on the curve of two faces cannot be told apart (four surfaces through one point that are not planes of both solids)");
    std::vector<BezierPatch> SA, SB; for (int p : pr->pa) SA.push_back(W.surfaces[(size_t)i][(size_t)p]); for (int p : pr->pb) SB.push_back(W.surfaces[(size_t)j][(size_t)p]);
    try { pr->I = intersectSurfaces(SA, SB, opt, [&](int a, int b) { const auto it = pr->extras.find({a, b}); return it == pr->extras.end() ? std::vector<SsiNode>() : it->second; }); }
    catch (const BoolError&) { throw; } catch (const std::runtime_error& er) {
      if (pr->extras.empty() && touchPair(i, j, pr->pa, pr->pb)) return false;  // (a plane that touches a cylinder along a line: they cross in no curve; tb_boolean.hpp)
      throw wrapErr(er, "the curve of a surface of one solid and a surface of the other"); }
    for (const auto& row : pr->I.coplanar) for (int c : row) if (c != 0) throw BoolError("internal", "trimmed B-rep: two planes that are one were not put together");
    if (!pr->I.blown.empty()) throw refuse("a pole of a surface of one solid in a plane of the other (not yet)");
    seamRuns(i, j, *pr);  // (Mix: a piece of the curve along a side of a patch that is not proved outside the faces is refused)
    W.pairs[{i, j}] = pr; own.insert({i, j}); linkDups();
    return true;
  }
  void makeCross(int i, int j) {
    { const auto sp = W.pairs.find({i, j}); if (sp != W.pairs.end()) seamRuns(i, j, *sp->second); }  // (a curve that came from the solids themselves, or was traced on more patches: its pieces along sides of patches)
    Cross& x = X[{i, j}]; x.cv.i = i; x.cv.j = j; x.cv.ch = chainsOf(*C, i, j, [&](int v) { return stop(v); });
    for (size_t c = 0; c < x.cv.ch.size(); ++c) {
      const Chain& ch = x.cv.ch[c];
      if (ch.v0 >= 0 && !x.cv.leave.emplace(ch.v0, (int)c).second) throw BoolError("internal", "trimmed B-rep: two pieces of a curve leave one point");
      if (ch.v1 >= 0 && !x.cv.arrive.emplace(ch.v1, (int)c).second) throw BoolError("internal", "trimmed B-rep: two pieces of a curve arrive in one point");
      for (const TbStep& st : ch.steps) x.stepChain[{st.a, st.b, st.n0}] = (int)c;
    }
    x.edgeOf.assign(x.cv.ch.size(), std::array<int, 2>{{-1, -1}});
    const auto eo = edgesOfPair.find({i, j}); if (eo == edgesOfPair.end()) return;
    for (int ei : eo->second) { const int part = partOfEdge(ei);
      for (const TbStep& st : W.edges[(size_t)ei].steps) { const auto it = x.stepChain.find({st.a, st.b, st.n0}); if (it == x.stepChain.end()) throw BoolError("internal", "trimmed B-rep: an arc of an edge on no piece of its curve");
        int& slot = x.edgeOf[(size_t)it->second][(size_t)part]; if (slot >= 0 && slot != ei) throw refuse("two edges of one solid on one piece of a curve (its faces overlap)"); slot = ei; } }
  }
  Cross* crossOf(int a, int b) { const auto it = X.find({std::min(a, b), std::max(a, b)}); return it == X.end() ? nullptr : &it->second; }
  int sideIn(int f, int e) const { for (const auto& u : usesOf[(size_t)e]) if (u.first == f) return u.second; return 0; }
  bool onRim(int f, int v) const { const int K = clsOf(v); for (const auto& er : K >= 0 ? atC[(size_t)K] : at[(size_t)v]) if (sideIn(f, er.first)) return true;
    if (K < 0) for (int w : linkedWith(v)) for (const auto& er : at[(size_t)w]) if (sideIn(f, er.first)) return true;
    return false; }
  void say2(FaceStatus& S, int c, int x, std::vector<int>& queue) const {
    if (S.st[(size_t)c] < 0) { S.st[(size_t)c] = x; queue.push_back(c); }
    else if (S.st[(size_t)c] != x) { if (std::getenv("GEONEL_TBDBG")) std::printf("dbg: say2: face %d on surface %d (sign %d), piece %d: was %d, now %d%c", S.f, W.faces[(size_t)S.f].surf, W.faces[(size_t)S.f].sign, c, S.st[(size_t)c], x, 10); throw refuse("a piece of a curve is inside a face at one end and outside at the other, or along its edge (the curve touches an edge of the face, or passes through a vertex of it between two of its edges)"); }
  }
  // (2026-12-18) A piece of the curve of the face's surface S and a surface k that starts in a point X in which two
  // edges of the face f TOUCH: an edge of f on a plane P and one on a cylinder C that touches P (geoOf: exact) both
  // end in X (in vertices that are one point by the books). P and C have their line of contact in common and nothing
  // else, so X is on it, and the curves of S with P and with C have one tangent in X. One edge does not tell on which
  // side of the face the piece leaves. docs/DESIGN.md, "2 辺が接する点から出る断片". With cP the side of P on
  // which the cylinder lies, iC the side of C that is its inside, and the face on the side sP of P along its edge on
  // P and on the side sC of C along its edge on C:
  //   sP = cP, sC = iC, or sP = -cP, sC = -iC: the two edges leave X in opposite directions (the boundary runs on
  //       smoothly from the one into the other - a rounded corner): each edge tells the side, and they agree. -1.
  //   sP = cP, sC = -iC: the face lies between the edge on P and the edge on C, which leave X in one direction (the
  //       curve of S and C is on the side cP of P and touches the curve of S and P in X only): a corner of the angle
  //       zero. A piece that leaves X across the tangent leaves that narrow part: 0, outside.
  //   sP = -cP, sC = iC: the face is all but that narrow part: 1, inside.
  // "Across the tangent": the three planes S, k, P have independent normals (exact), or the point the piece ends in
  // is the point of S, k and P or of S, k and C (a point of three surfaces that cross).
  // k = P or k = C (the piece is on the curve of one of the two edges, and no edge of f - those are told before):
  // it leaves X along the tangent in the direction in which the face's edge on that curve does NOT leave it (a piece
  // in that direction is the edge), so away from the narrow part too: the same answers.
  // -1: X is no such point for f (or P and C are not a plane and a cylinder of geoOf: as before). Refused: a corner of
  // the angle zero or a full turn where "across the tangent" is not proved.
  int cuspAt(int f, const XCurve& cv, int v) {
    if (W.touch.empty()) return -1;
    const int fs = W.faces[(size_t)f].surf, k = cv.i == fs ? cv.j : cv.i, X0 = W.same[(size_t)v]; const TbVertex& V = W.vertices[(size_t)v];
    std::map<int, int> sd;  // the other surface of an edge of f that ends in X: the side of it on which f lies (2: both sides, in two edges)
    for (const TbUse& u : W.faces[(size_t)f].uses) { const TbEdge& e = W.edges[(size_t)u.edge]; if (e.closed || (W.same[(size_t)e.v0] != X0 && W.same[(size_t)e.v1] != X0)) continue;
      const int o = e.si == fs ? e.sj : e.si; const auto it = sd.find(o); if (it == sd.end()) sd[o] = u.side; else if (it->second != u.side) it->second = 2; }
    for (const auto& a : sd) for (const auto& b : sd) { if (a.first >= b.first || !W.touch.count({a.first, b.first})) continue;
      const TanGeo& G = geoOf({a.first, b.first}); if (!G.ok) continue;
      const int sP = G.P == a.first ? a.second : b.second, sC = G.P == a.first ? b.second : a.second;
      const char* const no = "a curve through the point in which two edges of a face touch: on which side of the face it leaves is not told (not yet)";
      if (sP == 2 || sC == 2) throw refuse(no);
      if ((sP == G.cP) == (sC == G.iC)) continue;  // (a smooth boundary there)
      bool across = k == G.P || k == G.C; if (!across) { int t[3] = {fs, k, G.P}; std::sort(t, t + 3); if (plane(fs) && plane(k) && planeDet(t) != 0) across = true; }
      if (!across) { bool hasS = false, hasK = false, hasZ = false; for (int q = 0; q < 3; ++q) { if (V.s[q] == fs) hasS = true; else if (V.s[q] == k) hasK = true; else if (V.s[q] == G.P || V.s[q] == G.C) hasZ = true; } across = hasS && hasK && hasZ; }
      if (!across) throw refuse(no);
      return sP == G.cP ? 0 : 1; }
    return -1;
  }
  // where the pieces of a curve are for a face on one of its two surfaces: 2 an edge of it, 1 inside, 0 outside, -1 not known yet
  FaceStatus& statusOf(Cross& x, int f) {
    const auto it = x.fs.find(f); if (it != x.fs.end()) return it->second;
    FaceStatus& S = x.fs[f]; const XCurve& cv = x.cv; S.f = f; S.role = W.faces[(size_t)f].surf == cv.j ? 1 : 0; S.st.assign(cv.ch.size(), -1); std::vector<int> queue;
    { const auto lf = lineOf.find({cv.i, cv.j});  // (a curve on a line of three or more planes: by the line as a whole)
      if (lf != lineOf.end()) { Line& L = lines[(size_t)lf->second]; const std::vector<int>& ls = faceLine(L, f);
        for (size_t c = 0; c < cv.ch.size(); ++c) { int lo, hi; piecesOver(L, cv, cv.ch[c], lo, hi);
          for (int k = lo; k < hi; ++k) { if (S.st[c] < 0) S.st[c] = ls[(size_t)k]; else if (S.st[c] != ls[(size_t)k]) throw refuse("a piece of the curve of two planes on a line of three or more planes is not cut where a face begins along the line"); } }
        return S; } }
    for (const TbUse& u : W.faces[(size_t)f].uses) { const TbEdge& e = W.edges[(size_t)u.edge]; if (e.si != cv.i || e.sj != cv.j) continue;
      for (const TbStep& st : e.steps) S.st[(size_t)x.stepChain.at({st.a, st.b, st.n0})] = 2; }
    // (A curve of the auxiliary plane M of a tangent edge with one of the two surfaces that touch, and a face in M
    //  with an edge on the curve of M and the OTHER of the two: where both curves are the line of contact the edge
    //  runs along this curve too. A piece between the same two points as a piece of that edge is not inside the
    //  face - along its edge, which the other curve knows; what the result has there is decided by the sectors
    //  round the line, tbBooleanFlushOn.)
    { const int fs = W.faces[(size_t)f].surf;
      for (const auto& kv : W.touch) { const int aux = kv.second.aux; if (aux != fs || (cv.i != aux && cv.j != aux)) continue; const int oth = cv.i == aux ? cv.j : cv.i;
        const int tw = kv.first.first == oth ? kv.first.second : kv.first.second == oth ? kv.first.first : -1; if (tw < 0) continue;
        const auto yt = X.find({std::min(tw, aux), std::max(tw, aux)}); if (yt == X.end()) continue; const Cross& y = yt->second;
        for (const TbUse& u : W.faces[(size_t)f].uses) { const TbEdge& e = W.edges[(size_t)u.edge]; if (e.si != y.cv.i || e.sj != y.cv.j) continue;
          for (const TbStep& st : e.steps) { const auto dt = y.stepChain.find({st.a, st.b, st.n0}); if (dt == y.stepChain.end()) continue; const Chain& d = y.cv.ch[(size_t)dt->second]; if (d.v0 < 0 || d.v1 < 0) continue;
            const int b0 = W.same[(size_t)d.v0], b1 = W.same[(size_t)d.v1];
            for (size_t c = 0; c < cv.ch.size(); ++c) { const Chain& ch = cv.ch[c]; if (S.st[c] >= 0 || ch.v0 < 0 || ch.v1 < 0) continue; const int a0 = W.same[(size_t)ch.v0], a1 = W.same[(size_t)ch.v1];
              if (a0 != a1 && ((a0 == b0 && a1 == b1) || (a0 == b1 && a1 == b0))) S.st[c] = 0; } } } } }
    for (size_t c = 0; c < cv.ch.size(); ++c) {
      if (S.st[c] == 2) continue; const Chain& ch = cv.ch[c];
      for (int end = 0; end < 2; ++end) { const int v = end ? ch.v1 : ch.v0; if (v < 0) continue;
        { const int cu = tbFlushJoinBySame() ? cuspAt(f, cv, v) : -1; if (cu >= 0) { say2(S, (int)c, cu, queue); continue; } }
        if (clsOf(v) >= 0) { const int in = cornerStatus(f, cv, end, v); if (in >= 0) say2(S, (int)c, in, queue); continue; }
        for (const auto& er : at[(size_t)v]) { const TbEdge& e = W.edges[(size_t)er.first]; const int sd = sideIn(f, er.first); if (!sd || (e.si == cv.i && e.sj == cv.j)) continue;
          say2(S, (int)c, (end ? -1 : 1) * crossSign(cv.i, cv.j, W.vertices[(size_t)v]) == sd ? 1 : 0, queue); }
        // (a point on a line of contact: the edge of the face may end in the other vertex of the two that are this
        //  point - an edge of the face's surface and v's third surface is crossed here by this curve as at v itself)
        { const TbVertex& V = W.vertices[(size_t)v]; int third = -1; for (int k = 0; k < 3; ++k) if (V.s[k] != cv.i && V.s[k] != cv.j) third = V.s[k];
          const int fs = W.faces[(size_t)f].surf;
          const std::vector<int> lw = linkedWith(v); bool plain = true;  // (plain: no other edge of the face at the point - not a corner of the face, no edge of it along the line of contact)
          for (int w : lw) for (const auto& er : at[(size_t)w]) { const TbEdge& e = W.edges[(size_t)er.first]; if (sideIn(f, er.first) && !((e.si == fs && e.sj == third) || (e.sj == fs && e.si == third))) plain = false; }
          if (plain) for (int w : lw) for (const auto& er : at[(size_t)w]) { const int sd = sideIn(f, er.first); if (!sd) continue;
            say2(S, (int)c, (end ? -1 : 1) * crossSign(cv.i, cv.j, V) == sd ? 1 : 0, queue); } } }
    }
    for (size_t q = 0; q < queue.size(); ++q) {
      const int c = queue[q]; const Chain& ch = cv.ch[(size_t)c];
      for (int end = 0; end < 2; ++end) { const int v = end ? ch.v1 : ch.v0; if (v < 0 || onRim(f, v)) continue;
        const auto& m = end ? cv.leave : cv.arrive; const auto jt = m.find(v); if (jt == m.end()) continue;
        if (S.st[(size_t)jt->second] == 2) throw BoolError("internal", "trimmed B-rep: an edge of a face next to a piece that is not, at a point that is not on the face's boundary");
        say2(S, jt->second, S.st[(size_t)c], queue); }
    }
    return S;
  }
  int st(Cross& x, int f, int c) {
    FaceStatus& S = statusOf(x, f); if (S.st[(size_t)c] >= 0) return S.st[(size_t)c];
    const XCurve& cv = x.cv; std::vector<int> group{c}; std::set<int> seen{c};
    for (size_t q = 0; q < group.size(); ++q) { const Chain& ch = cv.ch[(size_t)group[q]];
      for (int end = 0; end < 2; ++end) { const int v = end ? ch.v1 : ch.v0; if (v < 0 || onRim(f, v)) continue; const auto& m = end ? cv.leave : cv.arrive; const auto it = m.find(v); if (it == m.end() || !seen.insert(it->second).second) continue;
        if (S.st[(size_t)it->second] >= 0) throw BoolError("internal", "trimmed B-rep: a piece that is known next to one that is not"); group.push_back(it->second); } }
    
    const int in = place(cv, S, group); for (int g : group) S.st[(size_t)g] = in;
    return in;
  }
  // A piece in a plane P that carries a face of the solid, outside every face of the solid there: inside the solid or
  // outside? No box round a point of it misses P. A box round a proved point z of the piece and round the rational
  // point q of P next to it, which misses every OTHER surface with a face of the solid: the edges of the solid's faces
  // on P lie on those other surfaces, so the box's part in P meets no edge of them and is outside them all as z is;
  // nothing of the solid's boundary is between z and q, and q is asked (tbPointInSolid: exact for a rational point).
  // The same on a curved surface S with a face of the solid: z has a box of parameters U x V on a patch of S. The
  // patch over U x V is a connected piece of S that holds z and the patch's point q at rational parameters within
  // U x V, and it lies in its box in space (boxInSpace). When that box misses every other surface with a face of the
  // solid, the piece meets no edge of the solid's faces on S: all of it is outside those faces, as z is, and q -
  // a rational point - is on the same side of the solid's boundary as z.
  int whereOnPlane(int other, const std::vector<std::pair<Cand, int>>& cands, const std::vector<Cand>& onSurf) {
    std::string last = "no point to ask"; int tried = 0; Part& P = parts[(size_t)other];
    std::set<int> withFace; for (const TbFace& F : P.T->faces) withFace.insert(F.surf);
    for (size_t ci = 0; ci < cands.size(); ++ci) {
      const auto& cp = cands[ci];
      if (!flatS(cp.second)) {
        // (The proved points of a piece are mostly those on the sides of the patches: the box of parameters is made
        //  wider, into the patch, by a part d of it - it still holds z - and q is taken inside it, away from the sides
        //  and at parameters that are not dyadic: a point at dyadic parameters lies on the borders of the boxes of
        //  every search that halves the patch. A smaller d where the wider box does not miss the other surfaces.)
        const Cand& cs0 = onSurf[ci]; if (++tried > 8) break;
        for (double d : {1.0 / 64, 1.0 / 1024, 1.0 / 65536, 1.0 / 16777216}) {
          Cand cs = cs0; cs.U = Z{std::max(0.0, cs0.U.lo - d), std::min(1.0, cs0.U.hi + d)}; cs.V = Z{std::max(0.0, cs0.V.lo - d), std::min(1.0, cs0.V.hi + d)};
          Z X[3]; if (!boxOfCand(cs, X)) continue;
          const Q ul = Q::fromDouble(cs.U.lo), uh = Q::fromDouble(cs.U.hi), vl = Q::fromDouble(cs.V.lo), vh = Q::fromDouble(cs.V.hi);
          const V3 pt = W.surfaces[(size_t)cs.s][(size_t)cs.p].eval(ul + (uh - ul) * Q(BigInt(3), BigInt(7)), vl + (vh - vl) * Q(BigInt(4), BigInt(9)));
          Z H[3]; for (int k = 0; k < 3; ++k) { const double x = pt[k].toDouble(); H[k] = Z{std::min(X[k].lo, std::nextafter(x, -1e300)), std::max(X[k].hi, std::nextafter(x, 1e300))}; }
          bool clear = true; int budget = 200000;
          for (int s : withFace) { if (s == cp.second) continue;
            for (int p = 0; p < (int)P.T->surfaces[(size_t)s].size() && clear; ++p) { const auto& b = box[(size_t)s][(size_t)p]; bool far_ = false; for (size_t k = 0; k < 3; ++k) if (b[k] > H[k].hi || b[k + 3] < H[k].lo) far_ = true;
              if (!far_ && !patchMisses(P.C->I(s, p), Z{0, 1}, Z{0, 1}, H, 0, budget)) clear = false; } }
          if (!clear) { last = "a point of it is closer to another surface of the other solid than can be told apart"; continue; }
          try { return tbPointInSolid(*P.T, pt, opt); }
          catch (const BoolError& er) { if (er.stage == "internal") throw; last = er.what(); }
        }
        continue;
      }
      Z X[3]; if (!boxOfCand(cp.first, X)) continue;
      if (++tried > 8) break;
      const FlatPatch fl = flatPatch(W.surfaces[(size_t)cp.second][0]);
      const V3 mid(Q::fromDouble(0.5 * (X[0].lo + X[0].hi)), Q::fromDouble(0.5 * (X[1].lo + X[1].hi)), Q::fromDouble(0.5 * (X[2].lo + X[2].hi)));
      const V3 pt = mid - fl.n * ((dot(fl.n, mid) - fl.d) / dot(fl.n, fl.n));
      Z H[3]; for (int k = 0; k < 3; ++k) { const double x = pt[k].toDouble(); H[k] = Z{std::min(X[k].lo, std::nextafter(x, -1e300)), std::max(X[k].hi, std::nextafter(x, 1e300))}; }
      bool clear = true; int budget = 200000;
      for (int s : withFace) { if (s == cp.second) continue;
        for (int p = 0; p < (int)P.T->surfaces[(size_t)s].size() && clear; ++p) { const auto& b = box[(size_t)s][(size_t)p]; bool far_ = false; for (size_t k = 0; k < 3; ++k) if (b[k] > H[k].hi || b[k + 3] < H[k].lo) far_ = true;
          if (!far_ && !patchMisses(P.C->I(s, p), Z{0, 1}, Z{0, 1}, H, 0, budget)) clear = false; } }
      if (!clear) { last = "a point of it is closer to another surface of the other solid than can be told apart"; continue; }
      try { return tbPointInSolid(*P.T, pt, opt); }
      catch (const BoolError& er) { if (er.stage == "internal") throw; last = er.what(); }
    }
    throw refuse("an edge in a surface of the other solid that does not cross its boundary: inside it or outside is not decided: " + last);
  }
  // ---- a face of the result that narrows to a point (docs/DESIGN.md, "くびれた面"): at a vertex two of its edges
  // arrive and two leave - two corners of the face lie against each other there. A TbFace has one edge that arrives
  // and one that leaves at each of its vertices, so such a face is held as several faces of the same surface with the
  // same sign: one for each connected part of the region (its outer ring and the rings of its holes).
  //   which edges are one corner   the edges at the point are straight (the point is one of four or more planes), each
  //             leaves it along a rational direction and has the face on one side: in their order round the normal a
  //             ray with the face after it and the next ray, with the face before it, bound one corner. Exact: signs of
  //             determinants of rational normals.
  //   rings     the edges joined corner by corner. A ring that passes a point twice is a part that touches itself
  //             (a hole against the rim): not split, and refused by tbCheck as before.
  //   parts     every ring is a polygon of rational points: an outer ring (the face lies within it) or a hole, by the
  //             sign of its area; a hole belongs to the smallest outer ring that holds the middle of one of its edges
  //             (a ray in the plane, counted exactly). A face with a curved edge is not split (not yet).
  // false: the face is left as it is. What is proved of the faces made here - that every one is closed, and that they
  // do not run into one another - is proved by tbCheck, which takes them together as one region.
  bool splitFace(const TbSolid& R, const TbFace& F, std::vector<std::vector<TbUse>>& out, std::string& why) {
    const int n = (int)F.uses.size(); std::map<int, std::array<std::vector<int>, 2>> ends;  // the point -> the uses that leave it, that arrive
    std::vector<int> run((size_t)n, 0);
    for (int k = 0; k < n; ++k) { const TbEdge& e = R.edges[(size_t)F.uses[(size_t)k].edge]; if (e.closed) continue; const int r = run[(size_t)k] = runs(R, F, F.uses[(size_t)k]);
      ends[crep(r > 0 ? e.v0 : e.v1)][0].push_back(k); ends[crep(r > 0 ? e.v1 : e.v0)][1].push_back(k); }
    bool narrow = false; for (const auto& kv : ends) if (kv.second[0].size() != 1 || kv.second[1].size() != 1) narrow = true;
    if (!narrow) return false;
    why = "the face is not flat"; if (!plane(F.surf)) return false;
    const V3 N = Nn(F.surf); std::vector<int> up((size_t)n); for (int k = 0; k < n; ++k) up[(size_t)k] = k;
    std::function<int(int)> root = [&](int v) { return up[(size_t)v] == v ? v : up[(size_t)v] = root(up[(size_t)v]); };
    // every edge as a straight piece between two rational points, in the direction the face runs it; left: the face lies to the left of it, seen against N (+1), or to the right (-1) - the same for all
    std::vector<std::array<V3, 2>> seg((size_t)n); int left = 0;
    why = "the face has a curved edge";
    for (int k = 0; k < n; ++k) { const TbUse& u = F.uses[(size_t)k]; const TbEdge& e = R.edges[(size_t)u.edge]; if (e.closed || !plane(e.si) || !plane(e.sj)) return false;
      const int p0 = pointOfVertex(e.v0), p1 = pointOfVertex(e.v1); if (p0 < 0 || p1 < 0 || p0 == p1) return false;
      seg[(size_t)k] = run[(size_t)k] > 0 ? std::array<V3, 2>{pts[(size_t)p0], pts[(size_t)p1]} : std::array<V3, 2>{pts[(size_t)p1], pts[(size_t)p0]};
      const int l = dot(seg[(size_t)k][1] - seg[(size_t)k][0], cross(Nn(otherSurface(e, F.surf)), N)).sign() * u.side;
      if (l == 0 || (left != 0 && l != left)) throw BoolError("internal", "trimmed B-rep: the edges of a flat face do not have it on one side");
      left = l; }
    for (const auto& kv : ends) {
      const auto &lv = kv.second[0], &ar = kv.second[1];
      why = "at a vertex of the face more edges arrive than leave"; if (lv.size() != ar.size()) return false;
      if (lv.size() == 1) { up[(size_t)root(lv[0])] = root(ar[0]); continue; }
      struct Ray { int use; V3 D; int w; }; std::vector<Ray> rays;  // w: the face lies after the ray, going round N (+1), or before it (-1)
      for (int k : lv) rays.push_back(Ray{k, seg[(size_t)k][1] - seg[(size_t)k][0], left});
      for (int k : ar) rays.push_back(Ray{k, seg[(size_t)k][0] - seg[(size_t)k][1], -left});
      const V3 u0 = rays[0].D;
      auto half = [&](const V3& u) { const int c = dot(cross(u0, u), N).sign(); return c > 0 || (c == 0 && dot(u0, u).sign() > 0) ? 0 : 1; };
      std::sort(rays.begin(), rays.end(), [&](const Ray& a, const Ray& b) { const int ha = half(a.D), hb = half(b.D); if (ha != hb) return ha < hb; return dot(cross(a.D, b.D), N).sign() > 0; });
      const size_t m = rays.size();
      why = "two edges of the face leave a vertex along one line";
      for (size_t k = 0; k < m; ++k) { const V3 &a = rays[k].D, &b = rays[(k + 1) % m].D; if (isZero(cross(a, b)) && dot(a, b).sign() > 0) return false; }
      why = "the edges of the face at a vertex do not bound corners of it in turn";
      for (size_t k = 0; k < m; ++k) { if (rays[k].w < 0) continue; const Ray& nx = rays[(k + 1) % m]; if (nx.w > 0) return false; up[(size_t)root(rays[k].use)] = root(nx.use); }
    }
    // the rings; each passes a point once
    std::map<int, std::vector<int>> ringOf; for (int k = 0; k < n; ++k) ringOf[root(k)].push_back(k);
    auto once = [&](const std::vector<int>& us) { std::map<int, std::array<int, 2>> deg;
      for (int k : us) { const TbEdge& e = R.edges[(size_t)F.uses[(size_t)k].edge]; ++deg[crep(run[(size_t)k] > 0 ? e.v0 : e.v1)][0]; ++deg[crep(run[(size_t)k] > 0 ? e.v1 : e.v0)][1]; }
      for (const auto& kv : deg) if (kv.second[0] != 1 || kv.second[1] != 1) return false; return true; };
    struct Ring { std::vector<int> us; Q area; bool outer = false; int parent = -1; }; std::vector<Ring> rings;
    why = "one part of the face touches itself in a vertex (a hole against its rim)";
    for (const auto& kv : ringOf) { Ring g; g.us = kv.second; if (!once(g.us)) return false;
      g.area = Q(0); for (int k : g.us) g.area = g.area + dot(N, cross(seg[(size_t)k][0], seg[(size_t)k][1]));
      if (g.area.sign() == 0) throw BoolError("internal", "trimmed B-rep: a ring of a flat face without area");
      g.outer = g.area.sign() * left > 0; rings.push_back(std::move(g)); }
    // is the point X of the plane inside the ring (1) or outside (0)? -1: X lies on the ring, or no ray tells
    auto inside = [&](const Ring& g, const V3& X) {
      const V3 b1 = seg[(size_t)g.us[0]][1] - seg[(size_t)g.us[0]][0], b2 = cross(N, b1);
      static const long long dirs[8][4] = {{1, 1, 1, 3}, {1, 1, -2, 7}, {-1, 1, 3, 11}, {-1, 1, -5, 13}, {1, 1, 7, 5}, {-1, 1, 9, 4}, {3, 17, 1, 1}, {-4, 19, -1, 1}};
      for (int t = 0; t < 8; ++t) {
        const V3 r = b2 * Q(BigInt(dirs[t][0]), BigInt(dirs[t][1])) + b1 * Q(BigInt(dirs[t][2]), BigInt(dirs[t][3])); bool ok = true; int cnt = 0;
        for (int k : g.us) { const auto& ed = seg[(size_t)k]; const int sa = dot(N, cross(r, ed[0] - X)).sign(), sb = dot(N, cross(r, ed[1] - X)).sign(); if (sa == 0 || sb == 0) { ok = false; break; }
          if (sa == sb) continue; const V3 E = ed[1] - ed[0]; const int sg = dot(N, cross(ed[0] - X, E)).sign() * dot(N, cross(r, E)).sign();
          if (sg == 0) return -1;
          if (sg > 0) ++cnt; }
        if (ok) return cnt & 1;
      }
      return -1; };
    auto absQ = [](const Q& a) { return a.sign() < 0 ? Q(0) - a : a; };
    why = "a hole of the face is not found within one of its outer rings";
    for (size_t h = 0; h < rings.size(); ++h) { if (rings[h].outer) continue; const V3 X = (seg[(size_t)rings[h].us[0]][0] + seg[(size_t)rings[h].us[0]][1]) * Q(BigInt(1), BigInt(2));
      for (size_t o = 0; o < rings.size(); ++o) { if (!rings[o].outer) continue; const int in = inside(rings[o], X); if (in < 0) return false; if (!in) continue;
        if (rings[h].parent < 0 || absQ(rings[o].area) < absQ(rings[(size_t)rings[h].parent].area)) rings[h].parent = (int)o; }
      if (rings[h].parent < 0) return false; }
    why = "one part of the face touches itself in a vertex (two of its holes, or a hole and its rim)";
    out.clear();
    for (size_t o = 0; o < rings.size(); ++o) { if (!rings[o].outer) continue; std::vector<int> us = rings[o].us;
      for (size_t h = 0; h < rings.size(); ++h) if (!rings[h].outer && rings[h].parent == (int)o) us.insert(us.end(), rings[h].us.begin(), rings[h].us.end());
      if (!once(us)) return false;
      std::sort(us.begin(), us.end()); std::vector<TbUse> part; for (int k : us) part.push_back(F.uses[(size_t)k]); out.push_back(std::move(part)); }
    why = "the face is one part"; return out.size() >= 2;
  }
  // the quadrants of a solid round an edge of it: one of the four in the solid (a convex edge), or one out of it
  Quad quadOfEdge(int ei) const {
    const TbEdge& e = W.edges[(size_t)ei]; int fi = -1, fj = -1, ti = 0, tj = 0;  // the face on si lies on the side tj of sj; the face on sj on the side ti of si
    for (const auto& u : usesOf[(size_t)ei]) { if (u.first < 0) continue; if (W.faces[(size_t)u.first].surf == e.si) { fi = u.first; tj = u.second; } else { fj = u.first; ti = u.second; } }
    if (fi < 0 || fj < 0) throw BoolError("internal", "trimmed B-rep: an edge without a face on each of its surfaces");
    const bool convex = ti == -W.faces[(size_t)fi].sign;
    if (convex != (tj == -W.faces[(size_t)fj].sign)) throw refuse("the two faces of an edge do not bound a wedge (the solid has no inside along that edge)");
    Quad Qd; for (int a = 0; a < 2; ++a) for (int b = 0; b < 2; ++b) Qd.q[a][b] = ((a == ix(ti) && b == ix(tj)) == convex) ? 1 : 0;
    return Qd;
  }
  // what a piece of a curve is for a solid
  Kind kindOf(Cross& x, int c, int part) {
    Kind K; const int e = x.edgeOf[(size_t)c][(size_t)part], i = x.cv.i, j = x.cv.j;
    if (e >= 0) { K.e = e; if (twinOf(e) >= 0) { K.k = 4; return K; } K.k = 1; K.q = quadOfEdge(e); return K; }
    for (int r = 0; r < 2; ++r) { const int s = r ? j : i; if (!hasF[part][(size_t)s]) continue;
      for (int f : facesOn[s]) { if (partOfFace(f) != part || st(x, f, c) != 1) continue;
        if (K.k != 0 && std::getenv("GEONEL_TBDBG")) std::fprintf(stderr, "dbg: kindOf: the piece %d of the curve of %d %d is inside two faces of the solid %d: the second is the face %d on the surface %d (the first: kind %d)%c", c, i, j, part, f, s, K.k, 10);
        if (K.k != 0) throw refuse("a piece of a curve in two faces of one solid (its faces overlap, or pass through one another)");
        K.k = 2 + r; const int in = ix(-W.faces[(size_t)f].sign); for (int a = 0; a < 2; ++a) for (int b = 0; b < 2; ++b) K.q.q[a][b] = ((r ? b : a) == in) ? 1 : 0; } }
    return K;
  }
};
}  // namespace tbf_detail

// For the measurements only (tools/tb/tb_bool_step.cpp): after tbBooleanFlush, 1 when some piece of a curve had both
// solids next to it (they overlap, or lie against each other over an area: a union is then one body), 0 when none had.
// (Two solids without edges - whole balls - are not seen by it. Not part of the result, and no decision rests on it.)
inline int& tbFlushContact() { static int c = -1; return c; }
// A op B for two solids with faces in one plane. Throws BoolError("unsupported") with the reason where the result
// cannot be proved (the head of this file).
inline TbSolid tbBooleanFlushOn(const TbSolid& A0, const TbSolid& B0, Op op, const SsiOptions& opt, int prefer, int* curved, bool lines);
inline TbSolid tbBooleanFlushTry(const TbSolid& A0, const TbSolid& B0, Op op, const SsiOptions& opt, bool lines) {
  int curved = 0;
  try { return tbBooleanFlushOn(A0, B0, op, opt, 0, &curved, lines); }
  catch (const BoolError& e) {
    // (a curved surface of both: the patches of the first solid were taken for it. Where that is refused - a vertex of
    //  the second on a seam of the first, say - the patches of the second are tried; the first reason is the one told)
    if (e.stage == "internal") throw;
    if (curved != 0) { try { return tbBooleanFlushOn(A0, B0, op, opt, 1, &curved, lines); } catch (const BoolError& e2) { if (e2.stage == "internal") throw; } }
    // (Two solids read with tangent edges have their planes on patches of one size: the line of a plane of the one and
    //  a plane of the other then ends in sides of both patches at once, and is refused for that alone. Once more with
    //  the planes of the second on patches of another size - the same planes: nothing is decided by the size of a patch.)
    if (std::string(e.what()).find("the curve of a surface of one solid and a surface of the other") != std::string::npos && std::string(e.what()).find("closer than can be told apart") != std::string::npos && !std::getenv("GEONEL_TB_NOAUX")) {
      try { return tbBooleanFlushOn(A0, B0, op, opt, 2, &curved, lines); } catch (const BoolError& e2) { if (e2.stage == "internal") throw; } }
    throw;
  }
}
// Three or more planes through one line (an edge of one solid in the plane of a face of the other, edges of both on
// one line): what was done before is done first, as it was, and only where that is refused by that name the lines are
// taken as wholes (Flush::findLines) - so nothing that was solved before goes another way. GEONEL_TB_NOLINES: as before.
inline bool tbLinesRefusal(const BoolError& e) { return e.stage != "internal" && !std::getenv("GEONEL_TB_NOLINES") && std::string(e.what()).find("three planes through one line") != std::string::npos; }
inline TbSolid tbBooleanLines(const TbSolid& A0, const TbSolid& B0, Op op, const SsiOptions& opt, const BoolError& first) {
  try { return tbBooleanFlushTry(A0, B0, op, opt, true); }
  catch (const BoolError& e2) { if (e2.stage == "internal") throw; throw BoolError(first.stage, std::string(first.what()).substr(first.stage.size() + 2) + " / as lines of three or more planes: " + e2.what()); }
}
// Is the auxiliary plane of a tangent edge of one solid a plane of the other too (of a face, or of a tangent edge)?
// (Exact. tb_boolean.hpp asks where its own way has refused: the way of this file then takes the plane as one.)
inline bool tbAuxShared(const TbSolid& A, const TbSolid& B) {
  if (A.touch.empty() && B.touch.empty()) return false;
  if (std::getenv("GEONEL_TB_NOAUX")) return false;
  try { return tbf_detail::commonSurfaces(A, B).aux > 0; } catch (const BoolError& e) { if (e.stage == "internal") throw; return false; } catch (const std::runtime_error&) { return false; }
}
inline TbSolid tbBooleanFlush(const TbSolid& A0, const TbSolid& B0, Op op, const SsiOptions& opt) {
  try { return tbBooleanFlushTry(A0, B0, op, opt, false); }
  catch (const BoolError& e) { if (!tbLinesRefusal(e)) throw; return tbBooleanLines(A0, B0, op, opt, e); }
}
// A solid on surfaces without their poles (tbBoolean, "a pole of a patch lies on the other patch"). A side of a patch
// that is a single point - the apex of a cone, the pole of a cap of revolution - is cut off: every patch with such a
// side is replaced by its part over [d, 1] (or [0, 1 - d]) of the parameter across that side (partOf: the same
// polynomial over another range, exact), with one d for all the patches of the surface at that pole. The surface is
// then a part of what it was, with a free rim round the pole, and the solid is built and proved again on it (rebuildOn,
// tbBuild): a face that reaches into the part cut off is refused there (its edges are not found, or it runs over the
// free rim), so a solid that comes back has every face on the smaller surfaces, and is the same set of points.
// d is chosen in doubles (half the least distance of the points of the edges on the surface from the pole, at most):
// a choice of where to cut, nothing is proved by it. false: no surface with a face has a pole, or nothing could be cut.
inline bool tbCutPoles(const TbSolid& T, TbSolid& out, const SsiOptions& opt) {
  using namespace tbf_detail; const int nS = (int)T.surfaces.size(); std::vector<char> face((size_t)nS, 0); for (const TbFace& F : T.faces) face[(size_t)F.surf] = 1;
  std::vector<std::vector<BezierPatch>> surfaces = T.surfaces; bool any = false; Ctx C(T);
  for (int s = 0; s < nS; ++s) { if (!face[(size_t)s]) continue; const std::vector<BezierPatch>& S = T.surfaces[(size_t)s];
    // the poles of the surface: (point, the patches and sides at it)
    struct Pole { H4 X; std::vector<std::pair<int, int>> at; }; std::vector<Pole> poles;
    for (int p = 0; p < (int)S.size(); ++p) for (int k = 0; k < 4; ++k) { const std::vector<H4> sd = nsolid_detail::side(S[(size_t)p], k); if (!nsolid_detail::isPoint(sd)) continue;
      size_t q = 0; while (q < poles.size() && !nsolid_detail::samePoint(poles[q].X, sd[0])) ++q; if (q == poles.size()) poles.push_back({sd[0], {}}); poles[q].at.push_back({p, k}); }
    if (poles.empty()) continue;
    std::vector<std::array<double, 3>> pts;
    for (const TbEdge& E : T.edges) if (E.si == s || E.sj == s) for (const EdgePt& ep : edgePts(C, E)) pts.push_back(ep.X);
    std::vector<std::array<Q, 4>> range(S.size(), std::array<Q, 4>{{Q(0), Q(1), Q(0), Q(1)}});  // per patch: u from, to; v from, to
    bool cutS = false;
    for (const Pole& po : poles) { const double w = po.X[3].toDouble(), X[3] = {po.X[0].toDouble() / w, po.X[1].toDouble() / w, po.X[2].toDouble() / w};
      double least = 1e300; for (const auto& x : pts) least = std::min(least, std::sqrt((x[0] - X[0]) * (x[0] - X[0]) + (x[1] - X[1]) * (x[1] - X[1]) + (x[2] - X[2]) * (x[2] - X[2])));
      if (!(least < 1e300) || !(least > 0)) continue;
      for (int bits = 1; bits <= 10; ++bits) { const double d = 1.0 / (double)(1 << bits); double reach = 0;
        for (const auto& pk : po.at) for (int i = 0; i <= 8; ++i) { const double a = i / 8.0; double Y[3]; const int k = pk.second;
          C.D(s, pk.first).eval(k == 3 ? d : k == 1 ? 1 - d : a, k == 0 ? d : k == 2 ? 1 - d : a, Y);
          reach = std::max(reach, std::sqrt((Y[0] - X[0]) * (Y[0] - X[0]) + (Y[1] - X[1]) * (Y[1] - X[1]) + (Y[2] - X[2]) * (Y[2] - X[2]))); }
        if (!(reach <= 0.5 * least)) continue;
        const Q dq(BigInt(1), BigInt(1 << bits));
        for (const auto& pk : po.at) { auto& r = range[(size_t)pk.first]; const int k = pk.second; if (k == 0) r[2] = dq; if (k == 2) r[3] = Q(1) - dq; if (k == 3) r[0] = dq; if (k == 1) r[1] = Q(1) - dq; }
        cutS = true; break; } }
    if (!cutS) continue;
    for (size_t p = 0; p < S.size(); ++p) { const auto& r = range[p]; if (r[0].sign() == 0 && r[1] == Q(1) && r[2].sign() == 0 && r[3] == Q(1)) continue; const Q lo[2] = {r[0], r[2]}, hi[2] = {r[1], r[3]}; surfaces[(size_t)s][p] = partOf(S[p], lo, hi); }
    any = true; }
  if (!any) return false;
  std::vector<int> newS((size_t)nS), turn((size_t)nS, 1); for (int s = 0; s < nS; ++s) newS[(size_t)s] = s;
  try { out = rebuildOn(T, surfaces, newS, turn, opt); } catch (const BoolError& e) { if (e.stage == "internal") throw; return false; } catch (const std::runtime_error&) { return false; }
  return true;
}

// ---- (2026-12-19, work-equator36) a solid on OTHER PATCHES OF THE SAME SURFACES: the sides between two rows of patches moved
// A curve of two solids that runs along a side of a patch is refused (Mix::seamRuns: tbSeamRefusal, with the sides in
// tbSeamRefused). The surface does not care where its patches meet. Here the patches on the one side of such a line
// are made larger across it, and those on the other side smaller by the same strip:
//   P over its square and beyond the side by t (partOf: the same polynomial over another range - exact, also outside
//   [0, 1]); the patch P' across the side without the strip of width d along that side.
// That the surface is THE SAME SET OF POINTS is proved, not assumed: the strip added to P and the strip taken from P'
// must be the same patch - control point for control point up to c l^j (j: the row across the strip), which is the
// same rational patch with the parameter across it changed by s -> l s / (1 - s + l s), a map of [0, 1] onto itself
// for l > 0. Two rows of patches of a sphere, a torus, a cylinder or any surface of revolution made of arcs of one
// conic pass this; two patches of a spline surface that meet with a few derivatives only are different polynomials,
// do not pass it, and stay as they are (the refusal stands). t is found from d in doubles and taken as a rational
// (continued fractions) that the exact test then accepts or not: nothing is decided by doubles. Every weight of the
// new patches must be positive, and every side that was shared by two patches must be shared after (seamsOf). The
// solid is then built and proved again on the new patches (rebuildOn, tbBuild), as tbCutPoles does it.
// sides: the sides to move (their control points). round: another width of the strip (a line may be met again).
// false: no surface of T has such a side, or a surface that has one could not be made over (T is to be left as it is).
namespace tbf_detail {
// the rational w > 1 at which the curve g (control points, its end g(1) a corner of a patch) passes through X; false: none found
inline bool beyondEnd(const std::vector<H4>& g, const H4& X, Q& wOut) {
  const int n = (int)g.size() - 1; if (n < 1) return false;
  auto evalQ = [&](const Q& w) { std::vector<H4> c = g; for (int lvl = n; lvl >= 1; --lvl) for (int i = 0; i < lvl; ++i) for (int x = 0; x < 4; ++x) c[(size_t)i][(size_t)x] = c[(size_t)i][(size_t)x] * (Q(1) - w) + c[(size_t)i + 1][(size_t)x] * w; return c[0]; };
  std::vector<std::array<double, 4>> gd; for (const H4& h : g) gd.push_back({h[0].toDouble(), h[1].toDouble(), h[2].toDouble(), h[3].toDouble()});
  const double Xd[4] = {X[0].toDouble(), X[1].toDouble(), X[2].toDouble(), X[3].toDouble()};
  auto dist = [&](double w) { std::vector<std::array<double, 4>> c = gd; for (int lvl = n; lvl >= 1; --lvl) for (int i = 0; i < lvl; ++i) for (size_t x = 0; x < 4; ++x) c[(size_t)i][x] = c[(size_t)i][x] * (1 - w) + c[(size_t)i + 1][x] * w;
    double d = 0; for (size_t x = 0; x < 3; ++x) { const double e = c[0][x] / c[0][3] - Xd[x] / Xd[3]; d += e * e; } return d; };
  // (doubles: the nearest point of the curve beyond its end - a scan, then a search by thirds)
  double best = 1e300, wb = 0; for (int i = 1; i <= 400; ++i) { const double w = 1 + 0.01 * i, d = dist(w); if (std::isfinite(d) && d < best) { best = d; wb = w; } }
  if (!(best < 1e300)) return false;
  double lo = std::max(1.0, wb - 0.01), hi = wb + 0.01; for (int it = 0; it < 200; ++it) { const double a = lo + (hi - lo) / 3, b = hi - (hi - lo) / 3; if (dist(a) < dist(b)) hi = b; else lo = a; }
  const double w0 = 0.5 * (lo + hi); if (!(w0 > 1 + 1e-6)) return false;
  // (the rationals near it, by continued fractions: the first one the exact test accepts)
  double x = w0; long long p0 = 1, q0 = 0, p1 = (long long)std::floor(x), q1 = 1; x -= std::floor(x);
  for (int it = 0; it < 40; ++it) {
    const Q w = Q(BigInt(p1), BigInt(q1)); if (Q(1) < w) { const H4 Y = evalQ(w); if (Y[3].sign() > 0 && nsolid_detail::samePoint(Y, X)) { wOut = w; return true; } }
    if (!(x > 1e-13)) break; x = 1 / x; const double a = std::floor(x); x -= a; if (!(a < 1e9)) break;
    const long long p2 = (long long)a * p1 + p0, q2 = (long long)a * q1 + q0; if (q2 > 1000000000000LL || q2 <= 0) break; p0 = p1; q0 = q1; p1 = p2; q1 = q2;
  }
  return false;
}
// the part of B that is its square made longer by t beyond the side k (grow), or without the strip of width d along the side k
inline BezierPatch acrossSide(const BezierPatch& B, int k, const Q& from, const Q& to) {  // the parameter across the side k, measured from that side inwards, over [from, to] in place of [0, 1]
  Q lo[2] = {Q(0), Q(0)}, hi[2] = {Q(1), Q(1)}; const int ax = (k == 0 || k == 2) ? 1 : 0; const bool atOne = k == 1 || k == 2;
  if (atOne) { lo[ax] = Q(1) - to; hi[ax] = Q(1) - from; } else { lo[ax] = from; hi[ax] = to; }
  return partOf(B, lo, hi);
}
// the control points of a patch as rows across the side k: G[j][i], j = 0 the side k itself (as nsolid_detail::side runs), j rising inwards
inline std::vector<std::vector<H4>> rowsFrom(const BezierPatch& B, int k) {
  std::vector<std::vector<H4>> G; const int nAcross = (k == 0 || k == 2) ? B.dv : B.du;
  for (int j = 0; j <= nAcross; ++j) { std::vector<H4> r;
    if (k == 0) for (int i = 0; i <= B.du; ++i) r.push_back(B.at(i, j));
    if (k == 2) for (int i = B.du; i >= 0; --i) r.push_back(B.at(i, B.dv - j));
    if (k == 1) for (int i = 0; i <= B.dv; ++i) r.push_back(B.at(B.du - j, i));
    if (k == 3) for (int i = B.dv; i >= 0; --i) r.push_back(B.at(j, i));
    G.push_back(r); }
  return G;
}
// one line between two rows of patches of S, through the side k of the patch p, moved. false: not done (S is unchanged)
inline bool moveSeam(std::vector<BezierPatch>& S, int p, int k, const Q& d) {
  using nsolid_detail::side; using nsolid_detail::samePoint; using nsolid_detail::isPoint;
  const std::vector<std::array<SideMate, 4>> M = seamsOf(S);
  // the row: (patch, side) that grows, with its partner that shrinks; found along the line in both directions
  struct Item { int p, k; }; std::vector<Item> row; std::set<std::pair<int, int>> seen;
  std::vector<Item> queue{{p, k}};
  for (size_t qi = 0; qi < queue.size(); ++qi) {
    const Item it = queue[qi]; if (!seen.insert({it.p, it.k}).second) continue;
    const SideMate& mt = M[(size_t)it.p][(size_t)it.k]; if (mt.patch < 0 || mt.point || mt.patch == it.p) return false;  // (a border of the surface, or a patch that meets itself)
    if (seen.count({mt.patch, mt.side})) return false;  // (a patch on both sides of the line)
    row.push_back(it);
    const std::vector<H4> me = side(S[(size_t)it.p], it.k);
    for (int dir = 0; dir < 2; ++dir) {  // across the side before (the corner where this side starts) and the side after (where it ends)
      const int ka = dir == 0 ? (it.k + 3) % 4 : (it.k + 1) % 4; const H4& corner = dir == 0 ? me.front() : me.back();
      const SideMate& na = M[(size_t)it.p][(size_t)ka]; if (na.point) continue;  // (a pole: the line ends there)
      if (na.patch < 0) continue;  // (a border of the surface: the line ends there)
      const std::vector<H4> shared = side(S[(size_t)na.patch], na.side); if (samePoint(shared.front(), shared.back())) return false;
      int found = -1;
      for (int kb : {(na.side + 1) % 4, (na.side + 3) % 4}) { const std::vector<H4> c = side(S[(size_t)na.patch], kb); if (isPoint(c)) continue; if (samePoint(c.front(), corner) || samePoint(c.back(), corner)) { if (found >= 0) return false; found = kb; } }
      if (found < 0) return false;
      // (the side of the neighbour that goes on along the line lies on the same side of the line as this patch: its partner is the neighbour of this side's partner or the line is not one line - told below by seamsOf)
      queue.push_back({na.patch, found});
    }
  }
  for (const Item& it : row) if (seen.count({M[(size_t)it.p][(size_t)it.k].patch, M[(size_t)it.p][(size_t)it.k].side})) return false;
  std::vector<BezierPatch> N = S;
  for (const Item& it : row) {
    const SideMate& mt = M[(size_t)it.p][(size_t)it.k]; const BezierPatch &P = S[(size_t)it.p], &P2 = S[(size_t)mt.patch];
    const BezierPatch cut = acrossSide(P2, mt.side, d, Q(1)), strip2 = acrossSide(P2, mt.side, Q(0), d);
    // t: where the side of P before this one (it ends in the corner where this side starts), run on beyond its end, meets the new line
    const std::vector<H4> newSide = side(cut, mt.side); const H4& X = mt.same ? newSide.front() : newSide.back();
    std::vector<H4> g = side(P, (it.k + 3) % 4);
    if (isPoint(g)) { g = side(P, (it.k + 1) % 4); std::reverse(g.begin(), g.end()); if (isPoint(g)) return false; }
    else { /* the corner where this side starts */ }
    const H4& Xg = isPoint(side(P, (it.k + 3) % 4)) ? (mt.same ? newSide.back() : newSide.front()) : X;
    Q w; if (!beyondEnd(g, Xg, w)) return false;
    const Q t = w - Q(1);
    const BezierPatch grown = acrossSide(P, it.k, Q(0) - t, Q(1)), strip1 = acrossSide(grown, it.k, Q(0), t / (Q(1) + t));  // (the strip: the part of the grown patch beyond the old side)
    // the strip added and the strip taken away are one patch: rows from the old line (j = 0) to the new one
    std::vector<std::vector<H4>> G1 = rowsFrom(strip1, it.k), G2 = rowsFrom(strip2, mt.side);
    std::reverse(G1.begin(), G1.end());  // (strip1 lies beyond the side k: its row at the old line is its innermost)
    if (!mt.same) for (auto& r : G2) std::reverse(r.begin(), r.end());
    if (G1.size() != G2.size() || G1[0].size() != G2[0].size()) return false;
    int wi = -1; for (size_t i = 0; i < G1[0].size() && wi < 0; ++i) if (G2[0][i][3].sign() != 0) wi = (int)i; if (wi < 0) return false;
    const Q c = G1[0][(size_t)wi][3] / G2[0][(size_t)wi][3]; if (c.sign() <= 0) return false;
    Q l(1); if (G1.size() > 1) { if (G2[1][(size_t)wi][3].sign() == 0) return false; l = G1[1][(size_t)wi][3] / (c * G2[1][(size_t)wi][3]); } if (l.sign() <= 0) return false;
    Q f = c; for (size_t j = 0; j < G1.size(); ++j) { for (size_t i = 0; i < G1[j].size(); ++i) for (size_t x = 0; x < 4; ++x) if (G1[j][i][x] != f * G2[j][i][x]) return false; f = f * l; }
    for (const BezierPatch* B : {&grown, &cut}) for (const H4& h : B->h) if (h[3].sign() <= 0) return false;
    N[(size_t)it.p] = grown; N[(size_t)mt.patch] = cut;
  }
  // every side that was shared is shared, every pole is a pole, every border a border
  std::vector<std::array<SideMate, 4>> M2; try { M2 = seamsOf(N); } catch (const BoolError& e) { if (e.stage == "internal") throw; return false; }
  for (size_t a = 0; a < M.size(); ++a) for (size_t b = 0; b < 4; ++b) if (M[a][b].patch != M2[a][b].patch || M[a][b].side != M2[a][b].side || M[a][b].point != M2[a][b].point) return false;
  S = N; return true;
}
}  // namespace tbf_detail
inline bool tbSeamsAway(const TbSolid& T, const std::vector<std::vector<H4>>& sides, TbSolid& out, const SsiOptions& opt, int round) {
  using namespace tbf_detail; const int nS = (int)T.surfaces.size(); std::vector<char> face((size_t)nS, 0); for (const TbFace& F : T.faces) face[(size_t)F.surf] = 1;
  std::vector<std::vector<BezierPatch>> surfaces = T.surfaces; bool any = false;
  const Q d(BigInt(3 + 2 * (round % 3)), BigInt(16 << (round / 3)));  // (3/16, 5/16, 7/16, 3/32, ...)
  for (int s = 0; s < nS; ++s) { if (!face[(size_t)s]) continue; std::vector<BezierPatch>& S = surfaces[(size_t)s];
    for (const std::vector<H4>& sd : sides) {
      // (found anew for every line: the patches changed with the line before)
      int hp = -1, hk = -1;
      for (int p = 0; p < (int)S.size() && hp < 0; ++p) for (int k = 0; k < 4 && hp < 0; ++k) { const std::vector<H4> c = nsolid_detail::side(S[(size_t)p], k); if (c.size() != sd.size() || nsolid_detail::isPoint(c)) continue;
        if (nsolid_detail::sameCurve(c, sd) || nsolid_detail::sameCurve(c, nsolid_detail::reversed(sd))) { hp = p; hk = k; } }
      if (hp < 0) continue;
      try { if (!moveSeam(S, hp, hk, d)) return false; } catch (const BoolError& e) { if (e.stage == "internal") throw; return false; } catch (const std::runtime_error&) { return false; }
      any = true; } }
  if (!any) return false;
  std::vector<int> newS((size_t)nS), turn((size_t)nS, 1); for (int s = 0; s < nS; ++s) newS[(size_t)s] = s;
  try { out = rebuildOn(T, surfaces, newS, turn, opt); } catch (const BoolError& e) { if (e.stage == "internal") throw; return false; } catch (const std::runtime_error&) { return false; }
  return true;
}
// Do a curved surface with a face of the one solid and one of the other lie on one quadric, where their patches are
// near each other? (Exact. tb_boolean.hpp asks before it searches for anything, as it asks for flush planes.)
inline bool tbSameCurved(const TbSolid& A, const TbSolid& B) {
  using namespace tbf_detail;
  auto curvedOf = [](const TbSolid& T) { std::set<int> ss; for (const TbFace& F : T.faces) if (!T.surfaces[(size_t)F.surf].empty() && !flatPatch(T.surfaces[(size_t)F.surf][0]).flat) ss.insert(F.surf); return ss; };
  auto boxes = [](const std::vector<BezierPatch>& S) { std::vector<std::array<double, 6>> v;
    for (const BezierPatch& bp : S) { std::array<double, 6> bx{1e300, 1e300, 1e300, -1e300, -1e300, -1e300};
      for (const H4& c : bp.h) { const double w = c[3].toDouble(); for (size_t k = 0; k < 3; ++k) { const double x = c[k].toDouble() / w, pad = 1e-11 * (1 + std::fabs(x)); bx[k] = std::min(bx[k], x - pad); bx[k + 3] = std::max(bx[k + 3], x + pad); } }
      v.push_back(bx); }
    return v; };
  const std::set<int> sa = curvedOf(A), sb = curvedOf(B); if (sa.empty() || sb.empty()) return false;
  std::map<int, std::vector<std::array<double, 6>>> ba, bb; std::map<int, TbQuadric> qa, qb;
  for (int i : sa) ba[i] = boxes(A.surfaces[(size_t)i]); for (int j : sb) bb[j] = boxes(B.surfaces[(size_t)j]);
  for (int i : sa) for (int j : sb) {
    bool meet = false; for (const auto& x : ba[i]) { for (const auto& y : bb[j]) if (boxesMeet(x, y)) { meet = true; break; } if (meet) break; }
    if (!meet) continue;
    if (!qa.count(i)) qa[i] = quadricOf(A.surfaces[(size_t)i]); if (!qa[i].ok) continue;
    if (!qb.count(j)) qb[j] = quadricOf(B.surfaces[(size_t)j]); if (!qb[j].ok) continue;
    if (qa[i].c == qb[j].c) return true;
  }
  return false;
}
inline TbSolid tbBooleanFlushOn(const TbSolid& A0, const TbSolid& B0, Op op, const SsiOptions& opt, int prefer, int* curved, bool lines) {
  using namespace tbf_detail; tbFlushContact() = 0; TbTick tickAll("flush"); TbStage stage; stage("flush: rebuild");
  const Common cm = commonSurfaces(A0, B0, prefer); if (curved) *curved = cm.curved;
  TbSolid A, B;
  try { A = rebuildOn(A0, cm.surfaces, cm.sA, cm.tA, opt); B = rebuildOn(B0, cm.surfaces, cm.sB, cm.tB, opt); }
  catch (const BoolError& e) { if (e.stage == "internal") throw; throw BoolError(e.stage, std::string(e.what()) + " (flush faces: a solid built again on the planes of both)"); }
  catch (const std::runtime_error& e) { throw wrapErr(e, "flush faces: a solid built again on the planes of both"); }
  stage("flush: start");
  Flush M; M.opt = opt; M.touchOk = !std::getenv("GEONEL_TB_NOTOUCH"); M.touchApartOn = !std::getenv("GEONEL_TB_NOTOUCHAPART"); M.cornersOn = !std::getenv("GEONEL_TB_NOCORNER"); M.curvedOn = tbFlushCurvedCorners(); M.linesOn = lines && M.cornersOn;
  for (const TbSolid* T : {&A0, &B0, (const TbSolid*)&A, (const TbSolid*)&B}) for (const TbCorner& K : T->corners) M.cornerX.push_back(K.X);  // (the exact points of the corners, as the solids hold them: Flush::noteCorners)
  M.add(A); M.addSecond(B); M.start();
  TbSolid& W = M.W; const int nS = (int)W.surfaces.size();
  for (int k = 0; k < 2; ++k) M.hasF[k].assign((size_t)nS, 0);
  for (int f = 0; f < (int)W.faces.size(); ++f) { M.hasF[M.partOfFace(f)][(size_t)W.faces[(size_t)f].surf] = 1; M.facesOn[W.faces[(size_t)f].surf].push_back(f); }
  { std::vector<std::pair<int, int>> keys; for (const auto& kv : W.pairs) if (M.needed(kv.first.first, kv.first.second)) keys.push_back(kv.first); for (const auto& k : keys) M.widen(k.first, k.second); }
  M.nodesAsGiven();
  for (int v = 0; v < M.oldV; ++v) M.ensureOn(v);
  M.cornerNodes();
  stage("flush: the points of the surfaces of each solid on");
  // ---- the points of the surfaces of each solid on the edges of the other
  // (An edge in a plane P, and a cylinder C of the other solid that touches P - a tangent edge between them, with its
  //  auxiliary plane M through the axis and the line of contact, all proved exactly, geoOf: C meets P in that line
  //  alone, and the line is all of P in M. The points of C on the edge are the points of M on it - found as points
  //  of three surfaces that cross, where those of P, C and the edge's other surface are a tangency that no search
  //  proves. An edge on C cut by P: its points in M are those on the line and those on the cylinder's other line in
  //  M, which only cut the edge once more than needed.)
  // (Two cylinders that touch one plane P along one line - one auxiliary plane M for both - touch each other along
  //  it and meet nowhere else: the same for an edge on the one cut by the other.)
  std::map<std::pair<int, int>, std::set<int>> onLine;  // (the plane P and the auxiliary plane M of a line of contact: the surfaces that touch along it)
  if (!std::getenv("GEONEL_TB_NOAUX")) for (const auto& kv : W.touch) { const Flush::TanGeo& G = M.geoOf(kv.first); if (!G.ok) continue; onLine[{G.P, G.Mx}].insert(G.P); onLine[{G.P, G.Mx}].insert(G.C); }
  std::set<std::pair<int, int>> cutDone; auto cutOnce = [&](int e, int x) { if (cutDone.insert({e, x}).second) M.cut(e, x); };
  for (int e = 0; e < (int)W.edges.size(); ++e) { const int other = 1 - M.partOfEdge(e);
    for (int x = 0; x < nS; ++x) { if (!M.hasF[other][(size_t)x]) continue; int via = x; bool none = false;
      if (!onLine.empty()) for (int s_ : {W.edges[(size_t)e].si, W.edges[(size_t)e].sj}) { if (s_ == x) continue;
        for (const auto& ln : onLine) { if (!ln.second.count(s_) || !ln.second.count(x)) continue;
          // (an edge in M itself, on a surface that touches x along the line: the edge is the line of contact - all
          //  of it in x - or the cylinder's other line in M, which x does not meet: no single points either way)
          if (ln.first.second == W.edges[(size_t)e].si || ln.first.second == W.edges[(size_t)e].sj) none = true; else via = ln.first.second; } }
      if (!none) cutOnce(e, via); } }
  // (a tangent edge in a plane that carries a face of the other solid: the edges of that face are cut by the auxiliary
  // surface too, so that the tangent edge is cut where it passes through the face's boundary - and is then refused
  // unless all of it is outside the face: the edge has one face here, and the plane's other side is not told by it)
  for (int e = 0; e < (int)W.edges.size(); ++e) { if (M.twinOf(e) < 0) continue; const int s = W.edges[(size_t)e].si, aux = W.edges[(size_t)e].sj, other = 1 - M.partOfEdge(e); if (!M.hasF[other][(size_t)s]) continue;
    for (int g = M.parts[(size_t)other].e0; g < M.parts[(size_t)other].e1; ++g) if (W.edges[(size_t)g].si == s || W.edges[(size_t)g].sj == s) cutOnce(g, aux); }
  M.retraceAll2(); M.linkDups(); M.pairTwins2(); M.corners();
  stage("flush: the curves those with an edge and those of a");
  // ---- the curves: those with an edge, and those of a surface with a face of A and one with a face of B
  { std::vector<std::pair<int, int>> keys; for (const auto& kv : M.edgesOfPair) keys.push_back(kv.first);
    for (int i = 0; i < nS; ++i) for (int j = i + 1; j < nS; ++j) if (M.needed(i, j) && !M.edgesOfPair.count({i, j})) { if (W.pairs.count({i, j}) || M.makePair2(i, j)) keys.push_back({i, j}); }
    M.C->arcs.clear(); for (const auto& k : keys) M.makeCross(k.first, k.second); }
  M.findLines();
  stage("flush: every piece of an edge what it is for its ow");
  // ---- every piece of an edge: what it is for its own solid and for the other
  struct Piece { Cross* x; int c; Kind k[2]; int where[2]; int site; };
  std::vector<Piece> pieces; std::map<std::pair<Cross*, int>, int> pieceAt;
  for (auto& kv : M.X) { Cross& x = kv.second; if (M.lineOf.count(kv.first)) continue;  // (the curves on a line of three or more planes: below, by the line)
    for (int c = 0; c < (int)x.cv.ch.size(); ++c) { if (x.edgeOf[(size_t)c][0] < 0 && x.edgeOf[(size_t)c][1] < 0) continue;
      Piece p; p.x = &x; p.c = c; p.where[0] = p.where[1] = -1; p.site = -1; pieceAt[{&x, c}] = (int)pieces.size(); pieces.push_back(p); } }
  stage("flush: A tangent edge along which the other solid h");
  // ---- A tangent edge along which the other solid has a face or an edge of its own (docs/DESIGN.md, "接する辺に沿う
  // 相手の面・辺"). The two halves of the tangent edge are pieces of two curves - of the plane P and of the cylinder C
  // with the auxiliary plane M - that are one line. Round that line the three surfaces cut space into six sectors:
  //   0  between M (outside the cylinder) and P, on the + side of M       5  the same on the - side of M
  //   1  between P and C on the + side of M (it narrows to nothing)       4  the same on the - side
  //   2  between C and M (inside the cylinder) on the + side              3  the same on the - side
  // bounded by the six half surfaces P+, C+, M in, C-, P-, M out. A solid is in a sector or not; the result's sectors
  // follow by the operation, and where exactly two half surfaces separate in from out the line is an edge of the
  // result: of P and M or of C and M (an edge like any other), or of P and C on opposite sides of M (the tangent
  // edge, kept as the two halves of the solid that has it), or of P and C on ONE side of M: the sector 1 or 4 alone is
  // outside the result (a groove of angle zero between the two faces) or alone inside it (a blade) - a CUSP edge
  // (tb.hpp, tbCuspAllowed; docs/DESIGN.md, "尖りの辺"): the two halves again, each a piece of its own curve with M, twins
  // of one another, whichever solid each of them is from. Two halves of one surface: within a face. More than two: refused.
  struct Site { int q0, q1; Flush::TanGeo G; int mode[2]; Kind k[2]; int e[2][2]; };  // q0: the piece on P and M, q1: on C and M; mode: 4 a tangent edge of that solid, 1: told by the curve of P and M, 2: by that of C and M
  std::vector<Site> sites;
  { auto twinEdge = [&](int q, int part) { const int e = pieces[(size_t)q].x->edgeOf[(size_t)pieces[(size_t)q].c][(size_t)part]; return e >= 0 && M.twinOf(e) >= 0 ? e : -1; };
    auto twinPiece = [&](int q, int part) -> int {  // the piece of the other half: the same ends
      const Piece& p = pieces[(size_t)q]; const int t = M.twinOf(twinEdge(q, part)); const TbEdge& T = W.edges[(size_t)t]; Cross* y = M.crossOf(T.si, T.sj); if (!y) return -1;
      const Chain& ch = p.x->cv.ch[(size_t)p.c]; int hit = -1;
      for (int c2 = 0; c2 < (int)y->cv.ch.size(); ++c2) { if (y->edgeOf[(size_t)c2][(size_t)part] != t) continue; const Chain& d = y->cv.ch[(size_t)c2]; if (d.closed != ch.closed) continue;
        if (!ch.closed) { const int a0 = W.same[(size_t)ch.v0], a1 = W.same[(size_t)ch.v1], b0 = W.same[(size_t)d.v0], b1 = W.same[(size_t)d.v1]; if (!((a0 == b0 && a1 == b1) || (a0 == b1 && a1 == b0))) continue; }
        if (hit >= 0) return -1; hit = c2; }
      if (hit < 0) return -1; const auto it = pieceAt.find({y, hit}); return it == pieceAt.end() ? -1 : it->second; };
    // does the solid have a face through the piece on the piece's own surface s (its edge there, or the piece inside a face)?
    auto faceThrough = [&](int q, int part, int s_) { const Piece& p = pieces[(size_t)q]; if (p.x->edgeOf[(size_t)p.c][(size_t)part] >= 0) return true;
      if (M.hasF[part][(size_t)s_]) for (int f : M.facesOn[s_]) if (M.partOfFace(f) == part && M.st(*p.x, f, p.c) == 1) return true; return false; };
    const std::string notYet0 = "flush faces: a tangent edge along a face or an edge of the other solid (not yet";
    auto notYet = [&](const char* what) { return refuse(notYet0 + ": " + what + ")"); };
    for (int q = 0; q < (int)pieces.size(); ++q) for (int part = 0; part < 2; ++part) {
      if (pieces[(size_t)q].site >= 0) break; const int e = twinEdge(q, part); if (e < 0) continue;
      const int q2 = twinPiece(q, part), ot = 1 - part; if (q2 < 0 || pieces[(size_t)q2].site >= 0) continue;  // (no twin piece: as before)
      const int sF = W.faces[(size_t)M.usesOf[(size_t)e][0].first].surf, sT = W.faces[(size_t)M.usesOf[(size_t)M.twinOf(e)][0].first].surf;
      const Flush::TanGeo& G = M.geoOf({std::min(sF, sT), std::max(sF, sT)});
      const int te = twinEdge(q, ot), te2 = twinEdge(q2, ot);
      if (te < 0 && te2 < 0 && !G.ok) continue;  // (not a plane and a cylinder: as before - refused where the other solid has anything along it)
      if ((te >= 0) != (te2 >= 0)) throw notYet("a tangent edge of the other solid along one of its halves only");
      if (!G.ok || G.Mx != otherSurface(W.edges[(size_t)e], sF)) throw notYet("not the edge of a plane and a cylinder with a plane through the axis");
      Site S; S.G = G; S.q0 = sF == G.P ? q : q2; S.q1 = sF == G.P ? q2 : q; S.mode[part] = 4; S.e[part][0] = sF == G.P ? e : M.twinOf(e); S.e[part][1] = M.twinOf(S.e[part][0]); S.e[ot][0] = S.e[ot][1] = -1;
      if (te >= 0) { if (twinPiece(q, ot) != q2) throw notYet("the halves of the two tangent edges do not pair up"); S.mode[ot] = 4; S.e[ot][0] = sF == G.P ? te : te2; S.e[ot][1] = sF == G.P ? te2 : te; if (M.twinOf(S.e[ot][0]) != S.e[ot][1]) throw notYet("the halves of the two tangent edges do not pair up"); }
      else {
        const bool hasP = faceThrough(S.q0, ot, G.P), hasC = faceThrough(S.q1, ot, G.C);
        if (hasP && hasC) throw refuse("flush faces: faces of a solid on two surfaces that touch, through the curve along which they touch, and no tangent edge there");
        if (hasC) { S.mode[ot] = 2; S.k[ot] = M.kindOf(*pieces[(size_t)S.q1].x, pieces[(size_t)S.q1].c, ot); }
        else { S.mode[ot] = 1; S.k[ot] = M.kindOf(*pieces[(size_t)S.q0].x, pieces[(size_t)S.q0].c, ot);
          if (!hasP && S.k[ot].k == 0) { if (M.kindOf(*pieces[(size_t)S.q1].x, pieces[(size_t)S.q1].c, ot).k != 0) throw notYet("the two halves do not agree about the other solid"); continue; } }  // (nothing of the other solid along it: as before)
        if (S.k[ot].k == 0 || S.k[ot].k == 4) throw BoolError("internal", "trimmed B-rep: a face through a piece that is neither its edge nor inside it");
      }
      pieces[(size_t)S.q0].site = pieces[(size_t)S.q1].site = (int)sites.size(); sites.push_back(S);
    } }
  for (Piece& p : pieces) {
    if (p.site >= 0) { p.k[0].k = p.k[1].k = 5; continue; }  // (5: told by the site - on the boundary of both solids as far as the pieces know)
    for (int part = 0; part < 2; ++part) p.k[part] = M.kindOf(*p.x, p.c, part);
    // (a tangent edge that is no site - not a straight line between a plane and a cylinder with a plane through the axis,
    //  or its halves do not pair up -, and the other solid has a face or an edge along it: refused, as before)
    for (int part = 0; part < 2; ++part) if (p.k[part].k == 4 && p.k[1 - part].k != 0) throw refuse("flush faces: a tangent edge along a face or an edge of the other solid (not yet)"); }
  stage("flush: a piece that is neither an edge of the other");
  // ---- a piece that is neither an edge of the other solid nor in a face of it: inside that solid or outside
  const int nV = (int)W.vertices.size();
  for (int part = 0; part < 2; ++part) {  // (part: the solid that is asked about; the pieces are edges of the other)
    std::vector<char> rim((size_t)nV, 0);  // the vertices on the boundary of this solid
    auto rep = [&](int v) { return W.same[(size_t)v]; };
    for (int v = 0; v < nV; ++v) { if (v < M.oldV && M.vertexOfPart[part][(size_t)v]) rim[(size_t)rep(v)] = 1; for (const auto& er : M.at[(size_t)v]) if (M.partOfEdge(er.first) == part) rim[(size_t)rep(v)] = 1; }
    for (const Piece& p : pieces) if (p.k[part].k != 0) for (int v : {p.x->cv.ch[(size_t)p.c].v0, p.x->cv.ch[(size_t)p.c].v1}) if (v >= 0) rim[(size_t)rep(v)] = 1;
    // (A point of four or more planes, one of them with a face of this solid: taken as a point of its boundary - nothing
    //  is handed on through it, and nothing is told there by one edge or one face: round such a point the solid is not
    //  the quadrants of one edge. The pieces that end there are told at their other end, or asked by a point.)
    for (size_t K = 0; K < M.clsRep.size(); ++K) for (int x : M.clsS[K]) if (M.hasF[part][(size_t)x]) rim[(size_t)rep(M.clsRep[K])] = 1;
    // (the points where a line of three or more planes is cut: the same - nothing is handed on through them)
    for (const auto& L : M.lines) for (int p : L.pt) for (int v : M.ptV[(size_t)p]) if (v < nV) rim[(size_t)rep(v)] = 1;
    std::vector<int> todo;
    for (size_t q = 0; q < pieces.size(); ++q) {
      Piece& p = pieces[q]; if (p.k[part].k != 0) continue;
      const XCurve& cv = p.x->cv; const Chain& ch = cv.ch[(size_t)p.c]; int w = -1;
      auto tell = [&](int x) { if (w < 0) w = x; else if (w != x) throw refuse("a piece of an edge is inside the other solid at one end and outside at the other without passing through its boundary between (the edge touches the other solid's boundary)"); };
      for (int end = 0; end < 2; ++end) {
        const int v = end ? ch.v1 : ch.v0; if (v < 0 || M.clsOf(v) >= 0) continue; const TbVertex& V = W.vertices[(size_t)v];
        int z = -1; for (int k = 0; k < 3; ++k) if (V.s[k] != cv.i && V.s[k] != cv.j) z = V.s[k];
        const int eps = (end ? -1 : 1) * crossSign(cv.i, cv.j, V);
        // (an edge of the solid through the point, or from it: its quadrants on the side of the third surface the piece is on)
        for (const auto& er : M.at[(size_t)v]) { if (M.partOfEdge(er.first) != part || M.twinOf(er.first) >= 0) continue; const TbEdge& e = W.edges[(size_t)er.first];
          if (e.si == cv.i && e.sj == cv.j) continue;
          if (e.si != z && e.sj != z) throw BoolError("internal", "trimmed B-rep: an edge through a point of three other surfaces");
          const Quad Qd = M.quadOfEdge(er.first); const bool zFirst = e.si == z; const int a0 = zFirst ? Qd.q[ix(eps)][0] : Qd.q[0][ix(eps)], a1 = zFirst ? Qd.q[ix(eps)][1] : Qd.q[1][ix(eps)];
          if (a0 != a1) throw refuse("a piece of an edge lies in a face of the other solid beyond a vertex of it, by the edges that meet there, and not by the face itself (four surfaces through one point)");
          tell(a0); }
        // (within a face of the solid on the third surface: every piece of the curves of that surface through the point is inside the face)
        if (z >= 0 && M.hasF[part][(size_t)z]) for (int f : M.facesOn[z]) { if (M.partOfFace(f) != part) continue; int cnt = 0, in = 0, some = 0;
          for (int pq : {cv.i, cv.j}) { Cross* y = M.crossOf(pq, z); if (!y) continue; for (const auto* m : {&y->cv.arrive, &y->cv.leave}) { const auto jt = m->find(v); if (jt == m->end()) continue; const int s = M.st(*y, f, jt->second); ++cnt; if (s == 1) ++in; if (s != 0) ++some; } }
          if (some) rim[(size_t)rep(v)] = 1;
          if (cnt >= 2 && in == cnt) tell(eps == W.faces[(size_t)f].sign ? 0 : 1); }
      }
      p.where[part] = w; if (w < 0) todo.push_back((int)q);
    }
    // (handed on through the vertices that are not on the boundary)
    std::map<int, int> known;
    auto note = [&](int v, int w) { if (v < 0 || rim[(size_t)rep(v)]) return; const auto it = known.find(rep(v)); if (it == known.end()) known[rep(v)] = w; else if (it->second != w) throw refuse("the edges that meet in a vertex are on different sides of the other solid's boundary (a vertex on a face of the other solid)"); };
    for (const Piece& p : pieces) if (p.k[part].k == 0 && p.where[part] >= 0) { note(p.x->cv.ch[(size_t)p.c].v0, p.where[part]); note(p.x->cv.ch[(size_t)p.c].v1, p.where[part]); }
    for (bool more = true; more;) { more = false;
      for (int q : todo) { Piece& p = pieces[(size_t)q]; if (p.where[part] >= 0) continue; const Chain& ch = p.x->cv.ch[(size_t)p.c];
        for (int v : {ch.v0, ch.v1}) { if (v < 0 || rim[(size_t)rep(v)]) continue; const auto it = known.find(rep(v)); if (it != known.end()) { p.where[part] = it->second; break; } }
        if (p.where[part] >= 0) { note(ch.v0, p.where[part]); note(ch.v1, p.where[part]); more = true; } } }
    // (a lot none of which is told: by a point)
    std::map<int, std::vector<int>> lots; std::map<int, int> up;
    std::function<int(int)> root = [&](int v) { const auto it = up.find(v); if (it == up.end()) { up[v] = v; return v; } if (it->second == v) return v; const int r = root(it->second); up[v] = r; return r; };
    int free_ = -1;  // (a piece without ends, or with both ends on the boundary: a lot of its own)
    for (int q : todo) { const Piece& p = pieces[(size_t)q]; if (p.where[part] >= 0) continue; const Chain& ch = p.x->cv.ch[(size_t)p.c]; int r = -1;
      for (int v : {ch.v0, ch.v1}) { if (v < 0 || rim[(size_t)rep(v)]) continue; if (r < 0) r = root(rep(v)); else up[root(rep(v))] = r; }
      (void)r; }
    for (int q : todo) { const Piece& p = pieces[(size_t)q]; if (p.where[part] >= 0) continue; const Chain& ch = p.x->cv.ch[(size_t)p.c]; int r = 0; bool any = false;
      for (int v : {ch.v0, ch.v1}) if (v >= 0 && !rim[(size_t)rep(v)]) { r = root(rep(v)); any = true; }
      lots[any ? r : free_--].push_back(q); }
    for (const auto& lot : lots) {
      std::vector<Cand> first, second, onSurf; std::vector<std::pair<Cand, int>> planar;
      for (int q : lot.second) { const Piece& p = pieces[(size_t)q]; const XCurve& cv = p.x->cv; const TbPair& pr = M.C->pair(cv.i, cv.j);
        for (const TbStep& s : cv.ch[(size_t)p.c].steps) for (int n : {s.n0, s.n1}) { const SsiNode& nd = pr.I.pairs[(size_t)s.a][(size_t)s.b].nodes[(size_t)n];
          const Cand cd{cv.i, pr.pa[(size_t)s.a], zOf(nd.x[0]), zOf(nd.x[1])}; int on = 0, plane = -1;
          // (a point on a surface with a face of the solid that is asked has no box that misses all of those surfaces)
          std::set<int> ss{cv.i, cv.j}; if (nd.kind == 2 && nd.coord >= 0) { if (rim[(size_t)rep(nd.coord)]) continue; for (int k = 0; k < 3; ++k) ss.insert(W.vertices[(size_t)nd.coord].s[k]); }
          for (int x : ss) if (M.hasF[part][(size_t)x]) { ++on; plane = x; }
          if (on == 0) (nd.kind == 2 ? second : first).push_back(cd);
          else if (on == 1 && (plane == cv.i || plane == cv.j)) { planar.push_back({cd, plane}); onSurf.push_back(plane == cv.i ? cd : Cand{cv.j, pr.pb[(size_t)s.b], zOf(nd.x[2]), zOf(nd.x[3])}); } } }
      first.insert(first.end(), second.begin(), second.end());
      if (std::getenv("GEONEL_TBDBG")) { std::printf("dbg: lot (part %d): %zu pieces, first %zu planar %zu:", part, lot.second.size(), first.size(), planar.size()); for (int q : lot.second) { const Piece& p = pieces[(size_t)q]; const Chain& ch = p.x->cv.ch[(size_t)p.c]; std::printf(" [surfaces %d %d (hasF %d %d) chain %d closed %d v %d %d rim %d %d steps %zu]", p.x->cv.i, p.x->cv.j, (int)M.hasF[part][(size_t)p.x->cv.i], (int)M.hasF[part][(size_t)p.x->cv.j], p.c, (int)ch.closed, ch.v0, ch.v1, ch.v0 < 0 ? -1 : (int)rim[(size_t)rep(ch.v0)], ch.v1 < 0 ? -1 : (int)rim[(size_t)rep(ch.v1)], ch.steps.size()); } std::printf("%c", 10); }
      int w = -1;
      try {
        if (!first.empty()) { try { w = M.whereIs(part, first); } catch (const BoolError& er) { if (er.stage == "internal" || planar.empty()) throw; } }
        if (w < 0) w = M.whereOnPlane(part, planar, onSurf);
      } catch (const BoolError& er) {
        // (A straight piece between two vertices of three planes each: its middle is a rational point of the piece
        //  itself, known exactly. The piece is cut wherever a surface with a face of the solid meets it and is neither
        //  an edge of the solid nor in a face of it, so no point of it is on the solid's boundary: the middle is asked.)
        if (er.stage == "internal") throw;
        for (int q : lot.second) { if (w >= 0) break; const Piece& p = pieces[(size_t)q]; const Chain& ch = p.x->cv.ch[(size_t)p.c]; if (ch.closed || ch.dead || ch.v0 < 0 || ch.v1 < 0 || !M.plane(p.x->cv.i) || !M.plane(p.x->cv.j)) continue;
          const int p0 = M.pointOfVertex(ch.v0), p1 = M.pointOfVertex(ch.v1); if (p0 < 0 || p1 < 0 || p0 == p1) continue;
          try { w = tbPointInSolid(*M.parts[(size_t)part].T, (M.pts[(size_t)p0] + M.pts[(size_t)p1]) * Q(BigInt(1), BigInt(2)), opt); } catch (const BoolError& e2) { if (e2.stage == "internal") throw; } }
        // (A straight piece with an end that is not a point of three planes - the line of two planes is cut there by a
        //  curved surface: the line is known exactly (a rational point o of it and its direction d), and each end is
        //  known within a box in space (the box of the vertex on the first plane), which bounds d . (x - o) at that end
        //  by exact rational arithmetic on the corners of the box. Where the two ranges are apart, the point of the line
        //  at a rational value between them is a point of the piece itself - the piece is the part of the line between
        //  its two ends -, known exactly, and it is asked as above. Where they are not apart, nothing is asked.)
        if (!std::getenv("GEONEL_TB_NOLINEPT")) for (int q : lot.second) { if (w >= 0) break; const Piece& p = pieces[(size_t)q]; const XCurve& cv = p.x->cv; const Chain& ch = cv.ch[(size_t)p.c];
          if (ch.closed || ch.dead || ch.v0 < 0 || ch.v1 < 0) continue; const FlatPatch *fi = M.plane(cv.i), *fj = M.plane(cv.j); if (!fi || !fj) continue;
          const V3 d = cross(fi->n, fj->n); const Q dd = dot(d, d); if (dd.sign() == 0) continue;
          const V3 o = (cross(fj->n, d) * fi->d + cross(d, fi->n) * fj->d) * (Q(1) / dd);
          Q tl[2], th[2]; bool ok = true;
          for (int end = 0; end < 2 && ok; ++end) { const int v = end ? ch.v1 : ch.v0; const int pv = M.pointOfVertex(v);
            if (pv >= 0) { tl[end] = th[end] = dot(d, M.pts[(size_t)pv] - o); continue; }
            const TbVertex& V = W.vertices[(size_t)v]; int k = 0; while (k < 3 && V.s[k] != cv.i) ++k; if (k == 3) { ok = false; break; }
            Z X[3]; if (!M.boxOfCand(Cand{cv.i, V.p[k], zOf(V.pt.x[2 * k]), zOf(V.pt.x[2 * k + 1])}, X)) { ok = false; break; }
            Q lo(0), hi(0); for (int c = 0; c < 3; ++c) { const Q a = d[c] * (Q::fromDouble(X[c].lo) - o[c]), b = d[c] * (Q::fromDouble(X[c].hi) - o[c]); const bool up = (b - a).sign() >= 0; lo = lo + (up ? a : b); hi = hi + (up ? b : a); }
            tl[end] = lo; th[end] = hi; }
          if (!ok) continue; Q t;
          if ((tl[1] - th[0]).sign() > 0) t = (tl[1] + th[0]) * Q(BigInt(1), BigInt(2)); else if ((tl[0] - th[1]).sign() > 0) t = (tl[0] + th[1]) * Q(BigInt(1), BigInt(2)); else continue;
          try { w = tbPointInSolid(*M.parts[(size_t)part].T, o + d * (t / dd), opt); } catch (const BoolError& e2) { if (e2.stage == "internal") throw; } }
        if (w < 0) throw;
      }
      for (int q : lot.second) pieces[(size_t)q].where[part] = w;
    }
  }
  stage("flush: the result for every piece the quadrants of");
  // ---- the result: for every piece the quadrants of the result, and from them the faces along it
  struct Out { Cross* x; int c; int n; std::array<int, 3> use[2]; int orig; };  // use: (surface, sign, side)
  std::vector<Out> outs; std::map<std::pair<Cross*, int>, int> outAt;
  // (the pieces that are no edge of the result but lie WITHIN a face of it - both halves of one surface part inside from
  //  outside along them: where two flush faces that look the same way have become one, the seam between them. Kept for
  //  the faces that touch themselves in a point, below: sign 0 - the sign of the face is not recorded.)
  struct Seam { Cross* x; int c, s, sign; }; std::vector<Seam> seams;
  auto combine = [&](const Quad& qa, const Quad& qb, Cross* x, int c) {
    if ((qa.q[0][0] | qa.q[0][1] | qa.q[1][0] | qa.q[1][1]) && (qb.q[0][0] | qb.q[0][1] | qb.q[1][0] | qb.q[1][1])) tbFlushContact() = 1;
    int r[2][2]; for (int a = 0; a < 2; ++a) for (int b = 0; b < 2; ++b) r[a][b] = op == Op::Union ? (qa.q[a][b] | qb.q[a][b]) : op == Op::Intersection ? (qa.q[a][b] & qb.q[a][b]) : (qa.q[a][b] & (1 - qb.q[a][b]));
    const bool hi[2] = {r[0][0] != r[1][0], r[0][1] != r[1][1]}, hj[2] = {r[0][0] != r[0][1], r[1][0] != r[1][1]};  // hi[b]: the half of the first surface on the side b of the second separates in from out
    const int n = (int)hi[0] + hi[1] + hj[0] + hj[1];
    if (n == 2 && ((hi[0] && hi[1]) || (hj[0] && hj[1]))) seams.push_back(Seam{x, c, hi[0] ? x->cv.i : x->cv.j, r[0][0] ? 1 : -1});  // (within one face of the result: on that surface, with that sign)
    if (n == 0 || (n == 2 && ((hi[0] && hi[1]) || (hj[0] && hj[1])))) return;  // (nothing there, or within one face)
    if (n != 2) throw refuse("two parts of the result touch along an edge (the result is not a solid there)");
    const int b = hi[1] ? 1 : 0, a = hj[1] ? 1 : 0; Out o; o.x = x; o.c = c; o.n = 2; o.orig = -1;
    o.use[0] = {x->cv.i, r[0][b] ? 1 : -1, b ? 1 : -1}; o.use[1] = {x->cv.j, r[a][0] ? 1 : -1, a ? 1 : -1};
    if (x->cv.ch[(size_t)c].dead) throw refuse("the curve of two faces, inside both, runs out of the surface of one of them");
    outAt[{x, c}] = (int)outs.size(); outs.push_back(o);
  };
  auto uniform = [](int w) { Quad Qd; for (int a = 0; a < 2; ++a) for (int b = 0; b < 2; ++b) Qd.q[a][b] = w; return Qd; };
  const int want[2] = {op == Op::Intersection ? 1 : 0, op == Op::Union ? 0 : 1};
  std::map<std::array<int, 4>, int> newTwin;  // (the cusp edges of the result that are of neither solid: {P, C, side of P's half, side of C's half} -> their number)
  // the other half of a tangent edge, by the number its pieces go by (Out::orig): an edge of W, or 2n and 2n + 1 above them (newTwin)
  auto twinOrig = [&](int o) { const int nE0 = (int)W.edges.size(); return o < nE0 ? M.twinOf(o) : nE0 + ((o - nE0) ^ 1); };
  for (const Site& S : sites) {
    const Flush::TanGeo& G = S.G; const Piece &p0 = pieces[(size_t)S.q0], &p1 = pieces[(size_t)S.q1]; int oc[2][6], tSide[2] = {0, 0}, tSideC[2] = {0, 0};
    auto walk = [&](int* o, const int* bd, int seedAt, int seed) { int n = 0; for (int k = 0; k < 6; ++k) n += bd[k]; if (n % 2) throw BoolError("internal", "trimmed B-rep: an odd number of faces of a solid round a line");
      o[seedAt] = seed; for (int t = 1; t < 6; ++t) { const int k = (seedAt + t) % 6, prev = (k + 5) % 6; o[k] = bd[prev] ? 1 - o[prev] : o[prev]; } };
    for (int part = 0; part < 2; ++part) {
      int bd[6] = {0, 0, 0, 0, 0, 0};  // P+, C+, M in, C-, P-, M out: the half surface between sector k and k + 1
      if (S.mode[part] == 4) {
        const int eP = S.e[part][0], eC = S.e[part][1], tP = M.usesOf[(size_t)eP][0].second, tC = M.usesOf[(size_t)eC][0].second;
        const TbFace &fP = W.faces[(size_t)M.usesOf[(size_t)eP][0].first], &fC = W.faces[(size_t)M.usesOf[(size_t)eC][0].first];
        if (fP.surf != G.P || fC.surf != G.C) throw BoolError("internal", "trimmed B-rep: the halves of a tangent edge are not on its plane and its cylinder");
        // (tC = -tP: the smooth tangent edge. tC = tP: a cusp edge of this solid - the same two half surfaces are its
        //  boundary here, and the sectors follow from them in the same way)
        bd[tP > 0 ? 0 : 4] = 1; bd[tC > 0 ? 1 : 3] = 1; tSide[part] = tP; tSideC[part] = tC;
        walk(oc[part], bd, tP > 0 ? 0 : 5, fP.sign == G.cP ? 1 : 0);  // (the solid is on the side -sign of its face's normal; sector 0 / 5 is on the side -cP of P)
        if (oc[part][tC > 0 ? 2 : 3] != (-fC.sign == G.iC ? 1 : 0)) throw refuse("flush faces: the two faces of a tangent edge do not bound the solid on one side (their outsides do not agree)");
        continue;
      }
      const bool byP = S.mode[part] == 1; const Piece& p = byP ? p0 : p1; const int s1 = byP ? G.P : G.C, in1 = byP ? G.cP : G.iC; const Quad& Qd = S.k[part].q; const bool first = p.x->cv.i == s1;
      if (!first && p.x->cv.j != s1) throw BoolError("internal", "trimmed B-rep: a piece at a tangent edge on another curve");
      auto qAt = [&](int side1, int sideM) { return first ? Qd.q[ix(side1)][ix(sideM)] : Qd.q[ix(sideM)][ix(side1)]; };
      bd[byP ? 0 : 1] = qAt(1, 1) != qAt(-1, 1); bd[byP ? 4 : 3] = qAt(1, -1) != qAt(-1, -1); bd[2] = qAt(in1, 1) != qAt(in1, -1); bd[5] = qAt(-in1, 1) != qAt(-in1, -1);
      // (told by the curve of P and M: sector 0 is the quadrant on the side -cP of P and + of M; by that of C and M: sector 2 is the quadrant inside the cylinder on the + side of M)
      walk(oc[part], bd, byP ? 0 : 2, byP ? qAt(-G.cP, 1) : qAt(G.iC, 1));
      if (byP ? oc[part][5] != qAt(-G.cP, -1) : oc[part][3] != qAt(G.iC, -1)) throw BoolError("internal", "trimmed B-rep: the quadrants of a solid round a tangent edge of the other do not close");
    }
    int r[6], cut[6], n = 0; bool both = false;
    for (int k = 0; k < 6; ++k) { const int a_ = oc[0][k], b_ = oc[1][k]; if (a_ && b_) both = true; r[k] = op == Op::Union ? (a_ | b_) : op == Op::Intersection ? (a_ & b_) : (a_ & (1 - b_)); }
    if (both) tbFlushContact() = 1;
    for (int k = 0; k < 6; ++k) { cut[k] = r[k] != r[(k + 1) % 6]; n += cut[k]; }
    if (n == 2 && cut[0] && cut[4]) seams.push_back(Seam{p0.x, p0.c, G.P, r[0] ? G.cP : -G.cP});
    if (n == 2 && cut[1] && cut[3]) seams.push_back(Seam{p1.x, p1.c, G.C, r[2] ? -G.iC : G.iC});
    if (n == 2 && cut[2] && cut[5]) { seams.push_back(Seam{p0.x, p0.c, G.Mx, 0}); seams.push_back(Seam{p1.x, p1.c, G.Mx, 0}); }
    if (n == 0 || (n == 2 && ((cut[0] && cut[4]) || (cut[1] && cut[3]) || (cut[2] && cut[5])))) continue;  // (nothing there, or within one face)
    if (n != 2) throw refuse("two parts of the result touch along an edge (the result is not a solid there)");
    const bool cusp = (cut[0] && cut[1]) || (cut[3] && cut[4]);
    if (cusp && (!tbCuspAllowed() || std::getenv("GEONEL_TB_NOCUSP"))) throw refuse("the result has two faces that touch along an edge on one side of it (a cusp: not a solid with a smooth or a sharp edge there)");
    if (p0.x->cv.ch[(size_t)p0.c].dead || p1.x->cv.ch[(size_t)p1.c].dead) throw refuse("the curve of two faces, inside both, runs out of the surface of one of them");
    // (the sign of a face: the solid is on the side -sign of its normal)
    auto useP = [&](int t) { return std::array<int, 3>{{G.P, r[t > 0 ? 0 : 5] ? G.cP : -G.cP, t}}; };
    auto useC = [&](int t) { return std::array<int, 3>{{G.C, r[t > 0 ? 2 : 3] ? -G.iC : G.iC, t}}; };
    auto useM = [&](bool in, int in1) { return std::array<int, 3>{{G.Mx, r[in ? 2 : 0] ? -1 : 1, in ? in1 : -in1}}; };
    const int tP = cut[0] ? 1 : cut[4] ? -1 : 0, tC = cut[1] ? 1 : cut[3] ? -1 : 0;
    if (tP && tC) {  // (the tangent edge: the two halves of the solid that has it)
      int from = -1; for (int part = 0; part < 2; ++part) if (S.mode[part] == 4 && tSide[part] == tP && tSideC[part] == tC && from < 0) from = part;
      if (from < 0 && (!tbCuspAllowed() || std::getenv("GEONEL_TB_NOCUSP"))) throw refuse("flush faces: a tangent edge of the result that is not one of either solid");
      // (A tangent edge that neither solid has as it is - a cusp whose half on P is of the one solid and whose half on
      //  C is of the other; or, where a solid has a cusp edge here, the smooth edge of its two other halves (a box
      //  without the blade a fillet left: the fillet again): the two pieces are twins by a number of their own, one for
      //  every two surfaces and sides, so that pieces that follow one another are one edge as those of a solid's own
      //  tangent edge are. What the two surfaces are to each other - W.touch - is the same for every such edge.)
      int oP = from >= 0 ? S.e[from][0] : -1, oC = from >= 0 ? S.e[from][1] : -1;
      if (from < 0) { const std::array<int, 4> key{{G.P, G.C, tP, tC}}; auto it = newTwin.find(key); if (it == newTwin.end()) it = newTwin.emplace(key, (int)newTwin.size()).first; oP = (int)W.edges.size() + 2 * it->second; oC = oP + 1; }
      Out o; o.x = p0.x; o.c = p0.c; o.n = 1; o.orig = oP; o.use[0] = useP(tP); o.use[1] = {-1, 0, 0}; outAt[{o.x, o.c}] = (int)outs.size(); outs.push_back(o);
      o.x = p1.x; o.c = p1.c; o.orig = oC; o.use[0] = useC(tC); outAt[{o.x, o.c}] = (int)outs.size(); outs.push_back(o);
      continue;
    }
    const Piece& p = tP ? p0 : p1; const std::array<int, 3> u1 = tP ? useP(tP) : useC(tC), uM = useM(cut[2] != 0, tP ? G.cP : G.iC);
    Out o; o.x = p.x; o.c = p.c; o.n = 2; o.orig = -1; const bool first = p.x->cv.i == u1[0]; o.use[0] = first ? u1 : uM; o.use[1] = first ? uM : u1;
    outAt[{o.x, o.c}] = (int)outs.size(); outs.push_back(o);
  }
  for (const Piece& p : pieces) {
    if (p.site >= 0) continue;
    int tw = -1; for (int part = 0; part < 2; ++part) if (p.k[part].k == 4) tw = part;
    if (tw >= 0) {  // (one half of a tangent edge: kept as it is where it is on the side of the other solid that is asked)
      if (p.where[1 - tw] != want[tw]) continue;
      const int e = p.k[tw].e, f = M.usesOf[(size_t)e][0].first; Out o; o.x = p.x; o.c = p.c; o.n = 1; o.orig = e;
      o.use[0] = {W.faces[(size_t)f].surf, (tw == 1 && op == Op::Difference) ? -W.faces[(size_t)f].sign : W.faces[(size_t)f].sign, M.usesOf[(size_t)e][0].second}; o.use[1] = {-1, 0, 0};
      outAt[{p.x, p.c}] = (int)outs.size(); outs.push_back(o); continue;
    }
    Quad q[2]; for (int part = 0; part < 2; ++part) q[part] = p.k[part].k == 0 ? uniform(p.where[part]) : p.k[part].q;
    combine(q[0], q[1], p.x, p.c);
  }
  // (the pieces that are no edge of either solid: in a face of A on one surface and in a face of B on the other)
  for (auto& kv : M.X) { Cross& x = kv.second; const int i = x.cv.i, j = x.cv.j; if (!M.needed(i, j) || M.lineOf.count(kv.first)) continue;
    for (int c = 0; c < (int)x.cv.ch.size(); ++c) { if (x.edgeOf[(size_t)c][0] >= 0 || x.edgeOf[(size_t)c][1] >= 0) continue;
      bool cand = false;
      for (int part = 0; part < 2 && !cand; ++part) {  // (a face of `part` on i and a face of the other on j: asked of the first only where the second is not known to be out)
        if (!M.hasF[part][(size_t)i] || !M.hasF[1 - part][(size_t)j]) continue;
        bool maybe = false; for (int g : M.facesOn[j]) if (M.partOfFace(g) != part && M.statusOf(x, g).st[(size_t)c] != 0) maybe = true; if (!maybe) continue;
        bool inI = false; for (int f : M.facesOn[i]) if (M.partOfFace(f) == part && M.st(x, f, c) == 1) inI = true; if (!inI) continue;
        for (int g : M.facesOn[j]) if (M.partOfFace(g) != part && M.st(x, g, c) == 1) cand = true;
      }
      if (!cand) continue;
      const Kind ka = M.kindOf(x, c, 0), kb = M.kindOf(x, c, 1);
      if (ka.k < 2 || kb.k < 2 || ka.k == kb.k) throw BoolError("internal", "trimmed B-rep: a piece in a face of each solid that is not");
      combine(ka.q, kb.q, &x, c);
    } }
  stage("flush: the lines of three or more planes every piec");
  // ---- the lines of three or more planes: every piece between two cuts by the sectors round it (Flush::solveLine); an
  // edge of the result there is a piece of the curve of its two planes (or several that follow one another)
  for (auto& L : M.lines) for (int k = 1; k < (int)L.pt.size(); ++k) M.solveLine(L, k, op);
  for (const auto& lk : M.lineOf) { Cross& x = M.X.at(lk.first); auto& L = M.lines[(size_t)lk.second]; const int i = x.cv.i, j = x.cv.j, n = (int)L.pt.size();
    for (int c = 0; c < (int)x.cv.ch.size(); ++c) { const Chain& ch = x.cv.ch[(size_t)c]; int lo, hi; M.piecesOver(L, x.cv, ch, lo, hi); lo = std::max(lo, 1); hi = std::min(hi, n);
      int with = 0, first = -1;
      for (int k = lo; k < hi; ++k) { const auto& r = L.res[(size_t)k]; if (r.i == i && r.j == j) { ++with; if (first < 0) first = k; } for (int sf : {i, j}) if (r.within.count(sf) || r.unknown) seams.push_back(Seam{&x, c, sf, 0}); }
      if (!with) continue;
      if (ch.dead) throw refuse("the curve of two faces, inside both, runs out of the surface of one of them");
      if (with != hi - lo) throw refuse("an edge of the result ends on a line of three or more planes where the curve of its two planes is not cut");
      const auto& r0 = L.res[(size_t)first];
      for (int k = lo; k < hi; ++k) { auto& r = L.res[(size_t)k]; if (r.use[0] != r0.use[0] || r.use[1] != r0.use[1]) throw refuse("an edge of the result on a line of three or more planes changes its faces where the curve of its two planes is not cut"); if (r.claimed) throw BoolError("internal", "trimmed B-rep: two pieces of a curve over one piece of a line"); r.claimed = true; }
      Out o; o.x = &x; o.c = c; o.n = 2; o.orig = -1; o.use[0] = r0.use[0]; o.use[1] = r0.use[1]; outAt[{&x, c}] = (int)outs.size(); outs.push_back(o); } }
  for (const auto& L : M.lines) for (const auto& r : L.res) if (r.i >= 0 && !r.claimed) throw refuse("an edge of the result on a line of three or more planes, between two planes whose curve was not made there");
  stage("flush: pieces that follow one another through a poi");
  // ---- pieces that follow one another through a point where nothing else ends are one edge
  // (The point, not the entry of the table: the vertices of a solid with tangent edges that are one point - `same` -
  //  are counted as one. Where two edges of a face touch each other in a point - the curves of the face with two
  //  surfaces that touch, cut by a third - the solid has four edges that end there, two on each curve, in two vertices
  //  of one class; counted apart, each vertex has two ends and each pair would become one edge that passes THROUGH
  //  the point where the other passes too: two edges of a face with a common point that is no vertex, which tbCheck
  //  cannot prove not to cross (touchApart) and refuses. docs/DESIGN.md, "接点の頂点を辺の途中に溶かさない".
  //  The two halves of a tangent edge are one edge of the solid, in two entries of one point: counted once (the half
  //  with the smaller number), so that the pieces of a tangent edge are put together where they were before.)
  auto pointOfV = [&](int v) { const int r = M.crep(v); return tbFlushJoinBySame() && r >= 0 && (size_t)r < W.same.size() ? W.same[(size_t)r] : r; };
  std::vector<int> valence((size_t)nV, 0);
  for (const Out& o : outs) { const Chain& ch = o.x->cv.ch[(size_t)o.c]; if (ch.closed) continue;
    if (tbFlushJoinBySame() && M.tangent && o.orig >= 0) { const int t = twinOrig(o.orig); if (t >= 0 && t < o.orig) continue; }
    ++valence[(size_t)pointOfV(ch.v0)]; ++valence[(size_t)pointOfV(ch.v1)]; }
  std::vector<int> nextOut(outs.size(), -1), prevOut(outs.size(), -1);
  for (size_t k = 0; k < outs.size(); ++k) { const Out& o = outs[k]; const Chain& ch = o.x->cv.ch[(size_t)o.c]; if (ch.closed || valence[(size_t)pointOfV(ch.v1)] != 2) continue;
    const auto lt = o.x->cv.leave.find(ch.v1); if (lt == o.x->cv.leave.end()) continue; const auto ot = outAt.find({o.x, lt->second}); if (ot == outAt.end()) continue;
    const Out& o2 = outs[(size_t)ot->second]; if (o2.n != o.n || o2.use[0] != o.use[0] || o2.use[1] != o.use[1] || o2.orig != o.orig) continue;
    nextOut[k] = ot->second; prevOut[(size_t)ot->second] = (int)k; }
  TbSolid R; R.surfaces = W.surfaces; R.vertices = W.vertices; R.pairs = W.pairs;
  std::map<std::pair<int, int>, int> faceOf; std::vector<int> origOf; std::vector<std::pair<Cross*, int>> firstPiece; std::vector<std::array<int, 4>> wasAt; std::vector<std::vector<size_t>> outsOf;  // wasAt: the edges of the two solids that the first piece of an edge of the result lies on - of the first solid, of the second -, and those of the last (-1: none); outsOf: its pieces
  auto faceFor = [&](int s, int sign) { const auto it = faceOf.find({s, sign}); if (it != faceOf.end()) return it->second; TbFace F; F.surf = s; F.sign = sign; R.faces.push_back(F); return faceOf[{s, sign}] = (int)R.faces.size() - 1; };
  std::vector<char> done(outs.size(), 0);
  for (int pass = 0; pass < 2; ++pass) for (size_t k = 0; k < outs.size(); ++k) {
    if (done[k] || (pass == 0 && prevOut[k] >= 0)) continue;  // (pass 1: what is left are rings of pieces - closed edges)
    const Out& o = outs[k]; TbEdge e; e.si = o.x->cv.i; e.sj = o.x->cv.j; const Chain& c0 = o.x->cv.ch[(size_t)o.c]; e.v0 = c0.v0; e.closed = c0.closed; size_t q = k;
    outsOf.emplace_back();
    for (;;) { done[q] = 1; outsOf.back().push_back(q); const Chain& ch = outs[q].x->cv.ch[(size_t)outs[q].c]; e.steps.insert(e.steps.end(), ch.steps.begin(), ch.steps.end()); e.v1 = ch.v1; if (nextOut[q] < 0) break; q = (size_t)nextOut[q]; if (q == k) { e.closed = true; break; } }
    if (e.closed) e.v0 = e.v1 = -1;
    const int id = (int)R.edges.size(); R.edges.push_back(std::move(e)); origOf.push_back(o.orig);
    { const std::array<int, 2> &ea = outs[k].x->edgeOf[(size_t)outs[k].c], &eb = outs[q].x->edgeOf[(size_t)outs[q].c]; wasAt.push_back({{ea[0], ea[1], eb[0], eb[1]}}); firstPiece.push_back({o.x, o.c}); }
    for (int u = 0; u < o.n; ++u) R.faces[(size_t)faceFor(o.use[(size_t)u][0], o.use[(size_t)u][1])].uses.push_back(TbUse{id, o.use[(size_t)u][2]});
  }
  if (M.tangent) {  // (the books of tangent edges go on: the pieces of the two halves of one pair up - the same ends)
    R.twin.assign(R.edges.size(), -1); R.same = W.same; R.touch = W.touch;
    for (size_t a = 0; a < R.edges.size(); ++a) { if (origOf[a] < 0 || R.twin[a] >= 0) continue; int hit = -1;
      for (size_t b = 0; b < R.edges.size(); ++b) { if (b == a || origOf[b] != twinOrig(origOf[a]) || R.edges[a].closed != R.edges[b].closed) continue;
        if (!R.edges[a].closed) { const int a0 = W.same[(size_t)R.edges[a].v0], a1 = W.same[(size_t)R.edges[a].v1], b0 = W.same[(size_t)R.edges[b].v0], b1 = W.same[(size_t)R.edges[b].v1]; if (!((a0 == b0 && a1 == b1) || (a0 == b1 && a1 == b0))) continue; }
        if (hit >= 0) throw refuse("the pieces of the two halves of a tangent edge do not pair up (two between the same points)"); hit = (int)b; }
      if (hit < 0 || R.twin[(size_t)hit] >= 0) throw refuse("the pieces of the two halves of a tangent edge do not pair up (the other solid's boundary passes along the tangent edge, or cannot be told apart from doing so)");
      R.twin[a] = hit; R.twin[(size_t)hit] = (int)a; }
  }
  stage("flush: a face that narrows to a point one face for");
  // ---- a face that narrows to a point: one face for each of its parts (Flush::splitFace)
  std::string narrowWhy;
  if (!std::getenv("GEONEL_TB_NOSPLIT")) { const size_t nF0 = R.faces.size();
    for (size_t fi = 0; fi < nF0; ++fi) { std::vector<std::vector<TbUse>> part; std::string why; const TbFace F0 = R.faces[fi];
      if (!M.splitFace(R, F0, part, why)) { if (!why.empty() && narrowWhy.empty()) narrowWhy = why; continue; }
      R.faces[fi].uses = part[0];
      for (size_t k = 1; k < part.size(); ++k) { TbFace G; G.surf = F0.surf; G.sign = F0.sign; G.uses = part[k]; R.faces.push_back(std::move(G)); } } }
  stage("flush: a face that touches itself in a point of tangent edges");
  // ---- a face that touches itself in a point where tangent edges meet: one face for each face of the solid there
  // (docs/DESIGN.md, "接点の頂点を辺の途中に溶かさない"). The faces of the result are made one for a surface and a
  // sign; a solid with tangent edges may have two faces on one surface that touch in a point (two edges of each end
  // there: the curves of the surface with two surfaces that touch, cut by a third), and put together they are a face
  // with two edges that leave the point and two that arrive, which tbCheck refuses. Here the edges at such a point are
  // paired as the solid had them: an edge that leaves and an edge that arrives are of one part where both are pieces of
  // edges of ONE face of one of the two solids on this surface, with the face on the side it was. (Why that is the
  // pairing: the edges of the face that end in the point are then exactly those of that solid, each with the face on
  // the side it had; the sectors between them near the point are in the face or not as they were, so two edges bound
  // one corner of the face now where they did before. Nothing is taken on trust: tbCheck proves the faces made.)
  // The rings that follow are put to the faces they came from; a ring without a piece of an edge of either solid, or
  // an end that is no such piece at such a point: the face is left as it is (and refused by tbCheck, as before).
  // (2026-12-20: the same where a solid has a corner with a curved surface - the lunes of a cone or a sphere between
  //  the planes of a hole meet in the corners, as faces of their own on one surface. The vertices of a corner are one
  //  point by the books of W; R has those books for this step only, where it has no tangent edges.)
  const bool cornerSame = !M.tangent && !M.curvedPt.empty() && R.same.empty();
  if (cornerSame) { R.same = W.same; R.same.resize(R.vertices.size()); for (size_t v = W.same.size(); v < R.same.size(); ++v) R.same[v] = (int)v; }
  if ((M.tangent || cornerSame) && tbFlushJoinBySame()) { const size_t nF1 = R.faces.size(); const bool dbg = std::getenv("GEONEL_TBDBG") != nullptr;
    std::map<std::pair<int, int>, std::pair<int, int>> wasOn;  // (edge of W, surface) -> (its face there, the side); face -2: two faces
    for (int f = 0; f < (int)W.faces.size(); ++f) for (const TbUse& u : W.faces[(size_t)f].uses) { const std::pair<int, int> key{u.edge, W.faces[(size_t)f].surf}; const auto it = wasOn.find(key); if (it == wasOn.end()) wasOn[key] = {f, u.side}; else it->second.first = -2; }
    // The faces of the two solids on the surface s that hold a piece of a curve of s next to it, on the side `side`
    // of the curve's other surface (0: on either side). A piece that is an edge of a solid: the face of that solid
    // it is an edge of, where that face lies on the side asked - and no other face of that solid (the faces of a
    // solid on one surface have no point in common, and an edge of the solid lies in none but its own two). A piece
    // that is no edge of the solid: its faces that the piece lies inside (Flush::st: 1 - decided exactly, as for every
    // piece of the result; asked already for nearly all of them). Not decided: held to be one of them (more faces
    // only put more rings together, below).
    auto holders = [&](Cross* x, int c, int s_, int side, std::set<int>& out) { const auto fo = M.facesOn.find(s_); if (fo == M.facesOn.end()) return;
      for (int f : fo->second) { const int ei = x->edgeOf[(size_t)c][(size_t)M.partOfFace(f)];
        if (ei >= 0) { const auto it = wasOn.find({ei, s_}); if (it != wasOn.end() && (it->second.first == -2 || (it->second.first == f && (side == 0 || it->second.second == side)))) out.insert(f); continue; }
        int in = -1; try { in = M.st(*x, f, c); } catch (const BoolError& er) { if (er.stage == "internal") throw; }
        if (in != 0) out.insert(f); } };
    // how many rings a face of one of the two solids has (its edges at every point: one arrives and one leaves, tbCheck)
    auto ringsOf = [&](int f) { const TbFace& F = W.faces[(size_t)f]; const int n = (int)F.uses.size(); std::vector<int> up((size_t)n); for (int k = 0; k < n; ++k) up[(size_t)k] = k;
      std::function<int(int)> root = [&](int v) { return up[(size_t)v] == v ? v : up[(size_t)v] = root(up[(size_t)v]); }; std::map<int, int> leaves;
      for (int k = 0; k < n; ++k) { const TbEdge& e = W.edges[(size_t)F.uses[(size_t)k].edge]; if (e.closed) continue; const int r = tb_detail::runs(W, F, F.uses[(size_t)k]); leaves[tbSame(W, r > 0 ? e.v0 : e.v1)] = k; }
      for (int k = 0; k < n; ++k) { const TbEdge& e = W.edges[(size_t)F.uses[(size_t)k].edge]; if (e.closed) continue; const int r = tb_detail::runs(W, F, F.uses[(size_t)k]); const auto it = leaves.find(tbSame(W, r > 0 ? e.v1 : e.v0)); if (it == leaves.end()) return -1; up[(size_t)root(k)] = root(it->second); }
      std::set<int> rs; for (int k = 0; k < n; ++k) rs.insert(root(k)); return (int)rs.size(); };
    for (size_t fi = 0; fi < nF1; ++fi) { const TbFace F0 = R.faces[fi]; const int n = (int)F0.uses.size();
      std::map<int, std::array<std::vector<int>, 2>> ends;  // the point -> the uses that leave it, that arrive
      for (int k = 0; k < n; ++k) { const TbUse& u = F0.uses[(size_t)k]; const TbEdge& e = R.edges[(size_t)u.edge]; if (e.closed) continue; const int r = tb_detail::runs(R, F0, u);
        ends[tbSame(R, r > 0 ? e.v0 : e.v1)][0].push_back(k); ends[tbSame(R, r > 0 ? e.v1 : e.v0)][1].push_back(k); }
      bool narrow = false; for (const auto& kv : ends) if (kv.second[0].size() != 1 || kv.second[1].size() != 1) narrow = true;
      if (!narrow) continue;
      // label[k][0][p]: the face of the solid p on this surface that the edge k was an edge of where it leaves its point (the face on the same side); [1]: where it arrives
      std::vector<std::array<std::array<int, 2>, 2>> label((size_t)n, std::array<std::array<int, 2>, 2>{{{{-1, -1}}, {{-1, -1}}}});
      for (int k = 0; k < n; ++k) { const TbUse& u = F0.uses[(size_t)k]; const int r = tb_detail::runs(R, F0, u);
        for (int end = 0; end < 2; ++end) for (int p = 0; p < 2; ++p) { const int o = wasAt[(size_t)u.edge][(size_t)(2 * end + p)]; if (o < 0) continue;
          const auto it = wasOn.find({o, F0.surf}); if (it != wasOn.end() && it->second.first >= 0 && it->second.second == u.side) label[(size_t)k][(size_t)((r > 0) == (end == 0) ? 0 : 1)][(size_t)p] = it->second.first; } }
      std::vector<int> up((size_t)n); for (int k = 0; k < n; ++k) up[(size_t)k] = k;
      std::function<int(int)> root = [&](int v) { return up[(size_t)v] == v ? v : up[(size_t)v] = root(up[(size_t)v]); };
      bool ok = true;
      if (dbg) for (const auto& kv : ends) if (kv.second[0].size() != 1 || kv.second[1].size() != 1) for (int d = 0; d < 2; ++d) for (int k : kv.second[(size_t)d]) { const TbUse& u = F0.uses[(size_t)k];
        std::fprintf(stderr, "dbg: flush: the face on %d (sign %d) at the point %d: edge %d (surfaces %d %d) %s, side %d; it was an edge of the faces %d (of the first solid) and %d (of the second) there%c", F0.surf, F0.sign, kv.first, u.edge, R.edges[(size_t)u.edge].si, R.edges[(size_t)u.edge].sj, d ? "arrives" : "leaves", u.side, label[(size_t)k][(size_t)d][0], label[(size_t)k][(size_t)d][1], 10); }
      // (At a point where more than one edge leaves: by the faces of ONE of the two solids - every end there a piece
      //  of an edge of that solid, the face on the side it was. An end may be a piece of an edge of the other solid
      //  as well, where an edge of the one runs along an edge of the other: that changes nothing in the proof, which
      //  asks for the faces of one solid only. Where both solids pair all the ends, they must pair them alike.)
      for (const auto& kv : ends) { const auto &lv = kv.second[0], &ar = kv.second[1]; if (lv.size() != ar.size()) { ok = false; break; }
        if (lv.size() == 1) { up[(size_t)root(lv[0])] = root(ar[0]); continue; }
        std::map<int, int> mate[2]; bool got[2] = {true, true};
        for (int p = 0; p < 2; ++p) { std::set<int> seen;
          for (int k : lv) { const int l = label[(size_t)k][0][(size_t)p]; if (l < 0 || !seen.insert(l).second) { got[p] = false; break; }
            int with = -1, cnt = 0; for (int q : ar) if (label[(size_t)q][1][(size_t)p] == l) { with = q; ++cnt; }
            if (cnt != 1) { got[p] = false; break; }
            mate[p][k] = with; } }
        if ((!got[0] && !got[1]) || (got[0] && got[1] && mate[0] != mate[1])) { ok = false; break; }
        for (const auto& mk : mate[got[0] ? 0 : 1]) up[(size_t)root(mk.first)] = root(mk.second); }
      if (!ok) { if (dbg) std::fprintf(stderr, "dbg: flush: the face on %d (sign %d) is left as it is: the ends at a point do not pair up by the faces they were edges of%c", F0.surf, F0.sign, 10); continue; }
      // ---- The rings, and the faces of the two solids that hold them. A ring bounds a part of the face; a face of a
      // solid that holds a piece of the ring on the side of the face of the result is a face that part lies in near
      // the piece. Rings that are held by one face are put together, and so are the faces that hold one piece: of a
      // ring, or of a seam within the face of the result (where the part goes on from the one face into the other).
      // Then every ring of one part is in one group (docs/DESIGN.md: a way within the part from one ring to another
      // changes the face it is in only across a seam, and the faces on its two sides hold that seam).
      std::map<int, int> lup; std::function<int(int)> lroot = [&](int l) { const auto it = lup.find(l); if (it == lup.end()) { lup[l] = l; return l; } return it->second == l ? l : lup[l] = lroot(it->second); };
      std::map<int, int> ringLabel; std::map<std::pair<Cross*, int>, int> ringOfPiece;
      auto together = [&](const std::set<int>& fs) { for (int f : fs) lup[lroot(f)] = lroot(*fs.begin()); };
      for (int k = 0; k < n; ++k) { const TbUse& u = F0.uses[(size_t)k]; std::set<int> fs;
        for (size_t q : outsOf[(size_t)u.edge]) { holders(outs[q].x, outs[q].c, F0.surf, u.side, fs); ringOfPiece[{outs[q].x, outs[q].c}] = root(k); }
        if (fs.empty()) continue; together(fs); const int g = root(k); const auto it = ringLabel.find(g); if (it == ringLabel.end()) ringLabel[g] = *fs.begin(); else lup[lroot(*fs.begin())] = lroot(it->second); }
      for (const Seam& sm : seams) { if (sm.s != F0.surf || (sm.sign != 0 && sm.sign != F0.sign)) continue; std::set<int> fs; holders(sm.x, sm.c, F0.surf, 0, fs); if (!fs.empty()) together(fs); }
      for (int k = 0; k < n && ok; ++k) if (!ringLabel.count(root(k))) ok = false;
      if (!ok) { if (dbg) std::fprintf(stderr, "dbg: flush: the face on %d (sign %d) is left as it is: a ring that no face of the two solids holds%c", F0.surf, F0.sign, 10); continue; }
      std::map<int, std::vector<int>> partK;
      auto oneEach = [&](const std::map<int, std::vector<int>>& pk) { for (const auto& g : pk) { std::map<int, std::array<int, 2>> deg;
          for (int k : g.second) { const TbUse& u = F0.uses[(size_t)k]; const TbEdge& e = R.edges[(size_t)u.edge]; if (e.closed) continue; const int r = tb_detail::runs(R, F0, u); ++deg[tbSame(R, r > 0 ? e.v0 : e.v1)][0]; ++deg[tbSame(R, r > 0 ? e.v1 : e.v0)][1]; }
          for (const auto& kv : deg) if (kv.second[0] != 1 || kv.second[1] != 1) return false; }
        return true; };
      for (int k = 0; k < n; ++k) partK[lroot(ringLabel.at(root(k)))].push_back(k);
      if (!oneEach(partK)) {
        // ---- The groups made so are too large: two rings that pass through one of the points are in one group, by a
        // face that is cut in two by an edge of the result and holds a ring on each side. On a plane, with the rings
        // that are the WHOLE boundary of a face of one of the two solids (docs/DESIGN.md, "輪が元の面の縁そのもの"):
        // a face f with one ring J - a disc - all of whose pieces are edges of this face of the result, on the side f
        // was on, and are one ring of it with nothing else. The part of the result along that ring lies inside J:
        // inside f. So the ring is the outer ring of its part, and every other ring of that part lies inside f. Every
        // ring must be such a ring, or lie inside the face of exactly one of them: then it goes with that one (a part
        // that has no such ring lies inside the disc of one - or of none, and then nothing is done).
        partK.clear(); const FlatPatch* flat = M.plane(F0.surf); ok = flat != nullptr;
        std::map<int, std::vector<int>> ringK; for (int k = 0; k < n; ++k) ringK[root(k)].push_back(k);
        std::map<int, int> wholeOf; std::map<int, int> faceOfRing;  // a face of one of the two solids -> the ring that is its boundary; that ring -> one such face
        const auto fo = M.facesOn.find(F0.surf);
        if (ok && fo != M.facesOn.end()) for (int f : fo->second) { if (ringsOf(f) != 1) continue; int ring = -1; size_t cnt = 0; bool all = true;
          const int p = M.partOfFace(f);
          for (const TbUse& u : W.faces[(size_t)f].uses) { Cross* x = M.crossOf(W.edges[(size_t)u.edge].si, W.edges[(size_t)u.edge].sj); if (!x) { all = false; break; }
            for (size_t c = 0; c < x->cv.ch.size() && all; ++c) { if (x->edgeOf[c][(size_t)p] != u.edge) continue; const auto rp = ringOfPiece.find({x, (int)c}); if (rp == ringOfPiece.end() || (ring >= 0 && rp->second != ring)) { all = false; break; }
              ring = rp->second; ++cnt;
              const auto oa = outAt.find({x, (int)c}); bool sameSide = false; if (oa != outAt.end()) for (int w = 0; w < outs[(size_t)oa->second].n; ++w) { const auto& us = outs[(size_t)oa->second].use[(size_t)w]; if (us[0] == F0.surf && us[1] == F0.sign && us[2] == u.side) sameSide = true; }
              if (!sameSide) all = false; }
            if (!all) break; }
          if (!all || ring < 0) continue;
          size_t inRing = 0; for (int k : ringK[ring]) inRing += outsOf[(size_t)F0.uses[(size_t)k].edge].size();
          if (inRing != cnt) continue;  // (the ring has other pieces too)
          wholeOf[f] = ring; faceOfRing[ring] = f; }
        for (const auto& rk : ringK) { if (!ok) break; if (faceOfRing.count(rk.first)) { partK[rk.first].insert(partK[rk.first].end(), rk.second.begin(), rk.second.end()); continue; }
          int in = -1;  // the ring of the one face it lies inside
          for (const auto& wf : wholeOf) { int all1 = 1, any1 = 0;
            for (int k : rk.second) for (size_t q : outsOf[(size_t)F0.uses[(size_t)k].edge]) { int st1 = -1; try { st1 = M.st(*outs[q].x, wf.first, outs[q].c); } catch (const BoolError& er) { if (er.stage == "internal") throw; }
              if (st1 == 1) any1 = 1; else all1 = 0; if (st1 != 0 && st1 != 1) ok = false; }
            if (any1 && !all1) ok = false;
            if (any1) { if (in >= 0 && in != wf.second) ok = false; in = wf.second; } }
          if (in < 0) ok = false;
          if (ok) partK[in].insert(partK[in].end(), rk.second.begin(), rk.second.end()); }
        if (ok && !oneEach(partK)) ok = false;
        if (dbg) std::fprintf(stderr, "dbg: flush: the face on %d (sign %d): two rings through one point are held by one face; by the rings that are the whole boundary of a face (%zu of %zu rings): %s%c", F0.surf, F0.sign, faceOfRing.size(), ringK.size(), ok ? "one face for each" : "left as it is", 10);
        if (!ok) continue;
      }
      if (partK.size() < 2) continue;
      bool first = true;
      for (const auto& pk : partK) { std::vector<TbUse> us; for (int k : pk.second) us.push_back(F0.uses[(size_t)k]);
        if (first) { R.faces[fi].uses = us; first = false; continue; } TbFace G; G.surf = F0.surf; G.sign = F0.sign; G.uses = std::move(us); R.faces.push_back(std::move(G)); } } }
  if (cornerSame) R.same.clear();
  stage("flush: a face without edges a whole sphere or torus");
  // ---- a face without edges (a whole sphere or torus) that no curve runs through: all of it, or none - by a rational point of its surface
  for (int f = 0; f < (int)W.faces.size(); ++f) {
    const TbFace& F = W.faces[(size_t)f]; if (!F.uses.empty()) continue; const int part = M.partOfFace(f); const int sign = (part == 1 && op == Op::Difference) ? -F.sign : F.sign;
    if (faceOf.count({F.surf, sign})) continue;
    static const long long pt[4][4] = {{1, 2, 1, 2}, {1, 3, 2, 5}, {3, 7, 1, 4}, {5, 8, 4, 9}}; int where = -1; std::string last;
    for (int k = 0; k < 4 && where < 0; ++k) {
      const BezierPatch& bp = W.surfaces[(size_t)F.surf][(size_t)k % W.surfaces[(size_t)F.surf].size()];
      try { where = tbPointInSolid(part ? A : B, bp.eval(Q(BigInt(pt[k][0]), BigInt(pt[k][1])), Q(BigInt(pt[k][2]), BigInt(pt[k][3]))), opt); }
      catch (const BoolError& er) { if (er.stage == "internal") throw; last = er.what(); }
    }
    if (where < 0) throw refuse("a face without edges that does not cross the other solid: inside it or outside is not decided: " + last);
    if (where == want[part]) faceFor(F.surf, sign);
  }
  if (R.faces.empty()) return TbSolid();
  M.touchRule(R);  // (a plane of one solid that touches a cylinder of the other: a result with both sides of the contact is refused - tb_boolean.hpp)
  stage("flush: the points of four or more planes in which e");
  // ---- the points of four or more planes in which edges of the result end: its corners (TbCorner), proved by tbCheck.
  // The vertices of a corner: those in which its edges end, and for every face the vertex of its own plane and the
  // other planes of its two edges there (tb.hpp: what tbCheck looks for where it asks whether two edges of a face cross).
  if (!M.clsRep.empty()) {
    std::set<int> ends; for (const TbEdge& e : R.edges) if (!e.closed) { ends.insert(e.v0); ends.insert(e.v1); }
    std::vector<int> same; if (M.tangent) same = W.same; else { same.resize(W.vertices.size()); for (size_t v = 0; v < same.size(); ++v) same[v] = (int)v; }
    for (size_t v = 0; v < M.cls.size(); ++v) if (M.cls[v] >= 0) same[v] = (int)v;
    for (size_t K = 0; K < M.clsRep.size(); ++K) {
      std::set<int> kv; const int pt = M.clsPt[K];
      for (int m : std::vector<int>(M.ptV[(size_t)pt])) if (ends.count(m)) kv.insert(m);
      // A point in which edges of the result end, in the middle of a face of the result on another plane through it
      // (the tip of a pyramid against the side of a box): two sheets of the boundary with that one point in common -
      // the result is not a solid there. The plane s has a face of the result and none of its edges ends here: the
      // point is inside that face or off it, and so is every line of s through it. One such line - the curve of s and
      // another plane k of the point, cut at the point: its two pieces there are within a face of the result on s
      // (both halves of s part inside from outside along them: the quadrants, as for every piece) or not.
      if (!kv.empty()) for (int sf : std::set<int>(M.clsS[K])) {
        if ((!M.plane(sf) && !M.curvedPt.count(pt)) || (!faceOf.count({sf, 1}) && !faceOf.count({sf, -1}))) continue;
        bool edgeHere = false; for (const TbEdge& e : R.edges) if (!e.closed && (e.si == sf || e.sj == sf) && (kv.count(e.v0) || kv.count(e.v1))) edgeHere = true;
        if (edgeHere) continue;
        if (!M.plane(sf)) throw refuse("a vertex of four or more surfaces on a curved face of the result that has no edge there: whether the face holds the point is not decided (not yet)");
        bool decided = false;
        for (int k2 : std::set<int>(M.clsS[K])) { if (decided) break; if (k2 == sf || !M.plane(k2)) continue; Cross* x = M.crossOf(sf, k2); if (!x) continue;
          { const auto lf = M.lineOf.find({x->cv.i, x->cv.j});  // (a line of three or more planes: what was found round its two pieces at the point)
            if (lf != M.lineOf.end()) { const auto& L = M.lines[(size_t)lf->second]; const auto ip = L.ix.find(pt); if (ip == L.ix.end()) continue;
              for (int k : {ip->second, ip->second + 1}) { if (k < 1 || k >= (int)L.pt.size()) continue; const auto& r = L.res[(size_t)k]; if (!r.done || r.unknown) continue;
                if (r.within.count(sf)) throw refuse("two parts of the result touch in a vertex (a vertex of the one in the middle of a face of the other: the result is not a solid there)");
                decided = true; }
              continue; } }
          const auto rt = M.repOn.find({std::min(sf, k2), std::max(sf, k2), pt}); if (rt == M.repOn.end()) continue;
          for (const auto* mp : {&x->cv.arrive, &x->cv.leave}) { const auto jt = mp->find(rt->second); if (jt == mp->end()) continue; const int c = jt->second; const Chain& ch = x->cv.ch[(size_t)c];
            Quad qd[2]; bool told = true;  // (a piece that cannot be asked: another piece of the plane at the point decides as well)
            for (int part = 0; part < 2 && told; ++part) { const Kind kd = M.kindOf(*x, c, part);
              if (kd.k == 4) throw refuse("a tangent edge at a point of four or more planes (not yet)");
              if (kd.k != 0) { qd[part] = kd.q; continue; }
              // (A piece that is an edge of the other solid is cut wherever a surface of this one meets it: what was
              //  found for it holds at the point too. Any other piece may pass through a face of this solid between two of
              //  its nodes, so a point far along it says nothing here. A point Mp of the line of the two planes is taken
              //  instead, on the side of the piece (by the proved box of a point the piece was traced through), with no
              //  plane of this solid between it and the point, and between the point and the node it was traced to (so on
              //  the piece) - then the solid's boundary is not between them either, and
              //  inside or outside at Mp is inside or outside next to the point. A curved surface with a face: not decided.)
              int w = -1; const auto pa = pieceAt.find({x, c}); if (pa != pieceAt.end()) w = pieces[(size_t)pa->second].where[part];
              if (w < 0 && !ch.closed) {
                const V3& X0 = M.pts[(size_t)pt]; const V3 dir = cross(M.plane(x->cv.i)->n, M.plane(x->cv.j)->n); const double dd = std::sqrt(dot(dir, dir).toDouble());
                const XCurve& cv = x->cv; const TbPair& pr = M.C->pair(cv.i, cv.j); double best = 0;  // (the signed distance from the point along dir, at least)
                for (const TbStep& st : ch.steps) for (int n : {st.n0, st.n1}) { const SsiNode& nd = pr.I.pairs[(size_t)st.a][(size_t)st.b].nodes[(size_t)n];
                  Z B3[3]; if (!M.boxOfCand(Cand{cv.i, pr.pa[(size_t)st.a], zOf(nd.x[0]), zOf(nd.x[1])}, B3)) continue;
                  double lo = 0, hi = 0, mag = 0;
                  for (int k = 0; k < 3; ++k) { const double dk = dir[k].toDouble(), xk = X0[k].toDouble(), a = dk * (B3[k].lo - xk), b = dk * (B3[k].hi - xk); lo += std::min(a, b); hi += std::max(a, b); mag += std::fabs(dk) * (std::fabs(B3[k].lo) + std::fabs(B3[k].hi) + std::fabs(xk)); }
                  const double slack = 1e-9 * mag;  // (far above the rounding of these sums; the box itself is proved)
                  if (lo > slack && lo / dd > std::fabs(best)) best = lo / dd; else if (hi < -slack && -hi / dd > std::fabs(best)) best = hi / dd; }
                if (best != 0) {
                  const V3 Mp = X0 + dir * Q::fromDouble(0.5 * best / dd); bool clear = true;
                  for (int y = 0; y < (int)M.hasF[part].size() && clear; ++y) { if (!M.hasF[part][(size_t)y] || y == cv.i || y == cv.j) continue;  // (the two planes of the line: Mp is on the piece, which is in no face of the solid on them)
                    const FlatPatch* f = M.plane(y); if (!f) { clear = false; break; }
                    const int sx = (dot(f->n, X0) - f->d).sign(), sm = (dot(f->n, Mp) - f->d).sign(); if (sm == 0 || (sx != 0 && sx != sm)) clear = false; }
                  if (clear) { try { w = tbPointInSolid(*M.parts[(size_t)part].T, Mp, opt); } catch (const BoolError& e2) { if (e2.stage == "internal") throw; } } } }
              if (w < 0) { told = false; break; }
              qd[part] = uniform(w); }
            if (!told) continue;
            int r[2][2]; for (int a = 0; a < 2; ++a) for (int b = 0; b < 2; ++b) r[a][b] = op == Op::Union ? (qd[0].q[a][b] | qd[1].q[a][b]) : op == Op::Intersection ? (qd[0].q[a][b] & qd[1].q[a][b]) : (qd[0].q[a][b] & (1 - qd[1].q[a][b]));
            const bool within = x->cv.i == sf ? (r[0][0] != r[1][0] && r[0][1] != r[1][1]) : (r[0][0] != r[0][1] && r[1][0] != r[1][1]);
            if (within) throw refuse("two parts of the result touch in a vertex (a vertex of the one in the middle of a face of the other: the result is not a solid there)");
            decided = true; } }
        if (!decided) throw refuse("a point of four or more planes on a face of the result: whether the face holds the point is not decided");
      }
      if (kv.size() < 2) continue;
      for (const TbFace& F : R.faces) { std::vector<int> others;
        for (const TbUse& u : F.uses) { const TbEdge& e = R.edges[(size_t)u.edge]; if (e.closed) continue; for (int v : {e.v0, e.v1}) if (kv.count(v)) others.push_back(otherSurface(e, F.surf)); }
        if (others.size() != 2 || others[0] == others[1]) continue;
        std::array<int, 3> t{F.surf, others[0], others[1]}; std::sort(t.begin(), t.end()); if (M.detAt(pt, t.data()) == 0) continue;
        const int got = M.vertexAt(t, pt); if (got < 0) throw refuse("a point of four or more planes of the result: the corner of a face there is not found as a point of its three planes");
        kv.insert(got); }
      // (Faces of one surface that meet in this point - the parts of a face that narrows to it: tbCheck asks of every
      //  two of all their edges here whether they cross, by the point of the surface and the other planes of the two.
      //  Those points are this point: a vertex for each, so that it is known as one.)
      { std::map<std::pair<int, int>, std::vector<int>> all; std::map<std::pair<int, int>, int> cnt;
        for (const TbFace& F : R.faces) { std::vector<int> others;
          for (const TbUse& u : F.uses) { const TbEdge& e = R.edges[(size_t)u.edge]; if (e.closed) continue; for (int v : {e.v0, e.v1}) if (kv.count(v)) others.push_back(otherSurface(e, F.surf)); }
          if (others.empty()) continue; ++cnt[{F.surf, F.sign}]; auto& v = all[{F.surf, F.sign}]; v.insert(v.end(), others.begin(), others.end()); }
        for (const auto& av : all) { if (cnt[av.first] < 2) continue; const std::set<int> os(av.second.begin(), av.second.end());
          for (int a : os) for (int b : os) { if (a >= b) continue; std::array<int, 3> t{av.first.first, a, b}; std::sort(t.begin(), t.end()); if (M.detAt(pt, t.data()) == 0) continue;
            const int got = M.vertexAt(t, pt); if (got < 0) throw refuse("a point of four or more planes of the result: the point of a face that narrows there and two of the planes of its edges is not found");
            kv.insert(got); } } }
      TbCorner C2; C2.X = M.pts[(size_t)pt]; std::set<int> ss; same.resize(W.vertices.size(), -1);
      for (int m : kv) { same[(size_t)m] = *kv.begin(); C2.vertices.push_back(m); for (int k = 0; k < 3; ++k) ss.insert(W.vertices[(size_t)m].s[k]); }
      C2.surfaces.assign(ss.begin(), ss.end()); R.corners.push_back(std::move(C2));
    }
    for (size_t v = 0; v < same.size(); ++v) if (same[v] < 0) same[v] = (int)v;
    R.vertices = W.vertices;
    if (M.tangent || !R.corners.empty()) { same.resize(R.vertices.size()); R.same = same; } else R.same.clear();
  }
  try { tbFinish(R, opt); }  // (every connected part of a face a face of its own - tbSplitRegions -, then the checks)
  catch (const BoolError& e) {  // (a face that narrows to a point and was not split: why)
    if (e.stage == "internal" || narrowWhy.empty() || std::string(e.what()).find("do not close up at a vertex") == std::string::npos) throw;
    throw BoolError(e.stage, std::string(e.what()).substr(e.stage.size() + 2) + ": a face that narrows to a point, and is not held as its parts: " + narrowWhy); }
  stage("flush: a vertex in which two parts of the result to");
  // ---- a vertex in which two parts of the result touch: the edges that end there are not one fan of faces
  { std::map<std::pair<int, int>, int> id; std::vector<int> up, vertexOfEnd;
    auto endId = [&](int e, int end) { const auto it = id.find({e, end}); if (it != id.end()) return it->second; up.push_back((int)up.size()); vertexOfEnd.push_back(tbSame(R, end ? R.edges[(size_t)e].v1 : R.edges[(size_t)e].v0)); return id[{e, end}] = (int)up.size() - 1; };
    std::function<int(int)> root = [&](int v) { return up[(size_t)v] == v ? v : up[(size_t)v] = root(up[(size_t)v]); };
    for (int e = 0; e < (int)R.edges.size(); ++e) if (!R.edges[(size_t)e].closed) { endId(e, 0); endId(e, 1); }
    for (const TbFace& F : R.faces) { std::map<int, std::vector<int>> atV;
      for (const TbUse& u : F.uses) { if (R.edges[(size_t)u.edge].closed) continue; for (int end = 0; end < 2; ++end) atV[vertexOfEnd[(size_t)endId(u.edge, end)]].push_back(endId(u.edge, end)); }
      for (const auto& kv : atV) for (size_t k = 1; k < kv.second.size(); ++k) up[(size_t)root(kv.second[k])] = root(kv.second[0]); }
    for (int e = 0; e < (int)R.edges.size(); ++e) { const int t = tbTwin(R, e); if (t < 0 || R.edges[(size_t)e].closed) continue; for (int a = 0; a < 2; ++a) for (int b = 0; b < 2; ++b) if (vertexOfEnd[(size_t)endId(e, a)] == vertexOfEnd[(size_t)endId(t, b)]) up[(size_t)root(endId(e, a))] = root(endId(t, b)); }
    std::map<int, int> fanOf;
    for (size_t k = 0; k < up.size(); ++k) { const auto it = fanOf.find(vertexOfEnd[k]); if (it == fanOf.end()) fanOf[vertexOfEnd[k]] = root((int)k); else if (it->second != root((int)k)) throw refuse("two parts of the result touch in a vertex (the result is not a solid there)"); }
  }
  return R;
}

}  // namespace geonel::exact
