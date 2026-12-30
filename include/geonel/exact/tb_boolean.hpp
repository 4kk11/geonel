// tb_boolean.hpp — the Boolean of two B-reps of trimmed faces (tb.hpp), and whether a point lies inside one
// (docs/DESIGN.md, "トリムの輪を持つ面の B-rep", the part on Booleans).
//
// Everything is decided by what tb.hpp decides a cut by a plane with - the sign of ONE determinant of three normals
// at a proved point of three surfaces - only that the other surface is now a face of the other solid, trimmed itself:
//
//   crossing     an edge of A (surfaces a, a') and a surface b of B: the points of the three surfaces (triplePoints),
//                put on the edge's curve by tracing it again. The same for the edges of B and the surfaces of A.
//   new curves   the curve of a and b, through those points, cut at every one of them that lies on an edge. A piece
//                between two cuts lies inside the face F of A on a, or outside, by the sign of the determinant at a
//                cut on an edge of F (the side of the edge's other surface on which F lies), and that is handed on
//                along the curve through the cuts on the edges of B (where nothing changes for F). The same for the
//                face G of B on b. A whole branch that crosses no edge of the face is placed where it crosses a side
//                of a patch (tb.hpp: the face along the sides of its patches) or by a line across the patch.
//                A piece inside both faces is an edge of the result.
//   real cuts    a crossing point of an edge of A with b counts only where it lies in a face of B: where the pieces
//                of the curve of a and b on both sides of it are inside that face. There the edge passes from the
//                inside of B to the outside or back - the sign of the same determinant against the face's sign.
//   the rest     edges that cross nothing are inside the other solid or outside as the edges they meet in vertices;
//                where no edge of a connected lot is cut, a rational point within the proved box of one of its points
//                is asked (tbPointInSolid), after proving that the whole box misses every surface of the other solid.
//                A face without edges that no new curve runs through: a rational point of its surface.
//   the result   the faces of A and B with the pieces of their old edges that are kept and the new edges, each new
//                edge with the side of the other surface on which the kept part lies. No face is split in parts and
//                no ring is ordered: a face is a surface, a sign and its edges (tb.hpp). tbCheck proves the result
//                closed (every edge two faces in opposite directions, the rings close, every face a region).
//
// A point and a solid (tbPointInSolid): a line through the point as two planes; the points of the line on a surface
// are points of three surfaces; each lies in a face or not by the piece of the curve of the surface and the first
// plane it is on (that curve cut at the face's edges, as above); the parity of those in faces on either half of the
// line, and both halves must agree. A point whose side along the line is not decided for a point in a face is on the
// boundary or too near to it: refused.
//
// Refused (BoolError "unsupported"), never answered wrongly: what nurbs_ssi.hpp refuses (faces that touch, a curve
// through a corner or pole of a patch, a point of three surfaces on a seam or where the three do not cross), two faces
// in one plane, an edge of one solid in a face of the other or through a vertex or an edge of it (four surfaces
// through one point), a piece that cannot be placed.
// Two faces of ONE solid in one plane that look the same way are put on one patch first (tbMergePlanes: the solid is
// built again from its own edges) - a solid read from a file has a patch for every face, and an edge of the other
// solid through that plane would meet two surfaces in one point. Two such faces back to back stay as they are.
// Solids with tangent edges (tb_tangent.hpp: an edge where two faces touch is two edges, each the curve of one of
// the two surfaces and an auxiliary one, `twin`s of each other): the two halves are cut as one edge - the points of a
// surface of the other solid on them must pair up one to one (the same number on both, their boxes in space meeting
// one another only: Mix::pairTwins), a pair is a real cut for both or for neither, the pieces of the two halves pair
// up through those points, and the pairs of kept pieces are the twins of the result, which keeps `same` and `touch`
// too. Refused: a surface of the other solid along the tangent line, through an end of it, or touching the unused
// part of a surface that touches there (the points do not pair up, or nurbs_ssi.hpp cannot prove them).
// Flush faces - a face of each solid in one plane - are found before anything is searched for (Mix::flushAt: the test
// of makePair, first) and go another way: tb_flush.hpp (tbBooleanFlush). Curved surfaces in common are refused.
// The volumes are checks in doubles (tbVolume), as in tb.hpp. The identities |A u B| + |A n B| = |A| + |B| and
// |A - B| + |A n B| = |A| do not see a mistake in the faces that both results share: the tests also ask closed
// formulas and the kernel's other engines.
#pragma once
#include "tb.hpp"

namespace geonel::exact {

inline int tbPointInSolid(const TbSolid& T, const V3& p, const SsiOptions& opt = SsiOptions());

namespace tbb_detail {
using namespace tb_detail;

inline BoolError wrapErr(const std::runtime_error& e, const char* what) { return refuse(std::string(what) + ": " + e.what()); }
// The search for the common points of three surfaces failed. Three planes whose normals are dependent (exactly) have a
// line in common, or nothing: an edge of one solid lies in the plane of a face of the other - the reason by its name.
// (for the measurements only: the three patches of the last search that failed - tools/tb/tb_bool_step.cpp names what they are)
inline std::vector<BezierPatch>& tbLastTriple() { static std::vector<BezierPatch> t; return t; }
// (the same, with GEONEL_TBDBG: which of the three is the surface of the other solid - 0, 1, 2; -1 not told -, and points along the edge of the other two)
inline int& tbLastTripleX() { static int x = -1; return x; }
inline std::vector<std::array<double, 3>>& tbLastEdgePts() { static std::vector<std::array<double, 3>> t; return t; }
inline BoolError tripleErr(const std::vector<std::vector<BezierPatch>>& S, const int s[3], const std::runtime_error& er, const int* p = nullptr) {
  if (p) { tbLastTriple().clear(); for (int k = 0; k < 3; ++k) tbLastTriple().push_back(S[(size_t)s[k]][(size_t)p[k]]); }
  V3 n[3]; bool flat = true;
  for (int k = 0; k < 3 && flat; ++k) { if (S[(size_t)s[k]].empty()) { flat = false; break; } for (const BezierPatch& bp : S[(size_t)s[k]]) if (!nbool_detail::flatPatch(bp).flat) flat = false; if (flat) n[k] = nbool_detail::flatPatch(S[(size_t)s[k]][0]).n; }
  if (flat && dot(n[0], cross(n[1], n[2])).sign() == 0) return refuse("three planes through one line: an edge of one solid in the plane of a face of the other, or edges of the two solids on one line between different planes (not yet)");
  return wrapErr(er, "the points of a surface of one solid on an edge of the other");
}
// Three planes whose normals are dependent and that have no point in common (the sides of a prism: each two meet in a
// line and the three lines are parallel) - decided exactly, in rational numbers: the point of the line of two of them
// that is nearest the origin is not in the third, and the line is parallel to it. No search is made for them: it would
// not end (the three patches come as near as one likes without a common point only if they are cut small; they are not).
// Three planes through one line are not this case: they go to the search, and to the refusal by their name.
inline bool tbPlanesApart(const BezierPatch& A, const BezierPatch& B, const BezierPatch& X) {
  const nbool_detail::FlatPatch f[3] = {nbool_detail::flatPatch(A), nbool_detail::flatPatch(B), nbool_detail::flatPatch(X)};
  if (!f[0].flat || !f[1].flat || !f[2].flat) return false;
  if (dot(f[0].n, cross(f[1].n, f[2].n)).sign() != 0) return false;
  for (int k = 0; k < 3; ++k) { const int i = (k + 1) % 3, j = (k + 2) % 3; const V3 c = cross(f[i].n, f[j].n); const Q cc = dot(c, c); if (cc.sign() == 0) continue;
    const V3 x0 = cross(f[j].n * f[i].d - f[i].n * f[j].d, c) * (Q(BigInt(1), BigInt(1)) / cc);  // (n_i . x0 = d_i, n_j . x0 = d_j: the point of their line nearest the origin)
    if (dot(f[i].n, x0) != f[i].d || dot(f[j].n, x0) != f[j].d) throw BoolError("internal", "trimmed B-rep: the point of the line of two planes is not in them");
    return dot(f[k].n, x0) != f[k].d; }
  return false;  // (three parallel planes: not asked here)
}
// ---- planes, circular cylinders and spheres that have no common point: decided exactly, in rational numbers, before any search.
// What a patch lies on (tb_flush.hpp: flatPatch, or the one quadric through it, where that is a circular cylinder or
// a sphere): a plane n . x = d; a cylinder - the direction a of its axis, the point c of the axis nearest the origin,
// and the square r2 of its radius; a sphere - its centre c and the square r2 of its radius. Every number is rational.
// kind: 0 none of these, 1 plane, 2 cylinder, 3 sphere.
struct TbShape { int kind = 0; V3 n, a, c; Q d, r2; };
inline TbShape tbShapeOf(const BezierPatch& B);  // (tb_flush.hpp)
// Two of them without a common point:
//   two planes, parallel and not the same;
//   a plane along a cylinder (n . a = 0), farther from its axis than its radius: (n . c - d)^2 > r2 (n . n);
//   two cylinders with parallel axes at the distance D, with e = D^2 - r1^2 - r2^2: apart (D > r1 + r2) or one inside
//   the other (D < |r1 - r2|) exactly when e^2 > 4 r1^2 r2^2 (both sides rational; D = 0: coaxial, other radii);
//   a plane farther from the centre of a sphere than its radius: (n . c - d)^2 > r2 (n . n);
//   two spheres whose centres are D apart: outside each other or one inside the other, the same inequality with D;
//   a sphere and a cylinder, D the distance of the centre from the axis: outside each other (D > r1 + r2: e > 0 and
//   the inequality) or the sphere inside the cylinder (D < r_cylinder - r_sphere: e < 0, the inequality, and the
//   cylinder the wider one). (A cylinder is not inside a sphere: it has no end.)
// (docs/DECISIONS.md, 2026-12-13 "ほとんど接する配置": the spheres, and the pairs asked before the kinds of all three.)
inline bool tbShapesApart(const TbShape& x, const TbShape& y) {
  if (x.kind > y.kind) return tbShapesApart(y, x);
  if (x.kind == 1 && y.kind == 1) { if (!isZero(cross(x.n, y.n))) return false; int k = 0; while (x.n[k].sign() == 0) ++k; return x.d * y.n[k] != y.d * x.n[k]; }
  if (x.kind == 1 && y.kind == 2) { if (dot(x.n, y.a).sign() != 0) return false; const Q h = dot(x.n, y.c) - x.d; return y.r2 * dot(x.n, x.n) < h * h; }
  if (x.kind == 2 && y.kind == 2) { if (!isZero(cross(x.a, y.a))) return false; const V3 m = y.c - x.c; const Q along = dot(m, x.a);  // (c is any point of the axis: the part of m across the axes)
    const Q e = dot(m, m) - along * along / dot(x.a, x.a) - x.r2 - y.r2; return Q(4) * x.r2 * y.r2 < e * e; }
  return false;
}
// (the pairs with a sphere: asked only after a search gave up - Mix::apartMore - so that no operation that was solved
// before takes another way)
inline bool tbSpheresApart(const TbShape& x, const TbShape& y) {
  if (x.kind > y.kind) return tbSpheresApart(y, x);
  if (x.kind == 1 && y.kind == 3) { const Q h = dot(x.n, y.c) - x.d; return y.r2 * dot(x.n, x.n) < h * h; }
  if (x.kind == 2 && y.kind == 3) { const V3 m = y.c - x.c; const Q along = dot(m, x.a);
    const Q e = dot(m, m) - along * along / dot(x.a, x.a) - x.r2 - y.r2; if (!(Q(4) * x.r2 * y.r2 < e * e)) return false; return e.sign() > 0 || y.r2 < x.r2; }
  if (x.kind == 3 && y.kind == 3) { const V3 m = y.c - x.c; const Q e = dot(m, m) - x.r2 - y.r2; return Q(4) * x.r2 * y.r2 < e * e; }
  return false;
}
// Two planes that are not parallel and a cylinder or a sphere, without a common point: the line of the two planes
// (x0 + l c, c the cross product of the normals: rational) does not meet the third - its form along the line,
// A2 l^2 + A1 l + A0, has no zero: A1^2 < 4 A2 A0; or the line runs along the axis of the cylinder (A2 = 0, then
// A1 = 0) at another distance than the radius (A0 != 0). Exact. A line that touches (A1^2 = 4 A2 A0) is not apart.
inline bool tbLineApart(const TbShape* sh[3]) {
  for (int k = 0; k < 3; ++k) { const TbShape &p = *sh[(k + 1) % 3], &q = *sh[(k + 2) % 3], &t = *sh[k];
    if (p.kind != 1 || q.kind != 1 || (t.kind != 2 && t.kind != 3)) continue;
    const V3 c = cross(p.n, q.n); const Q cc = dot(c, c); if (cc.sign() == 0) return false;
    const V3 x0 = cross(q.n * p.d - p.n * q.d, c) * (Q(1) / cc);
    if (dot(p.n, x0) != p.d || dot(q.n, x0) != q.d) throw BoolError("internal", "trimmed B-rep: the point of the line of two planes is not in them");
    const V3 m0 = x0 - t.c; Q A2, A1, A0;
    if (t.kind == 3) { A2 = cc; A1 = dot(m0, c) * Q(2); A0 = dot(m0, m0) - t.r2; }
    else { const Q aa = dot(t.a, t.a), ca = dot(c, t.a), ma = dot(m0, t.a); A2 = cc - ca * ca / aa; A1 = (dot(m0, c) - ma * ca / aa) * Q(2); A0 = dot(m0, m0) - ma * ma / aa - t.r2; }
    if (A2.sign() == 0) return A1.sign() == 0 && A0.sign() != 0;
    return A1 * A1 < Q(4) * A2 * A0; }
  return false;
}
// Three of them round ONE axis - planes across it, cylinders about it, spheres with their centres on it - without a
// common point. With t = a . (x - c0) along the axis and s the square of the distance from it, a plane is t = tp, a
// cylinder s = r^2, a sphere s + (t - ts)^2 / (a . a) = R^2: their common points are whole circles about the axis, or
// nothing. A plane, a cylinder and a sphere: (tp, r^2) on the sphere or not. A plane and two spheres: the two s at tp
// the same and not negative, or not. Two spheres with different centres meet in a plane across the axis (subtract the
// two equations: t = t* rational) - with a cylinder: the s of the spheres at t* is r^2 or not; with a third sphere:
// the planes of two pairs are the same and s there is not negative, or not. Exact. (Two planes, two cylinders, two
// spheres about one centre: the pair is apart, above, or one surface - not asked here.)
inline bool tbRoundApart(const TbShape* sh[3]) {
  V3 a(Q(0), Q(0), Q(0)), c0(Q(0), Q(0), Q(0)); bool have = false; const TbShape* sp[3]; int ns = 0, np = 0, nc = 0; const TbShape *pl = nullptr, *cy = nullptr;
  for (int k = 0; k < 3; ++k) { if (sh[k]->kind == 1) { pl = sh[k]; ++np; } else if (sh[k]->kind == 2) { cy = sh[k]; ++nc; } else if (sh[k]->kind == 3) sp[ns++] = sh[k]; else return false; }
  if (np > 1 || nc > 1 || np + nc + ns != 3) return false;
  if (cy) { a = cy->a; c0 = cy->c; have = true; }
  else if (ns >= 2) { a = sp[1]->c - sp[0]->c; c0 = sp[0]->c; have = !isZero(a); }
  if (!have) return false;
  const Q aa = dot(a, a);
  if (pl && !isZero(cross(pl->n, a))) return false;
  for (int k = 0; k < ns; ++k) if (!isZero(cross(sp[k]->c - c0, a))) return false;
  Q ts[3]; for (int k = 0; k < ns; ++k) ts[k] = dot(a, sp[k]->c - c0);
  for (int i = 0; i < ns; ++i) for (int j = i + 1; j < ns; ++j) if (ts[i] == ts[j]) return false;  // (one centre: the pair, above)
  auto sAt = [&](int k, const Q& t) { return sp[k]->r2 - (t - ts[k]) * (t - ts[k]) / aa; };                        // (s of sphere k at t)
  auto meetAt = [&](int i, int j) { return (ts[i] * ts[i] - ts[j] * ts[j] - aa * (sp[i]->r2 - sp[j]->r2)) / ((ts[i] - ts[j]) * Q(2)); };  // (t of the plane in which spheres i and j meet, if they do)
  Q tp(0); if (pl) { const Q na = dot(pl->n, a); if (na.sign() == 0) return false; tp = pl->d * aa / na - dot(a, c0); }
  if (pl && cy && ns == 1) return sAt(0, tp) != cy->r2;
  if (pl && ns == 2) { const Q s0 = sAt(0, tp), s1 = sAt(1, tp); return s0 != s1 || s0.sign() < 0; }
  if (cy && ns == 2) return sAt(0, meetAt(0, 1)) != cy->r2;
  if (ns == 3) { const Q t01 = meetAt(0, 1), t02 = meetAt(0, 2); return t01 != t02 || sAt(0, t01).sign() < 0; }
  return false;
}
// Three planes and cylinders without a common point: two of them have none (above); or all three are swept along one direction a
// (cylinders with axes along a, planes with n . a = 0) - then their common points are whole lines along a, or
// nothing, and in the plane across a through the origin they are circles and lines. The common points of two circles
// lie on a line too (2 (c2 - c1) . x = |c2|^2 - |c1|^2 - r2^2 + r1^2: subtract the two equations). So there are two
// lines (given, or of two circles); parallel and not the same: nothing in common; not parallel: their one point P,
// rational - and the three have a common point only if P is on every circle and every line (exact). Three lines
// alone (three planes round one direction) are tbPlanesApart, above.
inline bool tbShapesApart(const TbShape& x, const TbShape& y, const TbShape& z) {
  const TbShape* sh[3] = {&x, &y, &z};
  for (int k = 0; k < 3; ++k) if (sh[k]->kind != 1 && sh[k]->kind != 2) return false;
  if (tbShapesApart(x, y) || tbShapesApart(x, z) || tbShapesApart(y, z)) return true;
  const TbShape* cy[3]; int nc = 0; for (int k = 0; k < 3; ++k) if (sh[k]->kind == 2) cy[nc++] = sh[k];
  if (nc == 0) return false;
  const V3 a = cy[0]->a; const Q aa = dot(a, a);
  for (int k = 0; k < 3; ++k) if (sh[k]->kind == 2 ? !isZero(cross(sh[k]->a, a)) : dot(sh[k]->n, a).sign() != 0) return false;
  V3 cc[3]; for (int k = 0; k < nc; ++k) cc[k] = cy[k]->c - a * (dot(cy[k]->c, a) / aa);  // (the point of the axis in the plane across a through the origin)
  auto centre = [&](const TbShape* t) { for (int k = 0; k < nc; ++k) if (cy[k] == t) return cc[k]; return V3(Q(0), Q(0), Q(0)); };
  struct Ln { V3 n; Q d; }; std::vector<Ln> ln;
  for (int k = 0; k < 3; ++k) if (sh[k]->kind == 1) ln.push_back(Ln{sh[k]->n, sh[k]->d});
  for (int k = 1; k < nc; ++k) { const V3 m = cc[k] - cc[0]; if (isZero(m)) return false;  // (coaxial with the same radius: one surface)
    ln.push_back(Ln{m * Q(2), dot(cc[k], cc[k]) - dot(cc[0], cc[0]) - cy[k]->r2 + cy[0]->r2}); }
  if (ln.size() < 2) return false;
  for (size_t i = 0; i < ln.size(); ++i) for (size_t j = i + 1; j < ln.size(); ++j) {
    const V3 cr = cross(ln[i].n, ln[j].n);
    if (isZero(cr)) { int k = 0; while (ln[i].n[k].sign() == 0) ++k; if (ln[i].d * ln[j].n[k] != ln[j].d * ln[i].n[k]) return true; continue; }
    const Q det = dot(ln[i].n, cross(ln[j].n, a)); if (det.sign() == 0) throw BoolError("internal", "trimmed B-rep: two lines across a direction and the direction are dependent");
    const V3 P = (cross(ln[j].n, a) * ln[i].d + cross(a, ln[i].n) * ln[j].d) * (Q(1) / det);  // (n_i . P = d_i, n_j . P = d_j, a . P = 0)
    if (dot(ln[i].n, P) != ln[i].d || dot(ln[j].n, P) != ln[j].d || dot(a, P).sign() != 0) throw BoolError("internal", "trimmed B-rep: the point of two lines is not on them");
    for (int k = 0; k < 3; ++k) { const TbShape& t = *sh[k];
      if (t.kind == 1) { if (dot(t.n, P) != t.d) return true; } else { const V3 c0 = centre(&t); if (dot(P - c0, P - c0) != t.r2) return true; } }
    return false;  // (P is on all three: a line along a in common)
  }
  return false;
}
// How often a rule that is asked only after a search gave up has answered (for the tests and the records; counted,
// never read by the kernel): three surfaces without a common point, the line of two planes, two surfaces of a pair.
struct TbNearStats { int apart = 0, line = 0, pair = 0; };
inline TbNearStats& tbNearStats() { static TbNearStats s; return s; }
// Three surfaces without a common point, by the rules that are asked only after the search gave up: two of them have
// none (the old pairs, now whatever the third is - it may be of no kind - and the pairs with a sphere); two planes
// whose line misses the third (tbLineApart); three round one axis (tbRoundApart). Exact.
inline bool tbShapesApartMore(const TbShape& x, const TbShape& y, const TbShape& z) {
  const TbShape* sh[3] = {&x, &y, &z};
  for (int a = 0; a < 3; ++a) for (int b = a + 1; b < 3; ++b) if (tbShapesApart(*sh[a], *sh[b]) || tbSpheresApart(*sh[a], *sh[b])) return true;
  return tbLineApart(sh) || tbRoundApart(sh);
}
// ---- a plane and a circular cylinder that TOUCH along a line (exact, rational): n . a = 0 and (n . c - d)^2 = r2 (n . n).
// The line: along a, through t0 = c - n (n . c - d) / (n . n) (the point of the plane nearest the point c of the axis).
// The cylinder lies in one closed half of space of the plane, and the plane outside the cylinder or on it; their
// only common points are the line. So a curve ON one of the two never passes THROUGH the other: where it meets it, it
// touches it and stays on the side it was on. (docs/DECISIONS.md, 2026-12-11 "別々の立体の平面と円柱が線で接する配置".)
inline bool tbTouchLine(const TbShape& x, const TbShape& y, V3* t0 = nullptr, V3* a = nullptr) {
  const TbShape &pl = x.kind == 1 ? x : y, &cy = x.kind == 1 ? y : x;
  if (pl.kind != 1 || cy.kind != 2 || dot(pl.n, cy.a).sign() != 0) return false;
  const Q h = dot(pl.n, cy.c) - pl.d, nn = dot(pl.n, pl.n); if (h * h != cy.r2 * nn) return false;
  if (t0) *t0 = cy.c - pl.n * (h / nn); if (a) *a = cy.a; return true;
}
// Does the line (t0, along a) lie in the surface z? 1: it does (exact), 0: it does not (exact; then the two have at
// most two points in common), -1: not told (z is neither a plane nor a circular cylinder).
// tbLineOnPatch: the same for the surface of a patch - a plane, or the one quadric through it (a cylinder, a cone, a
// sphere, ...: the form q of tb_flush.hpp's quadricOf); -1 for any other patch. f: the form at t0, t0 + a and t0 - a
// (q(t0 + l a) is a polynomial of degree two in l: zero for every l exactly when it is at these three).
// tbRootIn: has c0 + c1 l + c2 l^2, given by its values f at l = 0, 1, -1, a zero in [l0, l1]? (exact; not all zero)
inline int tbLineOnPatch(const BezierPatch& B, const V3& t0, const V3& a, Q f[3]);  // (tb_flush.hpp)
inline bool tbRootIn(const Q f[3], const Q& l0, const Q& l1) {
  const Q c0 = f[0], c2 = (f[1] + f[2]) / Q(2) - f[0], c1 = (f[1] - f[2]) / Q(2);
  auto at = [&](const Q& l) { return (c0 + l * (c1 + l * c2)).sign(); };
  const int s0 = at(l0), s1 = at(l1); if (s0 * s1 <= 0) return true;
  if (c2.sign() == 0) return false;
  const Q lv = -c1 / (c2 * Q(2)); return l0 < lv && lv < l1 && at(lv) != s0;
}
inline int tbLineIn(const TbShape& z, const V3& t0, const V3& a) {
  if (z.kind == 1) return dot(z.n, a).sign() == 0 && dot(z.n, t0) == z.d ? 1 : 0;
  if (z.kind == 2) { if (!isZero(cross(z.a, a))) return 0; const V3 m = t0 - z.c; const Q along = dot(m, z.a); return dot(m, m) - along * along / dot(z.a, z.a) == z.r2 ? 1 : 0; }
  return -1;
}
inline std::vector<TriplePoint> tbTriples(bool crop, const BezierPatch& A, const BezierPatch& B, const BezierPatch& X, const SsiOptions& opt) {
  if (tbPlanesApart(A, B, X)) return {};
  return triplePointsFor(crop, A, B, X, opt);
}
struct NearBoundary : BoolError { explicit NearBoundary(const std::string& m) : BoolError("unsupported", "trimmed B-rep: " + m) {} };

// one of the solids that were put into the working solid: where its things start there, and itself as it was given
// (what is asked about a face alone - where it lies along the sides of its patches - is asked there)
struct Part { const TbSolid* T = nullptr; int s0 = 0, s1 = 0, v0 = 0, e0 = 0, e1 = 0, f0 = 0, f1 = 0; std::shared_ptr<Ctx> C; std::map<int, FaceLines> lines; std::map<int, BoolError> noFrame;
  int boxed = -1; double lo[3] = {0, 0, 0}, hi[3] = {0, 0, 0}; };  // boxed: 1 with a box that holds the whole solid (solidBox), 0 none known, -1 not asked yet
// the curves of two surfaces, cut at the points where they cross an edge (or that were given): the pieces, and for
// every cut the piece that arrives there and the one that leaves
struct XCurve { int i = 0, j = 0; std::vector<Chain> ch; std::map<int, int> arrive, leave; };
// a face on one of the two surfaces of such a curve (role 0: the first), and for every piece: 1 inside it, 0 outside, -1 not known
struct FaceStatus { int f = -1, role = 0; std::vector<int> st; };
struct Cand { int s = 0, p = 0; Z U{0, 0}, V{0, 0}; };  // a proved point: surface, patch, the box of its parameters

inline bool boxesMeet(const std::array<double, 6>& a, const std::array<double, 6>& b) { for (size_t k = 0; k < 3; ++k) if (a[k] > b[k + 3] || b[k] > a[k + 3]) return false; return true; }
inline bool nodesMeet(const SsiNode& x, const SsiNode& y) { for (int c = 0; c < 4; ++c) if (x.x[c].hi < y.x[c].lo || y.x[c].hi < x.x[c].lo) return false; return true; }

// does the patch over U x V miss the box H? Proved (the hull of the control points of its restrictions), or false.
inline bool patchMisses(const IPatch& I, const Z& U, const Z& V, const Z H[3], int depth, int& budget) {
  if (--budget < 0) return false;
  Z Y[3];
  if (boxInSpace(I.f, U, V, Y)) for (int c = 0; c < 3; ++c) if (Y[c].hi < H[c].lo || Y[c].lo > H[c].hi) return true;
  if (depth >= 40) return false;
  const double um = 0.5 * (U.lo + U.hi), vm = 0.5 * (V.lo + V.hi);
  if (U.hi - U.lo >= V.hi - V.lo) return patchMisses(I, Z{U.lo, um}, V, H, depth + 1, budget) && patchMisses(I, Z{um, U.hi}, V, H, depth + 1, budget);
  return patchMisses(I, U, Z{V.lo, vm}, H, depth + 1, budget) && patchMisses(I, U, Z{vm, V.hi}, H, depth + 1, budget);
}

// A box that holds the whole solid (doubles, rounded outwards; exact as a statement): the control points of its curved
// surfaces with a face and the proved boxes of its vertices (a flat face lies in the hull of its edges, and those are
// straight between vertices or lie on a curved surface with a face). False: no such box is known.
inline bool solidBox(Ctx& C, double lo[3], double hi[3]) {
  const TbSolid& T = C.T; bool any = false;
  for (int k = 0; k < 3; ++k) { lo[k] = 1e300; hi[k] = -1e300; }
  std::set<int> withFace; for (const TbFace& F : T.faces) withFace.insert(F.surf);
  for (int t : withFace) {
    bool flat = true; for (const BezierPatch& bp : T.surfaces[(size_t)t]) if (!flatPatch(bp).flat) flat = false;
    if (flat) continue;
    for (const BezierPatch& bp : T.surfaces[(size_t)t]) for (const H4& c : bp.h) { const V3 x = fromH(c); for (int k = 0; k < 3; ++k) { lo[k] = std::min(lo[k], x[k].lo); hi[k] = std::max(hi[k], x[k].hi); } any = true; }
  }
  std::set<int> vs; for (const TbEdge& e : T.edges) if (!e.closed) { vs.insert(e.v0); vs.insert(e.v1); }
  for (int v : vs) { const TbVertex& V = T.vertices[(size_t)v]; Z X[3]; if (!boxInSpace(C.I(V.s[0], V.p[0]).f, zOf(V.pt.x[0]), zOf(V.pt.x[1]), X)) return false;
    for (int k = 0; k < 3; ++k) { lo[k] = std::min(lo[k], X[k].lo); hi[k] = std::max(hi[k], X[k].hi); } any = true; }
  return any;
}
// A box that holds one FACE of the solid (doubles, rounded outwards; exact as a statement). False: none is known.
// A face on a curved surface: the control points of that surface (the face is a part of it). A flat face lies in the
// hull of its edges (it is bounded), and an edge of it is straight between its two vertices - inside the box round
// their two proved boxes - where its other surface is flat too, or lies on the patches of its other surface that its
// steps name - inside the box of their control points. (Every weight is asked to be positive: the hull holds the patch.)
inline bool faceBox(Ctx& C, const TbFace& F, double lo[3], double hi[3]) {
  const TbSolid& T = C.T; bool any = false;
  for (int k = 0; k < 3; ++k) { lo[k] = 1e300; hi[k] = -1e300; }
  auto flatS = [&](int s) { if (T.surfaces[(size_t)s].empty()) return false; for (const BezierPatch& bp : T.surfaces[(size_t)s]) if (!flatPatch(bp).flat) return false; return true; };
  auto patchIn = [&](const BezierPatch& bp) { for (const H4& c : bp.h) { if (c[3].sign() <= 0) return false; const V3 x = fromH(c); for (int k = 0; k < 3; ++k) { if (!std::isfinite(x[k].lo) || !std::isfinite(x[k].hi)) return false; lo[k] = std::min(lo[k], x[k].lo); hi[k] = std::max(hi[k], x[k].hi); } any = true; } return true; };
  if (F.surf < 0 || (size_t)F.surf >= T.surfaces.size()) return false;
  if (!flatS(F.surf)) { for (const BezierPatch& bp : T.surfaces[(size_t)F.surf]) if (!patchIn(bp)) return false; return any; }
  for (const TbUse& u : F.uses) {
    const TbEdge& e = T.edges[(size_t)u.edge]; if (e.si != F.surf && e.sj != F.surf) return false;
    const int other = e.si == F.surf ? e.sj : e.si;
    if (!e.closed && flatS(other)) {
      for (int v : {e.v0, e.v1}) { if (v < 0) return false; const TbVertex& V = T.vertices[(size_t)v]; Z X[3]; if (!boxInSpace(C.I(V.s[0], V.p[0]).f, zOf(V.pt.x[0]), zOf(V.pt.x[1]), X)) return false;
        for (int k = 0; k < 3; ++k) { if (!std::isfinite(X[k].lo) || !std::isfinite(X[k].hi)) return false; lo[k] = std::min(lo[k], X[k].lo); hi[k] = std::max(hi[k], X[k].hi); } any = true; }
      continue; }
    if (e.steps.empty()) return false;
    const auto it = T.pairs.find({e.si, e.sj}); if (it == T.pairs.end()) return false; const TbPair& pr = *it->second;
    for (const TbStep& st : e.steps) { const int ip = other == e.si ? pr.pa.at((size_t)st.a) : pr.pb.at((size_t)st.b); if (!patchIn(T.surfaces[(size_t)other].at((size_t)ip))) return false; }
  }
  return any;
}
// The piece of the line t0 + l a in the box [lo, hi] (the doubles taken as the rationals they are): l0 <= l <= l1. False: none.
inline bool lineInBox(const V3& t0, const V3& a, const double lo[3], const double hi[3], Q& l0, Q& l1) {
  bool lower = false, upper = false;
  for (int c = 0; c < 3; ++c) { if (!(lo[c] <= hi[c])) return false; const Q qlo = Q::fromDouble(lo[c]), qhi = Q::fromDouble(hi[c]);
    if (a[c].sign() == 0) { if (t0[c] < qlo || qhi < t0[c]) return false; continue; }
    Q u = (qlo - t0[c]) / a[c], v = (qhi - t0[c]) / a[c]; if (v < u) std::swap(u, v);
    if (!lower || l0 < u) { l0 = u; lower = true; } if (!upper || v < l1) { l1 = v; upper = true; }
    if (l1 < l0) return false; }
  return lower && upper;
}
// The piece of a line L (t0 + l a) that lies IN the surface of a face (all of it) which the face can reach:
// 1: every point of the face on L has l0 <= l <= l1; 0: the face has no point on L (proved); -1: not told.
// The points of the face on L are a closed, bounded set of the line; its two ends are points of the face's boundary
// (next to them L leaves the face without leaving its surface): points of its edges. An edge lies in the box of its
// steps - on every step it is on a patch of either surface, inside the box of the control points of both; straight
// between its two vertices where both surfaces are flat - and on its other surface z, where L is cut by z: where
// the form of z along L (tbLineOnPatch: a plane or a quadric, a polynomial of degree two in l at most) has a zero in
// the piece of L in that box (tbRootIn, exact) - the zero itself where the form is of degree one, the zeros closed in
// by halving otherwise (every test is the sign of the form at a rational l). z of another kind, or L in z: the piece
// of L in the edge's box. So the ends of the face on L are among these pieces, and the face between them.
inline int faceLineSpan(Ctx& C, const TbFace& F, const V3& t0, const V3& a, Q& l0, Q& l1) {
  const TbSolid& T = C.T; bool any = false;
  auto grow = [&](const Q& u, const Q& v) { if (!any || u < l0) l0 = u; if (!any || l1 < v) l1 = v; any = true; };
  auto flatS = [&](int s) { if (T.surfaces[(size_t)s].empty()) return false; for (const BezierPatch& bp : T.surfaces[(size_t)s]) if (!flatPatch(bp).flat) return false; return true; };
  auto patchBox = [&](const BezierPatch& bp, double lo[3], double hi[3]) { for (int k = 0; k < 3; ++k) { lo[k] = 1e300; hi[k] = -1e300; }
    for (const H4& c : bp.h) { if (c[3].sign() <= 0) return false; const V3 x = fromH(c); for (int k = 0; k < 3; ++k) { if (!std::isfinite(x[k].lo) || !std::isfinite(x[k].hi)) return false; lo[k] = std::min(lo[k], x[k].lo); hi[k] = std::max(hi[k], x[k].hi); } } return !bp.h.empty(); };
  if (F.uses.empty()) return -1;
  for (const TbUse& u : F.uses) {
    const TbEdge& e = T.edges[(size_t)u.edge]; if (e.si != F.surf && e.sj != F.surf) return -1;
    const int other = e.si == F.surf ? e.sj : e.si;
    // (the pieces of L in the boxes of the edge, each with the patch of the other surface the edge is on there)
    std::vector<std::pair<std::pair<Q, Q>, const BezierPatch*>> pieces;
    if (!e.closed && flatS(e.si) && flatS(e.sj)) {
      double lo[3] = {1e300, 1e300, 1e300}, hi[3] = {-1e300, -1e300, -1e300};
      for (int v : {e.v0, e.v1}) { if (v < 0) return -1; const TbVertex& V = T.vertices[(size_t)v]; Z X[3]; if (!boxInSpace(C.I(V.s[0], V.p[0]).f, zOf(V.pt.x[0]), zOf(V.pt.x[1]), X)) return -1;
        for (int k = 0; k < 3; ++k) { if (!std::isfinite(X[k].lo) || !std::isfinite(X[k].hi)) return -1; lo[k] = std::min(lo[k], X[k].lo); hi[k] = std::max(hi[k], X[k].hi); } }
      Q u0, u1; if (lineInBox(t0, a, lo, hi, u0, u1)) for (const BezierPatch& bp : T.surfaces[(size_t)other]) pieces.push_back({{u0, u1}, &bp});
    } else {
      if (e.steps.empty()) return -1;
      const auto it = T.pairs.find({e.si, e.sj}); if (it == T.pairs.end()) return -1; const TbPair& pr = *it->second;
      for (const TbStep& st : e.steps) {
        const BezierPatch &pi = T.surfaces[(size_t)e.si].at((size_t)pr.pa.at((size_t)st.a)), &pj = T.surfaces[(size_t)e.sj].at((size_t)pr.pb.at((size_t)st.b));
        double lo[3], hi[3], lo2[3], hi2[3]; if (!patchBox(pi, lo, hi) || !patchBox(pj, lo2, hi2)) return -1;
        for (int k = 0; k < 3; ++k) { lo[k] = std::max(lo[k], lo2[k]); hi[k] = std::min(hi[k], hi2[k]); }
        Q u0, u1; if (lineInBox(t0, a, lo, hi, u0, u1)) pieces.push_back({{u0, u1}, other == e.si ? &pi : &pj}); }
    }
    for (const auto& pc : pieces) {
      const Q &u0 = pc.first.first, &u1 = pc.first.second; Q f[3]; const int in = tbLineOnPatch(*pc.second, t0, a, f);
      if (in != 0) { grow(u0, u1); continue; }  // (L in the other surface, or a surface of another kind)
      if (f[0].sign() == 0 && f[1].sign() == 0 && f[2].sign() == 0) { grow(u0, u1); continue; }
      if (!tbRootIn(f, u0, u1)) continue;  // (L does not meet the other surface there: no point of this edge)
      const Q c2 = (f[1] + f[2]) / Q(2) - f[0], c1 = (f[1] - f[2]) / Q(2);
      if (c2.sign() == 0) { if (c1.sign() == 0) { grow(u0, u1); continue; } const Q r = -f[0] / c1; grow(r, r); continue; }
      Q lo = u0, hi = u1, x = u0, y = u1;  // (no zero in [u0, lo] and none in [hi, u1], halved 48 times)
      for (int k = 0; k < 48; ++k) { const Q m = (x + y) / Q(2); if (tbRootIn(f, u0, m)) y = m; else { x = m; lo = m; } }
      x = u0; y = u1; for (int k = 0; k < 48; ++k) { const Q m = (x + y) / Q(2); if (tbRootIn(f, m, u1)) x = m; else { y = m; hi = m; } }
      if (hi < lo) continue;
      grow(lo, hi);
    }
  }
  return any ? 1 : 0;
}
// Are two shapes one plane, or one circular cylinder? (exact)
inline bool tbSameShape(const TbShape& x, const TbShape& y) {
  if (x.kind != y.kind) return false;
  if (x.kind == 1) { if (!isZero(cross(x.n, y.n))) return false; int k = 0; while (x.n[k].sign() == 0) ++k; return x.d * y.n[k] == y.d * x.n[k]; }
  if (x.kind == 2) return isZero(cross(x.a, y.a)) && isZero(cross(y.c - x.c, x.a)) && x.r2 == y.r2;
  return false;
}

// the part v in [c, 1] of a patch (de Casteljau, exact), as tb_detail::upperU
inline BezierPatch upperV(const BezierPatch& B, const Q& c) {
  BezierPatch R = B; const int nv = B.dv + 1, n = B.dv; R.v0 = B.v0 + (B.v1 - B.v0) * c;
  for (int i = 0; i <= B.du; ++i) {
    std::vector<H4> col((size_t)n + 1); for (int j = 0; j <= n; ++j) col[(size_t)j] = B.h[(size_t)(i * nv + j)];
    R.h[(size_t)(i * nv + n)] = col[(size_t)n];
    for (int lvl = 1; lvl <= n; ++lvl) { for (int j = 0; j <= n - lvl; ++j) for (int k = 0; k < 4; ++k) col[(size_t)j][k] = col[(size_t)j][k] * (Q(1) - c) + col[(size_t)j + 1][k] * c; R.h[(size_t)(i * nv + (n - lvl))] = col[(size_t)(n - lvl)]; }
  }
  return R;
}
// The points where the curve of a patch and another one crosses the line u = c (ax 0) or v = c (ax 1) of the patch:
// the points on the low side of the part beyond the line (`sub`), each proved (intersectPatches: all of them), as
// points to be put on the curve of the whole patch (numbers -100, -101, ...; appended to ex). first: the patch with the
// line is the first of the two.
inline void lineNodes(const BezierPatch& sub, const BezierPatch& oth, bool first, int ax, double cD, const SsiOptions& opt, std::vector<SsiNode>& ex) {
  const size_t base = first ? 0 : 2, fx = base + (size_t)ax; const size_t had = ex.size();
  SsiOptions o = opt; o.extraNodes.clear(); o.edgeCrossings = nullptr;
  const PatchIntersection J = first ? intersectPatches(sub, oth, o) : intersectPatches(oth, sub, o);
  for (const SsiNode& nd : J.nodes) {
    if (nd.kind != 0) continue;
    if (!onLowSide(nd, first, ax)) continue;
    SsiNode y = nd; y.kind = 2; y.coord = -100 - (int)(ex.size() - had); y.coord2 = -1; y.cross = -1; y.exact = false; y.onP = y.onQ = -1;
    y.unique[fx] = Iv{std::nextafter(cD + (1 - cD) * nd.unique[fx].lo, -1e300), std::nextafter(cD + (1 - cD) * nd.unique[fx].hi, 1e300)}; y.x[fx] = Iv{cD, cD};
    ex.push_back(y);
  }
}
// tb_detail::lineAcross for either kind of line: the points where the edges of a face cross the line u = c (ax 0) or
// v = c (ax 1) of patch p of its surface, in order along the line, each with the side on which the face goes on.
// false (and why) when that cannot be proved for this line.
inline bool lineAcross2(Ctx& C, const TbFace& F, int p, int ax, double cD, std::vector<LineNode>& v, std::string& why) {
  const TbSolid& T = C.T; const Q c = Q::fromDouble(cD); v.clear();
  const BezierPatch sub = ax ? upperV(T.surfaces[(size_t)F.surf][(size_t)p], c) : upperU(T.surfaces[(size_t)F.surf][(size_t)p], c);
  try {
    for (const TbUse& u : F.uses) {
      const TbEdge& e = T.edges[(size_t)u.edge]; const TbPair& pr = C.pair(e.si, e.sj); const bool first = F.surf == e.si; const int base = first ? 0 : 2, ob = 2 - base, so = otherSurface(e, F.surf);
      std::set<std::pair<int, int>> ab; for (const TbStep& st : e.steps) if ((first ? pr.pa[(size_t)st.a] : pr.pb[(size_t)st.b]) == p) ab.insert({st.a, st.b});
      for (const auto& x : ab) {
        const int pOth = first ? pr.pb[(size_t)x.second] : pr.pa[(size_t)x.first];
        std::vector<SsiNode> ex; const auto xt = pr.extras.find(x); if (xt != pr.extras.end()) ex = xt->second; const size_t had = ex.size();
        lineNodes(sub, T.surfaces[(size_t)so][(size_t)pOth], first, ax, cD, C.opt, ex);
        if (ex.size() == had) continue;
        const PatchIntersection now = retrace(T, e.si, e.sj, pr, x.first, x.second, ex, C.opt); const Arcs A = arcsOf(now);
        for (const TbStep& st : e.steps) {
          if (st.a != x.first || st.b != x.second) continue;
          const std::vector<TbStep> r = remap(A, now, st);
          for (size_t k = 0; k + 1 < r.size(); ++k) {
            const SsiNode& nd = now.nodes[(size_t)r[k].n1]; if (nd.kind != 2 || nd.coord > -100) continue;
            Z Du[3], Dv[3], N[3]; frameZ(C.I(F.surf, p), zOf(nd.x[base]), zOf(nd.x[base + 1]), Du, Dv); normalZ(C.I(so, pOth), zOf(nd.x[ob]), zOf(nd.x[ob + 1]), N);
            const int sg = sgn(dotZ(ax ? Du : Dv, N)); if (sg == 2) throw refuse("a line across a patch touches an edge");
            v.push_back(LineNode{nd.x[base + 1 - ax], sg == u.side});
          }
        }
      }
    }
  } catch (const BoolError& er) { if (er.stage == "internal") throw; why = er.what(); return false; }
  catch (const std::runtime_error& er) { why = er.what(); return false; }
  std::sort(v.begin(), v.end(), [](const LineNode& a, const LineNode& b) { return a.r.lo < b.r.lo; });
  for (size_t k = 0; k + 1 < v.size(); ++k) if (!ivBelow(v[k].r, v[k + 1].r)) { why = "two edges cross a line across a patch closer than can be told apart"; return false; }
  for (size_t k = 0; k + 1 < v.size(); ++k) if (v[k].up == v[k + 1].up) throw refuse("along a line across a patch the face is not alternately inside and outside between its edges (the rings do not bound a region)");
  return true;
}

struct Mix {
  TbSolid W; SsiOptions opt; std::vector<Part> parts; std::unique_ptr<Ctx> C; int oldV = 0;
  std::vector<std::vector<std::array<double, 6>>> box;        // per surface, per patch: its control points (doubles, widened)
  std::vector<int> onEdge; std::vector<char> extraStop;       // per vertex: the edge a new one lies on (-1: none); a point given to cut the curves at
  std::vector<std::array<std::pair<int, int>, 2>> usesOf;     // per edge: its two (face, side)
  std::map<std::pair<int, int>, std::vector<int>> edgesOfPair;
  std::map<std::array<int, 4>, std::vector<int>> newOn;       // {i, j, a, b}: the new points on that pair of patches of an edge's two surfaces
  std::set<std::pair<int, int>> own; std::set<std::array<int, 6>> tripled;
  bool tangent = false;  // one of the solids has tangent edges (twins; tb.hpp)
  // (cropFirst: the points of a surface on an edge are searched for with the planes cut down first - triplePointsFor
  //  with `crop` -, and as they were only where that search gives up. For pointAlong, whose plane through the line is
  //  as large as the whole solid and whose points are kept by nobody: the answer is 0 or 1. Not for a Boolean, whose
  //  points become the vertices of its result with the boxes the search gave them.)
  bool cropFirst = false;
  // (touchOk: a plane that touches a cylinder along a line - tbTouchLine, exact - is taken as what it is, where the
  //  search for what the two have in common gives up (it always does where they touch; where it does not, nothing
  //  changes). All the two have in common is the line, and each lies on one side of the other. So a curve on one of
  //  the two does not pass through the other: the points where an edge on the one meets the other are no cuts
  //  (`touched`: the two that touch, then the edge's other surface), and the two have no curve in which they cross
  //  (`touchPairs`). The Boolean, which sets this, refuses a result that keeps both sides of such a contact
  //  (touchRule). Not for pointAlong: a line that touches the boundary does not decide for its point.)
  bool touchOk = false; std::set<std::array<int, 3>> touched; std::set<std::pair<int, int>> touchPairs;
  struct TouchLine { TbShape pl, cy; V3 t0, a; };  // (a plane and a cylinder that touch, and their line: t0 + l a)
  std::map<std::pair<int, int>, std::vector<TouchLine>> touchLines; bool touchApartOn = true;
  // the surfaces i and j (their patches that meet): a plane and a cylinder that touch along a line - no curve is made
  bool touchPair(int i, int j, const std::vector<int>& pa, const std::vector<int>& pb) {
    if (!touchOk || pa.empty() || pb.empty() || W.touch.count({std::min(i, j), std::max(i, j)})) return false;
    for (int a : pa) for (int b : pb) if (!tbTouchLine(shapeOf(i, a), shapeOf(j, b))) return false;
    touchPairs.insert({std::min(i, j), std::max(i, j)}); return true;
  }
  // The same refusal for both ways (this file and tb_flush.hpp), on the result before it is checked.
  // A face of one solid on the one surface and a face of the other solid on the other have a common point only on
  // the line. Where they have one, take the first of them along the line: there the line enters one of the two faces
  // - through an edge of it, on that surface and a third one. The point is in both solids, and the search for the
  // common points of the three surfaces gives up there (two of them touch in it: no search proves such a point);
  // every edge of a solid is searched against every surface of the other. So there is an entry in `touched` for the
  // two surfaces (touchTriple). Where there is none, no two such faces meet, and nothing is to be said.
  // Where there is one, a result with a face on both may touch itself along the line or in a point of it (four
  // sheets of its boundary round it: not a solid), or have a face that narrows to a point which is no vertex; or the
  // two faces are far from each other and nothing is wrong - which of these is not worked out: refused. A result
  // with a face on one of the two only has, near the line, the boundary of one of the solids as it was.
  void touchRule(const TbSolid& R) {
    if (touched.empty()) return;
    std::set<int> faceOn; for (const TbFace& F : R.faces) faceOn.insert(F.surf);
    std::map<std::pair<int, int>, bool> apart;
    for (const auto& t : touched) if (faceOn.count(t[0]) && faceOn.count(t[1])) {
      const std::pair<int, int> pq{t[0], t[1]}; auto it = apart.find(pq); if (it == apart.end()) it = apart.emplace(pq, touchApart(pq)).first;
      if (it->second) continue;  // (no face on the plane meets a face on the cylinder: the two boundaries have no common point on the line)
      throw refuse("a plane touches a cylinder along a line (one of each solid), and the result keeps a face on both (it would touch itself along that line or in a point of it, or is not proved not to: not a solid there)"); }
  }
  // A face of one solid on the plane and a face of the OTHER solid on the cylinder of a contact (touchLines) have no
  // common point - proved, or false. Every common point of the two surfaces is on their line L (tbTouchLine). The
  // points of a face on L lie in a piece of L with rational ends (faceLineSpan: by the edges of the face; where that
  // is not told, the piece of L in the box of the face - faceBox, lineInBox), or there are none. Where the piece of
  // every face of the one solid on the plane is apart from the piece of every face of the other on the cylinder -
  // both ways round, and every face on a surface that is that plane or that cylinder as a set of points
  // (tbSameShape), whatever surface of the working solid it is on - no point of the boundary of one solid on the
  // one surface is a point of the boundary of the other on the other. Then the searches that touchTriple and
  // touchPair left out had nothing to find (a point of an edge of one solid on the one surface, in a face of the
  // other solid on the other, is such a common point), and on these two surfaces the boundaries of the two solids
  // do not meet: the result is what it is without the contact of the two SURFACES, which is of parts of them that
  // are not faces of both. (Two faces of ONE solid on the two are that solid's own boundary: nothing of the other
  // solid is there unless the other test finds it.)
  // (docs/DECISIONS.md, 2026-12-12 "接する平面と円柱の面が離れている配置".) GEONEL_TB_NOTOUCHAPART: never.
  bool touchApart(const std::pair<int, int>& pq) {
    if (!touchApartOn) return false;
    const auto lt = touchLines.find(pq); if (lt == touchLines.end() || lt->second.empty()) return false;
    for (const TouchLine& L : lt->second) {
      std::vector<std::pair<Q, Q>> onP[2], onC[2];
      for (size_t part = 0; part < parts.size() && part < 2; ++part) { Part& P = parts[part]; const TbSolid& T = *P.T;
        for (const TbFace& F : T.faces) { bool isP = false, isC = false, all = true;
          for (const BezierPatch& bp : T.surfaces[(size_t)F.surf]) { const TbShape h = tbShapeOf(bp); const bool p = tbSameShape(h, L.pl), c = tbSameShape(h, L.cy); if (p) isP = true; if (c) isC = true; if (!p && !c) all = false; }
          if (!isP && !isC) continue;
          Q l0, l1; int in = all && isP != isC ? faceLineSpan(*P.C, F, L.t0, L.a, l0, l1) : -1;
          if (in < 0) { double lo[3], hi[3]; if (!faceBox(*P.C, F, lo, hi)) return false; in = lineInBox(L.t0, L.a, lo, hi, l0, l1) ? 1 : 0; }  // (not told by its edges: by its box)
          if (in == 0) continue;
          if (isP) onP[part].push_back({l0, l1}); if (isC) onC[part].push_back({l0, l1}); } }
      if (parts.size() != 2) return false;
      if (std::getenv("GEONEL_TBDBG")) { std::printf("dbg:   touch apart? surfaces %d %d:", pq.first, pq.second); for (int k = 0; k < 2; ++k) { for (const auto& x : onP[k]) std::printf(" plane face of %d [%.9g %.9g]", k, x.first.toDouble(), x.second.toDouble()); for (const auto& x : onC[k]) std::printf(" cylinder face of %d [%.9g %.9g]", k, x.first.toDouble(), x.second.toDouble()); } std::printf("%c", 10); }
      for (int k = 0; k < 2; ++k) for (const auto& x : onP[k]) for (const auto& y : onC[1 - k]) if (!(x.second < y.first || y.second < x.first)) return false;
    }
    return true;
  }
  // After the search for the common points of three patches gave up. 1: two of the three (x and another) are a plane
  // and a cylinder that touch along a line which is not in the third. All the three have in common is on that line:
  // at most two points, in none of which a curve on one of the two passes through the other - no cut. Whether there
  // is such a point in the three patches at all is told exactly, by the line, the third surface and the boxes of the
  // patches (their control points, widened) and of the two solids (solidBox); where there may be one it is written
  // down in `touched`.
  // Refused when the line lies in the third. 0: nothing known (the refusal of the search stands).
  int touchTriple(const int s[3], const int p[3], int x) {
    if (!touchOk) return 0;
    int kx = -1; for (int k = 0; k < 3; ++k) if (s[k] == x) kx = k; if (kx < 0) return 0;
    for (int ky = 0; ky < 3; ++ky) { if (ky == kx) continue; const int kz = 3 - kx - ky; V3 t0, a;
      const std::pair<int, int> pq{std::min(s[kx], s[ky]), std::max(s[kx], s[ky])};
      if (W.touch.count(pq)) continue;  // (the two faces of a tangent edge of one solid: tb_tangent.hpp, and the ways of this file and tb_flush.hpp for them)
      if (!tbTouchLine(shapeOf(s[kx], p[kx]), shapeOf(s[ky], p[ky]), &t0, &a)) continue;
      Q f[3]; const int in = tbLineOnPatch(W.surfaces[(size_t)s[kz]][(size_t)p[kz]], t0, a, f);
      if (in < 0) continue;
      if (in == 1) throw refuse("an edge along the line in which a plane touches a cylinder (one of each solid; the edge lies in both: not yet)");
      // (the piece of the line in the boxes of all three patches and of both solids: l0 .. l1 of t0 + l a)
      for (Part& P : parts) if (P.boxed < 0) P.boxed = solidBox(*P.C, P.lo, P.hi) ? 1 : 0;
      bool none = false, lower = false, upper = false; Q l0, l1;
      for (int c = 0; c < 3 && !none; ++c) { double lo = -1e300, hi = 1e300; for (int k = 0; k < 3; ++k) { lo = std::max(lo, box[(size_t)s[k]][(size_t)p[k]][(size_t)c]); hi = std::min(hi, box[(size_t)s[k]][(size_t)p[k]][(size_t)c + 3]); }
        for (const Part& P : parts) if (P.boxed == 1) { lo = std::max(lo, P.lo[c]); hi = std::min(hi, P.hi[c]); }
        if (!(lo <= hi)) { none = true; break; }
        const Q qlo = Q::fromDouble(lo), qhi = Q::fromDouble(hi);
        if (a[c].sign() == 0) { if (t0[c] < qlo || qhi < t0[c]) none = true; continue; }
        Q u = (qlo - t0[c]) / a[c], v = (qhi - t0[c]) / a[c]; if (v < u) std::swap(u, v);
        if (!lower || l0 < u) { l0 = u; lower = true; } if (!upper || v < l1) { l1 = v; upper = true; }
        if (l1 < l0) none = true; }
      if (!none && lower && upper && !tbRootIn(f, l0, l1)) none = true;
      if (std::getenv("GEONEL_TBDBG")) { std::printf("dbg:   touch: surfaces %d %d touch, third %d (patches %d %d %d): %s", s[kx], s[ky], s[kz], p[kx], p[ky], p[kz], none ? "no point in the patches" : "a point may be in the patches"); if (lower && upper) std::printf(" (l %.6g .. %.6g, form %.3g %.3g %.3g)", l0.toDouble(), l1.toDouble(), f[0].toDouble(), f[1].toDouble(), f[2].toDouble()); for (int k = 0; k < 3; ++k) { const auto& b = box[(size_t)s[k]][(size_t)p[k]]; std::printf(" box %d [%.4g %.4g] [%.4g %.4g] [%.4g %.4g]", s[k], b[0], b[3], b[1], b[4], b[2], b[5]); } std::printf("%c", 10); }
      if (!none) { touched.insert({pq.first, pq.second, s[kz]});
        const TbShape &hx = shapeOf(s[kx], p[kx]), &hy = shapeOf(s[ky], p[ky]); TouchLine L; L.pl = hx.kind == 1 ? hx : hy; L.cy = hx.kind == 1 ? hy : hx; L.t0 = t0; L.a = a;
        std::vector<TouchLine>& ls = touchLines[pq]; bool have = false; for (const TouchLine& o : ls) if (tbSameShape(o.pl, L.pl) && tbSameShape(o.cy, L.cy)) have = true;
        if (!have) ls.push_back(L); }
      return 1; }
    return 0;
  }
  std::map<std::pair<int, int>, TbShape> shapes; bool shapesOn = !std::getenv("GEONEL_TB_NOSHAPES");
  const TbShape& shapeOf(int s, int p) { auto it = shapes.find({s, p}); if (it == shapes.end()) it = shapes.emplace(std::make_pair(s, p), shapesOn ? tbShapeOf(W.surfaces[(size_t)s][(size_t)p]) : TbShape()).first; return it->second; }
  bool apart3(const int s[3], const int p[3]) { return tbShapesApart(shapeOf(s[0], p[0]), shapeOf(s[1], p[1]), shapeOf(s[2], p[2])); }

  // (for the measurements: what the three surfaces of a search that failed are - GEONEL_TBDBG)
  void dbgTriple(const int s[3], const int p[3]) {
    if (!std::getenv("GEONEL_TBDBG")) return;
    for (int k = 0; k < 3; ++k) { const TbShape& h = shapeOf(s[k], p[k]); const int part = parts.size() > 1 && s[k] >= parts[1].s0 ? 1 : 0; bool aux = true; for (const TbFace& F : W.faces) if (F.surf == s[k]) aux = false;
      if (h.kind == 1) std::printf("dbg:   surface %d patch %d (solid %d%s): plane n (%.9g %.9g %.9g) d %.9g%c", s[k], p[k], part, aux ? ", no face" : "", h.n[0].toDouble(), h.n[1].toDouble(), h.n[2].toDouble(), h.d.toDouble(), 10);
      else if (h.kind == 2) std::printf("dbg:   surface %d patch %d (solid %d%s): cylinder a (%.9g %.9g %.9g) c (%.9g %.9g %.9g) r %.9g%c", s[k], p[k], part, aux ? ", no face" : "", h.a[0].toDouble(), h.a[1].toDouble(), h.a[2].toDouble(), h.c[0].toDouble(), h.c[1].toDouble(), h.c[2].toDouble(), std::sqrt(h.r2.toDouble()), 10);
      else if (h.kind == 3) std::printf("dbg:   surface %d patch %d (solid %d%s): sphere c (%.9g %.9g %.9g) r %.9g%c", s[k], p[k], part, aux ? ", no face" : "", h.c[0].toDouble(), h.c[1].toDouble(), h.c[2].toDouble(), std::sqrt(h.r2.toDouble()), 10);
      else std::printf("dbg:   surface %d patch %d (solid %d%s): other, degree %d x %d, %zu patches%c", s[k], p[k], part, aux ? ", no face" : "", W.surfaces[(size_t)s[k]][(size_t)p[k]].du, W.surfaces[(size_t)s[k]][(size_t)p[k]].dv, W.surfaces[(size_t)s[k]].size(), 10); }
    for (int a = 0; a < 3; ++a) for (int b = a + 1; b < 3; ++b) { const TbShape &x = shapeOf(s[a], p[a]), &y = shapeOf(s[b], p[b]); const TbShape &pl = x.kind == 1 ? x : y, &cy = x.kind == 1 ? y : x;
      if (pl.kind == 1 && cy.kind == 2 && dot(pl.n, cy.a).sign() == 0) { const Q h = dot(pl.n, cy.c) - pl.d; std::printf("dbg:   surfaces %d %d: a plane along a cylinder: (distance^2 - r^2) n.n has sign %d (%.3g)%c", s[a], s[b], (h * h - cy.r2 * dot(pl.n, pl.n)).sign(), (h * h - cy.r2 * dot(pl.n, pl.n)).toDouble(), 10); } }
  }
  // (for the measurements: how far the samples of an edge are from a plane or a cylinder x - an edge IN that surface shows as 0 all along)
  void dbgEdgeOn(int ei, int x) {
    if (!std::getenv("GEONEL_TBDBG")) return;
    const TbEdge& e = W.edges[(size_t)ei]; const TbPair& pr = C->pair(e.si, e.sj); const TbShape& h = shapeOf(x, 0);
    tbLastEdgePts().clear(); tbLastTripleX() = x < e.si ? 0 : x < e.sj ? 1 : 2;
    for (const TbStep& st : e.steps) { const PatchD D(W.surfaces[(size_t)e.si][(size_t)pr.pa[(size_t)st.a]]);
      for (const auto& sm : arcSamples(pr.I.pairs[(size_t)st.a][(size_t)st.b], C->A(e.si, e.sj, st.a, st.b), st.n0, st.n1)) { std::array<double, 3> X; D.eval(sm[0], sm[1], X.data()); tbLastEdgePts().push_back(X); } }
    if (h.kind == 0) { std::printf("dbg:   edge %d against surface %d: neither a plane nor a cylinder%c", ei, x, 10); return; }
    double lo = 1e300, hi = 0; size_t n = 0;
    for (const TbStep& st : e.steps) { const PatchD D(W.surfaces[(size_t)e.si][(size_t)pr.pa[(size_t)st.a]]);
      for (const auto& sm : arcSamples(pr.I.pairs[(size_t)st.a][(size_t)st.b], C->A(e.si, e.sj, st.a, st.b), st.n0, st.n1)) { double X[3]; D.eval(sm[0], sm[1], X); double d;
        if (h.kind == 1) { const double nn[3] = {h.n[0].toDouble(), h.n[1].toDouble(), h.n[2].toDouble()}; d = std::fabs(nn[0] * X[0] + nn[1] * X[1] + nn[2] * X[2] - h.d.toDouble()) / std::sqrt(nn[0] * nn[0] + nn[1] * nn[1] + nn[2] * nn[2]); }
        else if (h.kind == 3) { double q2 = 0; for (int k = 0; k < 3; ++k) q2 += (X[k] - h.c[k].toDouble()) * (X[k] - h.c[k].toDouble()); d = std::fabs(std::sqrt(q2) - std::sqrt(h.r2.toDouble())); }
        else { const double a[3] = {h.a[0].toDouble(), h.a[1].toDouble(), h.a[2].toDouble()}, m[3] = {X[0] - h.c[0].toDouble(), X[1] - h.c[1].toDouble(), X[2] - h.c[2].toDouble()}; const double aa = a[0] * a[0] + a[1] * a[1] + a[2] * a[2], al = (m[0] * a[0] + m[1] * a[1] + m[2] * a[2]) / aa;
          double q2 = 0; for (int k = 0; k < 3; ++k) q2 += (m[k] - al * a[k]) * (m[k] - al * a[k]); d = std::fabs(std::sqrt(q2) - std::sqrt(h.r2.toDouble())); }
        lo = std::min(lo, d); hi = std::max(hi, d); ++n; } }
    std::printf("dbg:   edge %d (surfaces %d %d, %s) against surface %d: %zu samples, distance %.3g .. %.3g%c", ei, e.si, e.sj, e.closed ? "closed" : "open", x, n, lo, hi, 10);
  }
  // (for the measurements: the surfaces of two vertices that cannot be told apart - GEONEL_TBDBG)
  void dbgVertices(int i, int j, int v, int w) {
    if (!std::getenv("GEONEL_TBDBG")) return;
    std::printf("dbg: on the curve of surfaces %d %d: the vertices %d and %d (old below %d)%c", i, j, v, w, oldV, 10);
    for (int x : {v, w}) { if (x < 0 || x >= (int)W.vertices.size()) { std::printf("dbg:   %d: not a vertex%c", x, 10); continue; } const TbVertex& V = W.vertices[(size_t)x];
      Z X[3]; const bool ok = boxInSpace(C->I(V.s[0], V.p[0]).f, zOf(V.pt.x[0]), zOf(V.pt.x[1]), X);
      std::printf("dbg:   vertex %d of surfaces %d %d %d at (%.12g %.12g %.12g) width %.3g%c", x, V.s[0], V.s[1], V.s[2], ok ? X[0].lo : 0, ok ? X[1].lo : 0, ok ? X[2].lo : 0, ok ? std::max(X[0].hi - X[0].lo, std::max(X[1].hi - X[1].lo, X[2].hi - X[2].lo)) : -1, 10);
      dbgTriple(V.s, V.p); }
    { V3 X[2]; bool ok = v >= 0 && w >= 0 && v < (int)W.vertices.size() && w < (int)W.vertices.size(); int n = 0;
      if (ok) for (int x : {v, w}) { const TbVertex& V = W.vertices[(size_t)x]; const TbShape *h[3] = {&shapeOf(V.s[0], V.p[0]), &shapeOf(V.s[1], V.p[1]), &shapeOf(V.s[2], V.p[2])};
        if (h[0]->kind != 1 || h[1]->kind != 1 || h[2]->kind != 1) { ok = false; break; }
        const Q det = dot(h[0]->n, cross(h[1]->n, h[2]->n)); if (det.sign() == 0) { ok = false; break; }
        X[n++] = (cross(h[1]->n, h[2]->n) * h[0]->d + cross(h[2]->n, h[0]->n) * h[1]->d + cross(h[0]->n, h[1]->n) * h[2]->d) * (Q(1) / det); }
      if (ok) { const V3 d = X[1] - X[0]; std::printf("dbg:   both are points of three planes; exactly: %s; the difference (%.3g %.3g %.3g)%c", isZero(d) ? "the SAME point" : "two points", d[0].toDouble(), d[1].toDouble(), d[2].toDouble(), 10);
        for (int x : {v, w}) { const TbVertex& V = W.vertices[(size_t)x]; for (int k = 0; k < 3; ++k) { const TbShape& h = shapeOf(V.s[k], V.p[k]); const int o = x == v ? 1 : 0; std::printf("dbg:     the point of vertex %d against the plane %d of vertex %d: %.3g%c", x == v ? w : v, V.s[k], x, ((dot(h.n, X[o]) - h.d)).toDouble() / std::sqrt(dot(h.n, h.n).toDouble()), 10); } } } }
    for (const auto& kv : W.touch) std::printf("dbg:   touch: surfaces %d %d, auxiliary %d%s%s%c", kv.first.first, kv.first.second, kv.second.aux, kv.second.only ? ", only" : "", kv.second.cross ? ", cross" : "", 10);
  }
  int add(const TbSolid& T) {
    Part P; P.T = &T; P.s0 = (int)W.surfaces.size(); P.v0 = (int)W.vertices.size(); P.e0 = (int)W.edges.size(); P.f0 = (int)W.faces.size();
    W.surfaces.insert(W.surfaces.end(), T.surfaces.begin(), T.surfaces.end());
    for (TbVertex V : T.vertices) { for (int k = 0; k < 3; ++k) V.s[k] += P.s0; W.vertices.push_back(V); }
    for (TbEdge e : T.edges) { e.si += P.s0; e.sj += P.s0; if (e.v0 >= 0) e.v0 += P.v0; if (e.v1 >= 0) e.v1 += P.v0; W.edges.push_back(std::move(e)); }
    for (TbFace F : T.faces) { F.surf += P.s0; for (TbUse& u : F.uses) u.edge += P.e0; W.faces.push_back(std::move(F)); }
    for (const auto& kv : T.pairs) {
      std::shared_ptr<TbPair> pr = kv.second; const std::pair<int, int> key{kv.first.first + P.s0, kv.first.second + P.s0};
      if (P.v0 != 0) {  // (the numbers of the vertices on its curves change)
        pr = std::make_shared<TbPair>(*kv.second); own.insert(key);
        for (auto& row : pr->I.pairs) for (PatchIntersection& PI : row) for (SsiNode& n : PI.nodes) if (n.kind == 2 && n.coord >= 0) n.coord += P.v0;
        for (auto& ex : pr->extras) for (SsiNode& n : ex.second) if (n.kind == 2 && n.coord >= 0) n.coord += P.v0;
      }
      W.pairs[key] = pr;
    }
    P.s1 = (int)W.surfaces.size(); P.e1 = (int)W.edges.size(); P.f1 = (int)W.faces.size();
    // (tangent edges: the twins, the vertices that are one point, the surfaces that touch - W always has the two lists in full)
    for (int k = 0; k < (int)T.edges.size(); ++k) { const int t = tbTwin(T, k); W.twin.push_back(t < 0 ? -1 : t + P.e0); }
    for (int v = 0; v < (int)T.vertices.size(); ++v) W.same.push_back(tbSame(T, v) + P.v0);
    for (const auto& kv : T.touch) { TbTouch tc = kv.second; tc.aux += P.s0; W.touch[{kv.first.first + P.s0, kv.first.second + P.s0}] = tc; }
    // (the vertices of four or more surfaces: the corners go with the solid, and their vertices are one point - `same`)
    for (const TbCorner& K : T.corners) { TbCorner c = K; for (int& x : c.surfaces) x += P.s0; for (int& x : c.vertices) x += P.v0; W.corners.push_back(std::move(c)); }
    if (!T.twin.empty() || !T.touch.empty()) tangent = true;
    P.C = std::make_shared<Ctx>(T); P.C->opt = opt;
    parts.push_back(P); return (int)parts.size() - 1;
  }
  int addSurface(const std::vector<BezierPatch>& S) { W.surfaces.push_back(S); return (int)W.surfaces.size() - 1; }
  void start() {
    oldV = (int)W.vertices.size(); onEdge.assign((size_t)oldV, -1); extraStop.assign((size_t)oldV, 0);
    box.resize(W.surfaces.size());
    for (size_t s = 0; s < W.surfaces.size(); ++s) for (const BezierPatch& bp : W.surfaces[s]) {
      std::array<double, 6> bx{1e300, 1e300, 1e300, -1e300, -1e300, -1e300};
      for (const H4& c : bp.h) { const double w = c[3].toDouble(); for (size_t k = 0; k < 3; ++k) { const double x = c[k].toDouble() / w, pad = 1e-11 * (1 + std::fabs(x)); bx[k] = std::min(bx[k], x - pad); bx[k + 3] = std::max(bx[k + 3], x + pad); } }
      box[s].push_back(bx);
    }
    C.reset(new Ctx(W)); C->opt = opt;
    usesOf.assign(W.edges.size(), std::array<std::pair<int, int>, 2>{{{-1, 0}, {-1, 0}}});
    for (size_t f = 0; f < W.faces.size(); ++f) for (const TbUse& u : W.faces[f].uses) {
      auto& slot = usesOf[(size_t)u.edge]; const int k = slot[0].first < 0 ? 0 : slot[1].first < 0 ? 1 : -1;
      if (k < 0) throw refuse("an edge with more than two faces");
      slot[(size_t)k] = {(int)f, u.side};
    }
    for (size_t e = 0; e < W.edges.size(); ++e) {
      // (one half of a tangent edge has one face, on its first surface; the other face is on its twin)
      if (W.twin[e] >= 0) { if (usesOf[e][0].first < 0 || usesOf[e][1].first >= 0 || W.faces[(size_t)usesOf[e][0].first].surf != W.edges[e].si) throw refuse("one half of a tangent edge that has not one face, on its own surface"); }
      else if (usesOf[e][1].first < 0) throw refuse("an edge without its two faces (the boundary is not closed)");
      edgesOfPair[{W.edges[e].si, W.edges[e].sj}].push_back((int)e); }
  }
  int twinOf(int e) const { return e >= 0 && (size_t)e < W.twin.size() ? W.twin[(size_t)e] : -1; }
  int partOfFace(int f) const { for (size_t k = 0; k < parts.size(); ++k) if (f >= parts[k].f0 && f < parts[k].f1) return (int)k; throw BoolError("internal", "trimmed B-rep: a face of no solid"); }
  int partOfEdge(int e) const { for (size_t k = 0; k < parts.size(); ++k) if (e >= parts[k].e0 && e < parts[k].e1) return (int)k; throw BoolError("internal", "trimmed B-rep: an edge of no solid"); }
  FaceLines& linesOf(Part& P, int fo) { auto it = P.lines.find(fo); if (it == P.lines.end()) it = P.lines.emplace(fo, faceLines(*P.C, P.T->faces[(size_t)fo])).first; return it->second; }
  TbPair& mut(int i, int j) { auto& p = W.pairs.at({i, j}); if (own.insert({i, j}).second) p = std::make_shared<TbPair>(*p); return *p; }
  int newVertex(const TbVertex& V, bool stop) { W.vertices.push_back(V); W.same.push_back((int)W.vertices.size() - 1); onEdge.push_back(-1); extraStop.push_back(stop ? 1 : 0); return (int)W.vertices.size() - 1; }

  // A common point of an edge's two surfaces and a third one, outside the box that holds the edge's whole solid
  // (proved: the box of the point in space misses it): a point of the curve the edge runs along, far beyond the edge.
  // It cuts no edge. (The curve of two planes of a pyramid goes on beyond the pyramid and meets two faces of a box
  // round it in one point: four surfaces through a point that is a point of neither solid.)
  std::map<int, bool> flatOf; std::map<std::pair<int, int>, std::vector<int>> edgesBetween;  // (the edges of the two solids by their two surfaces: asked before any piece is made)
  bool flatSurf(int s) { const auto it = flatOf.find(s); if (it != flatOf.end()) return it->second; bool f = !W.surfaces[(size_t)s].empty(); for (const BezierPatch& bp : W.surfaces[(size_t)s]) if (!nbool_detail::flatPatch(bp).flat) f = false; return flatOf[s] = f; }
  bool offSolid(int ei, int part, int s, int p, const TriplePoint& t) {
    Z X[3]; if (!boxInSpace(C->I(s, p).f, zOf(t.x[0]), zOf(t.x[1]), X)) return false;
    // (the edge between two planes: the straight piece between its two vertices, inside the box round their two boxes)
    // (The search is made once for a curve - `tripled` - and the points are those of every edge on it: the point is
    //  left out only if it is off every edge of the solid between these two planes.)
    const TbEdge& e0 = W.edges[(size_t)ei];
    if (flatSurf(e0.si) && flatSurf(e0.sj)) {
      if (edgesBetween.empty()) for (int k = 0; k < (int)W.edges.size(); ++k) edgesBetween[{W.edges[(size_t)k].si, W.edges[(size_t)k].sj}].push_back(k);
      bool off = true;
      for (int k : edgesBetween[{e0.si, e0.sj}]) { const TbEdge& e = W.edges[(size_t)k]; if (e.closed) { off = false; break; }
        Z A[3], B[3]; bool ok = true, miss = false;
        for (int v : {e.v0, e.v1}) { const TbVertex& V = W.vertices[(size_t)v]; if (!boxInSpace(C->I(V.s[0], V.p[0]).f, zOf(V.pt.x[0]), zOf(V.pt.x[1]), v == e.v0 ? A : B)) ok = false; }
        if (ok) for (int c = 0; c < 3; ++c) if (X[c].lo > std::max(A[c].hi, B[c].hi) || X[c].hi < std::min(A[c].lo, B[c].lo)) miss = true;
        if (!miss) { off = false; break; } }
      if (off) return true; }
    Part& P = parts[(size_t)part]; if (P.boxed < 0) P.boxed = solidBox(*P.C, P.lo, P.hi) ? 1 : 0;
    if (!P.boxed) return false;
    for (int k = 0; k < 3; ++k) if (X[k].lo > P.hi[k] || X[k].hi < P.lo[k]) return true;
    return false;
  }
  // After the search for the common points of three patches gave up, and no two of the three touch exactly
  // (touchTriple): two of the three are planes that are not parallel, and the third is a plane or a quadric that
  // their line L (rational) does not lie in. All the three surfaces have in common is on L: the zeros of the third's
  // form along L, a polynomial of degree two at most with rational coefficients (tbLineOnPatch). Where the piece of L
  // that matters holds none of them (tbRootIn: exact, the signs of the form at rational points), the search had
  // nothing to find that anybody keeps. The piece that matters: L inside the boxes of the three patches (a common
  // point of the patches is in all three) and inside the box of the edge's whole solid (a point outside it is on no
  // edge of that solid: offSolid leaves such points out too); and, where the two planes are the edge's own two
  // surfaces, inside the box round the two vertices of one of the solid's edges between these two planes (such an
  // edge is the straight piece between its vertices - offSolid again; the search is made once for all of them).
  // A point of L on the third surface outside these pieces is a point of no edge of this solid: it cuts nothing, and
  // no curve changes its side of a face of this solid there. The box of the OTHER solid is not used: a point on an
  // edge of this solid outside it would still be where the edge's faces end along the curves through it.
  // true: no point (proved). false: nothing known (the refusal of the search stands). GEONEL_TB_NONEAR: never.
  bool nearOk = !std::getenv("GEONEL_TB_NONEAR");
  // `edges`: whether the pieces between the vertices of the edges are asked (Mix::cutBy, which keeps no point off the
  // solid's edges: offSolid); without it (tb_flush.hpp) only the boxes of the patches and of the solid.
  bool lineTriple(const int s[3], const int p[3], int ei, bool edges = true) {
    if (!nearOk || ei < 0) return false;
    const TbEdge& e0 = W.edges[(size_t)ei];
    { const Part& P0 = parts[(size_t)partOfEdge(ei)]; int mine = 0; for (int k = 0; k < 3; ++k) if (s[k] >= P0.s0 && s[k] < P0.s1) ++mine; if (mine < 2) return false; }  // (two of the three are surfaces of the edge's solid: a point of the three on faces of both solids is on that solid)
    for (int kz = 0; kz < 3; ++kz) { const int ka = (kz + 1) % 3, kb = (kz + 2) % 3; const TbShape &pa = shapeOf(s[ka], p[ka]), &pb = shapeOf(s[kb], p[kb]);
      if (pa.kind != 1 || pb.kind != 1) continue;
      const V3 a = cross(pa.n, pb.n); const Q cc = dot(a, a); if (cc.sign() == 0) continue;
      const V3 t0 = cross(pb.n * pa.d - pa.n * pb.d, a) * (Q(1) / cc);
      if (dot(pa.n, t0) != pa.d || dot(pb.n, t0) != pb.d) throw BoolError("internal", "trimmed B-rep: the point of the line of two planes is not in them");
      Q f[3]; if (tbLineOnPatch(W.surfaces[(size_t)s[kz]][(size_t)p[kz]], t0, a, f) != 0) continue;
      Part& P = parts[(size_t)partOfEdge(ei)]; if (P.boxed < 0) P.boxed = solidBox(*P.C, P.lo, P.hi) ? 1 : 0;
      double lo[3], hi[3]; bool none = false;
      for (int c = 0; c < 3; ++c) { lo[c] = -1e300; hi[c] = 1e300; for (int k = 0; k < 3; ++k) { lo[c] = std::max(lo[c], box[(size_t)s[k]][(size_t)p[k]][(size_t)c]); hi[c] = std::min(hi[c], box[(size_t)s[k]][(size_t)p[k]][(size_t)c + 3]); }
        if (P.boxed == 1) { lo[c] = std::max(lo[c], P.lo[c]); hi[c] = std::min(hi[c], P.hi[c]); }
        if (!(lo[c] <= hi[c])) none = true; }
      bool proved = none; Q l0, l1; int pieces = 0;
      if (!proved) {
        const bool own = (s[ka] == e0.si && s[kb] == e0.sj) || (s[ka] == e0.sj && s[kb] == e0.si);
        std::vector<std::array<double, 6>> where;
        bool byEdges = edges && own && flatSurf(e0.si) && flatSurf(e0.sj);
        if (byEdges) {
          if (edgesBetween.empty()) for (int k = 0; k < (int)W.edges.size(); ++k) edgesBetween[{W.edges[(size_t)k].si, W.edges[(size_t)k].sj}].push_back(k);
          for (int k : edgesBetween[{e0.si, e0.sj}]) { const TbEdge& e = W.edges[(size_t)k]; if (e.closed) { byEdges = false; break; }
            Z A[3], B[3]; bool ok = true;
            for (int v : {e.v0, e.v1}) { const TbVertex& V = W.vertices[(size_t)v]; if (!boxInSpace(C->I(V.s[0], V.p[0]).f, zOf(V.pt.x[0]), zOf(V.pt.x[1]), v == e.v0 ? A : B)) ok = false; }
            if (!ok) { byEdges = false; break; }
            std::array<double, 6> b; bool empty = false;
            for (size_t c = 0; c < 3; ++c) { b[c] = std::max(lo[c], std::min(A[c].lo, B[c].lo)); b[c + 3] = std::min(hi[c], std::max(A[c].hi, B[c].hi)); if (!std::isfinite(b[c]) || !std::isfinite(b[c + 3])) ok = false; if (!(b[c] <= b[c + 3])) empty = true; }
            if (!ok) { byEdges = false; break; }
            if (!empty) where.push_back(b); } }
        if (!byEdges) { where.clear(); where.push_back({lo[0], lo[1], lo[2], hi[0], hi[1], hi[2]}); }
        proved = true;
        for (const auto& b : where) { const double blo[3] = {b[0], b[1], b[2]}, bhi[3] = {b[3], b[4], b[5]}; ++pieces;
          if (lineInBox(t0, a, blo, bhi, l0, l1) && tbRootIn(f, l0, l1)) { proved = false; break; } }
      }
      if (std::getenv("GEONEL_TBDBG")) std::printf("dbg:   line of two planes (surfaces %d %d) against surface %d: %s (%d pieces of the line; the form at l = 0, 1, -1: %.3g %.3g %.3g)%c", s[ka], s[kb], s[kz], proved ? "no point where the edges are" : "a point may be on an edge", pieces, f[0].toDouble(), f[1].toDouble(), f[2].toDouble(), 10);
      if (proved) { ++tbNearStats().line; return true; } }
    return false;
  }
  // the points of the surface x on the curves that the edge e runs along (the pairs of patches it passes through)
  void cutBy(int ei, int x) {
    const TbEdge& e = W.edges[(size_t)ei]; const TbPair& pr = C->pair(e.si, e.sj);
    std::set<std::pair<int, int>> ab; for (const TbStep& st : e.steps) ab.insert({st.a, st.b});
    for (const auto& q : ab) {
      const int pa = pr.pa[(size_t)q.first], pb = pr.pb[(size_t)q.second];
      for (int px = 0; px < (int)W.surfaces[(size_t)x].size(); ++px) {
        if (!tripled.insert({e.si, e.sj, q.first, q.second, x, px}).second) continue;
        const auto &ba = box[(size_t)e.si][(size_t)pa], &bb = box[(size_t)e.sj][(size_t)pb], &bx = box[(size_t)x][(size_t)px];
        bool meet = true; for (size_t k = 0; k < 3; ++k) if (std::max(ba[k], std::max(bb[k], bx[k])) > std::min(ba[k + 3], std::min(bb[k + 3], bx[k + 3]))) meet = false;
        if (!meet) continue;
        int s[3] = {e.si, e.sj, x}, p[3] = {pa, pb, px};
        for (int a = 0; a < 3; ++a) for (int b = a + 1; b < 3; ++b) if (s[b] < s[a]) { std::swap(s[a], s[b]); std::swap(p[a], p[b]); }
        std::vector<TriplePoint> tp;
        if (apart3(s, p)) continue;  // (planes and cylinders without a common point: exact)
        bool have = false;
        if (cropFirst && !tangent) { TbTick tick("mix.cutBy.cropped"); const BezierPatch &b0 = W.surfaces[(size_t)s[0]][(size_t)p[0]], &b1 = W.surfaces[(size_t)s[1]][(size_t)p[1]], &b2 = W.surfaces[(size_t)s[2]][(size_t)p[2]];
          if (tbPlanesApart(b0, b1, b2)) continue;
          try { tp = triplePointsFor(true, b0, b1, b2, opt); have = true; } catch (const BoolError&) { throw; } catch (const std::runtime_error&) {} }
        if (!have)
        try { TbTick tick("mix.cutBy.triples"); tp = tbTriples(tangent, W.surfaces[(size_t)s[0]][(size_t)p[0]], W.surfaces[(size_t)s[1]][(size_t)p[1]], W.surfaces[(size_t)s[2]][(size_t)p[2]], opt); }
        catch (const BoolError&) { throw; } catch (const std::runtime_error& er) { if (std::getenv("GEONEL_TBDBG")) std::printf("dbg: triple of surfaces %d %d %d, patches %d %d %d (edge %d of surfaces %d %d, cut by %d): %s\n", s[0], s[1], s[2], p[0], p[1], p[2], ei, e.si, e.sj, x, er.what());
          dbgTriple(s, p); dbgEdgeOn(ei, x);
          if (touchTriple(s, p, x)) continue;  // (the edge touches x where it meets it: no cut)
          if (nearOk && tbShapesApartMore(shapeOf(s[0], p[0]), shapeOf(s[1], p[1]), shapeOf(s[2], p[2]))) { ++tbNearStats().apart; if (std::getenv("GEONEL_TBDBG")) std::printf("dbg:   the three surfaces have no common point (exact)%c", 10); continue; }
          if (lineTriple(s, p, ei)) continue;  // (two planes whose line does not meet the third where the edges are: no point)
          throw tripleErr(W.surfaces, s, er, p); }
        for (const TriplePoint& t : tp) {
          if (offSolid(ei, partOfEdge(ei), s[0], p[0], t)) continue;
          TbVertex V; for (int k = 0; k < 3; ++k) { V.s[k] = s[k]; V.p[k] = p[k]; } V.pt = t; V.det = vertexDet(*C, V); newOn[{e.si, e.sj, q.first, q.second}].push_back(newVertex(V, false)); }
      }
    }
  }
  // the curves of the edges traced again through the new points; every edge there in terms of the new arcs; which new point lies on which edge
  void retraceAll() {
    for (const auto& kv : newOn) {
      const int i = kv.first[0], j = kv.first[1], a = kv.first[2], b = kv.first[3];
      TbPair& pr = mut(i, j); std::vector<SsiNode>& ex = pr.extras[{a, b}]; const size_t had = ex.size();
      for (int v : kv.second) ex.push_back(vertexNode(W.vertices[(size_t)v], v, i, j));
      for (size_t x = had; x < ex.size(); ++x) for (size_t y = x + 1; y < ex.size(); ++y) if (nodesMeet(ex[x], ex[y])) { if (std::getenv("GEONEL_TBDBG")) { const TbVertex &X = W.vertices[(size_t)ex[x].coord], &Y = W.vertices[(size_t)ex[y].coord]; std::printf("dbg: on the curve of %d %d (patches %d %d): points of surfaces %d %d %d (patches %d %d %d) and %d %d %d (patches %d %d %d); widths %.3g %.3g\n", i, j, a, b, X.s[0], X.s[1], X.s[2], X.p[0], X.p[1], X.p[2], Y.s[0], Y.s[1], Y.s[2], Y.p[0], Y.p[1], Y.p[2], ex[x].x[0].hi - ex[x].x[0].lo, ex[y].x[0].hi - ex[y].x[0].lo); } throw refuse("two points of the other solid's surfaces on one edge cannot be told apart (four surfaces through one point: an edge of one solid through an edge of the other, or through a plane that carries two faces of the other back to back)"); }
      PatchIntersection now; TbTick tick("mix.retraceAll.retrace");
      try { now = retrace(W, i, j, pr, a, b, ex, opt); } catch (const BoolError&) { if (std::getenv("GEONEL_TBDBG")) for (const SsiNode& x : ex) for (const SsiNode& o : pr.I.pairs[(size_t)a][(size_t)b].nodes) if (o.kind == 2 && o.coord != x.coord && nodesMeet(x, o)) dbgVertices(i, j, x.coord, o.coord); throw; } catch (const std::runtime_error& er) { throw wrapErr(er, "an edge through the points of the other solid's surfaces on it"); }
      const Arcs A = arcsOf(now);
      for (int ei : edgesOfPair[{i, j}]) { TbEdge& e = W.edges[(size_t)ei]; std::vector<TbStep> steps;
        for (const TbStep& st : e.steps) { if (st.a != a || st.b != b) { steps.push_back(st); continue; } const std::vector<TbStep> r = remap(A, now, st); steps.insert(steps.end(), r.begin(), r.end()); }
        e.steps = std::move(steps); }
      pr.I.pairs[(size_t)a][(size_t)b] = std::move(now);
    }
    newOn.clear(); C->arcs.clear();
    for (size_t ei = 0; ei < W.edges.size(); ++ei) { const TbEdge& e = W.edges[ei]; const TbPair& pr = C->pair(e.si, e.sj);
      for (const TbStep& st : e.steps) { const SsiNode& nd = pr.I.pairs[(size_t)st.a][(size_t)st.b].nodes[(size_t)st.n1]; if (nd.kind != 2 || nd.coord < oldV) continue;
        if (onEdge[(size_t)nd.coord] >= 0 && onEdge[(size_t)nd.coord] != (int)ei) throw BoolError("internal", "trimmed B-rep: a point on two edges"); onEdge[(size_t)nd.coord] = (int)ei; } }
  }
  // Tangent edges: the two halves of one are one curve, so a surface of the other solid meets both in the same points.
  // The new points on the one half and those on the other are paired by their boxes in space (as tbCut does it): as
  // many on each, with the same third surface, and every box of the one meets exactly one box of the other - then the
  // two are the same point (the box of a point holds it, and the points of the two halves are the same set). Refused otherwise.
  void pairTwins() {
    if (!tangent) return;
    std::map<int, std::vector<int>> on; for (int v = oldV; v < (int)W.vertices.size(); ++v) if (onEdge[(size_t)v] >= 0 && twinOf(onEdge[(size_t)v]) >= 0) on[onEdge[(size_t)v]].push_back(v);
    auto third = [&](int v, int e) { const TbVertex& V = W.vertices[(size_t)v]; for (int k = 0; k < 3; ++k) if (V.s[k] != W.edges[(size_t)e].si && V.s[k] != W.edges[(size_t)e].sj) return V.s[k]; return -1; };
    auto boxOf = [&](int v, Z X[3]) { const TbVertex& V = W.vertices[(size_t)v]; if (!boxInSpace(C->I(V.s[0], V.p[0]).f, zOf(V.pt.x[0]), zOf(V.pt.x[1]), X)) throw refuse("a point of the other solid's surface on a tangent edge: its place is not enclosed"); };
    for (const auto& kv : on) {
      const int k = kv.first, t = twinOf(k); const auto ot = on.find(t);
      if (ot == on.end() || ot->second.size() != kv.second.size()) throw refuse("a surface of the other solid meets the two halves of a tangent edge in different numbers of points");
      if (t < k) continue;
      std::set<int> taken;
      for (int a : kv.second) { Z A[3]; boxOf(a, A); int hit = -1;
        for (int b : ot->second) { if (third(a, k) != third(b, t)) continue; Z B[3]; boxOf(b, B); bool meet = true; for (int c = 0; c < 3; ++c) if (A[c].hi < B[c].lo || B[c].hi < A[c].lo) meet = false; if (!meet) continue; if (hit >= 0) throw refuse("two points of the other solid's surfaces on a tangent edge cannot be told apart"); hit = b; }
        if (hit < 0 || !taken.insert(hit).second) throw refuse("the points of the other solid's surfaces on the two halves of a tangent edge do not pair up");
        W.same[(size_t)std::max(a, hit)] = std::min(a, hit); }
    }
  }
  // Flush faces, found before anything is searched for: the test of makePair (two flat patches whose boxes meet, in
  // one plane - exact), which refuses them after the points on the edges have been searched for (a search that runs
  // out of its budget on an edge that lies in a face of the other solid: minutes). The same placements, sooner.
  void refuseFlush(const std::set<int>& sa, const std::set<int>& sb) const { if (flushAt(sa, sb)) throw refuse("a surface of one solid and a surface of the other lie in one plane (flush faces: not yet)"); }
  bool flushAt(const std::set<int>& sa, const std::set<int>& sb) const {
    for (int i : sa) for (int j : sb) {
      std::vector<int> pa, pb;
      for (int p = 0; p < (int)W.surfaces[(size_t)i].size(); ++p) for (const auto& bq : box[(size_t)j]) if (boxesMeet(box[(size_t)i][(size_t)p], bq)) { pa.push_back(p); break; }
      for (int p = 0; p < (int)W.surfaces[(size_t)j].size(); ++p) for (const auto& bq : box[(size_t)i]) if (boxesMeet(box[(size_t)j][(size_t)p], bq)) { pb.push_back(p); break; }
      for (int a : pa) { const nbool_detail::FlatPatch fa = nbool_detail::flatPatch(W.surfaces[(size_t)i][(size_t)a]); if (!fa.flat || fa.orient == 0) continue;
        for (int b : pb) { const nbool_detail::FlatPatch fb = nbool_detail::flatPatch(W.surfaces[(size_t)j][(size_t)b]); if (!fb.flat || fb.orient == 0 || !isZero(cross(fa.n, fb.n))) continue;
          int k = 0; while (fa.n[k].sign() == 0) ++k;
          const Q lam = fb.n[k] / fa.n[k]; if (fb.d != lam * fa.d || lam.sign() == 0) continue;
          return true; } }
    }
    return false;
  }
  bool isStop(int v) const { return v >= oldV && (onEdge[(size_t)v] >= 0 || extraStop[(size_t)v]); }
  // (2026-12-19, work-equator36) The curve of the surfaces i and j has pieces that run along a side of a patch
  // (tb_detail::seamPieces): the chains of curveOf do not have them. Such a piece is crossed by no edge of either
  // solid (the point where an edge meets it is a point of three patches on a side of one of them, refused when the
  // points on the edges are searched for), so it is inside a face or outside it as a whole. Outside every face of i,
  // or outside every face of j, it is no part of the result and may be left out; that is asked exactly of the surface
  // on whose patch's side it lies (seamPieceInFace), and by boxes of the other (faceBox: exact as a statement; a face
  // on a curved surface counts as reached). A piece not proved outside is REFUSED - it would be an edge of the result,
  // or the border between what is kept of a face and what is not, and nothing below knows of it. The sides are told
  // (tbSeamRefused) for tbBoolean, which then tries on other patches of the same surfaces (tbSeamsAway).
  // GEONEL_TB_NOSEAMRUN in the environment: as before this date (the wrong answers come back; for the tests that show them).
  // Asked where the curve of two surfaces is made (makePair) and again before its chains are taken (curveOf, and
  // makeCross of tb_flush.hpp - there a curve may also come from the solids themselves): once for a curve as it is.
  bool seamOn = !std::getenv("GEONEL_TB_NOSEAMRUN"); std::set<std::pair<int, int>> seamSeen;
  void seamRuns(int i, int j, const TbPair& pr) {
    if (!seamOn || !seamSeen.insert({i, j}).second) return;
    std::vector<std::vector<H4>> bad;
    for (const SeamPiece& s : seamPieces(pr)) {
      const BezierPatch& sp = W.surfaces[(size_t)(s.first ? i : j)][(size_t)s.patch]; const std::vector<H4> sd = nsolid_detail::side(sp, sideOfLine(s.cc, s.ee));
      double slo[3] = {1e300, 1e300, 1e300}, shi[3] = {-1e300, -1e300, -1e300}; bool sbox = true;
      for (const H4& c : sd) { if (c[3].sign() <= 0) { sbox = false; break; } const V3 x = fromH(c); for (int k = 0; k < 3; ++k) { slo[k] = std::min(slo[k], x[k].lo); shi[k] = std::max(shi[k], x[k].hi); } }
      bool in[2] = {false, false};
      for (int role = 0; role < 2; ++role) { const int surf = role ? j : i; const bool ownSide = (role == 0) == s.first;
        for (int f = 0; f < (int)W.faces.size() && !in[role]; ++f) { if (W.faces[(size_t)f].surf != surf) continue;
          Part& P = parts[(size_t)partOfFace(f)]; const int fo = f - P.f0; const TbFace& F = P.T->faces[(size_t)fo];
          if (F.uses.empty()) { in[role] = true; continue; }
          if (ownSide) {
            try { in[role] = seamPieceInFace(*P.C, F, linesOf(P, fo), s) != 0; }
            catch (const BoolError& e) { if (e.stage == "internal") throw; in[role] = true; } catch (const std::runtime_error&) { in[role] = true; }
          } else { double lo[3], hi[3]; in[role] = !sbox || !faceBox(*P.C, F, lo, hi); if (!in[role]) { in[role] = true; for (int k = 0; k < 3; ++k) if (slo[k] > hi[k] || shi[k] < lo[k]) in[role] = false; } }
        } }
      ++tbSeamStats().pieces; if (in[0] && in[1]) bad.push_back(sd); else ++tbSeamStats().outside;
    }
    if (bad.empty()) return;
    tbSeamRefused() = bad; ++tbSeamStats().refused;
    throw refuse(std::string(tbSeamRefusal()) + " (the plane of a face in the plane of the circle in which the patches of a sphere or a torus meet, a face along the line between two patches of a cylinder), and is not proved outside the faces: it is no edge here (not yet)");
  }
  // the curves of the surfaces i < j (of the patches whose boxes meet), through the new points that are on an edge or were given. false: no two patches meet
  bool makePair(int i, int j) {
    auto pr = std::make_shared<TbPair>(); std::map<int, int> posA, posB;
    for (int p = 0; p < (int)W.surfaces[(size_t)i].size(); ++p) for (const auto& bq : box[(size_t)j]) if (boxesMeet(box[(size_t)i][(size_t)p], bq)) { posA[p] = (int)pr->pa.size(); pr->pa.push_back(p); break; }
    for (int p = 0; p < (int)W.surfaces[(size_t)j].size(); ++p) for (const auto& bq : box[(size_t)i]) if (boxesMeet(box[(size_t)j][(size_t)p], bq)) { posB[p] = (int)pr->pb.size(); pr->pb.push_back(p); break; }
    if (pr->pa.empty() || pr->pb.empty()) return false;
    { bool apart = true; for (int a : pr->pa) for (int b : pr->pb) if (apart && !tbShapesApart(shapeOf(i, a), shapeOf(j, b))) apart = false; if (apart) return false; }  // (planes and cylinders without a common point: exact - no curve)
    for (int v = oldV; v < (int)W.vertices.size(); ++v) {
      if (!isStop(v)) continue;
      const TbVertex& V = W.vertices[(size_t)v]; int ki = -1, kj = -1; for (int k = 0; k < 3; ++k) { if (V.s[k] == i) ki = k; if (V.s[k] == j) kj = k; }
      if (ki < 0 || kj < 0) continue;
      const auto ia = posA.find(V.p[ki]), ib = posB.find(V.p[kj]); if (ia == posA.end() || ib == posB.end()) throw BoolError("internal", "trimmed B-rep: a point of three surfaces on patches whose boxes do not meet");
      pr->extras[{ia->second, ib->second}].push_back(vertexNode(V, v, i, j));
    }
    for (const auto& kv : pr->extras) for (size_t x = 0; x < kv.second.size(); ++x) for (size_t y = x + 1; y < kv.second.size(); ++y) if (nodesMeet(kv.second[x], kv.second[y])) throw refuse("two points on the curve of two faces cannot be told apart (four surfaces through one point: an edge of one solid through an edge of the other, or through a plane that carries two faces of the other back to back)");
    std::vector<BezierPatch> A, B; for (int p : pr->pa) A.push_back(W.surfaces[(size_t)i][(size_t)p]); for (int p : pr->pb) B.push_back(W.surfaces[(size_t)j][(size_t)p]);
    try { TbTick tick("mix.makePair.intersect"); pr->I = intersectSurfaces(A, B, opt, [&](int a, int b) { const auto it = pr->extras.find({a, b}); return it == pr->extras.end() ? std::vector<SsiNode>() : it->second; }); }
    catch (const BoolError&) { throw; } catch (const std::runtime_error& er) {
      if (pr->extras.empty() && touchPair(i, j, pr->pa, pr->pb)) return false;  // (a plane that touches a cylinder along a line: they cross in no curve)
      if (nearOk && pr->extras.empty()) { bool apart = true; for (int a : pr->pa) for (int b : pr->pb) if (apart && !tbShapesApart(shapeOf(i, a), shapeOf(j, b)) && !tbSpheresApart(shapeOf(i, a), shapeOf(j, b))) apart = false; if (apart) { ++tbNearStats().pair; return false; } }  // (a sphere and a plane, cylinder or sphere without a common point: exact - no curve)
      throw wrapErr(er, "the curve of a surface of one solid and a surface of the other"); }
    for (const auto& row : pr->I.coplanar) for (int c : row) if (c != 0) throw refuse("a surface of one solid and a surface of the other lie in one plane (flush faces: not yet)");
    if (!pr->I.blown.empty()) throw refuse("a pole of a surface of one solid in a plane of the other (not yet)");
    seamRuns(i, j, *pr);
    W.pairs[{i, j}] = pr; own.insert({i, j});
    return true;
  }
  XCurve curveOf(int i, int j) {
    { const auto sp = W.pairs.find({i, j}); if (sp != W.pairs.end()) seamRuns(i, j, *sp->second); }
    XCurve cv; cv.i = i; cv.j = j; cv.ch = chainsOf(*C, i, j, [&](int v) { return isStop(v); });
    for (size_t c = 0; c < cv.ch.size(); ++c) {
      const Chain& ch = cv.ch[c];
      if (ch.v0 >= 0 && !cv.leave.emplace(ch.v0, (int)c).second) throw BoolError("internal", "trimmed B-rep: two pieces of a curve leave one point");
      if (ch.v1 >= 0 && !cv.arrive.emplace(ch.v1, (int)c).second) throw BoolError("internal", "trimmed B-rep: two pieces of a curve arrive in one point");
    }
    return cv;
  }
  // the side of the edge's other surface on which the face f lies, when the point v is on an edge of f (0: it is not)
  int flipSide(int f, int v) const { if (!(v >= oldV) || onEdge[(size_t)v] < 0) return 0; for (const auto& u : usesOf[(size_t)onEdge[(size_t)v]]) if (u.first == f) return u.second; return 0; }
  void say(FaceStatus& S, int c, int x, std::vector<int>& queue) const {
    if (S.st[(size_t)c] < 0) { S.st[(size_t)c] = x; queue.push_back(c); }
    else if (S.st[(size_t)c] != x) throw refuse("a piece of the curve of two faces is inside a face at one end and outside at the other (the curve touches an edge, or passes through a vertex)");
  }
  void spread(const XCurve& cv, FaceStatus& S, std::vector<int>& queue) const {
    for (size_t q = 0; q < queue.size(); ++q) {
      const int c = queue[q]; const Chain& ch = cv.ch[(size_t)c]; const int st = S.st[(size_t)c];
      if (ch.v0 >= 0) { const auto it = cv.arrive.find(ch.v0); if (it != cv.arrive.end()) say(S, it->second, flipSide(S.f, ch.v0) ? 1 - st : st, queue); }
      if (ch.v1 >= 0) { const auto it = cv.leave.find(ch.v1); if (it != cv.leave.end()) say(S, it->second, flipSide(S.f, ch.v1) ? 1 - st : st, queue); }
    }
  }
  // what the cuts on the edges of the face say, handed on along the curves
  void seed(const XCurve& cv, FaceStatus& S) const {
    S.st.assign(cv.ch.size(), -1); std::vector<int> queue;
    for (size_t c = 0; c < cv.ch.size(); ++c) {
      const Chain& ch = cv.ch[c];
      if (ch.v0 >= 0) { const int sd = flipSide(S.f, ch.v0); if (sd) say(S, (int)c, crossSign(cv.i, cv.j, W.vertices[(size_t)ch.v0]) == sd ? 1 : 0, queue); }
      if (ch.v1 >= 0) { const int sd = flipSide(S.f, ch.v1); if (sd) say(S, (int)c, -crossSign(cv.i, cv.j, W.vertices[(size_t)ch.v1]) == sd ? 1 : 0, queue); }
    }
    spread(cv, S, queue);
  }
  // Where a face none of whose edges crosses a side of a patch lies (tb_detail::frameBySplit, which draws lines u = c
  // through the inner points of the arcs of its edges, on a grid of 1/4096): here for a surface of one patch, by lines
  // of either kind, through points of straight edges too (an arc of two points has no inner one), on a finer grid where
  // the face spans less than 1/64 of the patch. The four sides of the patch are joined at the corners and no edge
  // crosses them: they are inside the face or outside as a whole, and the start of the line is a point of one of them.
  // 1: inside, 0: outside; refused where no line tells.
  int frameBySplit2(Part& P, int fo) {
    TbTick tick("mix.frameBySplit2");
    Ctx& K = *P.C; const TbSolid& T = *P.T; const TbFace& F = T.faces[(size_t)fo];
    struct LC { int ax; double c, w; }; std::vector<LC> cands; double lo[2] = {1, 1}, hi[2] = {0, 0};
    for (const TbUse& u : F.uses) {
      const TbEdge& e = T.edges[(size_t)u.edge]; const TbPair& pr = K.pair(e.si, e.sj); const size_t base = F.surf == e.si ? 0 : 2;
      for (const TbStep& st : e.steps) {
        const std::vector<std::array<double, 4>> sm = arcSamples(pr.I.pairs[(size_t)st.a][(size_t)st.b], K.A(e.si, e.sj, st.a, st.b), st.n0, st.n1);
        for (const auto& x : sm) for (int ax = 0; ax < 2; ++ax) { lo[ax] = std::min(lo[ax], x[base + (size_t)ax]); hi[ax] = std::max(hi[ax], x[base + (size_t)ax]); }
        for (size_t k = 0; k + 1 < sm.size(); ++k) { const double du = std::fabs(sm[k + 1][base] - sm[k][base]), dv = std::fabs(sm[k + 1][base + 1] - sm[k][base + 1]);
          for (double t : {0.5, 0.3125, 0.71875}) { cands.push_back(LC{0, sm[k][base] + t * (sm[k + 1][base] - sm[k][base]), du / (du + dv + 1e-300)}); cands.push_back(LC{1, sm[k][base + 1] + t * (sm[k + 1][base + 1] - sm[k][base + 1]), dv / (du + dv + 1e-300)}); } }
      }
    }
    std::stable_sort(cands.begin(), cands.end(), [](const LC& a, const LC& b) { return a.w > b.w; });
    std::string last = "no point of an edge to draw a line through"; int tried = 0; std::set<std::array<long long, 2>> seenC;
    for (const LC& cd : cands) {
      double den = 4096; long long band = 64; const double ext = hi[cd.ax] - lo[cd.ax];
      if (ext < 1.0 / 64) { band = 16; while (den < 64 / std::max(ext, 1e-12) && den < 17592186044416.0) den *= 2; }
      const long long grid = std::llround(cd.c * den); if ((double)grid < den / 64 || (double)grid > den - den / 64 || !seenC.insert({cd.ax, grid / band}).second) continue;
      if (++tried > 8) break;
      std::vector<LineNode> v; if (!lineAcross2(K, F, 0, cd.ax, (double)grid / den, v, last) || v.empty()) continue;
      if (v.front().up == v.back().up) throw refuse("a line across a patch starts and ends on different sides of the face, and no edge of the face crosses a side of the patch (the rings do not bound a region)");
      return v.front().up ? 0 : 1;
    }
    throw refuse("the edges of a face cross no side of a patch of its surface, and where the face lies is not told by a line across the patch either (lines of either kind): " + last);
  }
  // tb_detail::lineStatus, and where that cannot tell where a face without a crossing of a side lies: frameBySplit2
  bool lineStatus2(Part& P, int fo, FaceLines& L, int patch, int c, int e, const Iv& r) {
    const TbFace& F = P.T->faces[(size_t)fo];
    try { return lineStatus(*P.C, F, L, patch, c, e, r); }
    catch (const BoolError& er) {
      if (std::getenv("GEONEL_TBDBG")) std::printf("dbg: lineStatus2: face %d on surface %d (%zu patches, %zu edges, %zu sides with crossings): %s%c", fo, F.surf, P.T->surfaces[(size_t)F.surf].size(), F.uses.size(), L.at.size(), er.what(), 10);
      if (er.stage == "internal" || !L.at.empty() || F.uses.empty() || P.T->surfaces[(size_t)F.surf].size() != 1 || std::string(er.what()).find("where the face lies is not told by a line across the patch either") == std::string::npos) throw;
      const auto known = P.noFrame.find(fo); if (known != P.noFrame.end()) throw known->second;
      int st;
      try { st = frameBySplit2(P, fo); } catch (const BoolError& e2) { if (e2.stage != "internal") P.noFrame.emplace(fo, e2); throw; }
      for (int cc = 0; cc < 2; ++cc) for (int ee = 0; ee < 2; ++ee) L.freeStatus[{0, cc, ee}] = st;
      return st != 0;
    }
  }
  // A lot of pieces that cross no edge of the face and no side of a patch: by a line u = c or v = c across a patch,
  // as tb_detail::pieceByLine (which is written for a face on the first of the two surfaces and for lines u = c only -
  // a piece that runs along u = const, as a straight piece in a flat patch may, is crossed by none of those).
  int pieceByLine2(const XCurve& cv, Part& P, int fo, int role, const std::vector<TbStep>& steps) {
    TbTick tick("mix.pieceByLine2");
    const TbFace& F = P.T->faces[(size_t)fo]; const int own_ = role ? cv.j : cv.i, other = role ? cv.i : cv.j; const bool first = role == 0; const size_t base = first ? 0 : 2;
    const TbPair& pr = C->pair(cv.i, cv.j); FaceLines& L = linesOf(P, fo);
    struct LC { int patch, ax; double c, w; }; std::vector<LC> cands; std::map<std::pair<int, int>, std::pair<double, double>> span;  // (of the piece in a patch, along u and along v)
    for (const TbStep& st : steps) {
      const std::vector<std::array<double, 4>> sm = arcSamples(pr.I.pairs[(size_t)st.a][(size_t)st.b], C->A(cv.i, cv.j, st.a, st.b), st.n0, st.n1); const int patch = first ? pr.pa[(size_t)st.a] : pr.pb[(size_t)st.b];
      for (const auto& x : sm) for (int ax = 0; ax < 2; ++ax) { const auto it = span.find({patch, ax}); const double c = x[base + (size_t)ax]; if (it == span.end()) span[{patch, ax}] = {c, c}; else { it->second.first = std::min(it->second.first, c); it->second.second = std::max(it->second.second, c); } }
      for (size_t k = 1; k + 1 < sm.size(); ++k) { const double du = std::fabs(sm[k + 1][base] - sm[k - 1][base]), dv = std::fabs(sm[k + 1][base + 1] - sm[k - 1][base + 1]);
        cands.push_back(LC{patch, 0, sm[k][base], du / (du + dv + 1e-300)}); cands.push_back(LC{patch, 1, sm[k][base + 1], dv / (du + dv + 1e-300)}); }
      if (sm.size() == 2) for (double t : {0.5, 0.3125, 0.71875}) { const double u = sm[0][base] + t * (sm[1][base] - sm[0][base]), v = sm[0][base + 1] + t * (sm[1][base + 1] - sm[0][base + 1]), du = std::fabs(sm[1][base] - sm[0][base]), dv = std::fabs(sm[1][base + 1] - sm[0][base + 1]);
        cands.push_back(LC{patch, 0, u, du / (du + dv + 1e-300)}); cands.push_back(LC{patch, 1, v, dv / (du + dv + 1e-300)}); }
    }
    std::stable_sort(cands.begin(), cands.end(), [](const LC& a, const LC& b) { return a.w > b.w; });
    std::string last = "no point of the piece to draw a line through"; int tried = 0; std::set<std::array<long long, 3>> seenC;
    for (const LC& cd : cands) {
      // the line: at a dyadic value near the point - on a grid of 1/4096 as a rule, on a finer one where the piece spans
      // less than 1/64 of the patch (a small piece in a large patch: a line of the coarse grid would pass it by)
      double den = 4096; long long band = 64;
      { const auto it = span.find({cd.patch, cd.ax}); const double ext = it == span.end() ? 1 : it->second.second - it->second.first;
        if (ext < 1.0 / 64) { band = 16; while (den < 64 / std::max(ext, 1e-12) && den < 17592186044416.0) den *= 2; } }
      const long long grid = std::llround(cd.c * den); if ((double)grid < den / 64 || (double)grid > den - den / 64 || !seenC.insert({cd.patch, cd.ax, den == 4096 ? grid / band : -1 - grid / band}).second) continue;
      if (++tried > 8) break;
      const double cD = (double)grid / den; const int p = cd.patch, ax = cd.ax; const size_t rn = base + 1 - (size_t)ax; std::vector<Iv> mine;
      try {
        const BezierPatch sub = ax ? upperV(W.surfaces[(size_t)own_][(size_t)p], Q::fromDouble(cD)) : upperU(W.surfaces[(size_t)own_][(size_t)p], Q::fromDouble(cD));
        std::set<std::pair<int, int>> ab; for (const TbStep& st : steps) if ((first ? pr.pa[(size_t)st.a] : pr.pb[(size_t)st.b]) == p) ab.insert({st.a, st.b});
        for (const auto& x : ab) {
          const BezierPatch& oth = W.surfaces[(size_t)other][(size_t)(first ? pr.pb[(size_t)x.second] : pr.pa[(size_t)x.first])];
          std::vector<SsiNode> ex; const auto xt = pr.extras.find(x); if (xt != pr.extras.end()) ex = xt->second; const size_t had = ex.size();
          lineNodes(sub, oth, first, ax, cD, opt, ex);
          if (std::getenv("GEONEL_TBDBG")) { std::printf("dbg:   pair %d %d: %zu points on the line:", x.first, x.second, ex.size() - had); for (size_t k = had; k < ex.size(); ++k) std::printf(" (%.6g %.6g | %.6g %.6g)", ex[k].x[0].lo, ex[k].x[1].lo, ex[k].x[2].lo, ex[k].x[3].lo); std::printf("; the piece here:"); for (const TbStep& st : steps) if (st.a == x.first && st.b == x.second) { const auto sm = arcSamples(pr.I.pairs[(size_t)st.a][(size_t)st.b], C->A(cv.i, cv.j, st.a, st.b), st.n0, st.n1); std::printf(" [%d->%d: (%.6g %.6g | %.6g %.6g) .. (%.6g %.6g | %.6g %.6g), %zu samples]", st.n0, st.n1, sm.front()[0], sm.front()[1], sm.front()[2], sm.front()[3], sm.back()[0], sm.back()[1], sm.back()[2], sm.back()[3], sm.size()); } std::puts(""); }
          if (ex.size() == had) continue;
          const PatchIntersection now = retrace(W, cv.i, cv.j, pr, x.first, x.second, ex, opt); const Arcs A = arcsOf(now);
          for (const TbStep& st : steps) { if (st.a != x.first || st.b != x.second) continue; const std::vector<TbStep> r = remap(A, now, st);
            for (size_t k = 0; k + 1 < r.size(); ++k) { const SsiNode& nd = now.nodes[(size_t)r[k].n1]; if (nd.kind == 2 && nd.coord <= -100) mine.push_back(nd.x[rn]); } }
        }
      } catch (const BoolError& er) { if (er.stage == "internal") throw; last = er.what(); if (std::getenv("GEONEL_TBDBG")) std::printf("dbg: piece by line: line %c = %g: %s%c", ax ? 'v' : 'u', cD, er.what(), 10); continue; }
      catch (const std::runtime_error& er) { last = er.what(); if (std::getenv("GEONEL_TBDBG")) std::printf("dbg: piece by line: line %c = %g: %s%c", ax ? 'v' : 'u', cD, er.what(), 10); continue; }
      if (std::getenv("GEONEL_TBDBG")) std::printf("dbg: piece by line: surfaces %d %d, face %d (role %d), patch %d, line %c = %g (weight %.3g): %zu crossings of the piece; %zu arcs\n", cv.i, cv.j, fo, role, p, ax ? 'v' : 'u', cD, cd.w, mine.size(), steps.size());
      if (mine.empty()) { last = "the line misses the piece"; continue; }
      std::vector<LineNode> v; if (!lineAcross2(*P.C, F, p, ax, cD, v, last)) continue;
      bool baseIn;
      try { baseIn = lineStatus2(P, fo, L, p, 1 - ax, 0, Iv{cD, cD}); } catch (const BoolError& er) { if (er.stage == "internal") throw; last = er.what(); continue; }
      if (!v.empty() && v.front().up == baseIn) throw refuse("a line across a patch starts on another side of the face than the side of the patch it starts on (the rings do not bound a region)");
      int below = -1; bool apart_ = true;
      for (size_t k = 0; k < v.size(); ++k) { if (ivBelow(v[k].r, mine[0])) below = (int)k; else if (!ivBelow(mine[0], v[k].r)) apart_ = false; }
      if (!apart_) { last = "the piece crosses the line closer to an edge of the face than can be told apart"; continue; }
      return (below >= 0 ? v[(size_t)below].up : baseIn) ? 1 : 0;
    }
    throw refuse("a piece of the curve of two faces that crosses no edge of a face and no side of a patch: inside the face or not is not told by a line across the patch either: " + last);
  }
  // a lot of pieces that no cut on an edge of the face says anything about: inside the face (1) or outside (0)
  int place(const XCurve& cv, const FaceStatus& S, const std::vector<int>& group) {
    TbTick tick("mix.place");
    Part& P = parts[(size_t)partOfFace(S.f)]; const int fo = S.f - P.f0; const TbFace& F = P.T->faces[(size_t)fo];
    if (F.uses.empty()) return 1;  // (a face without edges: the whole surface)
    const TbPair& pr = C->pair(cv.i, cv.j); FaceLines& L = linesOf(P, fo); const int role = S.role;
    std::vector<TbStep> all;
    for (int c : group) for (const TbStep& st : cv.ch[(size_t)c].steps) {
      all.push_back(st);
      for (int nd : {st.n0, st.n1}) {
        const SsiNode& x = pr.I.pairs[(size_t)st.a][(size_t)st.b].nodes[(size_t)nd]; if (x.kind != 0) continue;
        int cc, ee;
        if (x.exact) { const int on = role ? x.onQ : x.onP; if (on < 0 || on > 3) continue; lineOfSide(on, cc, ee); }
        else { if (x.coord2 >= 0 || x.seam != 0 || x.seamEnd || x.coord / 2 != role) continue; cc = x.coord % 2; ee = x.side; }
        try { return lineStatus2(P, fo, L, role ? pr.pb[(size_t)st.b] : pr.pa[(size_t)st.a], cc, ee, x.x[2 * role + 1 - cc]) ? 1 : 0; }
        catch (const BoolError& er) { if (er.stage == "internal") throw; }
      }
    }
    return pieceByLine2(cv, P, fo, role, all);
  }
  // the pieces that are still not known, in lots that hang together through the cuts; those that `need` says are asked for are placed
  void settle(const XCurve& cv, FaceStatus& S, const std::function<bool(int)>& need) {
    std::vector<char> seen(cv.ch.size(), 0);
    for (size_t c0 = 0; c0 < cv.ch.size(); ++c0) {
      if (S.st[c0] >= 0 || seen[c0]) continue;
      std::vector<int> group{(int)c0}; seen[c0] = 1; bool needed = false;
      for (size_t q = 0; q < group.size(); ++q) {
        const Chain& ch = cv.ch[(size_t)group[q]]; if (need(group[q])) needed = true;
        for (int end = 0; end < 2; ++end) { const int v = end ? ch.v1 : ch.v0; if (v < 0) continue; const auto& m = end ? cv.leave : cv.arrive; const auto it = m.find(v); if (it == m.end() || seen[(size_t)it->second]) continue;
          if (S.st[(size_t)it->second] >= 0) throw BoolError("internal", "trimmed B-rep: a piece that is known next to one that is not"); seen[(size_t)it->second] = 1; group.push_back(it->second); }
      }
      if (!needed) continue;
      const int in = place(cv, S, group); for (int c : group) S.st[(size_t)c] = in;
    }
  }
  // the box of a proved point in space
  bool boxOfCand(const Cand& c, Z X[3]) { return boxInSpace(C->I(c.s, c.p).f, c.U, c.V, X); }
  // does the box miss every surface with a face of that solid? (proved, or false)
  bool missesAll(Part& P, const Z H[3]) {
    TbTick tick("mix.missesAll");
    std::set<int> withFace; for (const TbFace& F : P.T->faces) withFace.insert(F.surf);
    int budget = 200000;
    for (int s : withFace) for (int p = 0; p < (int)P.T->surfaces[(size_t)s].size(); ++p) {
      const auto& b = box[(size_t)(s + P.s0)][(size_t)p]; bool far_ = false; for (size_t k = 0; k < 3; ++k) if (b[k] > H[k].hi || b[k + 3] < H[k].lo) far_ = true;
      if (far_) continue;
      if (!patchMisses(P.C->I(s, p), Z{0, 1}, Z{0, 1}, H, 0, budget)) return false;
    }
    return true;
  }
  // some proved points, all of them on the same side of the boundary of that solid: inside it (1) or outside (0)
  int whereIs(int other, const std::vector<Cand>& cands) {
    TbTick tick("mix.whereIs");
    std::string last = "no point to ask"; int tried = 0;
    for (const Cand& c : cands) {
      Z X[3]; if (!boxOfCand(c, X)) continue;
      if (++tried > 8) break;
      if (!missesAll(parts[(size_t)other], X)) { last = "a point of it is closer to a surface of the other solid than can be told apart"; continue; }
      const V3 pt(Q::fromDouble(0.5 * (X[0].lo + X[0].hi)), Q::fromDouble(0.5 * (X[1].lo + X[1].hi)), Q::fromDouble(0.5 * (X[2].lo + X[2].hi)));
      try { return tbPointInSolid(*parts[(size_t)other].T, pt, opt); }
      catch (const BoolError& er) { if (er.stage == "internal") throw; last = er.what(); }
    }
    throw refuse("an edge that does not cross the other solid: inside it or outside is not decided: " + last);
  }
};

// The point p and the line through it along d: 1 inside the solid, 0 outside. Throws where this line does not decide.
inline int pointAlong(const TbSolid& T, const V3& p, const V3& d, const double lo[3], const double hi[3], const SsiOptions& opt, int salt) {
  TbTick tick("pointAlong"); TbStage stage; stage("pointAlong: start");
  Mix M; M.opt = opt; M.add(T); M.cropFirst = tbShortcuts();
  int ax = 0; for (int k = 1; k < 3; ++k) if (std::fabs(d[k].toDouble()) < std::fabs(d[ax].toDouble())) ax = k;
  V3 axis(Q(0), Q(0), Q(0)); axis[ax] = Q(1);
  const V3 n1 = cross(d, axis), n2 = cross(d, n1);
  const V3 mid(Q::fromDouble(0.5 * (lo[0] + hi[0])), Q::fromDouble(0.5 * (lo[1] + hi[1])), Q::fromDouble(0.5 * (lo[2] + hi[2])));
  const double diag = std::sqrt((hi[0] - lo[0]) * (hi[0] - lo[0]) + (hi[1] - lo[1]) * (hi[1] - lo[1]) + (hi[2] - lo[2]) * (hi[2] - lo[2]));
  // (every point of the solid's box is within diag / 2 of its middle; the two rectangles reach further than that from
  // the point of their plane nearest to the middle: the line's part in the box lies in both)
  const int i1 = M.addSurface({tbPlane(n1, dot(n1, p), mid, 0.75 * diag + 1e-300, 5 + salt)}), i2 = M.addSurface({tbPlane(n2, dot(n2, p), mid, 0.75 * diag + 1e-300, 23 + 3 * salt)});
  M.start();
  TbSolid& W = M.W; std::set<int> withFace; for (const TbFace& F : W.faces) withFace.insert(F.surf);
  stage("pointAlong: hits");
  // ---- the points of the line on the surfaces
  std::map<int, std::vector<int>> hits;
  for (int t : withFace) for (int pt = 0; pt < (int)W.surfaces[(size_t)t].size(); ++pt) {
    // (the line and the box of the patch: exact)
    const auto& b = M.box[(size_t)t][(size_t)pt]; bool any = false, miss = false; Q tLo, tHi;
    for (int k = 0; k < 3 && !miss; ++k) {
      const Q a = Q::fromDouble(b[(size_t)k]) - p[k], c = Q::fromDouble(b[(size_t)k + 3]) - p[k];
      if (d[k].sign() == 0) { if (a.sign() > 0 || c.sign() < 0) miss = true; continue; }
      Q x = a / d[k], y = c / d[k]; if (y < x) std::swap(x, y);
      if (!any) { tLo = x; tHi = y; any = true; } else { if (tLo < x) tLo = x; if (y < tHi) tHi = y; }
      if (tHi < tLo) miss = true;
    }
    if (miss) continue;
    std::vector<TriplePoint> tp;
    // (The two planes of the line are rectangles as large as the whole solid, and the search halves them beside a
    //  patch that is small next to them - measured on a real part: 220,000 to 340,000 boxes and 1.5 to 2.9 s for the
    //  one point of a line on a quarter of a cylinder, and for a third of the lines the budget ran out. First what
    //  needs no search: the line misses the hull of the patch (twoPlanesMissPatch: exact) - no point. Then the search
    //  with the planes cut down to the box of the patch (triplePointsIn: the same points, all of them, each proved as
    //  always - the same proof on a part of each plane that holds every common point). Where that gives up: the
    //  search as it was. tbShortcuts() off: only the search as it was.)
    const BezierPatch &bt = W.surfaces[(size_t)t][(size_t)pt], &b1 = W.surfaces[(size_t)i1][0], &b2 = W.surfaces[(size_t)i2][0]; bool have = false;
    try {
      if (tbShortcuts()) {
        if (flatParallelogram(b1) && flatParallelogram(b2) && twoPlanesMissPatch(b1, b2, bt)) continue;
        try { tp = triplePointsIn(bt, b1, b2, opt); have = true; } catch (const BoolError&) { throw; } catch (const std::runtime_error&) {}
      }
      if (!have) tp = triplePoints(bt, b1, b2, opt);
    }
    catch (const BoolError&) { throw; } catch (const std::runtime_error& er) { throw wrapErr(er, "the points of a line on a surface"); }
    for (const TriplePoint& x : tp) { TbVertex V; V.s[0] = t; V.s[1] = i1; V.s[2] = i2; V.p[0] = pt; V.p[1] = V.p[2] = 0; V.pt = x; V.det = vertexDet(*M.C, V); hits[t].push_back(M.newVertex(V, true)); }
  }
  if (hits.empty()) return 0;
  stage("pointAlong: cutBy");
  // ---- the curve of the first plane on each of those surfaces, cut at the edges of the faces there
  for (const auto& kv : hits) for (int e = 0; e < (int)W.edges.size(); ++e) if (W.edges[(size_t)e].si == kv.first || W.edges[(size_t)e].sj == kv.first) M.cutBy(e, i1);
  stage("pointAlong: retraceAll"); M.retraceAll();
  stage("pointAlong: faces"); int plus = 0, minus = 0;
  for (const auto& kv : hits) {
    const int t = kv.first; TbTick tickPair("pointAlong: makePair"); if (!M.makePair(t, i1)) throw BoolError("internal", "trimmed B-rep: a point of a line on a surface that the line's plane does not meet");
    const XCurve cv = M.curveOf(t, i1);
    std::set<int> near_; for (int v : kv.second) { const auto a = cv.arrive.find(v), l = cv.leave.find(v); if (a == cv.arrive.end() || l == cv.leave.end()) throw refuse("a point of a line on a surface lies on no piece of the curve of the line's plane there (the curve runs along a seam)"); near_.insert(a->second); near_.insert(l->second); }
    std::vector<char> inFace(kv.second.size(), 0);
    for (int f = 0; f < (int)W.faces.size(); ++f) {
      if (W.faces[(size_t)f].surf != t) continue;
      FaceStatus S; S.f = f; S.role = 0; M.seed(cv, S); M.settle(cv, S, [&](int c) { return near_.count(c) != 0; });
      for (size_t h = 0; h < kv.second.size(); ++h) {
        const int a = S.st[(size_t)cv.arrive.at(kv.second[h])], l = S.st[(size_t)cv.leave.at(kv.second[h])];
        if (a < 0 || l < 0 || a != l) throw BoolError("internal", "trimmed B-rep: the two pieces of a curve at a point of the line do not agree");
        if (a == 1) { if (inFace[h]) throw refuse("a point of a line in two faces of one surface (the faces overlap)"); inFace[h] = 1; }
      }
    }
    for (size_t h = 0; h < kv.second.size(); ++h) {
      if (!inFace[h]) continue;
      const TbVertex& V = W.vertices[(size_t)kv.second[h]]; Z X[3];
      if (!boxInSpace(M.C->I(t, V.p[0]).f, zOf(V.pt.x[0]), zOf(V.pt.x[1]), X)) throw refuse("a point of a line on a surface: its place is not enclosed");
      Z g{0, 0}; for (int k = 0; k < 3; ++k) g = g + zOf(d[k]) * (X[k] - zOf(p[k]));
      const int s = sgn(g); if (s == 2) throw NearBoundary("a point and a solid: the point lies on the boundary of the solid, or closer to it than can be told apart");
      ++(s > 0 ? plus : minus);
    }
  }
  if ((plus - minus) % 2 != 0) throw refuse("a point and a solid: the two halves of a line through the point cross the boundary a different number of times modulo two (the line touches the boundary, or the boundary is not closed)");
  return plus % 2;
}
// A box (in doubles) that holds every face of a solid: its vertices, and the control points of its surfaces with a
// face that are not one flat patch. (A face in a plane is bounded by its edges: an edge with another plane is a
// segment between two vertices, an edge with a curved surface lies in the hull of that surface's control points; a
// face on a curved surface lies in that hull.) false: nothing to measure by.
// For the size of a new patch of a plane (tbMergePlanes, here; commonSurfaces, tb_flush.hpp): the patch is to hold
// the faces in the plane, and the box of the whole solid does. Until 2026-12-11 it was put round the patches the plane
// had - each of them made 2 to 7 times as large as what it was put round (tbPlane) -, so that the planes of a solid
// grew about ten times with every time it was built again: the planes of a solid 0.01 across were 0.2 to 0.4 across
// as read and 1.7 to 2.8 across after one rebuilding (measured: 00000504, solids 0 and 6), and the result of a
// Boolean is an operand of the next. The search for the common points of three patches is slower the larger they
// are (the same solid: 0.1 to 0.3 s a vertex as read, 1 to 3.4 s after the rebuilding). The size of a patch decides
// nothing: every curve and point is proved anew on the new patch (tbBuild), which refuses what it cannot prove.
// GEONEL_TB_OLDPLANES in the environment: the patches as before (to compare).
inline bool tbFacesBox(const TbSolid& T, double lo[3], double hi[3]) {
  if (std::getenv("GEONEL_TB_OLDPLANES")) return false;
  Ctx C(T); std::vector<char> face(T.surfaces.size(), 0); for (const TbFace& F : T.faces) face[(size_t)F.surf] = 1;
  bool any = false;
  for (const TbVertex& V : T.vertices) { const std::array<double, 3> X = pointOf(C, V); for (int k = 0; k < 3; ++k) { if (!std::isfinite(X[(size_t)k])) return false; lo[k] = std::min(lo[k], X[(size_t)k]); hi[k] = std::max(hi[k], X[(size_t)k]); } any = true; }
  for (size_t s = 0; s < T.surfaces.size(); ++s) { if (!face[s]) continue; const std::vector<BezierPatch>& S = T.surfaces[s];
    if (S.size() == 1 && nbool_detail::flatPatch(S[0]).flat) continue;
    for (const BezierPatch& bp : S) for (const H4& c : bp.h) { if (c[3].sign() <= 0) return false; const double w = c[3].toDouble(); for (int k = 0; k < 3; ++k) { const double x = c[(size_t)k].toDouble() / w; if (!std::isfinite(x)) return false; lo[k] = std::min(lo[k], x); hi[k] = std::max(hi[k], x); } any = true; } }
  return any;
}
}  // namespace tbb_detail

// Is the point inside the solid? 1: inside, 0: outside. Throws BoolError("unsupported") where that is not proved: the
// point is on the boundary or too near to it, or no line through it (of a few) meets the boundary in a way that can be
// proved (it passes through an edge, a seam of a surface, touches a face).
inline int tbPointInSolid(const TbSolid& T, const V3& p, const SsiOptions& opt) {
  TbTick tick("pointInSolid");
  using namespace tbb_detail;
  if (T.faces.empty()) return 0;
  double lo[3], hi[3];
  { Ctx C0(T); if (!solidBox(C0, lo, hi)) throw refuse("a point and a solid: no box that holds the solid"); }
  for (int k = 0; k < 3; ++k) if (p[k] < Q::fromDouble(lo[k]) || Q::fromDouble(hi[k]) < p[k]) return 0;
  static const long long dirs[6][3] = {{97, 31, 13}, {-23, 89, 41}, {37, -19, 101}, {-61, -43, 29}, {17, 71, -83}, {53, -67, -47}};
  std::string last;
  for (int k = 0; k < 6; ++k) {
    const V3 d = V3(Q(dirs[k][0]), Q(dirs[k][1]), Q(dirs[k][2]));
    try { return pointAlong(T, p, d, lo, hi, opt, k); }
    catch (const NearBoundary&) { throw; }
    catch (const BoolError& e) { if (e.stage == "internal") throw; last = e.what(); }
    catch (const std::runtime_error& e) { last = e.what(); }
  }
  throw tbb_detail::refuse("a point and a solid: inside or outside is not decided along any of six lines through the point; the last: " + last);
}

// The box [lo, hi] as a B-rep of trimmed faces: six planes (each one flat patch, of its own size), twelve edges, eight vertices.
inline TbSolid tbBox(const V3& lo, const V3& hi, const SsiOptions& opt = SsiOptions()) {
  for (int k = 0; k < 3; ++k) if (!(lo[k] < hi[k])) throw BoolError("input", "trimmed B-rep: a box without an inside");
  TbSpec sp; const V3 ax[3] = {V3(Q(1), Q(0), Q(0)), V3(Q(0), Q(1), Q(0)), V3(Q(0), Q(0), Q(1))};
  // (the rectangles of the six planes: round a point a little off the middle of the box, by parts of its size that are
  // not round, so that their sides lie where no side of a patch of another solid is likely to lie)
  const V3 mid = lo + V3((hi[0] - lo[0]) * Q(BigInt(263), BigInt(512)), (hi[1] - lo[1]) * Q(BigInt(249), BigInt(512)), (hi[2] - lo[2]) * Q(BigInt(267), BigInt(512)));
  double l[3], h[3]; for (int k = 0; k < 3; ++k) { l[k] = lo[k].toDouble(); h[k] = hi[k].toDouble(); }
  const double reach = (h[0] - l[0]) + (h[1] - l[1]) + (h[2] - l[2]);
  sp.tol = 1e-9 * reach;
  for (int k = 0; k < 3; ++k) for (int up = 0; up < 2; ++up) { sp.surfaces.push_back({tbPlane(ax[k], up ? hi[k] : lo[k], mid, reach, 11 + 2 * k + up)}); sp.faces.push_back({2 * k + up, up ? 1 : -1}); }
  for (int v = 0; v < 8; ++v) sp.verts.push_back({(v & 1) ? h[0] : l[0], (v & 2) ? h[1] : l[1], (v & 4) ? h[2] : l[2]});
  for (int A = 0; A < 3; ++A) for (int B = A + 1; B < 3; ++B) for (int ha = 0; ha < 2; ++ha) for (int hb = 0; hb < 2; ++hb) {
    const int Cc = 3 - A - B; TbSpecEdge e; e.f0 = 2 * A + ha; e.f1 = 2 * B + hb; e.side0 = hb ? -1 : 1; e.side1 = ha ? -1 : 1;
    e.v0 = (ha << A) | (hb << B); e.v1 = e.v0 | (1 << Cc);
    for (int i = 0; i <= 4; ++i) { std::array<double, 3> x; for (size_t k = 0; k < 3; ++k) x[k] = sp.verts[(size_t)e.v0][k] + (sp.verts[(size_t)e.v1][k] - sp.verts[(size_t)e.v0][k]) * i / 4.0; e.guide.push_back(x); }
    sp.edges.push_back(e);
  }
  return tbBuild(sp, opt);
}

// A op B. Throws BoolError("unsupported") with the reason where the result cannot be proved (see the head of this
// file); a solid without faces is the empty set.
// A solid in which the faces that lie in one plane and look the same way are one face on one flat patch (a face is a
// surface, a sign and its edges, in as many parts as it likes: tb.hpp). A solid read from a file has a patch of its
// own for every face, so that two faces in one plane are two surfaces - and an edge of another solid that crosses
// the plane where the two patches overlap meets two surfaces in one point, which nothing here can tell apart.
// The solid is built again from its own edges (tbBuild: every curve and point proved anew on the new patch).
// Returns false, and leaves `out` alone, where there is nothing to put together. Throws what tbBuild throws.
inline bool tbMergePlanes(const TbSolid& T, TbSolid& out, const SsiOptions& opt = SsiOptions()) {
  using namespace tb_detail;
  const int nS = (int)T.surfaces.size(), nF = (int)T.faces.size();
  std::vector<FlatPatch> fl((size_t)nS); std::vector<int> faceOn((size_t)nS, -1), many((size_t)nS, 0);
  for (int f = 0; f < nF; ++f) { const int s = T.faces[(size_t)f].surf; if (faceOn[(size_t)s] >= 0) many[(size_t)s] = 1; faceOn[(size_t)s] = f; }
  for (int s = 0; s < nS; ++s) if (T.surfaces[(size_t)s].size() == 1 && faceOn[(size_t)s] >= 0 && !many[(size_t)s]) fl[(size_t)s] = flatPatch(T.surfaces[(size_t)s][0]);
  // lead[s]: the first surface in the same plane whose face looks the same way; turn[s]: -1 where the patch of s is the other way up
  std::vector<int> lead((size_t)nS), turn((size_t)nS, 1); bool any = false;
  for (int s = 0; s < nS; ++s) { lead[(size_t)s] = s; if (!fl[(size_t)s].flat) continue;
    for (int l = 0; l < s; ++l) { if (!fl[(size_t)l].flat || lead[(size_t)l] != l) continue;
      const FlatPatch &a = fl[(size_t)l], &b = fl[(size_t)s];
      if (!isZero(cross(a.n, b.n)) || !(dot(a.n, fromH(T.surfaces[(size_t)s][0].h[0])) == a.d)) continue;
      const int t = a.orient * b.orient * dot(a.n, b.n).sign();
      if (T.faces[(size_t)faceOn[(size_t)l]].sign != t * T.faces[(size_t)faceOn[(size_t)s]].sign) continue;  // (back to back: two faces, as they are)
      lead[(size_t)s] = l; turn[(size_t)s] = t; any = true; break; } }
  if (!any) return false;
  Ctx C(T); TbSpec sp; std::vector<int> newS((size_t)nS, -1), newF((size_t)nF, -1);
  double lo[3] = {1e300, 1e300, 1e300}, hi[3] = {-1e300, -1e300, -1e300};
  for (const auto& S : T.surfaces) for (const BezierPatch& bp : S) for (const H4& c : bp.h) { const double w = c[3].toDouble(); for (int k = 0; k < 3; ++k) { lo[k] = std::min(lo[k], c[(size_t)k].toDouble() / w); hi[k] = std::max(hi[k], c[(size_t)k].toDouble() / w); } }
  double fbLo[3] = {1e300, 1e300, 1e300}, fbHi[3] = {-1e300, -1e300, -1e300}; const bool facesBox = tbb_detail::tbFacesBox(T, fbLo, fbHi);
  for (int s = 0; s < nS; ++s) { if (lead[(size_t)s] != s) continue;
    newS[(size_t)s] = (int)sp.surfaces.size(); bool led = false; for (int m = s + 1; m < nS; ++m) if (lead[(size_t)m] == s) led = true;
    if (!led) { sp.surfaces.push_back(T.surfaces[(size_t)s]); continue; }
    // the new patch: round the corners of all the patches it stands for
    // (the box of the faces of the solid - tbFacesBox, and why; where it gives none: round the patches the plane had)
    double a[3] = {1e300, 1e300, 1e300}, b[3] = {-1e300, -1e300, -1e300};
    if (facesBox) for (int k = 0; k < 3; ++k) { a[k] = fbLo[k]; b[k] = fbHi[k]; }
    else for (int m = s; m < nS; ++m) if (lead[(size_t)m] == s) for (const H4& c : T.surfaces[(size_t)m][0].h) { const double w = c[3].toDouble(); for (int k = 0; k < 3; ++k) { a[k] = std::min(a[k], c[(size_t)k].toDouble() / w); b[k] = std::max(b[k], c[(size_t)k].toDouble() / w); } }
    const double reach = 0.5 * std::sqrt((b[0] - a[0]) * (b[0] - a[0]) + (b[1] - a[1]) * (b[1] - a[1]) + (b[2] - a[2]) * (b[2] - a[2]));
    const FlatPatch& f = fl[(size_t)s];
    sp.surfaces.push_back({tbPlane(f.n * Q(f.orient), f.d * Q(f.orient), V3(Q::fromDouble(0.5 * (a[0] + b[0])), Q::fromDouble(0.5 * (a[1] + b[1])), Q::fromDouble(0.5 * (a[2] + b[2]))), reach, 17 + 3 * s)});
  }
  for (int s = 0; s < nS; ++s) newS[(size_t)s] = newS[(size_t)lead[(size_t)s]];
  for (int f = 0; f < nF; ++f) { const int s = T.faces[(size_t)f].surf; if (lead[(size_t)s] != s) continue; newF[(size_t)f] = (int)sp.faces.size(); sp.faces.push_back({newS[(size_t)s], T.faces[(size_t)f].sign}); }
  for (int f = 0; f < nF; ++f) { const int s = T.faces[(size_t)f].surf; if (lead[(size_t)s] != s) newF[(size_t)f] = newF[(size_t)faceOn[(size_t)lead[(size_t)s]]]; }
  std::vector<int> newV(T.vertices.size(), -1);
  auto vert = [&](int v) { if (v < 0) return -1; if (newV[(size_t)v] < 0) { newV[(size_t)v] = (int)sp.verts.size(); sp.verts.push_back(pointOf(C, T.vertices[(size_t)v])); } return newV[(size_t)v]; };
  std::vector<std::vector<std::pair<int, int>>> usedBy(T.edges.size());  // (face, side)
  for (int f = 0; f < nF; ++f) for (const TbUse& u : T.faces[(size_t)f].uses) usedBy[(size_t)u.edge].push_back({f, u.side});
  for (size_t e = 0; e < T.edges.size(); ++e) {
    const TbEdge& E = T.edges[e];
    if (tbTwin(T, (int)e) >= 0) {  // one half of a tangent edge: one face, and the auxiliary surface (never put together with another: it has no face)
      if (usedBy[e].size() != 1) throw BoolError("internal", "trimmed B-rep: one half of a tangent edge that is not of one face");
      TbSpecEdge se; const int fa = usedBy[e][0].first; se.f0 = newF[(size_t)fa]; se.side0 = usedBy[e][0].second; se.aux = newS[(size_t)otherSurface(E, T.faces[(size_t)fa].surf)]; se.twin = tbTwin(T, (int)e);
      for (const EdgePt& p : edgePts(C, E)) se.guide.push_back(p.X);
      se.v0 = vert(E.v0); se.v1 = vert(E.v1); sp.edges.push_back(se); continue;
    }
    if (usedBy[e].size() != 2) throw BoolError("internal", "trimmed B-rep: an edge that is not of two faces");
    TbSpecEdge se; const int fa = usedBy[e][0].first, fb = usedBy[e][1].first;
    // (the side of a face along an edge is told against the normal of the other surface: of the new patch, where that was put in place of another)
    se.f0 = newF[(size_t)fa]; se.side0 = usedBy[e][0].second * turn[(size_t)T.faces[(size_t)fb].surf];
    se.f1 = newF[(size_t)fb]; se.side1 = usedBy[e][1].second * turn[(size_t)T.faces[(size_t)fa].surf];
    for (const EdgePt& p : edgePts(C, E)) se.guide.push_back(p.X);
    se.v0 = vert(E.v0); se.v1 = vert(E.v1); sp.edges.push_back(se);
  }
  sp.tol = 1e-7 * std::sqrt((hi[0] - lo[0]) * (hi[0] - lo[0]) + (hi[1] - lo[1]) * (hi[1] - lo[1]) + (hi[2] - lo[2]) * (hi[2] - lo[2]));
  if (!T.twin.empty() || !T.touch.empty()) {
    // The books of tangent edges go on to the solid that is built again. What was proved about them where the solid was
    // made (tb_tangent.hpp) stays true: a patch is replaced by another patch of the SAME plane, so the surfaces, their
    // curves and their common points are the same sets; tbBuild finds every vertex again as the one common point of
    // its three surfaces at its place, and every edge as the branch between its two vertices along its own points.
    sp.same.resize(sp.verts.size()); for (size_t v = 0; v < sp.same.size(); ++v) sp.same[v] = (int)v;
    sp.triples.assign(sp.verts.size(), std::array<int, 3>{{-1, -1, -1}});
    for (size_t v = 0; v < T.vertices.size(); ++v) { if (newV[v] < 0) continue; const TbVertex& V = T.vertices[v];
      sp.triples[(size_t)newV[v]] = {{newS[(size_t)V.s[0]], newS[(size_t)V.s[1]], newS[(size_t)V.s[2]]}};
      const int w = tbSame(T, (int)v); if (w != (int)v && newV[(size_t)w] >= 0) sp.same[(size_t)newV[v]] = newV[(size_t)w]; }
    for (const auto& kv : T.touch) {
      const int a = kv.first.first, b = kv.first.second; TbTouch tc = kv.second; tc.aux = newS[(size_t)tc.aux]; tc.nn *= turn[(size_t)a] * turn[(size_t)b];
      const std::pair<int, int> key{std::min(newS[(size_t)a], newS[(size_t)b]), std::max(newS[(size_t)a], newS[(size_t)b])};
      const auto it = sp.touch.find(key);
      if (it != sp.touch.end() && (it->second.aux != tc.aux || it->second.nn != tc.nn || it->second.only != tc.only)) return false;  // (two tangent edges of one plane and one surface, each with an auxiliary surface of its own: the solid stays as it is)
      sp.touch[key] = tc;
    }
  }
  { const TbManyRegions many; out = tbBuild(sp, opt); }  // (the faces of one plane are ONE face here, in as many parts as they are: tbRingOne is not asked)
  return true;
}

// ---- Two solids without a common point, proved (2026-12-21, work-apart39; docs/DESIGN.md, "離れた 2 立体の証明").
// Asked only after the Boolean was refused (tbBoolean): what was solved before is solved by the same way.
//  1. Every face of A and every face of B have no common point: the covers of the two faces (tb.hpp, faceCover - closed
//     rectangles of the patches whose union holds every point of the face, each with a box in space rounded outwards)
//     are apart rectangle by rectangle (coversApart: boxes that do not meet, after quartering). So the boundaries of
//     the two solids have no common point. Nothing is taken from a distance that is small: two boxes that meet are
//     quartered or the answer is "not told".
//  2. The edges of a solid that hang together through vertices (and the two halves of a tangent edge) are one
//     connected set; with the faces without an edge (a whole ball or torus: each connected) every connected part of
//     the boundary holds one of these sets - a part of a face that is not its whole surface has a border, which is
//     made of edges. Of every such set one point (a node of an arc: its box holds exactly one point of the curve; the
//     point (1/2, 1/2) of a patch of a face without edges) is proved OUTSIDE the other solid: its box X in space
//     misses every face of the other solid (boxOffCover), so X - connected - lies on one side of that boundary, and
//     the middle of X, a rational point, is asked (tbPointInSolid, exact). Before that, without a point: X is apart
//     from the box of all the covers of the other solid, which holds that bounded solid; or X drawn out along an axis
//     to beyond that box misses every face of the other solid - a connected set with points outside it.
// From 1 the connected set of 2 misses the other boundary, so all of it is outside the other solid, and with it its
// part of the boundary. Then A and B have no common point: a connected part K of the closed set A n B would have a
// point on its border; that point is a point of the boundary of A inside B or of the boundary of B inside A (not both,
// by 1) - a part of a boundary with a point in the other solid, against 2.
// One set INSIDE the other solid (nested solids, a solid in a hollow of the other that is filled): false - not apart.
// false: nothing is told (the refusal stands).
inline bool& tbApartProof() { static bool on = !std::getenv("GEONEL_TB_NOSOLIDSAPART"); return on; }
inline long long* tbApartAsked() { static long long n[4] = {0, 0, 0, 0}; return n; }  // (for the tests and the measurements: asked, proved apart, a set of edges proved inside the other solid, results given)
namespace tbb_detail {
// (every connected set of the edges of S, and every face of S without an edge: one point proved outside O. 0: all outside; 1: one is inside; -1: not told)
inline int partsOutside(const TbSolid& S, Ctx& CS, const TbSolid& O, Ctx& CO, std::vector<FaceCover>& covO, const Z hullO[3], const SsiOptions& opt, std::string& why, int& points) {
  const size_t nE = S.edges.size(); std::vector<int> up(nE); for (size_t k = 0; k < nE; ++k) up[k] = (int)k;
  auto find = [&](int x) { while (up[(size_t)x] != x) { up[(size_t)x] = up[(size_t)up[(size_t)x]]; x = up[(size_t)x]; } return x; };
  { std::map<int, int> at;
    for (int e = 0; e < (int)nE; ++e) { const TbEdge& E = S.edges[(size_t)e];
      if (!E.closed) for (int v : {E.v0, E.v1}) { if (v < 0) continue; const int c = tbSame(S, v); const auto it = at.find(c); if (it == at.end()) at[c] = e; else up[(size_t)find(e)] = find(it->second); }
      const int t = tbTwin(S, e); if (t >= 0 && t < (int)nE) up[(size_t)find(e)] = find(t); } }
  // (a box that holds a point of the boundary of S: outside O - 0 -, inside - 1 -, or not told - -1)
  auto ask = [&](const Z X[3]) -> int {
    for (int k = 0; k < 3; ++k) if (!(std::isfinite(X[k].lo) && std::isfinite(X[k].hi))) return -1;
    if (zBoxApart(X, hullO)) return 0;
    // (a way out: the box drawn out along an axis to beyond the box of the other solid's boundary misses every face
    //  of it - connected, with a point outside that bounded solid: all of it is outside. No point is asked then.)
    for (int k = 0; k < 3; ++k) for (int up_ = 0; up_ < 2; ++up_) { Z R[3] = {X[0], X[1], X[2]}; if (up_) R[k].hi = std::numeric_limits<double>::infinity(); else R[k].lo = -std::numeric_limits<double>::infinity();
      bool off = true; for (FaceCover& c : covO) if (!boxOffCover(CO, c, R, 300)) { off = false; break; }
      if (off) return 0; }
    for (FaceCover& c : covO) if (!boxOffCover(CO, c, X)) { why = "a point of an edge is closer to a face of the other solid than can be told apart"; return -1; }
    const V3 q(Q::fromDouble(0.5 * (X[0].lo + X[0].hi)), Q::fromDouble(0.5 * (X[1].lo + X[1].hi)), Q::fromDouble(0.5 * (X[2].lo + X[2].hi)));
    if (points <= 0) { why = "the points that may be asked of the other solid ran out"; return -1; }
    --points;
    try { return tbPointInSolid(O, q, opt); }
    catch (const BoolError& er) { if (er.stage == "internal") throw; why = er.what(); } catch (const std::runtime_error& er) { why = er.what(); }
    return -1; };
  std::map<int, std::vector<int>> sets; for (int e = 0; e < (int)nE; ++e) sets[find(e)].push_back(e);
  for (const auto& kv : sets) { int w = -1, tried = 0;
    for (int e : kv.second) { const TbEdge& E = S.edges[(size_t)e]; if (E.steps.empty()) continue; const TbPair& pr = CS.pair(E.si, E.sj);
      for (size_t k = 0; k < E.steps.size() && w < 0 && tried < 12; k += 1 + E.steps.size() / 3) { const TbStep& st = E.steps[k]; ++tried;
        const SsiNode& nd = pr.I.pairs[(size_t)st.a][(size_t)st.b].nodes[(size_t)st.n0]; Z X[3];
        if (!boxInSpace(CS.I(E.si, pr.pa[(size_t)st.a]).f, zOf(nd.x[0]), zOf(nd.x[1]), X)) continue;
        w = ask(X); }
      if (w >= 0 || tried >= 12) break; }
    if (w < 0) { why = "a connected set of edges: inside the other solid or outside is not told: " + why; return -1; }
    if (w == 1) { why = "edges of one solid lie inside the other"; return 1; } }
  for (const TbFace& F : S.faces) { if (!F.uses.empty()) continue; int w = -1;
    static const double at[3][2] = {{0.5, 0.5}, {0.375, 0.625}, {0.75, 0.25}};
    for (int k = 0; k < 3 && w < 0; ++k) { Z X[3]; if (!boxInSpace(CS.I(F.surf, 0).f, thin(at[k][0]), thin(at[k][1]), X)) continue; w = ask(X); }
    if (w < 0) { why = "a face without edges: inside the other solid or outside is not told: " + why; return -1; }
    if (w == 1) { why = "a face without edges of one solid lies inside the other"; return 1; } }
  return 0;
}
}  // namespace tbb_detail
// The limits of one question - counts, never a clock, so that the answer is the same on every machine. A limit that
// is reached makes the answer "not proved" (the refusal of the Boolean stands); it is never a reason for "apart".
// cells: boxes made while two covers are held together, for all pairs of faces (each of the two looks has this many);
// lines: lines across a patch (coverByLine; only the quick way, FaceCover::quickLines), for all covers; points: points asked of the other solid (tbPointInSolid).
struct TbApartBudget { int cells = 8000, lines = 400, points = 6; };
inline TbApartBudget& tbApartBudget() { static TbApartBudget b; return b; }
// (what the last question used: for the measurements and the tests)
struct TbApartUsed { long long cells = 0, cells2 = 0, lines = 0, points = 0, pairsWithLines = 0, covers = 0; };
inline TbApartUsed& tbApartUsed() { static TbApartUsed u; return u; }
inline bool tbSolidsApart(const TbSolid& A, const TbSolid& B, const SsiOptions& opt = SsiOptions(), std::string* whyNot = nullptr) {
  using namespace tbb_detail; TbTick tick("solidsApart"); ++tbApartAsked()[0];
  auto no = [&](const std::string& w) { if (whyNot) *whyNot = w; if (std::getenv("GEONEL_TBDBG")) std::fprintf(stderr, "dbg: two solids apart? not told: %s%c", w.c_str(), 10); return false; };
  if (A.faces.empty() || B.faces.empty()) return no("a solid without faces");
  const TbSolid* T[2] = {&A, &B}; Ctx CA(A), CB(B); CA.opt = opt; CB.opt = opt; Ctx* C[2] = {&CA, &CB};
  TbApartBudget& bud = tbApartBudget(); TbApartUsed& used = tbApartUsed(); used = TbApartUsed();
  // The cover of a face is made when the face is first asked for (the tubes round the edges of a large solid take
  // seconds, and a question that ends in "not proved" at an early pair of faces need not pay for the rest).
  std::vector<FaceCover> cov[2]; std::vector<char> made[2]; TubeCache tubes[2]; Z hull[2][3]; bool lined = false; int lines = bud.lines; std::string bad;
  for (int i = 0; i < 2; ++i) { cov[i].resize(T[i]->faces.size()); made[i].assign(T[i]->faces.size(), 0); }
  auto get = [&](int i, size_t f) -> FaceCover* { FaceCover& c = cov[i][f];
    if (!made[i][f]) { TbTick tk("solidsApart.covers"); made[i][f] = 1; ++used.covers;
      try { c = faceCover(*C[i], T[i]->faces[f], 32, tubes[i], opt); } catch (const BoolError& er) { if (er.stage == "internal") throw; c = FaceCover(); } catch (const std::runtime_error&) { c = FaceCover(); }
      c.hopeful = !lined; c.askLines = lined; c.quickLines = true; c.lines = bud.lines; c.pool = &lines; c.skipped = 0; }
    if (!c.ok) { bad = "no cover of the face " + std::to_string(f) + " of the " + (i ? "second" : "first") + " solid"; return nullptr; }
    return &c; };
  // The order in which the pairs of faces are asked (it decides nothing: every pair is asked before "apart" is said):
  // first the pairs whose boxes of a few points of their edges - plain boxes, a guess of where the face is - meet, the
  // pairs at which a question about two solids that touch ends; then all the others.
  struct Guess { bool have = false; Z X[3]; }; std::vector<Guess> guess[2];
  for (int i = 0; i < 2; ++i) { guess[i].resize(T[i]->faces.size());
    for (size_t f = 0; f < T[i]->faces.size(); ++f) { Guess& g = guess[i][f]; const TbFace& F = T[i]->faces[f]; bool all = !F.uses.empty();
      for (int k = 0; k < 3; ++k) g.X[k] = Z{std::numeric_limits<double>::infinity(), -std::numeric_limits<double>::infinity()};
      for (const TbUse& u : F.uses) { const TbEdge& E = T[i]->edges[(size_t)u.edge]; if (E.steps.empty()) { all = false; break; } const TbPair& pr = C[i]->pair(E.si, E.sj);
        for (const TbStep& st : E.steps) for (int n : {st.n0, st.n1}) { const SsiNode& nd = pr.I.pairs[(size_t)st.a][(size_t)st.b].nodes[(size_t)n]; Z X[3];
          if (!boxInSpace(C[i]->I(E.si, pr.pa[(size_t)st.a]).f, zOf(nd.x[0]), zOf(nd.x[1]), X)) { all = false; break; }
          for (int k = 0; k < 3; ++k) { g.X[k].lo = std::min(g.X[k].lo, X[k].lo); g.X[k].hi = std::max(g.X[k].hi, X[k].hi); } }
        if (!all) break; }
      g.have = all; } }
  auto guessMeet = [&](size_t fa, size_t fb) { const Guess& a = guess[0][fa]; const Guess& b = guess[1][fb]; return !a.have || !b.have || !zBoxApart(a.X, b.X); };
  // The pairs of faces, twice, each time with one number of boxes for all of them (TbApartBudget: counts, no clock; a
  // number that runs out is "not proved").
  // First without a line: a free rectangle of which nothing is told by a side of its patch (the edges of a flat face
  // run round it in its large patch) is left out and counted. A pair that fails here fails with the lines too - what
  // is held together is near an edge or proved inside its face, and a line tells nothing of those -: not proved, and
  // no line was paid for. A pair where nothing was left out is proved by this look. Then the pairs where something
  // was left out, with the lines (coverByLine, as tbCheck's witness asks it: inside the face or outside; only the
  // quick way of a line), of which all the covers together may ask TbApartBudget::lines.
  std::vector<std::pair<size_t, size_t>> again;
  { TbTick tk("solidsApart.faces"); int cells = bud.cells;
    for (int round = 0; round < 2; ++round) for (size_t fa = 0; fa < cov[0].size(); ++fa) for (size_t fb = 0; fb < cov[1].size(); ++fb) { if (guessMeet(fa, fb) != (round == 0)) continue;
      FaceCover* a = get(0, fa); if (!a) return no(bad); FaceCover* b = get(1, fb); if (!b) return no(bad);
      if (zBoxApart(a->hull, b->hull)) continue;
      const long long sk = a->skipped + b->skipped; const bool ap = coversApartIn(CA, CB, *a, *b, cells); used.cells = bud.cells - cells;
      if (!ap) return no("the face " + std::to_string(fa) + " of the first solid and the face " + std::to_string(fb) + " of the second are not proved apart" + (cells < 0 ? " (the boxes ran out)" : ""));
      if (a->skipped + b->skipped != sk) again.push_back({fa, fb}); } }
  // (every cover is made by now: every pair was asked)
  for (int i = 0; i < 2; ++i) { for (int k = 0; k < 3; ++k) hull[i][k] = Z{std::numeric_limits<double>::infinity(), -std::numeric_limits<double>::infinity()};
    for (FaceCover& c : cov[i]) { for (int k = 0; k < 3; ++k) { hull[i][k].lo = std::min(hull[i][k].lo, c.hull[k].lo); hull[i][k].hi = std::max(hull[i][k].hi, c.hull[k].hi); } c.hopeful = false; c.askLines = true; } }
  lined = true;
  { TbTick tk("solidsApart.lines"); int cells = bud.cells; used.pairsWithLines = (long long)again.size();
    for (const auto& ab : again) { const bool ap = coversApartIn(CA, CB, cov[0][ab.first], cov[1][ab.second], cells); used.cells2 = bud.cells - cells; used.lines = bud.lines - lines;
      if (!ap) return no("the face " + std::to_string(ab.first) + " of the first solid and the face " + std::to_string(ab.second) + " of the second are not proved apart" + (cells < 0 ? " (the boxes ran out)" : lines <= 0 ? " (the lines ran out)" : " (with the lines)")); } }
  std::string why; TbTick tk("solidsApart.sides");
  int points = bud.points;
  for (int i = 0; i < 2; ++i) { const int w = partsOutside(*T[i], *C[i], *T[1 - i], *C[1 - i], cov[1 - i], hull[1 - i], opt, why, points); used.points = bud.points - points; used.lines = bud.lines - lines;
    if (w == 1) ++tbApartAsked()[2];
    if (w != 0) return no(why); }
  ++tbApartAsked()[1]; return true;
}
// (the union of two solids proved apart: the faces of both, as they are - what tbBooleanApart gives where nothing is cut)
inline TbSolid tbUnionOfApart(const TbSolid& A, const TbSolid& B, const SsiOptions& opt) {
  tbb_detail::Mix M; M.opt = opt; M.add(A); M.add(B); const TbSolid& W = M.W;
  TbSolid R; R.surfaces = W.surfaces; R.vertices = W.vertices; R.pairs = W.pairs; R.edges = W.edges; R.faces = W.faces;
  if (M.tangent) { R.twin = W.twin; R.same = W.same; R.touch = W.touch; }
  if (!W.corners.empty()) { R.corners = W.corners; R.same = W.same; }
  // (Each of the two solids is a solid that passed tbCheck in full, and no face of the one meets a face of the other
  //  - proved. The search for points where two edges of ONE face cross - the deep part of tbCheck, most of its time -
  //  would ask of every face what was asked of it in its own solid; the rest of the check is made of the whole.)
  if (tbRegionSplit()) tbSplitRegions(R, opt);
  tbCheck(R, opt, false); return R;
}

// The Boolean of two B-reps. op: Union, Intersection, Difference (A - B). The result may be empty (no faces).
// First the faces of each solid that lie in one plane are put together (tbMergePlanes); where that cannot be done,
// the solid is taken as it is.
inline TbSolid tbBooleanAsGiven(const TbSolid& A, const TbSolid& B, Op op, const SsiOptions& opt = SsiOptions());
inline TbSolid tbBooleanFlush(const TbSolid& A, const TbSolid& B, Op op, const SsiOptions& opt);  // (tb_flush.hpp)
inline bool tbLinesRefusal(const BoolError& e);  // (tb_flush.hpp)
inline TbSolid tbBooleanLines(const TbSolid& A, const TbSolid& B, Op op, const SsiOptions& opt, const BoolError& first);  // (tb_flush.hpp)
inline bool tbSameCurved(const TbSolid& A, const TbSolid& B);  // (tb_flush.hpp)
inline bool tbAuxShared(const TbSolid& A, const TbSolid& B);  // (tb_flush.hpp)
inline bool tbCutPoles(const TbSolid& T, TbSolid& out, const SsiOptions& opt);  // (tb_flush.hpp)
inline TbSolid tbBooleanWhole(const TbSolid& A, const TbSolid& B, Op op, const SsiOptions& opt);
// A pole of a patch of one solid (the apex of a cone, the pole of a cap of revolution) on a patch of the other: the
// curve of the two surfaces runs through the pole, where the parameters of the patch are no chart. First as it was -
// what was solved before is solved by the same way -, and only where that refusal is the answer, once more with the
// two solids built again on their surfaces without the poles (tbCutPoles): solids with no face at a pole are the
// same solids on smaller surfaces, and the curve then ends on the free rim round the pole, outside every face.
inline TbSolid tbBooleanPoles(const TbSolid& A, const TbSolid& B, Op op, const SsiOptions& opt) {
  try { return tbBooleanWhole(A, B, op, opt); }
  catch (const BoolError& e) {
    if (e.stage == "internal" || std::getenv("GEONEL_TB_NOPOLECUT") || std::string(e.what()).find("a pole of a patch (a side that is a single point") == std::string::npos) throw;
    TbStage stage; stage("without the poles");
    TbSolid A1, B1; const bool ca = tbCutPoles(A, A1, opt), cb = tbCutPoles(B, B1, opt); if (!ca && !cb) throw;
    try { return tbBooleanWhole(ca ? A1 : A, cb ? B1 : B, op, opt); }
    catch (const BoolError& e2) { if (e2.stage == "internal") throw; throw BoolError(e.stage, std::string(e.what()).substr(e.stage.size() + 2) + " / on the surfaces without their poles: " + e2.what()); }
  }
}
// (2026-12-19, work-equator36) A piece of the curve of the two solids along a side of a patch of one of them - the
// plane of a face in the plane of the circle in which the patches of a whole ball or torus meet - is refused by
// Mix::seamRuns (until this date it was left out, and such a ball was answered wrongly as not cut at all). Where that
// refusal is the answer, once more with the two solids built again on other patches of the same surfaces (tbSeamsAway,
// tb_flush.hpp: the line between two rows of patches moved, the surface proved to be the same set of points): the
// curve then runs inside patches. What was solved without that refusal is solved as it was. A line that is met again
// on the new patches is moved again, a few times. GEONEL_TB_NOSEAMAWAY in the environment: the refusal stands.
inline bool tbSeamsAway(const TbSolid& T, const std::vector<std::vector<H4>>& sides, TbSolid& out, const SsiOptions& opt, int round);  // (tb_flush.hpp)
inline bool tbSeamRefused(const BoolError& e) { return e.stage != "internal" && std::string(e.what()).find(tb_detail::tbSeamRefusal()) != std::string::npos; }
// (The parts of a face that an operation made faces of their own - tbSplitRegions - are taken as that one face again:
//  tbJoinRegions. What follows works as it did before 2026-12-19, and gives every part its own face at its end, tbFinish.)
// (2026-12-21, work-apart39) Where all of that ends in a refusal: are the two solids apart, proved (tbSolidsApart)? Then
// the union is the faces of both, the common part is empty and the difference is A as it was given. Not proved: the
// refusal stands, in its own words. GEONEL_TB_NOSOLIDSAPART in the environment (tbApartProof() = false): not asked.
inline TbSolid tbBooleanSeams(const TbSolid& A, const TbSolid& B, Op op, const SsiOptions& opt);
inline TbSolid tbBoolean(const TbSolid& Agiven, const TbSolid& Bgiven, Op op, const SsiOptions& opt = SsiOptions()) {
  if (Agiven.faces.empty()) return op == Op::Union ? Bgiven : TbSolid();
  if (Bgiven.faces.empty()) return op == Op::Intersection ? TbSolid() : Agiven;
  TbSolid joinedA, joinedB; const TbSolid& A = tbJoinRegions(Agiven, joinedA) ? joinedA : Agiven; const TbSolid& B = tbJoinRegions(Bgiven, joinedB) ? joinedB : Bgiven;
  try { return tbBooleanSeams(A, B, op, opt); }
  catch (const BoolError& e) {
    if (e.stage == "internal" || !tbApartProof()) throw;
    TbSolid R; bool have = false; TbStage stage; stage("two solids apart?");
    try { if (tbSolidsApart(A, B, opt)) { if (op == Op::Union) R = tbUnionOfApart(A, B, opt); else if (op == Op::Difference) R = Agiven; have = true; } }
    catch (const BoolError& e2) { if (e2.stage == "internal") throw; } catch (const std::runtime_error&) {}
    if (!have) throw;
    ++tbApartAsked()[3]; return R;
  }
}
inline TbSolid tbBooleanSeams(const TbSolid& A, const TbSolid& B, Op op, const SsiOptions& opt) {
  try { return tbBooleanPoles(A, B, op, opt); }
  catch (const BoolError& e) {
    if (!tbSeamRefused(e) || std::getenv("GEONEL_TB_NOSEAMAWAY")) throw;
    TbStage stage; stage("on other patches"); TbSolid A0 = A, B0 = B; std::string last = e.what();
    for (int round = 0; round < 4; ++round) {
      const std::vector<std::vector<H4>> sides = tb_detail::tbSeamRefused();
      TbSolid A1, B1; const bool ca = tbSeamsAway(A0, sides, A1, opt, round), cb = tbSeamsAway(B0, sides, B1, opt, round); if (!ca && !cb) throw;
      if (ca) A0 = A1; if (cb) B0 = B1; ++tb_detail::tbSeamStats().moved;
      try { return tbBooleanPoles(A0, B0, op, opt); }
      catch (const BoolError& e2) { if (e2.stage == "internal") throw; last = e2.what(); if (!tbSeamRefused(e2)) break; }
    }
    throw BoolError(e.stage, std::string(e.what()).substr(e.stage.size() + 2) + " / on other patches of the same surfaces: " + last);
  }
}
inline TbSolid tbBooleanWhole(const TbSolid& A, const TbSolid& B, Op op, const SsiOptions& opt) {
  TbSolid A1, B1; bool ma = false, mb = false; TbStage stage; stage("merge planes");
  try { ma = tbMergePlanes(A, A1, opt); } catch (const BoolError& e) { if (e.stage == "internal") throw; } catch (const std::runtime_error&) {}
  try { mb = tbMergePlanes(B, B1, opt); } catch (const BoolError& e) { if (e.stage == "internal") throw; } catch (const std::runtime_error&) {}
  stage("as given");
  // An edge of the result through a point where a side of a patch of one surface crosses a side of a patch of the other
  // (tb.hpp, faceLines): first with that refused, as it was - what was solved before is solved by the same way, to the
  // last digit - and only where that refusal is the answer, once more with the crossing taken.
  struct SeamCross { bool was; explicit SeamCross(bool r) : was(tb_detail::tbSeamCrossRefused()) { tb_detail::tbSeamCrossRefused() = r; } ~SeamCross() { tb_detail::tbSeamCrossRefused() = was; } };
  if (tb_detail::tbSeamCrossRefused()) return tbBooleanAsGiven(ma ? A1 : A, mb ? B1 : B, op, opt);
  try { SeamCross first(true); return tbBooleanAsGiven(ma ? A1 : A, mb ? B1 : B, op, opt); }
  catch (const BoolError& e) { if (e.stage == "internal" || std::string(e.what()).find("a seam of one surface crosses a seam of the other") == std::string::npos) throw; }
  stage("as given, with the crossings of two seams");
  return tbBooleanAsGiven(ma ? A1 : A, mb ? B1 : B, op, opt);
}

// A op B of the solids as they are given.
// Where the way of this file stops at a point of four surfaces - a plane of one solid through a vertex of the other,
// an edge through an edge - the way of tb_flush.hpp is tried: it knows the points of four or more PLANES exactly
// (rational points) and decides there by the corner as a whole. What it cannot prove it refuses, as this way does.
inline TbSolid tbBooleanApart(const TbSolid& A, const TbSolid& B, Op op, const SsiOptions& opt, bool* general);
inline TbSolid tbBooleanAsGiven(const TbSolid& A, const TbSolid& B, Op op, const SsiOptions& opt) {
  bool general = false;
  try { return tbBooleanApart(A, B, op, opt, &general); }
  catch (const BoolError& e) {
    const std::string w = e.what();
    // (three planes through one line: the way of tb_flush.hpp that takes such a line as a whole)
    if (general && !std::getenv("GEONEL_TB_NOCORNER") && tbLinesRefusal(e)) return tbBooleanLines(A, B, op, opt, e);
    if (e.stage == "internal" || !general || std::getenv("GEONEL_TB_NOCORNER")) throw;
    // (the auxiliary plane of a tangent edge of one solid is a plane of the other: whatever was refused, the way of
    //  tb_flush.hpp takes that plane as one surface and decides along the tangent edge by the sectors round it)
    if (w.find("four surfaces through one point") == std::string::npos && w.find("a vertex on a face of the other solid") == std::string::npos && w.find("passes through a vertex") == std::string::npos && !tbAuxShared(A, B)) throw;
    try { return tbBooleanFlush(A, B, op, opt); }
    catch (const BoolError& e2) { if (e2.stage == "internal") throw; throw BoolError(e.stage, w.substr(e.stage.size() + 2) + " / as points of four or more planes: " + e2.what()); }
  }
}
inline TbSolid tbBooleanApart(const TbSolid& A, const TbSolid& B, Op op, const SsiOptions& opt, bool* general) {
  using namespace tbb_detail;
  if (A.faces.empty()) return op == Op::Union ? B : TbSolid();
  if (B.faces.empty()) return op == Op::Intersection ? TbSolid() : A;
  TbTick tickAll("apart"); TbStage stage; stage("apart: start");
  Mix M; M.opt = opt; M.touchOk = !std::getenv("GEONEL_TB_NOTOUCH"); M.touchApartOn = !std::getenv("GEONEL_TB_NOTOUCHAPART"); M.add(A); M.add(B); M.start();
  TbSolid& W = M.W; const Part PA = M.parts[0], PB = M.parts[1];
  std::set<int> sa, sb; for (int f = PA.f0; f < PA.f1; ++f) sa.insert(W.faces[(size_t)f].surf); for (int f = PB.f0; f < PB.f1; ++f) sb.insert(W.faces[(size_t)f].surf);
  std::map<int, std::vector<int>> facesOn; for (int f = 0; f < (int)W.faces.size(); ++f) facesOn[W.faces[(size_t)f].surf].push_back(f);
  // (faces of the two solids in one plane: tb_flush.hpp - the planes of both put together, and the pieces of every curve placed by quadrants)
  if (M.flushAt(sa, sb)) { if (std::getenv("GEONEL_TB_NOFLUSH")) M.refuseFlush(sa, sb); return tbBooleanFlush(A, B, op, opt); }
  // (a curved surface of both - the same cylinder, sphere, cone: the same way, with that surface as one)
  if (!std::getenv("GEONEL_TB_NOCURVED") && tbSameCurved(A, B)) return tbBooleanFlush(A, B, op, opt);
  if (general) *general = true;
  stage("apart: the points of the surfaces of each solid on");
  // ---- the points of the surfaces of each solid on the edges of the other
  for (int e = PA.e0; e < PA.e1; ++e) for (int t : sb) M.cutBy(e, t);
  for (int e = PB.e0; e < PB.e1; ++e) for (int s : sa) M.cutBy(e, s);
  M.retraceAll(); M.pairTwins();
  stage("apart: the curves of every surface of A with every");
  // ---- the curves of every surface of A with every surface of B; each piece: in which face of A, in which face of B
  struct Cross { XCurve cv; std::vector<FaceStatus> fa, fb; std::vector<int> inA, inB; };
  std::map<std::pair<int, int>, Cross> X;
  for (int s : sa) for (int t : sb) {
    if (!M.makePair(s, t)) continue;
    Cross& x = X[{s, t}]; x.cv = M.curveOf(s, t);
    for (int f : facesOn[s]) { FaceStatus S; S.f = f; S.role = 0; M.seed(x.cv, S); x.fa.push_back(std::move(S)); }
    for (int f : facesOn[t]) { FaceStatus S; S.f = f; S.role = 1; M.seed(x.cv, S); x.fb.push_back(std::move(S)); }
    // (a piece is asked about for a face of one solid only where it is not known to be outside every face of the other)
    for (FaceStatus& S : x.fa) M.settle(x.cv, S, [&](int c) { for (const FaceStatus& o : x.fb) if (o.st[(size_t)c] != 0) return true; return false; });
    for (FaceStatus& S : x.fb) M.settle(x.cv, S, [&](int c) { for (const FaceStatus& o : x.fa) if (o.st[(size_t)c] != 0) return true; return false; });
    const size_t n = x.cv.ch.size(); x.inA.assign(n, -1); x.inB.assign(n, -1);
    for (size_t c = 0; c < n; ++c) {
      for (const FaceStatus& S : x.fa) if (S.st[c] == 1) { if (x.inA[c] >= 0) throw refuse("a piece of a curve in two faces of one surface of a solid (its faces overlap)"); x.inA[c] = S.f; }
      for (const FaceStatus& S : x.fb) if (S.st[c] == 1) { if (x.inB[c] >= 0) throw refuse("a piece of a curve in two faces of one surface of a solid (its faces overlap)"); x.inB[c] = S.f; }
    }
  }
  stage("apart: which of the new points on an edge lie in a");
  // ---- which of the new points on an edge lie in a face of the other solid: there the edge passes through its boundary
  const int nV = (int)W.vertices.size(); std::vector<int> real((size_t)nV, -1);
  for (int v = M.oldV; v < nV; ++v) {
    const int ei = M.onEdge[(size_t)v]; if (ei < 0) continue;
    const TbEdge& e = W.edges[(size_t)ei]; const TbVertex& V = W.vertices[(size_t)v]; const bool ofA = ei < PA.e1;
    int z = -1; for (int k = 0; k < 3; ++k) if (V.s[k] != e.si && V.s[k] != e.sj) z = V.s[k];
    int face = -2;
    for (int x : {e.si, e.sj}) {
      if (!sa.count(x) && !sb.count(x)) continue;  // (the auxiliary surface of a tangent edge: no face on it, no curve)
      const auto it = X.find({std::min(x, z), std::max(x, z)}); if (it == X.end()) throw BoolError("internal", "trimmed B-rep: a point of three surfaces without the curve of two of them");
      const Cross& cr = it->second;
      for (const auto* m : {&cr.cv.arrive, &cr.cv.leave}) {
        const auto jt = m->find(v); if (jt == m->end()) continue;
        // (in which face of the other solid: asked of the pieces on both sides, on both curves through the point)
        const std::vector<FaceStatus>& fs = ofA ? cr.fb : cr.fa; int in = -1;
        for (const FaceStatus& S : fs) { if (S.st[(size_t)jt->second] < 0) throw BoolError("internal", "trimmed B-rep: a piece next to a point on an edge was not placed"); if (S.st[(size_t)jt->second] == 1) in = S.f; }
        if (face == -2) face = in; else if (face != in) throw BoolError("internal", "trimmed B-rep: the curves through a point on an edge do not agree on the face of the other solid it lies in");
      }
    }
    if (face == -2) throw BoolError("internal", "trimmed B-rep: a point on an edge that is on no curve");
    real[(size_t)v] = face;
  }
  // (a point on one half of a tangent edge and the same point on the other half: in the same face of the other solid, or both in none)
  for (int v = M.oldV; v < nV; ++v) if (W.same[(size_t)v] != v && M.onEdge[(size_t)v] >= 0 && real[(size_t)v] != real[(size_t)W.same[(size_t)v]]) throw refuse("a point of a tangent edge on a surface of the other solid lies in a face of it as a point of the one half of the edge and not as a point of the other (the tangent edge passes through an edge of the other solid, or cannot be told apart from doing so)");
  stage("apart: the pieces of every edge between the points");
  // ---- the pieces of every edge between the points where it passes through the other solid's boundary; inside (1) or outside (0)
  struct Piece { int parent; TbEdge e; int where; };
  std::vector<Piece> pieces; std::vector<std::vector<int>> piecesOf(W.edges.size());
  for (size_t k = 0; k < W.edges.size(); ++k) {
    const TbEdge& e = W.edges[k]; const TbPair& pr = M.C->pair(e.si, e.sj);
    auto vertexAfter = [&](size_t s) { return pr.I.pairs[(size_t)e.steps[s].a][(size_t)e.steps[s].b].nodes[(size_t)e.steps[s].n1].coord; };
    std::vector<size_t> cuts;
    for (size_t s = 0; s < e.steps.size(); ++s) { const SsiNode& nd = pr.I.pairs[(size_t)e.steps[s].a][(size_t)e.steps[s].b].nodes[(size_t)e.steps[s].n1]; if (nd.kind == 2 && nd.coord >= M.oldV && real[(size_t)nd.coord] >= 0) cuts.push_back(s); }
    if (cuts.empty()) { Piece p; p.parent = (int)k; p.e = e; p.where = -1; piecesOf[k].push_back((int)pieces.size()); pieces.push_back(std::move(p)); continue; }
    if (e.closed && cuts.size() % 2) throw refuse("a closed edge passes through the boundary of the other solid an odd number of times (it touches it)");
    const size_t nc = cuts.size(), np = e.closed ? nc : nc + 1;
    for (size_t q = 0; q < np; ++q) {
      Piece p; p.parent = (int)k; p.e.si = e.si; p.e.sj = e.sj; p.e.closed = false;
      size_t from, to;
      if (e.closed) { from = (cuts[q] + 1) % e.steps.size(); to = cuts[(q + 1) % nc]; p.e.v0 = vertexAfter(cuts[q]); p.e.v1 = vertexAfter(cuts[(q + 1) % nc]); }
      else { from = q == 0 ? 0 : cuts[q - 1] + 1; to = q == nc ? e.steps.size() - 1 : cuts[q]; p.e.v0 = q == 0 ? e.v0 : vertexAfter(cuts[q - 1]); p.e.v1 = q == nc ? e.v1 : vertexAfter(cuts[q]); }
      for (size_t s = from;; s = (s + 1) % e.steps.size()) { p.e.steps.push_back(e.steps[s]); if (s == to) break; }
      // (beyond the point it starts in, the edge is on the side of that face's surface its direction leads to: outside the other solid when that is the side the face looks to)
      int wa = -1, wb = -1;
      if (e.closed || q > 0) wa = crossSign(e.si, e.sj, W.vertices[(size_t)p.e.v0]) == W.faces[(size_t)real[(size_t)p.e.v0]].sign ? 0 : 1;
      if (e.closed || q < nc) wb = -crossSign(e.si, e.sj, W.vertices[(size_t)p.e.v1]) == W.faces[(size_t)real[(size_t)p.e.v1]].sign ? 0 : 1;
      if (wa >= 0 && wb >= 0 && wa != wb) throw refuse("a piece of an edge leaves the other solid and comes back into it without passing through its boundary between (the edge touches a face, or the other solid is not closed)");
      p.where = wa >= 0 ? wa : wb;
      piecesOf[k].push_back((int)pieces.size()); pieces.push_back(std::move(p));
    }
  }
  stage("apart: the edges that are not cut as the edges they");
  // ---- the edges that are not cut: as the edges they meet in vertices; a lot none of which is cut: by a point
  for (int part = 0; part < 2; ++part) {
    const Part& P = M.parts[(size_t)part]; const int other = 1 - part;
    std::map<int, int> up;  // union-find over the vertices of this solid
    std::function<int(int)> root = [&](int v) { auto it = up.find(v); if (it == up.end()) { up[v] = v; return v; } if (it->second == v) return v; const int r = root(it->second); up[v] = r; return r; };
    if (M.tangent || !W.corners.empty()) for (int e = P.e0; e < P.e1; ++e) if (!W.edges[(size_t)e].closed) for (int v : {W.edges[(size_t)e].v0, W.edges[(size_t)e].v1}) if (W.same[(size_t)v] != v) up[root(v)] = root(W.same[(size_t)v]);  // (the ends of tangent edges, the vertices of a corner: vertices of different triples at one point)
    for (int e = P.e0; e < P.e1; ++e) if (!W.edges[(size_t)e].closed && pieces[(size_t)piecesOf[(size_t)e][0]].where < 0) up[root(W.edges[(size_t)e].v0)] = root(W.edges[(size_t)e].v1);
    std::map<int, int> known;
    auto tell = [&](int v, int w) { const int r = root(v); const auto it = known.find(r); if (it == known.end()) known[r] = w; else if (it->second != w) throw refuse("the edges that meet in a vertex are on different sides of the other solid's boundary (a vertex on a face of the other solid)"); };
    for (int e = P.e0; e < P.e1; ++e) { if (W.edges[(size_t)e].closed) continue; const auto& ps = piecesOf[(size_t)e]; if (pieces[(size_t)ps[0]].where < 0) continue; tell(W.edges[(size_t)e].v0, pieces[(size_t)ps.front()].where); tell(W.edges[(size_t)e].v1, pieces[(size_t)ps.back()].where); }
    for (int e = P.e0; e < P.e1; ++e) {
      Piece& p = pieces[(size_t)piecesOf[(size_t)e][0]]; if (p.where >= 0) continue;
      const TbEdge& ed = W.edges[(size_t)e];
      if (!ed.closed) { const auto it = known.find(root(ed.v0)); if (it != known.end()) { p.where = it->second; continue; } }
      // (a point to ask: the vertices of the lot, then the points along this edge)
      std::vector<Cand> cands;
      if (!ed.closed) { const int r = root(ed.v0); for (const auto& kv : up) if (root(kv.first) == r && cands.size() < 4) { const TbVertex& V = W.vertices[(size_t)kv.first]; cands.push_back(Cand{V.s[0], V.p[0], zOf(V.pt.x[0]), zOf(V.pt.x[1])}); } }
      { const TbPair& pr = M.C->pair(ed.si, ed.sj); for (const TbStep& st : ed.steps) { const SsiNode& nd = pr.I.pairs[(size_t)st.a][(size_t)st.b].nodes[(size_t)st.n0]; cands.push_back(Cand{ed.si, pr.pa[(size_t)st.a], zOf(nd.x[0]), zOf(nd.x[1])}); } }
      p.where = M.whereIs(other, cands);
      if (!ed.closed) known[root(ed.v0)] = p.where;
    }
  }
  stage("apart: tangent edges the pieces of the two halves o");
  // ---- tangent edges: the pieces of the two halves of one pair up (the same ends, the same side of the other solid's boundary), as in tbCut
  std::vector<int> twinPiece(pieces.size(), -1);
  if (M.tangent) for (size_t k = 0; k < W.edges.size(); ++k) {
    const int t = M.twinOf((int)k); if (t < (int)k) continue;
    if (piecesOf[k].size() != piecesOf[(size_t)t].size()) throw refuse("the two halves of a tangent edge are cut by the other solid's boundary in different numbers of pieces");
    for (int qa : piecesOf[k]) { const Piece& pa = pieces[(size_t)qa]; int hit = -1;
      for (int qb : piecesOf[(size_t)t]) { const Piece& pb = pieces[(size_t)qb]; if (pb.where != pa.where || pb.e.closed != pa.e.closed) continue;
        if (!pa.e.closed) { const int a0 = W.same[(size_t)pa.e.v0], a1 = W.same[(size_t)pa.e.v1], b0 = W.same[(size_t)pb.e.v0], b1 = W.same[(size_t)pb.e.v1];
          if (!((a0 == b0 && a1 == b1) || (a0 == b1 && a1 == b0))) continue; }
        if (hit >= 0) throw refuse("the pieces of the two halves of a tangent edge do not pair up (two between the same points on one side of the other solid's boundary)");
        hit = qb; }
      if (hit < 0 || twinPiece[(size_t)hit] >= 0) throw refuse("the pieces of the two halves of a tangent edge do not pair up (the other solid's boundary passes along the tangent edge, or cannot be told apart from doing so)");
      twinPiece[(size_t)qa] = hit; twinPiece[(size_t)hit] = qa; }
  }
  stage("apart: the result");
  // ---- the result
  const int wantA = op == Op::Intersection ? 1 : 0, wantB = op == Op::Union ? 0 : 1;
  TbSolid R; R.surfaces = W.surfaces; R.vertices = W.vertices; R.pairs = W.pairs;
  std::vector<int> pieceNo(pieces.size(), -1);
  for (size_t q = 0; q < pieces.size(); ++q) { const bool ofA = pieces[q].parent < PA.e1; if (pieces[q].where == (ofA ? wantA : wantB)) { pieceNo[q] = (int)R.edges.size(); R.edges.push_back(pieces[q].e); } }
  if (M.tangent) {  // (the books of tangent edges go on: twins, the vertices that are one point, the surfaces that touch)
    R.twin.assign(R.edges.size(), -1); for (size_t q = 0; q < pieces.size(); ++q) if (pieceNo[q] >= 0 && twinPiece[q] >= 0) R.twin[(size_t)pieceNo[q]] = pieceNo[(size_t)twinPiece[q]];
    R.same = W.same; R.touch = W.touch;
  }
  // (The corners of the two solids whose edges are in the result: a corner is a point of the boundary of its solid
  //  that no surface of the other passes through - the edges that end in it are then all on one side of the other
  //  solid, `tell` above, and all of them or none are in the result. Its vertices stay one point.)
  if (!W.corners.empty()) {
    std::set<int> ends; for (const TbEdge& e : R.edges) if (!e.closed) { ends.insert(e.v0); ends.insert(e.v1); }
    for (const TbCorner& K : W.corners) { size_t in = 0; for (int v : K.vertices) if (ends.count(v)) ++in;
      if (in) R.corners.push_back(K); }
    if (!R.corners.empty()) R.same = W.same;
  }
  std::vector<std::vector<TbUse>> newUses(W.faces.size());
  for (const auto& kv : X) {
    const Cross& x = kv.second;
    for (size_t c = 0; c < x.cv.ch.size(); ++c) {
      const int fa = x.inA[c], fb = x.inB[c]; if (fa < 0 || fb < 0) continue;
      const Chain& ch = x.cv.ch[c];
      if (ch.dead) throw refuse("the curve of two faces, inside both, runs out of the surface of one of them");
      for (int v : {ch.v0, ch.v1}) if (v >= 0 && !M.flipSide(fa, v) && !M.flipSide(fb, v)) throw refuse("the curve of two faces, inside both, passes through an edge of another face (the faces of a solid overlap)");
      TbEdge ne; ne.si = x.cv.i; ne.sj = x.cv.j; ne.steps = ch.steps; ne.closed = ch.closed; ne.v0 = ch.v0; ne.v1 = ch.v1;
      const int g = W.faces[(size_t)fb].sign, f = W.faces[(size_t)fa].sign, id = (int)R.edges.size(); R.edges.push_back(std::move(ne));
      newUses[(size_t)fa].push_back(TbUse{id, op == Op::Intersection ? -g : g});  // (the part of A's face that is kept: outside B - the side B's face looks to - or inside)
      newUses[(size_t)fb].push_back(TbUse{id, op == Op::Union ? f : -f});
    }
  }
  if (M.tangent) R.twin.resize(R.edges.size(), -1);
  for (int f = 0; f < (int)W.faces.size(); ++f) {
    const TbFace& F = W.faces[(size_t)f]; const bool ofA = f < PA.f1; const int want = ofA ? wantA : wantB;
    TbFace G; G.surf = F.surf; G.sign = (!ofA && op == Op::Difference) ? -F.sign : F.sign;
    for (const TbUse& u : F.uses) for (int q : piecesOf[(size_t)u.edge]) if (pieceNo[(size_t)q] >= 0) G.uses.push_back(TbUse{pieceNo[(size_t)q], u.side});
    G.uses.insert(G.uses.end(), newUses[(size_t)f].begin(), newUses[(size_t)f].end());
    if (G.uses.empty()) {
      if (!F.uses.empty()) continue;  // (none of it is kept)
      // a face without edges that no curve runs through: all of it, or none - by a rational point of its surface
      static const long long at[4][4] = {{1, 2, 1, 2}, {1, 3, 2, 5}, {3, 7, 1, 4}, {5, 8, 4, 9}}; int where = -1; std::string last;
      for (int k = 0; k < 4 && where < 0; ++k) {
        const BezierPatch& bp = W.surfaces[(size_t)F.surf][(size_t)k % W.surfaces[(size_t)F.surf].size()];
        try { where = tbPointInSolid(ofA ? B : A, bp.eval(Q(BigInt(at[k][0]), BigInt(at[k][1])), Q(BigInt(at[k][2]), BigInt(at[k][3]))), opt); }
        catch (const BoolError& er) { if (er.stage == "internal") throw; last = er.what(); }
      }
      if (where < 0) throw refuse("a face without edges that does not cross the other solid: inside it or outside is not decided: " + last);
      if (where != want) continue;
    }
    R.faces.push_back(std::move(G));
  }
  if (R.faces.empty()) return TbSolid();
  // ---- a plane of one solid that touches a cylinder of the other along a line: nothing was cut there, and a result
  // with a face on both is refused (Mix::touchRule)
  M.touchRule(R);
  stage("apart: check");
  tbFinish(R, opt);  // (every connected part of a face a face of its own - tbSplitRegions -, then the checks)
  return R;
}

}  // namespace geonel::exact

#include "tb_flush.hpp"
