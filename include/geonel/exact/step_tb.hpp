// step_tb.hpp — a solid of a STEP file as a B-rep of trimmed faces (tb.hpp), read directly: every face keeps the
// surface the file gives it, every edge becomes the exact intersection curve of its two surfaces, every vertex the
// exact point of its three. No Boolean of whole solids is behind it (docs/DESIGN.md, "トリムの輪を持つ面の B-rep").
//
// What the file is used for: the surfaces (their control points, to the nearest simple rational number - snapQ); which
// faces meet in which edge; and points of the file's own edge curves and vertices, which only say WHICH branch of the
// exact intersection and which common point is meant (within the tolerance of reading). Nothing of the file's curves
// becomes geometry. Everything else is proved by tbBuild / tbCheck, or the solid is refused with the reason.
//
// Read here: planes; B-spline surfaces; surfaces of extrusion and of revolution as the B-spline surface they are
// (step.hpp); the file's own cylinders, cones, spheres and tori as rational patches (their axis to a rational
// direction next to the file's). A surface of extrusion, a cylinder and a cone are made as long along their rulings
// as their faces need (the file's surface has no ends there). Two surfaces of the file that are one surface (the same
// plane, cylinder, sphere, cone or torus written twice) are one surface here. A whole sphere and a whole torus (a
// face without edges). Solids with voids: every shell is proved as the boundary it is; that the outer one looks
// outward and the voids inward is checked by their volumes in doubles; that the voids lie inside the outer shell and
// apart from each other is NOT proved.
// The points of an edge are taken from the file's own curve: a CIRCLE and an ELLIPSE from their centre, directions
// and half axes (tbEdgePoints), anything else as step_trimmed.hpp samples it.
// Not yet (refused): edges where the two faces touch (tangent edges); an edge that is a border of its surface (a
// B-spline surface that ends where its face ends); a vertex of four or more surfaces; a face without edges on a
// cylinder or a cone; an edge whose curve in the file is farther from the exact curve of its two surfaces than the
// tolerance of reading (files whose curves are approximations).
#pragma once
#include "step_trimmed.hpp"
#include "tb.hpp"

namespace geonel::exact {
namespace steptb_detail {
using steptrim_detail::D3;
using tb_detail::PatchD;
struct SFoot { int patch = -1; double u = 0, v = 0, dist = 1e300; D3 N{{0, 0, 0}}; };
// the nearest point of a surface (doubles: for telling sides at reading, never for a result)
// (damped steps from the nearest point of a grid: near a pole of a patch - the tip of a cone - the plain Newton step
//  is no use, X_u being next to nothing there)
inline SFoot footOn(const std::vector<PatchD>& S, const D3& x) {
  SFoot best;
  for (size_t p = 0; p < S.size(); ++p) {
    auto dist2 = [&](double u, double v) { double X[3]; S[p].eval(u, v, X); return (X[0] - x[0]) * (X[0] - x[0]) + (X[1] - x[1]) * (X[1] - x[1]) + (X[2] - x[2]) * (X[2] - x[2]); };
    double bu = 0.5, bv = 0.5, bd = 1e300;
    for (int i = 0; i <= 16; ++i) for (int j = 0; j <= 16; ++j) { const double d = dist2(i / 16.0, j / 16.0); if (d < bd) { bd = d; bu = i / 16.0; bv = j / 16.0; } }
    double X[3], Xu[3], Xv[3], lam = 1e-3;
    for (int it = 0; it < 200 && bd > 0; ++it) {
      S[p].eval(bu, bv, X, Xu, Xv); double a = 0, b = 0, c = 0, r0 = 0, r1 = 0;
      for (int k = 0; k < 3; ++k) { a += Xu[k] * Xu[k]; b += Xu[k] * Xv[k]; c += Xv[k] * Xv[k]; r0 += Xu[k] * (x[(size_t)k] - X[k]); r1 += Xv[k] * (x[(size_t)k] - X[k]); }
      const double sc = std::max(a, c); if (!(sc > 0)) break;
      const double a2 = a + lam * sc, c2 = c + lam * sc, det = a2 * c2 - b * b; if (!(det > 0)) break;
      const double du = (c2 * r0 - b * r1) / det, dv = (a2 * r1 - b * r0) / det;
      const double nu = std::min(1.0, std::max(0.0, bu + du)), nv = std::min(1.0, std::max(0.0, bv + dv)), nd = dist2(nu, nv);
      if (nd < bd) { const double moved = std::fabs(nu - bu) + std::fabs(nv - bv); bu = nu; bv = nv; bd = nd; lam = std::max(lam * 0.1, 1e-12); if (moved < 1e-15) break; }
      else { if (lam > 1e6) break; lam *= 10; }
    }
    S[p].eval(bu, bv, X, Xu, Xv); const double d = std::sqrt((X[0] - x[0]) * (X[0] - x[0]) + (X[1] - x[1]) * (X[1] - x[1]) + (X[2] - x[2]) * (X[2] - x[2]));
    if (d < best.dist) { best.patch = (int)p; best.u = bu; best.v = bv; best.dist = d; best.N = steptrim_detail::crossD({Xu[0], Xu[1], Xu[2]}, {Xv[0], Xv[1], Xv[2]}); }
  }
  return best;
}
// ---- A sphere through vertices of three or more planes (2026-12-12: a ball that rounds the corners of a prism, its
// circle in the end plane through the corners of the hexagon). tbBuild proves that every surface of a vertex of four
// or more surfaces passes through ONE exact point (cornerCheck: the point of three of the planes, put into the
// equation of every other surface). The file's numbers miss that by a rounding, and no rounding of the planes alone
// puts it right: the sphere must pass through a rational point. What is made here, exactly:
//   * the vertices of one sphere lie in ONE plane n . x = d of theirs (the base; kept as it is), on the circle of the
//     sphere in it, round c0 = c + n (d - n . c) / n . n;
//   * the first vertex: X1 = c + r s, s a rational point of the unit sphere next to the file's direction, and
//     r = (d - n . c) / (n . s) - the radius is what moves (the centre in the plane: r stays, and X1 = c + w with a
//     rational w of the plane of the length r);
//   * every other vertex: X = c0 + al w + be (n x w), w = X1 - c0, (al, be) a rational point of al^2 + (n . n) be^2 = 1
//     (all of them: al = (1 - N m^2) / (1 + N m^2), be = 2 m / (1 + N m^2)). Then |X - c|^2 = |c0 - c|^2 + |w|^2 = r^2.
// The other planes of the vertices are then put through these points by the caller (as planes are put through the
// vertices of four planes). Nothing is trusted: the identities are checked here in rational numbers, and tbBuild
// proves the vertex. false: no such points (the caller leaves the solid as it is - refused as before).
inline V3 unitVecNear(const D3& d, double eps) {  // a rational point of the unit sphere next to the unit vector d
  int k = 0; for (int i = 1; i < 3; ++i) if (std::fabs(d[(size_t)i]) > std::fabs(d[(size_t)k])) k = i;
  const double sg = d[(size_t)k] < 0 ? -1.0 : 1.0; const int i = (k + 1) % 3, j = (k + 2) % 3;
  const Q t1 = heal_detail::simplestNear(d[(size_t)i] / (1 + sg * d[(size_t)k]), eps), t2 = heal_detail::simplestNear(d[(size_t)j] / (1 + sg * d[(size_t)k]), eps), den = Q(1) + t1 * t1 + t2 * t2;
  Q u[3]; u[i] = Q(2) * t1 / den; u[j] = Q(2) * t2 / den; u[k] = (Q(1) - t1 * t1 - t2 * t2) / den * Q(sg < 0 ? -1 : 1);
  return V3(u[0], u[1], u[2]);
}
// the point c0 + al w + be (n x w) of the circle round c0 through c0 + w in the plane across n, next to p (w across n)
inline V3 circlePointNear(const V3& c0, const V3& n, const V3& w, const D3& p, double eps) {
  using namespace steptrim_detail;
  const V3 w2 = cross(n, w); const Q N = dot(n, n); const D3 c0D{{c0[0].toDouble(), c0[1].toDouble(), c0[2].toDouble()}}, wD{{w[0].toDouble(), w[1].toDouble(), w[2].toDouble()}}, w2D{{w2[0].toDouble(), w2[1].toDouble(), w2[2].toDouble()}}, q = p - c0D;
  double a = dotD(q, wD) / dotD(wD, wD), b = dotD(q, w2D) / dotD(w2D, w2D); const bool flip = a < -0.5; if (flip) { a = -a; b = -b; }
  const Q m = heal_detail::simplestNear(b / (1 + a), eps), den = Q(1) + N * m * m, al = (Q(1) - N * m * m) / den, be = Q(2) * m / den;
  const V3 x = w * al + w2 * be; return flip ? c0 - x : c0 + x;
}
// (doubles) the point of the planes (n, d: n . x = d) of a vertex: that of the three of them that fix it best (p is left
// as it is where no three are in general position). false when a plane has no normal, or misses the point by more than eps.
inline bool cornerOfPlanesD(const std::vector<std::pair<V3, Q>>& planes, D3& p, double eps) {
  using namespace steptrim_detail; std::vector<D3> nn; std::vector<double> dd;
  for (const auto& pl : planes) { const D3 a{{pl.first[0].toDouble(), pl.first[1].toDouble(), pl.first[2].toDouble()}}; const double l = lenD(a); if (!(l > 0)) return false; nn.push_back(a * (1 / l)); dd.push_back(pl.second.toDouble() / l); }
  double bd = 1e-6; for (size_t a = 0; a < nn.size(); ++a) for (size_t b = a + 1; b < nn.size(); ++b) for (size_t g = b + 1; g < nn.size(); ++g) { const double det = dotD(nn[a], crossD(nn[b], nn[g])); if (std::fabs(det) > bd) { bd = std::fabs(det); p = (crossD(nn[b], nn[g]) * dd[a] + crossD(nn[g], nn[a]) * dd[b] + crossD(nn[a], nn[b]) * dd[g]) * (1 / det); } }
  for (size_t a = 0; a < nn.size(); ++a) if (std::fabs(dotD(nn[a], p) - dd[a]) > eps) return false;
  return true;
}
// (doubles: a look at what the file says, as "a flat face lies to the left of its bounds" is - never a proof) At vertex
// v, on the sphere s: does a face of the sphere open, between its two edges there, over ANOTHER edge of the sphere
// that ends in v? The faces of one surface round a vertex lie side by side; a face of a sphere written looking the
// other way is, by its bounds, the rest of the sphere - it then opens over the edges of its neighbours (the solid
// that would be read has every edge between two faces and a positive volume, and faces lying in one another).
// keep: the edges that are edges of the solid read (not those between two faces of one surface).
inline bool sphereFaceOverEdge(const LooseBrep& in, const std::vector<std::vector<D3>>& pts, const std::vector<char>& keep, int s, int v) {
  using namespace steptrim_detail; const D3 N = unitD(in.verts[(size_t)v] - arr(in.surfs[(size_t)s].o));
  auto ray = [&](int e, D3& d) { const std::vector<D3>& p = pts[(size_t)e]; const LooseEdge& le = in.edges[(size_t)e]; if (p.size() < 2 || le.v0 == le.v1) return false;
    d = le.v0 == v ? p[1] - p[0] : p[p.size() - 2] - p[p.size() - 1]; d = d - N * dotD(d, N); const double l = lenD(d); if (!(l > 0)) return false; d = d * (1 / l); return true; };
  std::set<int> onS;  // the edges of the sphere that end in v
  for (const LooseBFace& f : in.faces) if (f.surf == s) for (const auto& l : f.loops) for (const LooseUse& u : l) { if (u.edge < 0 || u.edge >= (int)in.edges.size() || !keep[(size_t)u.edge]) continue; const LooseEdge& le = in.edges[(size_t)u.edge]; if (le.v0 == v || le.v1 == v) onS.insert(u.edge); }
  for (const LooseBFace& f : in.faces) { if (f.surf != s) continue;
    for (const auto& l : f.loops) for (size_t i = 0; i < l.size() && l.size() > 1; ++i) { const LooseUse &a = l[i], &b = l[(i + 1) % l.size()]; if (a.edge == b.edge || !onS.count(a.edge) || !onS.count(b.edge)) continue;
      if ((a.fwd ? in.edges[(size_t)a.edge].v1 : in.edges[(size_t)a.edge].v0) != v || (b.fwd ? in.edges[(size_t)b.edge].v0 : in.edges[(size_t)b.edge].v1) != v) continue;
      D3 x, back; if (!ray(b.edge, x) || !ray(a.edge, back)) continue; const D3 y = crossD(f.same ? N : N * -1.0, x);
      auto angle = [&](const D3& w) { double t = std::atan2(dotD(w, y), dotD(w, x)); if (t < 0) t += 2 * M_PI; return t; };
      const double open = angle(back);  // (the face lies to the left of its bounds: from the edge it leaves by, counter-clockwise seen along its normal, to the edge it came by)
      for (int e : onS) { D3 r; if (e == a.edge || e == b.edge || !ray(e, r)) continue; const double t = angle(r); if (t > 1e-6 && t < open - 1e-6) return true; } } }
  return false;
}
inline bool sphereCornersInPlane(const V3& c, Q& r, const V3& n, const Q& d, const std::vector<D3>& want, std::vector<V3>& X) {
  using namespace steptrim_detail; X.clear(); const Q N = dot(n, n), hp = d - dot(n, c); if (N.sign() == 0 || r.sign() <= 0 || want.empty()) return false;
  const D3 cD{{c[0].toDouble(), c[1].toDouble(), c[2].toDouble()}}; const V3 c0 = c + n * (hp / N); const double eps = 1e-13; V3 X1; Q r1 = r;
  if (hp.sign() != 0) {
    const D3 dir = want[0] - cD; if (!(lenD(dir) > 0)) return false;
    const V3 s = unitVecNear(unitD(dir), eps); const Q ns = dot(n, s); if (ns.sign() == 0) return false;
    r1 = hp / ns; if (r1.sign() <= 0) return false; X1 = c + s * r1;
  } else {  // (the centre in the plane: a rational vector of the plane with a rational length)
    V3 w0; Q len; bool got = false;
    for (int k = 0; k < 3 && !got; ++k) { w0 = cross(n, V3(Q(k == 0 ? 1 : 0), Q(k == 1 ? 1 : 0), Q(k == 2 ? 1 : 0))); const Q ww = dot(w0, w0); if (ww.sign() != 0 && rationalSqrt(ww, len)) got = true; }
    if (!got) return false;
    X1 = circlePointNear(c0, n, w0 * (r / len), want[0], eps);
  }
  const V3 w = X1 - c0; if (isZero(w)) return false;  // (the plane touches the sphere: no circle)
  for (const D3& p : want) { const V3 x = circlePointNear(c0, n, w, p, eps); if (dot(x - c, x - c) != r1 * r1 || dot(n, x) != d) return false; X.push_back(x); }
  r = r1; return true;
}
// ---- a vertex of ONE cone and three or more planes (2026-12-16): the chamfer of a nut that reaches the corners of the
// hexagon, a cone through the corners of a block. tbBuild wants the cone to pass through the exact point of the
// planes; the file's numbers miss that by a rounding. The vertex is GIVEN a rational point of the cone, and the planes
// are put through the points given (putPlanesThroughCorners, below - as for a sphere).
// A cone round the axis o + tau a (a: a rational unit vector) whose radius at the height tau is r0 + m tau: its points
// are o + tau a + (r0 + m tau) u, u a unit vector across a - rational for a rational tau and a rational u (a point of
// the unit circle in a rational frame e1, e2 across a). Two things make the points of SEVERAL vertices fit the planes
// they share:
//   * vertices at one height of one axis (within the bound: 1e-9 of the size) get the same tau (coneHeightNear) -
//     they lie in one plane across the axis exactly, whatever their number;
//   * vertices whose directions across the axis are mirror images in the frame - (c, s), (c, -s), (-c, s), (-c, -s),
//     within 1e-9 - get the same (C, S) with those signs (coneDirNear): the four corners of a rectangle round the
//     axis lie two by two in planes along e1 and e2, and the corners of two cones round one axis in one half plane
//     through it get the same u (the two chamfers of a nut: its corners then lie, four by four, in the planes of
//     the sides - the two chords o + tau1 a + rho1 (u, u') and o + tau2 a + rho2 (u, u') are parallel).
// Nothing of this is trusted: tbBuild proves that the cone passes through the point of the planes.
// A solid is read with this only where it is refused without it (tbSolidOfBrep, ttSolidOfBrep: coneCornerPass) - a
// solid read until 2026-12-16 is read as it was, by the same steps.
inline bool& tbNoConeCorners() { static bool off = std::getenv("GEONEL_TB_NOCONECORNER") != nullptr; return off; }  // (true: vertices of a cone and planes are left as the file has them - refused, as until 2026-12-16)
inline bool& coneCornerPass() { static bool on = false; return on; }  // (set by tbSolidOfBrep / ttSolidOfBrep for their second reading)
inline bool& coneCornerSeen() { static bool seen = false; return seen; }  // (set by tbSpecOfBrep / ttSpecOfBrep: the solid has a vertex of one cone and three or more planes)
struct ConeHeight { int axis; double t; Q q; };
struct ConeFrame { V3 e1, e2; std::vector<std::array<double, 2>> seen; std::vector<std::pair<Q, Q>> cs; };
inline void acrossFrame(const V3& a, V3& e1, V3& e2) {  // two rational unit vectors across the rational unit vector a and each other
  Q q[4]; const Q half(BigInt(1), BigInt(2));
  if (a[2] > Q(0) - half) { q[0] = Q(1) + a[2]; q[1] = Q(0) - a[1]; q[2] = a[0]; q[3] = Q(0); } else { q[0] = Q(0) - a[1]; q[1] = Q(1) - a[2]; q[2] = Q(0); q[3] = a[0]; }
  const Q &w = q[0], &x = q[1], &y = q[2], &z = q[3], N = w * w + x * x + y * y + z * z, two(2);
  e1 = V3(w * w + x * x - y * y - z * z, two * (x * y + w * z), two * (x * z - w * y)) * (Q(1) / N); e2 = V3(two * (x * y - w * z), w * w - x * x + y * y - z * z, two * (y * z + w * x)) * (Q(1) / N);
}
template <class Snap> inline Q coneHeightNear(std::vector<ConeHeight>& heights, int axis, double tau, double bound, Snap&& snapL) {
  for (const ConeHeight& h : heights) if (h.axis == axis && std::fabs(h.t - tau) <= bound) return h.q;
  const Q q = snapL(tau); heights.push_back(ConeHeight{axis, tau, q}); return q;
}
inline V3 coneDirNear(ConeFrame& f, const D3& dir) {  // the rational unit vector C e1 + S e2 next to dir (doubles, across the axis)
  using namespace steptrim_detail; const D3 e1D{{f.e1[0].toDouble(), f.e1[1].toDouble(), f.e1[2].toDouble()}}, e2D{{f.e2[0].toDouble(), f.e2[1].toDouble(), f.e2[2].toDouble()}};
  double c = dotD(dir, e1D), s = dotD(dir, e2D); const double l = std::sqrt(c * c + s * s); if (!(l > 0)) return f.e1; c /= l; s /= l; const double ac = std::fabs(c), as = std::fabs(s);
  std::pair<Q, Q> cs; bool have = false; for (size_t i = 0; i < f.seen.size() && !have; ++i) if (std::fabs(f.seen[i][0] - ac) <= 1e-9 && std::fabs(f.seen[i][1] - as) <= 1e-9) { cs = f.cs[i]; have = true; }
  if (!have) { if (as <= 1e-12) cs = {Q(1), Q(0)}; else if (ac <= 1e-12) cs = {Q(0), Q(1)}; else { const Q t = heal_detail::simplestNear(as / (1 + ac), 1e-12), den = Q(1) + t * t; cs = {(Q(1) - t * t) / den, Q(2) * t / den}; }
    f.seen.push_back({{ac, as}}); f.cs.push_back(cs); }
  return f.e1 * (c < 0 ? Q(0) - cs.first : cs.first) + f.e2 * (s < 0 ? Q(0) - cs.second : cs.second);
}
// Planes that meet four or more at a vertex, put so that they pass through ONE point there exactly (tbBuild proves
// that they do). This is what step_tb.hpp does for a solid without tangent edges (the comment there says why, and
// what the four ways are) - with two things more, for a solid with tangent edges:
//   * a plane may be FIXED: it has been put so that it touches its neighbours (the equations of touching), and is not
//     moved again - the others are put to it;
//   * the point of a corner may be GIVEN (a rational point of a curved surface that passes through the corner: the
//     planes are put through it).
// Returns the way that did it (0..3), -1 when the planes pass through one point as they are, -2 when no way does it
// without moving a plane by more than `bound` anywhere in the box [lo, hi] (N, D are then the planes as they were).
struct PlanePut { std::vector<V3> N0; std::vector<Q> D0; std::vector<char> fixed; struct Corner { std::vector<int> planes; bool given = false; V3 X; }; std::vector<Corner> corners; };
inline int putPlanesThroughCorners(const PlanePut& P, const D3& lo, const D3& hi, double bound, std::vector<V3>& N, std::vector<Q>& D, std::vector<V3>& X, double* movedOut = nullptr) {
  using namespace steptrim_detail; const size_t nP = P.N0.size(); const std::vector<V3>& N0 = P.N0; const std::vector<Q>& D0 = P.D0;
  std::vector<std::vector<int>> vertsOf(nP); for (size_t v = 0; v < P.corners.size(); ++v) for (int k : P.corners[v].planes) vertsOf[(size_t)k].push_back((int)v);
  auto dbl = [](const V3& x) { return D3{{x[0].toDouble(), x[1].toDouble(), x[2].toDouble()}}; };
  auto bestThree = [&](const std::vector<V3>& Nn, const std::vector<int>& f, int best[3]) {
    best[0] = best[1] = best[2] = -1; double bd = 1e-6;
    for (size_t a = 0; a < f.size(); ++a) for (size_t b = a + 1; b < f.size(); ++b) for (size_t g = b + 1; g < f.size(); ++g) {
      if (isZero(Nn[(size_t)f[a]]) || isZero(Nn[(size_t)f[b]]) || isZero(Nn[(size_t)f[g]])) continue;
      const D3 na = unitD(dbl(Nn[(size_t)f[a]])), nb = unitD(dbl(Nn[(size_t)f[b]])), ng = unitD(dbl(Nn[(size_t)f[g]])); const double d = std::fabs(dotD(na, crossD(nb, ng)));
      if (d > bd && dot(Nn[(size_t)f[a]], cross(Nn[(size_t)f[b]], Nn[(size_t)f[g]])).sign() != 0) { bd = d; best[0] = f[a]; best[1] = f[b]; best[2] = f[g]; } }
    return best[0] >= 0; };
  auto pointOf3 = [&](const std::vector<V3>& Nn, const std::vector<Q>& Dd, const int b[3]) { const V3 &na = Nn[(size_t)b[0]], &nb = Nn[(size_t)b[1]], &ng = Nn[(size_t)b[2]]; const Q det = dot(na, cross(nb, ng));
    return (cross(nb, ng) * Dd[(size_t)b[0]] + cross(ng, na) * Dd[(size_t)b[1]] + cross(na, nb) * Dd[(size_t)b[2]]) * (Q(1) / det); };
  // every corner one point? (its point: the given one, or that of three of its planes; a corner without three planes in general position is left to tbBuild)
  auto meets = [&](const std::vector<V3>& Nn, const std::vector<Q>& Dd, std::vector<V3>* pts) { if (pts) pts->assign(P.corners.size(), V3(Q(0), Q(0), Q(0)));
    for (size_t v = 0; v < P.corners.size(); ++v) { const PlanePut::Corner& r = P.corners[v]; V3 x = r.X; int b[3]; if (!r.given) { if (!bestThree(Nn, r.planes, b)) continue; x = pointOf3(Nn, Dd, b); }
      for (int k : r.planes) if (dot(Nn[(size_t)k], x) != Dd[(size_t)k]) return false; if (pts) (*pts)[v] = x; } return true; };
  auto movedBy = [&](const std::vector<V3>& Nn, const std::vector<Q>& Dd) { double worst = 0;
    for (size_t k = 0; k < nP; ++k) { if (Nn[k][0] == N0[k][0] && Nn[k][1] == N0[k][1] && Nn[k][2] == N0[k][2] && Dd[k] == D0[k]) continue;
      const D3 n0 = dbl(N0[k]), n1 = dbl(Nn[k]); const double l0 = lenD(n0), l1 = lenD(n1), d0 = D0[k].toDouble(), d1 = Dd[k].toDouble();
      for (int cn = 0; cn < 8; ++cn) { const D3 x{{(cn & 1) ? hi[0] : lo[0], (cn & 2) ? hi[1] : lo[1], (cn & 4) ? hi[2] : lo[2]}}; worst = std::max(worst, std::fabs((dotD(n1, x) - d1) / l1 - (dotD(n0, x) - d0) / l0)); } }
    return worst; };
  auto weight = [&](int k) { return D0[(size_t)k].str().size() + N0[(size_t)k][0].str().size() + N0[(size_t)k][1].str().size() + N0[(size_t)k][2].str().size(); };
  // way 0: the directions kept, the positions solved (the last column: the constant of a row)
  auto solveD = [&](std::vector<V3>& Nn, std::vector<Q>& Dd) {
    Nn = N0; Dd = D0; std::vector<std::vector<Q>> rows;
    for (const PlanePut::Corner& r : P.corners) {
      if (r.given) { for (int k : r.planes) { std::vector<Q> row(nP + 1, Q(0)); row[(size_t)k] = Q(-1); row[nP] = dot(Nn[(size_t)k], r.X); rows.push_back(row); } continue; }
      int b[3]; if (!bestThree(Nn, r.planes, b)) continue;
      const V3 &na = Nn[(size_t)b[0]], &nb = Nn[(size_t)b[1]], &ng = Nn[(size_t)b[2]]; const Q det = dot(na, cross(nb, ng));
      const V3 ca = cross(nb, ng) * (Q(1) / det), cb = cross(ng, na) * (Q(1) / det), cg = cross(na, nb) * (Q(1) / det);  // x = ca d_a + cb d_b + cg d_g
      for (int k : r.planes) { if (k == b[0] || k == b[1] || k == b[2]) continue;
        std::vector<Q> row(nP + 1, Q(0)); row[(size_t)b[0]] = dot(Nn[(size_t)k], ca); row[(size_t)b[1]] = dot(Nn[(size_t)k], cb); row[(size_t)b[2]] = dot(Nn[(size_t)k], cg); row[(size_t)k] = row[(size_t)k] - Q(1); rows.push_back(row); } }
    std::vector<int> order(nP); for (size_t k = 0; k < nP; ++k) order[k] = (int)k;
    std::stable_sort(order.begin(), order.end(), [&](int a, int b) { return weight(a) > weight(b); });
    std::vector<int> pivotOf(rows.size(), -1);
    for (size_t r = 0; r < rows.size(); ++r) {
      int pc = -1; for (int k : order) if (!P.fixed[(size_t)k] && rows[r][(size_t)k].sign() != 0) { pc = k; break; }
      if (pc < 0) continue;
      const Q inv = Q(1) / rows[r][(size_t)pc]; for (Q& x : rows[r]) if (x.sign() != 0) x = x * inv;
      for (size_t q2 = 0; q2 < rows.size(); ++q2) { if (q2 == r || rows[q2][(size_t)pc].sign() == 0) continue; const Q f = rows[q2][(size_t)pc]; for (size_t k = 0; k <= nP; ++k) if (rows[r][k].sign() != 0) rows[q2][k] = rows[q2][k] - f * rows[r][k]; }
      pivotOf[r] = pc;
    }
    for (size_t r = 0; r < rows.size(); ++r) { const int pc = pivotOf[r]; if (pc < 0) continue; Q x = Q(0) - rows[r][nP]; for (size_t k = 0; k < nP; ++k) if ((int)k != pc && rows[r][k].sign() != 0) x = x - rows[r][k] * D0[k]; Dd[(size_t)pc] = x; }
  };
  // ways 1..3: one after the other; a plane with `eager` corners put is put at once
  auto oneByOne = [&](int eager, std::vector<V3>& Nn, std::vector<Q>& Dd, bool careful = false) {
    Nn = N0; Dd = D0; struct RV { bool put = false; V3 X; }; std::vector<RV> rv(P.corners.size()); std::vector<char> put(nP, 0);
    for (size_t k = 0; k < nP; ++k) if (P.fixed[k]) put[k] = 1;
    for (size_t v = 0; v < rv.size(); ++v) if (P.corners[v].given) { rv[v].put = true; rv[v].X = P.corners[v].X; }
    auto putPlane = [&](int k) {
      std::vector<int> have; for (int v : vertsOf[(size_t)k]) if (rv[(size_t)v].put) have.push_back(v);
      put[(size_t)k] = 1;
      bool asFile = true; for (int v : have) if (dot(N0[(size_t)k], rv[(size_t)v].X) != D0[(size_t)k]) asFile = false;
      if (asFile) return;
      int a = have[0], b = -1, c = -1; double best = 0, span = 0;
      for (int x : have) for (int y : have) { const double d = lenD(dbl(rv[(size_t)x].X) - dbl(rv[(size_t)y].X)); if (d > best && !isZero(rv[(size_t)x].X - rv[(size_t)y].X)) { best = d; a = x; b = y; } }
      span = best;
      if (b >= 0) { best = 1e-3 * span * span; const V3 u = rv[(size_t)b].X - rv[(size_t)a].X; for (int x : have) { const V3 w = cross(u, rv[(size_t)x].X - rv[(size_t)a].X); const double d = lenD(dbl(w)); if (d > best && !isZero(w)) { best = d; c = x; } } }
      const V3& A = rv[(size_t)a].X;
      if (b < 0) { Dd[(size_t)k] = dot(N0[(size_t)k], A); return; }
      const V3 u = rv[(size_t)b].X - A;
      if (c < 0) { Nn[(size_t)k] = N0[(size_t)k] - u * (dot(N0[(size_t)k], u) / dot(u, u)); Dd[(size_t)k] = dot(Nn[(size_t)k], A); return; }
      V3 n = cross(u, rv[(size_t)c].X - A); const Q nn = dot(n, N0[(size_t)k]); if (nn.sign() == 0) return;
      n = n * Q::fromDouble(dot(N0[(size_t)k], N0[(size_t)k]).toDouble() / nn.toDouble());
      Nn[(size_t)k] = n; Dd[(size_t)k] = dot(n, A);
    };
    for (size_t guard = 0; guard < 4 * (nP + rv.size()) + 8; ++guard) {
      bool progress = false;
      for (size_t v = 0; v < rv.size(); ++v) { RV& r = rv[v]; if (r.put) continue; std::vector<int> f; for (int k : P.corners[v].planes) if (put[(size_t)k]) f.push_back(k); int b[3]; if (f.size() < 3 || !bestThree(Nn, f, b)) continue; r.X = pointOf3(Nn, Dd, b); r.put = true; progress = true; }
      if (progress) continue;
      int next = -1, most = -1;
      for (size_t k = 0; k < nP; ++k) { if (put[k]) continue; int have = 0; for (int v : vertsOf[k]) if (rv[(size_t)v].put) ++have;
        int rank = have >= eager ? 1 : 0;
        if (careful) {  // a plane all of whose corners are put goes first; one that would be the third round a line at a corner not yet put waits (it is turned onto the line when the two ends are put)
          bool blocked = false; for (int v : vertsOf[k]) { if (rv[(size_t)v].put) continue; std::vector<int> f; for (int q : P.corners[(size_t)v].planes) if (put[(size_t)q]) f.push_back(q); if (f.size() < 2) continue; f.push_back((int)k); int b3[3]; if (!bestThree(Nn, f, b3)) blocked = true; }
          rank = have == (int)vertsOf[k].size() ? 2 : blocked ? -1 : have > 0 ? 0 : 1; }
        if (rank > most || (rank == most && next >= 0 && weight((int)k) < weight(next))) { most = rank; next = (int)k; } }
      if (next < 0) break;
      putPlane(next);
    }
  };
  N = N0; D = D0; if (movedOut) *movedOut = 0;
  if (P.corners.empty() || meets(N0, D0, &X)) return -1;
  for (int way = 0; way < 5; ++way) {
    std::vector<V3> Nn; std::vector<Q> Dd; if (way == 0) solveD(Nn, Dd); else if (way < 4) oneByOne(4 - way, Nn, Dd); else oneByOne(0, Nn, Dd, true);
    bool moved = false; for (size_t k = 0; k < nP; ++k) if (P.fixed[k] && !(Nn[k][0] == N0[k][0] && Nn[k][1] == N0[k][1] && Nn[k][2] == N0[k][2] && Dd[k] == D0[k])) moved = true;
    std::vector<V3> pts; const bool ok = !moved && meets(Nn, Dd, &pts); const double mv = movedBy(Nn, Dd);
    if (std::getenv("GEONEL_TBDBG")) { size_t digits = 0; for (size_t k = 0; k < nP; ++k) digits = std::max(digits, Nn[k][0].str().size() + Nn[k][1].str().size() + Nn[k][2].str().size() + Dd[k].str().size()); std::printf("dbg: (tangent edges) planes through the vertices of four or more: way %d: %s, moved by %.3g at most (bound %.3g), %zu digits at most\n", way, ok ? "one point everywhere" : "not one point", mv, bound, digits); }
    if (!ok || !(mv <= bound)) continue;
    N = Nn; D = Dd; X = pts; if (movedOut) *movedOut = mv; return way;
  }
  return -2;
}
}  // namespace steptb_detail

// n + 1 points of an edge of the file, from its first vertex to its second: steptrim_detail::edgePoints, but an edge
// on a circle or an ELLIPSE whose half axes the file gives (LooseCurve::ra, rb) is sampled on that conic itself.
// (edgePoints turns the first vertex round the axis - a circle whatever the curve is. On an ellipse its points are
// off the curve by up to the difference of the half axes.)
inline std::vector<std::array<double, 3>> tbEdgePoints(const LooseBrep& in, const LooseEdge& e, int n, int M0 = 512) {
  using namespace steptrim_detail;
  const LooseCurve* c = e.curve >= 0 && e.curve < (int)in.curves.size() ? &in.curves[(size_t)e.curve] : nullptr;
  if (!(c && c->kind == 1 && c->ra > 0 && c->rb > 0)) return edgePoints(in, e, n, M0);
  D3 a = unitD(arr(c->a)); if (!e.same) a = a * -1.0;
  const D3 o = arr(c->o), x = unitD(arr(c->x)), y = crossD(a, x), A = in.verts[(size_t)e.v0], B = in.verts[(size_t)e.v1];
  const double tA = std::atan2(dotD(A - o, y) / c->rb, dotD(A - o, x) / c->ra), tB = std::atan2(dotD(B - o, y) / c->rb, dotD(B - o, x) / c->ra);
  double th = std::fmod(tB - tA, 2 * M_PI); if (th < 0) th += 2 * M_PI;
  if (e.v0 == e.v1 || th < 1e-9) th = 2 * M_PI;  // (the whole curve - as edgePoints takes it)
  std::vector<D3> out;
  for (int i = 0; i <= n; ++i) { const double t = tA + th * i / n; out.push_back(o + x * (c->ra * std::cos(t)) + y * (c->rb * std::sin(t))); }
  return out;
}

// The description of solid `in` for tbBuild. false with the reason in `why` when the solid is of a kind not read yet.
// shellOf (when asked for): for every face of the description, the shell of the file it belongs to (0: the outer one).
// layout: which way the patches of the file's cylinders, cones, spheres and tori are laid out (0: the first way; 1,
// 2...: their seams turned on by other angles, the poles of a sphere away from the file's axis - a sphere has none of
// its own -, a cone as far as its tip). The surfaces are the same ones; tbSolidOfBrep tries the next way when a
// solid is refused for where a seam, a pole or a side of a patch happens to lie.
// The unit of length in which the solids read next have their lengths rounded (tbSpecOfBrep, snapL). 0: each solid in
// its own unit, the power of two below its size. Two solids that are to be the operands of ONE operation must be read
// in one unit: a plane that is one plane of both in the file (a face of the one against a face of the other) is the
// same rational plane only if its numbers are rounded the same way, and in two units they are rounded to two planes
// about 1e-12 of a unit apart - faces that are flush in the file are then nearly flush, which no operation solves
// (measured: 12 operations of 4 pairs of solids of one file, solved with one unit, refused with two).
// The caller sets it - a power of two, tbUnitOf of the larger of the two sizes - and sets it back to 0.
inline double& tbReadUnit() { static double u = 0; return u; }
inline double tbUnitOf(double size) { return size > 0 && std::isfinite(size) ? std::ldexp(1.0, std::ilogb(size)) : 1.0; }

// ---- The surfaces that the solids of ONE file share (2026-12-10; docs/DESIGN.md, "同じファイルの立体が共有する曲面").
// One unit of length makes a plane with a simple normal the same plane in two solids, and no more than that: a plane
// with any other normal is n . (the rounded point of the file), and the file gives another point of it to each solid;
// a cylinder's axis is the rounded point and a rational direction next to the file's - two points of one axis give two
// parallel lines 1e-12 apart; a cone is rounded at the two ends of its patches, which are as long as the faces of each
// solid; and the reader of tangent edges (step_tb_tangent.hpp) solves the places of its surfaces anew for each solid.
// Two solids of a file - a shaft and its hole - then meet in two surfaces 1e-9 and less apart instead of one, which no
// operation solves (measured on the real parts: 14 pairs of solids of 251, every operation of them refused).
// So whoever reads the solids of one file keeps a list of the exact surfaces of the solids read so far (TbShared, set
// with tbShared(); nobody else has one, and a solid read alone is read as ever). A plane, cylinder, sphere, cone or
// torus of a later solid whose numbers IN THE FILE are those of one surface of the list (within `eps`: tbSharedEps,
// 1e-10 of the unit of the file - a hundred times what the reading rounds a number by, and a tenth of the 1e-9 at
// which two surfaces of a file have counted as two so far; on the real parts the numbers of a shared surface agree
// to 1e-15 in the two solids, but for one cone whose two descriptions are 6.6e-11 apart, 5e-9 of the size of the
// solids: that one stays two surfaces) is not rounded again: the exact surface of the list is taken. That is a choice
// of which exact surface to use, as the rounding is, within the same distance of the file (the surface of the list is itself within the rounding of the numbers of its own solid, and those are the numbers of
// this one within eps). Everything after it is proved for the surfaces used as for any others (tbBuild, ttBuild), and
// a solid that is refused with a surface taken from the list is read again without the list (tbReadShared): what was
// read before is read. Two surfaces of the list within eps of one surface of the file: none is taken.
struct TbSharedSurface {
  int kind = -1;  // 0 plane, 1 cylinder, 2 sphere, 3 cone, 4 torus (as LooseSurface::kind)
  std::array<double, 3> o{{0, 0, 0}}, a{{0, 0, 1}}; double r = 0, r2 = 0, ang = 0;  // the numbers of the file it was made of (a: a unit vector) - what a later surface is known by
  V3 n; Q d;                     // a plane: n . x = d, n along the file's normal (any length)
  V3 c, e3; Q rad, rad2, slope;  // the others. c: the centre of a sphere or torus, a point of the axis of a cylinder or cone; e3: a rational UNIT vector along the file's axis; rad: the radius (a torus: the large one; a cone: at c); rad2: the tube of a torus; slope: of a cone, radius per height along e3
};
struct TbShared {
  std::vector<TbSharedSurface> list;  // the surfaces of the solids read so far
  std::vector<TbSharedSurface> made;  // the surfaces of the description made last (tbSpecOfBrep, ttSpecOfBrep): kept when that solid is read (keep)
  double eps = 0;                     // how far apart two surfaces may be in the file's numbers and be one (a length; directions and angles: 1e-9)
  bool take = true;                   // false: nothing is taken from the list
  int taken = 0;                      // how many surfaces were taken from the list since `taken` was set to 0 (counted once for every description made: only "none" or "some" is told by it)
  bool again = false;                 // tbReadShared, the reading done last: refused with a surface of the list, and read once more without
  static bool near(const TbSharedSurface& A, int kind, const std::array<double, 3>& oB, const std::array<double, 3>& b, double rB, double r2B, double angB, double eps) {
    using namespace steptrim_detail; if (A.kind != kind) return false; const double epsA = 1e-9;
    const D3 d = oB - A.o; const bool par = lenD(crossD(A.a, b)) <= epsA;
    switch (kind) {
      case 0: return par && std::fabs(dotD(d, A.a)) <= eps;
      case 1: return par && lenD(d - A.a * dotD(d, A.a)) <= eps && std::fabs(A.r - rB) <= eps;
      case 2: return lenD(d) <= eps && std::fabs(A.r - rB) <= eps;
      case 3: return par && dotD(A.a, b) > 0 && std::fabs(A.ang - angB) <= epsA && lenD(d - A.a * dotD(d, A.a)) <= eps && std::fabs(A.r + std::tan(A.ang) * dotD(d, A.a) - rB) <= eps;  // (the radius of A at the height of B's point: the tips of two cones are farther apart than their surfaces)
      case 4: return par && lenD(d) <= eps && std::fabs(A.r - rB) <= eps && std::fabs(A.r2 - r2B) <= eps;
      default: return false;
    } }
  // the surface of the list that file surface `ls` is: its index; -1: none; -2: two or more (none is taken)
  int find(const LooseSurface& ls) const {
    if (ls.kind < 0 || ls.kind > 4) return -1; const std::array<double, 3> b = steptrim_detail::unitD(steptrim_detail::arr(ls.a)); int found = -1;
    for (size_t k = 0; k < list.size(); ++k) if (near(list[k], ls.kind, steptrim_detail::arr(ls.o), b, ls.r, ls.r2, ls.ang, eps)) { if (found >= 0) return -2; found = (int)k; }
    return found; }
  // the solid of the description made last is read: its surfaces join the list - those that are no surface of the list already
  void keep() { for (const TbSharedSurface& s : made) { bool have = false; for (const TbSharedSurface& l : list) if (near(l, s.kind, s.o, s.a, s.r, s.r2, s.ang, eps)) have = true; if (!have) list.push_back(s); } made.clear(); }
  static TbSharedSurface of(const LooseSurface& ls) { TbSharedSurface s; s.kind = ls.kind; s.o = steptrim_detail::arr(ls.o); s.a = steptrim_detail::unitD(steptrim_detail::arr(ls.a)); s.r = ls.r; s.r2 = ls.r2; s.ang = ls.ang; return s; }
};
// The looks at what a file says that are no proofs (doubles): "a flat face lies to the left of its bounds" and "a face
// of a sphere does not open over another edge of the sphere" (sphereFaceOverEdge), in both readers. They refuse a
// file sooner and with a reason in the words of the file; what they refuse is refused by tbCheck too (tbFlatProof,
// tbOverlapScope) - the tests read the same files with these switched off (false) to show it.
inline bool& tbFileSieves() { static bool on = true; return on; }
inline TbShared*& tbShared() { static TbShared* p = nullptr; return p; }  // (a global of the reader, as tbReadUnit: set by whoever reads the solids of one file, and set back)
inline double tbSharedEps(double unit) { return 1e-10 * unit; }  // (TbShared::eps for a file read in this unit of length)
// One solid read by `read` (false, or a refusal thrown: not read) with the list of shared surfaces, if there is one:
// refused with a surface taken from the list - once more with nothing taken, which is the reading without a list;
// read - its surfaces join the list.
template <class Read> inline bool tbReadShared(Read&& read) {
  TbShared* const sh = tbShared(); if (!sh) return read();
  struct Back { TbShared* s; ~Back() { s->take = true; s->made.clear(); } } back{sh};
  sh->made.clear(); sh->taken = 0; sh->take = true; sh->again = false; bool ok = false;
  try { ok = read(); } catch (const BoolError& e) { if (e.stage == "internal" || sh->taken == 0) throw; ok = false; }
  if (!ok && sh->taken > 0) { sh->made.clear(); sh->take = false; sh->again = true; sh->taken = 0; ok = read(); }
  if (ok) sh->keep();
  return ok;
}
inline bool tbSpecOfBrep(const LooseBrep& in0, double tol, TbSpec& spec, std::string& why, std::vector<int>* shellOf = nullptr, int layout = 0) {
  using namespace steptb_detail; using namespace steptrim_detail;
  spec = TbSpec(); spec.tol = tol; const size_t nF = in0.faces.size(), nE = in0.edges.size();
  if (nF == 0) { why = "no faces"; return false; }
  // ---- two surfaces of the file that are one surface (a cylinder written once for each of its halves, the plane of
  // two faces side by side) are one surface here: their faces are faces of the first of them. "One surface": the
  // same kind and the same numbers, up to how the file may write one surface in two ways (a plane's normal either
  // way, a cylinder's point anywhere on its axis), within 1e-9 of the size of the solid - the numbers of a file
  // are rounded once anyway (snapQ), and everything after this is proved for the surface that is used.
  LooseBrep work; const LooseBrep* inP = &in0;
  { std::vector<int> faceSurfs; for (const LooseBFace& f : in0.faces) if (f.surf >= 0 && f.surf < (int)in0.surfs.size()) faceSurfs.push_back(f.surf);
    std::sort(faceSurfs.begin(), faceSurfs.end()); faceSurfs.erase(std::unique(faceSurfs.begin(), faceSurfs.end()), faceSurfs.end());
    D3 l{{1e300, 1e300, 1e300}}, h{{-1e300, -1e300, -1e300}}; for (const D3& v : in0.verts) for (size_t k = 0; k < 3; ++k) if (std::isfinite(v[k])) { l[k] = std::min(l[k], v[k]); h[k] = std::max(h[k], v[k]); }
    double size = l[0] <= h[0] ? lenD(h - l) : 0; for (int si : faceSurfs) size = std::max(size, in0.surfs[(size_t)si].r);
    const double eps = 1e-9 * size, epsA = 1e-9;
    auto same = [&](const LooseSurface& A, const LooseSurface& B, bool& flip) {
      flip = false; if (A.kind != B.kind || A.kind < 0 || A.kind > 4) return false;
      const D3 a = unitD(arr(A.a)), b = unitD(arr(B.a)), d = arr(B.o) - arr(A.o); const bool par = lenD(crossD(a, b)) <= epsA;
      switch (A.kind) {
        case 0: if (!par || std::fabs(dotD(d, a)) > eps) return false; flip = dotD(a, b) < 0; return true;
        case 1: return par && lenD(d - a * dotD(d, a)) <= eps && std::fabs(A.r - B.r) <= eps;
        case 2: return lenD(d) <= eps && std::fabs(A.r - B.r) <= eps;
        case 3: { if (!par || dotD(a, b) < 0 || std::fabs(A.ang - B.ang) > epsA) return false; const double tn = std::tan(A.ang); if (!(std::fabs(tn) > 1e-9)) return false;
                  return lenD((arr(B.o) - b * (B.r / tn)) - (arr(A.o) - a * (A.r / tn))) <= eps; }
        default: return par && lenD(d) <= eps && std::fabs(A.r - B.r) <= eps && std::fabs(A.r2 - B.r2) <= eps;
      } };
    std::map<int, std::pair<int, bool>> to;
    for (size_t x = 0; x < faceSurfs.size(); ++x) for (size_t y = 0; y < x; ++y) { if (to.count(faceSurfs[y])) continue; bool flip; if (same(in0.surfs[(size_t)faceSurfs[y]], in0.surfs[(size_t)faceSurfs[x]], flip)) { to[faceSurfs[x]] = {faceSurfs[y], flip}; break; } }
    if (!to.empty()) { work = in0; for (LooseBFace& f : work.faces) { const auto it = to.find(f.surf); if (it != to.end()) { f.surf = it->second.first; if (it->second.second) f.same = !f.same; } } inP = &work; } }
  const LooseBrep& in = *inP;
  // ---- the faces of one surface that meet in an edge are one face (a seam of a closed surface is no edge)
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
    if (a.shell != b.shell) { why = "an edge between two shells"; return false; }
    if (a.surf == b.surf) { if (a.same != b.same) { why = "two faces of one surface with different sides meet in an edge"; return false; } group[(size_t)find(uses[e][0].face)] = find(uses[e][1].face); }
    else keep[e] = 1;
  }
  // ---- the size of the solid
  D3 lo{{1e300, 1e300, 1e300}}, hi{{-1e300, -1e300, -1e300}};
  std::vector<std::vector<D3>> pts(nE);
  for (size_t e = 0; e < nE; ++e) if (!uses[e].empty()) { if (in.edges[e].v0 < 0 || in.edges[e].v1 < 0) { why = "an edge without its vertices"; return false; } pts[e] = tbEdgePoints(in, in.edges[e], 64, 2048); for (const D3& x : pts[e]) for (size_t k = 0; k < 3; ++k) { lo[k] = std::min(lo[k], x[k]); hi[k] = std::max(hi[k], x[k]); } }
  // ---- a flat face lies to the left of its bounds, seen from where it looks: the area its bounds go round, counted
  // along its normal, is positive. (A face that looks the wrong way - or whose bounds run the wrong way - would be the
  // rest of its plane: nothing that bounds a solid. For a curved face tbBuild proves the same from the sides of its
  // patches; the patch of a plane is larger than the solid, and no edge reaches its sides.)
  for (size_t f = 0; f < nF && tbFileSieves(); ++f) { const LooseBFace& fc = in.faces[f]; if (fc.surf < 0 || fc.surf >= (int)in.surfs.size() || in.surfs[(size_t)fc.surf].kind != 0 || fc.loops.empty()) continue;
    D3 A{{0, 0, 0}}; double len = 0; bool whole = true;
    for (const auto& l : fc.loops) { std::vector<D3> poly; for (const LooseUse& u : l) { if (u.edge < 0 || u.edge >= (int)nE || pts[(size_t)u.edge].empty()) { whole = false; break; } std::vector<D3> q = pts[(size_t)u.edge]; if (!u.fwd) std::reverse(q.begin(), q.end()); poly.insert(poly.end(), q.begin(), q.end()); }
      if (!whole) break;
      for (size_t k = 0; k < poly.size(); ++k) { const D3 a = poly[k] - poly[0], b = poly[(k + 1) % poly.size()] - poly[0]; A = A + crossD(a, b) * 0.5; len += lenD(b - a); } }
    if (!whole) continue;  // (an edge that is not there: refused below, with its own reason)
    const double along = dotD(A, unitD(arr(in.surfs[(size_t)fc.surf].a))) * (fc.same ? 1.0 : -1.0);
    if (!(along > 1e-12 * len * len)) { why = "a flat face whose bounds do not run round it to the left (the face looks the wrong way, or its bounds run the wrong way round, or it has no area)"; return false; } }
  // (a face without an edge to another surface - a whole sphere, a whole torus: it is as large as its surface)
  { std::vector<char> hasEdge(nF, 0); for (size_t e = 0; e < nE; ++e) if (keep[e]) for (const Use& u : uses[e]) hasEdge[(size_t)find(u.face)] = 1;
    for (size_t f = 0; f < nF; ++f) { if (hasEdge[(size_t)find((int)f)]) continue; const int si = in.faces[f].surf; if (si < 0 || si >= (int)in.surfs.size()) continue; const LooseSurface& ls = in.surfs[(size_t)si];
      if (ls.kind != 2 && ls.kind != 4) continue; const double R = ls.kind == 2 ? ls.r : ls.r + ls.r2; for (size_t k = 0; k < 3; ++k) { lo[k] = std::min(lo[k], ls.o[k] - R); hi[k] = std::max(hi[k], ls.o[k] + R); } } }
  if (!(lo[0] <= hi[0])) { why = "no edges, and no whole sphere or torus"; return false; }
  const double diag = lenD(hi - lo); const D3 midD = (lo + hi) * 0.5;
  // The lengths of the file (points, radii) as rationals, in the solid's own unit of length: the power of two below
  // its size. snapQ takes the simplest rational within 1e-12 of a number - of a number near 1; a solid a millionth
  // as large had its radii moved by 1e-12 all the same, a millionth of them (measured: the volume of a cylinder of
  // the size 2^-20 was off by 1.4e-6 of itself, of the size 2^-13 by 2.6e-9). In its own unit a solid is read the
  // same in every size: the file times a power of two gives exactly the same rationals times that power.
  // (Directions, weights and angles are numbers without a unit: snapQ as it is.)
  const double lenUnit = tbReadUnit() > 0 ? tbReadUnit() : tbUnitOf(diag); const Q lenUnitQ = Q::fromDouble(lenUnit);  // (the same number as before where no unit is given)
  auto snapL = [&](double x) { return step_detail::snapQ(x / lenUnit) * lenUnitQ; };
  const V3 mid(Q::fromDouble(midD[0]), Q::fromDouble(midD[1]), Q::fromDouble(midD[2]));
  // ---- the surfaces of the solids of the same file read before (TbShared, above): which of them a surface of this solid is
  TbShared* const shared = tbShared(); if (shared) shared->made.clear();
  std::map<int, int> sharedOf;
  auto sharedFor = [&](int si) -> const TbSharedSurface* { if (!shared || !shared->take) return nullptr;
    auto it = sharedOf.find(si); if (it == sharedOf.end()) { it = sharedOf.emplace(si, shared->find(in.surfs[(size_t)si])).first; if (it->second >= 0) ++shared->taken; }
    return it->second >= 0 ? &shared->list[(size_t)it->second] : nullptr; };
  // (a plane of the file: its normal and n . o of its rounded point - or the plane of the list it is, looking the way the file's does)
  auto planeOf = [&](int si, V3& n, Q& d) { const LooseSurface& ls = in.surfs[(size_t)si];
    if (const TbSharedSurface* sh = sharedFor(si)) { const bool against = dotD(sh->a, unitD(arr(ls.a))) < 0; n = against ? sh->n * Q(-1) : sh->n; d = against ? Q(0) - sh->d : sh->d; return; }
    n = V3(step_detail::snapQ(ls.a[0]), step_detail::snapQ(ls.a[1]), step_detail::snapQ(ls.a[2])); d = dot(n, V3(snapL(ls.o[0]), snapL(ls.o[1]), snapL(ls.o[2]))); };
  // ---- vertices where four or more planes meet: the planes must pass through ONE point exactly (tbBuild proves that
  // they do, and refuses the solid when they do not). A file writes its planes in doubles, each rounded on its own, so
  // four of them miss one point by a rounding (measured on real parts: up to 4e-11 of the size of the solid). The
  // planes are put where they do pass through one point. Four ways are tried, and the first one is taken after which
  // every such vertex is one point and no plane has moved by more than 1e-9 of the size of the solid anywhere in the
  // box of the solid (the bound within which two planes of a file are one plane, above - far below the tolerance of
  // reading; what the ways give is exact, the bound is on how far it is from the file):
  //   (0) the directions of the planes as the file has them; their positions d (n . x = d) solved from the linear
  //       equations "plane k passes through the point of the planes a, b, c" of every vertex, exactly; the planes with
  //       the simplest numbers keep the file's d;
  //   (1..3) one after the other, each from what is put already: a vertex with three planes put (in general position)
  //       is their point; a plane with m vertices put (m = 3, 2, 1 for the three ways) is put at once: through three
  //       of them (not on one line); with two, the file's direction turned into the plane through both
  //       (n - (n . u / u . u) u, u from one to the other); with one, the file's direction through it; otherwise the
  //       plane with the simplest numbers is put next, in the same way.
  // A file whose planes do pass through one point at every such vertex is not touched (it is read as it was).
  // Where no way does it, the planes are left as the file has them, and tbBuild refuses the solid (saying by how much
  // the planes miss one point). Nothing here is trusted: tbBuild proves that the planes pass through one point.
  // (2026-12-16) vertices of ONE cone and three or more planes ("a vertex of ONE cone and three or more planes",
  // above): found here; read in the second reading only (coneCornerPass) - below, where the planes are made.
  std::map<int, std::vector<int>> coneVerts; std::map<int, std::set<int>> coneVertSurfs;  // (a cone of the file -> those vertices; such a vertex -> its surfaces)
  if (!tbNoConeCorners()) { std::vector<std::set<int>> at(in.verts.size());
    for (size_t e = 0; e < nE; ++e) if (keep[e]) for (int v : {in.edges[e].v0, in.edges[e].v1}) if (v >= 0 && v < (int)in.verts.size()) for (const Use& u : uses[e]) at[(size_t)v].insert(in.faces[(size_t)u.face].surf);
    for (size_t v = 0; v < at.size(); ++v) { if (at[v].size() < 4) continue; int cone = -1, curved = 0; bool ok = true;
      for (int si : at[v]) { if (si < 0 || si >= (int)in.surfs.size()) { ok = false; break; } const int k = in.surfs[(size_t)si].kind; if (k == 0) continue; ++curved; if (k == 3) cone = si; else ok = false; }
      if (ok && curved == 1 && cone >= 0) { coneVerts[cone].push_back((int)v); coneVertSurfs[(int)v] = at[v]; } }
    if (!coneVerts.empty()) coneCornerSeen() = true; }
  const bool conePass = coneCornerPass() && !coneVerts.empty();
  struct Corner1 { std::vector<int> surfs; bool given = false; V3 X; }; std::vector<Corner1> corners1; bool stage1Bad = false;  // (for the second reading: the vertices of four or more planes and of spheres, as the first stage has them)
  struct ConeMade { V3 o, e3; Q r, k; D3 aD; int group = -1; }; std::map<int, ConeMade> conesMade; std::vector<int> coneOrder;  // (a cone of the file as it is made: its radius at o + t e3 is r + k t; group: the first cone of coneVerts round the same axis)
  std::map<int, std::pair<V3, Q>> planeAt;  // (a plane of the file put elsewhere: n and d)
  std::map<int, Q> sphereRad;  // (a sphere of the file through vertices of planes: the radius it is made with - below)
  { std::vector<std::set<int>> at(in.verts.size());
    for (size_t e = 0; e < nE; ++e) if (keep[e]) for (int v : {in.edges[e].v0, in.edges[e].v1}) if (v >= 0 && v < (int)in.verts.size()) for (const Use& u : uses[e]) at[(size_t)v].insert(in.faces[(size_t)u.face].surf);
    struct RV { std::vector<int> planes; V3 X; bool put = false; bool given = false; };  // given: the point is that of a sphere (below) - the planes are put through it
    std::map<int, int> col; std::vector<int> planes; std::vector<V3> N0; std::vector<Q> D0; std::vector<std::vector<int>> vertsOf; std::vector<RV> rv0;
    auto colOf = [&](int si) { const auto it = col.find(si); if (it != col.end()) return it->second;
      V3 n; Q d; planeOf(si, n, d);
      col[si] = (int)planes.size(); planes.push_back(si); N0.push_back(n); D0.push_back(d); vertsOf.emplace_back(); return (int)planes.size() - 1; };
    for (size_t v = 0; v < at.size(); ++v) {
      if (at[v].size() < 4) continue; bool flat = true; for (int si : at[v]) if (si < 0 || si >= (int)in.surfs.size() || in.surfs[(size_t)si].kind != 0) flat = false; if (!flat) continue;
      RV r; for (int si : at[v]) { const int c = colOf(si); r.planes.push_back(c); vertsOf[(size_t)c].push_back((int)rv0.size()); } rv0.push_back(r); }
    auto dbl = [](const V3& x) { return D3{{x[0].toDouble(), x[1].toDouble(), x[2].toDouble()}}; };
    // (2026-12-12) vertices of ONE sphere and three or more planes: the sphere is given the radius with which it passes
    // through rational points of its circle in the one plane all its vertices share, and those points are the vertices
    // (sphereCornersInPlane, above). Only a rounding is put right, as for four planes: the file's own sphere and planes
    // must pass through one point within 1e-9 of the size of the solid, and the radius and the planes may not move by
    // more. Otherwise the sphere is left as the file has it (and tbBuild refuses the solid, as before).
    { std::map<int, std::vector<int>> ofSphere;  // sphere -> its vertices
      for (size_t v = 0; v < at.size(); ++v) { if (at[v].size() < 4) continue; int sph = -1, curved = 0; bool ok = true;
        for (int si : at[v]) { if (si < 0 || si >= (int)in.surfs.size()) { ok = false; break; } const int k = in.surfs[(size_t)si].kind; if (k == 0) continue; ++curved; if (k == 2) sph = si; else ok = false; }
        if (ok && curved == 1 && sph >= 0) ofSphere[sph].push_back((int)v); }
      for (const auto& kv : ofSphere) { const int si = kv.first; const LooseSurface& ls = in.surfs[(size_t)si];
        std::set<int> base; bool first = true;
        for (int v : kv.second) { std::set<int> pl; for (int sj : at[(size_t)v]) if (sj != si) pl.insert(sj); if (first) { base = pl; first = false; } else { std::set<int> both; for (int sj : base) if (pl.count(sj)) both.insert(sj); base = both; } }
        if (base.empty()) continue;
        const TbSharedSurface* const sh = sharedFor(si); const V3 c = sh ? sh->c : V3(snapL(ls.o[0]), snapL(ls.o[1]), snapL(ls.o[2])); const Q rFile = sh ? sh->rad : snapL(ls.r); Q r = rFile;
        V3 n; Q d; planeOf(*base.begin(), n, d); const D3 cD = dbl(c); const double rD = rFile.toDouble();
        // (doubles: where the file's planes put each vertex, and that the file's surfaces pass through one point there)
        std::vector<D3> want; bool near = true;
        for (int v : kv.second) { D3 p = in.verts[(size_t)v]; std::vector<std::pair<V3, Q>> pls;
          for (int sj : at[(size_t)v]) if (sj != si) { V3 nj; Q dj; planeOf(sj, nj, dj); pls.push_back({nj, dj}); }
          if (!cornerOfPlanesD(pls, p, 1e-9 * diag) || std::fabs(lenD(p - cD) - rD) > 1e-9 * diag || lenD(p - in.verts[(size_t)v]) > tol) near = false;
          want.push_back(p); }
        std::vector<V3> X; if (!near || !sphereCornersInPlane(c, r, n, d, want, X) || std::fabs(r.toDouble() - rD) > 1e-9 * diag) continue;
        for (int v : kv.second) if (tbFileSieves() && sphereFaceOverEdge(in, pts, keep, si, v)) { why = "a vertex of a sphere and planes: a face of the sphere opens over another edge of the sphere there (the face looks the wrong way, or its bounds run the wrong way round)"; return false; }
        if (std::getenv("GEONEL_TBDBG")) std::printf("dbg: file surface %d (a sphere) through %zu vertices of planes, in the plane of file surface %d: its radius %.17g -> %.17g%c", si, X.size(), *base.begin(), rD, r.toDouble(), 10);
        sphereRad[si] = r;
        for (size_t i = 0; i < kv.second.size(); ++i) { RV rv; rv.given = rv.put = true; rv.X = X[i]; for (int sj : at[(size_t)kv.second[i]]) if (sj != si) { const int cl = colOf(sj); rv.planes.push_back(cl); vertsOf[(size_t)cl].push_back((int)rv0.size()); } rv0.push_back(rv); } } }
    bool anyGiven = false; for (const RV& r : rv0) if (r.given) anyGiven = true;
    // the three planes of a vertex that fix its point best (in doubles: a choice; exact: in general position), among those allowed
    auto bestThree = [&](const std::vector<V3>& N, const std::vector<int>& f, int best[3]) {
      best[0] = best[1] = best[2] = -1; double bd = 1e-6;
      for (size_t a = 0; a < f.size(); ++a) for (size_t b = a + 1; b < f.size(); ++b) for (size_t g = b + 1; g < f.size(); ++g) {
        if (isZero(N[(size_t)f[a]]) || isZero(N[(size_t)f[b]]) || isZero(N[(size_t)f[g]])) continue;
        const D3 na = unitD(dbl(N[(size_t)f[a]])), nb = unitD(dbl(N[(size_t)f[b]])), ng = unitD(dbl(N[(size_t)f[g]])); const double d = std::fabs(dotD(na, crossD(nb, ng)));
        if (d > bd && dot(N[(size_t)f[a]], cross(N[(size_t)f[b]], N[(size_t)f[g]])).sign() != 0) { bd = d; best[0] = f[a]; best[1] = f[b]; best[2] = f[g]; } }
      return best[0] >= 0; };
    auto pointOf3 = [&](const std::vector<V3>& N, const std::vector<Q>& D, const int b[3]) { const V3 &na = N[(size_t)b[0]], &nb = N[(size_t)b[1]], &ng = N[(size_t)b[2]]; const Q det = dot(na, cross(nb, ng));
      return (cross(nb, ng) * D[(size_t)b[0]] + cross(ng, na) * D[(size_t)b[1]] + cross(na, nb) * D[(size_t)b[2]]) * (Q(1) / det); };
    // every vertex one point?
    auto meets = [&](const std::vector<V3>& N, const std::vector<Q>& D) { for (const RV& r : rv0) { int b[3]; if (!r.given && !bestThree(N, r.planes, b)) continue; const V3 X = r.given ? r.X : pointOf3(N, D, b); for (int k : r.planes) if (dot(N[(size_t)k], X) != D[(size_t)k]) return false; } return true; };
    auto movedBy = [&](const std::vector<V3>& N, const std::vector<Q>& D) { double worst = 0;
      for (size_t k = 0; k < planes.size(); ++k) { if (N[k][0] == N0[k][0] && N[k][1] == N0[k][1] && N[k][2] == N0[k][2] && D[k] == D0[k]) continue;
        const D3 n0 = dbl(N0[k]), n1 = dbl(N[k]); const double l0 = lenD(n0), l1 = lenD(n1), d0 = D0[k].toDouble(), d1 = D[k].toDouble();
        for (int cn = 0; cn < 8; ++cn) { const D3 x{{(cn & 1) ? hi[0] : lo[0], (cn & 2) ? hi[1] : lo[1], (cn & 4) ? hi[2] : lo[2]}}; worst = std::max(worst, std::fabs((dotD(n1, x) - d1) / l1 - (dotD(n0, x) - d0) / l0)); } }
      return worst; };
    auto weight = [&](int k) { return D0[(size_t)k].str().size() + N0[(size_t)k][0].str().size() + N0[(size_t)k][1].str().size() + N0[(size_t)k][2].str().size(); };
    // way 0: the directions kept, the positions solved
    auto solveD = [&](std::vector<V3>& N, std::vector<Q>& D) {
      N = N0; D = D0; std::vector<std::vector<Q>> rows;
      for (const RV& r : rv0) { int b[3]; if (!bestThree(N, r.planes, b)) continue;
        const V3 &na = N[(size_t)b[0]], &nb = N[(size_t)b[1]], &ng = N[(size_t)b[2]]; const Q det = dot(na, cross(nb, ng));
        const V3 ca = cross(nb, ng) * (Q(1) / det), cb = cross(ng, na) * (Q(1) / det), cg = cross(na, nb) * (Q(1) / det);  // x = ca d_a + cb d_b + cg d_g
        for (int k : r.planes) { if (k == b[0] || k == b[1] || k == b[2]) continue;
          std::vector<Q> row(planes.size(), Q(0)); row[(size_t)b[0]] = dot(N[(size_t)k], ca); row[(size_t)b[1]] = dot(N[(size_t)k], cb); row[(size_t)b[2]] = dot(N[(size_t)k], cg); row[(size_t)k] = row[(size_t)k] - Q(1); rows.push_back(row); } }
      // the planes in order: those to be solved for first (the longest numbers), those that keep the file's last
      std::vector<int> order(planes.size()); for (size_t k = 0; k < order.size(); ++k) order[k] = (int)k;
      std::stable_sort(order.begin(), order.end(), [&](int a, int b) { return weight(a) > weight(b); });
      // (Gauss-Jordan, exact; the pivot of a row: its first plane in that order)
      std::vector<int> pivotOf(rows.size(), -1);
      for (size_t r = 0; r < rows.size(); ++r) {
        int pc = -1; for (int k : order) if (rows[r][(size_t)k].sign() != 0) { pc = k; break; }
        if (pc < 0) continue;
        const Q inv = Q(1) / rows[r][(size_t)pc]; for (Q& x : rows[r]) if (x.sign() != 0) x = x * inv;
        for (size_t q2 = 0; q2 < rows.size(); ++q2) { if (q2 == r || rows[q2][(size_t)pc].sign() == 0) continue; const Q f = rows[q2][(size_t)pc]; for (size_t k = 0; k < planes.size(); ++k) if (rows[r][k].sign() != 0) rows[q2][k] = rows[q2][k] - f * rows[r][k]; }
        pivotOf[r] = pc;
      }
      for (size_t r = 0; r < rows.size(); ++r) { const int pc = pivotOf[r]; if (pc < 0) continue; Q x(0); for (size_t k = 0; k < planes.size(); ++k) if ((int)k != pc && rows[r][k].sign() != 0) x = x - rows[r][k] * D0[k]; D[(size_t)pc] = x; }
    };
    // ways 1..3: one after the other; a plane with `eager` vertices put is put at once
    auto oneByOne = [&](int eager, std::vector<V3>& N, std::vector<Q>& D) {
      N = N0; D = D0; std::vector<RV> rv = rv0; std::vector<char> put(planes.size(), 0);
      auto putPlane = [&](int k) {
        std::vector<int> have; for (int v : vertsOf[(size_t)k]) if (rv[(size_t)v].put) have.push_back(v);
        put[(size_t)k] = 1;
        bool asFile = true; for (int v : have) if (dot(N0[(size_t)k], rv[(size_t)v].X) != D0[(size_t)k]) asFile = false;
        if (asFile) return;
        // (the two vertices farthest apart, and the third farthest from their line: in doubles, a choice. Three that are
        //  all but on one line fix no plane: taken as two.)
        int a = have[0], b = -1, c = -1; double best = 0, span = 0;
        for (int x : have) for (int y : have) { const double d = lenD(dbl(rv[(size_t)x].X) - dbl(rv[(size_t)y].X)); if (d > best && !isZero(rv[(size_t)x].X - rv[(size_t)y].X)) { best = d; a = x; b = y; } }
        span = best;
        if (b >= 0) { best = 1e-3 * span * span; const V3 u = rv[(size_t)b].X - rv[(size_t)a].X; for (int x : have) { const V3 w = cross(u, rv[(size_t)x].X - rv[(size_t)a].X); const double d = lenD(dbl(w)); if (d > best && !isZero(w)) { best = d; c = x; } } }
        const V3& A = rv[(size_t)a].X;
        if (b < 0) { D[(size_t)k] = dot(N0[(size_t)k], A); return; }
        const V3 u = rv[(size_t)b].X - A;
        if (c < 0) { N[(size_t)k] = N0[(size_t)k] - u * (dot(N0[(size_t)k], u) / dot(u, u)); D[(size_t)k] = dot(N[(size_t)k], A); return; }
        V3 n = cross(u, rv[(size_t)c].X - A); const Q nn = dot(n, N0[(size_t)k]); if (nn.sign() == 0) return;  // (at a right angle to the file's plane: left as the file has it)
        n = n * Q::fromDouble(dot(N0[(size_t)k], N0[(size_t)k]).toDouble() / nn.toDouble());  // (as long as the file's normal, and along it: a factor of no more digits than doubles have)
        N[(size_t)k] = n; D[(size_t)k] = dot(n, A);
      };
      for (size_t guard = 0; guard < 4 * (planes.size() + rv.size()) + 8; ++guard) {
        bool progress = false;
        for (RV& r : rv) { if (r.put) continue; std::vector<int> f; for (int k : r.planes) if (put[(size_t)k]) f.push_back(k); int b[3]; if (f.size() < 3 || !bestThree(N, f, b)) continue; r.X = pointOf3(N, D, b); r.put = true; progress = true; }
        if (progress) continue;
        int next = -1, most = -1;
        for (size_t k = 0; k < planes.size(); ++k) { if (put[k]) continue; int have = 0; for (int v : vertsOf[k]) if (rv[(size_t)v].put) ++have;
          const int rank = have >= eager ? 1 : 0;
          if (rank > most || (rank == most && next >= 0 && weight((int)k) < weight(next))) { most = rank; next = (int)k; } }
        if (next < 0) break;
        putPlane(next);
      }
    };
    if (!rv0.empty() && !meets(N0, D0)) {
      const double bound = 1e-9 * diag; bool done = false;
      for (int way = anyGiven ? 1 : 0; way < 4; ++way) {  // (way 0 solves for the positions of planes through no given point)
        std::vector<V3> N; std::vector<Q> D; if (way == 0) solveD(N, D); else oneByOne(4 - way, N, D);
        const bool ok = meets(N, D); const double moved = movedBy(N, D);
        if (std::getenv("GEONEL_TBDBG")) { size_t digits = 0; for (size_t k = 0; k < planes.size(); ++k) digits = std::max(digits, N[k][0].str().size() + N[k][1].str().size() + N[k][2].str().size() + D[k].str().size()); std::printf("dbg: planes through the vertices of four or more: way %d: %s, moved by %.3g of the size at most, %zu digits at most\n", way, ok ? "one point everywhere" : "not one point", moved / diag, digits); }
        if (!ok || !(moved <= bound)) continue;
        for (size_t k = 0; k < planes.size(); ++k) if (!(N[k][0] == N0[k][0] && N[k][1] == N0[k][1] && N[k][2] == N0[k][2] && D[k] == D0[k])) planeAt[planes[k]] = {N[k], D[k]};
        done = true; break;
      }
      if (!done) { sphereRad.clear(); stage1Bad = true; }  // (no way: the spheres as the file has them too)
    }
    if (conePass) for (const RV& r : rv0) { Corner1 c; c.given = r.given; c.X = r.X; for (int k : r.planes) c.surfs.push_back(planes[(size_t)k]); corners1.push_back(c); } }
  // ---- the surfaces
  // (the curved ones first: the rectangle of a plane is made larger than all of them, so that its sides are outside
  //  the solid by tb_detail::frameOutside)
  std::map<int, int> surfNo, normalSign; std::vector<std::vector<PatchD>> SD; std::vector<std::string> sType; double reach = diag; V3 centre = mid; std::vector<D3> axesDone;
  for (int pass = 0; pass < 2; ++pass) {
   if (pass == 1 && conePass) {
     // (2026-12-16, the second reading) Every vertex of one cone and three or more planes is GIVEN a rational point of
     // the cone as it is made, and all the planes of the corners are put again, through the points given
     // (putPlanesThroughCorners - with the vertices of four or more planes and of spheres as the first stage has them).
     // Only a rounding is put right: the file's planes pass through one point within 1e-9 of the size of the solid,
     // the point of the cone is within 1e-9 of the size of that point, and no plane moves by more than 1e-9 of it.
     if (stage1Bad) { why = "a vertex of a cone and planes: the planes of the other vertices of four or more surfaces cannot be put through one point"; return false; }
     PlanePut pp; std::map<int, int> col; std::vector<int> planeOfCol;
     auto colOf = [&](int sj) { const auto it = col.find(sj); if (it != col.end()) return it->second; V3 n; Q d; planeOf(sj, n, d); col[sj] = (int)planeOfCol.size(); planeOfCol.push_back(sj); pp.N0.push_back(n); pp.D0.push_back(d); pp.fixed.push_back(0); return (int)planeOfCol.size() - 1; };
     for (const Corner1& c : corners1) { PlanePut::Corner cn; cn.given = c.given; cn.X = c.X; for (int sj : c.surfs) cn.planes.push_back(colOf(sj)); pp.corners.push_back(cn); }
     std::vector<ConeHeight> heights; std::map<int, ConeFrame> frames; const double bound = 1e-9 * diag;
     for (const auto& kv : coneVerts) { const int si = kv.first; const auto cmIt = conesMade.find(si); if (cmIt == conesMade.end() || cmIt->second.k.sign() == 0) { why = "a vertex of a cone and planes: the cone is not made"; return false; }
       const ConeMade& cm = cmIt->second; const ConeMade& g = conesMade.at(cm.group); const V3 a = g.e3; const Q sg(isZero(cm.e3 - a) ? 1 : -1), hB = dot(cm.o - g.o, a);
       if (!isZero(cm.e3 - a * sg) || !isZero(cm.o - (g.o + a * hB))) throw BoolError("internal", "trimmed B-rep from STEP: two cones round one axis");
       const Q m = cm.k * sg, r0 = cm.r - m * hB;  // (the radius at the height tau above g.o along a: r0 + m tau)
       if (!frames.count(cm.group)) { ConeFrame f; acrossFrame(a, f.e1, f.e2); frames[cm.group] = f; }
       const D3 oD{{g.o[0].toDouble(), g.o[1].toDouble(), g.o[2].toDouble()}}, aD{{a[0].toDouble(), a[1].toDouble(), a[2].toDouble()}};
       for (int v : kv.second) { D3 p = in.verts[(size_t)v]; std::vector<std::pair<V3, Q>> pls; PlanePut::Corner cn; cn.given = true;
         for (int sj : coneVertSurfs.at(v)) if (sj != si) { V3 nj; Q dj; planeOf(sj, nj, dj); pls.push_back({nj, dj}); cn.planes.push_back(colOf(sj)); }
         if (!cornerOfPlanesD(pls, p, bound) || lenD(p - in.verts[(size_t)v]) > tol) { why = "a vertex of a cone and planes: the planes of the file do not pass through one point there (within 1e-9 of the size of the solid), or the vertex of the file is not that point"; return false; }
         const D3 w = p - oD; const double tauD = dotD(w, aD); const D3 flat = w - aD * tauD; if (!(lenD(flat) > bound)) { why = "a vertex of a cone and planes at the tip of the cone"; return false; }
         const Q tau = coneHeightNear(heights, cm.group, tauD, bound, snapL), rho = r0 + m * tau; const V3 u = coneDirNear(frames.at(cm.group), unitD(flat));
         if (rho.sign() <= 0 || dot(u, u) != Q(1) || dot(u, a).sign() != 0) { why = "a vertex of a cone and planes: the cone has no radius there"; return false; }
         cn.X = g.o + a * tau + u * rho;
         { const V3 d = cn.X - cm.o; const Q h = dot(d, cm.e3); const V3 f = d - cm.e3 * h; const Q rh = cm.r + cm.k * h; if (dot(f, f) != rh * rh) throw BoolError("internal", "trimmed B-rep from STEP: the point of a cone"); }
         const double off = lenD(D3{{cn.X[0].toDouble(), cn.X[1].toDouble(), cn.X[2].toDouble()}} - p);
         if (std::getenv("GEONEL_TBDBG")) std::printf("dbg: file vertex %d: a point of the cone (file surface %d) given, %.3g of the size from the point of the planes%c", v, si, off / diag, 10);
         if (off > bound) { char buf[240]; std::snprintf(buf, sizeof buf, "a vertex of a cone and planes: the point of the cone is %.3g of the size of the solid from the point of the planes (only a rounding - 1e-9 - is put right)", off / diag); why = buf; return false; }
         pp.corners.push_back(cn); } }
     std::vector<V3> Np, Xp; std::vector<Q> Dp; double moved = 0; const int way = putPlanesThroughCorners(pp, lo, hi, bound, Np, Dp, Xp, &moved);
     if (std::getenv("GEONEL_TBDBG")) std::printf("dbg: the planes through the points of the cones: way %d, moved by %.3g of the size at most%c", way, moved / diag, 10);
     if (way == -2) { why = "a vertex of a cone and planes: the planes cannot be put through the points of the cone without moving a plane by more than 1e-9 of the size of the solid"; return false; }
     planeAt.clear(); for (size_t k = 0; k < planeOfCol.size(); ++k) if (!(Np[k][0] == pp.N0[k][0] && Np[k][1] == pp.N0[k][1] && Np[k][2] == pp.N0[k][2] && Dp[k] == pp.D0[k])) planeAt[planeOfCol[k]] = {Np[k], Dp[k]};
   }
   if (pass == 1) {
     D3 l2 = lo, h2 = hi;
     for (const auto& S : spec.surfaces) for (const BezierPatch& bp : S) for (const H4& c : bp.h) { const double w = c[3].toDouble(); for (size_t k = 0; k < 3; ++k) { const double x = c[(int)k].toDouble() / w; l2[k] = std::min(l2[k], x); h2[k] = std::max(h2[k], x); } }
     reach = lenD(h2 - l2); const D3 m2 = (l2 + h2) * 0.5; centre = V3(Q::fromDouble(m2[0]), Q::fromDouble(m2[1]), Q::fromDouble(m2[2]));
   }
   for (size_t f = 0; f < nF; ++f) {
    const int si = in.faces[f].surf; if (si < 0 || si >= (int)in.surfs.size()) { why = "a face without a surface"; return false; }
    if (surfNo.count(si) || (in.surfs[(size_t)si].kind == 0) != (pass == 1)) continue;
    const LooseSurface& ls = in.surfs[(size_t)si]; std::vector<BezierPatch> P;
    if (ls.kind == 0) {
      V3 n; Q d; planeOf(si, n, d); if (isZero(n)) { why = "a plane without a normal"; return false; }
      const auto moved = planeAt.find(si); if (moved != planeAt.end()) { n = moved->second.first; d = moved->second.second; }
      P.push_back(tbPlane(n, d, centre, reach, (int)spec.surfaces.size()));
      if (shared) { TbSharedSurface s = TbShared::of(ls); s.n = n; s.d = d; shared->made.push_back(s); }
    } else if (ls.nurbs) {
      const step_detail::Nurbs& nb = *ls.nurbs; const int nu = nb.nu, nv = nb.nv;
      if ((int)nb.xyz.size() != nu * nv) { why = "a B-spline surface without its points"; return false; }
      std::vector<Q> ku, kv, w; std::vector<V3> cp; bool rational = false;
      for (double x : nb.ku) ku.push_back(Q::fromDouble(x)); for (double x : nb.kv) kv.push_back(Q::fromDouble(x));
      for (const auto& x : nb.xyz) cp.push_back(V3(snapL(x[0]), snapL(x[1]), snapL(x[2])));
      for (double x : nb.w) { w.push_back(step_detail::snapQ(x)); if (x != 1) rational = true; }
      if (w.size() != cp.size()) { w.assign(cp.size(), Q(1)); rational = false; }
      auto at = [&](int i, int j) -> size_t { return (size_t)i * (size_t)nv + (size_t)j; };
      auto nearPt = [&](size_t a, size_t b) { double d = 0; for (int k = 0; k < 3; ++k) d = std::max(d, std::fabs((cp[a][k] - cp[b][k]).toDouble())); return d <= 0.01 * tol && std::fabs((w[a] - w[b]).toDouble()) <= 1e-9 * std::fabs(w[a].toDouble()); };
      if (ls.type == "SURFACE_OF_LINEAR_EXTRUSION" && nb.dv == 1 && nv == 2) {
        // as long along the rulings as the edges of its faces reach, and a quarter more at both ends (exactly the same surface)
        const V3 d = cp[at(0, 1)] - cp[at(0, 0)]; const double dd = dot(d, d).toDouble(); double t0 = 1e300, t1 = -1e300;
        const D3 dD{{d[0].toDouble(), d[1].toDouble(), d[2].toDouble()}}, aD{{cp[0][0].toDouble(), cp[0][1].toDouble(), cp[0][2].toDouble()}};
        for (size_t g = 0; g < nF; ++g) if (in.faces[g].surf == si) for (const auto& l : in.faces[g].loops) for (const LooseUse& u : l) for (const D3& x : pts[(size_t)u.edge]) { const double t = dotD(x - aD, dD) / dd; t0 = std::min(t0, t); t1 = std::max(t1, t); }
        if (t0 <= t1) {
          const double pad = 0.25 * (t1 - t0) + 1e-3; const Q q0 = Q::fromDouble(std::floor((t0 - pad) * 64) / 64), q1 = Q::fromDouble(std::ceil((t1 + pad) * 64) / 64);
          for (int i = 0; i < nu; ++i) { const V3 a = cp[at(i, 0)], r = cp[at(i, 1)] - a; cp[at(i, 0)] = a + r * q0; cp[at(i, 1)] = a + r * q1; }
        }
      }
      // (a closed surface: its first and last row of points are the same points; a pole: one point)
      bool noEnd[4] = {false, false, false, false};  // the ends u min, u max, v min, v max of the surface that are none: a seam of a closed surface, a pole
      { bool cu = true, cv = true; for (int j = 0; j < nv; ++j) if (!nearPt(at(0, j), at(nu - 1, j))) cu = false; for (int i = 0; i < nu; ++i) if (!nearPt(at(i, 0), at(i, nv - 1))) cv = false;
        if (cu) for (int j = 0; j < nv; ++j) { cp[at(nu - 1, j)] = cp[at(0, j)]; w[at(nu - 1, j)] = w[at(0, j)]; }
        if (cv) for (int i = 0; i < nu; ++i) { cp[at(i, nv - 1)] = cp[at(i, 0)]; w[at(i, nv - 1)] = w[at(i, 0)]; }
        if (cu) noEnd[0] = noEnd[1] = true; if (cv) noEnd[2] = noEnd[3] = true;
        for (int i : {0, nu - 1}) { bool pole = true; for (int j = 1; j < nv; ++j) if (!nearPt(at(i, 0), at(i, j))) pole = false; if (pole) { noEnd[i == 0 ? 0 : 1] = true; for (int j = 1; j < nv; ++j) cp[at(i, j)] = cp[at(i, 0)]; } }
        for (int j : {0, nv - 1}) { bool pole = true; for (int i = 1; i < nu; ++i) if (!nearPt(at(0, j), at(i, j))) pole = false; if (pole) { noEnd[j == 0 ? 2 : 3] = true; for (int i = 1; i < nu; ++i) cp[at(i, j)] = cp[at(0, j)]; } } }
      try { P = NurbsSurface::make(nb.du, nb.dv, ku, kv, cp, rational ? w : std::vector<Q>()).patches(); }
      catch (const BoolError& e) { why = std::string("a B-spline surface: ") + e.what(); return false; }
      // An edge of the file along an end of the surface - a tube that ends in the plane of its cap, as systems write
      // it: the curve of the two surfaces is a side of the patches there, and no curve inside the patches is found
      // ("no branch of the intersection": 15 solids of the 1,700 measured). There the surface goes on beyond its end:
      // the same polynomials, a quarter of the last patches further (exact - de Casteljau beyond 0 and 1; a rational
      // surface only while its weights stay positive). Only at such an end: every other surface stays as it is.
      if (!P.empty() && !ku.empty() && !kv.empty() && ku.front() < ku.back() && kv.front() < kv.back()) {
        const Q end[4] = {ku.front(), ku.back(), kv.front(), kv.back()}; const double eD[4] = {end[0].toDouble(), end[1].toDouble(), end[2].toDouble(), end[3].toDouble()}; bool ext[4] = {false, false, false, false};
        std::vector<PatchD> D; for (const BezierPatch& bp : P) D.emplace_back(bp);
        for (size_t g = 0; g < nF; ++g) if (in.faces[g].surf == si) for (const auto& l : in.faces[g].loops) for (const LooseUse& u : l) {
          const std::vector<D3>& xs = pts[(size_t)u.edge]; if (xs.size() < 3) continue; size_t cnt[4] = {0, 0, 0, 0};
          // (first three of its points only - the two ends and the middle: an edge that is to lie along an end with ALL
          //  its points has these there too, and the foot of every point of every edge on a surface of many patches
          //  took seconds - 4.8 s of a solid of 18 faces. The same answer: the count below is that of all points.)
          { bool some = false; size_t c3[4] = {0, 0, 0, 0};
            for (size_t q : {(size_t)0, xs.size() / 2, xs.size() - 1}) { const SFoot f = footOn(D, xs[q]); if (f.patch < 0 || f.dist > tol) continue; const BezierPatch& bp = P[(size_t)f.patch];
              const double U = bp.u0.toDouble() + f.u * (bp.u1 - bp.u0).toDouble(), V = bp.v0.toDouble() + f.v * (bp.v1 - bp.v0).toDouble(), su = (U - eD[0]) / (eD[1] - eD[0]), sv = (V - eD[2]) / (eD[3] - eD[2]);
              if (su < 1e-7) ++c3[0]; if (su > 1 - 1e-7) ++c3[1]; if (sv < 1e-7) ++c3[2]; if (sv > 1 - 1e-7) ++c3[3]; }
            for (int k = 0; k < 4; ++k) if (c3[k] == 3 && !noEnd[k] && !ext[k]) some = true;
            if (!some) continue; }
          for (const D3& x : xs) { const SFoot f = footOn(D, x); if (f.patch < 0 || f.dist > tol) continue; const BezierPatch& bp = P[(size_t)f.patch];
            const double U = bp.u0.toDouble() + f.u * (bp.u1 - bp.u0).toDouble(), V = bp.v0.toDouble() + f.v * (bp.v1 - bp.v0).toDouble(), su = (U - eD[0]) / (eD[1] - eD[0]), sv = (V - eD[2]) / (eD[3] - eD[2]);
            if (su < 1e-7) ++cnt[0]; if (su > 1 - 1e-7) ++cnt[1]; if (sv < 1e-7) ++cnt[2]; if (sv > 1 - 1e-7) ++cnt[3]; }
          for (int k = 0; k < 4; ++k) if (cnt[k] == xs.size() && !noEnd[k]) ext[k] = true;
        }
        if (ext[0] || ext[1] || ext[2] || ext[3]) {
          std::vector<BezierPatch> longer; bool good = true;
          for (const BezierPatch& bp : P) {
            Q lo[2] = {Q(0), Q(0)}, hi[2] = {Q(1), Q(1)}; bool any = false;
            if (ext[0] && bp.u0 == end[0]) { lo[0] = Q(BigInt(-1), BigInt(4)); any = true; } if (ext[1] && bp.u1 == end[1]) { hi[0] = Q(BigInt(5), BigInt(4)); any = true; }
            if (ext[2] && bp.v0 == end[2]) { lo[1] = Q(BigInt(-1), BigInt(4)); any = true; } if (ext[3] && bp.v1 == end[3]) { hi[1] = Q(BigInt(5), BigInt(4)); any = true; }
            longer.push_back(any ? tb_detail::partOf(bp, lo, hi) : bp);
            for (const H4& c : longer.back().h) if (c[3].sign() <= 0) good = false;
          }
          if (good) P = std::move(longer);
          if (std::getenv("GEONEL_TBDBG")) std::printf("dbg: file surface %d (B-spline): an edge along its end%s%s%s%s: the surface goes on beyond it%s\n", si, ext[0] ? " u min" : "", ext[1] ? " u max" : "", ext[2] ? " v min" : "", ext[3] ? " v max" : "", good ? "" : " - NOT (a weight would not stay positive)");
        }
      }
    } else if (ls.kind >= 1 && ls.kind <= 4) {
      // A cylinder, cone, sphere or torus of the file, as rational patches. Its axis becomes the third column of a
      // rotation with rational entries (that of a rational quaternion), as near to the file's direction as doubles
      // tell - far below the tolerance of reading; its lengths become the nearest simple rational numbers. The first
      // two columns are turned by an angle of no special kind, so that the seams of the patches lie along nothing.
      // Every further surface round the same direction (either way along it) gets the frame of the first one, turned
      // on by another angle: the seams of two surfaces round one axis - a cylinder and the cone of its chamfer - would
      // otherwise lie in the same half planes through the axis, and the circle between the two would pass through the
      // points where their seams cross. (The angles: 53.13 degrees + n x 90 / the golden ratio - apart for any number.)
      D3 a = unitD(arr(ls.a)); double qd[4]; int nth = 0; bool against = false;
      // (a surface of the list: its exact axis, along the file's - the frame below is then made of it, not of the file's doubles)
      const TbSharedSurface* const sh = sharedFor(si);
      // (the second reading, 2026-12-16: a cone with vertices of planes round the axis of one made before - the two chamfers of a nut - gets that cone's exact axis: its direction, and its point put on that line; a rounding - 1e-9)
      const ConeMade* mate = nullptr; if (conePass && ls.kind == 3 && !sh && coneVerts.count(si)) for (int sj : coneOrder) { const ConeMade& cm = conesMade.at(sj); if (!coneVerts.count(sj) || cm.group != sj) continue; const D3 cD{{cm.o[0].toDouble(), cm.o[1].toDouble(), cm.o[2].toDouble()}}, w = arr(ls.o) - cD; if (lenD(crossD(a, cm.aD)) < 1e-9 && lenD(w - cm.aD * dotD(w, cm.aD)) < 1e-9 * diag) { mate = &cm; break; } }
      const bool axisGiven = (sh && ls.kind != 2) || mate; V3 axisQ; if (mate) axisQ = dotD(mate->aD, a) < 0 ? mate->e3 * Q(-1) : mate->e3; else if (axisGiven) axisQ = dotD(sh->a, a) < 0 ? sh->e3 * Q(-1) : sh->e3;
      double turnC = 2, turnS = 1;
      if (ls.kind == 2 && layout > 0) {  // (a sphere: any direction is its axis)
        D3 u = crossD(a, std::fabs(a[0]) < 0.6 ? D3{{1, 0, 0}} : D3{{0, 1, 0}}); u = unitD(u); const D3 v = crossD(a, u);
        a = unitD(a + u * (0.61 * layout) + v * (0.37 + 0.29 * layout)); }
      for (const D3& b : axesDone) if (lenD(crossD(a, b)) < 1e-6) { if (nth == 0) against = dotD(a, b) < 0; ++nth; }
      axesDone.push_back(a);
      { const D3 f = against ? a * -1.0 : a;  // (the direction of the first surface round this axis)
        if (f[2] > -0.5) { qd[0] = 1 + f[2]; qd[1] = -f[1]; qd[2] = f[0]; qd[3] = 0; } else { qd[0] = -f[1]; qd[1] = 1 - f[2]; qd[2] = 0; qd[3] = f[0]; }
        double c = 2, sn = 1;
        if (nth > 0 || layout > 0) { const double th = std::fmod(53.13010235415598 + nth * 55.62305898749054 + layout * 21.24611797498108, 90.0); c = 64; sn = std::min(61.0, std::max(3.0, std::round(64 * std::tan(th * M_PI / 360)))); }
        const double w = qd[0], x = qd[1], y = qd[2], z = qd[3]; qd[0] = c * w - sn * z; qd[1] = c * x + sn * y; qd[2] = c * y - sn * x; qd[3] = sn * w + c * z; turnC = c; turnS = sn; }  // (first a turn round z)
      Q qq[4]; for (int k = 0; k < 4; ++k) qq[k] = Q::fromDouble(std::round(qd[k] * 1099511627776.0) / 1099511627776.0);
      if (axisGiven) {  // (the same quaternion from the exact unit vector: its third column is that vector exactly)
        const V3 f = against ? axisQ * Q(-1) : axisQ; Q w, x, y, z;
        if ((against ? -a[2] : a[2]) > -0.5) { w = Q(1) + f[2]; x = Q(0) - f[1]; y = f[0]; z = Q(0); } else { w = Q(0) - f[1]; x = Q(1) - f[2]; y = Q(0); z = f[0]; }
        const Q c = Q::fromDouble(turnC), sn = Q::fromDouble(turnS); qq[0] = c * w - sn * z; qq[1] = c * x + sn * y; qq[2] = c * y - sn * x; qq[3] = sn * w + c * z; }
      const Q &w = qq[0], &x = qq[1], &y = qq[2], &z = qq[3], N = w * w + x * x + y * y + z * z, two(2); if (N.sign() == 0) { why = "a surface without an axis"; return false; }
      const Q flip(against ? -1 : 1);  // (the axis the other way along the first surface's: the same e1)
      const V3 e1 = V3(w * w + x * x - y * y - z * z, two * (x * y + w * z), two * (x * z - w * y)) * (Q(1) / N), e2 = V3(two * (x * y - w * z), w * w - x * x + y * y - z * z, two * (y * z + w * x)) * (flip / N),
               e3 = V3(two * (x * z + w * y), two * (y * z - w * x), w * w - x * x - y * y + z * z) * (flip / N);
      { double d = 0; for (int k = 0; k < 3; ++k) d = std::max(d, std::fabs(e3[k].toDouble() - a[(size_t)k])); if (d > 1e-9 || !isZero(cross(e1, e2) - e3)) throw BoolError("internal", "trimmed B-rep from STEP: the frame of a surface"); }
      if (axisGiven && !isZero(e3 - axisQ)) throw BoolError("internal", "trimmed B-rep from STEP: the frame of a shared surface");
      V3 o(snapL(ls.o[0]), snapL(ls.o[1]), snapL(ls.o[2])); const D3 oD = arr(ls.o);
      if (mate) o = mate->o + mate->e3 * dot(o - mate->o, mate->e3);
      Q r = snapL(ls.r), coneSlope(0), torusTube(0);
      // (a surface of the list: its centre; the point of its axis next to the file's point - the patches are as long as ever -; its radius, a cone's there)
      if (sh) { if (ls.kind == 2 || ls.kind == 4) o = sh->c; else o = sh->c + sh->e3 * dot(o - sh->c, sh->e3);
        r = ls.kind == 3 ? sh->rad + sh->slope * dot(o - sh->c, sh->e3) : sh->rad; coneSlope = sh->slope; }
      if (ls.kind == 2) { const auto sr = sphereRad.find(si); if (sr != sphereRad.end()) r = sr->second; }  // (a sphere through vertices of planes: the radius made for it, above)
      if (r.sign() <= 0 && ls.kind != 3) { why = "a surface without a radius"; return false; }
      auto circle = [&](const V3& c, const V3& u, const V3& v, const Q& rad) {
        const long long X[9] = {1, 1, 0, -1, -1, -1, 0, 1, 1}, Y[9] = {0, 1, 1, 1, 0, -1, -1, -1, 0}, W[9] = {1, 1, 2, 2, 4, 4, 8, 8, 16};
        std::vector<V3> cp; std::vector<Q> cw; for (int i = 0; i < 9; ++i) { cp.push_back(c + u * (rad * Q(X[i])) + v * (rad * Q(Y[i]))); cw.push_back(Q(W[i])); }
        std::vector<Q> k; for (int i : {0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4}) k.push_back(Q(i));
        return NurbsCurve::make(2, k, cp, cw); };
      // (how far along the axis the edges of its faces reach)
      double t0 = 1e300, t1 = -1e300;
      for (size_t g = 0; g < nF; ++g) if (in.faces[g].surf == si) for (const auto& l : in.faces[g].loops) for (const LooseUse& u : l) for (const D3& xx : pts[(size_t)u.edge]) { const double t = dotD(xx - oD, a); t0 = std::min(t0, t); t1 = std::max(t1, t); }
      if (!(t0 <= t1)) { if (ls.kind == 1 || ls.kind == 3) { why = "a face without edges on a cylinder or a cone (a surface without end)"; return false; } t0 = t1 = 0; }
      const double unit = std::pow(2.0, std::floor(std::log2(diag)) - 6), pad = 0.25 * (t1 - t0) + 0.02 * diag;
      Q q0 = Q::fromDouble(std::floor((t0 - pad) / unit) * unit), q1 = Q::fromDouble(std::ceil((t1 + pad) / unit) * unit);
      try {
        if (ls.kind == 1) P = extrude(circle(o + e3 * q0, e1, e2, r), e3 * (q1 - q0)).patches();
        else if (ls.kind == 3) {
          const double tn = std::tan(ls.ang); if (!(std::fabs(tn) > 1e-9)) { why = "a cone without an angle"; return false; }
          const double ta = -ls.r / tn; Q rho0 = snapL(ls.r + q0.toDouble() * tn), rho1 = snapL(ls.r + q1.toDouble() * tn);
          Q tip = Q::fromDouble(ta); if (sh) { rho0 = r + coneSlope * q0; rho1 = r + coneSlope * q1; tip = Q(0) - r / coneSlope; }  // (a cone of the list: its radii at the two ends, its own tip)
          if (ta > t0 + 1e-9 * diag && ta < t1 - 1e-9 * diag) { why = "a face on both sides of the tip of a cone"; return false; }
          if (rho0.sign() <= 0 || (layout > 0 && ta <= t0)) { q0 = tip; rho0 = Q(0); }  // (from the tip: a pole)
          if (rho1.sign() <= 0 || (layout > 0 && ta >= t1)) { q1 = tip; rho1 = Q(0); }
          if (q0 < q1) { coneSlope = (rho1 - rho0) / (q1 - q0); r = rho0 - coneSlope * q0; } else coneSlope = Q(0);  // (the cone that is made: its radius at o and per height)
          P = revolve(NurbsCurve::make(1, {Q(0), Q(0), Q(1), Q(1)}, {o + e3 * q0 + e1 * rho0, o + e3 * q1 + e1 * rho1}), o, e3).patches();
          { ConeMade cm; cm.o = o; cm.e3 = e3; cm.r = r; cm.k = coneSlope; cm.aD = D3{{e3[0].toDouble(), e3[1].toDouble(), e3[2].toDouble()}}; cm.group = mate ? mate->group : si; conesMade[si] = cm; coneOrder.push_back(si); }
        } else if (ls.kind == 2) {
          const long long X[5] = {0, 1, 1, 1, 0}, Z[5] = {-1, -1, 0, 1, 1}, W[5] = {1, 1, 2, 2, 4};
          std::vector<V3> cp; std::vector<Q> cw; for (int i = 0; i < 5; ++i) { cp.push_back(o + e1 * (r * Q(X[i])) + e3 * (r * Q(Z[i]))); cw.push_back(Q(W[i])); }
          std::vector<Q> k; for (int i : {0, 0, 0, 1, 1, 2, 2, 2}) k.push_back(Q(i));
          P = revolve(NurbsCurve::make(2, k, cp, cw), o, e3).patches();
        } else {
          const Q r2 = sh ? sh->rad2 : snapL(ls.r2); torusTube = r2; if (!(r2.sign() > 0 && r2 < r)) { why = "a torus that reaches its axis (not yet)"; return false; }
          P = revolve(circle(o + e1 * r, e1, e3, r2), o, e3).patches();
        }
      } catch (const BoolError& e) { why = std::string("a surface of the file: ") + e.what(); return false; }
      if (shared && (ls.kind != 3 || coneSlope.sign() != 0)) { TbSharedSurface s = TbShared::of(ls); s.c = o; s.e3 = e3; s.rad = r; s.rad2 = torusTube; s.slope = coneSlope; shared->made.push_back(s); }
      // (the file's normal looks away from the axis, the centre, the middle of the tube: which way do the patches' normals look?)
      { const PatchD D(P[0]); double X[3], Xu[3], Xv[3]; D.eval(0.37, 0.41, X, Xu, Xv); const D3 n = crossD({Xu[0], Xu[1], Xu[2]}, {Xv[0], Xv[1], Xv[2]}), d = D3{X[0], X[1], X[2]} - oD;
        D3 out = d; if (ls.kind == 1 || ls.kind == 3) out = d - a * dotD(d, a); else if (ls.kind == 4) { const D3 rad = unitD(d - a * dotD(d, a)); out = d - rad * ls.r; }
        normalSign[si] = dotD(n, out) > 0 ? 1 : -1; }
    } else { why = "a surface of the file's own kind " + (ls.type.empty() ? std::string("?") : ls.type) + " (not yet)"; return false; }
    surfNo[si] = (int)spec.surfaces.size(); spec.surfaces.push_back(P); sType.push_back(ls.kind == 0 ? "PLANE" : ls.type.empty() ? "kind " + std::to_string(ls.kind) : ls.type);
    SD.emplace_back(); for (const BezierPatch& bp : P) SD.back().emplace_back(bp);
   }
  }
  // ---- the faces
  std::map<int, int> faceNo;
  for (size_t f = 0; f < nF; ++f) { const int g = find((int)f); if (!faceNo.count(g)) { faceNo[g] = (int)spec.faces.size(); const int sf = in.faces[(size_t)g].surf; spec.faces.push_back({surfNo.at(sf), (in.faces[(size_t)g].same ? 1 : -1) * (normalSign.count(sf) ? normalSign.at(sf) : 1)}); if (shellOf) shellOf->push_back(in.faces[(size_t)g].shell); } }
  auto faceOf = [&](int f) { return faceNo.at(find(f)); };
  // ---- the edges: the file's edges between two vertices where three surfaces meet (a vertex of two surfaces only is none)
  spec.verts = in.verts; const size_t nV = in.verts.size();
  std::vector<std::set<int>> surfAt(nV); std::vector<std::vector<int>> edgesAt(nV);
  for (size_t e = 0; e < nE; ++e) if (keep[e]) for (int v : {in.edges[e].v0, in.edges[e].v1}) { if (v >= (int)nV) { why = "an edge to a vertex that is none"; return false; } for (const Use& u : uses[e]) surfAt[(size_t)v].insert(in.faces[(size_t)u.face].surf); edgesAt[(size_t)v].push_back((int)e); }
  auto passes = [&](int v) { return surfAt[(size_t)v].size() == 2 && edgesAt[(size_t)v].size() == 2; };
  std::vector<char> done(nE, 0);
  for (size_t e0 = 0; e0 < nE; ++e0) {
    if (!keep[e0] || done[e0]) continue;
    // back to where the chain starts (or once round), then along it
    int e = (int)e0, v = in.edges[e0].v0; bool closed = false;
    for (size_t guard = 0; guard <= nE; ++guard) {
      if (!passes(v)) break;
      const int other = edgesAt[(size_t)v][0] == e ? edgesAt[(size_t)v][1] : edgesAt[(size_t)v][0];
      if (other == (int)e0 && guard > 0) { closed = true; break; }
      if (other == e) { closed = true; break; }  // (one edge from the vertex round to itself)
      e = other; v = in.edges[(size_t)e].v0 == v ? in.edges[(size_t)e].v1 : in.edges[(size_t)e].v0;
      if (e == (int)e0) { closed = true; break; }
    }
    if (closed) { e = (int)e0; v = in.edges[e0].v0; }
    // (e, v): the first edge and the vertex it starts in
    TbSpecEdge se; se.v0 = closed ? -1 : v; const int fa = uses[(size_t)e][0].face, fb = uses[(size_t)e][1].face; se.f0 = faceOf(fa); se.f1 = faceOf(fb);
    bool fwdA = true, fwdB = true; D3 probe[3], dir[3]; bool first = true;
    for (size_t guard = 0; guard <= nE; ++guard) {
      if (done[(size_t)e]) { why = "the edges between two faces do not form a chain"; return false; }
      done[(size_t)e] = 1; const LooseEdge& le = in.edges[(size_t)e]; const bool along = le.v0 == v; std::vector<D3> p = pts[(size_t)e]; if (!along) std::reverse(p.begin(), p.end());
      // (the same two faces all along the chain)
      { std::set<int> a{faceOf(uses[(size_t)e][0].face), faceOf(uses[(size_t)e][1].face)}; if (a != std::set<int>{se.f0, se.f1}) { why = "the edges through a vertex of two surfaces lie between different faces"; return false; } }
      if (first) {
        for (const Use& u : uses[(size_t)e]) { const bool f = u.fwd == along; if (faceOf(u.face) == se.f0) fwdA = f; else fwdB = f; }
        const size_t m = p.size(); for (int k = 0; k < 3; ++k) { const size_t i = m * (size_t)(k + 1) / 4; probe[k] = p[i]; dir[k] = unitD(p[std::min(m - 1, i + 1)] - p[i > 0 ? i - 1 : 0]); }
        first = false;
      }
      for (size_t i = se.guide.empty() ? 0 : 1; i < p.size(); ++i) se.guide.push_back(p[i]);
      v = along ? le.v1 : le.v0;
      if (!passes(v)) break;
      const int other = edgesAt[(size_t)v][0] == e ? edgesAt[(size_t)v][1] : edgesAt[(size_t)v][0];
      if (other == e || done[(size_t)other]) break;  // (round)
      e = other;
    }
    se.v1 = closed ? -1 : v;
    if (closed && se.guide.size() > 1) se.guide.pop_back();  // (the first point again)
    if (!closed && se.v0 == se.v1) { why = "an edge from a vertex of three surfaces round to itself (not yet)"; return false; }
    // the side of each face along the edge: the face lies to the left of its own way round, seen from outside
    int side[2] = {0, 0};
    for (int k = 0; k < 3; ++k) {
      const int sA = spec.faces[(size_t)se.f0].first, sB = spec.faces[(size_t)se.f1].first;
      const SFoot a = footOn(SD[(size_t)sA], probe[k]), b = footOn(SD[(size_t)sB], probe[k]);
      if (a.dist > tol || b.dist > tol) {
        char buf[200]; std::snprintf(buf, sizeof buf, " (distances %.2e and %.2e, tolerance %.2e; %s and %s)", a.dist, b.dist, tol, sType[(size_t)sA].c_str(), sType[(size_t)sB].c_str());
        if (std::getenv("GEONEL_TBDBG")) { const LooseEdge& le = in.edges[e0]; const LooseCurve* c = le.curve >= 0 ? &in.curves[(size_t)le.curve] : nullptr; const D3 A = in.verts[(size_t)le.v0], B = in.verts[(size_t)le.v1];
          std::printf("dbg: edge %zu probe %d: curve kind %d deg %d, |A-o| %.9g |B-o| %.9g, A to surfaces %.3g %.3g, B %.3g %.3g, closed %d\n", e0, k, c ? c->kind : -9, c ? c->deg : 0, c ? lenD(A - arr(c->o)) : 0, c ? lenD(B - arr(c->o)) : 0, footOn(SD[(size_t)sA], A).dist, footOn(SD[(size_t)sB], A).dist, footOn(SD[(size_t)sA], B).dist, footOn(SD[(size_t)sB], B).dist, (int)closed); }
        why = std::string("a point of an edge is not on the surfaces of its two faces (within the tolerance)") + buf; return false; }
      const D3 nA = unitD(a.N), nB = unitD(b.N);
      if (lenD(crossD(nA, nB)) < 1e-4) { why = "an edge where its two faces touch (a tangent edge)"; return false; }
      const D3 mA = crossD(nA * (double)spec.faces[(size_t)se.f0].second, dir[k] * (fwdA ? 1.0 : -1.0)), mB = crossD(nB * (double)spec.faces[(size_t)se.f1].second, dir[k] * (fwdB ? 1.0 : -1.0));
      const int s0 = dotD(mA, nB) > 0 ? 1 : -1, s1 = dotD(mB, nA) > 0 ? 1 : -1;
      if (k > 0 && (s0 != side[0] || s1 != side[1])) { why = "along an edge the side of a face changes (the edge touches, or the file's loop is not one)"; return false; }
      side[0] = s0; side[1] = s1;
    }
    se.side0 = side[0]; se.side1 = side[1];
    spec.edges.push_back(std::move(se));
  }
  return true;  // (no edge at all: a solid of whole closed surfaces - tbBuild proves that they have no border)
}

// Solid `in` as a B-rep of trimmed faces, proved (tbBuild). false with the reason when it is not read.
// A solid with voids (several shells): every shell is proved as the boundary it is; that the outer shell bounds a
// positive volume and every void a negative one is checked in doubles (the flux through the faces of each shell).
// NOT proved: that the voids lie inside the outer shell and apart from each other (no more than that two faces of
// any solid from a file do not meet away from their edges).
// Checked in doubles after the proof (the flux through the faces, three ways - tbVolume): the three agree and the
// volume is positive (a solid whose every face looks inward is as closed as the right one).
// Where the solid is refused by tbBuild, the other ways of laying out the patches of its cylinders, cones, spheres and
// tori are tried (tbSpecOfBrep, layout): the reason given is that of the first way.
namespace steptb_detail { inline bool solidOfBrepOnce(const LooseBrep& in, double tol, TbSolid& out, std::string& why, const SsiOptions& opt); }
inline bool tbSolidOfBrep(const LooseBrep& in, double tol, TbSolid& out, std::string& why, const SsiOptions& opt = SsiOptions()) {
  steptb_detail::coneCornerSeen() = false;
  if (steptb_detail::solidOfBrepOnce(in, tol, out, why, opt)) return true;
  // (2026-12-16, refused, and the solid has a vertex of one cone and three or more planes: once more, with a rational
  //  point of the cone given to every such vertex and the planes put through the points - tbSpecOfBrep, coneCornerPass.
  //  A solid read at the first reading is never read this way; the first reason stays.)
  if (!steptb_detail::coneCornerSeen() || steptb_detail::tbNoConeCorners() || steptb_detail::coneCornerPass()) return false;
  struct Pass { Pass() { steptb_detail::coneCornerPass() = true; } ~Pass() { steptb_detail::coneCornerPass() = false; } } pass;
  std::string why2; TbSolid second; if (steptb_detail::solidOfBrepOnce(in, tol, second, why2, opt)) { out = std::move(second); why.clear(); return true; }
  if (std::getenv("GEONEL_TBDBG")) std::printf("dbg: with points of the cones given to the vertices of a cone and planes: %s%c", why2.c_str(), 10);
  return false;
}
inline bool steptb_detail::solidOfBrepOnce(const LooseBrep& in, double tol, TbSolid& out, std::string& why, const SsiOptions& opt) {
  TbSpec spec; std::vector<int> shellOf; bool built = false; std::string first; TbVolume measured;  // (measured: the volume as tbBuild found it - tbVolume(out), not computed twice)
  std::vector<std::vector<BezierPatch>> tried;  // (the surfaces of the way before)
  auto samePatches = [](const std::vector<std::vector<BezierPatch>>& x, const std::vector<std::vector<BezierPatch>>& y) {
    if (x.size() != y.size()) return false;
    for (size_t s = 0; s < x.size(); ++s) { if (x[s].size() != y[s].size()) return false;
      for (size_t p = 0; p < x[s].size(); ++p) { const BezierPatch &a = x[s][p], &b = y[s][p]; if (a.du != b.du || a.dv != b.dv || a.h.size() != b.h.size() || a.u0 != b.u0 || a.u1 != b.u1 || a.v0 != b.v0 || a.v1 != b.v1) return false;
        for (size_t i = 0; i < a.h.size(); ++i) for (int k = 0; k < 4; ++k) if (a.h[i][(size_t)k] != b.h[i][(size_t)k]) return false; } }
    return true; };
  for (int layout = 0; layout < 3 && !built; ++layout) {
    shellOf.clear(); std::string w;
    if (!tbSpecOfBrep(in, tol, spec, w, &shellOf, layout)) { if (layout == 0) first = w; break; }
    // (another way lays out the patches of the cylinders, cones, spheres and tori only: a solid without one has the
    //  same description again, which is refused again for the same reason - not built a second and a third time)
    if (layout > 0 && samePatches(tried, spec.surfaces)) break;
    tried = spec.surfaces;
    try { TbFromFile fromFile; out = tbBuild(spec, opt, nullptr, &measured); built = true; }
    catch (const BoolError& e) { if (std::string(e.stage) == "internal") throw; if (layout == 0) first = e.what(); }
  }
  if (!built) { why = first; return false; }
  int nShell = 0; for (int sh : shellOf) nShell = std::max(nShell, sh + 1);
  if (nShell <= 1) {
    const TbVolume v = measured; const double m = v.mean();
    if (!(m > 0)) { why = "the faces of the solid look inward (its volume is not positive)"; return false; }
    if (!(v.spread() <= 1e-3 * m)) { why = "the faces of the solid do not close up the same way seen along x, y and z (the three fluxes differ)"; return false; }
  } else {
    if (shellOf.size() != out.faces.size()) throw BoolError("internal", "trimmed B-rep from STEP: the shells of the faces");
    double outer = 0;
    for (int sh = 0; sh < nShell; ++sh) {
      TbSolid part = out; part.faces.clear(); for (size_t f = 0; f < out.faces.size(); ++f) if (shellOf[f] == sh) part.faces.push_back(out.faces[f]);
      if (part.faces.empty()) continue;
      const TbVolume v = tbVolume(part); const double m = v.mean();
      if (!(v.spread() <= 1e-3 * std::fabs(m))) { why = "a shell of a solid with voids: its faces do not close up (the three fluxes differ)"; return false; }
      if (sh == 0) { outer = m; if (!(m > 0)) { why = "the outer shell of a solid with voids looks inward"; return false; } }
      else if (!(m < 0) || !(-m < outer)) { why = "a void of a solid looks outward, or is larger than the outer shell"; return false; }
    }
  }
  return true;
}

// The box of a solid of the file as tbSpecOfBrep sees it (doubles; for the tolerance of reading and for choosing
// planes to cut by): the points of its edges, and the whole sphere or torus of a face without an edge to another
// surface. false: nothing to measure.
inline bool tbBoxOfBrep(const LooseBrep& b, double lo[3], double hi[3]) {
  for (int c = 0; c < 3; ++c) { lo[c] = 1e300; hi[c] = -1e300; }
  std::vector<std::vector<int>> surfOf(b.edges.size());
  for (const LooseBFace& fc : b.faces) for (const auto& l : fc.loops) for (const LooseUse& u : l) if (u.edge >= 0 && u.edge < (int)b.edges.size()) surfOf[(size_t)u.edge].push_back(fc.surf);
  for (size_t e = 0; e < b.edges.size(); ++e) { const LooseEdge& E = b.edges[e]; if (surfOf[e].empty() || E.v0 < 0 || E.v1 < 0) continue; for (const auto& x : tbEdgePoints(b, E, 32)) for (size_t c = 0; c < 3; ++c) { lo[c] = std::min(lo[c], x[c]); hi[c] = std::max(hi[c], x[c]); } }
  std::set<int> bounded; for (size_t e = 0; e < b.edges.size(); ++e) if (surfOf[e].size() == 2 && surfOf[e][0] != surfOf[e][1]) { bounded.insert(surfOf[e][0]); bounded.insert(surfOf[e][1]); }
  for (const LooseBFace& fc : b.faces) { if (fc.surf < 0 || fc.surf >= (int)b.surfs.size() || bounded.count(fc.surf)) continue; const LooseSurface& ls = b.surfs[(size_t)fc.surf];
    if (ls.kind != 2 && ls.kind != 4) continue; const double R = ls.kind == 2 ? ls.r : ls.r + ls.r2; for (int c = 0; c < 3; ++c) { lo[c] = std::min(lo[c], ls.o[c] - R); hi[c] = std::max(hi[c], ls.o[c] + R); } }
  return lo[0] <= hi[0];
}

}  // namespace geonel::exact
