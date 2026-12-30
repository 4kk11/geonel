// step_trimmed.hpp — STEP solids with trimmed free-form faces, taken in as "whole solids and a formula" (M6)
//
// A B-rep from a file whose free-form faces are pieces cut out of their surfaces (the result of a Boolean in the
// system that wrote it) cannot be taken in face by face: the kernel's free-form Boolean (nurbs_csg.hpp) works on whole
// solids. But such a B-rep nearly always IS a Boolean of whole solids, and the file still holds them:
//   * its B-spline surfaces, whole, close up to a NURBS solid (with planar caps on their open ends);
//   * its planes bound a convex block (the box that was united or taken away), or each a half-space;
//   * its cylinders and spheres are whole cylinders and balls.
// These are the "primitives". The solid of the file is then { X : formula(bits of X) }, bit i telling whether X is
// inside primitive i - if the primitives tell its inside from its outside. The formula is read off the file: beside
// every edge between faces of two primitives, the four sectors around the edge are in or out of the solid (the edge is
// convex or concave: from the faces' normals and the direction of the loop), and each sector is in or out of every
// primitive. That fills the table of the formula; bits never seen are outside.
//
// Everything up to here is done in doubles and is a guess. What makes the result right is what follows:
//   1. the Boolean of the primitives by the formula is computed by the kernel (evaluate: proved boxes) - a closed solid;
//   2. its edges are compared with the edges of the file: every intersection curve of the result runs along an edge
//      of the file, and every edge of the file between two primitives is covered by one of the result. With that, and
//      the sectors beside every edge as the file has them, the two solids have the same boundary.
// Refused (false, with the reason), never answered wrongly: primitives that do not tell inside from outside, a face on
// a cone or torus, a free-form surface that does not close up with the others, what the Boolean refuses, a result
// whose edges are not the file's.
//
// The result carries what it is made of (MixedSolid::freeform), so it is an operand of the next Boolean.
#pragma once
#include "display.hpp"
#include "ops.hpp"
#include "patch_boolean.hpp"
#include "step.hpp"
#ifndef M_PI  // (not in <cmath> under -std=c++17 with the Windows headers)
#define M_PI 3.14159265358979323846
#endif

namespace geonel::exact {
namespace steptrim_detail {
using D3 = std::array<double, 3>;
inline D3 operator+(const D3& a, const D3& b) { return {a[0] + b[0], a[1] + b[1], a[2] + b[2]}; }
inline D3 operator-(const D3& a, const D3& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
inline D3 operator*(const D3& a, double s) { return {a[0] * s, a[1] * s, a[2] * s}; }
inline double dotD(const D3& a, const D3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
inline D3 crossD(const D3& a, const D3& b) { return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]}; }
inline double lenD(const D3& a) { return std::sqrt(dotD(a, a)); }
inline D3 unitD(const D3& a) { const double l = lenD(a); return l > 0 ? a * (1 / l) : a; }
inline D3 arr(const double* p) { return {p[0], p[1], p[2]}; }

// ---- points of the edges of the file
// n + 1 points of the edge, from its first vertex to its second (on an ellipse: from the point of the ellipse next
// to the first vertex to the point next to the second - the vertices are on the ellipse as closely as the file has them)
// (M: into how many steps a B-spline curve is cut to find the part between the vertices)
inline std::vector<D3> edgePoints(const LooseBrep& in, const LooseEdge& e, int n, int M0 = 512) {
  const D3 A = in.verts[(size_t)e.v0], B = in.verts[(size_t)e.v1]; std::vector<D3> out;
  const LooseCurve* c = e.curve >= 0 && e.curve < (int)in.curves.size() ? &in.curves[(size_t)e.curve] : nullptr;
  if (c && looseEllipse(*c)) return looseEllipseArc(*c, !e.same, A.data(), B.data(), e.v0 == e.v1, n);  // an ellipse: points of the ellipse itself (not A turned round the axis, as below - that is a circle)
  if (c && c->kind == 1) {  // a circle: from A round the axis (the other way when the edge runs against its curve)
    D3 a = unitD(arr(c->a)); if (!e.same) a = a * -1.0; const D3 o = arr(c->o);
    const D3 w0 = (A - o) - a * dotD(A - o, a), w1 = (B - o) - a * dotD(B - o, a); const D3 up = a * dotD(A - o, a);
    double th = std::atan2(dotD(crossD(w0, w1), a), dotD(w0, w1)); if (th < 1e-9) th += 2 * M_PI;
    const D3 side = crossD(a, w0);
    for (int i = 0; i <= n; ++i) { const double t = th * i / n; out.push_back(o + up + w0 * std::cos(t) + side * std::sin(t)); }
    return out;
  }
  if (c && c->kind == 2 && c->deg >= 1) {  // a B-spline curve: its points between the two nearest the vertices
    const int N = (int)c->guide.size(), M = M0; std::vector<D3> s;
    for (int i = 0; i <= M; ++i) {
      const double t = c->knots[(size_t)c->deg] + (c->knots[(size_t)N] - c->knots[(size_t)c->deg]) * i / M; int span; double B8[8];
      step_detail::Nurbs::basis(c->knots, c->deg, N, t, span, B8); double h[4] = {0, 0, 0, 0};
      for (int k = 0; k <= c->deg; ++k) { const size_t j = (size_t)(span - c->deg + k); const double w = c->w.empty() ? 1 : c->w[j]; for (int x = 0; x < 3; ++x) h[x] += B8[k] * w * c->guide[j][(size_t)x]; h[3] += B8[k] * w; }
      s.push_back({h[0] / h[3], h[1] / h[3], h[2] / h[3]});
    }
    auto nearest = [&](const D3& p, bool last) { int b = 0; double bd = 1e300; for (int i = 0; i <= M; ++i) { const double d = lenD(s[(size_t)i] - p); if (d < bd - 1e-12 || (last && d <= bd + 1e-12)) { bd = d; b = i; } } return b; };
    const bool closed = lenD(s.front() - s.back()) < 1e-9 * (1 + lenD(s.front()));
    int i0 = nearest(e.same ? A : B, false), i1 = nearest(e.same ? B : A, true);
    std::vector<D3> path;
    if (i1 > i0) for (int i = i0; i <= i1; ++i) path.push_back(s[(size_t)i]);
    else if (closed) { for (int i = i0; i <= M; ++i) path.push_back(s[(size_t)i]); for (int i = 1; i <= i1; ++i) path.push_back(s[(size_t)i]); }
    if (path.size() >= 2) {
      if (!e.same) std::reverse(path.begin(), path.end());
      for (int i = 0; i <= n; ++i) { const double x = (double)(path.size() - 1) * i / n; const size_t k = std::min(path.size() - 2, (size_t)x); out.push_back(path[k] + (path[k + 1] - path[k]) * (x - (double)k)); }
      return out;
    }
  }
  for (int i = 0; i <= n; ++i) out.push_back(A + (B - A) * ((double)i / n));  // a straight line (or a curve of which nothing is known: put right by the surfaces)
  return out;
}

// ---- the surfaces of the file: the nearest point and the surface's own normal there
struct Foot {
  const LooseSurface* S = nullptr; std::vector<std::array<double, 5>> grid;  // (a B-spline surface: u, v, x, y, z on a grid)
  bool closedU = false, closedV = false;  // (it closes on itself that way round: a step over the end comes in at the start)
  explicit Foot(const LooseSurface& s) : S(&s) {
    if (!s.nurbs) return; const step_detail::Nurbs& nb = *s.nurbs;
    auto params = [](const std::vector<double>& k, int p, int n) { std::vector<double> t; for (int i = p; i < n; ++i) if (k[(size_t)i + 1] > k[(size_t)i]) for (int j = 0; j <= 6; ++j) t.push_back(k[(size_t)i] + (k[(size_t)i + 1] - k[(size_t)i]) * j / 6.0); return t; };
    for (double u : params(nb.ku, nb.du, nb.nu)) for (double v : params(nb.kv, nb.dv, nb.nv)) { double x[3]; nb.eval(u, v, x); grid.push_back({u, v, x[0], x[1], x[2]}); }
    const double u0 = nb.ku[(size_t)nb.du], u1 = nb.ku[(size_t)nb.nu], v0 = nb.kv[(size_t)nb.dv], v1 = nb.kv[(size_t)nb.nv]; double size = 0, gu = 0, gv = 0;
    for (int i = 0; i <= 8; ++i) { double a[3], b[3], c[3], d[3]; const double t = i / 8.0; nb.eval(u0, v0 + (v1 - v0) * t, a); nb.eval(u1, v0 + (v1 - v0) * t, b); nb.eval(u0 + (u1 - u0) * t, v0, c); nb.eval(u0 + (u1 - u0) * t, v1, d);
      gu = std::max(gu, lenD(arr(a) - arr(b))); gv = std::max(gv, lenD(arr(c) - arr(d))); size = std::max(size, std::max(lenD(arr(a) - arr(c)), lenD(arr(b) - arr(d)))); }
    closedU = gu <= 1e-7 * (1 + size); closedV = gv <= 1e-7 * (1 + size);
  }
  bool at(const D3& p, D3& foot, D3& n) const {
    const LooseSurface& s = *S; const D3 o = arr(s.o), a = unitD(arr(s.a));
    if (s.nurbs) {
      const step_detail::Nurbs& nb = *s.nurbs; const double u0 = nb.ku[(size_t)nb.du], u1 = nb.ku[(size_t)nb.nu], v0 = nb.kv[(size_t)nb.dv], v1 = nb.kv[(size_t)nb.nv];
      double u = 0, v = 0, bd = 1e300; for (const auto& g : grid) { const double d = (g[2] - p[0]) * (g[2] - p[0]) + (g[3] - p[1]) * (g[3] - p[1]) + (g[4] - p[2]) * (g[4] - p[2]); if (d < bd) { bd = d; u = g[0]; v = g[1]; } }
      const double hu = 1e-6 * (u1 - u0), hv = 1e-6 * (v1 - v0); D3 x, tu, tv;
      auto frame = [&]() {
        const double ua = std::min(u1, u + hu), ub = std::max(u0, u - hu), va = std::min(v1, v + hv), vb = std::max(v0, v - hv); double q[3], r[3];
        nb.eval(u, v, q); x = arr(q); nb.eval(ua, v, q); nb.eval(ub, v, r); tu = (arr(q) - arr(r)) * (1 / (ua - ub)); nb.eval(u, va, q); nb.eval(u, vb, r); tv = (arr(q) - arr(r)) * (1 / (va - vb));
      };
      for (int it = 0; it < 30; ++it) {
        frame(); const D3 d = p - x; const double a11 = dotD(tu, tu), a12 = dotD(tu, tv), a22 = dotD(tv, tv), b1 = dotD(d, tu), b2 = dotD(d, tv), det = a11 * a22 - a12 * a12;
        if (!(std::fabs(det) > 1e-30)) break;
        const double du = (b1 * a22 - b2 * a12) / det, dv = (a11 * b2 - a12 * b1) / det;
        u += du; v += dv;
        if (closedU) { while (u > u1) u -= u1 - u0; while (u < u0) u += u1 - u0; } else u = std::min(u1, std::max(u0, u));
        if (closedV) { while (v > v1) v -= v1 - v0; while (v < v0) v += v1 - v0; } else v = std::min(v1, std::max(v0, v));
        if (std::fabs(du) < 1e-13 * (u1 - u0) && std::fabs(dv) < 1e-13 * (v1 - v0)) break;
      }
      frame(); foot = x; n = crossD(tu, tv); if (!(lenD(n) > 0)) return false; n = unitD(n); return true;
    }
    if (s.kind == 0) { n = a; foot = p - a * dotD(p - o, a); return true; }
    if (s.kind == 1) { const D3 w = p - o, rad = w - a * dotD(w, a); if (!(lenD(rad) > 0)) return false; n = unitD(rad); foot = o + a * dotD(w, a) + n * s.r; return true; }
    if (s.kind == 2) { const D3 w = p - o; if (!(lenD(w) > 0)) return false; n = unitD(w); foot = o + n * s.r; return true; }
    if (s.kind == 3) {  // a cone: the radius is r + h tan(ang) at the height h above o (the nappe where that is positive)
      const D3 w = p - o; const double h = dotD(w, a); const D3 rad = w - a * h; if (!(lenD(rad) > 0)) return false;
      const double c = std::cos(s.ang), sn = std::sin(s.ang); n = unitD(rad) * c - a * sn; foot = p - n * ((lenD(rad) - s.r - h * std::tan(s.ang)) * c); return true;
    }
    if (s.kind == 4) {  // a torus: r the radius of the circle about the axis, r2 the radius of the tube
      const D3 w = p - o; const D3 rad = w - a * dotD(w, a); if (!(lenD(rad) > 0)) return false;
      const D3 q = o + unitD(rad) * s.r, t = p - q; if (!(lenD(t) > 0)) return false; n = unitD(t); foot = q + n * s.r2; return true;
    }
    return false;
  }
};

// ---- the primitives
struct Prim {
  int kind = 0;  // 0 a NURBS solid, 1 a convex block, 2 a cylinder, 3 a ball, 4 a cone between two planes across its axis, 5 a ring
  double slope = 0, r2 = 0;  // (a cone: the radius is |r + h slope| at the height h above o, for h0 < h < h1. A ring: r2 the radius of its tube)
  NurbsSolid ns; MixedSolid solid;
  std::vector<std::pair<D3, double>> planes;  // (a block: n.x <= d for each)
  D3 o{{0, 0, 0}}, a{{0, 0, 1}}; double r = 0, h0 = 0, h1 = 0;
  std::vector<double> tri;  // (a NURBS solid: its triangles, 9 numbers each)
  struct Corner { D3 n1, n2; double d1, d2, r; D3 o, a; };  // (a block with rounded edges: within r of both planes, the cylinder decides)
  std::vector<Corner> corners;
  bool inside(const D3& x) const {
    if (kind == 1) {
      for (const auto& pl : planes) if (dotD(pl.first, x) > pl.second) return false;
      for (const Corner& c : corners) if (dotD(c.n1, x) > c.d1 - c.r && dotD(c.n2, x) > c.d2 - c.r) { const D3 w = x - c.o; if (lenD(w - c.a * dotD(w, c.a)) > c.r) return false; }
      return true;
    }
    if (kind == 2) { const D3 w = x - o; const double h = dotD(w, a); return h > h0 && h < h1 && lenD(w - a * h) < r; }
    if (kind == 3) return lenD(x - o) < r;
    if (kind == 4) { const D3 w = x - o; const double h = dotD(w, a); return h > h0 && h < h1 && lenD(w - a * h) < std::fabs(r + h * slope); }
    if (kind == 5) { const D3 w = x - o; const double h = dotD(w, a), rho = lenD(w - a * h); return (rho - r) * (rho - r) + h * h < r2 * r2; }
    int in = 0;  // three rays against the triangles, the majority
    for (const D3& d : {D3{0.5377, 0.6312, 0.5589}, D3{-0.6731, 0.2233, 0.7050}, D3{0.1711, -0.9007, 0.3994}}) {
      int hits = 0;
      for (size_t t = 0; t + 9 <= tri.size(); t += 9) {
        const D3 p0{tri[t], tri[t + 1], tri[t + 2]}, e1 = D3{tri[t + 3], tri[t + 4], tri[t + 5]} - p0, e2 = D3{tri[t + 6], tri[t + 7], tri[t + 8]} - p0;
        const D3 h = crossD(d, e2); const double det = dotD(e1, h); if (std::fabs(det) < 1e-300) continue;
        const D3 s = x - p0; const double u = dotD(s, h) / det; if (u < 0 || u > 1) continue;
        const D3 q = crossD(s, e1); const double v = dotD(d, q) / det; if (v < 0 || u + v > 1) continue;
        if (dotD(e2, q) / det > 0) ++hits;
      }
      in += hits & 1;
    }
    return in >= 2;
  }
};
// An open free-form surface - one that a solid was cut with, and that closes up with nothing in the file - as a solid:
// the surface, four walls from its sides straight down to a plane far below it, and that plane (the cap that solidFrom
// puts on the planar loop). "Down": against the coordinate axis nearest the surface's normals; the surface must be seen
// from there without a fold (every sampled normal leans that way). Like a half-space, but bounded by the surface.
// False: no such axis.
inline bool thickSheet(const step_detail::RawSurface& R, const std::vector<D3>& normals, const D3& lo, const D3& hi, double margin, std::vector<NurbsSurface>& out, int nth = 0) {
  D3 avg{0, 0, 0}; for (const D3& n : normals) avg = avg + n; if (normals.empty()) return false;
  size_t ax = 0; for (size_t k = 1; k < 3; ++k) if (std::fabs(avg[k]) > std::fabs(avg[ax])) ax = k;
  const double sg = avg[ax] > 0 ? 1 : -1; for (const D3& n : normals) if (!(n[ax] * sg > 0.1)) return false;
  // the plane: beyond everything on the side the normals point away from
  // (The grid of the plane's level and of the centre the walls lean away from: 1/256 for a solid of the size 1/64 and
  // more, and 1/256 of the power of two at or below its size for a smaller one. It was 1/256 for every solid: under
  // 1/160 or so the level could land above the foot of the solid and the centre outside it, and the file was refused
  // or not according to where the part lay - "does not have the file's edges". Not a coarser grid for the small
  // ones, 1/4 of the size as at 1/64: where the plane and the walls stand decides how the patches are cut, and a
  // sample that is read at the size 1 was refused with it ("a closed curve inside a patch that is too narrow to
  // split"). tests_scale, docs/DECISIONS.md 2026-12-08.)
  int gb = 8; { const double dg = lenD(hi - lo); if (dg > 0 && dg < 1.0 / 64 && std::isfinite(dg)) gb = 8 - (int)std::floor(std::log2(dg)); }
  auto grid = [gb](double x) { return Q::fromDouble(std::ldexp(std::round(std::ldexp(x, gb)), -gb)); };
  const Q level = sg > 0 ? grid(lo[ax] - margin) : grid(hi[ax] + margin);
  // (the walls lean outward a little, each sheet's by its own amount: two surfaces over the same rectangle - a body cut
  // above and below - would have their walls in the same four planes otherwise)
  const Q spread = Q(1) + Q(BigInt(7 + 3 * nth), BigInt(100)); V3 centre(Q(0), Q(0), Q(0));
  for (int k = 0; k < 3; ++k) centre[k] = grid(0.5 * (lo[(size_t)k] + hi[(size_t)k]));
  auto down = [&](const V3& p) { V3 q = centre + (p - centre) * spread; q[(int)ax] = level; return q; };
  const size_t nu = (size_t)R.nu, nv = (size_t)R.nv;
  try {
    out.push_back(NurbsSurface::make(R.du, R.dv, R.ku, R.kv, R.pts, R.w));
    // the four sides, each run the way the boundary of the surface runs (v = 0 forward, u = last forward, v = last
    // backward, u = 0 backward): the walls then all run the same way round, as the caps' patches expect
    for (int side = 0; side < 4; ++side) {
      std::vector<size_t> idx; const bool alongU = side == 0 || side == 2, back = side >= 2;
      if (alongU) for (size_t i = 0; i < nu; ++i) idx.push_back(i * nv + (side == 0 ? 0 : nv - 1));
      else for (size_t j = 0; j < nv; ++j) idx.push_back((side == 1 ? nu - 1 : 0) * nv + j);
      std::vector<Q> kn = alongU ? R.ku : R.kv;
      if (back) { std::reverse(idx.begin(), idx.end()); const Q sum = kn.front() + kn.back(); std::reverse(kn.begin(), kn.end()); for (Q& k : kn) k = sum - k; }
      std::vector<V3> pts; std::vector<Q> w;
      for (size_t k : idx) { pts.push_back(R.pts[k]); pts.push_back(down(R.pts[k])); if (!R.w.empty()) { w.push_back(R.w[k]); w.push_back(R.w[k]); } }
      out.push_back(NurbsSurface::make(alongU ? R.du : R.dv, 1, kn, std::vector<Q>{Q(0), Q(0), Q(1), Q(1)}, pts, w));
    }
  } catch (const BoolError&) { return false; }
  return true;
}
}  // namespace steptrim_detail
}  // namespace geonel::exact
#include "step_cells.hpp"  // (the cells of whole surfaces that the file's loops bound: thickSheetAlong, cellsOfFile)
#include "step_welded.hpp"  // (whole free-form surfaces and the bands of cylinders and cones between them as one solid: weldedSolidOfBrep)
namespace geonel::exact {

namespace steptrim_detail {
// Whole surfaces of a file that end in loops which are not flat - so that no cap closes them (solidFrom) - closed up
// all the same, where the open sides are sides of RULED surfaces (degree 1 across, two rows of control points):
// a chamfer between two curved surfaces (a strip round a hole), the walls of a plate between two curved faces.
// Such a side is where the system that wrote the file cut the surface off at its neighbour; the
// surface itself goes on beyond it, straight, and going on is exact - the new row is (1 + f) row - f other row in
// homogeneous coordinates, the same ruled surface over a longer range. So:
//   * every open row is moved out along the rulings (by the width of its strip; by less where the rulings run
//     together - half of the way to where they would meet at most): the file's edge is then a crossing of two
//     surfaces, found by the Boolean, not an end of one;
//   * a ring (the open rows close up to loops; no other side is open): every loop gets a cone from a point beyond
//     it - one patch for each row, degree 1 from the point to the row. The point: beyond the middle of the loop,
//     the way the rows were moved, 0.6 of the loop's size on, and a little off the middle, so that it lies on no
//     axis and in no plane of symmetry of the part;
//   * open rows with open ends between them (strips that do not close round): refused.
// What is added lies where the cut-off surface never was: whether that is outside the material everywhere, the
// comparison of the rebuilt solid's edges with the file's decides (a guess like the rest). False: not such surfaces.
// (A surface whose knots do not end clamped - a closed one written with knots that run on round - is taken as its
// Bezier pieces put together again, clamped: the same surface, its sides now rows and columns of control points.
// Where its first and its last column then agree within `weld`, they are made one: it closes exactly.)
inline bool closeRuled(const std::vector<step_detail::RawSurface>& in0, double weld, std::vector<step_detail::RawSurface>& out, std::string& why) {
  using step_detail::RawSurface;
  std::vector<RawSurface> S = in0; const size_t n = S.size(); out.clear();
  for (RawSurface& a : S) {
    auto clamped = [](const std::vector<Q>& k, int d) { return k[0] == k[(size_t)d] && k[k.size() - 1] == k[k.size() - 1 - (size_t)d]; };
    if (clamped(a.ku, a.du) && clamped(a.kv, a.dv)) continue;
    try {
      const std::vector<BezierPatch> ps = NurbsSurface::make(a.du, a.dv, a.ku, a.kv, a.pts, a.w).patches(); if (ps.empty()) { why = "a surface without patches"; return false; }
      size_t mv = 1; while (mv < ps.size() && ps[mv].u0 == ps[0].u0) ++mv; const size_t mu = ps.size() / mv; if (mu * mv != ps.size()) { why = "a surface whose patches are no grid"; return false; }
      RawSurface c; c.du = a.du; c.dv = a.dv; c.nu = (int)mu * a.du + 1; c.nv = (int)mv * a.dv + 1; c.pts.assign((size_t)c.nu * (size_t)c.nv, V3(Q(0), Q(0), Q(0))); c.w.assign(c.pts.size(), Q(1));
      auto knots = [](size_t m, int d) { std::vector<Q> k; for (int i = 0; i <= d; ++i) k.push_back(Q(0)); for (size_t x = 1; x < m; ++x) for (int i = 0; i < d; ++i) k.push_back(Q((long long)x)); for (int i = 0; i <= d; ++i) k.push_back(Q((long long)m)); return k; };
      c.ku = knots(mu, a.du); c.kv = knots(mv, a.dv);
      for (size_t x = 0; x < mu; ++x) for (size_t y = 0; y < mv; ++y) { const BezierPatch& q = ps[x * mv + y];
        for (int i = 0; i <= a.du; ++i) for (int j = 0; j <= a.dv; ++j) { const H4& h = q.at(i, j); const size_t at = (x * (size_t)a.du + (size_t)i) * (size_t)c.nv + y * (size_t)a.dv + (size_t)j; c.pts[at] = fromH(h); c.w[at] = h[3]; } }
      if (a.w.empty()) { bool one = true; for (const Q& x : c.w) one = one && x == Q(1); if (one) c.w.clear(); }
      // (closed: the last column is the first, the last row the first)
      auto d3 = [](const V3& v) { return D3{v[0].toDouble(), v[1].toDouble(), v[2].toDouble()}; };
      { bool same = true; const size_t nv = (size_t)c.nv; for (int i = 0; i < c.nu && same; ++i) same = lenD(d3(c.pts[(size_t)i * nv]) - d3(c.pts[(size_t)i * nv + nv - 1])) <= weld && (c.w.empty() || std::fabs((c.w[(size_t)i * nv] - c.w[(size_t)i * nv + nv - 1]).toDouble()) <= 1e-9);
        if (same) for (int i = 0; i < c.nu; ++i) { c.pts[(size_t)i * nv + nv - 1] = c.pts[(size_t)i * nv]; if (!c.w.empty()) c.w[(size_t)i * nv + nv - 1] = c.w[(size_t)i * nv]; } }
      { bool same = true; const size_t nv = (size_t)c.nv, last = (size_t)(c.nu - 1) * nv; for (size_t j = 0; j < nv && same; ++j) same = lenD(d3(c.pts[j]) - d3(c.pts[last + j])) <= weld && (c.w.empty() || std::fabs((c.w[j] - c.w[last + j]).toDouble()) <= 1e-9);
        if (same) for (size_t j = 0; j < nv; ++j) { c.pts[last + j] = c.pts[j]; if (!c.w.empty()) c.w[last + j] = c.w[j]; } }
      a = c;
    } catch (const BoolError& e) { why = std::string("a surface whose knots do not end clamped: ") + e.what(); return false; }
  }
  auto transposed = [](const RawSurface& a) { RawSurface t; t.du = a.dv; t.dv = a.du; t.nu = a.nv; t.nv = a.nu; t.ku = a.kv; t.kv = a.ku; t.pts.resize(a.pts.size()); if (!a.w.empty()) t.w.resize(a.w.size());
    for (int i = 0; i < a.nu; ++i) for (int j = 0; j < a.nv; ++j) { t.pts[(size_t)j * (size_t)a.nu + (size_t)i] = a.pts[(size_t)i * (size_t)a.nv + (size_t)j]; if (!a.w.empty()) t.w[(size_t)j * (size_t)a.nu + (size_t)i] = a.w[(size_t)i * (size_t)a.nv + (size_t)j]; } return t; };
  // the sides: 0, 1 the first and the last row (along v), 2, 3 the first and the last column; free: no other side has its control points
  std::vector<V3> known; auto idOf = [&](const V3& p) { for (size_t i = 0; i < known.size(); ++i) if (isZero(known[i] - p)) return (int)i; known.push_back(p); return (int)known.size() - 1; };
  auto sideIdx = [](const RawSurface& a, int side) { std::vector<size_t> idx; const size_t nu = (size_t)a.nu, nv = (size_t)a.nv;
    if (side < 2) for (size_t j = 0; j < nv; ++j) idx.push_back((side == 0 ? 0 : nu - 1) * nv + j); else for (size_t i = 0; i < nu; ++i) idx.push_back(i * nv + (side == 2 ? 0 : nv - 1)); return idx; };
  auto freeSides = [&](std::vector<std::array<char, 4>>& fr) {
    std::map<std::vector<int>, int> count; std::vector<std::array<std::vector<int>, 4>> keys(n);
    for (size_t k = 0; k < n; ++k) for (int side = 0; side < 4; ++side) { std::vector<int> key; for (size_t i : sideIdx(S[k], side)) key.push_back(idOf(S[k].pts[i])); std::sort(key.begin(), key.end()); keys[k][(size_t)side] = key; if (key.front() != key.back()) ++count[key]; }
    fr.assign(n, std::array<char, 4>{{0, 0, 0, 0}});
    for (size_t k = 0; k < n; ++k) for (int side = 0; side < 4; ++side) { const auto& key = keys[k][(size_t)side]; fr[k][(size_t)side] = key.front() != key.back() && count[key] == 1; }
  };
  std::vector<std::array<char, 4>> fr; freeSides(fr);
  // every surface with its open rows as the sides 0 and 1, ruled across
  for (size_t k = 0; k < n; ++k) {
    const bool u = S[k].du == 1 && S[k].nu == 2, v = S[k].dv == 1 && S[k].nv == 2;
    if (v && (fr[k][2] || fr[k][3]) && !(u && (fr[k][0] || fr[k][1]) && !(fr[k][2] && fr[k][3]))) S[k] = transposed(S[k]);
  }
  known.clear(); freeSides(fr);
  bool ends = false; size_t rows = 0;
  for (size_t k = 0; k < n; ++k) {
    if ((fr[k][0] || fr[k][1]) && !(S[k].du == 1 && S[k].nu == 2)) { why = "an open side that is not flat, on a surface that is not ruled across it"; return false; }
    rows += (size_t)fr[k][0] + (size_t)fr[k][1]; ends = ends || fr[k][2] || fr[k][3];
  }
  if (rows == 0) { why = "no open row of a ruled surface"; return false; }
  auto dv3 = [](const V3& v) { return D3{v[0].toDouble(), v[1].toDouble(), v[2].toDouble()}; };
  auto rowPts = [&](size_t k, int i) { std::vector<D3> r; for (int j = 0; j < S[k].nv; ++j) r.push_back(dv3(S[k].pts[(size_t)i * (size_t)S[k].nv + (size_t)j])); return r; };
  auto sizeOf = [](const std::vector<D3>& r) { D3 lo = r[0], hi = r[0]; for (const D3& x : r) for (size_t c = 0; c < 3; ++c) { lo[c] = std::min(lo[c], x[c]); hi[c] = std::max(hi[c], x[c]); } return lenD(hi - lo); };
  auto middle = [](const std::vector<D3>& r) { D3 c{0, 0, 0}; for (const D3& x : r) c = c + x * (1.0 / (double)r.size()); return c; };
  // how far a row is moved out: by the width of the strip; where the rulings run together that way, half of the way to where they meet at most
  struct Open { size_t k; int i; double f; int loop; };
  std::vector<Open> open;
  for (size_t k = 0; k < n; ++k) for (int i = 0; i < 2; ++i) if (fr[k][(size_t)i]) {
    const double a = sizeOf(rowPts(k, i)), b = sizeOf(rowPts(k, 1 - i)); double f = 1;
    if (a < b) f = std::min(1.0, 0.5 * a / (b - a));
    open.push_back(Open{k, i, f, (int)open.size()});
  }
  // the loops of open rows (rows that share an end)
  { std::function<int(int)> find = [&](int x) { return open[(size_t)x].loop == x ? x : open[(size_t)x].loop = find(open[(size_t)x].loop); };
    auto endIds = [&](const Open& o) { const size_t nv = (size_t)S[o.k].nv, base = (size_t)o.i * nv; return std::array<int, 2>{idOf(S[o.k].pts[base]), idOf(S[o.k].pts[base + nv - 1])}; };
    for (size_t a = 0; a < open.size(); ++a) for (size_t b = a + 1; b < open.size(); ++b) { const auto x = endIds(open[a]), y = endIds(open[b]); if (x[0] == y[0] || x[0] == y[1] || x[1] == y[0] || x[1] == y[1]) open[(size_t)find((int)a)].loop = find((int)b); }
    for (size_t a = 0; a < open.size(); ++a) open[a].loop = find((int)a);
    if (!ends) for (size_t a = 0; a < open.size(); ++a) for (size_t b = 0; b < open.size(); ++b) if (open[a].loop == open[b].loop) open[a].f = std::min(open[a].f, open[b].f);  // (a ring: the rows of a loop move together) (twice over: the least of all)
    if (!ends) for (size_t a = 0; a < open.size(); ++a) for (size_t b = 0; b < open.size(); ++b) if (open[a].loop == open[b].loop) open[a].f = std::min(open[a].f, open[b].f);
  }
  // ---- the rows moved out (from the rows as the file has them: a strip open on both sides moves both)
  auto grid = [](double x, double unit) { int e; std::frexp(unit, &e); return Q::fromDouble(std::ldexp(std::round(std::ldexp(x, 20 - e)), e - 20)); };
  std::vector<RawSurface> T = S;
  for (const Open& o : open) {
    const size_t nv = (size_t)S[o.k].nv; const Q f = grid(o.f, 1.0);
    for (size_t j = 0; j < nv; ++j) {
      const size_t a = (size_t)o.i * nv + j, b = (size_t)(1 - o.i) * nv + j; const Q wa = S[o.k].w.empty() ? Q(1) : S[o.k].w[a], wb = S[o.k].w.empty() ? Q(1) : S[o.k].w[b];
      const Q w = (Q(1) + f) * wa - f * wb; if (!(w.sign() > 0)) { why = "a ruled surface whose weights do not let it go on beyond its open side"; return false; }
      T[o.k].pts[a] = (S[o.k].pts[a] * ((Q(1) + f) * wa) - S[o.k].pts[b] * (f * wb)) * (Q(1) / w); if (!T[o.k].w.empty()) T[o.k].w[a] = w;
    }
  }
  out = T;
  auto rowOf = [&](const Open& o, std::vector<V3>& pts, std::vector<Q>& w) { const size_t nv = (size_t)T[o.k].nv; pts.clear(); w.clear(); for (size_t j = 0; j < nv; ++j) { pts.push_back(T[o.k].pts[(size_t)o.i * nv + j]); w.push_back(T[o.k].w.empty() ? Q(1) : T[o.k].w[(size_t)o.i * nv + j]); } };
  auto strip = [&](const std::vector<V3>& p0, const std::vector<Q>& w0, const std::vector<V3>& p1, const std::vector<Q>& w1, int deg, const std::vector<Q>& kn) {
    RawSurface R; R.du = 1; R.nu = 2; R.ku = {Q(0), Q(0), Q(1), Q(1)}; R.dv = deg; R.nv = (int)p0.size(); R.kv = kn; R.pts = p0; R.pts.insert(R.pts.end(), p1.begin(), p1.end());
    bool rational = false; for (const Q& x : w0) if (x != Q(1)) rational = true; for (const Q& x : w1) if (x != Q(1)) rational = true;
    if (rational) { R.w = w0; R.w.insert(R.w.end(), w1.begin(), w1.end()); }
    return R;
  };
  if (!ends) {
    // ---- a ring: a cone over every loop
    std::set<int> loops; for (const Open& o : open) loops.insert(o.loop);
    for (int L : loops) {
      std::vector<D3> all; D3 way{0, 0, 0};
      for (const Open& o : open) if (o.loop == L) { std::vector<V3> p; std::vector<Q> w; rowOf(o, p, w); std::vector<D3> moved; for (const V3& x : p) moved.push_back(dv3(x)); all.insert(all.end(), moved.begin(), moved.end()); way = way + (middle(moved) - middle(rowPts(o.k, 1 - o.i))); }
      const D3 c = middle(all); double rho = 0; for (const D3& x : all) rho = std::max(rho, lenD(x - c));
      if (!(rho > 0) || !(lenD(way) > 0)) { why = "a loop of open rows without size"; return false; }
      const D3 at = c + unitD(way) * (0.6 * rho) + D3{0.0131, -0.0077, 0.0113} * rho; const V3 apex(grid(at[0], rho), grid(at[1], rho), grid(at[2], rho));
      for (const Open& o : open) if (o.loop == L) { std::vector<V3> p; std::vector<Q> w; rowOf(o, p, w); out.push_back(strip(std::vector<V3>(p.size(), apex), w, p, w, T[o.k].dv, T[o.k].kv)); }
    }
    return true;
  }
  // ---- open rows with open ends between them (strips that do not close round: the flanks of a thread). Not closed
  // up. (Measured 2026-12-07, docs/DECISIONS.md: a strip across from one moved row to the other and a bilinear patch
  // on each end do close them, but of the 11 such solids of the real-model corpus none is read - the Boolean of the
  // whole solids refuses or runs out of its time.)
  why = "ruled surfaces with open rows and open ends between them (strips that do not close round, as the flanks of a thread): not closed up (not yet)"; return false;
}
// a unit vector with rational components within 1e-10 of a (by the stereographic map, whose parameters are made simple rationals)
inline V3 rationalUnitNear(const D3& a0) {
  const D3 a = unitD(a0); size_t k = 0; for (size_t x = 1; x < 3; ++x) if (std::fabs(a[x]) > std::fabs(a[k])) k = x; const size_t i2 = (k + 1) % 3, j2 = (k + 2) % 3; const double sg = a[k] > 0 ? 1 : -1;
  const Q S2 = heal_detail::simplestNear(a[i2] / (1 + sg * a[k]), 1e-10), T2 = heal_detail::simplestNear(a[j2] / (1 + sg * a[k]), 1e-10), den = Q(1) + S2 * S2 + T2 * T2; V3 u(Q(0), Q(0), Q(0));
  u[(int)i2] = Q(2) * S2 / den; u[(int)j2] = Q(2) * T2 / den; u[(int)k] = (Q(1) - S2 * S2 - T2 * T2) / den * Q(sg > 0 ? 1 : -1); return u;
}
// The cone or the torus S of the file (surface si) as a whole solid of the kernel: a straight profile, or a circle,
// turned round the axis (solidOfRevolution: rational quadratic patches, exact).
//   * a cone: the nappe the file's faces lie on, between two planes across the axis beyond the model (as a cylinder
//     is made as long as the model), or from its apex where the model reaches past it. Its numbers - a point of the
//     axis, the radius there, the slope - simple rationals within a quarter of the tolerance over the model.
//   * a torus: the ring, the radius of its tube smaller than that of its circle (a torus that crosses its own axis is
//     refused).
// The seam is put where nothing else is likely to be (patch_detail::turnedAbout). False, with the reason: no such solid.
inline bool roundPrim(const LooseBrep& in, const LooseSurface& S, int si, double tol, const D3& lo, const D3& hi, double diag, int nth, Prim& P, std::string& why) {
  using heal_detail::simplestNear;
  auto toDv = [](const V3& v) { return D3{v[0].toDouble(), v[1].toDouble(), v[2].toDouble()}; };
  try {
    const V3 a = rationalUnitNear(arr(S.a)); V3 e1; if (!patch_detail::unitAcross(a, e1)) { why = "a cone or torus whose axis has no rational frame"; return false; }
    e1 = patch_detail::turnedAbout(e1, cross(a, e1));
    const V3 c(simplestNear(S.o[0], 0.25 * tol), simplestNear(S.o[1], 0.25 * tol), simplestNear(S.o[2], 0.25 * tol)); const D3 cd = toDv(c), ad = toDv(a);
    if (S.kind == 4) {
      const Q R = simplestNear(S.r, 0.25 * tol), r = simplestNear(S.r2, 0.25 * tol);
      if (!(r.sign() > 0 && r < R)) { why = "a torus that crosses its own axis next to trimmed free-form faces (not yet)"; return false; }
      P.ns = solidOfRevolution(patch_detail::circleCurve(c + e1 * R, e1, a, r), c, a);
      P.o = cd; P.a = ad; P.r = R.toDouble(); P.r2 = r.toDouble();
    } else {
      if (!(S.ang > 1e-6 && S.ang < M_PI / 2 - 1e-6) || !(S.r >= 0)) { why = "a cone whose angle is not between 0 and a quarter turn"; return false; }
      // the heights of the model along the axis (above c), and of the file's faces on this cone
      double ha = 1e300, hb = -1e300, fa = 1e300, fb = -1e300;
      for (int k = 0; k < 8; ++k) { const D3 x{(k & 1) ? hi[0] : lo[0], (k & 2) ? hi[1] : lo[1], (k & 4) ? hi[2] : lo[2]}; const double h = dotD(x - cd, ad); ha = std::min(ha, h); hb = std::max(hb, h); }
      for (const LooseBFace& f : in.faces) if (f.surf == si) for (const auto& l : f.loops) for (const LooseUse& u : l) for (const D3& x : edgePoints(in, in.edges[(size_t)u.edge], 16)) { const double h = dotD(x - cd, ad); fa = std::min(fa, h); fb = std::max(fb, h); }
      const Q r = simplestNear(S.r, 0.25 * tol), t = simplestNear(std::tan(S.ang), 0.25 * tol / std::max(diag, 1e-300));
      if (!(t.sign() > 0)) { why = "a cone without a slope"; return false; }
      const double apex = -(r / t).toDouble();  // (the height of the apex)
      if (!(fa <= fb)) { why = "a cone without an edge"; return false; }
      const bool upper = 0.5 * (fa + fb) > apex;  // (the nappe of the faces)
      if (upper ? fa < apex - 10 * tol : fb > apex + 10 * tol) { why = "faces on both nappes of a cone"; return false; }
      const double mg = diag * (0.05 + 0.013 * (double)nth);
      Q h0 = simplestNear(ha - mg, 0.1 * mg), h1 = simplestNear(hb + mg, 0.1 * mg); const Q hv = Q(0) - r / t;
      if (upper) { if (h0 < hv) h0 = hv; } else { if (hv < h1) h1 = hv; }
      if (!(h0 < h1)) { why = "a cone that ends outside the model"; return false; }
      auto at = [&](const Q& h) { Q rad = r + h * t; if (rad.sign() < 0) rad = Q(0) - rad; return c + a * h + e1 * rad; };
      P.ns = solidOfRevolution(NurbsCurve::make(1, std::vector<Q>{Q(0), Q(0), Q(1), Q(1)}, std::vector<V3>{at(h0), at(h1)}), c, a);
      P.o = cd; P.a = ad; P.r = r.toDouble(); P.slope = t.toDouble(); P.h0 = h0.toDouble(); P.h1 = h1.toDouble();
    }
    const NTopo tp = analyze(P.ns); if (!tp.closed || !tp.oriented) { why = "a cone or torus of the file that does not close up"; return false; }
  } catch (const BoolError& e) { why = std::string("a cone or torus of the file: ") + e.what(); return false; }
  return true;
}
// Is the plane `si` of the file the cap c of the whole solid - or a plane that only lies in the cap's plane and cuts
// the solid somewhere else (a bent tube cut by the plane of its own end: 00000500 of the real-model corpus)? It is the
// cap when every edge of every face of the file on it runs along the cap's rim. (Doubles: which primitive a plane
// belongs to is a guess like the rest; the comparison of the rebuilt solid's edges with the file's decides.)
inline bool capFaces(const LooseBrep& in, const NurbsSolid& ns, const NurbsSolid::Cap& c, int si, double delta) {
  std::vector<D3> rim;
  for (const auto& [pi, k] : c.edges) {
    const std::vector<H4> cv = nsolid_detail::side(ns.patches[(size_t)pi], k);
    for (int j = 0; j <= 64; ++j) { nsolid_detail::D3 X, dX; nsolid_detail::curveAt(cv, j / 64.0, X, dX); rim.push_back(D3{X.x, X.y, X.z}); }
  }
  double step = 0; for (size_t i = 0; i + 1 < rim.size(); ++i) if ((i + 1) % 65 != 0) step = std::max(step, lenD(rim[i + 1] - rim[i]));
  for (const LooseBFace& f : in.faces) {
    if (f.surf != si) continue;
    for (const auto& l : f.loops) for (const LooseUse& u : l) for (const D3& x : edgePoints(in, in.edges[(size_t)u.edge], 16)) {
      bool near = false; for (const D3& y : rim) if (lenD(x - y) <= delta + 0.5 * step) { near = true; break; }
      if (!near) return false;
    }
  }
  return true;
}
// (closeBlocks: a block of the file's planes that is open on a side - a plane of it has no face in the file - is closed
// just beyond the faces the file shows on its planes. Right when the block is material by itself (a box united with
// the rest: what is cut off was hidden inside the other solids), wrong when it cuts (a box intersected with the
// rest); which, the comparison of the edges tells. Tried second.)
// (cutPlanes: a plane of the file counts as the cap of a whole solid only when the file's faces on it end at the cap's
// rim (capFaces); any other plane in the plane of a cap is a plane the solid was cut with - a half-space, a whole solid
// of its own in the formula. And the blocks of the file's planes are laid out in a unit that follows the size of the
// solid - as splitByPlane does it for a small solid with faces on patches (ops.hpp, docs/DECISIONS.md 2026-12-07): with
// the unit 1 a part of a few centimetres in a file in metres gets a block hundreds of times its size, and the way
// through boxes refuses the section, a speck in the block's face. Tried only where the file's faces proved to be a
// part of the one whole solid, so that every solid read without it is read as before. docs/DESIGN.md, "切り取られた
// 自由曲面の面".)
// (round: a face on a cone or on a torus is taken as a face of the whole cone - between two planes across its axis,
// beyond the model on both sides, or from its apex - or of the whole ring: two more kinds of whole solids, exact
// (rational quadratic patches, a profile turned round the axis). Without it such a file is refused at once, as it
// always was. docs/DECISIONS.md, 2026-12-07, the cones and rings.)
// (ruled: whole surfaces whose open ends are not flat are closed up along their rulings, where they are ruled
// (closeRuled above). Tried only where the reader refused for such an end.)
inline bool trimmedSolidOfBrepWith(const LooseBrep& in, double tol, MixedSolid& out, std::string& why, bool closeBlocks, bool cutPlanes = false, bool round = false, bool ruled = false, bool cells = false) {
  // (cells: not a formula in the whole solids, but the cells of their boundaries that the file's loops bound - step_cells.hpp)
  const bool smallBlocks = cutPlanes || round || ruled || cells;  // (the new ways: blocks in the size of the solid, as with cutPlanes)
  using heal_detail::simplestNear;
  const size_t NS = in.surfs.size();
  for (const LooseBFace& f : in.faces) {
    if (f.surf < 0 || f.surf >= (int)NS) { why = "a face without a surface"; return false; }
    const LooseSurface& S = in.surfs[(size_t)f.surf];
    if (!S.nurbs && (S.kind < 0 || S.kind > (round ? 4 : 2))) { why = "a face on a surface of the kind " + S.type + " next to trimmed free-form faces (not yet)"; return false; }
    for (const auto& l : f.loops) for (const LooseUse& u : l) if (u.edge < 0 || u.edge >= (int)in.edges.size() || in.edges[(size_t)u.edge].v0 < 0 || in.edges[(size_t)u.edge].v1 < 0) { why = "a loop with an unknown edge"; return false; }
  }
  if (in.verts.empty()) { why = "no vertex"; return false; }
  D3 lo = in.verts[0], hi = in.verts[0];
  auto grow = [&](const D3& x) { for (int k = 0; k < 3; ++k) { lo[(size_t)k] = std::min(lo[(size_t)k], x[(size_t)k]); hi[(size_t)k] = std::max(hi[(size_t)k], x[(size_t)k]); } };
  for (const D3& v : in.verts) grow(v);
  for (const LooseSurface& S : in.surfs) if (S.nurbs) for (const auto& x : S.nurbs->xyz) grow(x);
  for (const LooseBFace& f : in.faces) { const LooseSurface& S = in.surfs[(size_t)f.surf]; if (!S.nurbs && S.kind == 2) { grow(arr(S.o) + D3{S.r, S.r, S.r}); grow(arr(S.o) - D3{S.r, S.r, S.r}); } }  // (a ball reaches beyond its edges)
  for (const LooseBFace& f : in.faces) { const LooseSurface& S = in.surfs[(size_t)f.surf]; if (!S.nurbs && S.kind == 4) { const double e = std::fabs(S.r) + std::fabs(S.r2); grow(arr(S.o) + D3{e, e, e}); grow(arr(S.o) - D3{e, e, e}); } }  // (and a ring)
  std::vector<char> usedSurf(NS, 0); for (const LooseBFace& f : in.faces) usedSurf[(size_t)f.surf] = 1;
  // A sphere written as a B-spline surface (Rhino writes every sphere so) is taken as the sphere it is: a ball of
  // the kernel, whose seams and poles the kernel puts where it likes - not where the file has them, on the planes
  // through its centre along the axes, where a cap or a box face through the centre would run along them.
  std::vector<LooseSurface> ball(NS); std::vector<char> isBall(NS, 0);
  for (size_t si = 0; si < NS; ++si) {
    if (!usedSurf[si] || !in.surfs[si].nurbs || in.surfs[si].pts.empty()) continue;
    LooseSurface c = in.surfs[si]; bool flip = false;
    if (!step_detail::recognize(c, 0.5 * tol, flip)) continue;
    if (c.kind == 2) { ball[si] = c; isBall[si] = 1; grow(arr(c.o) + D3{c.r, c.r, c.r}); grow(arr(c.o) - D3{c.r, c.r, c.r}); }
  }
  // A rounded edge: a cylinder (written as one, or as a B-spline strip - Rhino) that touches two planes of the file
  // along its length. It is no solid by itself that helps - the whole cylinder touches the planes, which the way through
  // boxes refuses, and does not tell the rounded corner from the middle of the block. It goes into the block of its
  // planes: the block with that edge rounded, one solid (below).
  std::vector<char> isFillet(NS, 0); std::vector<LooseSurface> filletS(NS);
  for (size_t si = 0; si < NS; ++si) {
    if (!usedSurf[si] || isBall[si]) continue; LooseSurface c = in.surfs[si]; bool flip = false;
    if (c.nurbs) { if (c.pts.empty() || !step_detail::recognize(c, 0.5 * tol, flip) || c.kind != 1) continue; } else if (c.kind != 1) continue;
    const D3 a = unitD(arr(c.a)), o = arr(c.o); int touching = 0;
    for (size_t pj = 0; pj < NS; ++pj) { const LooseSurface& Pl = in.surfs[pj]; if (!usedSurf[pj] || Pl.nurbs || Pl.kind != 0) continue; const D3 n = unitD(arr(Pl.a));
      if (std::fabs(dotD(n, a)) < 1e-7 && std::fabs(std::fabs(dotD(n, o - arr(Pl.o))) - c.r) <= 10 * tol) ++touching; }
    if (touching >= 2) { isFillet[si] = 1; filletS[si] = c; }
  }
  const D3 mid = (lo + hi) * 0.5; const double diag = lenD(hi - lo); if (!(diag > 0)) { why = "a solid without size"; return false; }

  std::vector<Prim> prims; std::vector<int> primOf(NS, -1);
  // (cutPlanes) a plane of the file that lies in the plane of a whole solid's cap and is not that cap: the cap's own
  // exact plane. The block of such a plane gets exactly that plane - a plane made again from the file's doubles would
  // lie beside the cap by a rounding, two faces that nearly touch, and the way through boxes refuses those.
  std::map<size_t, std::pair<V3, Q>> capPlaneOf;
  // ---- the B-spline surfaces, whole: one NURBS solid (control points of different surfaces within tol are one point)
  // (a system that cut the surfaces may have written them again a little off - Rhino: by a few 1e-6 at the seam of a
  // closed surface. Where they do not close up, the welding is tried again more widely, up to 1e-5 of the solid's size.)
  std::string whyWhole;
  for (double weld = tol; prims.empty(); weld *= 10) {
    if (weld > std::max(tol, 1e-5 * diag)) { why = whyWhole; return false; }
    std::vector<NurbsSurface> surfaces; std::vector<step_detail::RawSurface> raw; std::vector<int> which; std::vector<std::pair<int, int>> twice;  // twice: (a surface of the file, the earlier one it repeats)
    std::vector<D3> reps; std::map<std::array<long long, 3>, std::vector<int>> grid; std::vector<double> wreps;
    auto cell = [&](const D3& x) { return std::array<long long, 3>{(long long)std::floor(x[0] / weld), (long long)std::floor(x[1] / weld), (long long)std::floor(x[2] / weld)}; };
    auto welded = [&](const D3& x) {
      const auto c = cell(x);
      for (long long dx = -1; dx <= 1; ++dx) for (long long dy = -1; dy <= 1; ++dy) for (long long dz = -1; dz <= 1; ++dz) {
        const auto it = grid.find({c[0] + dx, c[1] + dy, c[2] + dz}); if (it == grid.end()) continue;
        for (int r : it->second) if (lenD(reps[(size_t)r] - x) <= weld) return reps[(size_t)r];
      }
      grid[c].push_back((int)reps.size()); reps.push_back(x); return x;
    };
    auto weldedW = [&](double w) { for (double r : wreps) if (std::fabs(r - w) <= 1e-12 * std::max(1.0, std::fabs(r))) return r; wreps.push_back(w); return w; };
    for (size_t si = 0; si < NS; ++si) {
      if (!usedSurf[si] || !in.surfs[si].nurbs || isBall[si] || isFillet[si]) continue; const step_detail::Nurbs& nb = *in.surfs[si].nurbs;
      step_detail::RawSurface R; R.du = nb.du; R.dv = nb.dv; R.nu = nb.nu; R.nv = nb.nv; bool rational = false;
      for (double k : nb.ku) R.ku.push_back(Q::fromDouble(k));
      for (double k : nb.kv) R.kv.push_back(Q::fromDouble(k));
      for (const auto& x0 : nb.xyz) { const D3 x = welded(x0); R.pts.push_back(V3(step_detail::snapQ(x[0]), step_detail::snapQ(x[1]), step_detail::snapQ(x[2]))); }
      for (double x0 : nb.w) { const double x = weldedW(x0); R.w.push_back(step_detail::snapQ(x)); if (x != 1) rational = true; }
      if (!rational) R.w.clear();
      // (the same surface written twice - Rhino: once for each of two faces cut out of it - is one surface)
      int same = -1;
      for (size_t k = 0; k < raw.size() && same < 0; ++k) {
        const step_detail::RawSurface& O = raw[k]; if (O.du != R.du || O.dv != R.dv || O.nu != R.nu || O.nv != R.nv || O.w.size() != R.w.size()) continue;
        bool eq = true; for (size_t i = 0; i < R.ku.size() && eq; ++i) eq = O.ku[i] == R.ku[i]; for (size_t i = 0; i < R.kv.size() && eq; ++i) eq = O.kv[i] == R.kv[i];
        for (size_t i = 0; i < R.pts.size() && eq; ++i) eq = isZero(O.pts[i] - R.pts[i]); for (size_t i = 0; i < R.w.size() && eq; ++i) eq = O.w[i] == R.w[i];
        if (eq) same = which[k];
      }
      if (same >= 0) { twice.push_back({(int)si, same}); continue; }
      raw.push_back(std::move(R)); which.push_back((int)si);
    }
    if (raw.empty()) { bool balls = false; for (char c : isBall) balls = balls || c; for (char c : isFillet) balls = balls || c; if (!balls) { why = "no free-form face"; return false; } break; }
    // (and a surface written whole AND in parts - Rhino: the wall of a pipe once whole, for one face, and once as its two
    // halves, for others: every patch of the parts is a patch of the whole. The parts are dropped.)
    { std::vector<std::vector<BezierPatch>> pp(raw.size()); bool ok = true;
      for (size_t k = 0; k < raw.size() && ok; ++k) { try { pp[k] = NurbsSurface::make(raw[k].du, raw[k].dv, raw[k].ku, raw[k].kv, raw[k].pts, raw[k].w).patches(); } catch (const BoolError&) { ok = false; } }
      if (ok) {
        // (the same patch: the same control points - up to the welding distance, in doubles: the whole surface and its
        // halves are written from different numbers, and cut into patches they agree to a rounding only)
        auto same = [&](const BezierPatch& a, const BezierPatch& b) {
          if (a.du != b.du || a.dv != b.dv || a.h.size() != b.h.size()) return false;
          const double wa = a.h[0][3].toDouble(), wb = b.h[0][3].toDouble();
          for (size_t i = 0; i < a.h.size(); ++i) {
            const double ua = a.h[i][3].toDouble(), ub = b.h[i][3].toDouble(); if (std::fabs(ua / wa - ub / wb) > 1e-9) return false;
            for (int c = 0; c < 3; ++c) if (std::fabs(a.h[i][c].toDouble() / ua - b.h[i][c].toDouble() / ub) > std::max(weld, 10 * tol)) return false;
          }
          return true;
        };
        std::vector<size_t> order(raw.size()); for (size_t k = 0; k < order.size(); ++k) order[k] = k;
        std::stable_sort(order.begin(), order.end(), [&](size_t x, size_t y) { return pp[x].size() > pp[y].size(); });
        std::vector<char> drop(raw.size(), 0); std::vector<size_t> kept;
        for (size_t k : order) {
          int owner = -1; bool all = !pp[k].empty();
          for (const BezierPatch& q : pp[k]) { bool found = false; for (size_t o : kept) for (const BezierPatch& r : pp[o]) if (!found && same(q, r)) { found = true; owner = (int)o; } all = all && found; }
          if (all && owner >= 0) { drop[k] = 1; twice.push_back({which[k], which[(size_t)owner]}); } else kept.push_back(k);
        }
        std::vector<step_detail::RawSurface> raw2; std::vector<int> which2;
        for (size_t k = 0; k < raw.size(); ++k) if (!drop[k]) { raw2.push_back(std::move(raw[k])); which2.push_back(which[k]); }
        raw = std::move(raw2); which = std::move(which2);
      } }
    step_detail::flattenEnds(raw, weld);  // (open ends that are planar up to a rounding: planar)
    { bool made = true;
      for (const step_detail::RawSurface& R : raw) {
        try { surfaces.push_back(NurbsSurface::make(R.du, R.dv, R.ku, R.kv, R.pts, R.w)); }
        catch (const BoolError& e) { whyWhole = std::string("a B-spline surface the kernel does not take: ") + e.what(); made = false; break; }
      }
      if (!made) continue; }
    // surfaces that share a corner belong to one solid (the two halves of a closed surface; the wall and the ends of a ball)
    std::vector<int> uf(surfaces.size()); for (size_t k = 0; k < uf.size(); ++k) uf[k] = (int)k;
    std::function<int(int)> find = [&](int x) { return uf[(size_t)x] == x ? x : uf[(size_t)x] = find(uf[(size_t)x]); };
    { std::map<D3, int> at;
      for (size_t k = 0; k < surfaces.size(); ++k) { const step_detail::Nurbs& nb = *in.surfs[(size_t)which[k]].nurbs;
        for (size_t c : {(size_t)0, (size_t)nb.nv - 1, (size_t)(nb.nu - 1) * (size_t)nb.nv, (size_t)nb.nu * (size_t)nb.nv - 1}) { const D3 x = welded(nb.xyz[c]); const auto it = at.find(x); if (it == at.end()) at[x] = (int)k; else uf[(size_t)find((int)k)] = find(it->second); } } }
    bool all = true;
    for (size_t g = 0; g < surfaces.size() && all; ++g) {
      if (find((int)g) != (int)g) continue;
      std::vector<NurbsSurface> part; for (size_t k = 0; k < surfaces.size(); ++k) if (find((int)k) == (int)g) part.push_back(surfaces[k]);
      Prim P; P.kind = 0;
      try { P.ns = solidFrom(part); }
      catch (const BoolError& e) {
        whyWhole = std::string("the whole B-spline surfaces do not make a solid: ") + e.what();
        // one open surface by itself: the solid under it
        size_t only = surfaces.size(); if (part.size() == 1) for (size_t k = 0; k < surfaces.size(); ++k) if (find((int)k) == (int)g) only = k;
        std::vector<NurbsSurface> sheet; bool made = false; std::string whyRuled;
        // (ruled surfaces with ends that are not flat: gone on along their rulings and closed up)
        if (ruled && std::string(e.what()).find("is not planar") != std::string::npos) {
          std::vector<step_detail::RawSurface> mine, closed; std::string whyC;
          for (size_t k = 0; k < surfaces.size(); ++k) if (find((int)k) == (int)g) mine.push_back(raw[k]);
          if (closeRuled(mine, weld, closed, whyC)) {
            step_detail::flattenEnds(closed, weld);
            try { std::vector<NurbsSurface> cs; for (const step_detail::RawSurface& R : closed) cs.push_back(NurbsSurface::make(R.du, R.dv, R.ku, R.kv, R.pts, R.w)); P.ns = solidFrom(cs); made = true; }
            catch (const BoolError& e2) { whyRuled = std::string("ruled surfaces with ends that are not flat, closed up along their rulings: ") + e2.what(); }
          } else whyRuled = "along the rulings: " + whyC;
        }
        if (!made && only < surfaces.size() && thickSheet(raw[only], in.surfs[(size_t)which[only]].nrm, lo, hi, diag * (0.31 + 0.07 * (double)prims.size()), sheet, (int)prims.size())) {
          try { P.ns = solidFrom(sheet); made = true; } catch (const BoolError& e2) { whyWhole = std::string("an open B-spline surface, and the solid under it: ") + e2.what(); }
        }
        // (cells: the solid under it along its own mean normal - any solid that holds the surface will do there)
        if (!made && cells && only < surfaces.size()) {
          sheet.clear();
          if (thickSheetAlong(raw[only], in.surfs[(size_t)which[only]].nrm, lo, hi, diag * (0.31 + 0.07 * (double)prims.size()), sheet, (int)prims.size())) {
            try { P.ns = solidFrom(sheet); made = true; } catch (const BoolError& e2) { whyWhole = std::string("an open B-spline surface, and the solid under it along its mean normal: ") + e2.what(); }
          }
        }
        if (!made) { if (!whyRuled.empty()) whyWhole += " | " + whyRuled; all = false; break; }
      }
      const NTopo t = analyze(P.ns); if (!t.closed || !t.oriented) { whyWhole = "the whole B-spline surfaces do not close up"; all = false; break; }
      P.solid = toMixed(P.ns); P.tri = tessellate(P.solid, 96).pos;
      for (size_t k = 0; k < surfaces.size(); ++k) if (find((int)k) == (int)g) primOf[(size_t)which[k]] = (int)prims.size();
      // the planes of the file that are this solid's caps
      for (size_t si = 0; si < NS; ++si) {
        if (!usedSurf[si] || in.surfs[si].nurbs || in.surfs[si].kind != 0) continue; const D3 a = unitD(arr(in.surfs[si].a)), o = arr(in.surfs[si].o);
        for (const NurbsSolid::Cap& c : P.ns.caps) {
          D3 n{c.n[0].toDouble(), c.n[1].toDouble(), c.n[2].toDouble()}; const double l = lenD(n), d = c.d.toDouble() / l; n = n * (1 / l);
          if (!(lenD(crossD(a, n)) < 1e-7 && std::fabs(dotD(n, o) - d) <= 10 * tol)) continue;
          if (!cutPlanes || capFaces(in, P.ns, c, (int)si, 5e-4 * diag + 10 * tol)) primOf[si] = (int)prims.size(); else capPlaneOf.emplace(si, std::make_pair(c.n, c.d));
        }
      }
      prims.push_back(std::move(P));
    }
    if (!all) { prims.clear(); capPlaneOf.clear(); std::fill(primOf.begin(), primOf.end(), -1); continue; }
    for (size_t pass = 0; pass <= twice.size(); ++pass) for (const auto& t : twice) primOf[(size_t)t.first] = primOf[(size_t)t.second];  // (a repeat of a repeat: as often as there are)
  }

  // ---- every edge between two faces; points on it; the faces' own normals there
  struct Side { int face = -1; bool fwd = true; };
  std::vector<std::vector<Side>> uses(in.edges.size());
  for (size_t fi = 0; fi < in.faces.size(); ++fi) for (const auto& l : in.faces[fi].loops) for (const LooseUse& u : l) uses[(size_t)u.edge].push_back(Side{(int)fi, u.fwd});
  for (const auto& u : uses) if (!u.empty() && u.size() != 2) { why = "an edge that is not shared by two faces"; return false; }
  std::vector<Foot> feet; for (const LooseSurface& S : in.surfs) feet.emplace_back(S);
  const int NP = 64;
  struct EdgeData { std::vector<D3> pts; std::vector<D3> n1, n2; std::vector<char> ok, convex; };
  std::vector<EdgeData> ed(in.edges.size());
  for (size_t ei = 0; ei < in.edges.size(); ++ei) {
    if (uses[ei].empty()) continue; const LooseBFace& f1 = in.faces[(size_t)uses[ei][0].face]; const LooseBFace& f2 = in.faces[(size_t)uses[ei][1].face];
    if (f1.surf == f2.surf) continue;  // (a seam)
    EdgeData& E = ed[ei]; E.pts = edgePoints(in, in.edges[ei], NP); E.n1.resize(E.pts.size()); E.n2.resize(E.pts.size()); E.ok.assign(E.pts.size(), 0); E.convex.assign(E.pts.size(), 0);
    for (size_t i = 0; i < E.pts.size(); ++i) {
      D3 p = E.pts[i], f, n; bool good = true;
      for (int it = 0; it < 12 && good; ++it) { good = feet[(size_t)f1.surf].at(p, f, n); if (good) { p = f; good = feet[(size_t)f2.surf].at(p, f, n); p = f; } }  // onto both surfaces, in turn
      if (!good || lenD(p - E.pts[i]) > 1e-2 * diag) continue;
      D3 a, b; if (!feet[(size_t)f1.surf].at(p, f, a) || !feet[(size_t)f2.surf].at(p, f, b)) continue;
      E.pts[i] = p; E.n1[i] = f1.same ? a : a * -1.0; E.n2[i] = f2.same ? b : b * -1.0; E.ok[i] = 1;
    }
    for (size_t i = 1; i + 1 < E.pts.size(); ++i) {
      if (!E.ok[i]) continue;
      D3 d = unitD(E.pts[i + 1] - E.pts[i - 1]); if (!uses[ei][0].fwd) d = d * -1.0;  // the way the first face's loop runs
      const double c1 = dotD(E.n2[i], crossD(E.n1[i], d)), c2 = dotD(E.n1[i], crossD(E.n2[i], d * -1.0));
      if (lenD(crossD(E.n1[i], E.n2[i])) < 0.05 || (c1 < 0) != (c2 < 0) || uses[ei][0].fwd == uses[ei][1].fwd) { E.ok[i] = 0; continue; }  // (the faces touch here, or the file's loops disagree)
      E.convex[i] = c1 < 0;
    }
    E.ok.front() = E.ok.back() = 0;
  }

  // ---- the planes that are no caps: blocks. The cylinders and the spheres: whole cylinders and balls.
  auto dirSnap = [&](const D3& a) {
    int big = 0; for (int k = 1; k < 3; ++k) if (std::fabs(a[(size_t)k]) > std::fabs(a[(size_t)big])) big = k;
    V3 n(Q(0), Q(0), Q(0)); for (int k = 0; k < 3; ++k) n[k] = k == big ? Q(a[(size_t)big] > 0 ? 1 : -1) : simplestNear(a[(size_t)k] / std::fabs(a[(size_t)big]), 1e-9);
    return n;
  };
  auto toDv = [](const V3& v) { return D3{v[0].toDouble(), v[1].toDouble(), v[2].toDouble()}; };
  auto ptSnap = [&](const D3& p) { return V3(simplestNear(p[0], 0.25 * tol), simplestNear(p[1], 0.25 * tol), simplestNear(p[2], 0.25 * tol)); };
  const double c3[3] = {mid[0], mid[1], mid[2]};
  {
    // classes of planes (one plane of space each), with the outward normal of the solid's faces on them
    struct PlaneClass { D3 n; double d; int group; };
    std::vector<PlaneClass> pcs; std::vector<int> pcOf(NS, -1); std::map<int, std::pair<V3, Q>> exactOfClass;
    for (const LooseBFace& f : in.faces) {
      const size_t si = (size_t)f.surf; const LooseSurface& S = in.surfs[si]; if (S.nurbs || S.kind != 0 || primOf[si] >= 0 || pcOf[si] >= 0) continue;
      D3 n = unitD(arr(S.a)); if (!f.same) n = n * -1.0; const double d = dotD(n, arr(S.o));
      for (size_t k = 0; k < pcs.size() && pcOf[si] < 0; ++k) if (lenD(n - pcs[k].n) < 1e-7 && std::fabs(d - pcs[k].d) <= 10 * tol) pcOf[si] = (int)k;
      if (pcOf[si] < 0) { pcOf[si] = (int)pcs.size(); pcs.push_back(PlaneClass{n, d, (int)pcs.size()}); }
      { const auto it = capPlaneOf.find(si); if (it != capPlaneOf.end()) exactOfClass.emplace(pcOf[si], it->second); }
    }
    // planes that meet in an edge of the solid belong together when all such edges bend the same way
    std::vector<int> uf(pcs.size()); for (size_t k = 0; k < uf.size(); ++k) uf[k] = (int)k;
    std::function<int(int)> find = [&](int x) { return uf[(size_t)x] == x ? x : uf[(size_t)x] = find(uf[(size_t)x]); };
    std::vector<std::array<int, 3>> links;  // class, class, convex (1) or concave (0)
    for (size_t ei = 0; ei < in.edges.size(); ++ei) {
      if (ed[ei].pts.empty()) continue; const int a = pcOf[(size_t)in.faces[(size_t)uses[ei][0].face].surf], b = pcOf[(size_t)in.faces[(size_t)uses[ei][1].face].surf];
      if (a < 0 || b < 0 || a == b) continue;
      int cv = 0, cc = 0; for (size_t i = 0; i < ed[ei].pts.size(); ++i) if (ed[ei].ok[i]) (ed[ei].convex[i] ? cv : cc)++;
      if (cv + cc == 0) continue;
      links.push_back({a, b, cv >= cc ? 1 : 0}); uf[(size_t)find(a)] = find(b);
    }
    // (planes on the two sides of a rounded edge belong together as well - a box with every edge rounded has no edge
    // between two of its planes. The edge bends out of the solid when the cylinder's axis lies r inside both planes.)
    std::set<std::pair<int, int>> sharp; for (const auto& l : links) sharp.insert({std::min(l[0], l[1]), std::max(l[0], l[1])});
    for (size_t si = 0; si < NS; ++si) {
      if (!isFillet[si] || primOf[si] >= 0) continue; const LooseSurface& C = filletS[si]; const D3 a = unitD(arr(C.a)), o = arr(C.o); std::vector<std::pair<int, int>> ks;
      for (size_t k = 0; k < pcs.size(); ++k) { if (std::fabs(dotD(pcs[k].n, a)) >= 1e-7) continue; const double h = pcs[k].d - dotD(pcs[k].n, o);
        if (std::fabs(std::fabs(h) - C.r) <= 10 * tol) ks.push_back({(int)k, h > 0 ? 1 : 0}); }
      if (ks.size() == 2 && ks[0].second == ks[1].second && !sharp.count({std::min(ks[0].first, ks[1].first), std::max(ks[0].first, ks[1].first)})) { links.push_back({ks[0].first, ks[1].first, ks[0].second}); uf[(size_t)find(ks[0].first)] = find(ks[1].first); }
    }
    std::map<int, std::array<int, 2>> bend; for (const auto& l : links) bend[find(l[0])][(size_t)l[2]]++;
    std::map<int, std::vector<int>> groups;
    for (size_t k = 0; k < pcs.size(); ++k) { const int g = find((int)k); const auto it = bend.find(g); if (it != bend.end() && it->second[0] > 0 && it->second[1] > 0) groups[-1 - (int)k].push_back((int)k); else groups[g].push_back((int)k); }  // (bends both ways: every plane by itself)
    for (const auto& [g, members] : groups) {
      const auto it = g >= 0 ? bend.find(g) : bend.end(); const bool concave = it != bend.end() && it->second[0] > 0;  // the solid is outside the block
      Prim P; P.kind = 1; const double reach = diag * (0.6 + 0.11 * (double)prims.size());  // (everything lies within half the diagonal of the middle)
      // ---- the block with rounded edges: when cylinders touch two of its planes each, all along one direction
      {
        struct Fil { size_t si; int k1, k2; Q r; };
        std::vector<Fil> fils; bool mine = false, good = true; std::string whyR;
        // (the planes as the block's own: their normals out of the block - against the solid's where the block was taken away.
        // Their directions: those of a frame of three unit vectors with rational components at right angles, within 1e-9 of
        // the file's - the axis of the first rounded edge, and its first plane's normal turned into the plane across the
        // axis. With it a block turned any way has sides of rational length and corners at exact right angles.)
        const double sgB = concave ? -1.0 : 1.0;
        V3 fr[3] = {V3(Q(1), Q(0), Q(0)), V3(Q(0), Q(1), Q(0)), V3(Q(0), Q(0), Q(1))}; bool frame = false;
        auto rationalUnit = [&](const D3& a0) { const D3 a = unitD(a0); size_t k = 0; for (size_t x = 1; x < 3; ++x) if (std::fabs(a[x]) > std::fabs(a[k])) k = x; const size_t i2 = (k + 1) % 3, j2 = (k + 2) % 3; const double sg = a[k] > 0 ? 1 : -1;
          const Q S2 = simplestNear(a[i2] / (1 + sg * a[k]), 1e-10), T2 = simplestNear(a[j2] / (1 + sg * a[k]), 1e-10), den = Q(1) + S2 * S2 + T2 * T2; V3 u(Q(0), Q(0), Q(0));
          u[(int)i2] = Q(2) * S2 / den; u[(int)j2] = Q(2) * T2 / den; u[(int)k] = (Q(1) - S2 * S2 - T2 * T2) / den * Q(sg > 0 ? 1 : -1); return u; };
        auto exactPlane = [&](int k, V3& n, Q& d) {
          const D3 nd = pcs[(size_t)k].n * sgB;
          if (frame) for (int f = 0; f < 3; ++f) for (int sg = -1; sg <= 1; sg += 2) { const D3 u = toDv(fr[f]) * (double)sg; if (lenD(u - nd) < 1e-6) { n = fr[f] * Q(sg); d = simplestNear(pcs[(size_t)k].d * sgB, 0.25 * tol); return; } }
          n = dirSnap(nd); const double l = lenD(toDv(n)); d = simplestNear(pcs[(size_t)k].d * sgB * l, 0.25 * tol);
        };
        for (size_t si = 0; si < NS; ++si) {
          if (!isFillet[si] || primOf[si] >= 0) continue; const LooseSurface& C = filletS[si]; const D3 a = unitD(arr(C.a)), o = arr(C.o); std::vector<int> ks;
          for (int k : members) if (std::fabs(dotD(pcs[(size_t)k].n, a)) < 1e-7 && std::fabs((pcs[(size_t)k].d - dotD(pcs[(size_t)k].n, o)) * sgB - C.r) <= 10 * tol) ks.push_back(k);  // (the axis lies r inside the plane)
          if (ks.size() == 2) { fils.push_back(Fil{si, ks[0], ks[1], simplestNear(C.r, 0.25 * tol)}); mine = true; }
        }
        if (mine) {
          // the direction of the edges, exactly: across the two planes of the first; the planes along it in order round it
          { const D3 a0 = unitD(arr(filletS[fils[0].si].a)); const V3 axU = rationalUnit(a0); V3 e0;
            if (patch_detail::unitAcross(axU, e0)) {
              const V3 e1 = cross(axU, e0); const D3 nd = pcs[(size_t)fils[0].k1].n * sgB; const double phi = std::atan2(dotD(nd, toDv(e1)), dotD(nd, toDv(e0)));
              // (tan(phi / 2) is not finite at half a turn: start a quarter turn on then)
              const double ph2 = std::fabs(std::fabs(phi) - M_PI) < 0.5 ? phi - M_PI / 2 : phi; const V3 b0 = ph2 == phi ? e0 : e1, b1 = ph2 == phi ? e1 : e0 * Q(-1);
              const Q t = simplestNear(std::tan(ph2 / 2), 1e-10), den = Q(1) + t * t;
              fr[0] = b0 * ((Q(1) - t * t) / den) + b1 * (Q(2) * t / den); fr[1] = cross(axU, fr[0]); fr[2] = axU; frame = true;
            } }
          // ---- rounded edges in more than one direction: the box with every edge rounded by one radius (a quarter
          // cylinder along each of the 12 edges, an eighth of a sphere at each of the 8 corners - degree 2, exact:
          // quarter circles with the weights 1, 1, 2 - and the six flat faces as caps). Sides the file does not
          // show are put beyond the model.
          { bool multi = false; const D3 a0 = unitD(arr(filletS[fils[0].si].a));
            for (const Fil& f : fils) if (lenD(crossD(unitD(arr(filletS[f.si].a)), a0)) > 1e-6) multi = true;
            if (multi) {
              std::string whyB; bool ok = frame; if (!ok) whyB = "a box with rounded edges that has no frame of rational unit vectors";
              Q lo3[3], hi3[3]; bool hasLo[3] = {false, false, false}, hasHi[3] = {false, false, false};
              for (int k : members) { if (!ok) break; V3 n; Q d; exactPlane(k, n, d); int f = -1, sg = 0;
                for (int x = 0; x < 3; ++x) { if (isZero(n - fr[x])) { f = x; sg = 1; } else if (isZero(n + fr[x])) { f = x; sg = -1; } }
                if (f < 0 || (sg > 0 ? hasHi[f] : hasLo[f])) { ok = false; whyB = "a box with rounded edges whose planes are not three pairs at right angles"; break; }
                if (sg > 0) { hi3[f] = d; hasHi[f] = true; } else { lo3[f] = Q(0) - d; hasLo[f] = true; } }
              if (ok) for (int k1 : members) for (int k2 : members) if (k1 < k2 && sharp.count({k1, k2})) { ok = false; whyB = "a box with rounded edges in more than one direction and a sharp edge (not yet)"; }
              const Q r = fils[0].r; if (ok) for (const Fil& f : fils) if (f.r != r) { ok = false; whyB = "a box whose edges are rounded by different radii (not yet)"; }
              if (ok) for (int f = 0; f < 3; ++f) {
                const D3 u = toDv(fr[f]); double l0 = 1e300, l1 = -1e300;
                for (int kc = 0; kc < 8; ++kc) { const D3 x{(kc & 1) ? hi[0] : lo[0], (kc & 2) ? hi[1] : lo[1], (kc & 4) ? hi[2] : lo[2]}; const double h = dotD(x, u); l0 = std::min(l0, h); l1 = std::max(l1, h); }
                const double mg = (l1 - l0) * (0.07 + 0.013 * (double)prims.size() + 0.011 * f) + 2.5 * r.toDouble();
                if (!hasLo[f]) lo3[f] = simplestNear(l0 - mg, 0.1 * mg); if (!hasHi[f]) hi3[f] = simplestNear(l1 + 1.3 * mg, 0.1 * mg);
                if (!(r * Q(2) < hi3[f] - lo3[f])) { ok = false; whyB = "a box with rounded edges that is thinner than twice the radius"; }
              }
              if (ok) {
                std::vector<NurbsSurface> ss; const std::vector<Q> k2{Q(0), Q(0), Q(0), Q(1), Q(1), Q(1)}, k1{Q(0), Q(0), Q(1), Q(1)};
                Q A[3], B[3]; for (int f = 0; f < 3; ++f) { A[f] = lo3[f] + r; B[f] = hi3[f] - r; }
                auto inner = [&](int f, int sg) { return fr[f] * (sg > 0 ? B[f] : A[f]); };
                // a quarter cylinder along axis f, round the line through c: from the direction d1 (weight 1) to d2 (weight 2)
                auto strip = [&](int f, const V3& c, const V3& d1, const V3& d2) {
                  const V3 q[3] = {c + d1, c + d1 + d2, c + d2}; std::vector<V3> pts; std::vector<Q> w;
                  const bool up = dot(cross(d1, d2), fr[f]).sign() > 0;  // (so that every patch's own normal points out of the box: the caps' loops need the patches to agree)
                  for (int i = 0; i < 3; ++i) { pts.push_back(q[i] + fr[f] * (up ? A[f] : B[f])); pts.push_back(q[i] + fr[f] * (up ? B[f] : A[f])); w.push_back(Q(i == 2 ? 2 : 1)); w.push_back(Q(i == 2 ? 2 : 1)); }
                  ss.push_back(NurbsSurface::make(2, 1, k2, k1, pts, w));
                };
                try {
                  for (int sa = -1; sa <= 1; sa += 2) for (int sb = -1; sb <= 1; sb += 2) {
                    strip(0, inner(1, sa) + inner(2, sb), fr[2] * (r * Q(sb)), fr[1] * (r * Q(sa)));   // along 0: from the pole direction to axis 1
                    strip(1, inner(0, sa) + inner(2, sb), fr[2] * (r * Q(sb)), fr[0] * (r * Q(sa)));   // along 1: from the pole direction to axis 0
                    strip(2, inner(0, sa) + inner(1, sb), fr[0] * (r * Q(sa)), fr[1] * (r * Q(sb)));   // along 2: from axis 0 to axis 1
                  }
                  // an eighth of a sphere: the pole on axis 2, the meridian from the pole to the equator, turned from axis 0 to axis 1
                  for (int s0 = -1; s0 <= 1; s0 += 2) for (int s1 = -1; s1 <= 1; s1 += 2) for (int s2 = -1; s2 <= 1; s2 += 2) {
                    const V3 c = inner(0, s0) + inner(1, s1) + inner(2, s2), pole = fr[2] * (r * Q(s2)), r0 = fr[0] * (r * Q(s0)), r1 = fr[1] * (r * Q(s1));
                    const V3 rad[3] = {r0, r0 + r1, r1}; const int rho[3] = {0, 1, 1}, zz[3] = {1, 1, 0}, wt[3] = {1, 1, 2};
                    std::vector<V3> pts; std::vector<Q> w;
                    const bool fromPole = s0 * s1 * s2 > 0;  // (likewise: the normal out of the box)
                    for (int i0 = 0; i0 < 3; ++i0) for (int j = 0; j < 3; ++j) { const int i = fromPole ? i0 : 2 - i0; pts.push_back(c + rad[j] * Q(rho[i]) + pole * Q(zz[i])); w.push_back(Q(wt[i] * wt[j])); }
                    ss.push_back(NurbsSurface::make(2, 2, k2, k2, pts, w));
                  }
                  P.ns = solidFrom(ss);
                  const NTopo t = analyze(P.ns); if (!t.closed || !t.oriented || P.ns.caps.size() != 6) { ok = false; whyB = "a box with every edge rounded that does not close up"; }
                } catch (const BoolError& e) { ok = false; whyB = std::string("a box with every edge rounded: ") + e.what(); }
                if (ok) {
                  P.kind = 0; P.solid = toMixed(P.ns); P.tri = tessellate(P.solid, 96).pos;
                  for (size_t si = 0; si < NS; ++si) if (pcOf[si] >= 0) for (int k : members) if (pcOf[si] == k) primOf[si] = (int)prims.size();
                  for (const Fil& f : fils) primOf[f.si] = (int)prims.size();
                  // (the corners: spheres of that radius about the corners of the box drawn in by r)
                  for (size_t si = 0; si < NS; ++si) {
                    if (!isBall[si] || primOf[si] >= 0 || std::fabs(ball[si].r - r.toDouble()) > 10 * tol) continue; const D3 o = arr(ball[si].o);
                    for (int kc = 0; kc < 8; ++kc) { const D3 x = toDv(inner(0, (kc & 1) ? 1 : -1) + inner(1, (kc & 2) ? 1 : -1) + inner(2, (kc & 4) ? 1 : -1)); if (lenD(x - o) <= 10 * tol) primOf[si] = (int)prims.size(); }
                  }
                  prims.push_back(std::move(P));
                  continue;
                }
              }
              why = whyB.empty() ? "a box with every edge rounded that is not taken in" : whyB; return false;
            } }
          V3 n1, n2; Q d1, d2; exactPlane(fils[0].k1, n1, d1); exactPlane(fils[0].k2, n2, d2); const V3 ax = cross(n1, n2); const D3 axd = unitD(toDv(ax));
          std::vector<int> sides, ends;
          for (int k : members) { V3 n; Q d; exactPlane(k, n, d); if (dot(n, ax).sign() == 0) sides.push_back(k); else if (isZero(cross(n, ax))) ends.push_back(k); else good = false; }
          if (!good || sides.size() < 2 || ends.size() > 2) { good = false; whyR = "a block with rounded edges whose planes are not along and across one direction"; }
          std::vector<V3> sn; std::vector<Q> sd; V3 nb(Q(0), Q(0), Q(0)), nt = nb; Q db, dt;
          if (good) {
            for (int k : sides) { V3 n; Q d; exactPlane(k, n, d); sn.push_back(n); sd.push_back(d); }
            // (a side of the block that the file does not show - it lay outside the other solid - is put beyond the model: across from each side that has none across from it)
            const size_t shown = sn.size();
            for (size_t i = 0; i < shown; ++i) {
              bool across = false; for (size_t j = 0; j < sn.size(); ++j) if (isZero(cross(sn[i], sn[j])) && dot(sn[i], sn[j]).sign() < 0) across = true;
              if (across) continue;
              const V3 n = sn[i] * Q(-1); const D3 nd = toDv(n); double far = -1e300;
              for (int kc = 0; kc < 8; ++kc) { const D3 x{(kc & 1) ? hi[0] : lo[0], (kc & 2) ? hi[1] : lo[1], (kc & 4) ? hi[2] : lo[2]}; far = std::max(far, dotD(nd, x)); }
              const double mg2 = diag * lenD(nd) * (0.09 + 0.017 * (double)(prims.size() + sn.size()));
              sn.push_back(n); sd.push_back(simplestNear(far + mg2, 0.1 * mg2)); sides.push_back(-1);
            }
            // (two unit vectors across the axis, to order the planes by the angle of their normals)
            D3 e1 = unitD(toDv(n1)), e2 = crossD(axd, e1);
            std::vector<size_t> ord(sn.size()); for (size_t i = 0; i < ord.size(); ++i) ord[i] = i;
            auto ang = [&](size_t x) { const D3 n = toDv(sn[x]); return std::atan2(dotD(n, e2), dotD(n, e1)); };
            std::sort(ord.begin(), ord.end(), [&](size_t x, size_t y) { return ang(x) < ang(y); });
            { std::vector<V3> sn2; std::vector<Q> sd2; std::vector<int> sides2; for (size_t x : ord) { sn2.push_back(sn[x]); sd2.push_back(sd[x]); sides2.push_back(sides[x]); } sn = sn2; sd = sd2; sides = sides2; }
            if (sn.size() < 3) { good = false; whyR = "a block with rounded edges with fewer than three sides"; }
            // the two ends: the file's planes across the axis, or - where the file shows none - beyond the model
            const Q aa = dot(ax, ax); double lev[2] = {1e300, -1e300};
            for (int kc = 0; kc < 8; ++kc) { const D3 x{(kc & 1) ? hi[0] : lo[0], (kc & 2) ? hi[1] : lo[1], (kc & 4) ? hi[2] : lo[2]}; const double h = dotD(x, toDv(ax)); lev[0] = std::min(lev[0], h); lev[1] = std::max(lev[1], h); }
            const double mgn = (lev[1] - lev[0]) * (0.07 + 0.013 * (double)prims.size());
            nb = ax * Q(-1); db = Q(0) - simplestNear(lev[0] - mgn, 0.1 * mgn); nt = ax; dt = simplestNear(lev[1] + mgn, 0.1 * mgn);
            for (int k : ends) { V3 n; Q d; exactPlane(k, n, d); if (dot(n, ax).sign() > 0) { nt = n; dt = d; } else { nb = n; db = d; } }
            (void)aa;
          }
          // the outline in the bottom plane: corners, each rounded where a cylinder touches its two planes
          const size_t N = sides.size(); std::vector<V3> V(N), E(N); std::vector<Q> R(N, Q(0));
          for (size_t i = 0; i < N && good; ++i) {
            const size_t j = (i + 1) % N;
            if (!heal_detail::solve3(sn[i], sd[i], sn[j], sd[j], nb, db, V[i])) { good = false; whyR = "a block with rounded edges whose planes do not meet in corners"; break; }
            const V3 dir = cross(ax, sn[i]); Q l; if (!rationalSqrt(dot(dir, dir), l) || l.sign() == 0) { good = false; whyR = "a block with rounded edges that is turned (its sides have no rational unit direction)"; break; }
            E[i] = dir * (Q(1) / l);  // (the way side i runs, counter-clockwise seen along the axis)
            for (const Fil& f : fils) if ((f.k1 == sides[i] && f.k2 == sides[j]) || (f.k2 == sides[i] && f.k1 == sides[j])) { if (dot(sn[i], sn[j]).sign() != 0) { good = false; whyR = "a rounded edge between planes that are not at a right angle (not yet)"; } R[i] = f.r; }
          }
          if (good) for (size_t i = 0; i < N; ++i) { const size_t pv = (i + N - 1) % N; if (dot(V[i] - V[pv], E[i]).sign() <= 0 || !(R[i] + R[pv] < Q::fromDouble(std::sqrt(dot(V[i] - V[pv], V[i] - V[pv]).toDouble())))) { good = false; whyR = "a block with rounded edges whose outline does not run round"; } }
          if (good) {
            // degree 2: every side a straight piece, every rounded corner a quarter circle (weights c, c, 2c: exact)
            std::vector<V3> cp; std::vector<Q> cw, kn{Q(0), Q(0), Q(0)}; Q c(1); int pieces = 0;
            auto piece = [&](const V3& m, const Q& wm, const V3& e, const Q& we) { cp.push_back(m); cw.push_back(wm); cp.push_back(e); cw.push_back(we); ++pieces; kn.push_back(Q(pieces)); kn.push_back(Q(pieces)); };
            const size_t last = N - 1; const V3 start = V[last] + E[0] * R[last];  // where side 0 begins: after the corner before it
            cp.push_back(start); cw.push_back(c);
            for (size_t i = 0; i < N; ++i) {
              const size_t j = (i + 1) % N; const V3 from = cp.back(), to = V[i] - E[i] * R[i];
              piece((from + to) * Q(BigInt(1), BigInt(2)), c, to, c);
              if (R[i].sign() > 0) { piece(V[i], c, V[i] + E[j] * R[i], c * Q(2)); c = c * Q(2); }
            }
            kn.push_back(Q(pieces));
            try {
              const V3 up = ax * ((dt + db) / dot(ax, ax));  // (from the bottom plane -ax.x = db to the top plane ax.x = dt)
              P.ns = extrusionSolid(NurbsCurve::make(2, kn, cp, cw), up);
              const NTopo t = analyze(P.ns); if (!t.closed || !t.oriented) { good = false; whyR = "a block with rounded edges that does not close up"; }
            } catch (const BoolError& e) { good = false; whyR = std::string("a block with rounded edges: ") + e.what(); }
          }
          if (!good) { why = whyR.empty() ? "a block with rounded edges that is not taken in" : whyR; return false; }
          P.kind = 0; P.solid = toMixed(P.ns); P.tri = tessellate(P.solid, 96).pos;
          for (size_t si = 0; si < NS; ++si) if (pcOf[si] >= 0) for (int k : members) if (pcOf[si] == k) primOf[si] = (int)prims.size();
          for (const Fil& f : fils) primOf[f.si] = (int)prims.size();
          prims.push_back(std::move(P));
          continue;
        }
      }
      try {
        for (int k : members) {
          V3 n = dirSnap(concave ? pcs[(size_t)k].n * -1.0 : pcs[(size_t)k].n); const double l = lenD(toDv(n));
          Q d = simplestNear((concave ? -pcs[(size_t)k].d : pcs[(size_t)k].d) * l, 0.25 * tol);
          { const auto it = exactOfClass.find(k);  // (the plane of a cap: that plane itself, turned the way this block needs it)
            if (it != exactOfClass.end()) { const bool pos = (dotD(toDv(it->second.first), pcs[(size_t)k].n) > 0) != concave; n = pos ? it->second.first : it->second.first * Q(-1); d = pos ? it->second.second : Q(0) - it->second.second; } }
          const D3 nd = toDv(n);
          // (the first way lays its blocks on the grid of 1 - what it read keeps its result - unless the solid is
          // smaller than 1/64: the block was then hundreds of times the solid, a cut ran through a sliver of its
          // patches, "a closed curve inside a patch that is too narrow to split". docs/DECISIONS.md 2026-12-08.)
          double unit = 1; if ((smallBlocks || diag < 1.0 / 64) && diag < 1) { int e2; std::frexp(diag, &e2); unit = std::ldexp(1.0, e2 - 4); }
          const MixedSolid half = toMixed(detail::halfBlock(Plane{n, d}, c3, reach, unit));
          P.solid = P.planes.empty() ? half : boolean(P.solid, half, Op::Intersection);
          P.planes.push_back({nd, d.toDouble()});
        }
      } catch (const BoolError& e) { why = std::string("the block of the file's planes: ") + e.what(); return false; }
      // A plane of the block that is missing in the file (a face of the box that was united lies wholly inside the
      // other solid) leaves the block open on that side - it would run through the other solids and out again. It
      // is closed just beyond everything the file shows of its planes: the box around the faces on them (their edges'
      // points), a little larger.
      if (closeBlocks && !concave) try {
        D3 blo{1e300, 1e300, 1e300}, bhi{-1e300, -1e300, -1e300}; bool any = false;
        for (size_t fi = 0; fi < in.faces.size(); ++fi) {
          const int pc = pcOf[(size_t)in.faces[fi].surf]; if (pc < 0 || std::find(members.begin(), members.end(), pc) == members.end()) continue;
          for (const auto& l : in.faces[fi].loops) for (const LooseUse& u : l) for (const D3& x : edgePoints(in, in.edges[(size_t)u.edge], 32)) { any = true; for (size_t k = 0; k < 3; ++k) { blo[k] = std::min(blo[k], x[k]); bhi[k] = std::max(bhi[k], x[k]); } }
        }
        if (any) {
          // (the grid of the box: 1/4096 for a solid of the size 1/64 and more, and 1/4096 of the power of two at or below
          // its size for a smaller one - with 1/4096 the box of a small solid could land inside what the file shows. A
          // solid between 1/64 and 1/16 keeps the grid it had, and with it that fault: docs/DECISIONS.md 2026-12-08.)
          const double m = 2e-3 * diag * (1 + 0.13 * (double)prims.size()); const int gb = diag < 1.0 / 64 ? 12 - (int)std::floor(std::log2(diag)) : 12; auto grid = [gb](double x) { return Q::fromDouble(std::ldexp(std::round(std::ldexp(x, gb)), -gb)); };
          const MixedSolid around = toMixed(makeBox(grid(blo[0] - m), grid(blo[1] - 1.1 * m), grid(blo[2] - 1.2 * m), grid(bhi[0] + 1.3 * m), grid(bhi[1] + 1.4 * m), grid(bhi[2] + 1.5 * m)));
          P.solid = boolean(P.solid, around, Op::Intersection);
          for (int k = 0; k < 3; ++k) { D3 e{0, 0, 0}; e[(size_t)k] = 1; P.planes.push_back({e, grid(bhi[(size_t)k] + (1.3 + 0.1 * k) * m).toDouble()}); e[(size_t)k] = -1; P.planes.push_back({e, -grid(blo[(size_t)k] - (1.0 + 0.1 * k) * m).toDouble()}); }
        }
      } catch (const BoolError& e) { why = std::string("the block of the file's planes: ") + e.what(); return false; }
      if (P.solid.faces.empty()) { why = "the planes of the file bound nothing"; return false; }
      for (size_t si = 0; si < NS; ++si) if (pcOf[si] >= 0) for (int k : members) if (pcOf[si] == k) primOf[si] = (int)prims.size();
      prims.push_back(std::move(P));
    }
  }
  for (size_t si = 0; si < NS; ++si) {
    if (!usedSurf[si] || primOf[si] >= 0) continue; const LooseSurface& S = isBall[si] ? ball[si] : in.surfs[si];
    if (isFillet[si]) { why = "a rounded edge whose two planes are not planes of one block (not yet)"; return false; }
    if (round && !S.nurbs && (S.kind == 3 || S.kind == 4)) {
      Prim P; P.kind = S.kind == 3 ? 4 : 5; std::string whyR;
      if (!roundPrim(in, S, (int)si, tol, lo, hi, diag, (int)prims.size(), P, whyR)) { why = whyR; return false; }
      // (the same cone or ring written twice is one primitive)
      bool again = false;
      for (size_t k = 0; k < prims.size() && !again; ++k) {
        const Prim& Q0 = prims[k]; if (Q0.kind != P.kind) continue;
        const bool sameWay = dotD(Q0.a, P.a) > 0; const D3 w = P.o - Q0.o;
        if (lenD(crossD(Q0.a, P.a)) >= 1e-7 || lenD(w - Q0.a * dotD(w, Q0.a)) > 10 * tol) continue;
        if (P.kind == 5 ? (std::fabs(dotD(w, Q0.a)) <= 10 * tol && std::fabs(Q0.r - P.r) <= 10 * tol && std::fabs(Q0.r2 - P.r2) <= 10 * tol)
                        : (std::fabs(Q0.slope - (sameWay ? P.slope : -P.slope)) * diag <= 10 * tol && std::fabs(Q0.r + dotD(w, Q0.a) * Q0.slope - P.r) <= 10 * tol
                           && ((Q0.r + 0.5 * (Q0.h0 + Q0.h1) * Q0.slope > 0) == (P.r + 0.5 * (P.h0 + P.h1) * P.slope > 0)))) { primOf[si] = (int)k; again = true; }
      }
      if (again) continue;
      primOf[si] = (int)prims.size(); prims.push_back(std::move(P)); continue;
    }
    if (S.kind != 1 && S.kind != 2) { why = "a face on a surface of the kind " + S.type + " next to trimmed free-form faces (not yet)"; return false; }
    Prim P; P.kind = S.kind == 1 ? 2 : 3; P.o = arr(S.o); P.a = unitD(arr(S.a)); P.r = S.r;
    // (the same cylinder or sphere written twice - the two halves of one - is one primitive)
    bool again = false;
    for (size_t k = 0; k < prims.size() && !again; ++k) {
      const Prim& Q0 = prims[k]; if (Q0.kind != P.kind || std::fabs(Q0.r - P.r) > 10 * tol) continue;
      if (P.kind == 3 ? lenD(Q0.o - P.o) <= 10 * tol : (lenD(crossD(Q0.a, P.a)) < 1e-7 && lenD((P.o - Q0.o) - Q0.a * dotD(P.o - Q0.o, Q0.a)) <= 10 * tol)) { primOf[si] = (int)k; again = true; }
    }
    if (again) continue;
    try {
      const Q r = simplestNear(S.r, 0.25 * tol);
      if (P.kind == 3) { const V3 c = ptSnap(P.o); P.solid = toMixed(BallSolid{Sphere{c, r * r}}); P.o = toDv(c); P.r = r.toDouble(); }
      else {
        // (the axis: a unit vector with rational components within 1e-10 of the file's - by the stereographic map,
        // whose parameters are made simple rationals. With it the circle has rational control points whatever way it is turned.)
        V3 a(Q(0), Q(0), Q(0));
        { size_t k = 0; for (size_t x = 1; x < 3; ++x) if (std::fabs(P.a[x]) > std::fabs(P.a[k])) k = x; const size_t i2 = (k + 1) % 3, j2 = (k + 2) % 3; const double sg = P.a[k] > 0 ? 1 : -1;
          const Q S2 = simplestNear(P.a[i2] / (1 + sg * P.a[k]), 1e-10), T2 = simplestNear(P.a[j2] / (1 + sg * P.a[k]), 1e-10), den = Q(1) + S2 * S2 + T2 * T2;
          a[(int)i2] = Q(2) * S2 / den; a[(int)j2] = Q(2) * T2 / den; a[(int)k] = (Q(1) - S2 * S2 - T2 * T2) / den * Q(sg > 0 ? 1 : -1); }
        const V3 c = ptSnap(P.o); const D3 ad = toDv(a); const double l = lenD(ad);
        // (as long as the model along its axis, and a little more: a long slanted cylinder costs the intersection dearly)
        double ha = 1e300, hb = -1e300;
        for (int k = 0; k < 8; ++k) { const D3 x{(k & 1) ? hi[0] : lo[0], (k & 2) ? hi[1] : lo[1], (k & 4) ? hi[2] : lo[2]}; const double h = dotD(x - toDv(c), ad) / (l * l); ha = std::min(ha, h); hb = std::max(hb, h); }
        const double mg = diag * (0.05 + 0.013 * (double)prims.size()) / l;
        const Q h0 = simplestNear(ha - mg, 0.1 * mg), h1 = simplestNear(hb + mg, 0.1 * mg);
        P.solid = toMixed(CylinderSolid{Cylinder{c, a, r * r}, h0, h1}); P.o = toDv(c); P.a = ad * (1 / l); P.r = r.toDouble(); P.h0 = h0.toDouble() * l; P.h1 = h1.toDouble() * l;
      }
    } catch (const BoolError& e) { why = std::string("a cylinder or sphere of the file: ") + e.what(); return false; }
    primOf[si] = (int)prims.size(); prims.push_back(std::move(P));
  }
  if (prims.size() > 12) { why = "more than 12 whole solids"; return false; }

  // ---- each primitive as a NURBS solid
  NurbsExpr ex;
  for (Prim& P : prims) {
    if (P.kind == 0 || P.kind >= 4) { ex.solids.push_back(P.ns); continue; }
    P.solid.freeform.reset();  // (the block itself, not the half-spaces it was cut from)
    NurbsExpr one; if (!freeformExprOf(P.solid, one) || one.solids.size() != 1) { why = P.kind == 1 ? "a block of the file's planes with too many faces" : "a cylinder or sphere whose axis has no rational frame, or whose radius is not rational"; return false; }
    ex.solids.push_back(one.solids[0]);
  }

  // ---- which way a surface's own normal points, seen from its primitive (out of it: +1)
  std::vector<int> outSign(NS, 0);
  if (!cells) {
    std::vector<int> votes(NS, 0);
    for (size_t ei = 0; ei < in.edges.size(); ++ei) for (size_t i = 0; i < ed[ei].pts.size(); ++i) {
      if (!ed[ei].ok[i]) continue;
      for (int s = 0; s < 2; ++s) {
        const LooseBFace& f = in.faces[(size_t)uses[ei][(size_t)s].face]; const size_t si = (size_t)f.surf; D3 n = s ? ed[ei].n2[i] : ed[ei].n1[i]; if (!f.same) n = n * -1.0;  // the surface's own normal
        // (a little way into the face, away from the edge: along the face, at a right angle to the edge)
        D3 d = unitD(ed[ei].pts[i + 1] - ed[ei].pts[i - 1]); if (!uses[ei][(size_t)s].fwd) d = d * -1.0;
        const D3 into = crossD(s ? ed[ei].n2[i] : ed[ei].n1[i], d), base = ed[ei].pts[i] + into * (0.02 * diag); D3 foot, nn;
        if (!feet[si].at(base, foot, nn)) continue;
        const double h = 0.004 * diag; const bool below = prims[(size_t)primOf[si]].inside(foot - nn * h), above = prims[(size_t)primOf[si]].inside(foot + nn * h);
        if (below && !above) ++votes[si]; else if (above && !below) --votes[si];
      }
    }
    for (size_t si = 0; si < NS; ++si) if (usedSurf[si]) outSign[si] = votes[si] > 0 ? 1 : votes[si] < 0 ? -1 : 0;
  }

  // ---- the table of the formula, from the four sectors beside every edge between two primitives
  const double scales[] = {2e-3, 5e-4, 1e-4};
  std::map<unsigned, bool> table; bool have = false; size_t between = 0;
  for (double sc : scales) {
    if (cells) break;
    std::map<unsigned, std::array<int, 2>> seen; const double eps = sc * diag; between = 0;
    for (size_t ei = 0; ei < in.edges.size(); ++ei) {
      if (ed[ei].pts.empty()) continue; const LooseBFace& f1 = in.faces[(size_t)uses[ei][0].face]; const LooseBFace& f2 = in.faces[(size_t)uses[ei][1].face];
      const int p1 = primOf[(size_t)f1.surf], p2 = primOf[(size_t)f2.surf]; if (p1 == p2) continue;
      ++between;
      if (!outSign[(size_t)f1.surf] || !outSign[(size_t)f2.surf]) { why = "a surface of the file whose side toward its whole solid is not clear"; return false; }
      for (int i : {NP / 8, NP / 4, 3 * NP / 8, NP / 2, 5 * NP / 8, 3 * NP / 4, 7 * NP / 8}) {
        if (!ed[ei].ok[(size_t)i]) continue; const D3 n1 = ed[ei].n1[(size_t)i], n2 = ed[ei].n2[(size_t)i]; const double c = dotD(n1, n2);
        const D3 a1 = n1 - n2 * c, a2 = n2 - n1 * c;  // a1.n2 = 0, a2.n1 = 0
        for (int s1 : {-1, 1}) for (int s2 : {-1, 1}) {
          const D3 x = ed[ei].pts[(size_t)i] + unitD(a1 * (double)s1 + a2 * (double)s2) * eps;
          const bool inT = ed[ei].convex[(size_t)i] ? (s1 < 0 && s2 < 0) : !(s1 > 0 && s2 > 0);
          unsigned bits = 0;
          for (size_t k = 0; k < prims.size(); ++k) {
            bool b;
            if ((int)k == p1) b = s1 * (f1.same ? 1 : -1) * outSign[(size_t)f1.surf] < 0;
            else if ((int)k == p2) b = s2 * (f2.same ? 1 : -1) * outSign[(size_t)f2.surf] < 0;
            else b = prims[k].inside(x);
            if (b) bits |= 1u << k;
          }
          seen[bits][inT ? 1 : 0]++;
        }
      }
    }
    bool clash = false; for (const auto& [b, n] : seen) if (n[0] > 0 && n[1] > 0) clash = true;
    if (clash || seen.empty()) continue;
    for (const auto& [b, n] : seen) table[b] = n[1] > 0;
    have = true; break;
  }
  // (the shells of the file: its faces, joined across edges)
  size_t fileShells = 0;
  { std::vector<int> uf(in.faces.size()); for (size_t k = 0; k < uf.size(); ++k) uf[k] = (int)k;
    std::function<int(int)> find = [&](int x) { return uf[(size_t)x] == x ? x : uf[(size_t)x] = find(uf[(size_t)x]); };
    for (const auto& u : uses) if (u.size() == 2) uf[(size_t)find(u[0].face)] = find(u[1].face);
    for (size_t k = 0; k < uf.size(); ++k) if (find((int)k) == (int)k) ++fileShells; }
  if (between == 0 && !cells) {
    // one whole solid and nothing else: the file's faces are on its boundary, and they are all of it when both are one closed shell
    if (prims.size() != 1 || prims[0].kind != 0 || fileShells != 1) { why = "no edge between two whole solids, and not one whole solid"; return false; }
    out = prims[0].solid; const MTopo t = analyze(out);
    if (!t.closed || t.S != 1) { why = "one whole solid whose boundary is not one closed shell"; return false; }
    // The file's faces must be ALL of that solid's boundary, not a part of it: the rims of the whole solid's caps and
    // the file's edges between different surfaces are the same curves, both ways. (A file from the real-model corpus,
    // 2026-12-03: a long tube cut in two, each half written with the whole tube's surface, trimmed; the cut lay in the
    // plane of the tube's own end, so its plane passed for a cap - and each half was read as the whole tube.)
    { const double delta = 5e-4 * diag + 10 * tol; std::vector<D3> rim, file;
      for (const NurbsSolid::Cap& c : prims[0].ns.caps) for (const auto& [pi, k] : c.edges) {
        const std::vector<H4> cv = nsolid_detail::side(prims[0].ns.patches[(size_t)pi], k); const int dg = (int)cv.size() - 1;
        for (int j = 0; j <= 32; ++j) { const double t0 = j / 32.0; std::vector<std::array<double, 4>> b(cv.size());
          for (size_t i = 0; i < cv.size(); ++i) for (int x = 0; x < 4; ++x) b[i][(size_t)x] = cv[i][(size_t)x].toDouble();
          for (int r = 0; r < dg; ++r) for (int i = 0; i < dg - r; ++i) for (int x = 0; x < 4; ++x) b[(size_t)i][(size_t)x] = b[(size_t)i][(size_t)x] * (1 - t0) + b[(size_t)i + 1][(size_t)x] * t0;
          rim.push_back(D3{b[0][0] / b[0][3], b[0][1] / b[0][3], b[0][2] / b[0][3]}); }
      }
      // (the file's edges between a plane and another surface: the rims. Edges between two pieces of the wall - a closed
      // surface written in halves - run along the whole solid's own seams and are not asked about.)
      auto planar = [&](int fi) { const LooseSurface& Sf = in.surfs[(size_t)in.faces[(size_t)fi].surf]; return !Sf.nurbs && Sf.kind == 0; };
      for (size_t ei = 0; ei < in.edges.size(); ++ei) if (!ed[ei].pts.empty() && planar(uses[ei][0].face) != planar(uses[ei][1].face)) for (const D3& x : ed[ei].pts) file.push_back(x);
      auto within = [&](const D3& x, const std::vector<D3>& set) { for (const D3& y : set) if (lenD(x - y) <= delta) return true; return false; };
      // (the samples of one curve are up to a 32nd of its length apart: a point of the other curve lies within half of that of one of them, plus delta)
      double step = 0; for (size_t i = 0; i + 1 < rim.size(); ++i) if ((i + 1) % 33 != 0) step = std::max(step, lenD(rim[i + 1] - rim[i]));
      double stepF = 0; for (size_t ei = 0; ei < in.edges.size(); ++ei) if (!ed[ei].pts.empty() && planar(uses[ei][0].face) != planar(uses[ei][1].face)) for (size_t i = 0; i + 1 < ed[ei].pts.size(); ++i) stepF = std::max(stepF, lenD(ed[ei].pts[i + 1] - ed[ei].pts[i]));
      auto near = [&](const D3& x, const std::vector<D3>& set, double reach) { for (const D3& y : set) if (lenD(x - y) <= delta + 0.5 * reach) return true; return false; };
      (void)within;
      if (rim.empty() != file.empty()) { why = "one whole solid, but the file's faces are not all of its boundary (caps without edges, or edges without caps)"; return false; }
      for (const D3& x : rim) if (!near(x, file, stepF)) { why = "one whole solid, but a rim of one of its caps is no edge of the file: the file's faces are a part of the whole surfaces (trimmed)"; return false; }
      for (const D3& x : file) if (!near(x, rim, step)) { why = "one whole solid, but an edge of the file is no rim of its caps: the file's faces are a part of the whole surfaces (trimmed)"; return false; }
    }
    return true;
  }
  if (!have && !cells) { why = "the whole solids of the file do not tell its inside from its outside"; return false; }
  // (outside every primitive is outside the solid: a file turned inside out says the opposite everywhere)
  if (table.count(0u) && table[0u]) for (auto& [b, v] : table) v = !v;

  // ---- the Boolean, and its edges against the file's
  const double delta = 5e-4 * diag + 10 * tol; std::string last = "nothing tried";
  // (the file's solid may be one piece of what the whole solids give - a difference that fell apart, each piece written
  // as a solid of its own. Then the result has all the file's edges and more; it is cut down to a box around what the
  // file shows - one more whole solid, "and inside the box" in the formula - and compared again. The box must pass
  // between the pieces: where it cuts one, the edges are not the file's.)
  auto rebuilt = [&](const std::shared_ptr<NurbsExpr>& e, bool& extra, const NurbsCsg* given = nullptr) -> bool {
    extra = false;
    NurbsCsg R;
    try { if (given) R = *given; else R = evaluate(*e); } catch (const ncut_detail::Unsupported& x) { last = std::string("the Boolean of the whole solids: ") + x.what(); return false; } catch (const BoolError& x) { last = std::string("the Boolean of the whole solids: ") + x.what(); return false; }
    if (!R.closed || R.faces.empty() || !(R.volume > 0)) { last = "the Boolean of the whole solids is not a closed solid"; return false; }
    // the intersection curves of the result, and the file's edges between primitives, as polylines
    std::vector<std::vector<D3>> mine, theirs;
    { std::vector<std::vector<nbool_detail::DPatch>> dp(R.patches.size());
      for (size_t s = 0; s < R.patches.size(); ++s) for (const BezierPatch& p : R.patches[s]) dp[s].push_back(nbool_detail::toD(p));
      // (a curve with the same patch on both sides is no edge of the solid: a whole solid whose boundary runs through
      // material that stays - the plane of a blind hole's bottom, across the body around the hole - cuts the faces there, no more)
      std::map<int, std::vector<std::pair<int, int>>> sidesOf;
      for (const CsgFace& cf : R.faces) for (int id : cf.edges) sidesOf[id].push_back({cf.solid, cf.patch});
      for (const CsgFace& cf : R.faces) {
        const int nP = (int)cf.polygon.size(), nL = (int)cf.edges.size();
        for (int i = 0; i < nL; ++i) {
          if (cf.onSide.size() == cf.edges.size() && cf.onSide[(size_t)i]) continue;
          { const auto& sd = sidesOf[cf.edges[(size_t)i]]; if (sd.size() == 2 && sd[0] == sd[1]) continue; }
          const int from = cf.first[(size_t)i], next = i + 1 < nL ? cf.first[(size_t)i + 1] : nP + cf.first[0]; std::vector<D3> line;
          for (int j = from; j <= next; ++j) { const auto& st = cf.polygon[(size_t)(j % nP)]; double N[4], Ns[4], Nt[4]; nbool_detail::evalD(dp[(size_t)cf.solid][(size_t)cf.patch], st[0], st[1], N, Ns, Nt); line.push_back({N[0] / N[3], N[1] / N[3], N[2] / N[3]}); }
          mine.push_back(std::move(line));
        }
      }
    }
    for (size_t ei = 0; ei < in.edges.size(); ++ei) {
      if (ed[ei].pts.empty() || primOf[(size_t)in.faces[(size_t)uses[ei][0].face].surf] == primOf[(size_t)in.faces[(size_t)uses[ei][1].face].surf]) continue;
      theirs.push_back(edgePoints(in, in.edges[ei], 1024));  // (the file's own curve, densely: a coarse polyline would stand off a curved edge)
    }
    // (every edge of the file between two surfaces: where a block's plane lies in the plane of a whole solid's cap -
    // a bent tube cut by the plane of its own end - the rim of that cap is an intersection curve of the result, and an
    // edge of the file, though one between a surface and the cap of its own solid. A curve of the result must run
    // along SOME edge of the file; every edge of the file between two primitives must be covered by a curve of the result.)
    std::vector<std::vector<D3>> theirsAll = theirs;
    for (size_t ei = 0; ei < in.edges.size(); ++ei) {
      if (ed[ei].pts.empty() || primOf[(size_t)in.faces[(size_t)uses[ei][0].face].surf] != primOf[(size_t)in.faces[(size_t)uses[ei][1].face].surf]) continue;
      theirsAll.push_back(edgePoints(in, in.edges[ei], 1024));
    }
    auto far = [&](const std::vector<std::vector<D3>>& from, const std::vector<std::vector<D3>>& to) {
      std::vector<std::array<D3, 2>> box(to.size());  // (the box of each polyline: a polyline further away than the best so far is skipped)
      for (size_t i = 0; i < to.size(); ++i) { box[i] = {D3{1e300, 1e300, 1e300}, D3{-1e300, -1e300, -1e300}}; for (const D3& x : to[i]) for (size_t k = 0; k < 3; ++k) { box[i][0][k] = std::min(box[i][0][k], x[k]); box[i][1][k] = std::max(box[i][1][k], x[k]); } }
      double worst = 0;
      for (const auto& line : from) for (const D3& p : line) {
        double best = 1e300;
        for (size_t i = 0; i < to.size(); ++i) {
          double d2 = 0; for (size_t k = 0; k < 3; ++k) { const double d = std::max(0.0, std::max(box[i][0][k] - p[k], p[k] - box[i][1][k])); d2 += d * d; }
          if (d2 >= best * best) continue;
          const auto& l = to[i];
          for (size_t k = 0; k + 1 < l.size(); ++k) {
            const D3 ab = l[k + 1] - l[k]; const double L = dotD(ab, ab), t = L > 0 ? std::min(1.0, std::max(0.0, dotD(p - l[k], ab) / L)) : 0;
            best = std::min(best, lenD(p - (l[k] + ab * t)));
          }
        }
        worst = std::max(worst, best);
      }
      return worst;
    };
    const double a = far(mine, cutPlanes ? theirsAll : theirs), b = far(theirs, mine);
    extra = a > delta && b <= delta;  // (everything the file has, and more: perhaps the file holds one piece of several)
    if (a > delta || b > delta) { char buf[200]; std::snprintf(buf, sizeof buf, "the solid rebuilt from the whole solids does not have the file's edges (an edge of it %.2g from the file's, an edge of the file %.2g from its)", a, b); last = buf; return false; }
    // (a whole piece of a primitive's boundary that no curve crosses - a void of it, say - has no edge to compare: the shells are counted)
    if (R.S > fileShells) extra = true;
    if (R.S != fileShells) { last = "the solid rebuilt from the whole solids has " + std::to_string(R.S) + " shells, the file's has " + std::to_string(fileShells); return false; }
    out = toMixed(R); out.freeform = e;
    const MTopo t = analyze(out);
    if (!t.closed || std::fabs(volume(out) - R.volume) > detail::twoVolumesBound(R.volume, 1e-4, 1e-3)) { last = "the solid rebuilt from the whole solids does not agree with its table (internal error)"; return false; }
    return true;
  };
  if (cells) {
    // ---- the cells of the whole solids' boundaries that the file's loops bound (step_cells.hpp), and the same checks
    std::vector<CellEdge> ce;
    for (size_t ei = 0; ei < in.edges.size(); ++ei) {
      if (ed[ei].pts.empty()) continue; CellEdge E;
      for (int w = 0; w < 2; ++w) { const LooseBFace& f = in.faces[(size_t)uses[ei][(size_t)w].face]; E.prim[w] = primOf[(size_t)f.surf]; E.surf[w] = f.surf; E.fwd[w] = uses[ei][(size_t)w].fwd; E.same[w] = f.same; }
      if (E.prim[0] < 0 || E.prim[1] < 0) { why = "a surface of the file without a whole solid"; return false; }
      if (E.prim[0] == E.prim[1]) continue;
      E.pts = edgePoints(in, in.edges[ei], 256); if (E.pts.size() < 2) continue;
      E.lo = E.hi = E.pts[0]; for (const D3& x : E.pts) for (size_t k = 0; k < 3; ++k) { E.lo[k] = std::min(E.lo[k], x[k]); E.hi[k] = std::max(E.hi[k], x[k]); }
      ce.push_back(std::move(E));
    }
    if (ce.empty()) { why = "no edge between two whole solids"; return false; }
    if (std::getenv("GEONEL_STEPDBG")) { std::fprintf(stderr, "dbg cells: %zu whole solids (kinds:", prims.size()); for (const Prim& P : prims) std::fprintf(stderr, " %d/%zu", P.kind, P.kind == 0 || P.kind >= 4 ? P.ns.patches.size() : (size_t)0); std::fprintf(stderr, "), %zu edges of the file between them\n", ce.size()); }
    auto e = std::make_shared<NurbsExpr>(); e->solids = ex.solids; e->formula = [](unsigned bits) { return (bits & 1u) != 0; };
    std::vector<std::vector<int>> surfsOf(prims.size()); for (size_t si = 0; si < NS; ++si) if (usedSurf[si] && primOf[si] >= 0) surfsOf[(size_t)primOf[si]].push_back((int)si);
    CsgGroup group; NurbsCsg R; std::string whyCells;
    auto arrange = [&]() -> bool {
      try { R = booleanManyPicked(e->solids, [&](const NurbsCsg& C) { return cellsOfFile(C, ce, feet, surfsOf, delta, group); }); return true; }
      catch (const ncut_detail::Unsupported& x) { whyCells = std::string("the cells of the whole solids: ") + x.what(); }
      catch (const BoolError& x) { whyCells = std::string("the cells of the whole solids: ") + x.what(); }
      return false;
    };
    if (!arrange()) { why = whyCells; return false; }
    e->groups.push_back(group);
    bool extra = false; if (rebuilt(e, extra, &R)) return true;
    why = last; return false;
  }
  for (int attempt = 0; attempt < 2; ++attempt) {
    if (attempt == 1) { if (table.count(0u)) break; for (auto& [b, v] : table) v = !v; }  // (not known which way round the file is: the other way)
    // (a combination that no sector beside an edge showed - deep inside three solids that were united, say - takes the
    // value of the combinations nearest to it, those that differ in the fewest solids: the majority of them, outside on a
    // tie. A guess like the rest of the table: the edges below decide.)
    std::map<unsigned, bool> tb = table;
    { const unsigned nAll = (unsigned)ex.solids.size();
      for (unsigned bits = 1; bits < (1u << nAll); ++bits) {
        if (table.count(bits)) continue; int best = 99, in = 0, out = 0;
        for (const auto& [kb, v] : table) { int dist = 0; for (unsigned x = kb ^ bits; x; x &= x - 1) ++dist; if (dist < best) { best = dist; in = out = 0; } if (dist == best) (v ? in : out)++; }
        tb[bits] = in > out;
      } }
    auto e = std::make_shared<NurbsExpr>(); e->solids = ex.solids; e->formula = [tb](unsigned bits) { const auto it = tb.find(bits); return it != tb.end() && it->second; };
    bool extra = false; if (rebuilt(e, extra)) return true;
    if (!extra || e->solids.size() >= 12) continue;
    const std::string first = last;
    D3 blo{1e300, 1e300, 1e300}, bhi{-1e300, -1e300, -1e300};
    auto grow2 = [&](const D3& x) { for (size_t k = 0; k < 3; ++k) { blo[k] = std::min(blo[k], x[k]); bhi[k] = std::max(bhi[k], x[k]); } };
    for (const D3& v : in.verts) grow2(v);
    for (size_t ei = 0; ei < in.edges.size(); ++ei) if (!uses[ei].empty()) for (const D3& x : edgePoints(in, in.edges[ei], 32)) grow2(x);
    // (the grid of the box: 1/4096 for a box of the size 1/64 and more, 1/4096 of the power of two at or below its size for a smaller one - as above)
    const double m = 0.02 * lenD(bhi - blo); const int gb = lenD(bhi - blo) > 0 && lenD(bhi - blo) < 1.0 / 64 ? 12 - (int)std::floor(std::log2(lenD(bhi - blo))) : 12; auto grid = [gb](double x) { return Q::fromDouble(std::ldexp(std::round(std::ldexp(x, gb)), -gb)); };
    NurbsSolid around;
    try { if (!nurbsSolidOfPlanar(toMixed(makeBox(grid(blo[0] - m), grid(blo[1] - 1.07 * m), grid(blo[2] - 1.13 * m), grid(bhi[0] + 1.19 * m), grid(bhi[1] + 1.23 * m), grid(bhi[2] + 1.29 * m))), around)) { last = first; continue; } }
    catch (const BoolError&) { last = first; continue; }
    const unsigned nb = (unsigned)e->solids.size();
    auto e2 = std::make_shared<NurbsExpr>(); e2->solids = e->solids; e2->solids.push_back(around);
    e2->formula = [tb, nb](unsigned bits) { if (!((bits >> nb) & 1u)) return false; const auto it = tb.find(bits & ((1u << nb) - 1u)); return it != tb.end() && it->second; };
    if (rebuilt(e2, extra)) return true;
    last = first + " | as one piece, inside a box around what the file shows: " + last;
  }
  why = last; return false;
}
}  // namespace steptrim_detail

inline bool revolvedSolidOfBrep(const LooseBrep& in, double tol, MixedSolid& out, std::string& why);
namespace steptrim_detail {
inline bool trimmedSolidOfBrepFormula(const LooseBrep& in, double tol, MixedSolid& out, std::string& why) {
  // (faces on cones or tori: refused at once until 2026-12-07; now their whole cones and rings are whole solids of the
  // formula. A solid of revolution that the reader after this one takes in from its profile is left to that reader,
  // as before - asked here first, it answers within a fraction of a second.)
  { bool roundFaces = false; for (const LooseBFace& f : in.faces) if (f.surf >= 0 && f.surf < (int)in.surfs.size()) { const LooseSurface& S = in.surfs[(size_t)f.surf]; if (!S.nurbs && (S.kind == 3 || S.kind == 4)) roundFaces = true; }
    if (roundFaces) {
      if (steptrim_detail::trimmedSolidOfBrepWith(in, tol, out, why, false)) return true;  // (never: the reason as it always was)
      { MixedSolid m; std::string w; if (revolvedSolidOfBrep(in, tol, m, w)) return false; }
      std::string why1; if (steptrim_detail::trimmedSolidOfBrepWith(in, tol, out, why1, false, false, true, true)) return true;
      std::string why2; if (steptrim_detail::trimmedSolidOfBrepWith(in, tol, out, why2, true, false, true, true)) return true;
      why += " | with its whole cones and rings: " + why1;
      return false;
    } }
  if (steptrim_detail::trimmedSolidOfBrepWith(in, tol, out, why, false)) return true;
  std::string why2; if (steptrim_detail::trimmedSolidOfBrepWith(in, tol, out, why2, true)) return true;
  // (whole surfaces with an open end that is not flat: ruled surfaces, to be closed up along their rulings?)
  if (why.find("a loop of open edges is not planar") != std::string::npos) {
    std::string why3; if (steptrim_detail::trimmedSolidOfBrepWith(in, tol, out, why3, false, false, false, true)) return true;
    std::string why4; if (steptrim_detail::trimmedSolidOfBrepWith(in, tol, out, why4, true, false, false, true)) return true;
    why += " | closed up along the rulings: " + why3;
    return false;
  }
  // (the file's faces are a part of the one whole solid: cut by a plane that lies in the plane of one of its caps?)
  if (why.rfind("one whole solid, but", 0) == 0) {
    std::string why3; if (steptrim_detail::trimmedSolidOfBrepWith(in, tol, out, why3, false, true)) return true;
    std::string why4; if (steptrim_detail::trimmedSolidOfBrepWith(in, tol, out, why4, true, true)) return true;
    why += " | as a whole solid cut by the planes that are not its caps: " + why3;
  }
  return false;
}
}  // namespace steptrim_detail
// A solid of a file with trimmed faces. First as whole solids and a formula (the ways above, as they were). What they
// refuse - and the reader of solids of revolution after them refuses too, so that nothing that was read is read
// another way - is tried as whole solids and the cells of their boundaries that the file's loops bound
// (step_cells.hpp; nurbs_trim.hpp): the whole solids need not tell the file's inside from its outside then.
// (2026-12-08: the cells are tried only where cellReading() is set. On the real-model corpus they read no solid yet and
// 10 solids that were refused within the minute then ran out of it - docs/DECISIONS.md, 2026-12-08. tests_cells sets it.)
inline bool& cellReading() { static bool on = false; return on; }
inline bool trimmedSolidOfBrep(const LooseBrep& in, double tol, MixedSolid& out, std::string& why) {
  steptrim_detail::weldedLast() = false;
  if (steptrim_detail::trimmedSolidOfBrepFormula(in, tol, out, why)) return true;
  { MixedSolid m; std::string w; if (revolvedSolidOfBrep(in, tol, m, w)) return false; }
  if (cellReading()) {
    std::string why1; if (steptrim_detail::trimmedSolidOfBrepWith(in, tol, out, why1, false, false, true, true, true)) return true;
    std::string why2; if (steptrim_detail::trimmedSolidOfBrepWith(in, tol, out, why2, true, false, true, true, true)) return true;
    why += " | as whole solids and the cells the file's loops bound: " + why1;
  }
  // (last, so that nothing that was read is read another way: whole free-form surfaces and the bands of cylinders or
  // cones between them welded into one whole solid - step_welded.hpp. What is not of that kind is refused at once.)
  { NurbsSolid ns; std::string why3;
    if (steptrim_detail::weldedSolidOfBrep(in, tol, ns, why3)) {
      try { out = toMixed(ns); steptrim_detail::weldedLast() = true; return true; }
      catch (const BoolError& e) { why3 = std::string("the welded solid: ") + e.what(); }
    }
    why += " | as whole surfaces and bands welded into one solid: " + why3; }
  return false;
}

inline const bool g_trimmedReaderSet = (trimmedReader() = &trimmedSolidOfBrep, true);


// ------------------------------------------------------------------------------------------------ prisms
// A prism: a flat outline pushed straight along a direction - the commonest part there is (a sketch, extruded), and
// with a spline in its outline no solid of the two ways above: its curved walls are free-form surfaces that close up
// only together with the planes and cylinders between them, and its caps have holes (docs/DECISIONS.md, 2026-12-06:
// 17 solids of the real-model corpus are of this kind, among them three whose reading did not end). It is taken in
// face by face, without a Boolean:
//   * two planes across one direction d (the caps), one face on each; every corner of the file lies in one of them;
//   * every other face is a wall along d between the caps: on a plane along d, on a cylinder along d, or on a free-form
//     surface that is a curve pushed along d (degree 1 that way, two rows of control points, the second the first
//     moved by one vector) and is whole across (the face's bottom edge is the whole of the surface's side; along d
//     the surface may be longer than the prism - the caps cut it).
// The exact solid: the bottom plane with a rational normal and level, the vector E from it to the top plane; every
// loop of the bottom cap as pieces - the row of a free-form wall as the file gives it (its numbers as the simplest
// rationals within 1e-12, set into the bottom plane; ends of neighbouring pieces within tol are one point), a straight
// piece under a plane, arcs of conics under a cylinder (through the corners of the file, each at most a quarter turn;
// they follow the circle of the file as closely as its corners lie on it - they are not the circle itself: the corners
// of the file are not on it exactly) - each pushed along E (nurbs.hpp: extrude). The walls of a loop with their two
// caps are a whole NURBS solid (solidFrom); the solid of the file is the outer loop's solid without the inner loops'
// solids, and that is put together directly: the faces of all of them, those of the holes turned over, the rims of
// the holes as inner loops of the outer solid's caps. Every vertex is a rational point; nothing is cut.
// What makes the result right: (1) the walls are the file's own surfaces up to tol (checked control point by control
// point, corner by corner); (2) closed, one shell, genus = number of holes; (3) the volume agrees with the NURBS
// side's integral of the loops' solids (another implementation), and every loop's solid has, to 1e-4, the area inside
// the file's own edge curves of that loop times the height - a net for an arc taken the wrong way round; the loops
// of a cap lie apart, the holes inside the outline and none inside another (polygons of the file's edges, in doubles);
// (4) every corner of the file is within tol of a vertex of the result.
// The result keeps what it is made of (MixedSolid::freeform: the outer solid, and the holes made longer at both ends
// so that their ends lie in no plane of the outer solid), so it is an operand of the way through boxes.
// False, with the reason: anything else. Nothing is taken that is not a prism.
namespace steptrim_detail {
// What the faces of a B-rep are to a prism: the direction d of its free-form walls (each a curve pushed along d), and
// every face a cap (a plane across d) or a wall (a plane along d, a cylinder along d, a free-form surface pushed
// along d). False, with the reason: a face that is neither. (The first part of prismOfBrep and of steppedPrismOfBrep.)
struct PrismFaces {
  struct Side { int face; bool fwd; };
  struct Ext { bool is = false, alongV = true; D3 e{{0, 0, 0}}; };
  enum { Cap = 0, WallPlane = 1, WallCyl = 2, WallFree = 3 };
  std::vector<LooseSurface> S; std::vector<std::vector<Side>> uses; std::vector<Ext> ext; std::vector<char> usedSurf; D3 d{{0, 0, 0}}; std::vector<int> kindOf, caps;
};
inline bool prismFaces(const LooseBrep& in, double tol, PrismFaces& K, std::string& why) {
  using Side = PrismFaces::Side; using Ext = PrismFaces::Ext; enum { Cap = PrismFaces::Cap, WallPlane = PrismFaces::WallPlane, WallCyl = PrismFaces::WallCyl, WallFree = PrismFaces::WallFree };
  const size_t NS = in.surfs.size(), NF = in.faces.size();
  if (NF < 3 || in.verts.empty()) { why = "fewer than three faces"; return false; }
  // ---- the surfaces: what kind (a plane, cylinder... written as a B-spline is that kind)
  std::vector<LooseSurface>& S = K.S; S = in.surfs; std::vector<char> seen(in.surfs.size(), 0);  // seen: a B-spline surface taken for a plane or a cylinder
  for (size_t si = 0; si < S.size(); ++si) { LooseSurface& s = S[si]; if (s.kind < 0 && s.nurbs && !s.pts.empty()) { LooseSurface c = s; bool flip = false; if (step_detail::recognize(c, 0.5 * tol, flip)) { s = c; seen[si] = 1; } } }
  std::vector<std::vector<Side>>& uses = K.uses; uses.assign(in.edges.size(), {});
  for (size_t fi = 0; fi < NF; ++fi) {
    const LooseBFace& f = in.faces[fi];
    if (f.shell != 0) { why = "a void"; return false; }
    if (f.surf < 0 || f.surf >= (int)NS) { why = "a face without a surface"; return false; }
    for (const auto& l : f.loops) for (const LooseUse& u : l) {
      if (u.edge < 0 || u.edge >= (int)in.edges.size()) { why = "a loop with an unknown edge"; return false; }
      const LooseEdge& e = in.edges[(size_t)u.edge]; if (e.v0 < 0 || e.v1 < 0 || e.v0 >= (int)in.verts.size() || e.v1 >= (int)in.verts.size()) { why = "an edge without its ends"; return false; }
      uses[(size_t)u.edge].push_back(Side{(int)fi, u.fwd});
    }
  }
  for (const auto& u : uses) if (!u.empty() && u.size() != 2) { why = "an edge that is not shared by two faces"; return false; }
  // ---- the free-form surfaces: each a curve pushed along one vector
  std::vector<Ext>& ext = K.ext; ext.assign(NS, Ext()); std::vector<char>& usedSurf = K.usedSurf; usedSurf.assign(NS, 0); for (const LooseBFace& f : in.faces) usedSurf[(size_t)f.surf] = 1;
  D3& d = K.d; bool haveD = false;
  // (way 0: the rows along u, pushed along v; way 1: the other way round. along: only a push along this direction counts)
  // (The push must be told from no push at all: longer than four times the tolerance. A gasket 0.1 mm thick in a file
  // in metres, read at 1e-5, is ten times the tolerance thick - docs/DECISIONS.md, 2026-12-06, the thin plates.)
  auto pushed = [&](const step_detail::Nurbs& nb, const D3* along) {
    Ext x;
    for (int way = 0; way < 2 && !x.is; ++way) {
      const bool alongV = way == 0; if (alongV ? !(nb.dv == 1 && nb.nv == 2) : !(nb.du == 1 && nb.nu == 2)) continue;
      const int n = alongV ? nb.nu : nb.nv; D3 mean{{0, 0, 0}}; bool good = true;
      auto at = [&](int i, int row) { return alongV ? (size_t)i * (size_t)nb.nv + (size_t)row : (size_t)row * (size_t)nb.nv + (size_t)i; };
      for (int i = 0; i < n; ++i) mean = mean + (D3(nb.xyz[at(i, 1)]) - D3(nb.xyz[at(i, 0)])) * (1.0 / n);
      for (int i = 0; i < n && good; ++i) { if (lenD(D3(nb.xyz[at(i, 1)]) - D3(nb.xyz[at(i, 0)]) - mean) > tol) good = false; if (std::fabs(nb.w[at(i, 1)] - nb.w[at(i, 0)]) > 1e-12 * std::max(1.0, std::fabs(nb.w[at(i, 0)]))) good = false; }
      if (good && lenD(mean) > 4 * tol && (!along || lenD(crossD(unitD(mean), *along)) < 1e-6)) { x.is = true; x.alongV = alongV; x.e = mean; }
    }
    return x;
  };
  for (size_t si = 0; si < NS; ++si) {
    if (!usedSurf[si] || S[si].kind >= 0) continue;
    if (!S[si].nurbs) { why = "a face on a surface of the kind " + S[si].type + ": no wall of a prism"; return false; }
    const Ext x = pushed(*S[si].nurbs, nullptr);
    if (!x.is) { why = "a free-form surface that is not a curve pushed along a line: no wall of a prism"; return false; }
    ext[si] = x;
    if (!haveD) { d = unitD(x.e); haveD = true; } else if (lenD(crossD(unitD(x.e), d)) > 1e-6) { why = "free-form walls along two directions: no prism"; return false; }
  }
  if (!haveD) { why = "no free-form face"; return false; }
  // (A B-spline surface that is within the tolerance of a plane or a cylinder was taken for one above. Where it is a
  // curve pushed along d, it is a wall as the file gives it - the curve itself, not the line or the circle near it:
  // on real parts a few mm in size, in a file in metres, the walls taken for planes changed the volume by 3e-4.)
  for (size_t si = 0; si < NS; ++si) if (usedSurf[si] && seen[si] && in.surfs[si].nurbs) { const Ext x = pushed(*in.surfs[si].nurbs, &d); if (x.is) { ext[si] = x; S[si] = in.surfs[si]; } }
  // ---- the faces: caps and walls
  std::vector<int>& kindOf = K.kindOf; kindOf.assign(NF, -1); std::vector<int>& caps = K.caps; caps.clear();
  for (size_t fi = 0; fi < NF; ++fi) {
    const LooseSurface& s = S[(size_t)in.faces[fi].surf];
    if (s.kind < 0) kindOf[fi] = WallFree;
    else if (s.kind == 0) { const D3 n = unitD(arr(s.a)); if (lenD(crossD(n, d)) < 1e-6) { kindOf[fi] = Cap; caps.push_back((int)fi); } else if (std::fabs(dotD(n, d)) < 1e-6) kindOf[fi] = WallPlane; else { why = "a plane that is neither along nor across the direction of the free-form walls: no prism"; return false; } }
    else if (s.kind == 1) { if (lenD(crossD(unitD(arr(s.a)), d)) < 1e-6) kindOf[fi] = WallCyl; else { why = "a cylinder that is not along the direction of the free-form walls: no prism"; return false; } }
    else { why = "a face on a surface of the kind " + s.type + ": no wall of a prism"; return false; }
  }
  return true;
}

inline bool prismOfBrep(const LooseBrep& in, double tol, MixedSolid& out, std::string& why) {
  using heal_detail::simplestNear; using step_detail::snapQ;
  enum { Cap = PrismFaces::Cap, WallPlane = PrismFaces::WallPlane, WallCyl = PrismFaces::WallCyl, WallFree = PrismFaces::WallFree };
  PrismFaces K; if (!prismFaces(in, tol, K, why)) return false;
  const std::vector<LooseSurface>& S = K.S; const std::vector<std::vector<PrismFaces::Side>>& uses = K.uses; const std::vector<PrismFaces::Ext>& ext = K.ext; const std::vector<char>& usedSurf = K.usedSurf; const D3 d = K.d; const std::vector<int>& kindOf = K.kindOf; const std::vector<int>& caps = K.caps;
  const size_t NS = in.surfs.size(), NF = in.faces.size(); const double TWO_PI = 2 * M_PI;
  if (caps.size() != 2) { why = "a prism has two faces across its direction, the file has " + std::to_string(caps.size()); return false; }
  auto levelOf = [&](int fi) { return dotD(d, arr(S[(size_t)in.faces[(size_t)fi].surf].o)); };
  int fB = caps[0], fT = caps[1]; if (levelOf(fB) > levelOf(fT)) std::swap(fB, fT);
  const double lo = levelOf(fB), hi = levelOf(fT), H = hi - lo;
  // (every corner must be at one of the two levels and not at the other: the caps are more than four times the tolerance apart)
  if (!(H > 4 * tol)) { why = "the two faces across the direction lie in one plane"; return false; }
  std::vector<char> usedVert(in.verts.size(), 0);
  for (size_t ei = 0; ei < in.edges.size(); ++ei) if (!uses[ei].empty()) { usedVert[(size_t)in.edges[ei].v0] = 1; usedVert[(size_t)in.edges[ei].v1] = 1; }
  for (size_t v = 0; v < in.verts.size(); ++v) if (usedVert[v]) { const double h = dotD(d, in.verts[v]); if (std::fabs(h - lo) > tol && std::fabs(h - hi) > tol) { why = "a corner between the two caps: no prism"; return false; } }
  // ---- the exact frame: the bottom plane nq.x = c0, the top plane nq.x = c1, E from the one to the other
  V3 nq(Q(0), Q(0), Q(0));
  { int big = 0; for (int k = 1; k < 3; ++k) if (std::fabs(d[(size_t)k]) > std::fabs(d[(size_t)big])) big = k;
    for (int k = 0; k < 3; ++k) nq[k] = k == big ? Q(d[(size_t)big] > 0 ? 1 : -1) : simplestNear(d[(size_t)k] / std::fabs(d[(size_t)big]), 1e-9); }
  const Q nn = dot(nq, nq); const double ln = std::sqrt(nn.toDouble());
  // (the levels as the file has them, to 1e-12: the simplest numbers within the tolerance would do for the place of the
  // caps, but not for the height - a plate 3 mm thick in a file in metres, read at 1e-5, was 0.03 % too thick)
  const Q c0 = snapQ(lo * ln), c1 = snapQ(hi * ln); const V3 E = nq * ((c1 - c0) / nn);
  auto intoBottom = [&](const V3& p) { return p - nq * ((dot(nq, p) - c0) / nn); };
  // (points of the bottom that the file means as one - the end of one piece and the start of the next - are one point)
  std::vector<D3> reps; std::map<std::array<long long, 3>, std::vector<int>> grid;
  auto welded = [&](const D3& x) {
    const std::array<long long, 3> c{{(long long)std::floor(x[0] / tol), (long long)std::floor(x[1] / tol), (long long)std::floor(x[2] / tol)}};
    for (long long dx = -1; dx <= 1; ++dx) for (long long dy = -1; dy <= 1; ++dy) for (long long dz = -1; dz <= 1; ++dz) {
      const auto it = grid.find({{c[0] + dx, c[1] + dy, c[2] + dz}}); if (it == grid.end()) continue;
      for (int r : it->second) if (lenD(reps[(size_t)r] - x) <= tol) return reps[(size_t)r];
    }
    grid[c].push_back((int)reps.size()); reps.push_back(x); return x;
  };
  auto exact = [&](const D3& x) { return intoBottom(V3(snapQ(x[0]), snapQ(x[1]), snapQ(x[2]))); };
  auto corner = [&](const D3& x) { return exact(welded(x)); };
  auto down = [&](const D3& x) { return x - d * (dotD(d, x) - lo); };  // (doubles: the point of the bottom plane under x)
  // ---- the loops of the bottom cap: the pieces of the outline
  struct Loop { std::vector<NurbsCurve> pieces; NurbsSolid ns; double vol = 0, fileArea = 0, sag = 0; std::vector<std::array<double, 2>> poly; };  // (poly: points of the file's own edge curves, in the frame ex, ey; fileArea: the area inside them; sag: how far a curve may be from its polygon)
  std::vector<Loop> loops; std::vector<int> below(NF, 0), above(NF, 0); std::vector<char> rowUsed(NS, 0);
  D3 ex{{std::fabs(d[0]) < 0.6 ? 1.0 : 0.0, std::fabs(d[0]) < 0.6 ? 0.0 : 1.0, 0}}; ex = unitD(ex - d * dotD(ex, d)); const D3 ey = crossD(d, ex);
  // (the ends of the rows first: where a row ends, its end is the point - a corner of the file near it is that point)
  for (size_t si = 0; si < NS; ++si) if (usedSurf[si] && ext[si].is) { const step_detail::Nurbs& nb = *S[si].nurbs; const bool aV = ext[si].alongV; const int n = aV ? nb.nu : nb.nv;
    for (int row = 0; row < 2; ++row) for (int i : {0, n - 1}) welded(down(D3(nb.xyz[aV ? (size_t)i * (size_t)nb.nv + (size_t)row : (size_t)row * (size_t)nb.nv + (size_t)i]))); }
  for (const auto& l : in.faces[(size_t)fB].loops) {
    Loop L; std::vector<std::array<double, 2>>& poly = L.poly;
    for (const LooseUse& u : l) {
      const LooseEdge& e = in.edges[(size_t)u.edge]; const auto& us = uses[(size_t)u.edge];
      const int g = us[0].face == fB ? us[1].face : us[0].face;
      if (g == fB || kindOf[(size_t)g] == Cap) { why = "an edge of a cap that leads to no wall"; return false; }
      ++below[(size_t)g];
      const D3 A = in.verts[(size_t)e.v0], B = in.verts[(size_t)e.v1]; const size_t si = (size_t)in.faces[(size_t)g].surf;
      { const LooseCurve* cv = e.curve >= 0 && e.curve < (int)in.curves.size() ? &in.curves[(size_t)e.curve] : nullptr; const int fine = std::max(1024, cv ? 32 * (int)cv->guide.size() : 0);  // (a spline of hundreds of pieces: many points on every piece)
        std::vector<D3> pts = edgePoints(in, e, fine, fine); if (!u.fwd) std::reverse(pts.begin(), pts.end()); for (const D3& x : pts) poly.push_back({{dotD(x, ex), dotD(x, ey)}});
        for (size_t i = 0; i + 2 < pts.size(); ++i) { const D3 c = pts[i + 2] - pts[i]; const double l = lenD(c); L.sag = std::max(L.sag, l > 0 ? lenD(crossD(pts[i + 1] - pts[i], c)) / l : lenD(pts[i + 1] - pts[i])); } }
      if (kindOf[(size_t)g] == WallPlane) {
        if (lenD(A - B) <= tol) { why = "an edge under a flat wall that has no length"; return false; }
        L.pieces.push_back(NurbsCurve::make(1, {Q(0), Q(0), Q(1), Q(1)}, {corner(A), corner(B)}));
      } else if (kindOf[(size_t)g] == WallCyl) {
        const LooseSurface& C = S[si]; const D3 c = down(arr(C.o)); const double r = C.r;
        if (!(r > 10 * tol) || std::fabs(lenD(A - c) - r) > tol || std::fabs(lenD(B - c) - r) > tol) { why = "an edge under a round wall whose ends are not on the wall's cylinder"; return false; }
        auto angle = [&](const D3& x) { return std::atan2(dotD(x - c, ey), dotD(x - c, ex)); };
        auto turn = [&](double a) { a = std::fmod(a, TWO_PI); if (a < 0) a += TWO_PI; return a; };
        const double aA = angle(A); double sweep = TWO_PI; bool ccw = true;
        if (e.v0 != e.v1) {
          const std::vector<D3> pts = edgePoints(in, e, 8); const double sAB = turn(angle(B) - aA), sAM = turn(angle(down(pts[4])) - aA);
          if (!(sAB > 1e-9) || !(sAB < TWO_PI - 1e-9) || std::fabs(sAM - sAB) < 1e-9 || !(sAM > 1e-9)) { why = "an edge under a round wall: the file does not say clearly which arc it is"; return false; }
          ccw = sAM < sAB; sweep = ccw ? sAB : TWO_PI - sAB;
        }
        const int n = std::max(e.v0 == e.v1 ? 4 : 1, (int)std::ceil(sweep / (M_PI / 2) - 1e-9)); const double h = sweep / (2 * n), sg = ccw ? 1 : -1;
        auto on = [&](double a, double rad) { return c + ex * (rad * std::cos(a)) + ey * (rad * std::sin(a)); };
        for (int j = 0; j < n; ++j) {
          const D3 P0 = j == 0 ? A : on(aA + sg * 2 * h * j, r), P1 = j == n - 1 ? B : on(aA + sg * 2 * h * (j + 1), r), M = on(aA + sg * h * (2 * j + 1), r / std::cos(h));
          L.pieces.push_back(NurbsCurve::make(2, {Q(0), Q(0), Q(0), Q(1), Q(1), Q(1)}, {corner(P0), exact(M), corner(P1)}, {Q(1), snapQ(std::cos(h)), Q(1)}));
        }
      } else {
        if (rowUsed[si]) { why = "two edges of a cap under one free-form wall (the wall is cut, or the edge is): not yet"; return false; }
        rowUsed[si] = 1;
        const step_detail::Nurbs& nb = *S[si].nurbs; const bool aV = ext[si].alongV; const int n = aV ? nb.nu : nb.nv;
        auto at = [&](int i, int row) { return aV ? (size_t)i * (size_t)nb.nv + (size_t)row : (size_t)row * (size_t)nb.nv + (size_t)i; };
        const int bottom = dotD(d, ext[si].e) > 0 ? 0 : 1;
        // (the surface may be longer than the prism is high - the caps cut it: every control point is slid along the
        // surface's own lines into the bottom plane, which leaves the surface what it is)
        for (int i = 0; i < n; ++i) if (dotD(d, D3(nb.xyz[at(i, bottom)])) > lo + tol || dotD(d, D3(nb.xyz[at(i, 1 - bottom)])) < hi - tol) { why = "a free-form wall that does not reach from the one cap to the other"; return false; }
        const D3 P = down(D3(nb.xyz[at(0, bottom)])), Qn = down(D3(nb.xyz[at(n - 1, bottom)]));
        if (e.v0 == e.v1) { if (lenD(P - Qn) > tol) { why = "a closed edge under a free-form wall that is not closed (the wall is cut): not yet"; return false; } }
        else if (!((lenD(P - A) <= tol && lenD(Qn - B) <= tol) || (lenD(P - B) <= tol && lenD(Qn - A) <= tol))) { why = "an edge of a cap that is not the whole side of its free-form wall (the wall is cut): not yet"; return false; }
        std::vector<V3> pts; std::vector<Q> w, kn; bool rational = false;
        for (int i = 0; i < n; ++i) { const D3 x = nb.xyz[at(i, bottom)]; pts.push_back(i == 0 || i == n - 1 ? corner(down(x)) : exact(down(x))); const double wi = nb.w[at(i, bottom)]; w.push_back(snapQ(wi)); if (wi != 1) rational = true; }
        for (double k : aV ? nb.ku : nb.kv) kn.push_back(Q::fromDouble(k));
        if (!rational) w.clear();
        L.pieces.push_back(NurbsCurve::make(aV ? nb.du : nb.dv, kn, pts, w));
      }
    }
    if (L.pieces.empty() || poly.size() < 3) { why = "a loop of a cap without edges"; return false; }
    double a2 = 0; for (size_t i = 0; i < poly.size(); ++i) { const auto& p = poly[i]; const auto& q2 = poly[(i + 1) % poly.size()]; a2 += p[0] * q2[1] - q2[0] * p[1]; }
    L.fileArea = std::fabs(a2) / 2;
    loops.push_back(std::move(L));
  }
  // ---- the loops of a cap lie apart, the holes inside the outline and none inside another. (Nothing is cut when the
  // prism is put together, so this is not found out later. A net in doubles on the points of the file's own edges:
  // what does not pass it is refused. The loops must be farther apart than the tolerance and than the polygons may be
  // from their curves - sag, four times too large for a smooth curve.)
  size_t fileOuter = 0; for (size_t li = 0; li < loops.size(); ++li) if (loops[li].fileArea > loops[fileOuter].fileArea) fileOuter = li;
  { using A2 = std::array<double, 2>; struct Box { double lo[2], hi[2]; }; const size_t CH = 64;
    auto segDist = [](const A2& a, const A2& b, const A2& c, const A2& e) {
      auto cr = [](const A2& o, const A2& p, const A2& q2) { return (p[0] - o[0]) * (q2[1] - o[1]) - (p[1] - o[1]) * (q2[0] - o[0]); };
      auto ptSeg = [](const A2& p, const A2& s, const A2& t) { const double vx = t[0] - s[0], vy = t[1] - s[1], l2 = vx * vx + vy * vy; double u = l2 > 0 ? ((p[0] - s[0]) * vx + (p[1] - s[1]) * vy) / l2 : 0; u = std::max(0.0, std::min(1.0, u)); return std::hypot(p[0] - s[0] - u * vx, p[1] - s[1] - u * vy); };
      const double d1 = cr(a, b, c), d2 = cr(a, b, e), d3 = cr(c, e, a), d4 = cr(c, e, b);
      if (((d1 > 0 && d2 < 0) || (d1 < 0 && d2 > 0)) && ((d3 > 0 && d4 < 0) || (d3 < 0 && d4 > 0))) return 0.0;
      return std::min(std::min(ptSeg(a, c, e), ptSeg(b, c, e)), std::min(ptSeg(c, a, b), ptSeg(e, a, b)));
    };
    auto boxOf = [](const std::vector<A2>& P, size_t s, size_t e) { Box b{{1e300, 1e300}, {-1e300, -1e300}}; for (size_t i = s; i <= e; ++i) { const A2& p = P[i % P.size()]; for (int k = 0; k < 2; ++k) { b.lo[k] = std::min(b.lo[k], p[(size_t)k]); b.hi[k] = std::max(b.hi[k], p[(size_t)k]); } } return b; };
    auto apart = [](const Box& a, const Box& b, double m) { return a.lo[0] > b.hi[0] + m || b.lo[0] > a.hi[0] + m || a.lo[1] > b.hi[1] + m || b.lo[1] > a.hi[1] + m; };
    auto inside = [](const A2& p, const std::vector<A2>& P) { bool in = false; for (size_t i = 0, j = P.size() - 1; i < P.size(); j = i++) if ((P[i][1] > p[1]) != (P[j][1] > p[1]) && p[0] < (P[j][0] - P[i][0]) * (p[1] - P[i][1]) / (P[j][1] - P[i][1]) + P[i][0]) in = !in; return in; };
    std::vector<Box> whole; std::vector<std::vector<Box>> chunks(loops.size());
    for (size_t li = 0; li < loops.size(); ++li) { const auto& P = loops[li].poly; whole.push_back(boxOf(P, 0, P.size() - 1)); for (size_t s = 0; s < P.size(); s += CH) chunks[li].push_back(boxOf(P, s, std::min(s + CH, P.size()))); }
    for (size_t a = 0; a < loops.size(); ++a) for (size_t b = a + 1; b < loops.size(); ++b) {
      const double m = tol + loops[a].sag + loops[b].sag; if (apart(whole[a], whole[b], m)) continue;
      const auto& P = loops[a].poly; const auto& R = loops[b].poly;
      for (size_t ca = 0; ca < chunks[a].size(); ++ca) for (size_t cb = 0; cb < chunks[b].size(); ++cb) {
        if (apart(chunks[a][ca], chunks[b][cb], m)) continue;
        for (size_t i = ca * CH; i < std::min((ca + 1) * CH, P.size()); ++i) for (size_t j = cb * CH; j < std::min((cb + 1) * CH, R.size()); ++j)
          if (segDist(P[i], P[(i + 1) % P.size()], R[j], R[(j + 1) % R.size()]) <= m) { why = "two loops of a cap that touch or cross (or come nearer than the tolerance)"; return false; }
      }
    }
    for (size_t h = 0; h < loops.size(); ++h) { if (h == fileOuter) continue;
      if (!inside(loops[h].poly[0], loops[fileOuter].poly)) { why = "a loop of a cap that lies outside the outline"; return false; }
      for (size_t g = 0; g < loops.size(); ++g) if (g != h && g != fileOuter && inside(loops[h].poly[0], loops[g].poly)) { why = "a loop of a cap that lies inside a hole"; return false; }
    }
  }
  // (the top cap: the same walls, each once more; a wall that does not reach both caps alike is no wall of a prism)
  if (in.faces[(size_t)fT].loops.size() != loops.size()) { why = "the two caps do not have the same number of loops"; return false; }
  for (const auto& l : in.faces[(size_t)fT].loops) for (const LooseUse& u : l) { const auto& us = uses[(size_t)u.edge]; const int g = us[0].face == fT ? us[1].face : us[0].face; if (g == fT || kindOf[(size_t)g] == Cap) { why = "an edge of a cap that leads to no wall"; return false; } ++above[(size_t)g]; }
  for (size_t fi = 0; fi < NF; ++fi) if (kindOf[fi] != Cap && (below[fi] == 0 || below[fi] != above[fi])) { why = "a wall that does not reach both caps alike: no prism"; return false; }
  // ---- every loop's walls and caps: a whole solid
  size_t outer = 0;
  for (size_t li = 0; li < loops.size(); ++li) {
    std::vector<NurbsSurface> walls; for (const NurbsCurve& c : loops[li].pieces) walls.push_back(extrude(c, E));
    try { loops[li].ns = solidFrom(walls); } catch (const BoolError& x) { why = std::string("the walls of a loop of the outline do not make a solid: ") + x.what(); return false; }
    if (loops[li].ns.caps.size() != 2) { why = "the walls of a loop of the outline do not make a solid with two caps"; return false; }
    loops[li].vol = volume(loops[li].ns); if (loops[li].vol > loops[outer].vol) outer = li;
  }
  double expect = loops[outer].vol; for (size_t li = 0; li < loops.size(); ++li) if (li != outer) expect -= loops[li].vol;
  if (!(expect > 0)) { why = "the holes of the outline are larger than the outline"; return false; }
  // (the net: every loop's solid against the area inside the file's own edge curves of that loop, times the height.
  // Measured on the 17 prisms of the corpus: they agree to 2e-6 or better.)
  for (size_t li = 0; li < loops.size(); ++li) if (std::fabs(loops[li].vol - loops[li].fileArea * H) > 1e-4 * std::max(loops[li].vol, loops[li].fileArea * H)) { why = "the solid of the walls of a loop does not have the volume inside the file's edges (an arc taken the wrong way round, or an edge that does not follow its wall)"; return false; }
  if (outer != fileOuter) { why = "the largest loop of the cap is not the loop with the largest solid"; return false; }
  // ---- put together: the outer solid's faces, the holes' faces turned over, the holes' rims as inner loops of the caps
  MixedSolid m = toMixed(loops[outer].ns); int capOf[2] = {-1, -1};  // (the face of the top cap, of the bottom cap)
  for (size_t fi = 0; fi < m.faces.size(); ++fi) if (m.faces[fi].planar && m.faces[fi].patch < 0) capOf[dot(m.faces[fi].pl.n, E).sign() > 0 ? 0 : 1] = (int)fi;
  if (capOf[0] < 0 || capOf[1] < 0) { why = "the outer solid has no two caps (internal error)"; return false; }
  auto turned = [](std::vector<HalfEdge> l) { std::reverse(l.begin(), l.end()); for (HalfEdge& e : l) std::swap(e.from, e.to); return l; };
  for (size_t li = 0; li < loops.size(); ++li) {
    if (li == outer) continue;
    MixedSolid h = toMixed(loops[li].ns); const int nv = (int)m.verts.size(), nt = (int)m.torics.size(), np = (int)m.patches.size();
    for (const MVertex& v : h.verts) m.verts.push_back(v);
    for (const BezierPatch& p : h.patches) m.patches.push_back(p);
    for (MixedSolid::VertOnPatch vp : h.onPatchVerts) { vp.vert += nv; vp.patch += np; m.onPatchVerts.push_back(std::move(vp)); }
    for (MixedSolid::ToricArc a : h.torics) {
      a.mid += nv;
      for (MixedSolid::SurfRef& r : a.through) { if (r.kind == 7 || r.kind == 6) r.idx += np; else if (r.kind == 0) r.pl = m.faces[(size_t)capOf[dot(r.pl.n, E).sign() > 0 ? 0 : 1]].pl; }
      for (MixedSolid::OnPatch& o : a.onPatch) o.patch += np;
      m.torics.push_back(std::move(a));
    }
    for (MFace f : h.faces) {
      for (auto& l : f.loops) { for (HalfEdge& e : l) { e.from += nv; e.to += nv; if (e.mid >= 0) e.mid += nv; e.conic += nt; } l = turned(std::move(l)); }
      if (f.patch >= 0) { f.patch += np; f.outward = !f.outward; m.faces.push_back(std::move(f)); }
      else for (auto& l : f.loops) m.faces[(size_t)capOf[dot(f.pl.n, E).sign() > 0 ? 0 : 1]].loops.push_back(std::move(l));
    }
  }
  // ---- what makes it right
  const MTopo t = analyze(m);
  if (!t.closed || !t.manifold || t.S != 1 || t.genus != (long long)loops.size() - 1) { why = "the prism put together is not one closed solid with as many holes as the outline has (internal error)"; return false; }
  const double v = volume(m);
  if (std::fabs(v - expect) > 1e-6 * std::fabs(expect)) { why = "the prism put together does not have the volume of its loops (internal error)"; return false; }
  for (size_t vi = 0; vi < in.verts.size(); ++vi) {
    if (!usedVert[vi]) continue; bool found = false;
    for (const MVertex& mv : m.verts) { if (lenD(D3{{mv.p[0], mv.p[1], mv.p[2]}} - in.verts[vi]) <= tol) { found = true; break; } }
    if (!found) { why = "a corner of the file is no corner of the prism within the tolerance"; return false; }
  }
  // ---- what it is made of: the outer solid, and the holes made longer at both ends
  if (loops.size() <= 30) try {
    auto e = std::make_shared<NurbsExpr>(); e->solids.push_back(loops[outer].ns);
    const V3 back = E * Q(BigInt(-1), BigInt(4)), longer = E * Q(BigInt(3), BigInt(2));
    for (size_t li = 0; li < loops.size(); ++li) {
      if (li == outer) continue; std::vector<NurbsSurface> walls;
      for (NurbsCurve c : loops[li].pieces) { for (H4& x : c.h) for (int k = 0; k < 3; ++k) x[k] = x[k] + back[k] * x[3]; walls.push_back(extrude(c, longer)); }
      e->solids.push_back(solidFrom(walls));
    }
    e->formula = [](unsigned bits) { return bits == 1u; };
    m.freeform = e;
  } catch (const BoolError&) { m.freeform.reset(); }
  out = std::move(m); return true;
}
}  // namespace steptrim_detail

// ------------------------------------------------------------------------------------------------ stepped prisms
// A stepped prism: caps at more than two levels across the one direction d - a plate with bosses and pockets, a gear
// with a hub - and upright walls between them; or a prism of two levels whose free-form walls are cut (a face is a
// part of its surface's curve). Taken in face by face as the prism above is, without a Boolean, nothing cut:
//   * every cap is a plane across d at one of the levels (levels more than four tolerances apart); every corner of the
//     file lies at a level;
//   * every wall is a rectangle between two levels a < b: one edge at level a, one at level b (both shared with caps),
//     its other edges upright. On a plane along d, on a cylinder along d, or on a free-form surface pushed along d -
//     the whole of the surface's curve, or the part of it between two of its parameters (the wall is cut).
// The exact solid: the levels as rational numbers; every wall's curve in the lowest plane as in prismOfBrep (the end
// of a cut free-form wall is the point of the curve at a rational parameter next to the file's corner, and the walls
// that meet it there take that point for their corner), pushed from every level of the wall to the next: between two
// levels a wall is one patch for each Bezier piece of its curve, so the upright sides of neighbours match whatever
// levels they reach. Between two levels the patches' curves must chain into closed loops that lie apart; a loop inside
// an even number of the others has the solid inside it, and its patches look away from it - that orients every patch
// (the file's own flags are not asked). The level sides that no patch shares chain into the loops of the caps; each
// must be one loop of one cap of the file, and the loop of a cap with the largest area is its outer one, which says
// which way the cap looks.
// What makes the result right: (1) closed and oriented as a solid of patches and caps (nurbs_solid.hpp: analyze); one
// shell, the genus of the file's own faces, edges and corners; (2) the volume against the NURBS side's integral, and
// against the sum over the file's caps of level x area inside the file's own edge curves; every loop of a cap has, to
// 1e-4, the area inside the file's own edge curves; (3) the loops of the walls between two levels, and the loops of
// the caps of one level, lie apart (polygons, in doubles: what does not pass is refused); (4) every corner of the
// file is within tol of a vertex of the result.
// The result has no MixedSolid::freeform: it is not a whole solid of the NURBS side. Its form - caps across one
// direction, every other face a whole patch of two rows between two levels - is what a Boolean can find again.
// False, with the reason: anything else (a wall with a step in it, a level edge between two walls, caps that touch in
// a corner, two cut free-form walls that meet in a corner).
namespace steptrim_detail {
// the part of a curve between two of its parameters, a < b (its ends clamped), as a curve of its own
inline NurbsCurve subCurve(const NurbsCurve& c, const Q& a, const Q& b) {
  using nurbs_detail::Pt;
  const int deg = c.deg; const Q lo = c.uMin(), hi = c.uMax();
  if (!(lo <= a && a < b && b <= hi)) throw BoolError("input", "subCurve: the parameters are not inside the curve");
  std::vector<Q> k = c.k; std::vector<Pt> p; for (const H4& x : c.h) p.push_back({x[0], x[1], x[2], x[3]});
  { int m0 = 0, m1 = 0; for (const Q& y : k) { m0 += y == lo; m1 += y == hi; } if (m0 != deg + 1 || m1 != deg + 1) throw BoolError("unsupported", "subCurve: a curve whose ends are not clamped"); }
  for (const Q& u : {a, b}) { if (u == lo || u == hi) continue; int mult = 0; for (const Q& y : k) mult += y == u; for (; mult < deg; ++mult) nurbs_detail::insertKnot(deg, k, p, u); }
  int s = deg; if (a != lo) { s = 0; while (!(k[(size_t)s] == a && a < k[(size_t)s + 1])) ++s; }   // the last knot equal to a
  int e = (int)p.size(); if (b != hi) { e = 0; while (k[(size_t)e] != b) ++e; }                      // the first knot equal to b
  NurbsCurve r; r.deg = deg;
  for (int i = 0; i <= deg; ++i) r.k.push_back(a);
  for (int i = s + 1; i < e; ++i) r.k.push_back(k[(size_t)i]);
  for (int i = 0; i <= deg; ++i) r.k.push_back(b);
  for (int i = s - deg; i < e; ++i) r.h.push_back({p[(size_t)i][0], p[(size_t)i][1], p[(size_t)i][2], p[(size_t)i][3]});
  nurbs_detail::checkKnots(deg, r.k, r.h.size(), "curve");
  return r;
}
// polygons in a plane (doubles; nets that only refuse): is p inside P; do any two of the polygons come nearer than
// tol + what each may be from its curve (sag)
using A2 = std::array<double, 2>;
inline bool insidePoly(const A2& p, const std::vector<A2>& P) { bool in = false; for (size_t i = 0, j = P.size() - 1; i < P.size(); j = i++) if ((P[i][1] > p[1]) != (P[j][1] > p[1]) && p[0] < (P[j][0] - P[i][0]) * (p[1] - P[i][1]) / (P[j][1] - P[i][1]) + P[i][0]) in = !in; return in; }
inline bool polysApart(const std::vector<const std::vector<A2>*>& polys, const std::vector<double>& sag, double tol) {
  struct Box { double lo[2], hi[2]; }; const size_t CH = 64;
  auto segDist = [](const A2& a, const A2& b, const A2& c, const A2& e) {
    auto cr = [](const A2& o, const A2& p, const A2& q2) { return (p[0] - o[0]) * (q2[1] - o[1]) - (p[1] - o[1]) * (q2[0] - o[0]); };
    auto ptSeg = [](const A2& p, const A2& s, const A2& t) { const double vx = t[0] - s[0], vy = t[1] - s[1], l2 = vx * vx + vy * vy; double u = l2 > 0 ? ((p[0] - s[0]) * vx + (p[1] - s[1]) * vy) / l2 : 0; u = std::max(0.0, std::min(1.0, u)); return std::hypot(p[0] - s[0] - u * vx, p[1] - s[1] - u * vy); };
    const double d1 = cr(a, b, c), d2 = cr(a, b, e), d3 = cr(c, e, a), d4 = cr(c, e, b);
    if (((d1 > 0 && d2 < 0) || (d1 < 0 && d2 > 0)) && ((d3 > 0 && d4 < 0) || (d3 < 0 && d4 > 0))) return 0.0;
    return std::min(std::min(ptSeg(a, c, e), ptSeg(b, c, e)), std::min(ptSeg(c, a, b), ptSeg(e, a, b)));
  };
  auto boxOf = [](const std::vector<A2>& P, size_t s, size_t e) { Box b{{1e300, 1e300}, {-1e300, -1e300}}; for (size_t i = s; i <= e; ++i) { const A2& p = P[i % P.size()]; for (int k = 0; k < 2; ++k) { b.lo[k] = std::min(b.lo[k], p[(size_t)k]); b.hi[k] = std::max(b.hi[k], p[(size_t)k]); } } return b; };
  auto apart = [](const Box& a, const Box& b, double m) { return a.lo[0] > b.hi[0] + m || b.lo[0] > a.hi[0] + m || a.lo[1] > b.hi[1] + m || b.lo[1] > a.hi[1] + m; };
  std::vector<Box> whole; std::vector<std::vector<Box>> chunks(polys.size());
  for (size_t li = 0; li < polys.size(); ++li) { const auto& P = *polys[li]; whole.push_back(boxOf(P, 0, P.size() - 1)); for (size_t s = 0; s < P.size(); s += CH) chunks[li].push_back(boxOf(P, s, std::min(s + CH, P.size()))); }
  for (size_t a = 0; a < polys.size(); ++a) for (size_t b = a + 1; b < polys.size(); ++b) {
    const double m = tol + sag[a] + sag[b]; if (apart(whole[a], whole[b], m)) continue;
    const auto& P = *polys[a]; const auto& R = *polys[b];
    for (size_t ca = 0; ca < chunks[a].size(); ++ca) for (size_t cb = 0; cb < chunks[b].size(); ++cb) {
      if (apart(chunks[a][ca], chunks[b][cb], m)) continue;
      for (size_t i = ca * CH; i < std::min((ca + 1) * CH, P.size()); ++i) for (size_t j = cb * CH; j < std::min((cb + 1) * CH, R.size()); ++j)
        if (segDist(P[i], P[(i + 1) % P.size()], R[j], R[(j + 1) % R.size()]) <= m) return false;
    }
  }
  return true;
}

inline bool steppedPrismOfBrep(const LooseBrep& in, double tol, MixedSolid& out, std::string& why) {
  using heal_detail::simplestNear; using step_detail::snapQ;
  enum { Cap = PrismFaces::Cap, WallPlane = PrismFaces::WallPlane, WallCyl = PrismFaces::WallCyl, WallFree = PrismFaces::WallFree };
  PrismFaces K; if (!prismFaces(in, tol, K, why)) return false;
  const std::vector<LooseSurface>& S = K.S; const std::vector<std::vector<PrismFaces::Side>>& uses = K.uses; const std::vector<PrismFaces::Ext>& ext = K.ext; const std::vector<char>& usedSurf = K.usedSurf; const D3 d = K.d; const std::vector<int>& kindOf = K.kindOf;
  const size_t NS = in.surfs.size(), NF = in.faces.size(); const double TWO_PI = 2 * M_PI;
  // ---- the levels of the caps
  auto levelOfFace = [&](int fi) { return dotD(d, arr(S[(size_t)in.faces[(size_t)fi].surf].o)); };
  std::vector<double> lv;
  { std::vector<double> all; for (int f : K.caps) all.push_back(levelOfFace(f)); std::sort(all.begin(), all.end());
    for (double x : all) { if (!lv.empty() && x - lv.back() <= tol) continue; if (!lv.empty() && !(x - lv.back() > 4 * tol)) { why = "two levels of caps nearer than four times the tolerance"; return false; } lv.push_back(x); } }
  if (lv.size() < 2) { why = "the faces across the direction lie in one plane"; return false; }
  const int NL = (int)lv.size();
  auto levelAt = [&](double h) { for (int i = 0; i < NL; ++i) if (std::fabs(h - lv[(size_t)i]) <= tol) return i; return -1; };
  std::vector<char> usedVert(in.verts.size(), 0); std::vector<int> vLevel(in.verts.size(), -1);
  for (size_t ei = 0; ei < in.edges.size(); ++ei) if (!uses[ei].empty()) { usedVert[(size_t)in.edges[ei].v0] = 1; usedVert[(size_t)in.edges[ei].v1] = 1; }
  for (size_t v = 0; v < in.verts.size(); ++v) if (usedVert[v]) { vLevel[v] = levelAt(dotD(d, in.verts[v])); if (vLevel[v] < 0) { why = "a corner at no level of the caps: no prism"; return false; } }
  // ---- the exact frame: the planes nq.x = c[i], and from the lowest to level i the vector off[i]
  V3 nq(Q(0), Q(0), Q(0));
  { int big = 0; for (int k = 1; k < 3; ++k) if (std::fabs(d[(size_t)k]) > std::fabs(d[(size_t)big])) big = k;
    for (int k = 0; k < 3; ++k) nq[k] = k == big ? Q(d[(size_t)big] > 0 ? 1 : -1) : simplestNear(d[(size_t)k] / std::fabs(d[(size_t)big]), 1e-9); }
  const Q nn = dot(nq, nq); const double ln = std::sqrt(nn.toDouble());
  std::vector<Q> c; for (double x : lv) c.push_back(snapQ(x * ln));
  for (int i = 0; i + 1 < NL; ++i) if (!(c[(size_t)i] < c[(size_t)i + 1])) { why = "two levels that are one as exact numbers (internal error)"; return false; }
  std::vector<V3> off; for (int i = 0; i < NL; ++i) off.push_back(nq * ((c[(size_t)i] - c[0]) / nn));
  const double lo = lv[0];
  auto intoBottom = [&](const V3& p) { return p - nq * ((dot(nq, p) - c[0]) / nn); };
  // (points of the lowest plane that the file means as one are one point; exactAt: where that point is not the file's
  // numbers but a point of a cut free-form wall's curve)
  std::vector<D3> reps; std::map<std::array<long long, 3>, std::vector<int>> grid; std::map<int, V3> exactAt; std::set<int> rowEnd;
  auto weld = [&](const D3& x) {
    const std::array<long long, 3> g{{(long long)std::floor(x[0] / tol), (long long)std::floor(x[1] / tol), (long long)std::floor(x[2] / tol)}};
    for (long long dx = -1; dx <= 1; ++dx) for (long long dy = -1; dy <= 1; ++dy) for (long long dz = -1; dz <= 1; ++dz) {
      const auto it = grid.find({{g[0] + dx, g[1] + dy, g[2] + dz}}); if (it == grid.end()) continue;
      for (int r : it->second) if (lenD(reps[(size_t)r] - x) <= tol) return r;
    }
    grid[g].push_back((int)reps.size()); reps.push_back(x); return (int)reps.size() - 1;
  };
  auto exact = [&](const D3& x) { return intoBottom(V3(snapQ(x[0]), snapQ(x[1]), snapQ(x[2]))); };
  auto corner = [&](const D3& x) { const int r = weld(x); const auto it = exactAt.find(r); return it != exactAt.end() ? it->second : exact(reps[(size_t)r]); };
  auto down = [&](const D3& x) { return x - d * (dotD(d, x) - lo); };  // (doubles: the point of the lowest plane under x)
  auto toD = [](const V3& p) { return D3{{p[0].toDouble(), p[1].toDouble(), p[2].toDouble()}}; };
  D3 ex{{std::fabs(d[0]) < 0.6 ? 1.0 : 0.0, std::fabs(d[0]) < 0.6 ? 0.0 : 1.0, 0}}; ex = unitD(ex - d * dotD(ex, d)); const D3 ey = crossD(d, ex);
  // (the ends of the rows first: where a row ends, its end is the point - a corner of the file near it is that point)
  for (size_t si = 0; si < NS; ++si) if (usedSurf[si] && ext[si].is) { const step_detail::Nurbs& nb = *S[si].nurbs; const bool aV = ext[si].alongV; const int n = aV ? nb.nu : nb.nv;
    for (int row = 0; row < 2; ++row) for (int i : {0, n - 1}) rowEnd.insert(weld(down(D3(nb.xyz[aV ? (size_t)i * (size_t)nb.nv + (size_t)row : (size_t)row * (size_t)nb.nv + (size_t)i])))); }
  // ---- the walls: each a rectangle between two levels
  struct Wall { int face = -1, a = -1, b = -1, eb = -1, et = -1; std::vector<NurbsCurve> pieces; };
  std::vector<Wall> walls;
  for (size_t fi = 0; fi < NF; ++fi) {
    if (kindOf[fi] == Cap) continue;
    Wall W; W.face = (int)fi; std::vector<std::pair<int, int>> level;  // (the level, the edge)
    for (const auto& l : in.faces[fi].loops) for (const LooseUse& u : l) {
      const LooseEdge& e = in.edges[(size_t)u.edge]; const int la = vLevel[(size_t)e.v0], lb = vLevel[(size_t)e.v1];
      if (la != lb) { if (lenD(down(in.verts[(size_t)e.v0]) - down(in.verts[(size_t)e.v1])) > tol) { why = "an edge of a wall that is neither level nor upright: no prism"; return false; } continue; }
      const auto& us = uses[(size_t)u.edge]; const int g = us[0].face == (int)fi ? us[1].face : us[0].face;
      if (kindOf[(size_t)g] != Cap) { why = "a level edge between two walls: not yet"; return false; }
      level.push_back({la, u.edge});
    }
    if (level.size() != 2 || level[0].first == level[1].first) { why = "a wall that is not a rectangle between two levels (a step in a wall, or a wall that closes on itself without a cap): not yet"; return false; }
    if (level[0].first > level[1].first) std::swap(level[0], level[1]);
    W.a = level[0].first; W.eb = level[0].second; W.b = level[1].first; W.et = level[1].second;
    walls.push_back(std::move(W));
  }
  if (walls.empty()) { why = "no wall"; return false; }
  // (the free-form walls first: where one is cut, its end is a point of its curve, and the other walls must know it)
  std::map<size_t, NurbsCurve> rowOf;
  for (int pass = 0; pass < 2; ++pass) for (Wall& W : walls) {
    const int g = W.face; if ((kindOf[(size_t)g] == WallFree) != (pass == 0)) continue;
    const LooseEdge& e = in.edges[(size_t)W.eb]; const size_t si = (size_t)in.faces[(size_t)g].surf;
    const D3 A = down(in.verts[(size_t)e.v0]), B = down(in.verts[(size_t)e.v1]);
    if (kindOf[(size_t)g] == WallPlane) {
      if (lenD(A - B) <= tol) { why = "an edge under a flat wall that has no length"; return false; }
      W.pieces.push_back(NurbsCurve::make(1, {Q(0), Q(0), Q(1), Q(1)}, {corner(A), corner(B)}));
    } else if (kindOf[(size_t)g] == WallCyl) {
      const LooseSurface& C = S[si]; const D3 cc = down(arr(C.o)); const double r = C.r;
      if (!(r > 10 * tol) || std::fabs(lenD(A - cc) - r) > tol || std::fabs(lenD(B - cc) - r) > tol) { why = "an edge under a round wall whose ends are not on the wall's cylinder"; return false; }
      auto angle = [&](const D3& x) { return std::atan2(dotD(x - cc, ey), dotD(x - cc, ex)); };
      auto turn = [&](double a) { a = std::fmod(a, TWO_PI); if (a < 0) a += TWO_PI; return a; };
      const double aA = angle(A); double sweep = TWO_PI; bool ccw = true;
      if (e.v0 != e.v1) {
        const std::vector<D3> pts = edgePoints(in, e, 8); const double sAB = turn(angle(B) - aA), sAM = turn(angle(down(pts[4])) - aA);
        if (!(sAB > 1e-9) || !(sAB < TWO_PI - 1e-9) || std::fabs(sAM - sAB) < 1e-9 || !(sAM > 1e-9)) { why = "an edge under a round wall: the file does not say clearly which arc it is"; return false; }
        ccw = sAM < sAB; sweep = ccw ? sAB : TWO_PI - sAB;
      }
      const int n = std::max(e.v0 == e.v1 ? 4 : 1, (int)std::ceil(sweep / (M_PI / 2) - 1e-9)); const double h = sweep / (2 * n), sg = ccw ? 1 : -1;
      auto on = [&](double a, double rad) { return cc + ex * (rad * std::cos(a)) + ey * (rad * std::sin(a)); };
      for (int j = 0; j < n; ++j) {
        const D3 P0 = j == 0 ? A : on(aA + sg * 2 * h * j, r), P1 = j == n - 1 ? B : on(aA + sg * 2 * h * (j + 1), r), M = on(aA + sg * h * (2 * j + 1), r / std::cos(h));
        W.pieces.push_back(NurbsCurve::make(2, {Q(0), Q(0), Q(0), Q(1), Q(1), Q(1)}, {corner(P0), exact(M), corner(P1)}, {Q(1), snapQ(std::cos(h)), Q(1)}));
      }
    } else {
      const step_detail::Nurbs& nb = *S[si].nurbs; const bool aV = ext[si].alongV; const int n = aV ? nb.nu : nb.nv;
      auto at = [&](int i, int row) { return aV ? (size_t)i * (size_t)nb.nv + (size_t)row : (size_t)row * (size_t)nb.nv + (size_t)i; };
      const int bottom = dotD(d, ext[si].e) > 0 ? 0 : 1;
      // (the surface may be longer than the wall is high: every control point is slid along the surface's own lines
      // into the lowest plane, which leaves the surface what it is)
      for (int i = 0; i < n; ++i) if (dotD(d, D3(nb.xyz[at(i, bottom)])) > lv[(size_t)W.a] + tol || dotD(d, D3(nb.xyz[at(i, 1 - bottom)])) < lv[(size_t)W.b] - tol) { why = "a free-form wall that does not reach from the one cap to the other"; return false; }
      if (!rowOf.count(si)) {
        std::vector<V3> pts; std::vector<Q> w, kn; bool rational = false;
        for (int i = 0; i < n; ++i) { const D3 x = nb.xyz[at(i, bottom)]; pts.push_back(i == 0 || i == n - 1 ? corner(down(x)) : exact(down(x))); const double wi = nb.w[at(i, bottom)]; w.push_back(snapQ(wi)); if (wi != 1) rational = true; }
        for (double k : aV ? nb.ku : nb.kv) kn.push_back(Q::fromDouble(k));
        if (!rational) w.clear();
        rowOf.emplace(si, NurbsCurve::make(aV ? nb.du : nb.dv, kn, pts, w));
      }
      const NurbsCurve& row = rowOf.at(si);
      const D3 P = down(D3(nb.xyz[at(0, bottom)])), Qn = down(D3(nb.xyz[at(n - 1, bottom)])); const bool closedRow = lenD(P - Qn) <= tol;
      if (e.v0 == e.v1) { if (!closedRow) { why = "a closed edge under a free-form wall that is not closed"; return false; } W.pieces.push_back(row); }
      else if (!closedRow && ((lenD(P - A) <= tol && lenD(Qn - B) <= tol) || (lenD(P - B) <= tol && lenD(Qn - A) <= tol))) W.pieces.push_back(row);
      else {
        // the wall is cut: the part of the curve between the parameters of its two corners
        const int deg = row.deg, nc = (int)row.h.size(); std::vector<double> kd; for (const Q& q : row.k) kd.push_back(q.toDouble());
        std::vector<std::array<double, 4>> hd; for (const H4& x : row.h) hd.push_back({{x[0].toDouble(), x[1].toDouble(), x[2].toDouble(), x[3].toDouble()}});
        const double t0 = kd[(size_t)deg], t1 = kd[(size_t)nc];
        auto at3 = [&](double t) { int span; double Bf[8]; step_detail::Nurbs::basis(kd, deg, nc, t, span, Bf); double h[4] = {0, 0, 0, 0}; for (int k = 0; k <= deg; ++k) for (int x = 0; x < 4; ++x) h[x] += Bf[k] * hd[(size_t)(span - deg + k)][(size_t)x]; return D3{{h[0] / h[3], h[1] / h[3], h[2] / h[3]}}; };
        auto paramOf = [&](const D3& X) {
          double t = t0, bd = 1e300; const int M = 32 * (nc - deg);
          for (int i = 0; i <= M; ++i) { const double u = t0 + (t1 - t0) * i / M, dd = lenD(at3(u) - X); if (dd < bd) { bd = dd; t = u; } }
          const double h = 1e-6 * (t1 - t0);
          for (int it = 0; it < 40; ++it) {
            const double ta = std::min(t1, t + h), tb = std::max(t0, t - h); const D3 x = at3(t), dx = (at3(ta) - at3(tb)) * (1 / (ta - tb)); const double gg = dotD(dx, dx); if (!(gg > 0)) break;
            const double st = dotD(X - x, dx) / gg; t = std::min(t1, std::max(t0, t + st)); if (std::fabs(st) < 1e-14 * (t1 - t0)) break;
          }
          return t;
        };
        // (the parameter as a rational number: a knot where the corner is at one, else the simplest number next to it;
        // the corner is then the point of the curve there)
        auto exactParam = [&](const D3& X, Q& tq) {
          if (!closedRow && lenD(X - P) <= tol) { tq = row.uMin(); return true; }
          if (!closedRow && lenD(X - Qn) <= tol) { tq = row.uMax(); return true; }
          const double t = paramOf(X); bool atKnot = false;
          for (const Q& kq : row.k) if (std::fabs(kq.toDouble() - t) <= 1e-9 * (t1 - t0)) { tq = kq; atKnot = true; break; }
          if (!atKnot) tq = simplestNear(t, 1e-12 * (t1 - t0));
          if (tq < row.uMin()) tq = row.uMin();
          if (tq > row.uMax()) tq = row.uMax();
          if (closedRow && tq == row.uMax()) tq = row.uMin();
          return lenD(toD(row.eval(tq)) - X) <= tol;
        };
        Q tA, tB; if (!exactParam(A, tA) || !exactParam(B, tB)) { why = "a corner of a cut free-form wall that is not on the wall's curve"; return false; }
        if (tA == tB) { why = "a cut free-form wall without a length"; return false; }
        for (const auto& xt : {std::make_pair(A, tA), std::make_pair(B, tB)}) {
          if (xt.second == row.uMin() || xt.second == row.uMax()) continue;  // (an end of the row: the point it has)
          const V3 X = row.eval(xt.second); const int r = weld(xt.first); const auto it = exactAt.find(r);
          if (rowEnd.count(r) || (it != exactAt.end() && !isZero(it->second - X))) { why = "a cut free-form wall that ends in the corner of another free-form wall: not yet"; return false; }
          exactAt[r] = X;
        }
        const Q a2 = tA < tB ? tA : tB, b2 = tA < tB ? tB : tA; const double tM = paramOf(down(edgePoints(in, e, 8)[4]));
        const bool between = tM > a2.toDouble() && tM < b2.toDouble();
        if (between) W.pieces.push_back(subCurve(row, a2, b2));
        else if (closedRow) { W.pieces.push_back(subCurve(row, b2, row.uMax())); if (row.uMin() < a2) W.pieces.push_back(subCurve(row, row.uMin(), a2)); }
        else { why = "an edge under a cut free-form wall that does not run between its corners"; return false; }
      }
    }
  }
  // (the top edge of a wall lies over its bottom edge)
  for (const Wall& W : walls) {
    const LooseEdge& eb = in.edges[(size_t)W.eb]; const LooseEdge& et = in.edges[(size_t)W.et];
    const int b0 = weld(down(in.verts[(size_t)eb.v0])), b1 = weld(down(in.verts[(size_t)eb.v1])), u0 = weld(down(in.verts[(size_t)et.v0])), u1 = weld(down(in.verts[(size_t)et.v1]));
    if (!((b0 == u0 && b1 == u1) || (b0 == u1 && b1 == u0))) { why = "a wall whose top edge does not lie over its bottom edge: no prism"; return false; }
  }
  // ---- the patches: every wall, from each of its levels to the next
  NurbsSolid ns; std::vector<int> pWall, pSlab;
  for (size_t wi = 0; wi < walls.size(); ++wi) for (int k = walls[wi].a; k < walls[wi].b; ++k) for (const NurbsCurve& c0 : walls[wi].pieces) {
    NurbsCurve cv = c0; for (H4& x : cv.h) for (int q = 0; q < 3; ++q) x[q] = x[q] + off[(size_t)k][q] * x[3];
    const NurbsSurface sf = extrude(cv, off[(size_t)k + 1] - off[(size_t)k]);
    for (BezierPatch& p : sf.patches()) { ns.patches.push_back(std::move(p)); pWall.push_back((int)wi); pSlab.push_back(k); }
  }
  const int nP = (int)ns.patches.size(); ns.flip.assign((size_t)nP, 0);
  // points of a rational Bezier curve (24 chords; the last point left out), and how far the curve may be from them
  auto sample = [&](const std::vector<H4>& cv, bool fwd, std::vector<A2>& poly, double& sag) {
    const int M = 24; std::vector<D3> pts;
    for (int j = 0; j <= M; ++j) { nsolid_detail::D3 X, dX; nsolid_detail::curveAt(cv, fwd ? (double)j / M : 1 - (double)j / M, X, dX); pts.push_back(D3{{X.x, X.y, X.z}}); }
    for (size_t i = 0; i + 2 < pts.size(); ++i) { const D3 ch = pts[i + 2] - pts[i]; const double l = lenD(ch); sag = std::max(sag, l > 0 ? lenD(crossD(pts[i + 1] - pts[i], ch)) / l : lenD(pts[i + 1] - pts[i])); }
    for (int j = 0; j < M; ++j) poly.push_back({{dotD(pts[(size_t)j], ex), dotD(pts[(size_t)j], ey)}});
  };
  auto areaOf = [](const std::vector<A2>& P) { double a2 = 0; for (size_t i = 0; i < P.size(); ++i) { const A2& p = P[i]; const A2& q2 = P[(i + 1) % P.size()]; a2 += p[0] * q2[1] - q2[0] * p[1]; } return a2 / 2; };
  // ---- between two levels: the walls chain into closed loops that lie apart; which way every patch looks
  for (int k = 0; k + 1 < NL; ++k) {
    std::map<V3, std::vector<std::pair<int, int>>, V3Less> ends;  // (a point: the patches that start (0) or end (1) there)
    std::vector<int> ids; for (int p = 0; p < nP; ++p) if (pSlab[(size_t)p] == k) ids.push_back(p);
    for (int p : ids) { const std::vector<H4> cv = nsolid_detail::side(ns.patches[(size_t)p], 0); ends[fromH(cv.front())].push_back({p, 0}); ends[fromH(cv.back())].push_back({p, 1}); }
    for (const auto& kv : ends) if (kv.second.size() != 2) { why = "the walls between two levels do not chain into closed loops"; return false; }
    struct SLoop { std::vector<A2> poly; double sag = 0; std::vector<std::pair<int, bool>> ps; };
    std::vector<SLoop> loops; std::vector<char> seen((size_t)nP, 0);
    for (int p0 : ids) {
      if (seen[(size_t)p0]) continue;
      SLoop L; int p = p0; bool fwd = true;
      for (;;) {
        seen[(size_t)p] = 1; L.ps.push_back({p, fwd});
        const std::vector<H4> cv = nsolid_detail::side(ns.patches[(size_t)p], 0); sample(cv, fwd, L.poly, L.sag);
        const auto& v = ends.at(fromH(fwd ? cv.back() : cv.front()));
        const std::pair<int, int> nx = (v[0].first == p && v[0].second == (fwd ? 1 : 0)) ? v[1] : v[0];
        if (nx.first == p) { why = "a piece of a wall that closes on itself"; return false; }
        p = nx.first; fwd = nx.second == 0;
        if (p == p0) break;
        if (seen[(size_t)p]) { why = "the walls between two levels do not chain into closed loops"; return false; }
      }
      loops.push_back(std::move(L));
    }
    std::vector<const std::vector<A2>*> polys; std::vector<double> sags; for (const SLoop& L : loops) { polys.push_back(&L.poly); sags.push_back(L.sag); }
    if (!polysApart(polys, sags, tol)) { why = "two loops of walls between two levels that touch or cross (or come nearer than the tolerance)"; return false; }
    for (size_t h = 0; h < loops.size(); ++h) {
      int depth = 0; for (size_t g = 0; g < loops.size(); ++g) if (g != h && insidePoly(loops[h].poly[0], loops[g].poly)) ++depth;
      const double a = areaOf(loops[h].poly); if (a == 0) { why = "a loop of walls without an area"; return false; }
      // (the solid is inside a loop that lies in an even number of others: its patches look away from it, and such a
      // patch runs its bottom side counter-clockwise round d)
      const bool asIs = (a > 0) == (depth % 2 == 0);
      for (const auto& pf : loops[h].ps) ns.flip[(size_t)pf.first] = (char)(asIs ? !pf.second : pf.second);
    }
  }
  // ---- the level sides that no other patch shares: the loops of the caps
  std::vector<nsolid_detail::Edge> es = nsolid_detail::edgesOf(ns); const int nE = (int)es.size();
  std::map<int, std::pair<int, int>> capLoopOf;  // (an edge of the file: the cap and its loop)
  for (int f : K.caps) for (size_t li = 0; li < in.faces[(size_t)f].loops.size(); ++li) for (const LooseUse& u : in.faces[(size_t)f].loops[li]) capLoopOf[u.edge] = {f, (int)li};
  std::vector<char> freeE((size_t)nE, 0);
  { std::map<V3, std::vector<int>, V3Less> touching;
    for (int i = 0; i < nE; ++i) if (!es[(size_t)i].point && es[(size_t)i].side % 2 == 0) { touching[fromH(es[(size_t)i].c.front())].push_back(i); touching[fromH(es[(size_t)i].c.back())].push_back(i); }
    for (int i = 0; i < nE; ++i) {
      if (es[(size_t)i].point || es[(size_t)i].side % 2 != 0) continue;
      int partners = 0; for (int j : touching.at(fromH(es[(size_t)i].c.front()))) if (j != i && (nsolid_detail::sameCurve(es[(size_t)i].c, nsolid_detail::reversed(es[(size_t)j].c)) || nsolid_detail::sameCurve(es[(size_t)i].c, es[(size_t)j].c))) ++partners;
      if (partners == 0) freeE[(size_t)i] = 1; else if (partners > 1) { why = "more than two walls share a level edge"; return false; }
    } }
  struct CLoop { std::vector<int> edges; int face = -1, li = -1, level = -1; double area = 0; };  // (area: signed round d, run as the cap runs it)
  std::vector<CLoop> cl;
  { std::map<V3, std::vector<int>, V3Less> startAt; for (int i = 0; i < nE; ++i) if (freeE[(size_t)i]) startAt[fromH(es[(size_t)i].c.front())].push_back(i);
    for (const auto& kv : startAt) if (kv.second.size() != 1) { why = "caps that touch in a corner: not yet"; return false; }
    std::vector<char> usedE((size_t)nE, 0);
    for (int i = 0; i < nE; ++i) {
      if (!freeE[(size_t)i] || usedE[(size_t)i]) continue;
      CLoop L; int j = i;
      for (;;) { usedE[(size_t)j] = 1; L.edges.push_back(j); const auto it = startAt.find(fromH(es[(size_t)j].c.back())); if (it == startAt.end()) { why = "open level edges that do not form a closed loop"; return false; } j = it->second[0]; if (j == i) break; if (usedE[(size_t)j]) { why = "open level edges that do not form a closed loop"; return false; } }
      std::set<int> fileEdges; nsolid_detail::D3 area{0, 0, 0};
      for (int q : L.edges) {
        const int p = es[(size_t)q].patch; const Wall& W = walls[(size_t)pWall[(size_t)p]]; const bool bottomSide = es[(size_t)q].side == 0;
        const int fe = bottomSide ? (pSlab[(size_t)p] == W.a ? W.eb : -1) : (pSlab[(size_t)p] == W.b - 1 ? W.et : -1), level = bottomSide ? pSlab[(size_t)p] : pSlab[(size_t)p] + 1;
        const auto it = fe >= 0 ? capLoopOf.find(fe) : capLoopOf.end();
        if (it == capLoopOf.end()) { why = "a level side of a wall that is open where the file has no cap (internal error)"; return false; }
        if (L.face < 0) { L.face = it->second.first; L.li = it->second.second; L.level = level; }
        else if (L.face != it->second.first || L.li != it->second.second || L.level != level) { why = "a loop of the walls' level edges that is not one loop of one cap of the file"; return false; }
        fileEdges.insert(fe); area = area + nsolid_detail::curveArea(nsolid_detail::reversed(es[(size_t)q].c));
      }
      if (fileEdges.size() != in.faces[(size_t)L.face].loops[(size_t)L.li].size() || levelAt(levelOfFace(L.face)) != L.level) { why = "a loop of the walls' level edges that is not one loop of one cap of the file"; return false; }
      L.area = area.x * d[0] + area.y * d[1] + area.z * d[2];
      cl.push_back(std::move(L));
    } }
  std::map<std::pair<int, int>, int> clOf; for (size_t j = 0; j < cl.size(); ++j) if (!clOf.emplace(std::make_pair(cl[j].face, cl[j].li), (int)j).second) { why = "a loop of a cap of the file that is two loops of the walls' level edges"; return false; }
  { size_t fileLoops = 0; for (int f : K.caps) fileLoops += in.faces[(size_t)f].loops.size(); if (fileLoops != cl.size()) { why = "a loop of a cap of the file that the walls do not reach"; return false; } }
  // ---- the caps of the file: the area inside their own edge curves, their loops apart, which way each cap looks
  struct FLoop { std::vector<A2> poly; double sag = 0, area = 0; };
  std::vector<FLoop> fl(cl.size());
  for (size_t j = 0; j < cl.size(); ++j) {
    FLoop& F = fl[j];
    for (const LooseUse& u : in.faces[(size_t)cl[j].face].loops[(size_t)cl[j].li]) {
      const LooseEdge& e = in.edges[(size_t)u.edge]; const LooseCurve* cv = e.curve >= 0 && e.curve < (int)in.curves.size() ? &in.curves[(size_t)e.curve] : nullptr; const int fine = std::max(1024, cv ? 32 * (int)cv->guide.size() : 0);
      std::vector<D3> pts = edgePoints(in, e, fine, fine); if (!u.fwd) std::reverse(pts.begin(), pts.end()); for (const D3& x : pts) F.poly.push_back({{dotD(x, ex), dotD(x, ey)}});
      for (size_t i = 0; i + 2 < pts.size(); ++i) { const D3 ch = pts[i + 2] - pts[i]; const double l = lenD(ch); F.sag = std::max(F.sag, l > 0 ? lenD(crossD(pts[i + 1] - pts[i], ch)) / l : lenD(pts[i + 1] - pts[i])); }
    }
    if (F.poly.size() < 3) { why = "a loop of a cap without edges"; return false; }
    F.area = std::fabs(areaOf(F.poly));
    // (the net: an arc taken the wrong way round, an edge that does not follow its wall)
    if (std::fabs(std::fabs(cl[j].area) - F.area) > 1e-4 * std::max(std::fabs(cl[j].area), F.area)) { why = "a loop of the walls' edges does not have the area inside the file's edges (an arc taken the wrong way round, or an edge that does not follow its wall)"; return false; }
  }
  for (int k = 0; k < NL; ++k) {
    std::vector<const std::vector<A2>*> polys; std::vector<double> sags; for (size_t j = 0; j < cl.size(); ++j) if (cl[j].level == k) { polys.push_back(&fl[j].poly); sags.push_back(fl[j].sag); }
    if (!polysApart(polys, sags, tol)) { why = "two loops of a cap that touch or cross (or come nearer than the tolerance)"; return false; }
  }
  std::vector<int> outerOf(cl.size(), -1); std::vector<int> looks(cl.size(), 0); double fileVolume = 0;
  for (int f : K.caps) {
    const size_t nl = in.faces[(size_t)f].loops.size(); int outer = -1;
    for (size_t li = 0; li < nl; ++li) { const int j = clOf.at({f, (int)li}); if (outer < 0 || fl[(size_t)j].area > fl[(size_t)outer].area) outer = j; }
    const int s = cl[(size_t)outer].area > 0 ? 1 : -1; double a = fl[(size_t)outer].area;
    for (size_t li = 0; li < nl; ++li) {
      const int j = clOf.at({f, (int)li}); outerOf[(size_t)j] = outer; looks[(size_t)j] = s; if (j == outer) continue;
      if (cl[(size_t)j].area * s > 0) { why = "a loop of a cap that runs like its outline (no hole of that cap)"; return false; }
      if (!insidePoly(fl[(size_t)j].poly[0], fl[(size_t)outer].poly)) { why = "a loop of a cap that lies outside the outline"; return false; }
      for (size_t l2 = 0; l2 < nl; ++l2) { const int g = clOf.at({f, (int)l2}); if (g != j && g != outer && insidePoly(fl[(size_t)j].poly[0], fl[(size_t)g].poly)) { why = "a loop of a cap that lies inside a hole"; return false; } }
      a -= fl[(size_t)j].area;
    }
    if (!(a > 0)) { why = "the holes of a cap are larger than its outline"; return false; }
    fileVolume += s * (lv[(size_t)cl[(size_t)outer].level] - lo) * a;
  }
  for (size_t j = 0; j < cl.size(); ++j) {
    NurbsSolid::Cap cap; const bool up = looks[j] > 0; cap.n = up ? nq : nq * Q(-1); cap.d = up ? c[(size_t)cl[j].level] : -c[(size_t)cl[j].level];
    for (size_t q = cl[j].edges.size(); q-- > 0;) cap.edges.push_back({es[(size_t)cl[j].edges[q]].patch, es[(size_t)cl[j].edges[q]].side});  // the cap runs the loop backwards
    ns.caps.push_back(std::move(cap));
  }
  { const NTopo t = analyze(ns); if (!t.closed || !t.oriented) { why = "the walls and the caps do not close up (a gap, or a wall with the solid on its one side below and on its other side above)"; return false; } }
  // ---- the solid: every patch a face, every cap of the file one face (its outer loop first)
  MixedSolid m = toMixed(ns);
  { std::vector<size_t> gone;
    for (size_t j = 0; j < cl.size(); ++j) if (outerOf[j] != (int)j) { for (auto& l : m.faces[(size_t)nP + j].loops) m.faces[(size_t)nP + (size_t)outerOf[j]].loops.push_back(std::move(l)); gone.push_back((size_t)nP + j); }
    for (size_t q = gone.size(); q-- > 0;) m.faces.erase(m.faces.begin() + (long long)gone[q]); }
  // ---- what makes it right
  long long fileGenus = -1;
  { long long V = 0, E = 0, R = 0; for (char u : usedVert) V += u; for (const auto& u : uses) E += !u.empty(); for (const LooseBFace& f : in.faces) R += (long long)f.loops.size() - 1;
    const long long chi = V - E + (long long)NF - R; if (chi > 2 || (chi % 2) != 0) { why = "the faces, edges and corners of the file are not those of one closed solid"; return false; } fileGenus = (2 - chi) / 2; }
  const MTopo t = analyze(m);
  if (!t.closed || !t.manifold || t.S != 1 || t.genus != fileGenus) { why = "the stepped prism put together is not one closed solid with the holes that the file's faces have (internal error)"; return false; }
  const double v = volume(m), vn = volume(ns);
  if (!(v > 0) || std::fabs(v - vn) > 1e-6 * std::fabs(vn)) { why = "the stepped prism put together does not have the volume of its patches and caps (internal error)"; return false; }
  if (std::fabs(v - fileVolume) > 1e-4 * std::max(v, std::fabs(fileVolume))) { why = "the stepped prism does not have the volume that the file's caps say (levels times the areas inside their edges)"; return false; }
  for (size_t vi = 0; vi < in.verts.size(); ++vi) {
    if (!usedVert[vi]) continue; bool found = false;
    for (const MVertex& mv : m.verts) { if (lenD(D3{{mv.p[0], mv.p[1], mv.p[2]}} - in.verts[vi]) <= tol) { found = true; break; } }
    if (!found) { why = "a corner of the file is no corner of the prism within the tolerance"; return false; }
  }
  out = std::move(m); return true;
}
}  // namespace steptrim_detail

// A B-rep that is a prism with free-form walls (above), as the exact solid: the prism of two caps and whole walls
// first (it keeps what it is made of, for the way through boxes); where there are more than two caps, or a free-form
// wall is cut, the stepped prism. False, with the reason: no such prism.
inline bool prismSolidOfBrep(const LooseBrep& in, double tol, MixedSolid& out, std::string& why) {
  try { if (steptrim_detail::prismOfBrep(in, tol, out, why)) return true; }
  catch (const BoolError& e) { why = std::string("a prism: ") + e.what(); return false; }
  if (why.find("a prism has two faces across its direction") != 0 && why.find("(the wall is cut") == std::string::npos) return false;
  std::string why2;
  try { if (steptrim_detail::steppedPrismOfBrep(in, tol, out, why2)) return true; }
  catch (const BoolError& e) { why2 = e.what(); }
  why += " | as a stepped prism: " + why2; return false;
}
// (the stepped prism alone: also a prism of two caps, which prismSolidOfBrep reads the other way - for comparing the two)
inline bool steppedPrismSolidOfBrep(const LooseBrep& in, double tol, MixedSolid& out, std::string& why) {
  try { return steptrim_detail::steppedPrismOfBrep(in, tol, out, why); }
  catch (const BoolError& e) { why = std::string("a stepped prism: ") + e.what(); return false; }
}

inline const bool g_prismReaderSet = (prismReader() = &prismSolidOfBrep, true);

// ------------------------------------------------------------------------------------------------ solids of revolution
// A solid of revolution: a turned part - every face on a surface that turns round one axis (a plane across it, a
// cylinder, cone or torus along it, a sphere centred on it, a free-form surface that is a curve turned round it), every
// edge a whole circle round the axis. healBrep refuses most of them (the torus of a rounded edge next to a cylinder,
// a free-form flank: docs/DECISIONS.md, 2026-12-07 - 15 solids of the real-model corpus), and no solid of the other
// ways is one. It is taken in from its profile, without a Boolean and without intersecting anything:
//   * the axis (of the first cylinder, cone or torus; else the one a free-form surface turns round; else through the
//     centre of a sphere along the normal of a plane) with a rational unit direction A, a rational point O on it, and
//     a rational unit direction U across it;
//   * every edge is a point (r, z) of the half plane O + z A + r U, r > 0 - a rational point (below);
//   * every face is a piece of the profile between its one or two edges: a straight piece (plane, cylinder, cone - a
//     cone with one edge ends in its apex, a plane with one edge is a flat disc), arcs of conics, each at most a
//     quarter turn, that follow the circle of a sphere or a torus through the points of the edges (as closely as those
//     lie on it - not the circle itself), the control points of a free-form surface's own profile (its numbers as the
//     simplest rationals within 1e-12; where the face ends inside the surface, the part of the curve between the
//     parameters of its edges, cut out exactly);
//   * the exact solid: every piece turned round the axis by the kernel's own exact circle (nurbs.hpp: revolve), the
//     flat discs as caps (solidFrom). Neighbouring pieces end in the same rational point, so their surfaces share
//     the circle exactly. A whole NURBS solid: an operand of the way through boxes.
// The points of the edges: where a free-form surface ends, its end; else r from a cylinder next to the edge, z from a
// plane next to it (so that a cylinder stays a cylinder and a plane flat), else the corner of the file.
// Which part of a sphere (above or below its one edge) and which of the two arcs of a torus between two edges the
// file means is not in the geometry: it is read from the way the edge runs round the face (the face lies to the left
// of its loop, seen from outside). That is believed only where both edges of a torus say the same, and where every
// face whose side is known from the geometry (planes, cylinders, cones, zones of spheres) has its loops that way.
// What makes the result right (any failure refuses; nothing is loosened): every surface of the file turns round the
// axis within half the tolerance (analytic ones by their numbers, free-form ones control point by control point and
// ring by ring); every piece lies within the tolerance of its surface of the file (sampled) and every corner of the
// file within the tolerance of its edge's point; the profile does not cross itself, does not fold back at an edge
// and stays off the axis between its ends (a polygon, in doubles); the solid is closed, one shell, of genus 0 (profile from axis to axis) or 1
// (closed profile); its volume agrees to 1e-6 between the NURBS side's integral and the mixed solid's, and to 1e-4
// with the volume turned by the file's own surfaces and corners (frustums of a fine polygon - shares with the reader
// only which arc of a circle is meant).
// False, with the reason: anything else. Edges that are not whole circles (faces cut along meridians): not yet.
namespace steptrim_detail {
// the control net of a B-spline surface as a curve turned once round the axis through o along a (unit): the rings of
// control points across one parameter are circles round the axis, all run the same way by that parameter, and the
// weights are a product. r, z, w: the profile's control points (r signed: across the axis from the first ring's side).
struct RevNet { bool ok = false, angV = true; int deg = 0, turn = 0; std::vector<double> knots, r, z, w; };
inline RevNet revNet(const step_detail::Nurbs& nb, const D3& o, const D3& a, double tol) {
  using step_detail::Nurbs; RevNet out;
  for (int way = 0; way < 2 && !out.ok; ++way) {
    const bool angV = way == 0; const int nA = angV ? nb.nv : nb.nu, nP = angV ? nb.nu : nb.nv, dA = angV ? nb.dv : nb.du, dP = angV ? nb.du : nb.dv;
    const std::vector<double>& kA = angV ? nb.kv : nb.ku; const std::vector<double>& kP = angV ? nb.ku : nb.kv;
    if (dA < 2 || nA < 3) continue;
    auto at = [&](int i, int j) { return angV ? (size_t)i * (size_t)nb.nv + (size_t)j : (size_t)j * (size_t)nb.nv + (size_t)i; };  // (i along the profile, j round the axis)
    bool good = true;
    for (int i = 0; i < nP && good; ++i) for (int j = 0; j < nA; ++j) { const double lhs = nb.w[at(i, j)] * nb.w[at(0, 0)], rhs = nb.w[at(i, 0)] * nb.w[at(0, j)]; if (std::fabs(lhs - rhs) > 1e-9 * std::fabs(lhs)) { good = false; break; } }
    if (!good) continue;
    const double ta = kA[(size_t)dA], tb = kA[(size_t)nA]; const int M = std::min(256, std::max(16, 8 * (nA - dA)));
    auto ring = [&](int i, double t) { int span; double B[8]; Nurbs::basis(kA, dA, nA, t, span, B); double h[4] = {0, 0, 0, 0};
      for (int k = 0; k <= dA; ++k) { const int j = span - dA + k; const double w = nb.w[at(0, j)]; const auto& x = nb.xyz[at(i, j)]; for (int c = 0; c < 3; ++c) h[c] += B[k] * w * x[(size_t)c]; h[3] += B[k] * w; }
      return D3{{h[0] / h[3], h[1] / h[3], h[2] / h[3]}}; };
    std::vector<double> rr((size_t)nP), zz((size_t)nP); int ref = 0;
    for (int i = 0; i < nP; ++i) { const D3 w = ring(i, ta) - o; zz[(size_t)i] = dotD(w, a); rr[(size_t)i] = lenD(w - a * zz[(size_t)i]); if (rr[(size_t)i] > rr[(size_t)ref]) ref = i; }
    if (!(rr[(size_t)ref] > 4 * tol)) continue;
    std::vector<D3> e((size_t)M + 1);
    for (int m = 0; m <= M && good; ++m) { const D3 w = ring(ref, ta + (tb - ta) * m / M) - o; const double h = dotD(w, a); const D3 rad = w - a * h; if (std::fabs(h - zz[(size_t)ref]) > tol || std::fabs(lenD(rad) - rr[(size_t)ref]) > tol) good = false; e[(size_t)m] = unitD(rad); }
    double total = 0;
    for (int m = 0; m < M && good; ++m) { const double ang = std::atan2(dotD(crossD(e[(size_t)m], e[(size_t)m + 1]), a), dotD(e[(size_t)m], e[(size_t)m + 1])); if (std::fabs(ang) > 2.5) good = false; total += ang; }
    if (!good || std::fabs(std::fabs(total) - 2 * M_PI) > 1e-6) continue;
    std::vector<double> sr((size_t)nP);
    for (int i = 0; i < nP; ++i) sr[(size_t)i] = dotD(ring(i, ta) - o - a * zz[(size_t)i], e[0]);
    for (int i = 0; i < nP && good; ++i) for (int m = 0; m <= M; ++m) if (lenD(ring(i, ta + (tb - ta) * m / M) - (o + a * zz[(size_t)i] + e[(size_t)m] * sr[(size_t)i])) > tol) { good = false; break; }
    if (!good) continue;
    out.ok = true; out.angV = angV; out.deg = dP; out.knots = kP; out.r = sr; out.z = zz; out.turn = total > 0 ? 1 : -1;
    for (int i = 0; i < nP; ++i) out.w.push_back(nb.w[at(i, 0)]);
  }
  return out;
}
// an axis a B-spline surface may turn round (doubles; revNet says whether it does): the circles through three points
// of two of its parameter lines, across the one parameter or the other
inline bool axisOfNurbs(const step_detail::Nurbs& nb, D3& o, D3& a) {
  const double u0 = nb.ku[(size_t)nb.du], u1 = nb.ku[(size_t)nb.nu], v0 = nb.kv[(size_t)nb.dv], v1 = nb.kv[(size_t)nb.nv];
  for (int way = 0; way < 2; ++way) {
    D3 c[2], n[2]; double rad[2] = {0, 0}; bool good = true;
    for (int k = 0; k < 2 && good; ++k) {
      const double p = (k + 1) / 3.0; D3 q[3];
      for (int j = 0; j < 3; ++j) { const double t = j / 3.0; double x[3]; if (way == 0) nb.eval(u0 + (u1 - u0) * p, v0 + (v1 - v0) * t, x); else nb.eval(u0 + (u1 - u0) * t, v0 + (v1 - v0) * p, x); q[j] = arr(x); }
      const D3 ab = q[1] - q[0], ac = q[2] - q[0], nn = crossD(ab, ac); const double d = 2 * dotD(nn, nn);
      if (!(d > 1e-200) || !(lenD(nn) > 1e-9 * lenD(ab) * lenD(ac))) { good = false; break; }
      c[k] = q[0] + (crossD(nn, ab) * dotD(ac, ac) + crossD(ac, nn) * dotD(ab, ab)) * (1 / d); n[k] = unitD(nn); rad[k] = lenD(q[0] - c[k]);
    }
    if (!good || lenD(crossD(n[0], n[1])) > 1e-6) continue;
    const D3 w = c[1] - c[0]; if (lenD(w - n[0] * dotD(w, n[0])) > 1e-6 * (rad[0] + rad[1])) continue;
    o = c[0]; a = n[0]; return true;
  }
  return false;
}

inline bool revolvedOfBrep(const LooseBrep& in, double tol, MixedSolid& out, std::string& why) {
  using heal_detail::simplestNear; using step_detail::snapQ; using step_detail::Nurbs;
  const size_t NS = in.surfs.size(), NF = in.faces.size(), NE = in.edges.size(); const double TWO_PI = 2 * M_PI, HALF_PI = M_PI / 2;
  if (NF < 2 || in.verts.empty()) { why = "fewer than two faces"; return false; }
  // ---- the faces: one or two loops, each one closed edge; every edge between two faces
  std::vector<std::vector<int>> usesE(NE); std::vector<char> usedSurf(NS, 0);
  for (size_t fi = 0; fi < NF; ++fi) {
    const LooseBFace& f = in.faces[fi];
    if (f.shell != 0) { why = "a void"; return false; }
    if (f.surf < 0 || f.surf >= (int)NS) { why = "a face without a surface"; return false; }
    usedSurf[(size_t)f.surf] = 1;
    if (f.loops.empty() || f.loops.size() > 2) { why = "a face with " + std::to_string(f.loops.size()) + " loops: no face between whole circles round an axis"; return false; }
    for (const auto& l : f.loops) {
      if (l.size() != 1) { why = "a loop of " + std::to_string(l.size()) + " edges: its edges are not whole circles (faces cut along the axis: not yet)"; return false; }
      const int ei = l[0].edge; if (ei < 0 || ei >= (int)NE) { why = "a loop with an unknown edge"; return false; }
      const LooseEdge& e = in.edges[(size_t)ei]; if (e.v0 < 0 || e.v0 >= (int)in.verts.size() || e.v1 != e.v0) { why = "an edge that is not closed: no whole circle"; return false; }
      usesE[(size_t)ei].push_back((int)fi);
    }
  }
  for (size_t ei = 0; ei < NE; ++ei) if (!usesE[ei].empty() && (usesE[ei].size() != 2 || usesE[ei][0] == usesE[ei][1])) { why = "an edge that is not shared by two faces"; return false; }
  // ---- the axis (doubles): of the first cylinder, cone or torus; else the one a free-form surface turns round
  D3 o0{{0, 0, 0}}, a0{{0, 0, 1}}; bool haveAxis = false;
  for (size_t si = 0; si < NS && !haveAxis; ++si) if (usedSurf[si] && (in.surfs[si].kind == 1 || in.surfs[si].kind == 3 || in.surfs[si].kind == 4) && lenD(arr(in.surfs[si].a)) > 0) { o0 = arr(in.surfs[si].o); a0 = unitD(arr(in.surfs[si].a)); haveAxis = true; }
  for (size_t si = 0; si < NS && !haveAxis; ++si) if (usedSurf[si] && in.surfs[si].nurbs && axisOfNurbs(*in.surfs[si].nurbs, o0, a0)) haveAxis = true;
  if (!haveAxis) {  // (a ball cut flat: through the centre of the sphere, along the normal of the plane)
    int sp = -1, pl = -1; for (size_t si = 0; si < NS; ++si) if (usedSurf[si]) { if (in.surfs[si].kind == 2 && sp < 0) sp = (int)si; if (in.surfs[si].kind == 0 && pl < 0 && lenD(arr(in.surfs[si].a)) > 0) pl = (int)si; }
    if (sp >= 0 && pl >= 0) { o0 = arr(in.surfs[(size_t)sp].o); a0 = unitD(arr(in.surfs[(size_t)pl].a)); haveAxis = true; }
  }
  if (!haveAxis) { why = "no surface that tells an axis (a cylinder, a cone, a torus, a free-form surface turned round one, a sphere with a plane)"; return false; }
  // ---- the exact frame: A (a rational unit vector near the axis), U and V across it, O on it
  V3 A(Q(0), Q(0), Q(0)), U(Q(0), Q(0), Q(0)), V(Q(0), Q(0), Q(0)), O(snapQ(o0[0]), snapQ(o0[1]), snapQ(o0[2]));
  { int k = 0; for (int c = 1; c < 3; ++c) if (std::fabs(a0[(size_t)c]) > std::fabs(a0[(size_t)k])) k = c;
    const int i2 = (k + 1) % 3, j2 = (k + 2) % 3; const int sg = a0[(size_t)k] > 0 ? 1 : -1;
    const Q S2 = simplestNear(a0[(size_t)i2] / (1 + sg * a0[(size_t)k]), 1e-10), T2 = simplestNear(a0[(size_t)j2] / (1 + sg * a0[(size_t)k]), 1e-10), den = Q(1) + S2 * S2 + T2 * T2;
    A[i2] = Q(2) * S2 / den; A[j2] = Q(2) * T2 / den; A[k] = Q(sg) * (Q(1) - S2 * S2 - T2 * T2) / den;
    // (the turn that takes the coordinate axis to A takes the next coordinate axis to a rational unit vector across A)
    V3 b(Q(0), Q(0), Q(0)), x(Q(0), Q(0), Q(0)); b[k] = Q(sg); x[i2] = Q(1);
    const Q w = Q(1) + dot(b, A); const V3 u = cross(b, A); const Q uu = dot(u, u);
    const V3 U0 = (x * (w * w - uu) + u * (Q(2) * dot(u, x)) + cross(u, x) * (Q(2) * w)) * (Q(1) / (w * w + uu)), V0 = cross(A, U0);
    // (the seams of the turned patches: off the coordinate planes - a cut through the axis along a coordinate plane,
    // the commonest cut there is, then runs along no seam)
    U = (U0 * Q(3) + V0 * Q(4)) * Q(BigInt(1), BigInt(5)); V = cross(A, U);
    if (dot(A, A) != Q(1) || dot(U, U) != Q(1) || dot(A, U).sign() != 0) { why = "no rational frame round the axis (internal error)"; return false; }
  }
  auto toDv = [](const V3& v) { return D3{{v[0].toDouble(), v[1].toDouble(), v[2].toDouble()}}; };
  const D3 Od = toDv(O), Ad = toDv(A), Ud = toDv(U);
  using A2 = std::array<double, 2>;
  auto rz = [&](const D3& p) { const D3 w = p - Od; const double z = dotD(w, Ad); return A2{{lenD(w - Ad * z), z}}; };
  auto dist2 = [](const A2& p, const A2& q) { return std::hypot(p[0] - q[0], p[1] - q[1]); };
  // ---- the surfaces: what each is to the axis
  struct Sf { int kind = -1; double zc = 0, R = 0, rho = 0, slope = 0; int nz = 1; bool flip = false; RevNet net; std::vector<Q> qr, qz, qw; bool curveMade = false; NurbsCurve curve; };  // kind 0 plane (zc), 1 cylinder (R), 2 sphere (zc, rho), 3 cone (r = R + (z - zc) slope), 4 torus (R, zc, rho), 5 free-form (net); flip: the surface's own normal is against the kind's outward one (a B-spline written as that kind)
  std::vector<Sf> sf(NS);
  auto normalOf = [&](const Sf& s, const A2& p) {  // the kind's own normal in the half plane (r, z), unit
    if (s.kind == 0) return A2{{0.0, (double)s.nz}};
    if (s.kind == 1) return A2{{1.0, 0.0}};
    if (s.kind == 2) { const double l = std::hypot(p[0], p[1] - s.zc); return A2{{p[0] / l, (p[1] - s.zc) / l}}; }
    if (s.kind == 3) { const double l = std::hypot(1.0, s.slope); return A2{{1 / l, -s.slope / l}}; }
    const double l = std::hypot(p[0] - s.R, p[1] - s.zc); return A2{{(p[0] - s.R) / l, (p[1] - s.zc) / l}};
  };
  for (size_t si = 0; si < NS; ++si) {
    if (!usedSurf[si]) continue; LooseSurface s = in.surfs[si]; Sf& x = sf[si];
    if (s.nurbs) {  // (as the file gives it, where it is a turned curve - also when it is within the tolerance of a cylinder or a cone)
      x.net = revNet(*s.nurbs, Od, Ad, 0.5 * tol);
      if (x.net.ok) { x.kind = 5; continue; }
      if (s.kind < 0) { bool fl = false; if (s.pts.empty() || !step_detail::recognize(s, 0.5 * tol, fl)) { why = "a free-form surface that is not a curve turned round the axis"; return false; } }
    }
    if (s.kind < 0 || s.kind > 4) { why = "a face on a surface of the kind " + s.type + ": no face of a solid of revolution"; return false; }
    const D3 so = arr(s.o), sa = unitD(arr(s.a)); const D3 w = so - Od; const double zc = dotD(w, Ad), off = lenD(w - Ad * zc), par = lenD(crossD(sa, Ad));
    if (s.kind != 2 && par > 1e-6) { why = "a " + std::string(s.kind == 0 ? "plane that is not across" : "surface whose axis is not along") + " the axis"; return false; }
    if (s.kind != 0 && off > 0.5 * tol) { why = "a surface whose axis (a sphere: whose centre) is off the axis"; return false; }
    x.kind = s.kind; x.zc = zc; x.nz = dotD(sa, Ad) > 0 ? 1 : -1;
    if (s.kind == 1) { x.R = s.r; if (!(s.r > 4 * tol)) { why = "a cylinder thinner than the tolerance"; return false; } }
    if (s.kind == 2) { x.rho = s.r; if (!(s.r > 4 * tol)) { why = "a sphere smaller than the tolerance"; return false; } }
    if (s.kind == 3) { x.R = s.r; x.slope = x.nz * std::tan(s.ang); if (!(s.ang > 1e-6) || !(s.ang < HALF_PI - 1e-6) || !std::isfinite(x.slope)) { why = "a cone without an angle"; return false; } }
    if (s.kind == 4) { x.R = s.r; x.rho = std::fabs(s.r2); if (!(x.rho > 4 * tol) || !(x.R > x.rho + 4 * tol)) { why = "a torus that reaches the axis (or is thinner than the tolerance): not yet"; return false; } }
    // (a B-spline written as this kind: which way its own normal looks - the file's faces refer to that one)
    if (in.surfs[si].nurbs && !in.surfs[si].pts.empty()) {
      const D3 p = in.surfs[si].pts[0], nf = in.surfs[si].nrm[0]; const A2 q = rz(p); const D3 wr = p - Od; D3 er = wr - Ad * dotD(wr, Ad); if (!(lenD(er) > 0)) er = Ud; er = unitD(er);
      const A2 n2 = normalOf(x, q); x.flip = dotD(nf, er * n2[0] + Ad * n2[1]) < 0;
    }
  }
  // ---- the edges: circles round the axis; the point (r, z) of each, and which way the edge runs round
  struct Jn { bool used = false, fixed = false; A2 p{{0, 0}}; int dir = 0; Q r, z; };
  std::vector<Jn> jn(NE);
  for (size_t ei = 0; ei < NE; ++ei) {
    if (usesE[ei].empty()) continue; Jn& j = jn[ei]; j.used = true; j.p = rz(in.verts[(size_t)in.edges[ei].v0]);
    if (!(j.p[0] > 4 * tol)) { why = "an edge on the axis"; return false; }
    const std::vector<D3> pts = edgePoints(in, in.edges[ei], 16); double total = 0; bool round = true;
    for (size_t i = 0; i < pts.size(); ++i) {
      if (dist2(rz(pts[i]), j.p) > tol) { why = "an edge that is not a circle round the axis"; return false; }
      if (i + 1 < pts.size()) { const D3 w0 = pts[i] - Od, w1 = pts[i + 1] - Od; const D3 r0 = w0 - Ad * dotD(w0, Ad), r1 = w1 - Ad * dotD(w1, Ad); const double ang = std::atan2(dotD(crossD(r0, r1), Ad), dotD(r0, r1)); if (std::fabs(ang) > 2.5) round = false; total += ang; }
    }
    j.dir = round && std::fabs(std::fabs(total) - TWO_PI) < 1e-3 ? (total > 0 ? 1 : -1) : 0;  // (0: the file does not say - a closed edge without a curve the reader knows)
  }
  // ---- the faces: the two ends of each (e[1] = -1: the axis)
  struct Pc { int e[2] = {-1, -1}; bool fwd[2] = {true, true}; bool cap = false; Q t[2]; std::vector<NurbsCurve> cs; std::vector<A2> poly; double judge = 0; };
  std::vector<Pc> pc(NF);
  for (size_t fi = 0; fi < NF; ++fi) for (size_t l = 0; l < in.faces[fi].loops.size(); ++l) { pc[fi].e[l] = in.faces[fi].loops[l][0].edge; pc[fi].fwd[l] = in.faces[fi].loops[l][0].fwd; }
  auto point3 = [&](const Q& r, const Q& z) { return O + A * z + U * r; };
  // ---- free-form faces: the profile of the surface, and where on it the face's edges are
  auto netAt = [&](const RevNet& n, double t) { int span; double B[8]; Nurbs::basis(n.knots, n.deg, (int)n.r.size(), t, span, B); double h[3] = {0, 0, 0}; for (int k = 0; k <= n.deg; ++k) { const size_t j = (size_t)(span - n.deg + k); h[0] += B[k] * n.w[j] * n.r[j]; h[1] += B[k] * n.w[j] * n.z[j]; h[2] += B[k] * n.w[j]; } return A2{{h[0] / h[2], h[1] / h[2]}}; };
  auto netParam = [&](const RevNet& n, const A2& X) {
    const int nc = (int)n.r.size(); const double t0 = n.knots[(size_t)n.deg], t1 = n.knots[(size_t)nc]; double t = t0, bd = 1e300; const int M = 32 * (nc - n.deg);
    for (int i = 0; i <= M; ++i) { const double u = t0 + (t1 - t0) * i / M, dd = dist2(netAt(n, u), X); if (dd < bd) { bd = dd; t = u; } }
    const double h = 1e-6 * (t1 - t0);
    for (int it = 0; it < 40; ++it) {
      const double ta = std::min(t1, t + h), tb = std::max(t0, t - h); const A2 x = netAt(n, t), xa = netAt(n, ta), xb = netAt(n, tb); const A2 dx{{(xa[0] - xb[0]) / (ta - tb), (xa[1] - xb[1]) / (ta - tb)}}; const double gg = dx[0] * dx[0] + dx[1] * dx[1]; if (!(gg > 0)) break;
      const double st = ((X[0] - x[0]) * dx[0] + (X[1] - x[1]) * dx[1]) / gg; t = std::min(t1, std::max(t0, t + st)); if (std::fabs(st) < 1e-14 * (t1 - t0)) break;
    }
    return t;
  };
  std::vector<std::array<double, 2>> tOf(NF, {{0, 0}});  // (doubles: the parameters of a free-form face's two ends)
  std::vector<std::array<int, 2>> endOf(NF, {{-1, -1}});  // (0: the start of the surface's profile, 1: its end, 2: inside it)
  for (size_t si = 0; si < NS; ++si) {
    if (!usedSurf[si] || sf[si].kind != 5) continue; Sf& x = sf[si]; const RevNet& n = x.net; const size_t nc = n.r.size();
    for (size_t i = 0; i < nc; ++i) { x.qr.push_back(snapQ(n.r[i])); x.qz.push_back(snapQ(n.z[i])); x.qw.push_back(snapQ(n.w[i])); if (!(n.w[i] > 0)) { why = "a free-form surface with a weight that is not positive"; return false; } }
    if (dist2(A2{{n.r[0], n.z[0]}}, A2{{n.r[nc - 1], n.z[nc - 1]}}) <= tol) { why = "a free-form surface whose profile closes on itself: not yet"; return false; }
  }
  // (pass 1: the ends of profiles - where a profile ends, its end is the point of the edge; the end of a second
  // profile within the tolerance of it is that point, as two neighbouring pieces of a prism's outline are welded)
  for (size_t fi = 0; fi < NF; ++fi) {
    Sf& x = sf[(size_t)in.faces[fi].surf]; if (x.kind != 5) continue; const RevNet& n = x.net; const size_t nc = n.r.size(); Pc& p = pc[fi];
    const double t0 = n.knots[(size_t)n.deg], t1 = n.knots[nc]; const A2 P0{{n.r[0], n.z[0]}}, P1{{n.r[nc - 1], n.z[nc - 1]}};
    for (int l = 0; l < 2; ++l) {
      if (p.e[l] < 0) {  // (one edge: the surface reaches the axis at the other end of the face - a pole)
        const bool c0 = std::fabs(P0[0]) <= 0.5 * tol && endOf[fi][0] != 0, c1 = std::fabs(P1[0]) <= 0.5 * tol && endOf[fi][0] != 1;
        if (c0 == c1) { why = "a face with one edge on a free-form surface that does not reach the axis at one other end"; return false; }
        const int pole = c0 ? 0 : 1;
        endOf[fi][1] = pole; tOf[fi][1] = pole == 0 ? t0 : t1; x.qr[pole == 0 ? 0 : nc - 1] = Q(0); continue;
      }
      Jn& j = jn[(size_t)p.e[l]];
      const int end = dist2(P0, j.p) <= tol ? 0 : dist2(P1, j.p) <= tol ? 1 : 2; endOf[fi][(size_t)l] = end;
      if (end == 2) { tOf[fi][(size_t)l] = netParam(n, j.p); continue; }
      tOf[fi][(size_t)l] = end == 0 ? t0 : t1; const size_t ci = end == 0 ? 0 : nc - 1;
      if (j.fixed) { x.qr[ci] = j.r; x.qz[ci] = j.z; } else { j.fixed = true; j.r = x.qr[ci]; j.z = x.qz[ci]; }
    }
    if (endOf[fi][0] == endOf[fi][1] && endOf[fi][0] != 2) { why = "a face on a free-form surface whose two edges are the same end of the surface"; return false; }
  }
  for (size_t si = 0; si < NS; ++si) {
    if (!usedSurf[si] || sf[si].kind != 5) continue; Sf& x = sf[si]; const RevNet& n = x.net; std::vector<V3> pts; std::vector<Q> kn, w; bool rational = false;
    for (size_t i = 0; i < n.r.size(); ++i) { pts.push_back(point3(x.qr[i], x.qz[i])); w.push_back(x.qw[i]); if (x.qw[i] != x.qw[0]) rational = true; }
    for (double k : n.knots) kn.push_back(Q::fromDouble(k));
    if (!rational) w.clear();
    try { x.curve = NurbsCurve::make(n.deg, kn, pts, w); x.curveMade = true; } catch (const BoolError& e) { why = std::string("the profile of a free-form surface the kernel does not take: ") + e.what(); return false; }
  }
  // (pass 2: edges inside a profile - the parameter as a rational number: a knot where the edge is at one, else the
  // simplest number next to it; the point of the edge is the point of the curve there)
  for (size_t fi = 0; fi < NF; ++fi) {
    Sf& x = sf[(size_t)in.faces[fi].surf]; if (x.kind != 5) continue; Pc& p = pc[fi]; const NurbsCurve& c = x.curve; const double t0 = c.uMin().toDouble(), t1 = c.uMax().toDouble();
    for (int l = 0; l < 2; ++l) {
      if (endOf[fi][(size_t)l] == 0) { p.t[l] = c.uMin(); continue; }
      if (endOf[fi][(size_t)l] == 1) { p.t[l] = c.uMax(); continue; }
      const double t = tOf[fi][(size_t)l]; Q tq; bool atKnot = false;
      for (const Q& kq : c.k) if (std::fabs(kq.toDouble() - t) <= 1e-9 * (t1 - t0)) { tq = kq; atKnot = true; break; }
      if (!atKnot) tq = simplestNear(t, 1e-12 * (t1 - t0));
      if (!(c.uMin() < tq && tq < c.uMax())) { why = "an edge of a face on a free-form surface that is not on the surface's profile"; return false; }
      const V3 X = c.eval(tq) - O; const Q r = dot(X, U), z = dot(X, A); Jn& j = jn[(size_t)p.e[l]];
      if (dist2(A2{{r.toDouble(), z.toDouble()}}, j.p) > tol) { why = "an edge of a face on a free-form surface that is not on the surface's profile"; return false; }
      if (j.fixed && (j.r != r || j.z != z)) { why = "a cut free-form face that ends in the edge of another free-form face: not yet"; return false; }
      j.fixed = true; j.r = r; j.z = z; p.t[l] = tq;
    }
    if (p.t[0] == p.t[1]) { why = "a face on a free-form surface without a length"; return false; }
  }
  // ---- the points of the other edges: z from a plane next to the edge, r from a cylinder, else the corner of the file.
  // A plane (a cylinder) with one end at a free-form surface's end takes its level (its radius) from there.
  { std::vector<char> hasR(NE, 0), hasZ(NE, 0);
    for (size_t fi = 0; fi < NF; ++fi) {
      const Sf& x = sf[(size_t)in.faces[fi].surf]; const Pc& p = pc[fi]; if (x.kind != 0 && x.kind != 1) continue;
      Q val = snapQ(x.kind == 0 ? x.zc : x.R); for (int l = 0; l < 2; ++l) if (p.e[l] >= 0 && jn[(size_t)p.e[l]].fixed) { val = x.kind == 0 ? jn[(size_t)p.e[l]].z : jn[(size_t)p.e[l]].r; break; }
      for (int l = 0; l < 2; ++l) if (p.e[l] >= 0 && !jn[(size_t)p.e[l]].fixed) { Jn& j = jn[(size_t)p.e[l]]; if (x.kind == 0) { j.z = val; hasZ[(size_t)p.e[l]] = 1; } else { j.r = val; hasR[(size_t)p.e[l]] = 1; } }
    }
    for (size_t ei = 0; ei < NE; ++ei) { Jn& j = jn[ei]; if (!j.used || j.fixed) continue; if (!hasR[ei]) j.r = snapQ(j.p[0]); if (!hasZ[ei]) j.z = snapQ(j.p[1]); j.fixed = true; }
  }
  for (size_t ei = 0; ei < NE; ++ei) if (jn[ei].used) {
    if (dist2(A2{{jn[ei].r.toDouble(), jn[ei].z.toDouble()}}, jn[ei].p) > tol) { why = "a corner of the file that is not within the tolerance of the point its edge's surfaces give"; return false; }
    if (jn[ei].r.sign() <= 0) { why = "an edge on the axis"; return false; }
  }
  // ---- which way a loop says its face lies (in the half plane; zero: it does not say). Left of the loop, seen from
  // outside: L = N x T, with T = +-(A x e_r) and N = n_r e_r + n_z A that is +-(n_r A - n_z e_r).
  auto leftOf = [&](size_t fi, int l) {
    const Sf& x = sf[(size_t)in.faces[fi].surf]; const Pc& p = pc[fi]; const Jn& j = jn[(size_t)p.e[l]]; if (j.dir == 0 || x.kind == 5) return A2{{0.0, 0.0}};
    const A2 n = normalOf(x, j.p); const double s = (double)j.dir * (p.fwd[l] ? 1 : -1) * (in.faces[fi].same ? 1 : -1) * (x.flip ? -1 : 1);
    return A2{{-s * n[1], s * n[0]}};
  };
  bool asked = false, toldWrong = false, toldNothing = false;  // (asked: a face whose part of its surface only the loops tell)
  auto along = [&](size_t fi, int l, const A2& into) { const A2 L = leftOf(fi, l); const double d = L[0] * into[0] + L[1] * into[1]; if (L[0] == 0 && L[1] == 0) toldNothing = true; else if (!(d > 0.5 * std::hypot(into[0], into[1]))) toldWrong = true; };
  // ---- the pieces of the other faces
  auto line3 = [&](const V3& a, const V3& b) { return NurbsCurve::make(1, {Q(0), Q(0), Q(1), Q(1)}, {a, b}); };
  auto jr = [&](int e) { return A2{{jn[(size_t)e].r.toDouble(), jn[(size_t)e].z.toDouble()}}; };
  // the arc of the circle round (cr, cz) from the point of edge e0 at the angle f0 by sweep to the angle f0 + sweep,
  // where edge e1 is (e1 < 0: a pole on the axis): conics of at most a quarter turn through the exact end points
  auto arcs = [&](Pc& p, double cr, double cz, double rho, double f0, double sweep, int e0, int e1) {
    const int n = std::max(1, (int)std::ceil(std::fabs(sweep) / HALF_PI - 1e-9)); const double h = sweep / (2 * n);
    auto on = [&](double f, double rad) { return A2{{cr + rad * std::cos(f), cz + rad * std::sin(f)}}; };
    const Q zPole = e1 < 0 ? snapQ(on(f0 + sweep, rho)[1]) : Q(0);
    for (int k = 0; k < n; ++k) {
      const A2 a = on(f0 + 2 * h * k, rho), b = on(f0 + 2 * h * (k + 1), rho), m = on(f0 + h * (2 * k + 1), rho / std::cos(h));
      const V3 P0 = k == 0 ? point3(jn[(size_t)e0].r, jn[(size_t)e0].z) : point3(snapQ(a[0]), snapQ(a[1]));
      const bool last = k == n - 1; const V3 P1 = !last ? point3(snapQ(b[0]), snapQ(b[1])) : e1 >= 0 ? point3(jn[(size_t)e1].r, jn[(size_t)e1].z) : point3(Q(0), zPole);
      const V3 Mq = last && e1 < 0 ? point3(snapQ(m[0]), zPole) : point3(snapQ(m[0]), snapQ(m[1]));  // (at a pole the profile meets the axis squarely)
      p.cs.push_back(NurbsCurve::make(2, {Q(0), Q(0), Q(0), Q(1), Q(1), Q(1)}, {P0, Mq, P1}, {Q(1), snapQ(std::cos(std::fabs(h))), Q(1)}));
    }
    // (the judge's polygon: the circle of the file between the angles of the file's corners)
    const int F = 4096; for (int i = 0; i <= F; ++i) p.poly.push_back(on(f0 + sweep * i / F, rho));
  };
  size_t caps = 0;
  for (size_t fi = 0; fi < NF; ++fi) {
    Sf& x = sf[(size_t)in.faces[fi].surf]; Pc& p = pc[fi]; const bool one = p.e[1] < 0;
    try {
      if (x.kind == 5) {
        Q ta = p.t[0], tb = p.t[1]; if (tb < ta) std::swap(ta, tb);
        p.cs.push_back(ta == x.curve.uMin() && tb == x.curve.uMax() ? x.curve : subCurve(x.curve, ta, tb));
        const double da = std::min(tOf[fi][0], tOf[fi][1]), db = std::max(tOf[fi][0], tOf[fi][1]); const int F = 4096; for (int i = 0; i <= F; ++i) p.poly.push_back(netAt(x.net, da + (db - da) * i / F));
        if (tOf[fi][0] > tOf[fi][1]) std::reverse(p.poly.begin(), p.poly.end());
      } else if (x.kind == 0) {
        const A2 a = jr(p.e[0]);
        if (one) { p.cap = true; ++caps; along(fi, 0, A2{{-1.0, 0.0}}); p.poly = {jn[(size_t)p.e[0]].p, A2{{0.0, jn[(size_t)p.e[0]].p[1]}}}; }
        else { const A2 b = jr(p.e[1]); if (!(std::fabs(a[0] - b[0]) > 4 * tol)) { why = "a flat ring without a width"; return false; }
          p.cs.push_back(line3(point3(jn[(size_t)p.e[0]].r, jn[(size_t)p.e[0]].z), point3(jn[(size_t)p.e[1]].r, jn[(size_t)p.e[1]].z))); along(fi, 0, A2{{b[0] - a[0], 0.0}}); along(fi, 1, A2{{a[0] - b[0], 0.0}}); p.poly = {jn[(size_t)p.e[0]].p, jn[(size_t)p.e[1]].p}; }
      } else if (x.kind == 1) {
        if (one) { why = "a cylinder with one edge"; return false; }
        const A2 a = jr(p.e[0]), b = jr(p.e[1]); if (!(std::fabs(a[1] - b[1]) > 4 * tol)) { why = "a cylinder without a height"; return false; }
        p.cs.push_back(line3(point3(jn[(size_t)p.e[0]].r, jn[(size_t)p.e[0]].z), point3(jn[(size_t)p.e[1]].r, jn[(size_t)p.e[1]].z))); along(fi, 0, A2{{0.0, b[1] - a[1]}}); along(fi, 1, A2{{0.0, a[1] - b[1]}});
        p.poly = {A2{{x.R, jn[(size_t)p.e[0]].p[1]}}, A2{{x.R, jn[(size_t)p.e[1]].p[1]}}};
      } else if (x.kind == 3) {
        const A2 a = jr(p.e[0]); const double zApex = x.zc - x.R / x.slope; const A2 b = one ? A2{{0.0, zApex}} : jr(p.e[1]);
        if (!(dist2(a, b) > 4 * tol)) { why = "a cone without a length"; return false; }
        p.cs.push_back(line3(point3(jn[(size_t)p.e[0]].r, jn[(size_t)p.e[0]].z), one ? point3(Q(0), snapQ(zApex)) : point3(jn[(size_t)p.e[1]].r, jn[(size_t)p.e[1]].z)));
        along(fi, 0, A2{{b[0] - a[0], b[1] - a[1]}}); if (!one) along(fi, 1, A2{{a[0] - b[0], a[1] - b[1]}});
        p.poly = {jn[(size_t)p.e[0]].p, one ? b : jn[(size_t)p.e[1]].p};
      } else if (x.kind == 2) {
        const A2 a = jn[(size_t)p.e[0]].p; const double f0 = std::atan2(a[1] - x.zc, a[0]);
        if (!(std::fabs(f0) < HALF_PI - 1e-9)) { why = "an edge of a sphere on the axis"; return false; }
        if (one) {  // (above or below its edge: only the loop tells)
          asked = true; const A2 L = leftOf(fi, 0); const double up = -std::sin(f0) * L[0] + std::cos(f0) * L[1];
          if (!(std::fabs(up) > 0.5)) { why = "a face with one edge on a sphere: the file does not say clearly on which side of the edge it lies"; return false; }
          arcs(p, 0, x.zc, x.rho, f0, (up > 0 ? HALF_PI : -HALF_PI) - f0, p.e[0], -1);
        } else {
          const A2 b = jn[(size_t)p.e[1]].p; const double f1 = std::atan2(b[1] - x.zc, b[0]);
          if (!(std::fabs(f1) < HALF_PI - 1e-9) || !(std::fabs(f1 - f0) * x.rho > 4 * tol)) { why = "a zone of a sphere without a height"; return false; }
          along(fi, 0, A2{{-std::sin(f0) * (f1 - f0), std::cos(f0) * (f1 - f0)}}); along(fi, 1, A2{{-std::sin(f1) * (f0 - f1), std::cos(f1) * (f0 - f1)}});
          arcs(p, 0, x.zc, x.rho, f0, f1 - f0, p.e[0], p.e[1]);
        }
      } else {  // a torus: which of the two arcs between its edges, only the loops tell - and both must say the same
        if (one) { why = "a torus with one edge"; return false; }
        asked = true; const A2 a = jn[(size_t)p.e[0]].p, b = jn[(size_t)p.e[1]].p; const double f0 = std::atan2(a[1] - x.zc, a[0] - x.R), f1 = std::atan2(b[1] - x.zc, b[0] - x.R);
        const A2 L0 = leftOf(fi, 0), L1 = leftOf(fi, 1); const double c0 = -std::sin(f0) * L0[0] + std::cos(f0) * L0[1], c1 = -std::sin(f1) * L1[0] + std::cos(f1) * L1[1];
        if (!(std::fabs(c0) > 0.5) || !(std::fabs(c1) > 0.5) || (c0 > 0) == (c1 > 0)) { why = "a face on a torus: the file does not say clearly which of the two arcs between its edges it is"; return false; }
        double sweep = std::fmod(f1 - f0, TWO_PI); if (c0 > 0) { if (sweep <= 0) sweep += TWO_PI; } else { if (sweep >= 0) sweep -= TWO_PI; }
        if (!(std::fabs(sweep) * x.rho > 4 * tol) || !(std::fabs(sweep) < TWO_PI - 1e-9)) { why = "a face on a torus without a length"; return false; }
        arcs(p, x.R, x.zc, x.rho, f0, sweep, p.e[0], p.e[1]);
      }
    } catch (const BoolError& e) { why = std::string("a piece of the profile the kernel does not take: ") + e.what(); return false; }
  }
  if (asked && (toldWrong || toldNothing)) { why = "which part of a sphere or a torus a face is, is told only by the way its edges run - and in this file the edges of other faces do not run round their faces (or the reader does not know their curves)"; return false; }
  // ---- the profile: the faces in a row, from the axis to the axis or closed
  std::vector<int> order; std::vector<char> rev; bool closedProfile = true;
  { int start = 0; for (size_t fi = 0; fi < NF; ++fi) if (pc[fi].e[1] < 0) { start = (int)fi; closedProfile = false; break; }
    int f = start, from = -1; std::vector<char> seen(NF, 0);
    for (;;) {
      if (seen[(size_t)f]) { why = "the faces do not follow one another once round the profile"; return false; }
      seen[(size_t)f] = 1; const Pc& p = pc[(size_t)f];
      // (a face's pieces run from its first edge to its second, or to the axis; the profile runs from the edge it
      // came by - at the start of an open profile from the axis, of a closed one from the first edge of its first face)
      const bool r = from >= 0 ? p.e[0] != from : !closedProfile;
      order.push_back(f); rev.push_back(r ? 1 : 0);
      const int outE = r ? p.e[0] : p.e[1];
      if (outE < 0) break;  // the axis
      const int g = usesE[(size_t)outE][0] == f ? usesE[(size_t)outE][1] : usesE[(size_t)outE][0];
      if (g == start) { if (!closedProfile) { why = "the faces do not follow one another once round the profile"; return false; } break; }
      from = outE; f = g;
    }
    if (order.size() != NF) { why = "the faces are not one profile (more than one shell)"; return false; }
    if (!closedProfile) { int ends = 0; for (size_t fi = 0; fi < NF; ++fi) if (pc[fi].e[1] < 0) ++ends; if (ends != 2) { why = "a profile with " + std::to_string(ends) + " ends on the axis"; return false; } }
  }
  // ---- every piece within the tolerance of its surface of the file; the polygon of the whole profile
  std::vector<A2> prof; std::vector<int> pieceOf; std::vector<double> sags(NF, 0);
  std::vector<std::array<A2, 2>> into(NF, std::array<A2, 2>{{A2{{0, 0}}, A2{{0, 0}}}});  // (the way a face's piece leaves its first and its second edge)
  auto curveAt = [&](const NurbsCurve& c, double s) {  // (doubles: the point of an exact curve at the part s of its parameters, as (r, z))
    std::vector<double> kd; for (const Q& q : c.k) kd.push_back(q.toDouble()); const int nc = (int)c.h.size(); const double t = kd[(size_t)c.deg] + (kd[(size_t)nc] - kd[(size_t)c.deg]) * s; int span; double B[8];
    Nurbs::basis(kd, c.deg, nc, t, span, B); double h[4] = {0, 0, 0, 0}; for (int k = 0; k <= c.deg; ++k) for (int q = 0; q < 4; ++q) h[q] += B[k] * c.h[(size_t)(span - c.deg + k)][q].toDouble();
    const D3 w = D3{{h[0] / h[3], h[1] / h[3], h[2] / h[3]}} - Od; return A2{{dotD(w, Ud), dotD(w, Ad)}};
  };
  for (size_t oi = 0; oi < order.size(); ++oi) {
    const size_t fi = (size_t)order[oi]; const int si = in.faces[fi].surf; const Sf& x = sf[(size_t)si]; Pc& p = pc[fi];
    std::vector<A2> pts; const int per = NF > 64 ? 16 : 32;
    for (const NurbsCurve& c : p.cs) for (int i = 0; i <= per; ++i) { if (i == 0 && !pts.empty()) continue; pts.push_back(curveAt(c, (double)i / per)); }
    if (p.cap) pts = {jr(p.e[0]), A2{{0.0, jr(p.e[0])[1]}}};
    // (the pieces of a face run from its first edge; a free-form face from its lower parameter)
    if (x.kind == 5 && p.t[1] < p.t[0]) std::reverse(pts.begin(), pts.end());
    if (p.cap) into[fi][0] = A2{{-1.0, 0.0}};
    else { const bool back = x.kind == 5 && p.t[1] < p.t[0]; const double h = 1e-3;
      const A2 a0 = curveAt(p.cs.front(), 0), a1 = curveAt(p.cs.front(), h), b0 = curveAt(p.cs.back(), 1), b1 = curveAt(p.cs.back(), 1 - h);
      into[fi][back ? 1 : 0] = A2{{a1[0] - a0[0], a1[1] - a0[1]}}; into[fi][back ? 0 : 1] = A2{{b1[0] - b0[0], b1[1] - b0[1]}}; }
    for (const A2& q : pts) {
      double d = 0;
      if (x.kind == 0) d = std::fabs(q[1] - x.zc);
      else if (x.kind == 1) d = std::fabs(q[0] - x.R);
      else if (x.kind == 2) d = std::fabs(std::hypot(q[0], q[1] - x.zc) - x.rho);
      else if (x.kind == 3) d = std::fabs(q[0] - (x.R + (q[1] - x.zc) * x.slope)) / std::hypot(1.0, x.slope);
      else if (x.kind == 4) d = std::fabs(std::hypot(q[0] - x.R, q[1] - x.zc) - x.rho);
      else d = 2 * dist2(netAt(x.net, netParam(x.net, q)), q);  // (against the surface's own profile, which the surface follows within half the tolerance: revNet - so within half of it)
      if (d > tol) { why = "a piece of the profile is farther from its surface of the file than the tolerance"; return false; }
      if (q[0] < -1e-9 * (1 + std::fabs(q[1]))) { why = "the profile crosses the axis"; return false; }
    }
    for (size_t i = 0; i + 2 < pts.size(); ++i) { const double cx = pts[i + 2][0] - pts[i][0], cy = pts[i + 2][1] - pts[i][1], l = std::hypot(cx, cy); sags[fi] = std::max(sags[fi], l > 0 ? std::fabs((pts[i + 1][0] - pts[i][0]) * cy - (pts[i + 1][1] - pts[i][1]) * cx) / l : dist2(pts[i + 1], pts[i])); }
    if (rev[oi]) std::reverse(pts.begin(), pts.end());
    for (size_t i = 0; i < pts.size(); ++i) { if (i == 0 && !prof.empty()) continue; prof.push_back(pts[i]); pieceOf.push_back((int)oi); }
    // (the judge: the file's own surface between the file's own corners, turned - frustums of the polygon)
    std::vector<A2> jp = p.poly; if (rev[oi]) std::reverse(jp.begin(), jp.end());
    for (size_t i = 0; i + 1 < jp.size(); ++i) p.judge += (jp[i + 1][1] - jp[i][1]) * (jp[i][0] * jp[i][0] + jp[i][0] * jp[i + 1][0] + jp[i + 1][0] * jp[i + 1][0]) / 3;
  }
  // two neighbours that leave their edge the same way (within a degree): the profile folds back on itself there - the
  // other arc of a torus than the one meant, where a file's loops run the wrong way round; a solid without thickness
  // along the edge in any case
  for (size_t ei = 0; ei < NE; ++ei) if (jn[ei].used) {
    A2 d[2]; for (int k = 0; k < 2; ++k) { const size_t fi = (size_t)usesE[ei][(size_t)k]; d[k] = into[fi][pc[fi].e[0] == (int)ei ? 0 : 1]; }
    const double l0 = std::hypot(d[0][0], d[0][1]), l1 = std::hypot(d[1][0], d[1][1]);
    if (!(l0 > 0) || !(l1 > 0) || d[0][0] * d[1][0] + d[0][1] * d[1][1] > 0.99985 * l0 * l1) { why = "two neighbouring pieces of the profile leave their edge the same way: the profile folds back on itself"; return false; }
  }
  { // the profile does not cross itself, pieces that are not neighbours stay apart, and only its two ends are on the axis
    auto segDist = [](const A2& a, const A2& b, const A2& c, const A2& e, bool& cross) {
      auto cr = [](const A2& o, const A2& p, const A2& q2) { return (p[0] - o[0]) * (q2[1] - o[1]) - (p[1] - o[1]) * (q2[0] - o[0]); };
      auto ptSeg = [](const A2& p, const A2& s, const A2& t) { const double vx = t[0] - s[0], vy = t[1] - s[1], l2 = vx * vx + vy * vy; double u = l2 > 0 ? ((p[0] - s[0]) * vx + (p[1] - s[1]) * vy) / l2 : 0; u = std::max(0.0, std::min(1.0, u)); return std::hypot(p[0] - s[0] - u * vx, p[1] - s[1] - u * vy); };
      const double d1 = cr(a, b, c), d2 = cr(a, b, e), d3 = cr(c, e, a), d4 = cr(c, e, b);
      cross = ((d1 > 0 && d2 < 0) || (d1 < 0 && d2 > 0)) && ((d3 > 0 && d4 < 0) || (d3 < 0 && d4 > 0));
      return cross ? 0.0 : std::min(std::min(ptSeg(a, c, e), ptSeg(b, c, e)), std::min(ptSeg(c, a, b), ptSeg(e, a, b)));
    };
    const size_t n = prof.size(), nP = order.size();
    for (size_t i = 0; i < n; ++i) { const bool end = !closedProfile && (i == 0 || i + 1 == n); if (!end && !(prof[i][0] > tol)) { why = "the profile comes to the axis between its ends"; return false; } }
    for (size_t i = 0; i + 1 < n; ++i) for (size_t k = i + 2; k + 1 < n; ++k) {
      if (closedProfile && i == 0 && k + 2 == n) continue;  // (the last piece ends where the first starts)
      bool cross = false; const double d = segDist(prof[i], prof[i + 1], prof[k], prof[k + 1], cross);
      const size_t pa = (size_t)pieceOf[i + 1], pb = (size_t)pieceOf[k + 1]; const bool neighbours = pa == pb || pb == pa + 1 || (closedProfile && pa == 0 && pb + 1 == nP);
      if (cross || (!neighbours && d <= tol + sags[(size_t)order[pa]] + sags[(size_t)order[pb]])) { why = "the profile crosses itself, or two of its pieces come nearer than the tolerance"; return false; }
    }
  }
  // ---- the solid: every piece turned round the axis, the flat discs as caps
  std::vector<NurbsSurface> surfaces; NurbsSolid ns;
  try {
    for (size_t fi = 0; fi < NF; ++fi) for (const NurbsCurve& c : pc[fi].cs) surfaces.push_back(revolve(c, O, A));
    ns = solidFrom(surfaces);
  } catch (const BoolError& e) { why = std::string("the turned pieces of the profile do not make a solid: ") + e.what(); return false; }
  if (ns.caps.size() != caps) { why = "the flat discs of the file are not the planes that close the turned pieces"; return false; }
  MixedSolid m;
  try { m = toMixed(ns); } catch (const BoolError& e) { why = std::string("the turned solid: ") + e.what(); return false; }
  // ---- what makes it right
  const MTopo t = analyze(m);
  if (!t.closed || !t.manifold || t.S != 1 || t.genus != (closedProfile ? 1 : 0)) { why = "the turned solid is not one closed solid of the profile's kind (internal error)"; return false; }
  const double vN = volume(ns), vM = volume(m); double vF = 0; for (size_t fi = 0; fi < NF; ++fi) vF += pc[fi].judge; vF = std::fabs(vF) * M_PI;
  if (!(vN > 0) || std::fabs(vN - vM) > 1e-6 * vN) { why = "the turned solid's two volumes do not agree (internal error)"; return false; }
  if (std::fabs(vN - vF) > 1e-4 * std::max(vN, vF)) { why = "the turned solid does not have the volume that the file's own surfaces and corners turn (an arc taken the wrong way round, or a face that does not follow its surface)"; return false; }
  out = std::move(m); return true;
}
}  // namespace steptrim_detail

// A B-rep that is a solid of revolution with whole circles as edges (above), as the exact solid: its profile turned
// round the axis, a whole NURBS solid. False, with the reason: no such solid.
inline bool revolvedSolidOfBrep(const LooseBrep& in, double tol, MixedSolid& out, std::string& why) {
  try { return steptrim_detail::revolvedOfBrep(in, tol, out, why); }
  catch (const BoolError& e) { why = std::string("a solid of revolution: ") + e.what(); return false; }
}
inline const bool g_revolvedReaderSet = (revolvedReader() = &revolvedSolidOfBrep, true);

}  // namespace geonel::exact
