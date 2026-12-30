// fast/fb_curvature.hpp — how surfaces and curves bend (Rhino: Curvature, CurvatureAnalysis, CurvatureGraph, EdgeContinuity).
//
//   FaceBend  bendAt(surface, flip, uv), faceBend(S, face, p)   the two principal curvatures and their directions; p: a point on or near the face
//             k1 >= k2; more than 0: it bends towards its normal (a hollow, seen from outside); a ball of radius r has -1/r twice
//             .gauss(), .mean(), .normal(dir): the curvature of the section in a direction of the tangent plane (Euler)
//   CurveBend curveBend(curve, t), wireBend(path, p)            the curvature, the direction to the centre of the circle, the point of the path nearest to p
//   Comb      curvatureComb(path, step)                         the curvature all along, each piece at both its ends: for a graph
//   EdgeJoin  edgeJoin(S, edge)                                 how two faces go on in one another over an edge: gap, angle, jump of the curvature; grade
//                                                               -1 there is a gap, 0 they meet, 1 without a corner, 2 with one curvature
// Closed formulas for the plane, cylinder, cone, ball and ring; the free form by its second derivatives. Where a side of it is drawn together to a
// point: the limit from inside. At the tip of a cone there is none (ok = false).
#pragma once
#include "fb_wire.hpp"

namespace fb {

struct FaceBend { P3 p, n, d1, d2; double k1 = 0, k2 = 0; bool ok = false; double gauss() const { return k1 * k2; } double mean() const { return 0.5 * (k1 + k2); } double normal(const P3& d) const { const double a = dot(d, d1), b = dot(d, d2), l = a * a + b * b; return l > 0 ? (k1 * a * a + k2 * b * b) / l : 0; } };
struct CurveBend { P3 p, t, n; double k = 0; bool ok = false; };                             // t: the way it runs. n: towards the centre (0 where it is straight)
struct Tooth { P3 p, n; double k; };
typedef std::vector<std::vector<Tooth>> Comb;                                              // one list a piece of the path
struct EdgeJoin { double gap = 0, angle = 0, jump = 0, bend = 0; int grade = -1; bool seam = false; };  // jump: of the curvature across the edge; bend: the largest curvature there

namespace fcurv {

inline FaceBend sorted(FaceBend b) { if (b.k1 < b.k2) { std::swap(b.k1, b.k2); std::swap(b.d1, b.d2); } b.d2 = cross(b.n, b.d1); return b; }
inline FaceBend free(const Surf& s, const UV& q) {
  FaceBend b; P3 d[5]; b.p = s.eval(q.u, q.v, d); const P3 N = cross(d[0], d[1]); const double lu = norm(d[0]), lv = norm(d[1]), a = norm(N); if (!(a > 1e-10 * lu * lv) || !(lu * s.periodU() > 1e-7 * lv * s.periodV()) || !(lv * s.periodV() > 1e-7 * lu * s.periodU())) return b; b.n = N * (1 / a);
  // in the tangent plane, along Su and square to it: the matrix of the shape there is symmetric
  const P3 x = d[0] * (1 / lu), y = cross(b.n, x); const double c = dot(d[1], x), h = dot(d[1], y), L = dot(d[2], b.n), M = dot(d[3], b.n), K = dot(d[4], b.n), A = L / (lu * lu), B = (M / lu - c * A) / h, C = (K - 2 * c * h * B - c * c * A) / (h * h);
  const double w = 0.5 * std::atan2(2 * B, A - C), co = std::cos(w), si = std::sin(w); b.d1 = x * co + y * si; b.d2 = y * co - x * si; b.k1 = A * co * co + 2 * B * co * si + C * si * si; b.k2 = A * si * si - 2 * B * co * si + C * co * co; b.ok = std::isfinite(b.k1) && std::isfinite(b.k2); return sorted(b); }
inline FaceBend at(const Surf& s, const UV& q) {
  FaceBend b; b.p = s.eval(q.u, q.v); b.n = s.normal(q.u, q.v); b.ok = true; const double c = std::cos(q.u), i = std::sin(q.u); const P3 round = s.f.y * c - s.f.x * i; b.d1 = s.f.x; b.d2 = s.f.y;
  switch (s.kind) { case Surf::Plane: return sorted(b);
    case Surf::Cylinder: b.k1 = -1 / s.r; b.d1 = round; b.d2 = cross(b.n, round); return sorted(b);
    case Surf::Cone: { const double r = s.r + q.v * std::tan(s.r2); if (std::fabs(r) < 1e-12 * (std::fabs(s.r) + std::fabs(q.v))) { b.ok = false; return b; } b.k1 = -std::cos(s.r2) / std::fabs(r); b.d1 = round; b.d2 = cross(b.n, round); return sorted(b); }
    case Surf::Sphere: b.k1 = b.k2 = -1 / s.r; b.d1 = std::fabs(dot(round, b.n)) < 0.5 ? unit(round - b.n * dot(round, b.n)) : round; return sorted(b);
    case Surf::Torus: b.k1 = -std::cos(q.v) / (s.r + s.r2 * std::cos(q.v)); b.k2 = -1 / s.r2; b.d1 = round; b.d2 = cross(b.n, round); return sorted(b);
    default: break; }
  FaceBend f = free(s, q); if (f.ok) return f;  // a side drawn together to a point: from two places a little inside, on to it
  const double um = 0.5 * (s.ku.lo() + s.ku.hi()), vm = 0.5 * (s.kv.lo() + s.kv.hi()); auto in = [&](double h) { return free(s, {q.u + h * (um - q.u), q.v + h * (vm - q.v)}); }; const FaceBend x = in(1e-3), y = in(2e-3); if (!x.ok || !y.ok) { b.ok = false; return b; } f = x; f.p = b.p; f.k1 = 2 * x.k1 - y.k1; f.k2 = 2 * x.k2 - y.k2; f.n = unit(x.n * 2 - y.n); return f; }

}  // namespace fcurv

// flip: the outer normal of the face is the other one
inline FaceBend bendAt(const Surf& s, bool flip, const UV& q) { FaceBend b = fcurv::at(s, q); if (flip) { b.n = b.n * -1; b.k1 = -b.k1; b.k2 = -b.k2; b = fcurv::sorted(b); } return b; }
inline FaceBend faceBend(const Solid& S, int f, const P3& p) { if (f < 0 || f >= (int)S.f.size()) throw FastError("input", "no such face"); const Face& F = S.f[(size_t)f]; return bendAt(F.s, F.flip, F.s.nearest(p)); }

inline CurveBend curveBend(const Curve& c, double t) {
  CurveBend b; P3 d, dd; if (c.kind == Curve::Chain) { const double h = 0.05, lo = 0, hi = (double)c.pts.size() - 1, m = std::min(std::max(t, lo + h), hi - h); const P3 x = c.eval(m - h), y = c.eval(m), z = c.eval(m + h); b.p = c.eval(t); d = (z - x) * (0.5 / h); dd = (x + z - y * 2) * (1 / (h * h)); } else { const fsweep::Jet j = fsweep::jet(c, t); b.p = j.p; d = j.d; dd = j.dd; }
  const double l = norm(d); if (!(l > 0)) return b; b.t = d * (1 / l); const P3 n = dd - b.t * dot(dd, b.t); b.k = norm(n) / (l * l); b.n = b.k > 0 ? unit(n) : P3(); b.ok = std::isfinite(b.k); return b; }
inline CurveBend wireBend(const Path& p, const P3& x) { if (p.empty()) throw FastError("input", "no curve is given"); const fsweep::Place q = fsweep::nearTo(p, x); return curveBend(p[q.i].c, q.t); }

// step: the most between two teeth, as a part of the length of all
inline Comb curvatureComb(const Path& p, double step = 0.02) {
  Comb r; const double all = wireLength(p); for (const Strand& s : p) { const double l = wireLength({s}); std::vector<double> b; curveBreaks(s.c, s.t0, s.t1, b, 0.2); const int m = std::max(1, (int)std::ceil(l / (step * all * (double)std::max<size_t>(1, b.size() - 1)))); r.emplace_back(); for (size_t i = 0; i + 1 < b.size(); ++i) for (int k = i ? 1 : 0; k <= m; ++k) { const CurveBend q = curveBend(s.c, b[i] + (b[i + 1] - b[i]) * k / m); if (q.ok) r.back().push_back({q.p, q.n, q.k}); } if (s.rev) std::reverse(r.back().begin(), r.back().end()); }
  return r; }

inline EdgeJoin edgeJoin(const Solid& S, int e, double gapTol = 0, double angleTol = 1e-3, double jumpTol = 0.02) {  // jumpTol: of the larger curvature
  if (e < 0 || e >= (int)S.e.size()) throw FastError("input", "no such edge"); std::vector<int> f; for (size_t i = 0; i < S.f.size(); ++i) for (const Ring& r : S.f[i].rings) for (const Half& h : r.h) if (h.e == e) f.push_back((int)i); if (f.size() != 2) throw FastError("input", "the edge has one face only");
  const Edge& E = S.e[(size_t)e]; EdgeJoin J; J.seam = f[0] == f[1]; const double size = boxOf(S).size(), tol = gapTol > 0 ? gapTol : std::max(1e-6 * size, 4 * S.tol); UV h[2]; bool have = false; double worst = 0;
  for (int i = 0; i <= 32; ++i) { const double k = i == 0 ? 0.004 : i == 32 ? 0.996 : i / 32.0; P3 t; const P3 p = E.c.eval(E.t0 + k * (E.t1 - E.t0), &t); t = unit(t); FaceBend b[2]; for (int j = 0; j < 2; ++j) { const Face& F = S.f[(size_t)f[(size_t)j]]; h[j] = F.s.nearest(p, have ? &h[j] : nullptr); if (J.seam && j && F.s.periodicU()) h[j].u += F.s.periodU(); b[j] = bendAt(F.s, F.flip, h[j]); } have = true; J.gap = std::max(J.gap, dist(b[0].p, b[1].p)); J.angle = std::max(J.angle, fsweep::angle(b[0].n, b[1].n)); if (!b[0].ok || !b[1].ok) continue;
    const double x = b[0].normal(cross(b[0].n, t)), y = b[1].normal(cross(b[1].n, t)), m = std::max(std::fabs(x), std::fabs(y)); J.jump = std::max(J.jump, std::fabs(x - y)); J.bend = std::max(J.bend, m); if (std::fabs(x - y) > 1e-6 / size) worst = std::max(worst, std::fabs(x - y) / m); }
  J.grade = J.gap > tol ? -1 : J.angle > angleTol ? 0 : worst > jumpTol ? 1 : 2; return J; }

}  // namespace fb
