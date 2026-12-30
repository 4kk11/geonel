// fast/fb_patches.hpp — B-spline surfaces side by side as one sheet or one solid, and whether it folds or runs through itself.
//
//   patchSolid(grid, ringU, ringV, caps)   grid[i][j]: column i along u, row j along v. The end of one side is the start of the next, control point by
//                                          control point. ringU, ringV: the last column (row) meets the first; with one column the surface closes on
//                                          itself. A side that is one point is a pole. caps: where the columns go round and an end is flat, a plane there.
//                                          Closed all round: a solid, its faces outward; else a sheet. Planes, cylinders, cones, spheres and rings come out as such
//   sheetOf(s)                             one surface, whole
//   foldsBack(s)                           does its normal turn over somewhere inside; turnsOver(z, was, on): of a face, against what it was
//   pierces(S)                             do its triangles pierce one another; where they do, finer ones are asked before it is said
//   starShaped(S)                          of a solid that fastCheck lets pass: is it proven, without triangles, that it does not run through itself
//   runsThroughItself(S, sound)            the proof where S is known to pass fastCheck, and the triangles where there is none
#pragma once
#include <functional>
#include <set>
#include "fb_check.hpp"
#include "fb_make.hpp"
#include "fb_mesh.hpp"
#include "fb_nurbs.hpp"
#include "fb_ssi.hpp"
#include "fb_step_in.hpp"

namespace fb {
namespace fpatch {

// a side of a surface as a curve. side 0: v at its start, 1: v at its end, 2: u at its start, 3: u at its end
inline Curve sideOf(const Surf& s, int side) { const int nu = s.ku.count(), nv = s.kv.count(); Curve c; c.kind = Curve::BSpline; const bool alongU = side < 2; c.k = alongU ? s.ku : s.kv; const int n = alongU ? nu : nv, fix = side == 0 || side == 2 ? 0 : alongU ? nv - 1 : nu - 1; for (int i = 0; i < n; ++i) { const size_t q = (size_t)(alongU ? i * nv + fix : fix * nv + i); c.cp.push_back(s.cp[q]); if (!s.w.empty()) c.w.push_back(s.w[q]); } if (!c.w.empty()) { const double w = c.w[0]; bool same = true; for (double x : c.w) same = same && std::fabs(x - w) <= 1e-14 * w; if (same) c.w.clear(); } return c; }
// a B-spline that is a straight line or an arc: that one (its points are those of the B-spline, in the same order)
inline Edge edgeOf(const Curve& c, double eps) {
  Edge e; e.c = c; e.t0 = c.k.lo(); e.t1 = c.k.hi(); const P3 a = c.eval(c.k.lo()), b = c.eval(c.k.hi()); const double l = dist(a, b);
  if (l > eps) { const P3 d = (b - a) * (1 / l); double last = -1e300; bool line = true; for (const P3& p : c.cp) { const double x = dot(p - a, d); if (norm(p - a - d * x) > 0.01 * eps || x < last) { line = false; break; } last = x; } if (line) { e.c = lineCurve(a, b); e.t0 = 0; e.t1 = l; return e; } }
  if (c.k.deg < 2 || c.w.empty()) return e;
  std::vector<P3> q; for (int i = c.k.deg; i < c.k.count(); ++i) { const double u = c.k.t[(size_t)i], h = c.k.t[(size_t)i + 1] - u; if (h > 0) for (int j = 0; j < 7; ++j) q.push_back(c.eval(u + h * j / 7)); } q.push_back(c.eval(c.k.hi())); const size_t n = q.size(); const P3 A = q[n / 3] - q[0], B = q[2 * n / 3] - q[0], z = cross(A, B); const double zz = dot(z, z); if (!(zz > 1e-12 * dot(A, A) * dot(B, B))) return e;
  const P3 o = q[0] + (cross(z, A) * dot(B, B) + cross(B, z) * dot(A, A)) * (1 / (2 * zz)); const double r = dist(o, q[0]); Frame f; f.o = o; f.z = unit(z); f.x = unit(q[0] - o); f.y = cross(f.z, f.x); { P3 d; c.eval(c.k.lo(), &d); if (dot(d, f.y) < 0) { f.z = f.z * -1; f.y = f.y * -1; } } double t = 0; for (const P3& p : q) { const P3 x = f.local(p); if (std::fabs(x.z) > 0.01 * eps || std::fabs(std::hypot(x.x, x.y) - r) > 0.01 * eps) return e; double u = std::atan2(x.y, x.x); while (u < t - 1e-9) u += TWO_PI; if (u > t + PI) return e; t = std::max(t, u); }
  if (!(t > 0) || t > TWO_PI + 1e-9) return e; e.c = circleCurve(f, r); e.t0 = 0; e.t1 = std::fabs(t - TWO_PI) < 1e-9 ? TWO_PI : t; return e; }
inline bool flatRing(const std::vector<P3>& p, double eps, P3& mid, P3& n) { mid = n = {}; for (const P3& q : p) mid = mid + q * (1.0 / (double)p.size()); for (size_t i = 0; i < p.size(); ++i) n = n + cross(p[i] - mid, p[(i + 1) % p.size()] - mid); double size = 0; for (const P3& q : p) size = std::max(size, dist(q, mid)); if (!(norm(n) > 1e-7 * size * size)) return false; n = unit(n); for (const P3& q : p) if (std::fabs(dot(q - mid, n)) > eps) return false; return true; }
inline void turnOver(Solid& S) { for (Face& f : S.f) { f.flip = !f.flip; for (Ring& r : f.rings) { std::reverse(r.h.begin(), r.h.end()); for (Half& h : r.h) h.rev = !h.rev; } } }
inline Box roomOf(const Solid& S) { Box b = boxOf(S); for (const Face& f : S.f) if (f.rings.empty() && f.s.kind == Surf::BSpline) for (const P3& p : f.s.cp) b.add(p); return b; }  // (a surface that closes both ways has no edges to tell its size)
inline double sizeOf(const std::vector<std::vector<Surf>>& g) { Box b; for (const auto& c : g) for (const Surf& s : c) for (const P3& p : s.cp) b.add(p); return b.size(); }

}  // namespace fpatch

struct PatchReport { bool closed = false; int caps = 0, poles = 0; };

inline Solid patchSolid(std::vector<std::vector<Surf>> g, bool ringU, bool ringV, bool caps, PatchReport* report = nullptr, bool simplify = true) {
  using namespace fpatch; PatchReport rep; const size_t nu = g.size(), nv = nu ? g[0].size() : 0; if (!nu || !nv) throw FastError("input", "no surface is given"); const double size = sizeOf(g), tol = 1e-7 * size; if (!(size > 0) || !std::isfinite(size)) throw FastError("input", "a surface of no size");
  for (auto& c : g) { if (c.size() != nv) throw FastError("input", "columns of different heights"); for (Surf& s : c) { nurbs::netOf(s, 0); s.closedU = ringU && nu == 1; s.closedV = ringV && nv == 1; } }
  // the corners: those at the two ends of a side that is one point are one
  const size_t cu = ringU ? nu : nu + 1, cv = ringV ? nv : nv + 1; std::vector<int> id(cu * cv); for (size_t i = 0; i < id.size(); ++i) id[i] = (int)i; auto root = [&](size_t i) { while (id[i] != (int)i) i = (size_t)id[i]; return i; }; auto at = [&](size_t i, size_t j) { return (i % cu) * cv + j % cv; };
  auto corner = [&](size_t i, size_t j) { const Surf& s = g[i < nu ? i : nu - 1][j < nv ? j : nv - 1]; return s.eval(i < nu ? s.ku.lo() : s.ku.hi(), j < nv ? s.kv.lo() : s.kv.hi()); }; auto point = [&](const Curve& c) { for (const P3& p : c.cp) if (dist(p, c.cp[0]) > 0.01 * tol) return false; return true; };
  struct Side { Curve c; bool none = false; int e = -1; }; const bool noU = ringV && nv == 1, noV = ringU && nu == 1; std::vector<std::vector<Side>> H(nu, std::vector<Side>(cv)), V(cu, std::vector<Side>(nv));  // H[i][j]: along u at the start of row j. V[i][j]: along v at the start of column i
  if (!noU) for (size_t i = 0; i < nu; ++i) for (size_t j = 0; j < cv; ++j) { Side& s = H[i][j]; s.c = j < nv ? sideOf(g[i][j], 0) : sideOf(g[i][nv - 1], 1); s.none = point(s.c); if (s.none) id[root(at(i, j))] = (int)root(at(i + 1, j)); }
  if (!noV) for (size_t i = 0; i < cu; ++i) for (size_t j = 0; j < nv; ++j) { Side& s = V[i][j]; s.c = i < nu ? sideOf(g[i][j], 2) : sideOf(g[nu - 1][j], 3); s.none = point(s.c); if (s.none) id[root(at(i, j))] = (int)root(at(i, j + 1)); }
  Solid S; S.tol = tol; std::vector<int> vert(id.size(), -1); auto vertex = [&](size_t i, size_t j) { const size_t r = root(at(i, j)); if (vert[r] < 0) { vert[r] = (int)S.v.size(); S.v.push_back({corner(i, j), 0}); } return vert[r]; }; auto edge = [&](Side& s, int a, int b) { Edge e = edgeOf(s.c, tol); e.v0 = a; e.v1 = b; s.e = (int)S.e.size(); S.e.push_back(std::move(e)); };
  if (!noU) for (size_t i = 0; i < nu; ++i) for (size_t j = 0; j < cv; ++j) { const int a = vertex(i, j); if (!H[i][j].none) edge(H[i][j], a, noV ? a : vertex(i + 1, j)); }
  if (!noV) for (size_t i = 0; i < cu; ++i) for (size_t j = 0; j < nv; ++j) if (!V[i][j].none) { const int a = vertex(i, j); edge(V[i][j], a, noU ? a : vertex(i, j + 1)); }
  for (size_t i = 0; i < nu; ++i) for (size_t j = 0; j < nv; ++j) { Face F; F.s = g[i][j]; if (simplify) { Surf a; bool neg = false; if (fin::recognise(g[i][j], a, neg)) { F.s = a; F.flip = neg; } }
    const size_t k = noU ? 0 : (j + 1) % cv, r = (i + 1) % cu; auto put = [](Ring& q, const Side& s, bool rev) { if (!s.none) q.h.push_back({s.e, rev}); };
    if (noU && noV) {} else if (noV) { for (int end = 0; end < 2; ++end) { const Side& s = H[i][end ? k : j]; Ring q; if (s.none) { q.pole = vertex(i, end ? j + 1 : j); ++rep.poles; } else q.h = {{s.e, end == 1}}; F.rings.push_back(q); } } else if (noU) { Ring a, b; put(a, V[r][j], false); put(b, V[i][j], true); if (a.h.empty() || b.h.empty()) throw FastError("input", "a ring whose side is one point"); F.rings = {a, b}; }
    else { Ring q; put(q, H[i][j], false); put(q, V[r][j], false); put(q, H[i][k], true); put(q, V[i][j], true); if (q.h.size() < 2) throw FastError("input", "a surface with fewer than two sides"); if (q.h.size() < 4) ++rep.poles; F.rings = {q}; } S.f.push_back(std::move(F)); }
  // the caps
  bool open = !ringU && !(noU && noV); if (ringU && !ringV) for (int end = 0; end < 2; ++end) { const size_t j = end ? nv : 0; bool none = true, some = false; for (size_t i = 0; i < nu; ++i) { none = none && H[i][j].none; some = some || H[i][j].none; } if (none) continue; if (!caps || some) { open = true; continue; }
      std::vector<P3> l; for (size_t i = 0; i < nu; ++i) { const Curve& c = H[i][j].c; for (int a = c.k.deg; a < c.k.count(); ++a) { const double u = c.k.t[(size_t)a], h = c.k.t[(size_t)a + 1] - u; if (h > 0) for (int b = 0; b < 8; ++b) l.push_back(c.eval(u + h * b / 8)); } } P3 mid, n; if (!flatRing(l, tol, mid, n)) { open = true; continue; }
      if (!end) n = n * -1; Face F; F.s = planeSurf(mid, n, l[0] - mid); Ring r; for (size_t i = 0; i < nu; ++i) r.h.push_back({H[end ? i : nu - 1 - i][j].e, !end}); F.rings = {r}; S.f.push_back(std::move(F)); ++rep.caps; }
  if (!ringU && ringV) open = true;
  rep.closed = !open; if (rep.closed) { const double v = fastVolume(S); if (!(std::fabs(v) > 1e-12 * size * size * size)) { if (rep.caps) return patchSolid(std::move(g), ringU, ringV, false, report, simplify); throw FastError("check", "the solid has no volume"); }  // (both ends in one plane, and what is between them too: a flat ring)
    if (v < 0) turnOver(S); } if (report) *report = rep; return S; }

inline Solid sheetOf(const Surf& s, bool simplify = false) { return patchSolid({{s}}, s.closedU, s.closedV, false, nullptr, simplify); }

// does z turn over somewhere (`was`: what it was before it was changed, with the same shares of its parameters; `on`: is a place, by its shares, on the face)? Told by the stretch within the surface: where
// that comes to nothing and goes on below it the surface lies on itself, a flat one too. Where it is small beside what it is next to, it is looked at more closely
inline bool turnsOver(const Surf& z, const Surf* was = nullptr, const std::function<bool(double, double)>& on = {}) {
  if (z.kind != Surf::BSpline) return false; auto shares = [](const Knots& k) { std::vector<double> g, b; for (int i = k.deg; i <= k.count(); ++i) { const double t = (k.t[(size_t)i] - k.lo()) / (k.hi() - k.lo()); if (b.empty() || t > b.back() + 1e-12) b.push_back(t); } const int n = (int)b.size() - 1, m = n > 60 ? 1 : n > 24 ? 2 : std::max(3, 24 / std::max(1, n)); for (int i = 0; i < n; ++i) for (int j = 0; j < m; ++j) g.push_back(b[(size_t)i] + (b[(size_t)i + 1] - b[(size_t)i]) * (j + 0.5) / m); g.insert(g.begin(), 1e-4); g.push_back(1 - 1e-4); std::sort(g.begin(), g.end()); return g; };
  auto uv = [](const Surf& s, double u, double v) { return UV{s.ku.lo() + u * (s.ku.hi() - s.ku.lo()), s.kv.lo() + v * (s.kv.hi() - s.kv.lo())}; }; auto normal = [&](const Surf& s, double u, double v, double& l) { P3 a[5]; const UV q = uv(s, u, v); s.evalB(q.u, q.v, a); const P3 n = cross(a[0], a[1]); l = norm(n); if (!(l > 1e-10 * norm(a[0]) * norm(a[1]))) l = 0; l *= (s.ku.hi() - s.ku.lo()) * (s.kv.hi() - s.kv.lo()); return l > 0 ? unit(n) : P3{}; };
  struct At { P3 n; double k = 0; bool is = false; }; auto at = [&](double u, double v) { At r; double l, o = 1; if (was) { normal(*was, u, v, o); if (!(o > 0)) return r; } r.n = normal(z, u, v, l); if (!(l > 0)) return r; r.k = l / o; r.is = true; return r; };
  // between two places that look opposite ways, and did not before: a fold, unless the surface only bends sharply there. Halved twelve times, no more: a fold that was fitted is a narrow roll, not a line
  auto fold = [&](double u0, double v0, At a, double u1, double v1, At b) { for (int i = 0; i < 12; ++i) { const double u = 0.5 * (u0 + u1), v = 0.5 * (v0 + v1); const At m = at(u, v); if (!m.is) break; if (dot(a.n, m.n) >= 0 && dot(m.n, b.n) >= 0) return false; if (dot(a.n, m.n) < dot(m.n, b.n)) { u1 = u; v1 = v; b = m; } else { u0 = u; v0 = v; a = m; } } if (was) { double l; if (!(dot(normal(*was, u0, v0, l), normal(*was, u1, v1, l)) > 0)) return false; } return !on || on(0.5 * (u0 + u1), 0.5 * (v0 + v1)); };
  std::function<bool(const std::vector<double>&, const std::vector<double>&, int)> look = [&](const std::vector<double>& gu, const std::vector<double>& gv, int depth) { const size_t n = gv.size(); std::vector<At> q(gu.size() * n); double all = 0; std::vector<size_t> below(n, gu.size());  // (the last place before it that has a normal: the fold of a surface that is the same with its two ways exchanged runs through the places themselves, where there is none)
    for (size_t i = 0; i < gu.size(); ++i) { size_t left = n; for (size_t j = 0; j < n; ++j) { At& a = q[i * n + j]; a = at(gu[i], gv[j]); if (!a.is) continue; all = std::max(all, a.k); const size_t b = below[j]; if (b < gu.size() && dot(q[b * n + j].n, a.n) < 0 && fold(gu[b], gv[j], q[b * n + j], gu[i], gv[j], a)) return true; if (left < n && dot(q[i * n + left].n, a.n) < 0 && fold(gu[i], gv[left], q[i * n + left], gu[i], gv[j], a)) return true; below[j] = i; left = j; } }
    if (depth >= 3) return false; for (size_t i = 0; i + 1 < gu.size(); ++i) for (size_t j = 0; j + 1 < n; ++j) { double lo = 1e300, hi = 0; bool is = true; for (const At* a : {&q[i * n + j], &q[i * n + j + 1], &q[(i + 1) * n + j], &q[(i + 1) * n + j + 1]}) { is = is && a->is; lo = std::min(lo, a->k); hi = std::max(hi, a->k); } if (!is || lo > 0.6 * (hi - lo) + 1e-3 * all) continue; std::vector<double> x, y; for (int k = 0; k <= 4; ++k) { x.push_back(gu[i] + (gu[i + 1] - gu[i]) * k / 4); y.push_back(gv[j] + (gv[j + 1] - gv[j]) * k / 4); } if (look(x, y, depth + 1)) return true; } return false; };
  return look(shares(z.ku), shares(z.kv), 0); }

// Do all normals of the surface lie within 45 degrees of one direction? By its control points: Su and Sv are sums, with no factor below 0, of the steps from pole to pole the one way and the other, so Su x Sv is
// one of the products of two such steps, and what holds for each of these holds for it. Then no two normals look opposite ways, and there is one everywhere (each product above 1e-6 of the lengths of the two
// steps along that direction, so theirs is too): foldsBack() below, place by place, can only say no. true: proven. false: not told (weights that differ, a step of no length, more than 4096 products)
inline bool oneWay(const Surf& s) {
  if (s.kind != Surf::BSpline) return false; for (double w : s.w) if (w != s.w[0] || !(w > 0)) return false;
  const int nu = s.ku.count(), nv = s.kv.count(); if (nu < 2 || nv < 2 || (double)((nu - 1) * nv) * (double)(nu * (nv - 1)) > 4096) return false;
  double big = 0; for (const P3& p : s.cp) big = std::max(big, norm(p)); std::vector<P3> a, b; std::vector<double> la, lb; P3 sa, sb;
  for (int i = 0; i < nu; ++i) for (int j = 0; j < nv; ++j) { const P3& p = s.cp[(size_t)(i * nv + j)];
    if (i + 1 < nu) { a.push_back(s.cp[(size_t)((i + 1) * nv + j)] - p); la.push_back(norm(a.back())); sa = sa + a.back(); if (!(la.back() > 1e-9 * big)) return false; }
    if (j + 1 < nv) { b.push_back(s.cp[(size_t)(i * nv + j + 1)] - p); lb.push_back(norm(b.back())); sb = sb + b.back(); if (!(lb.back() > 1e-9 * big)) return false; } }
  P3 n = cross(sa, sb); const double l = norm(n); if (!(l > 0)) return false; n = n * (1 / l);
  for (size_t i = 0; i < a.size(); ++i) for (size_t j = 0; j < b.size(); ++j) { const P3 c = cross(a[i], b[j]); const double h = dot(c, n); if (!(h > 1e-6 * la[i] * lb[j]) || !(h * h >= 0.52 * dot(c, c))) return false; }
  return true; }

// The same for a surface that goes round, as that of a circle does (weights that change from row to row in u only, spans that do not share more than their ends): each span cut in three, and any two places of
// one third, or of two thirds next to each other, have normals within 90 degrees. turnsOver() asks no two that are farther apart (its places lie no more than a third of a span apart in u, and one
// above the other in v). Why the poles tell it with weights too: S = sum of w_i N_i(u) Q_i(v) / sum of w_i N_i(u), and Su is a sum, with no factor below 0, of the steps from Q_i to Q_i+1 (N_k / N_i does not
// fall for k > i), each of these one of the steps from pole to pole; Sv is a mean of its steps
inline bool goesRound(const Surf& s) {
  if (s.kind != Surf::BSpline) return false; const int p = s.ku.deg, nu = s.ku.count(), nv = s.kv.count(), n = p > 0 ? (nu - 1) / p : 0; if (p < 1 || p > 5 || nv < 2 || n < 1 || n > 24 || nu != n * p + 1 || (double)n * p * (p + 1) * nv * (nv - 1) > 4096) return false;
  for (int k = 1; k < n; ++k) for (int i = 1; i < p; ++i) if (s.ku.t[(size_t)(k * p + 1 + i)] != s.ku.t[(size_t)(k * p + 1)]) return false; for (int k = 0; k < n; ++k) if (!(s.ku.t[(size_t)(k * p + p + 1)] > s.ku.t[(size_t)(k * p + p)])) return false;
  std::vector<double> w((size_t)nu, 1.0); if (!s.w.empty()) for (int i = 0; i < nu; ++i) { w[(size_t)i] = s.w[(size_t)(i * nv)]; if (!(w[(size_t)i] > 0)) return false; for (int j = 1; j < nv; ++j) if (s.w[(size_t)(i * nv + j)] != w[(size_t)i]) return false; }
  double big = 0; for (const P3& q : s.cp) big = std::max(big, norm(q)); P3 last; double wide = 0; std::vector<P3> q((size_t)((p + 1) * nv)), a, b; std::vector<double> la, lb;
  for (int k = 0; k < 3 * n; ++k) { const int at = k / 3 * p; const double t0 = (k % 3) / 3.0, t1 = (k % 3 + 1) / 3.0;
    for (int j = 0; j < nv; ++j) for (int i = 0; i <= p; ++i) { P3 x[6]; double y[6]; for (int m = 0; m <= p; ++m) { y[m] = w[(size_t)(at + m)]; x[m] = s.cp[(size_t)((at + m) * nv + j)] * y[m]; }  // (the poles of the third: i times its end, else its start)
        for (int r = 1; r <= p; ++r) { const double t = r <= i ? t1 : t0; for (int m = 0; m <= p - r; ++m) { x[m] = x[m] * (1 - t) + x[m + 1] * t; y[m] = y[m] * (1 - t) + y[m + 1] * t; } } q[(size_t)(i * nv + j)] = x[0] * (1 / y[0]); }
    a.clear(); b.clear(); la.clear(); lb.clear(); P3 sa, sb; auto step = [&](std::vector<P3>& to, std::vector<double>& l, P3& sum, const P3& d) { to.push_back(d); l.push_back(norm(d)); sum = sum + d; return l.back() > 1e-9 * big; };
    for (int i = 0; i <= p; ++i) for (int j = 0; j < nv; ++j) { if (i < p && !step(a, la, sa, q[(size_t)((i + 1) * nv + j)] - q[(size_t)(i * nv + j)])) return false; if (j + 1 < nv && !step(b, lb, sb, q[(size_t)(i * nv + j + 1)] - q[(size_t)(i * nv + j)])) return false; }
    P3 m = cross(sa, sb); const double l = norm(m); if (!(l > 0)) return false; m = m * (1 / l); double least = 1;
    for (size_t i = 0; i < a.size(); ++i) for (size_t j = 0; j < b.size(); ++j) { const P3 c = cross(a[i], b[j]); const double h = dot(c, m); if (!(h > 1e-6 * la[i] * lb[j])) return false; least = std::min(least, h / norm(c)); }
    const double r = std::acos(std::min(1.0, least)); if (!(2 * r < 1.57) || (k && !(std::acos(std::max(-1.0, std::min(1.0, dot(m, last)))) + r + wide < 1.57))) return false; last = m; wide = r; }
  return true; }

// a whole surface; and where it comes to nothing inside. byPlaces: without asking oneWay and goesRound first (the answer is the same, tests_fast_folds)
inline bool foldsBack(const Surf& s, bool byPlaces = false) {
  if (s.kind != Surf::BSpline || (!byPlaces && (oneWay(s) || goesRound(s)))) return false; for (int i = 1; i < 12; ++i) for (int j = 1; j < 12; ++j) { P3 d[5]; s.evalB(s.ku.lo() + (s.ku.hi() - s.ku.lo()) * (i + 0.031) / 12.1, s.kv.lo() + (s.kv.hi() - s.kv.lo()) * (j + 0.047) / 12.1, d); if (!(norm(cross(d[0], d[1])) > 1e-10 * norm(d[0]) * norm(d[1]))) return true; } return turnsOver(s); }

// Is all of the surface of a closed solid seen from one point inside, each place of it from its back? Then it can not run through itself: seen from there it lies once over the sphere of all directions.
//   why: where every normal looks away from the point c, the way from the surface to that sphere is one to one near every place (over an edge too: the two faces lie on both sides of it). A closed
//   surface in one piece that covers the sphere so, and goes once round each of its corners (the angles there, seen from c, make one turn), covers it once.
// true only where it is proven for whole faces: a plane, a cylinder, a cone, a ball by formula; a B-spline span by span, by the Bernstein coefficients of det(S - c, Su, Sv) w^3, a polynomial of
// degree 3p - 1, 3q - 1 (4p - 1, 4q - 1 from a line, w^4): all of them above 0, and it is. false: not told
struct Star { P3 c; double least = 0;  // least: how far each tangent plane has to stay from c
  bool line = false; P3 d;  // line: seen from the line through c along d instead, each place from the point of it at the same height
  P3 away(const P3& x) const { return line ? x - d * dot(x, d) : x; }
  static const std::vector<double>& toBernstein(int n) {  // from the values at (i + 1/2) / (n + 1), row by row
    static thread_local std::vector<double> M[33]; std::vector<double>& R = M[n]; if (!R.empty()) return R; const int m = n + 1; std::vector<double> A((size_t)(m * 2 * m), 0.0); auto at = [&](int i, int j) -> double& { return A[(size_t)(i * 2 * m + j)]; };
    for (int i = 0; i < m; ++i) { const double t = (i + 0.5) / m; double b = 1; for (int j = 0; j < m; ++j) { at(i, j) = b * std::pow(t, j) * std::pow(1 - t, n - j); b = b * (n - j) / (j + 1); } at(i, m + i) = 1; }
    for (int k = 0; k < m; ++k) { int p = k; for (int i = k; i < m; ++i) if (std::fabs(at(i, k)) > std::fabs(at(p, k))) p = i; for (int j = 0; j < 2 * m; ++j) std::swap(at(k, j), at(p, j)); const double d = 1 / at(k, k); for (int j = 0; j < 2 * m; ++j) at(k, j) *= d; for (int i = 0; i < m; ++i) if (i != k) { const double f = at(i, k); if (f != 0) for (int j = 0; j < 2 * m; ++j) at(i, j) -= f * at(k, j); } }
    R.resize((size_t)(m * m)); for (int i = 0; i < m; ++i) for (int j = 0; j < m; ++j) R[(size_t)(i * m + j)] = at(i, m + j); return R; }
  bool spline(const Surf& s, double sign) const {
    const int p = s.ku.deg, q = s.kv.deg, m = line && !s.w.empty() ? 4 : 3, nu = m * p, nv = m * q; if (p < 1 || q < 1 || nu > 16 || nv > 16) return false; const size_t N = (size_t)s.kv.count(); const std::vector<double>&A = toBernstein(nu - 1), &B = toBernstein(nv - 1);
    struct At { int s; double b[2][6]; }; auto places = [](const Knots& k, int n) { std::vector<At> r; for (int i = k.deg; i < k.count(); ++i) { const double a = k.t[(size_t)i], h = k.t[(size_t)i + 1] - a; if (!(h > 0)) continue; for (int j = 0; j < n; ++j) { double b[3][26]; k.basisTo<1>(i, a + h * (j + 0.5) / n, b); At x; x.s = i - k.deg; for (int d = 0; d < 2; ++d) for (int e = 0; e <= k.deg; ++e) x.b[d][e] = b[d][e]; r.push_back(x); } } return r; };
    const std::vector<At> U = places(s.ku, nu), V = places(s.kv, nv); if (U.size() * V.size() > 20000) return false; double D[16][16], E[16][16];
    for (double w : s.w) if (!(w > 0)) return false;
    for (size_t i0 = 0; i0 < U.size(); i0 += (size_t)nu) for (size_t j0 = 0; j0 < V.size(); j0 += (size_t)nv) { double big = 0;
        P3 G[6][6]; double W[6][6]; for (int a = 0; a <= p; ++a) for (int b = 0; b <= q; ++b) { const size_t id = (size_t)(U[i0].s + a) * N + (size_t)(V[j0].s + b); W[a][b] = s.w.empty() ? 1 : s.w[id]; G[a][b] = (s.cp[id] - c) * W[a][b]; }
        for (int i = 0; i < nu; ++i) { const At& u = U[i0 + (size_t)i]; P3 R0[6], R1[6]; double w0[6], w1[6]; for (int b = 0; b <= q; ++b) { w0[b] = w1[b] = 0; for (int a = 0; a <= p; ++a) { R0[b] = R0[b] + G[a][b] * u.b[0][a]; R1[b] = R1[b] + G[a][b] * u.b[1][a]; w0[b] += W[a][b] * u.b[0][a]; w1[b] += W[a][b] * u.b[1][a]; } }
          for (int j = 0; j < nv; ++j) { const At& v = V[j0 + (size_t)j]; P3 X, Xu, Xv; double w = 0, wu = 0, wv = 0; for (int b = 0; b <= q; ++b) { X = X + R0[b] * v.b[0][b]; Xu = Xu + R1[b] * v.b[0][b]; Xv = Xv + R0[b] * v.b[1][b]; w += w0[b] * v.b[0][b]; wu += w1[b] * v.b[0][b]; wv += w0[b] * v.b[1][b]; } P3 n = cross(Xu, Xv); if (m == 4) n = n * w - cross(Xu, X) * wv - cross(X, Xv) * wu; D[i][j] = sign * dot(away(X), n); big = std::max(big, norm(n) * w); } }
        // (|n| w is no less than the length of Su x Sv, times w^3, but for the part of it along S - c)
        for (int i = 0; i < nu; ++i) for (int j = 0; j < nv; ++j) { double x = 0; for (int k = 0; k < nu; ++k) x += A[(size_t)(i * nu + k)] * D[k][j]; E[i][j] = x; }
        for (int i = 0; i < nu; ++i) for (int j = 0; j < nv; ++j) { double x = 0; for (int k = 0; k < nv; ++k) x += B[(size_t)(j * nv + k)] * E[i][k]; if (!(x > least * big)) return false; } }
    return true; }
  bool face(const Face& F) const { const Surf& s = F.s; const P3 d = c - s.f.o; const double z = dot(d, s.f.z); if (s.kind == Surf::Plane) return (F.flip ? z : -z) > least; if (s.kind == Surf::BSpline) return spline(s, F.flip ? -1 : 1);
    if (F.flip) return false; const double off = norm(d - s.f.z * z); if (s.kind == Surf::Cylinder) return s.r - off > least; if (s.kind == Surf::Sphere) return s.r - norm(d) > least; if (s.kind == Surf::Cone) return (s.r + z * std::tan(s.r2) - off) * std::cos(s.r2) > least && std::fabs(s.r2) < 1.55; return false; }
  // the row of poles at the start or the end of v goes round the line one way (way 1: against the clock about d), so far
  bool round(const Surf& s, bool end, double way, double& turned) const { const int p = s.ku.deg, n = 2 * p; if (n > 16) return false; const size_t N = (size_t)s.kv.count(), j = end ? N - 1 : 0; const std::vector<double>& A = toBernstein(n - 1);
    for (int i = p; i < s.ku.count(); ++i) { const double a = s.ku.t[(size_t)i], h = s.ku.t[(size_t)i + 1] - a; if (!(h > 0)) continue; double D[16], big = 0; P3 last; for (int k = -1; k <= n; ++k) { const double t = k < 0 ? 0 : k == n ? 1 : (k + 0.5) / n; double b[3][26]; s.ku.basisTo<1>(i, a + h * t, b); P3 X, Xu; double w = 0, wu = 0; for (int e = 0; e <= p; ++e) { const size_t id = (size_t)(i - p + e) * N + j; const double g = s.w.empty() ? 1 : s.w[id]; const P3 q = (s.cp[id] - c) * g; X = X + q * b[0][e]; Xu = Xu + q * b[1][e]; w += g * b[0][e]; wu += g * b[1][e]; }
          const P3 y = away(X); if (k >= 0) turned += way * std::atan2(dot(d, cross(last, y)), dot(last, y)); last = y; if (k >= 0 && k < n) { D[k] = way * dot(d, cross(X, Xu)); big = std::max(big, norm(Xu * w - X * wu)); } }
      for (int k = 0; k < n; ++k) { double x = 0; for (int e = 0; e < n; ++e) x += A[(size_t)(k * n + e)] * D[e]; if (!(x > least * big)) return false; } }
    return true; }
  // the angles at the corners, seen from c, make one turn at each. lids (two faces, seen from a line): those of the walls alone, less than a turn
  bool corners(const Solid& S, const int* lids = nullptr) const { std::vector<double> sum(S.v.size(), 0.0); for (const Face& F : S.f) for (const Ring& r : F.rings) { if (lids && (&F == &S.f[(size_t)lids[0]] || &F == &S.f[(size_t)lids[1]])) continue; const size_t n = r.h.size(); if (!n) return false; for (size_t i = 0; i < n; ++i) { const Half &g = r.h[(i + n - 1) % n], &h = r.h[i]; const Edge &a = S.e[(size_t)g.e], &b = S.e[(size_t)h.e]; const int v = h.rev ? b.v1 : b.v0; if (v != (g.rev ? a.v0 : a.v1)) return false;
        P3 x, y; b.c.eval(h.rev ? b.t1 : b.t0, &x); a.c.eval(g.rev ? a.t0 : a.t1, &y); if (h.rev) x = x * -1; if (!g.rev) y = y * -1; const P3 o = unit(away(S.v[(size_t)v].p - c)); x = x - o * dot(x, o); y = y - o * dot(y, o); if (!(norm(x) > 0 && norm(y) > 0)) return false;
        x = unit(x); y = unit(y); double w = std::atan2(dot(o, cross(x, y)), dot(x, y)); if (std::fabs(w) < 1e-6) return false; if (w < 0) w += TWO_PI; sum[(size_t)v] += w; } }
    for (double x : sum) if (lids ? x > TWO_PI - 1e-3 : x != 0 && std::fabs(x - TWO_PI) > 1e-3) return false; return true; } };
inline bool starShaped(const Solid& S) {
  if (S.f.size() < 2 || S.f.size() > 200) return false; std::vector<int> way(S.e.size() * 2, 0), g(S.f.size()), of(S.e.size(), -1); for (size_t i = 0; i < g.size(); ++i) g[i] = (int)i; auto root = [&](int i) { while (g[(size_t)i] != i) i = g[(size_t)i]; return i; };
  for (size_t f = 0; f < S.f.size(); ++f) { const Surf::Kind k = S.f[f].s.kind; if (k == Surf::Torus || S.f[f].rings.empty()) return false; for (const Ring& r : S.f[f].rings) for (const Half& h : r.h) { ++way[(size_t)h.e * 2 + (h.rev ? 1 : 0)]; int& o = of[(size_t)h.e]; if (o < 0) o = (int)f; else g[(size_t)root((int)f)] = root(o); } }
  for (size_t e = 0; e < S.e.size(); ++e) if (way[2 * e] != 1 || way[2 * e + 1] != 1) return false; for (size_t f = 1; f < S.f.size(); ++f) if (root((int)f) != root(0)) return false;
  // a point from which it may be so: tangent planes at some places of each face; from the middle on, away from the one that is nearest or that it lies outside of
  std::vector<std::pair<P3, P3>> t; Box b; for (const Edge& e : S.e) for (int i = 0; i < 4; ++i) b.add(e.c.eval(e.t0 + (e.t1 - e.t0) * i / 4)); const double size = b.size(); if (!(size > 0)) return false;
  for (const Face& F : S.f) { const Surf& s = F.s; const double k = F.flip ? -1 : 1; if (s.kind == Surf::Plane) t.push_back({s.f.o, s.f.z * k}); else if (s.kind == Surf::BSpline) { for (int i = 0; i < 4; ++i) for (int j = 0; j < 3; ++j) { P3 d[5]; const P3 p = s.evalB1(s.ku.lo() + (s.ku.hi() - s.ku.lo()) * (i + 0.5) / 4, s.kv.lo() + (s.kv.hi() - s.kv.lo()) * j / 2, d); const P3 n = cross(d[0], d[1]); if (norm(n) > 0) t.push_back({p, unit(n) * k}); } }
    else if (F.flip) return false; else for (const Ring& r : F.rings) for (const Half& h : r.h) { const Edge& e = S.e[(size_t)h.e]; for (int i = 0; i < 4; ++i) { const P3 p = e.c.eval(e.t0 + (e.t1 - e.t0) * i / 4); const UV q = s.nearest(p); t.push_back({p, s.normal(q.u, q.v)}); } } }
  auto from = [&](Star& R) { P3 c = R.c; double best = -1e300; for (int k = 0; k < 100; ++k) { double lo = 1e300; P3 to; for (const auto& x : t) { const P3 n = x.second; const double z = dot(R.away(x.first - c), n); if (z < lo) lo = z, to = R.away(n); } if (lo > best) best = lo, R.c = c; if (best > 2e-2 * size) break; c = c - to * (0.25 * size / (k + 2)); } return best > R.least; };
  Star R; R.least = 1e-5 * size; R.c = (b.lo + b.hi) * 0.5; bool all = from(R); for (size_t f = 0; f < S.f.size() && all; ++f) all = R.face(S.f[f]); if (all && R.corners(S)) return true;
  // Walls between two flat lids, all round a line: by the angle about it and the height along it the walls lie on a cylinder, one to one near every place; the rims of the lids go round it once, that of the one
  // all below that of the other; so the walls cover what is between the two rims once. They lie on the inner side of both lids, and touch them in the rims alone
  int lid[2]; size_t n = 0; for (size_t f = 0; f < S.f.size(); ++f) if (S.f[f].s.kind == Surf::Plane) { if (n == 2 || S.f[f].rings.size() != 1) return false; lid[n++] = (int)f; } else if (S.f[f].s.kind != Surf::BSpline || S.f[f].rings.size() != (S.f[f].s.closedU ? 2 : 1)) return false; if (n != 2) return false;
  P3 o[2], m[2]; double hi = -1e300, lo = 1e300; for (int k = 0; k < 2; ++k) { const Face& F = S.f[(size_t)lid[k]]; m[k] = F.s.f.z * (F.flip ? -1.0 : 1.0); double w = 0; for (const Half& h : F.rings[0].h) { const Edge& e = S.e[(size_t)h.e]; for (int i = 0; i < 8; ++i) { o[k] = o[k] + e.c.eval(e.t0 + (e.t1 - e.t0) * (i + 0.5) / 8); ++w; } } o[k] = o[k] * (1 / w); }
  if (!(dist(o[0], o[1]) > 1e-3 * size)) return false; Star L; L.least = R.least; L.line = true; L.d = unit(o[1] - o[0]); L.c = (b.lo + b.hi) * 0.5; if (!(dot(m[1], L.d) > 0.1 && dot(m[0], L.d) < -0.1)) return false; t.erase(std::remove_if(t.begin(), t.end(), [&](const std::pair<P3, P3>& x) { for (const Face& F : S.f) if (F.s.kind == Surf::Plane && dist(x.first, F.s.f.o) == 0) return true; return false; }), t.end()); if (!from(L)) return false;
  double turned[2] = {0, 0}; const double on = std::max(S.tol, 1e-9 * size); for (size_t f = 0; f < S.f.size(); ++f) { if ((int)f == lid[0] || (int)f == lid[1]) continue; const Surf& s = S.f[f].s; const size_t N = (size_t)s.kv.count(), M = (size_t)s.ku.count(); if (s.kv.lo() != s.kv.t[0] || s.kv.hi() != s.kv.t.back()) return false;
    const int first = std::fabs(dot(s.cp[0] - o[0], m[0])) < std::fabs(dot(s.cp[0] - o[1], m[1])) ? 0 : 1; for (size_t i = 0; i < M; ++i) for (size_t j = 0; j < N; ++j) for (int k = 0; k < 2; ++k) { const P3& p = s.cp[i * N + j]; const double z = -dot(p - o[k], m[k]); if (j == (k == first ? 0 : N - 1)) { if (!(std::fabs(z) <= on)) return false; const double h = dot(p, L.d); if (k) lo = std::min(lo, h); else hi = std::max(hi, h); } else if (!(z > L.least)) return false; }
    const double sign = S.f[f].flip ? -1 : 1, way = first == 0 ? sign : -sign; if (!L.round(s, false, way, turned[first]) || !L.round(s, true, way, turned[1 - first]) || !L.spline(s, sign)) return false; }
  return hi < lo - L.least && std::fabs(turned[0] - TWO_PI) < 1e-3 && std::fabs(turned[1] - TWO_PI) < 1e-3 && L.corners(S, lid); }

// do triangles pierce one another? own: the face of each; meet: the faces that have an edge in common, the lesser first; size: of all of it. Those with a corner in common are left out
struct PierceTri { P3 p[3], n; double room = 0; int k[3];  // k: the corners by their numbers in the mesh of the face
  void set(double size) { const P3 e = p[1] - p[0], g = p[2] - p[0]; n = cross(e, g); room = 1e-13 * size * norm(e) * norm(g); } };
inline bool trianglesPierce(const std::vector<PierceTri>& t, const std::vector<Box>& b, const std::vector<int>& own, const std::set<std::pair<int, int>>& meet, double size) { typedef PierceTri T;
    Bvh B; B.build(b); auto pierce = [](const P3& p, const P3& q, const T& x, bool beside) { const P3 d = q - p, e = x.p[1] - x.p[0], f = x.p[2] - x.p[0], h = cross(d, f); const double D = dot(e, h); if (!(std::fabs(D) > 1e-12 * norm(d) * norm(e) * norm(f))) return false; const P3 s = p - x.p[0]; const double u = dot(s, h) / D; const P3 g = cross(s, e); const double v = dot(d, g) / D, w = dot(f, g) / D; if (!(u >= 0 && v >= 0 && u + v <= 1 && w >= 0 && w <= 1)) return false; const double z = 1e-9; const bool end = w <= z || w >= 1 - z, side = u <= z || v <= z || u + v >= 1 - z; return !(beside ? end || side : end && side); };  // (an end of the one on a side of the other: a corner of the mesh in the middle of a side, not a crossing)
    bool hit = false; const double near = 1e-9 * size, far = near * near * (1 + 1e-9); int was0 = -1, was1 = -1; bool wasBeside = false;
    // does all of y lie on one side of the plane of x, by more than what rounding can do to the numbers of pierce (its w is then not between 0 and 1): no side of y goes through x
    auto beyond = [](const T& y, const T& x) { const double a = dot(y.p[0] - x.p[0], x.n), b = dot(y.p[1] - x.p[0], x.n), c = dot(y.p[2] - x.p[0], x.n); return (a > x.room && b > x.room && c > x.room) || (a < -x.room && b < -x.room && c < -x.room); };
    auto pair = [&](int i, int j) { if (i > j) std::swap(i, j); const T &x = t[(size_t)i], &y = t[(size_t)j]; if (own[(size_t)i] == own[(size_t)j]) for (int p : x.k) for (int q : y.k) if (p == q) return;
      const bool noY = beyond(y, x), noX = beyond(x, y); if (noX && noY) return; for (const P3& p : x.p) for (const P3& q : y.p) { const P3 d = p - q; if (!(dot(d, d) > far) && dist(p, q) <= near) return; }  // (far: surely more than near; else the distance itself is asked)
      const int f0 = std::min(own[(size_t)i], own[(size_t)j]), f1 = std::max(own[(size_t)i], own[(size_t)j]); if (f0 != was0 || f1 != was1) { was0 = f0; was1 = f1; wasBeside = f0 != f1 && meet.count({f0, f1}) > 0; } const bool beside = wasBeside; for (size_t k = 0; k < 3 && !hit; ++k) hit = (!noX && pierce(x.p[k], x.p[(k + 1) % 3], y, beside)) || (!noY && pierce(y.p[k], y.p[(k + 1) % 3], x, beside)); };
    // the tree against itself: each pair of triangles whose boxes meet once
    std::vector<std::pair<int, int>> st; if (!B.t.empty()) st.push_back({0, 0}); while (!st.empty() && !hit) { const auto a = st.back(); st.pop_back(); const Bvh::N &m = B.t[(size_t)a.first], &n = B.t[(size_t)a.second];
      if (a.first == a.second) { if (m.l >= 0) { st.push_back({m.l, m.l}); st.push_back({m.r, m.r}); st.push_back({m.l, m.r}); } else for (int i = m.a; i < m.a + m.n && !hit; ++i) for (int j = i + 1; j < m.a + m.n && !hit; ++j) if (b[(size_t)B.id[(size_t)i]].meets(b[(size_t)B.id[(size_t)j]])) pair(B.id[(size_t)i], B.id[(size_t)j]); continue; }
      if (!m.b.meets(n.b)) continue; if (m.l < 0 && n.l < 0) { for (int i = m.a; i < m.a + m.n && !hit; ++i) { const Box& q = b[(size_t)B.id[(size_t)i]]; if (!q.meets(n.b)) continue; for (int j = n.a; j < n.a + n.n && !hit; ++j) if (q.meets(b[(size_t)B.id[(size_t)j]])) pair(B.id[(size_t)i], B.id[(size_t)j]); } continue; }
      if (n.l < 0 || (m.l >= 0 && m.n >= n.n)) { st.push_back({m.l, a.second}); st.push_back({m.r, a.second}); } else { st.push_back({a.first, n.l}); st.push_back({a.first, n.r}); } }
  return hit; }
inline bool pierces(const Solid& S) {
  // faces that meet in an edge: near to it a corner of the triangles of the one often lies just on a triangle of the other (a wall that ends on a flat lid)
  std::set<std::pair<int, int>> meet; { std::vector<std::vector<int>> of(S.e.size()); for (size_t f = 0; f < S.f.size(); ++f) for (const Ring& r : S.f[f].rings) for (const Half& h : r.h) of[(size_t)h.e].push_back((int)f); for (const auto& l : of) for (int a : l) for (int b : l) if (a < b) meet.insert({a, b}); }
  const Box all = fpatch::roomOf(S); for (double sag : {4e-4, 4e-5, 5e-6}) { MeshOptions o; o.sag = sag * all.size(); o.turn = sag < 1e-4 ? 0.08 : 0.2; o.most = sag < 1e-4 ? 256 : 96; const SolidMesh M = meshSolid(S, o); typedef PierceTri T; std::vector<T> t; std::vector<Box> b; std::vector<int> own; { size_t n = 0; for (const FaceMesh& f : M.f) n += f.tri.size() / 3; t.reserve(n); b.reserve(n); own.reserve(n); } for (const FaceMesh& f : M.f) { if (!f.ok) throw FastError("check", "a face of it cannot be shown: " + f.why); for (size_t i = 0; i + 2 < f.tri.size(); i += 3) { T x; Box q; for (size_t k = 0; k < 3; ++k) { x.k[k] = f.tri[i + k]; x.p[k] = f.p[(size_t)x.k[k]]; q.add(x.p[k]); } x.set(all.size()); t.push_back(x); b.push_back(q); own.push_back((int)(&f - M.f.data())); } }
    if (!trianglesPierce(t, b, own, meet, all.size())) return false; }
  return true; }

// sound: fastCheck has let the solid pass. Only then is a proof enough (it takes the borders of the faces for simple: a prism over a pentagram is seen from its middle, too); the triangles are asked where there is none
inline bool runsThroughItself(const Solid& S, bool sound = false) { return !(sound && starShaped(S)) && pierces(S); }

}  // namespace fb
