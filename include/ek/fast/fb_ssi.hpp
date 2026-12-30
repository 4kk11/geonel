// fast/fb_ssi.hpp — a curve with a surface, a surface with a surface: doubles and a tolerance.
//
//   Bvh                            a tree of boxes
//   SurfMesh                       a grid on a free-form surface with a box a cell (each holds its piece of the surface)
//   Patch                          what is known of the surface of a face: its box, its (u, v) box, the mesh (made when asked)
//   curveSurf(c, t0, t1, box, P, tol)  where a piece of a curve meets a surface: transversal roots, touches (nearer than tol
//                                  without crossing), and `on`: it runs on the surface
//   surfSurf(A, B, box, tol, seeds)  seeds: points known to lie on both (where an edge of the one meets the other): each gets its curve
//                                       the curves two surfaces share inside a box: lines, circles, ellipses where the pair has them
//                                  (everything round one axis, parallel cylinders, a plane with a cylinder, with a cone
//                                  through its apex, with a ring through its axis, equal cylinders whose axes meet);
//                                  the others are traced to a Chain. `same`: it is one surface within tol. `tangent`
//                                  curves: the two touch along them. nodes: where two of the curves cross. touch: single points.
#pragma once
#include "fb_face.hpp"
#include "fb_par.hpp"
#include <functional>
#include <memory>

namespace fb {

struct Bvh {
  struct N { Box b; int l = -1, r = -1, a = 0, n = 0; }; std::vector<N> t; std::vector<int> id; const std::vector<Box>* bx = nullptr;
  void build(const std::vector<Box>& b) { bx = &b; t.clear(); id.resize(b.size()); for (size_t i = 0; i < b.size(); ++i) id[i] = (int)i; if (b.empty()) return; t.reserve(2 * b.size()); make(0, (int)b.size()); }
  int make(int a, int e) { const int me = (int)t.size(); t.emplace_back(); Box b, c; for (int i = a; i < e; ++i) { const Box& x = (*bx)[(size_t)id[(size_t)i]]; b.add(x.lo); b.add(x.hi); c.add((x.lo + x.hi) * 0.5); } t[(size_t)me].b = b; t[(size_t)me].a = a; t[(size_t)me].n = e - a;
    if (e - a > 4) { const P3 d = c.hi - c.lo; const int k = d.x >= d.y && d.x >= d.z ? 0 : d.y >= d.z ? 1 : 2; auto key = [&](int i) { const Box& x = (*bx)[(size_t)i]; return k == 0 ? x.lo.x + x.hi.x : k == 1 ? x.lo.y + x.hi.y : x.lo.z + x.hi.z; }; const int m = (a + e) / 2; std::nth_element(id.begin() + a, id.begin() + m, id.begin() + e, [&](int i, int j) { return key(i) < key(j); });
      const int l = make(a, m), r = make(m, e); t[(size_t)me].l = l; t[(size_t)me].r = r; } return me; }
  template <class F> void query(const Box& q, F f) const { if (t.empty()) return; int st[96], n = 0; st[n++] = 0; while (n) { const N& x = t[(size_t)st[--n]]; if (!x.b.meets(q)) continue; if (x.l < 0) { for (int i = x.a; i < x.a + x.n; ++i) if ((*bx)[(size_t)id[(size_t)i]].meets(q)) f(id[(size_t)i]); } else { st[n++] = x.l; st[n++] = x.r; } } } };

struct SurfMesh { std::vector<double> gu, gv; std::vector<P3> p; std::vector<Box> cell; Bvh tree; double big = 0;  // big: the largest cell
  std::vector<P3> cn; std::vector<double> cw;  // a normal of each cell and about how far (radians) the normals in it turn away from it
  // the normals of the surface itself at the corners and in the middle: a quarter of a pipe has its four corners in one plane
  par::Once turned; void normals(const Surf& s) { turned([&] { normalsAnew(s); }); }
  void normalsAnew(const Surf& s) { const int n = nv(); std::vector<P3> g(p.size()); std::vector<char> bad(p.size(), 0); auto at_ = [&](double u, double v, P3& o) { P3 d[5]; s.eval(u, v, d); o = cross(d[0], d[1]); const double l = norm(o); if (!(l > 1e-9 * (dot(d[0], d[0]) + dot(d[1], d[1])))) return false; o = o * (1 / l); return true; };
    for (size_t i = 0; i < gu.size(); ++i) for (size_t j = 0; j < gv.size(); ++j) { const size_t k = i * gv.size() + j; if (!at_(gu[i], gv[j], g[k])) bad[k] = 1; }
    for (int k = 0; k < (int)cell.size(); ++k) { const int i = k / n, j = k % n; P3 m; double w = 0; if (!at_(0.5 * (gu[(size_t)i] + gu[(size_t)i + 1]), 0.5 * (gv[(size_t)j] + gv[(size_t)j + 1]), m)) { m = cross(at(i + 1, j + 1) - at(i, j), at(i, j + 1) - at(i + 1, j)); const double l = norm(m); m = l > 0 ? m * (1 / l) : P3{0, 0, 1}; w = PI; }
      for (int q = 0; q < 4 && w < PI; ++q) { const size_t c = (size_t)(i + (q & 1)) * gv.size() + (size_t)(j + (q >> 1)); if (bad[c]) w = PI; else w = std::max(w, std::acos(std::min(1.0, std::max(-1.0, dot(m, g[c]))))); } cn.push_back(m); cw.push_back(1.3 * w + 0.08); } }
  int nu() const { return (int)gu.size() - 1; } int nv() const { return (int)gv.size() - 1; } const P3& at(int i, int j) const { return p[(size_t)i * gv.size() + (size_t)j]; }
  static std::vector<double> axis(const Knots& k, double lo, double hi, int m) { std::vector<double> g{lo}; for (int i = k.deg; i < k.count(); ++i) { const double a = std::max(lo, k.t[(size_t)i]), b = std::min(hi, k.t[(size_t)i + 1]); if (b - a > 1e-9 * (hi - lo)) for (int j = 1; j <= m; ++j) g.push_back(a + (b - a) * j / m); } if (g.size() < 2) g.push_back(hi); g.back() = hi; return g; }
  void build(const Surf& s, const UV& lo, const UV& hi) {
    int mu = s.ku.deg <= 1 ? 1 : 2, mv = s.kv.deg <= 1 ? 1 : 2;
    for (int round = 0; round < 5; ++round) { gu = axis(s.ku, lo.u, hi.u, mu); gv = axis(s.kv, lo.v, hi.v, mv); p.clear(); cell.clear(); for (double u : gu) for (double v : gv) p.push_back(s.evalB(u, v, nullptr)); double wu = 0, wv = 0; big = 0;
      for (int i = 0; i < nu(); ++i) for (int j = 0; j < nv(); ++j) { const P3 &a = at(i, j), &b = at(i + 1, j), &c = at(i, j + 1), &d = at(i + 1, j + 1); const double u0 = gu[(size_t)i], u1 = gu[(size_t)i + 1], v0 = gv[(size_t)j], v1 = gv[(size_t)j + 1];
          const P3 m = s.evalB(0.5 * (u0 + u1), 0.5 * (v0 + v1), nullptr), e0 = s.evalB(0.5 * (u0 + u1), v0, nullptr), f0 = s.evalB(u0, 0.5 * (v0 + v1), nullptr); Box x; x.add(a); x.add(b); x.add(c); x.add(d); x.add(m); x.add(e0); x.add(f0);
          const double du = std::max(dist(e0, (a + b) * 0.5), norm(m - (f0 + (b + d) * 0.5) * 0.5) * 0.5), dv = std::max(dist(f0, (a + c) * 0.5), norm(m - (e0 + (c + d) * 0.5) * 0.5) * 0.5), dm = dist(m, (a + b + c + d) * 0.25), dg = std::max(dist(a, d), dist(b, c)) + 1e-300; wu = std::max(wu, du / dg); wv = std::max(wv, dv / dg);
 big = std::max(big, dg); x.grow(0.7 * std::max(dm, du + dv) + 1e-12 * dg); cell.push_back(x); }
      const bool fu = wu > 0.05, fv = wv > 0.05; if ((!fu && !fv) || cell.size() > 6000) break; if (fu) mu *= 2; if (fv) mv *= 2; }
    tree.build(cell); src = &s; }
  // Where no point of the whole surface (not only the part of the face) can be nearer to p than r: the surface lies in the box of
  // the control points of each of its spans written as a Bezier patch (no weight below 0), and of the halves of those again (de
  // Casteljau), as far as it takes. curveSurf: a nearest() whose answer would be farther than r anyway need not be looked for
  const Surf* src = nullptr; mutable par::Once hulled; mutable std::vector<std::vector<double>> bez; mutable std::vector<Box> hull; mutable Bvh hullTree; mutable double hullSlack = 0;
  bool farther(const P3& p, double r) const { hulled([&] { hullsOf(); }); if (hull.empty()) return false; Box q; q.add(p); q.grow(r + hullSlack); bool all = true;
    hullTree.query(q, [&](int k) { if (all && !away(bez[(size_t)k], src->ku.deg, src->kv.deg, p, r, 0)) all = false; }); return all; }
  // one direction of a span as a Bezier curve: p + 1 points (4 numbers each, the weight last) of the knots K[0 .. 2p + 1] round [K[p], K[p + 1]]
  static void bezierOf(int p, std::vector<double> K, std::vector<std::array<double, 4>>& P) {
    const double ends[2] = {K[(size_t)p], K[(size_t)p + 1]}; for (int side = 0; side < 2; ++side) { const double x = ends[side]; for (;;) { int m = 0; for (double k : K) m += k == x; if (m >= p) break; size_t s = 0; while (s + 1 < K.size() && K[s + 1] <= x) ++s;  // (x in [K[s], K[s + 1]))
        std::vector<std::array<double, 4>> Q(P.size() + 1); const size_t first = s >= (size_t)p ? s - (size_t)p : 0;  // (P[i] goes with the knots K[i .. i + p + 1])
        for (size_t i = 0; i < Q.size(); ++i) { if (i <= first) { Q[i] = P[i]; continue; } if (i > s || K[i] >= x) { Q[i] = P[i - 1]; continue; } const double a = (x - K[i]) / (K[i + (size_t)p] - K[i]); for (int c = 0; c < 4; ++c) Q[i][(size_t)c] = (1 - a) * P[i - 1][(size_t)c] + a * P[i][(size_t)c]; }
        K.insert(K.begin() + (long long)s + 1, x); P = Q; } }
    size_t m = 0; while (m + 1 < K.size() && !(K[m] == K[(size_t)p] && K[m + 1] > K[m])) ++m; P = std::vector<std::array<double, 4>>(P.begin() + (long long)(m - (size_t)p), P.begin() + (long long)m + 1); }
  void hullsOf() const { const Surf& s = *src; if (s.kind != Surf::BSpline) return; for (double w : s.w) if (!(w > 0)) return; const Knots &a = s.ku, &b = s.kv; const int nc = b.count(), pu = a.deg, pv = b.deg; double big = 0;
    for (int i = pu; i < a.count(); ++i) { if (!(a.t[(size_t)i + 1] > a.t[(size_t)i])) continue; for (int j = pv; j < nc; ++j) { if (!(b.t[(size_t)j + 1] > b.t[(size_t)j])) continue;
        std::vector<std::vector<std::array<double, 4>>> col((size_t)pv + 1);  // along u first, a column of the span at a time
        for (int l = 0; l <= pv; ++l) { std::vector<std::array<double, 4>> P; for (int k = i - pu; k <= i; ++k) { const size_t id = (size_t)(k * nc + j - pv + l); const double w = s.w.empty() ? 1 : s.w[id]; const P3& c = s.cp[id]; P.push_back({c.x * w, c.y * w, c.z * w, w}); } bezierOf(pu, std::vector<double>(a.t.begin() + (i - pu), a.t.begin() + (i + pu + 2)), P); col[(size_t)l] = P; }
        std::vector<double> net((size_t)((pu + 1) * (pv + 1) * 4)); for (int k = 0; k <= pu; ++k) { std::vector<std::array<double, 4>> P; for (int l = 0; l <= pv; ++l) P.push_back(col[(size_t)l][(size_t)k]); bezierOf(pv, std::vector<double>(b.t.begin() + (j - pv), b.t.begin() + (j + pv + 2)), P); for (int l = 0; l <= pv; ++l) for (int c = 0; c < 4; ++c) net[(size_t)((k * (pv + 1) + l) * 4 + c)] = P[(size_t)l][(size_t)c]; }
        Box x; if (!boxOf(net, pu, pv, x)) { bez.clear(); hull.clear(); return; } big = std::max({big, std::fabs(x.lo.x), std::fabs(x.lo.y), std::fabs(x.lo.z), std::fabs(x.hi.x), std::fabs(x.hi.y), std::fabs(x.hi.z)}); bez.push_back(net); hull.push_back(x); } }
    hullSlack = 1e-10 * big; hullTree.build(hull); }
  static bool boxOf(const std::vector<double>& n, int pu, int pv, Box& x) { for (int k = 0; k < (pu + 1) * (pv + 1); ++k) { const double w = n[(size_t)k * 4 + 3]; if (!(w > 0)) return false; x.add({n[(size_t)k * 4] / w, n[(size_t)k * 4 + 1] / w, n[(size_t)k * 4 + 2] / w}); } return true; }
  // the patch of the net is farther from p than r: its box is, or both halves (across the longer side) are, to some depth
  bool away(const std::vector<double>& n, int pu, int pv, const P3& p, double r, int depth) const {
    Box x; if (!boxOf(n, pu, pv, x)) return false; const double dx = std::max({x.lo.x - p.x, p.x - x.hi.x, 0.0}), dy = std::max({x.lo.y - p.y, p.y - x.hi.y, 0.0}), dz = std::max({x.lo.z - p.z, p.z - x.hi.z, 0.0}), e = r + hullSlack;
    if (dx * dx + dy * dy + dz * dz > e * e) return true; if (depth >= 12 || x.size() <= 0.5 * r) return false;
    // halve across u or v, whichever the net is longer along
    double lu = 0, lv = 0; auto at = [&](int k, int l) { const double* q = &n[(size_t)((k * (pv + 1) + l) * 4)]; return P3{q[0] / q[3], q[1] / q[3], q[2] / q[3]}; }; for (int k = 0; k <= pu; ++k) for (int l = 0; l <= pv; ++l) { if (k < pu) lu = std::max(lu, dist(at(k, l), at(k + 1, l))); if (l < pv) lv = std::max(lv, dist(at(k, l), at(k, l + 1))); }
    const bool alongU = lu * pu >= lv * pv; std::vector<double> A(n), B(n); const int m = alongU ? pu : pv, o = alongU ? pv : pu;
    for (int c = 0; c <= o; ++c) { double w[26][4]; auto id = [&](int k) { return (size_t)((alongU ? k * (pv + 1) + c : c * (pv + 1) + k) * 4); }; for (int k = 0; k <= m; ++k) for (int q = 0; q < 4; ++q) w[k][q] = n[id(k) + (size_t)q];
      for (int q = 0; q < 4; ++q) { A[id(0) + (size_t)q] = w[0][q]; B[id(m) + (size_t)q] = w[m][q]; }
      for (int lev = 1; lev <= m; ++lev) { for (int k = 0; k <= m - lev; ++k) for (int q = 0; q < 4; ++q) w[k][q] = 0.5 * (w[k][q] + w[k + 1][q]); for (int q = 0; q < 4; ++q) { A[id(lev) + (size_t)q] = w[0][q]; B[id(m - lev) + (size_t)q] = w[m - lev][q]; } } }
    return away(A, pu, pv, p, r, depth + 1) && away(B, pu, pv, p, r, depth + 1); } };

// the surface of a face with the part of it that counts
struct Patch { const Surf* s = nullptr; Box box; UV lo, hi; bool wrapU = false, wrapV = false; mutable std::unique_ptr<SurfMesh> m; mutable par::Once made;  // wrapU: the full period
  const SurfMesh& mesh() const { made([&] { m.reset(new SurfMesh()); UV a = lo, b = hi; const double eu = 0.02 * (b.u - a.u), ev = 0.02 * (b.v - a.v); if (s->closedU ? wrapU : true) { a.u = std::max(s->ku.lo(), a.u - eu); b.u = std::min(s->ku.hi(), b.u + eu); if (s->closedU) { a.u = s->ku.lo(); b.u = s->ku.hi(); } } else { a.u -= eu; b.u += eu; }
      if (s->closedV ? wrapV : true) { a.v = std::max(s->kv.lo(), a.v - ev); b.v = std::min(s->kv.hi(), b.v + ev); if (s->closedV) { a.v = s->kv.lo(); b.v = s->kv.hi(); } } else { a.v -= ev; b.v += ev; }
      if ((s->closedU && (a.u < s->ku.lo() || b.u > s->ku.hi())) || (s->closedV && (a.v < s->kv.lo() || b.v > s->kv.hi()))) { if (s->closedU) { a.u = s->ku.lo(); b.u = s->ku.hi(); } if (s->closedV) { a.v = s->kv.lo(); b.v = s->kv.hi(); } }
      m->build(*s, a, b); }); return *m; }
  bool holds(const UV& q0, double slack) const { UV q = q0; const double du = (hi.u - lo.u) * slack, dv = (hi.v - lo.v) * slack; if (s->periodicU()) q.u += s->periodU() * std::round((0.5 * (lo.u + hi.u) - q.u) / s->periodU()); if (s->periodicV()) q.v += s->periodV() * std::round((0.5 * (lo.v + hi.v) - q.v) / s->periodV());
    return (wrapU || (q.u >= lo.u - du && q.u <= hi.u + du)) && (wrapV || (q.v >= lo.v - dv && q.v <= hi.v + dv)); } };

inline void patchRange(const Domain& D, Patch& P) {  // the (u, v) box of a region
  const Surf& s = *D.s; double lo[2] = {1e300, 1e300}, hi[2] = {-1e300, -1e300}; bool wx = D.loops.empty() && D.Tx > 0, wy = D.loops.empty() && D.Ty > 0; size_t big = 0; double bw = -1;
  std::vector<std::array<double, 4>> b; for (const auto& l : D.loops) { std::array<double, 4> r{1e300, -1e300, 1e300, -1e300}; for (const UV& q : l.q) { r[0] = std::min(r[0], q.u); r[1] = std::max(r[1], q.u); r[2] = std::min(r[2], q.v); r[3] = std::max(r[3], q.v); } if (l.wx) wx = true; if (l.wy) wy = true; b.push_back(r); const double w = (r[1] - r[0]) + (r[3] - r[2]); if (w > bw) { bw = w; big = b.size() - 1; } }
  for (auto r : b) { const auto& g = b[big]; if (D.Tx > 0) { const double k = D.Tx * std::round((g[0] + g[1] - r[0] - r[1]) / 2 / D.Tx); r[0] += k; r[1] += k; } if (D.Ty > 0) { const double k = D.Ty * std::round((g[2] + g[3] - r[2] - r[3]) / 2 / D.Ty); r[2] += k; r[3] += k; } lo[0] = std::min(lo[0], r[0]); hi[0] = std::max(hi[0], r[1]); lo[1] = std::min(lo[1], r[2]); hi[1] = std::max(hi[1], r[3]); }
  if (!D.loops.empty() && D.Tx > 0 && !wx) { const std::vector<Domain::Cross> r = D.lines(0.5 * (lo[0] + hi[0]) + 0.5 * D.Tx * 0.999); if (hi[0] - lo[0] > 0.98 * D.Tx) wx = true; else if (r.empty()) { const double x = 0.5 * (lo[0] + hi[0]) + 0.4995 * D.Tx, y = 0.5 * (lo[1] + hi[1]); const UV q = D.uvOf(x, y); if (D.whereUV(q, s.eval(q.u, q.v), 0) > 0) { wx = true; if (D.Ty > 0) wy = true; } } }
  if (!D.loops.empty() && D.Ty > 0 && !wy) { if (hi[1] - lo[1] > 0.98 * D.Ty) wy = true; else { const double y = 0.5 * (lo[1] + hi[1]) + 0.4995 * D.Ty, x = 0.5 * (lo[0] + hi[0]); const UV q = D.uvOf(x, y); if (D.whereUV(q, s.eval(q.u, q.v), 0) > 0) { wx = wy = true; } } }
  if (s.kind == Surf::Sphere) { if (D.loops.empty()) { lo[1] = -PI / 2; hi[1] = PI / 2; wx = true; } else { const double x = D.loops[0].q[0].u + 0.123; if (D.topIn) { hi[1] = PI / 2; wx = true; } const UV q{x, -PI / 2 + 1e-9}; if (D.whereUV(q, s.eval(q.u, q.v), 0) > 0) { lo[1] = -PI / 2; wx = true; } } }
  if (s.kind == Surf::Cone && !D.loops.empty()) { if (s.r2 < 0 ? D.topIn : D.whereUV(UV{D.loops[0].q[0].u + 0.123, D.yLow()}, s.eval(0, D.yLow()), 0) > 0) { const double a = -s.r / std::tan(s.r2); lo[1] = std::min(lo[1], a); hi[1] = std::max(hi[1], a); wx = true; } }
  if (s.kind == Surf::BSpline && !D.loops.empty() && (D.yLow() > -1e299 || D.yHigh() < 1e299)) { if (D.topIn && D.yHigh() < 1e299) { hi[1] = D.yHigh(); wx = true; } if (D.yLow() > -1e299) { const UV q = D.uvOf(D.loops[0].q[0].u + 0.123 * D.Tx, D.yLow() + 1e-9 * (hi[1] - D.yLow())); if (D.whereUV(q, s.eval(q.u, q.v), 0) > 0) { lo[1] = D.yLow(); wx = true; } } }
  if (s.kind == Surf::BSpline && D.loops.empty()) { lo[0] = s.ku.lo(); hi[0] = s.ku.hi(); lo[1] = s.kv.lo(); hi[1] = s.kv.hi(); if (D.swap) { std::swap(lo[0], lo[1]); std::swap(hi[0], hi[1]); } }
  if (wx) { if (!(hi[0] - lo[0] >= D.Tx * 0.98 && hi[0] - lo[0] <= D.Tx)) { lo[0] = s.kind == Surf::BSpline ? (D.swap ? s.kv.lo() : s.ku.lo()) : 0; } hi[0] = lo[0] + D.Tx; }
  if (wy) { lo[1] = s.kind == Surf::BSpline ? (D.swap ? s.ku.lo() : s.kv.lo()) : 0; hi[1] = lo[1] + D.Ty; }
  if (D.swap) { std::swap(lo[0], lo[1]); std::swap(hi[0], hi[1]); std::swap(wx, wy); }
  P.lo = {lo[0], lo[1]}; P.hi = {hi[0], hi[1]}; P.wrapU = wx; P.wrapV = wy; }

// ---- a curve with a surface
struct CurveHit { double t; P3 p; bool touch; };
struct CurveHits { bool on = false; std::vector<CurveHit> h; };

inline double minRadius(const Surf& s) { return s.kind == Surf::Cylinder || s.kind == Surf::Sphere ? s.r : s.kind == Surf::Torus ? s.r2 : 1e300; }

inline bool clipLine(const P3& o, const P3& d, const Box& b, double& a, double& e) {
  const double O[3] = {o.x, o.y, o.z}, D[3] = {d.x, d.y, d.z}, L[3] = {b.lo.x, b.lo.y, b.lo.z}, H[3] = {b.hi.x, b.hi.y, b.hi.z};
  for (int k = 0; k < 3; ++k) { if (std::fabs(D[k]) < 1e-14) { if (O[k] < L[k] || O[k] > H[k]) return false; continue; } double x = (L[k] - O[k]) / D[k], y = (H[k] - O[k]) / D[k]; if (x > y) std::swap(x, y); a = std::max(a, x); e = std::min(e, y); } return a < e; }

// roots and touches of h on the samples t: h(t) is a signed distance
template <class F> void rootsOf(const std::vector<double>& t, const std::vector<double>& h, F f, double tol, const Curve& c, CurveHits& R) {
  const size_t n = t.size(); auto root = [&](double a, double b, double fa, double fb) { for (int it = 0; it < 100 && std::fabs(b - a) > 1e-15 * (std::fabs(a) + std::fabs(b)); ++it) { double m = it % 3 == 2 ? 0.5 * (a + b) : a - fa * (b - a) / (fb - fa); if (!(m > std::min(a, b) && m < std::max(a, b))) m = 0.5 * (a + b); const double fm = f(m); if (fm == 0) return m; if ((fm > 0) == (fa > 0)) { a = m; fa = fm; if (it % 3 == 0) fb *= 0.5; } else { b = m; fb = fm; if (it % 3 == 0) fa *= 0.5; } if (std::fabs(fm) < 1e-4 * tol && it > 4) return m; } return std::fabs(fa) < std::fabs(fb) ? a : b; };
  for (size_t i = 0; i + 1 < n; ++i) { if (h[i] == 0) { if (i > 0 && h[i - 1] != 0 && (h[i - 1] > 0) != (h[i + 1] > 0) && h[i + 1] != 0) R.h.push_back({t[i], c.eval(t[i]), false}); continue; } if (h[i + 1] == 0) continue; if ((h[i] > 0) != (h[i + 1] > 0)) { const double x = root(t[i], t[i + 1], h[i], h[i + 1]); R.h.push_back({x, c.eval(x), false}); } }
  // (an end that lies on the surface is off it by the rounding, on either side: nothing. Told to be a side of its own, it hid a second root right before it, 2026-12-26)
  const double none = 1e-3 * tol; const size_t had = R.h.size(); auto add = [&](double x) { const P3 p = c.eval(x); for (size_t i = 0; i < had; ++i) if (dist(R.h[i].p, p) <= tol) return; R.h.push_back({x, p, false}); };
  for (size_t i = 0; i < n && n > 1; ++i) { const size_t il = i ? i - 1 : 0, ir = std::min(i + 1, n - 1); const double s = h[i] > none || (h[i] >= -none && h[il] + h[ir] >= 0) ? 1 : -1 /* a sample right in a touch: the side of its neighbours */, a = h[il] * s, m = h[i] * s, b = h[ir] * s; if (a < -none || b < -none || !((i > 0 ? m < a : m <= a) && m <= b)) continue; /* (two samples alike either side of the touch: the first of them) */ if (m > tol + 1.1 * std::max(a - m, b - m) + (i == 0 || i + 1 == n ? std::max(a, b) : 0)) continue;
      if (i == 0 && !(f(t[0] + 1e-3 * (t[1] - t[0])) * s < m)) continue; if (i + 1 == n && !(f(t[i] - 1e-3 * (t[i] - t[i - 1])) * s < m)) continue;  // at an end: only where it still goes down from there
      double g0 = t[il], g3 = t[ir]; const double G = 0.6180339887498949; double x1 = g3 - G * (g3 - g0), x2 = g0 + G * (g3 - g0), f1 = f(x1) * s, f2 = f(x2) * s, best = m, bt = t[i], fa = a, fb = b;  // (fa, fb: at g0, g3)
      for (int it = 0; it < 40; ++it) { if (f1 < best) { best = f1; bt = x1; } if (f2 < best) { best = f2; bt = x2; } if (best < -tol) break; /* f1 and f2 alike say nothing: the lowest place may lie right between them. How far it can go down there is told by the slopes from the two ends */ if (it > 8 && best - 4 * std::max(std::fabs(f1 - f2), std::min(std::fabs(fa - f1), std::fabs(fb - f2))) > 2 * tol) break; if (f1 < f2) { g3 = x2; fb = f2; x2 = x1; f2 = f1; x1 = g3 - G * (g3 - g0); f1 = f(x1) * s; } else { g0 = x1; fa = f1; x1 = x2; f1 = f2; x2 = g0 + G * (g3 - g0); f2 = f(x2) * s; } }
      if (best < -tol) { const double u = a > 0 ? root(t[il], bt, h[il], best * s) : t[il], v = b > 0 ? root(bt, t[ir], best * s, h[ir]) : t[ir]; add(u); add(v); } else if (best <= tol) R.h.push_back({bt, c.eval(bt), true}); }
  std::sort(R.h.begin(), R.h.end(), [](const CurveHit& a, const CurveHit& b) { return a.t < b.t; }); }

inline CurveHits curveSurf(const Curve& c, double t0, double t1, const Patch& P, double tol) {
  CurveHits R; const Surf& s = *P.s; Box B = P.box; B.grow(6 * tol + 1e-3 * B.size()); double a = t0, b = t1; if (c.kind == Curve::Line && !clipLine(c.f.o, c.f.x, B, a, b)) return R;
  if (c.kind == Curve::Line && s.kind == Surf::Plane) { const double k = dot(c.f.x, s.f.z), h0 = dot(c.f.o - s.f.o, s.f.z), ha = h0 + a * k, hb = h0 + b * k; if (std::fabs(ha) <= tol && std::fabs(hb) <= tol) { R.on = true; return R; } if ((ha > 0) != (hb > 0) || ha == 0 || hb == 0) { const double t = -h0 / k; if (t >= t0 && t <= t1) R.h.push_back({t, c.eval(t), false}); } return R; }
  std::vector<double> t, h;
  if (s.kind != Surf::BSpline) {
    double step = 0.35 * std::min(minRadius(s), 0.5 * B.size());
    if (c.kind == Curve::Line) { const int n = std::min(200, std::max(s.kind == Surf::Torus ? 8 : 5, (int)std::ceil((b - a) / step))); for (int i = 0; i <= n; ++i) t.push_back(a + (b - a) * i / n); }
    else { std::vector<double> q; curveBreaks(c, a, b, q, 0.35); t.push_back(q[0]); P3 p = c.eval(q[0]); for (size_t i = 1; i < q.size(); ++i) { const P3 e = c.eval(q[i]); const int n = std::min(60, std::max(q.size() < 5 ? 3 : 1, (int)std::ceil(1.05 * dist(p, e) / step))); for (int j = 1; j <= n; ++j) t.push_back(q[i - 1] + (q[i] - q[i - 1]) * j / n); p = e; } }
    int in = 0, on = 0; for (double x : t) { const P3 p = c.eval(x); h.push_back(s.side(p)); Box q; q.add(p); if (q.meets(B)) { ++in; if (std::fabs(h.back()) <= tol) ++on; } }
    if (in >= 2 && on == in) for (size_t i = 0; i + 1 < t.size(); ++i) { if (std::fabs(h[i]) > tol || std::fabs(h[i + 1]) > tol) continue; bool all = true; for (double k : {0.5, 0.21, 0.83}) if (std::fabs(s.side(c.eval(t[i] + k * (t[i + 1] - t[i])))) > tol) all = false; if (all) { R.on = true; return R; } break; }
    rootsOf(t, h, [&](double x) { return s.side(c.eval(x)); }, tol, c, R); return R; }
  // free form: the pieces of the curve that come near cells of the mesh
  const SurfMesh& M = P.mesh(); { std::vector<double> q; curveBreaks(c, a, b, q, 0.35); t.push_back(q[0]); P3 p = c.eval(q[0]); for (size_t i = 1; i < q.size(); ++i) { const P3 e = c.eval(q[i]); const int n = std::min(100, std::max(q.size() < 5 ? 4 : 1, (int)std::ceil(dist(p, e) / (1.0 * M.big)))); for (int j = 1; j <= n; ++j) t.push_back(q[i - 1] + (q[i] - q[i - 1]) * j / n); p = e; } }
  const size_t n = t.size(); std::vector<P3> p; for (double x : t) p.push_back(c.eval(x)); int in = 0, on = 0, run = 0, best = 0; struct Cand { size_t i; int cell; }; std::vector<Cand> cd; struct Foot { size_t i; UV u; }; std::vector<Foot> foot;
  const int NV = M.nv(); auto mid = [&](int k) { const int i = k / NV, j = k % NV; return UV{0.5 * (M.gu[(size_t)i] + M.gu[(size_t)i + 1]), 0.5 * (M.gv[(size_t)j] + M.gv[(size_t)j + 1])}; };
  for (size_t i = 0; i + 1 < n; ++i) { Box q; q.add(p[i]); q.add(p[i + 1]); q.add(c.kind == Curve::Line ? p[i] : c.eval(0.5 * (t[i] + t[i + 1]))); q.grow(tol + (c.kind == Curve::Line ? 0 : 0.05 * dist(p[i], p[i + 1]))); int cnt = 0; M.tree.query(q, [&](int k) { cd.push_back({i, k}); ++cnt; });
    // farther from the surface than half the step is long: neither a root nor a touch in it
    if (cnt) { ++in; const double x = 0.5 * (t[i] + t[i + 1]); const P3 m = c.eval(x); if (M.farther(m, 0.56 * (dist(p[i], m) + dist(m, p[i + 1])) + 2 * tol)) { cd.resize(cd.size() - (size_t)cnt); run = 0; continue; }  // (what nearest() would find is farther still)
      const UV u = s.nearest(m); const double d = dist(s.evalB(u.u, u.v, nullptr), m); if (d > 0.56 * (dist(p[i], m) + dist(m, p[i + 1])) + 2 * tol) cd.resize(cd.size() - (size_t)cnt); else foot.push_back({i, u}); if (d <= tol) { ++on; best = std::max(best, ++run); } else run = 0; } else run = 0; }
  if (cd.empty()) return R; if (on == in || best >= 3) { R.on = true; if (on == in) return R; }
  auto solve = [&](double x, UV q, double& tt) { const double Lu = s.periodU(), Lv = s.periodV(); for (int it = 0; it < 20; ++it) { P3 d[5], g; const P3 C = c.eval(x, &g), S = s.evalB(q.u, q.v, d); const P3 r = S - C; if (c.kind == Curve::Chain) { const double e = 1e-4; const double x0 = std::max(t0, x - e), x1 = std::min(t1, x + e); g = (c.eval(x1) - c.eval(x0)) * (1 / (x1 - x0)); } const P3 N = cross(d[0], d[1]); const double D = dot(N, g); const double nn = norm(N) * norm(g); if (norm(r) <= 1e-13 * (1 + norm(C)) || (norm(r) < 1e-3 * tol && it > 6)) { tt = x; return dist(S, C) < 0.1 * tol; } if (std::fabs(D) < 1e-9 * nn) return false;
      const double dt = dot(N, r) / D; const P3 w = g * dt - r; const double E = dot(d[0], d[0]), F = dot(d[0], d[1]), G = dot(d[1], d[1]), K = E * G - F * F; double du = (dot(w, d[0]) * G - dot(w, d[1]) * F) / K, dv = (dot(w, d[1]) * E - dot(w, d[0]) * F) / K; const double z = std::max({std::fabs(du) / Lu / 0.2, std::fabs(dv) / Lv / 0.2, std::fabs(dt) / (t1 - t0) / 0.3, 1.0});
      x += dt / z; q.u += du / z; q.v += dv / z; x = std::min(std::max(x, t0 - 1e-6 * (t1 - t0)), t1 + 1e-6 * (t1 - t0)); if (c.kind == Curve::Chain) x = std::min(std::max(x, t0), t1); if (!s.closedU) q.u = std::min(std::max(q.u, s.ku.lo()), s.ku.hi()); if (!s.closedV) q.v = std::min(std::max(q.v, s.kv.lo()), s.kv.hi()); } return false; };
  const double eps = 1e-9 * (t1 - t0); auto add = [&](double x, bool touch) { if (x < t0 || x > t1) return; for (const CurveHit& q : R.h) if (std::fabs(q.t - x) <= eps * 100) return; R.h.push_back({x, c.eval(x), touch}); };
  size_t ft = 0; for (size_t i = 0; i + 1 < n; ++i) { while (ft < foot.size() && foot[ft].i < i) ++ft; if (ft >= foot.size()) break; if (foot[ft].i != i) continue; bool any = false, got = false; { double x; if (solve(0.5 * (t[i] + t[i + 1]), foot[ft].u, x)) { add(x, false); if (x >= t[i] && x <= t[i + 1]) got = true; } } for (const Cand& k : cd) { if (k.i != i) continue; any = true; double x; bool one = false; for (double f : {0.5, 0.05, 0.95}) { if (solve(t[i] + f * (t[i + 1] - t[i]), mid(k.cell), x)) { one = true; add(x, false); if (x >= t[i] && x <= t[i + 1]) got = true; } }
      if (!one && c.kind == Curve::Line) { UV m = mid(k.cell); const double x0 = std::min(std::max(dot(s.evalB(m.u, m.v, nullptr) - c.f.o, c.f.x) / dot(c.f.x, c.f.x), t[i]), t[i + 1]); m = s.nearest(c.eval(x0), &m); if (solve(x0, m, x)) { add(x, false); if (x >= t[i] && x <= t[i + 1]) got = true; } } }  /* (none of the three: from the point of the line nearest the cell and its foot. A face twisted round fast along the line holds the search started a third of the step away) */  // (all three: the curve may go in and out again within one step)
    if (any && !R.on) {  // the side has to change at every root and nowhere else: a change without a root is one that was missed
      const UV u0 = foot[ft].u;
      auto sd = [&](double x) { UV u = u0; return s.side(c.eval(x), &u); }; const double dl = 1e-6 * (t[i + 1] - t[i]); std::vector<double> z{t[i]}; for (const CurveHit& q : R.h) if (!q.touch && q.t > t[i] && q.t < t[i + 1]) z.push_back(q.t); z.push_back(t[i + 1]); std::sort(z.begin(), z.end());
      for (size_t k = 0; k + 1 < z.size(); ++k) { double lo = z[k] + (k ? dl : 0), hi = z[k + 1] - (k + 2 < z.size() ? dl : 0); if (!(hi > lo)) continue; const double fl = sd(lo), fh = sd(hi); if (fl == 0 || fh == 0 || (fl > 0) == (fh > 0)) continue; for (int it = 0; it < 60 && hi - lo > 1e-15 * (std::fabs(lo) + std::fabs(hi)); ++it) { const double m = 0.5 * (lo + hi); if ((sd(m) > 0) == (fl > 0)) lo = m; else hi = m; } const double x = 0.5 * (lo + hi); const P3 q = c.eval(x); UV u = u0; u = s.nearest(q, &u); if (dist(s.evalB(u.u, u.v, nullptr), q) <= 0.1 * tol) { add(x, false); got = true; } } }
    if (!any || got || R.on) continue;  // no root here: the least distance
    auto D = [&](double x, UV& u) { const P3 q = c.eval(x); u = s.nearest(q, &u); return dist(s.evalB(u.u, u.v, nullptr), q); }; UV u = foot[ft].u;
    double g0 = t[i], g3 = t[i + 1]; const double G = 0.6180339887498949; double x1 = g3 - G * (g3 - g0), x2 = g0 + G * (g3 - g0), f1 = D(x1, u), f2 = D(x2, u), fa = 1e300, fb = 1e300; for (int it = 0; it < 24; ++it) { if (it > 4 && std::min(f1, f2) > 6 * std::max(std::fabs(f1 - f2), std::min(fa - f1, fb - f2)) + 3 * tol) break; if (f1 < f2) { g3 = x2; fb = f2; x2 = x1; f2 = f1; x1 = g3 - G * (g3 - g0); f1 = D(x1, u); } else { g0 = x1; fa = f1; x1 = x2; f1 = f2; x2 = g0 + G * (g3 - g0); f2 = D(x2, u); } }
    if (std::min(f1, f2) <= tol) add(f1 < f2 ? x1 : x2, true); }
  std::sort(R.h.begin(), R.h.end(), [](const CurveHit& x, const CurveHit& y) { return x.t < y.t; }); return R; }

// ---- a surface with a surface
struct SsiCurve { Curve c; double t0 = 0, t1 = 0; bool closed = false, tangent = false; };
struct Ssi { bool same = false; std::vector<SsiCurve> c; std::vector<P3> nodes, touch; };

namespace ssi {
struct Prof { bool line = true; double r = 0, z = 0, dr = 0, dz = 1; };  // in the half plane (distance from the axis, height): a line through (r, z), or a circle round it of radius dr
inline bool profile(const Surf& s, const Frame& ax, double tol, double L, Prof& p) {
  const double sg = dot(s.f.z, ax.z) >= 0 ? 1 : -1; const P3 l = ax.local(s.f.o); const double off = std::hypot(l.x, l.y), sn = norm(cross(s.f.z, ax.z));
  if (s.kind == Surf::Sphere) { p.line = false; p.r = 0; p.z = l.z; p.dr = s.r; return off <= tol; }
  if (s.kind == Surf::Plane) { p.r = 0; p.dr = 1; p.dz = 0; p.z = dot(s.f.o - ax.o, s.f.z) * sg; return sn * L <= 0.2 * tol; }
  if (off > tol || sn * L > 0.2 * tol) return false;
  if (s.kind == Surf::Cylinder) { p.r = s.r; p.z = 0; p.dr = 0; p.dz = 1; return true; }
  if (s.kind == Surf::Cone) { p.r = s.r; p.z = l.z; p.dr = std::sin(s.r2); p.dz = std::cos(s.r2) * sg; return true; }
  if (s.kind == Surf::Torus) { p.line = false; p.r = s.r; p.z = l.z; p.dr = s.r2; return true; }
  return false; }

inline void addCircle(Ssi& R, const Frame& ax, double r, double z, bool tangent, double tol) { if (r <= tol) { if (tangent || r > -tol) R.touch.push_back(ax.at(0, 0, z)); return; } SsiCurve k; Frame f = ax; f.o = ax.at(0, 0, z); k.c.kind = Curve::Circle; k.c.f = f; k.c.r = k.c.r2 = r; k.t1 = TWO_PI; k.closed = true; k.tangent = tangent; R.c.push_back(k); }
inline void addLine(Ssi& R, const P3& o, const P3& d, const Box& box, bool tangent) { double a = -1e300, b = 1e300; if (!clipLine(o, d, box, a, b)) return; SsiCurve k; k.c.kind = Curve::Line; k.c.f.o = o; k.c.f.x = d; k.t0 = a; k.t1 = b; k.tangent = tangent; R.c.push_back(k); }

inline bool coaxial(const Surf& A, const Surf& B, const Box& box, double tol, double L, Ssi& R) {
  Frame ax; auto free = [](const Surf& s) { return s.kind == Surf::Plane || s.kind == Surf::Sphere; };
  if (!free(A)) ax = A.f; else if (!free(B)) ax = B.f; else if (A.kind == Surf::Plane && B.kind == Surf::Plane) return false;
  else if (A.kind == Surf::Sphere && B.kind == Surf::Sphere) { const P3 d = B.f.o - A.f.o; if (norm(d) <= tol && std::fabs(A.r - B.r) <= tol) { R.same = true; return true; } if (norm(d) <= tol) return true; const P3 z = unit(d), h = std::fabs(z.x) < 0.7 ? P3{1, 0, 0} : P3{0, 1, 0}; ax.o = A.f.o; ax.z = z; ax.x = unit(h - z * dot(h, z)); ax.y = cross(z, ax.x); }
  else { const Surf &S = A.kind == Surf::Sphere ? A : B, &P = A.kind == Surf::Sphere ? B : A; ax = P.f; ax.o = S.f.o; }
  Prof p, q; if (!profile(A, ax, tol, L, p) || !profile(B, ax, tol, L, q)) return false;
  if (p.line && q.line) { const double c = p.dr * q.dz - p.dz * q.dr; const double d = (q.r - p.r) * p.dz - (q.z - p.z) * p.dr;  // d: of q's point from p's line
    double lo = 1e300, hi = -1e300; for (int k = 0; k < 8; ++k) { const P3 v{k & 1 ? box.hi.x : box.lo.x, k & 2 ? box.hi.y : box.lo.y, k & 4 ? box.hi.z : box.lo.z}; const P3 l = ax.local(v); lo = std::min(lo, l.z); hi = std::max(hi, l.z); }
    if (std::fabs(c) < 0.3) { const double f = std::fabs(p.dz) > 0.5 ? 1 / p.dz : 0; double a = 1e300, b = 0; if (f != 0 && std::fabs(q.dz) > 0.5) { for (double z : {lo, hi}) { const double x = std::fabs((q.r + (z - q.z) / q.dz * q.dr) - (p.r + (z - p.z) * f * p.dr)) * std::fabs(p.dz); a = std::min(a, x); b = std::max(b, x); } if (b <= tol) { R.same = true; return true; } } else if (std::fabs(d) + std::fabs(c) * L <= tol) { R.same = true; return true; } }
    if (std::fabs(c) < 1e-12) return true; const double t = d / c * 1.0;  // the point p + s (dr, dz) on q
    (void)t; const double s = ((q.r - p.r) * q.dz - (q.z - p.z) * q.dr) / c; const double r = p.r + s * p.dr, z = p.z + s * p.dz; if (r > tol) addCircle(R, ax, r, z, false, tol); else if (r > -tol) R.touch.push_back(ax.at(0, 0, z)); return true; }
  if (p.line != q.line) { const Prof &l = p.line ? p : q, &c = p.line ? q : p; const double d = (c.r - l.r) * l.dz - (c.z - l.z) * l.dr, s = (c.r - l.r) * l.dr + (c.z - l.z) * l.dz;  // the distance of the centre, its foot
    if (std::fabs(d) > c.dr + tol) return true; if (std::fabs(std::fabs(d) - c.dr) <= tol) { const double r = l.r + s * l.dr; if (r > -tol) addCircle(R, ax, r, l.z + s * l.dz, true, tol); return true; }
    const double w = std::sqrt(c.dr * c.dr - d * d); for (double k : {s - w, s + w}) { const double r = l.r + k * l.dr; if (r > tol) addCircle(R, ax, r, l.z + k * l.dz, false, tol); else if (r > -tol) R.touch.push_back(ax.at(0, 0, l.z + k * l.dz)); } return true; }
  const double dr = q.r - p.r, dz = q.z - p.z, d = std::hypot(dr, dz); if (d <= tol && std::fabs(p.dr - q.dr) <= tol) { R.same = true; return true; } if (d <= 1e-300 || d > p.dr + q.dr + tol || d < std::fabs(p.dr - q.dr) - tol) return true;
  const double a = (d * d + p.dr * p.dr - q.dr * q.dr) / (2 * d); const double er = dr / d, ez = dz / d; if (std::fabs(d - p.dr - q.dr) <= tol || std::fabs(d - std::fabs(p.dr - q.dr)) <= tol) { const double k = a < 0 ? -p.dr : p.dr; const double r = p.r + k * er; if (r > -tol) addCircle(R, ax, r, p.z + k * ez, true, tol); return true; }
  const double w = std::sqrt(std::max(0.0, p.dr * p.dr - a * a)); for (int k = -1; k <= 1; k += 2) { const double r = p.r + a * er - k * w * ez, z = p.z + a * ez + k * w * er; if (r > tol) addCircle(R, ax, r, z, false, tol); else if (r > -tol && p.r > tol) R.touch.push_back(ax.at(0, 0, z)); if (p.r <= tol && q.r <= tol) { if (r <= tol) addCircle(R, ax, -r, z, false, tol); break; } } return true; }

inline void addEllipse(Ssi& R, const P3& o, const P3& major, double a, const P3& minor, double b) { SsiCurve k; k.c.kind = Curve::Ellipse; k.c.f.o = o; k.c.f.x = major; k.c.f.y = minor; k.c.f.z = cross(major, minor); k.c.r = a; k.c.r2 = b; k.t1 = TWO_PI; k.closed = true; R.c.push_back(k); }

// the closed formulas; false: none for this pair
inline bool closedForm(const Surf& A, const Surf& B, const Box& box, double tol, Ssi& R) {
  const double L = box.size(); const P3 mid = (box.lo + box.hi) * 0.5;
  if (A.kind == Surf::Plane && B.kind == Surf::Plane) { const P3 d = cross(A.f.z, B.f.z); const double s = norm(d); const double h = std::fabs(dot(mid - A.f.o, A.f.z) - (dot(A.f.z, B.f.z) > 0 ? 1 : -1) * dot(mid - B.f.o, B.f.z)); if (s < 0.1 && h + 0.5 * s * L <= tol) { R.same = true; return true; } if (s < 1e-13) return true;
    const double ha = dot(mid - A.f.o, A.f.z), hb = dot(mid - B.f.o, B.f.z), c = dot(A.f.z, B.f.z), D = 1 - c * c; const P3 p = mid - A.f.z * ((ha - c * hb) / D) - B.f.z * ((hb - c * ha) / D); addLine(R, p, d * (1 / s), box, false); return true; }
  if (coaxial(A, B, box, tol, L, R)) return true;
  if ((A.kind == Surf::Sphere && B.kind == Surf::Torus) || (A.kind == Surf::Torus && B.kind == Surf::Sphere)) {  // a ball as thick as the tube, on its middle line: they touch all along one circle of the tube
    const Surf &S = A.kind == Surf::Sphere ? A : B, &T = A.kind == Surf::Sphere ? B : A; const P3 l = T.f.local(S.f.o); const double h = std::hypot(l.x, l.y); if (T.r > T.r2 && std::fabs(S.r - T.r2) + std::hypot(h - T.r, l.z) <= tol) { const P3 e = (T.f.x * l.x + T.f.y * l.y) * (1 / h); SsiCurve q; q.c.kind = Curve::Circle; q.c.f.o = T.f.o + e * T.r; q.c.f.x = e; q.c.f.y = T.f.z; q.c.f.z = cross(e, T.f.z); q.c.r = q.c.r2 = 0.5 * (S.r + T.r2); q.t1 = TWO_PI; q.closed = true; q.tangent = true; R.c.push_back(q); return true; } }
  if (B.kind == Surf::Plane) { Ssi Q; const bool ok = closedForm(B, A, box, tol, Q); R = std::move(Q); return ok; }
  if (A.kind == Surf::Plane) { const P3 n = A.f.z, z = B.f.z; const double nz = dot(n, z), d = dot(B.f.o - A.f.o, n); const P3 g = n - z * nz; const double s = norm(g);
    if (B.kind == Surf::Cylinder) { if (std::fabs(nz) * L <= 0.1 * tol) { const P3 e = g * (1 / s); const double dm = dot(B.f.o + z * dot(mid - B.f.o, z) - A.f.o, n); if (std::fabs(dm) > B.r + tol) return true; const P3 o = B.f.o + z * dot(mid - B.f.o, z) - e * dm, w = cross(z, e); if (std::fabs(std::fabs(dm) - B.r) <= tol) { addLine(R, o, z, box, true); return true; } const double k = std::sqrt(B.r * B.r - dm * dm); addLine(R, o + w * k, z, box, false); addLine(R, o - w * k, z, box, false); return true; }
      const P3 o = B.f.o - z * (d / nz), mi = unit(cross(z, n)), ma = cross(n, mi); addEllipse(R, o, ma, B.r / std::fabs(nz), mi, B.r); return true; }
    if (B.kind == Surf::Cone) { const double tn = std::tan(B.r2); const P3 ap = B.f.o - z * (B.r / tn); const double h = dot(ap - A.f.o, n); if (std::fabs(h) > tol) {  // an ellipse where the plane cuts one nappe all round
          const double ca = std::cos(B.r2), sa = std::sin(std::fabs(B.r2)); if (!(std::fabs(nz) > sa * 1.02 + 1e-9) || s < 1e-9) return false;
          // in the plane of the axis and the normal: the two rulings that lie in it, cut with the plane
          const P3 e = g * (1 / s); P3 q[2]; for (int k = 0; k < 2; ++k) { const P3 r = z * ca + e * ((k ? -1 : 1) * sa); q[k] = ap - r * (h / dot(r, n)); } if (B.r + dot(q[0] - B.f.o, z) * tn < 0) return true; const P3 o = (q[0] + q[1]) * 0.5, ma = q[1] - q[0]; const double a = 0.5 * norm(ma); const P3 mi = cross(n, ma * (0.5 / a)); const P3 l = B.f.local(o); const double rr = std::fabs(l.z + B.r / tn) * std::fabs(tn), oo = std::hypot(l.x, l.y); const double b2 = rr * rr - oo * oo; if (!(b2 > 0)) return false;
          addEllipse(R, o, ma * (0.5 / a), a, mi, std::sqrt(b2)); return true; }
      // through the apex: the rulings r with r.n = 0
      const double ca = std::cos(B.r2), sa = std::sin(B.r2); if (s < 1e-12) { R.touch.push_back(ap); return true; } const P3 e = g * (1 / s), w = cross(z, e); const double c = -nz * ca / (sa * s); const double sg = B.r2 > 0 ? 1 : -1; const double lim = 1 + tol / std::max(L, tol);
      if (std::fabs(c) > lim) { R.touch.push_back(ap); return true; } const bool tg = std::fabs(c) > 1 - 0.5 * (2 * tol / std::max(L, tol)); const double cc = std::min(1.0, std::max(-1.0, c)), si = std::sqrt(std::max(0.0, 1 - cc * cc));
      for (int k = 0; k < (tg ? 1 : 2); ++k) { const P3 r = (z * ca + e * (sa * (tg ? (c > 0 ? 1 : -1) : cc)) + w * (sa * (tg ? 0 : k ? -si : si))) * sg; Box bb = box; double a0 = -1e300, b0 = 1e300; if (!clipLine(ap, r, bb, a0, b0)) continue; a0 = std::max(a0, 0.0); if (!(b0 > a0)) continue; SsiCurve q; q.c.kind = Curve::Line; q.c.f.o = ap; q.c.f.x = r; q.t0 = a0; q.t1 = b0; q.tangent = tg; R.c.push_back(q); }
      if (R.c.size() > 1) R.nodes.push_back(ap);  // (an apex that no vertex tells of)
      return true; }
    if (B.kind == Surf::Torus && std::fabs(nz) * L <= 0.1 * tol && std::fabs(d) <= tol) { const P3 e = unit(cross(n, z)); for (int k = -1; k <= 1; k += 2) { SsiCurve q; q.c.kind = Curve::Circle; q.c.f.o = B.f.o + e * (k * B.r); q.c.f.x = e; q.c.f.y = z; q.c.f.z = cross(e, z); q.c.r = q.c.r2 = B.r2; q.t1 = TWO_PI; q.closed = true; R.c.push_back(q); } return true; }
    return false; }
  if (A.kind == Surf::Cylinder && B.kind == Surf::Cylinder) { const P3 z = A.f.z; const double sn = norm(cross(z, B.f.z)); const P3 w0 = B.f.o - A.f.o;
    if (sn * L <= 0.2 * tol) { const P3 oa = A.f.o + z * dot(mid - A.f.o, z), ob = B.f.o + B.f.z * dot(mid - B.f.o, B.f.z); P3 e = ob - oa; e = e - z * dot(e, z); const double d = norm(e); if (d < 1e-300) return true; e = e * (1 / d); if (d > A.r + B.r + tol || d < std::fabs(A.r - B.r) - tol) return true; const P3 w = cross(z, e);
      if (std::fabs(d - A.r - B.r) <= tol || std::fabs(d - std::fabs(A.r - B.r)) <= tol) { const double k = d < std::max(A.r, B.r) && A.r < B.r ? -A.r : A.r; addLine(R, oa + e * k, z, box, true); return true; }
      const double a = (d * d + A.r * A.r - B.r * B.r) / (2 * d), h = std::sqrt(std::max(0.0, A.r * A.r - a * a)); addLine(R, oa + e * a + w * h, z, box, false); addLine(R, oa + e * a - w * h, z, box, false); return true; }
    if (std::fabs(A.r - B.r) <= tol && sn > 1e-3) { const P3 c = unit(cross(z, B.f.z)); if (std::fabs(dot(w0, c)) <= tol) { const double cs = dot(z, B.f.z); const double ta = (dot(w0, z) - cs * dot(w0, B.f.z)) / (sn * sn); const P3 o = A.f.o + z * ta + c * (0.5 * dot(w0, c)); const double r = 0.5 * (A.r + B.r); const P3 b1 = unit(z + B.f.z), b2 = unit(z - B.f.z);
          // the ellipse in the plane of c and b1: its half length along b1 is r / sin(angle of b1 with the axis)
          addEllipse(R, o, b1, r / norm(cross(b1, z)), c, r); addEllipse(R, o, b2, r / norm(cross(b2, z)), c, r); R.nodes.push_back(o + c * r); R.nodes.push_back(o - c * r); return true; } } }
  return false; }

// ---- tracing
struct Walk { P3 p; UV a, b; };
inline double crossing(const Surf& A, const Surf& B, const Walk& w, P3& t) { const P3 n = cross(A.normal(w.a.u, w.a.v), B.normal(w.b.u, w.b.v)); const double s = norm(n); t = s > 0 ? n * (1 / s) : n; return s; }
inline double off(const Surf& s, const P3& p, const UV& q) { return dist(s.eval(q.u, q.v), p); }

struct Traced { std::vector<Walk> w; bool closed = false; };
// from a point on both along both directions; hmax: the longest step
// nodes: points where the curve crosses itself (the surfaces touch there in a saddle): a branch ends in one. stuck: where a walk gave up
inline bool trace(const Patch& A, const Patch& B, const Box& box, const Walk& s0, double hmax, double tol, Traced& out, const std::vector<P3>* nodes = nullptr, Walk* stuck = nullptr, bool soft = false) {
  std::vector<Walk> half[2]; const double turn = 0.1; P3 T0; if (crossing(*A.s, *B.s, s0, T0) < 1e-6) return false;
  // the step c -> e follows one branch: the middle of the chord, brought onto both from c, is near the chord (a curve that turns less than turn
  // over the step is within cl * turn / 8 of it) and goes the same way. Else e may lie on another branch beside this one (a surface
  // twisted many times: the branches of its cut by a plane lie side by side, one step apart)
  auto between = [&](const Walk& c, const Walk& e, const P3& ch, double cl) { Walk m; m.a = c.a; m.b = c.b; const P3 mid = (c.p + e.p) * 0.5; m.p = Curve::onBoth(*A.s, *B.s, mid, &m.a, &m.b); P3 Tm;
    return dist(m.p, mid) <= 0.05 * cl + tol && crossing(*A.s, *B.s, m, Tm) >= 1e-6 && std::fabs(dot(Tm, ch)) >= std::cos(2 * turn) * cl; };
  for (int dir = 0; dir < 2; ++dir) { Walk c = s0; P3 T = T0 * (dir ? -1.0 : 1.0); double h = 0.3 * hmax; half[dir].push_back(c); const double sg = dir ? -1 : 1; if (stuck) *stuck = c;
    for (int n = 0; n < 20000; ++n) { if (nodes) { bool end = false; for (const P3& q : *nodes) { const P3 w = q - c.p; const double l = norm(w); if (l > 2 * hmax || dot(w, T) < std::cos(turn) * l) continue; Walk z; z.p = q; z.a = A.s->nearest(q, &c.a); z.b = B.s->nearest(q, &c.b); P3 Tm; Walk m; m.p = (c.p + q) * 0.5; m.a = c.a; m.b = c.b; m.p = Curve::onBoth(*A.s, *B.s, m.p, &m.a, &m.b); if (crossing(*A.s, *B.s, m, Tm) < 1e-7 || std::fabs(dot(Tm, T)) < std::cos(1.5 * turn) || dist(m.p, (c.p + q) * 0.5) > 0.1 * l) continue; half[dir].push_back(z); end = true; break; } if (end) break; }
      Walk e; P3 Te; bool ok = false, border = false; double lim = h; 
      for (int tr = 0; tr < 40; ++tr) { e = c; e.p = c.p + T * h; e.p = Curve::onBoth(*A.s, *B.s, e.p, &e.a, &e.b); const double o = std::max(off(*A.s, e.p, e.a), off(*B.s, e.p, e.b)); 
        if (!(o <= 0.05 * tol)) { border = true; lim = h; h *= 0.5; if (h < 1e-3 * tol) break; continue; }
        const double x = crossing(*A.s, *B.s, e, Te); Te = Te * sg; const P3 ch = e.p - c.p; const double cl = norm(ch); if (x < 1e-6) { if (h > 1e-3 * hmax) { h *= 0.5; continue; } if (soft) break; return false; }
        if (dot(T, Te) < std::cos(turn) || cl < 0.5 * h || cl > 1.5 * h || dot(ch, T) < 0.9 * cl || !between(c, e, ch, cl)) { h *= 0.5; if (h < 1e-6 * hmax) { if (soft || border) break; return false; } continue; } ok = true; break; }  // (border: begun on the rim of a face the point is held there, and the curve ends)
      if (!ok) { if (border || soft) break; return false; }
      if (n > 1) { const P3 ch = e.p - c.p; const double l2 = dot(ch, ch), f = dot(s0.p - c.p, ch) / l2; if (f > 0 && f <= 1.0000001 && dist(c.p + ch * f, s0.p) < 0.2 * std::sqrt(l2) && dot(Te, T0 * sg) > 0.5) { if (f < 0.3 && half[dir].size() > 3) half[dir].pop_back(); Walk z = s0; half[dir].push_back(z); out.w = half[dir]; out.closed = true; if (dir) std::reverse(out.w.begin(), out.w.end()); return true; } }
      half[dir].push_back(e); const double ang = std::acos(std::min(1.0, dot(T, Te))); T = Te; c = e; if (stuck) *stuck = c; Box q; q.add(e.p); if (!q.meets(box) || !A.holds(e.a, 0.03) || !B.holds(e.b, 0.03)) break; 
      if (border) { if (h < 1e-2 * tol) break; h = std::min(h, 0.5 * lim); } else h = std::min(hmax, h * std::min(2.0, 0.8 * turn / std::max(ang, 1e-3))); if (n == 19999) return false; } }
  // the steps to the rim of a face halve till they are below tol: the points of such a run but its last (or the start) are dropped. Each point is one of the parameter
  // of the chain, and a curve with many of them in a spot a few tol long is there over much of its parameter (sampled at a fraction of it, it is at the rim)
  for (auto& w : half) while (w.size() >= 2 && dist(w.back().p, w[w.size() - 2].p) < tol) w.erase(w.size() >= 3 ? w.end() - 2 : w.end() - 1);  /* (of two: the start stays, within tol of the rim) */
  std::reverse(half[1].begin(), half[1].end()); half[1].pop_back(); out.w = half[1]; out.w.insert(out.w.end(), half[0].begin(), half[0].end()); out.closed = false; return out.w.size() >= 2; }

inline SsiCurve chainOf(const Patch& A, const Patch& B, const Traced& t) { SsiCurve k; k.c.kind = Curve::Chain; k.c.sa = *A.s; k.c.sb = *B.s; for (const Walk& w : t.w) { k.c.pts.push_back(w.p); k.c.qa.push_back(w.a); k.c.qb.push_back(w.b); } if (t.closed) { k.c.pts.back() = k.c.pts.front(); k.c.qa.back() = k.c.qa.front(); k.c.qb.back() = k.c.qb.front(); } k.t1 = (double)k.c.pts.size() - 1; k.closed = t.closed; return k; }

inline bool onChains(const Ssi& R, const P3& p, double near) { for (const SsiCurve& k : R.c) { if (k.c.kind != Curve::Chain) continue; const auto& q = k.c.pts; for (size_t i = 0; i + 1 < q.size(); ++i) { const P3 d = q[i + 1] - q[i]; const double l2 = dot(d, d), f = l2 > 0 ? std::min(std::max(dot(p - q[i], d) / l2, 0.0), 1.0) : 0; const P3 c = q[i] + d * f; const double e = dist(c, p); if (e <= 0.2 * std::sqrt(l2) + near) { const size_t j = f > 0.5 ? i + 1 : i; const bool h = j < k.c.qa.size() && j < k.c.qb.size(); UV a = h ? k.c.qa[j] : UV{}, b = h ? k.c.qb[j] : UV{}; /* (the parameters of the nearer point of the chain: where the search on each surface starts) */ const P3 z = h ? Curve::onBoth(k.c.sa, k.c.sb, c, &a, &b) : Curve::onBoth(k.c.sa, k.c.sb, c); if (dist(z, p) <= 0.02 * std::sqrt(l2) + near) return true; double dd; closestOnCurve(k.c, (double)i, (double)i + 1, p, &dd); if (dd <= near) return true; } } } return false; }

// the same, to tol: near by a part of a step may be the other of two curves side by side
inline bool onOne(const Ssi& R, const P3& p, double tol) { if (!onChains(R, p, 10 * tol)) return false; for (const SsiCurve& k : R.c) { double d; if (k.c.kind == Curve::Chain && (closestOnCurve(k.c, k.t0, k.t1, p, &d), d <= tol)) return true; } return false; }

// is the curve of t one that is there already? By places at equal steps along it and how far the chains are from them: beside: a place that is on none. 1: every place within the faces is on one or beyond the end of one, 0: none is on one, -1: neither. (Of the same curve the
// places are on the chain to a small part of tol. Two curves of the same two faces may pass each other by much less than a step, where the faces all but touch in a saddle: a place that is only near is no answer)
inline int there(const Patch& A, const Patch& B, const Traced& t, double tol, const Ssi& R, Walk* beside = nullptr, int K = 24) {
  const size_t n = t.w.size(); double len = 0, at = 0, least = 1e300; for (size_t i = 0; i + 1 < n; ++i) len += dist(t.w[i].p, t.w[i + 1].p); if (!(len > 0)) return 1; int on = 0, off_ = 0; size_t i = 0;
  for (int k = 0; k < K; ++k) { const double s = len * (k + 0.5) / K; double l = dist(t.w[i].p, t.w[i + 1].p); while (i + 2 < n && at + l < s) { at += l; ++i; l = dist(t.w[i].p, t.w[i + 1].p); } const double f = l > 0 ? std::min(1.0, (s - at) / l) : 0; Walk w = t.w[f < 0.5 ? i : i + 1]; const P3 p = Curve::onBoth(*A.s, *B.s, t.w[i].p + (t.w[i + 1].p - t.w[i].p) * f, &w.a, &w.b);
    double best = 1e300; bool end = false; for (const SsiCurve& c : R.c) { if (c.c.kind != Curve::Chain) continue; double d; const double u = closestOnCurve(c.c, c.t0, c.t1, p, &d); if (d < best) { best = d; end = !c.closed && std::min(u - c.t0, c.t1 - u) < 1e-6; } }
    if (best <= tol) { ++on; least = std::min(least, best); } else if (A.holds(w.a, 1e-9) && B.holds(w.b, 1e-9) && !end) { ++off_; if (beside) { w.p = p; *beside = w; } } }
  return !on ? 0 : off_ || least > 0.1 * tol ? -1 : 1; }

// a walk begun beyond the end of a chain comes back along it: the same curve again (also one of a single step, begun outside the box)
// neither: one of the two went over to a branch beside it, by a long step. Walked again from where it is beside the chain, by shorter steps (box: as far as the walk went)
inline void addTrace(const Patch& A, const Patch& B, Traced t, double tol, Ssi& R, const Box* box = nullptr) { const size_t n = t.w.size(); bool near = false; for (int k = 1; k < 8 && !near; ++k) { const size_t i = n * (size_t)k / 8; near = i > 0 && i + 1 < n && onChains(R, t.w[i].p, 10 * tol); }
  if (n == 2) { Walk m = t.w[0]; m.p = Curve::onBoth(*A.s, *B.s, (t.w[0].p + t.w[1].p) * 0.5, &m.a, &m.b); near = onChains(R, m.p, 10 * tol); }  /* (one step: no point inside it to ask; the middle of the step, on both) */
  if (near) { Walk w = t.w[n / 2]; int h = there(A, B, t, tol, R, &w); double step = 0; for (size_t i = 0; i + 1 < n; ++i) step = std::max(step, dist(t.w[i].p, t.w[i + 1].p));
    if (h < 0 && box) { /* (where the faces cross at the angle x the place of a curve is known to tol / x: told apart by walking only if they are further from one another) */ P3 T; double gap = 1e300; for (const SsiCurve& c : R.c) { double d; if (c.c.kind == Curve::Chain) { closestOnCurve(c.c, c.t0, c.t1, w.p, &d); gap = std::min(gap, d); } } if (gap * crossing(*A.s, *B.s, w, T) < 10 * tol) box = nullptr; }
    for (int k = 0; k < 3 && h < 0 && box; ++k) { step /= 8; Traced u; if (!trace(A, B, *box, w, step, tol, u, &R.nodes)) break; t = u; h = there(A, B, t, tol, R, &w, 200); }
    if (h < 0) throw FastError("near", "two curves of the same two faces run into one"); if (h) return; } R.c.push_back(chainOf(A, B, t)); }

// near uv: the point of a where the distance to g has no slope, if it is 0 there and a saddle: two branches cross in it
inline bool saddle(const Surf& a, const Surf& g, UV uv, double reach, double tol, P3& out) {
  P3 d[5]; const P3 p0 = a.eval(uv.u, uv.v, d); const double lu = norm(d[0]), lv = norm(d[1]); if (!(lu > 0 && lv > 0)) return false; double h = 1e-2 * reach; auto F = [&](double x, double y) { return g.side(a.eval(uv.u + x / lu, uv.v + y / lv)); }; double x = 0, y = 0, D = 0;
  for (int it = 0; it < 40; ++it) { const double f = F(x, y), e = F(x + h, y), w = F(x - h, y), n = F(x, y + h), s = F(x, y - h), fx = (e - w) / (2 * h), fy = (n - s) / (2 * h), xx = (e + w - 2 * f) / (h * h), yy = (n + s - 2 * f) / (h * h), xy = (F(x + h, y + h) + F(x - h, y - h) - F(x + h, y - h) - F(x - h, y + h)) / (4 * h * h); D = xx * yy - xy * xy; if (!(D < 0)) return false; const double sx = -(fx * yy - fy * xy) / D, sy = -(fy * xx - fx * xy) / D; x += sx; y += sy; if (std::hypot(x, y) > 4 * reach) return false; if (std::hypot(sx, sy) < 1e-12 * reach) break; }
  // (past the end of a free form evalB holds the parameters at the rim, where the distance has no slope across it: no saddle)
  const double u = uv.u + x / lu, v = uv.v + y / lv; if (a.kind == Surf::BSpline && ((!a.closedU && (u < a.ku.lo() || u > a.ku.hi())) || (!a.closedV && (v < a.kv.lo() || v > a.kv.hi())))) return false;
  out = a.eval(u, v); return std::fabs(F(x, y)) <= 0.1 * tol && dist(out, p0) <= 4 * reach; }

// the curve through w; where the walk comes to a saddle the point becomes a node and the walk is done again, up to it
inline void walkOut(const Patch& A, const Patch& B, const Box& box, const Walk& w, double hm, double tol, Ssi& R) {
  for (const P3& q : R.nodes) if (dist(q, w.p) < 1e-3 * hm) return; if (onChains(R, w.p, 10 * tol)) return; const bool sw = B.s->kind == Surf::BSpline;  // the distance is asked of the one with a formula
  for (int again = 0;; ++again) { Traced t; Walk st = w; if (trace(A, B, box, w, hm, tol, t, &R.nodes, &st)) { addTrace(A, B, t, tol, R, &box); return; } P3 q; bool ok = again <= 4 && (sw ? saddle(*B.s, *A.s, st.b, 0.5 * hm, tol, q) : saddle(*A.s, *B.s, st.a, 0.5 * hm, tol, q)); for (const P3& o : R.nodes) if (ok && dist(o, q) < 1e-3 * hm) ok = false; if (!ok) {
      // a free form that lies along the other from here on: the curve as far as it goes. If it ends within both faces the cut is refused later
      if (A.s->kind == Surf::BSpline || B.s->kind == Surf::BSpline) { Traced u; if (trace(A, B, box, w, hm, tol, u, &R.nodes, nullptr, true)) addTrace(A, B, u, tol, R, &box); return; }
      throw FastError("near", "two surfaces cross at a vanishing angle"); }
    R.nodes.push_back(q);
    if (dist(q, w.p) < 1e-3 * hm) {  // begun in the node itself: the branches out of it, from a small circle round it
      const Patch &M = sw ? B : A, &G = sw ? A : B; const UV c = M.s->nearest(q, sw ? &w.b : &w.a); P3 d[5]; M.s->eval(c.u, c.v, d); const double lu = norm(d[0]), lv = norm(d[1]), rr = 0.05 * hm; if (!(lu > 0 && lv > 0)) return; auto uv = [&](double f) { return UV{c.u + rr * std::cos(f) / lu, c.v + rr * std::sin(f) / lv}; }; auto F = [&](double f) { const UV x = uv(f); return G.s->side(M.s->eval(x.u, x.v)); };
      const int n = 32; double f0 = F(0.013); for (int i = 1; i <= n; ++i) { double a = 0.013 + TWO_PI * (i - 1) / n, b = 0.013 + TWO_PI * i / n; const double f1 = F(b); if ((f0 > 0) != (f1 > 0)) { for (int it = 0; it < 50; ++it) { const double m = 0.5 * (a + b); ((F(m) > 0) == (f0 > 0) ? a : b) = m; } Walk z; const UV x = uv(0.5 * (a + b)); z.p = M.s->eval(x.u, x.v); (sw ? z.b : z.a) = x; (sw ? z.a : z.b) = G.s->nearest(z.p); z.p = Curve::onBoth(*A.s, *B.s, z.p, &z.a, &z.b); walkOut(A, B, box, z, hm, tol, R); } f0 = f1; }
      return; } } }

// from (u, v), where F has the value f, down to a least value of F, or till it is well below 0; du, dv: the steps
template <class Fn> inline void descend(Fn F, double& u, double& v, double& du, double& dv, double& f, double tol) {
      for (int it = 0; it < 60 && f > -4 * tol; ++it) { const double e = 1.0; const double fu1 = F(u + e * du, v), fu0 = F(u - e * du, v), fv1 = F(u, v + e * dv), fv0 = F(u, v - e * dv), fuv = F(u + du, v + dv); const double gu_ = 0.5 * (fu1 - fu0), gv_ = 0.5 * (fv1 - fv0), a11 = fu1 + fu0 - 2 * f, a22 = fv1 + fv0 - 2 * f, a12 = fuv - f - gu_ - gv_ - 0.5 * (a11 + a22); const double D = a11 * a22 - a12 * a12; double su = 0, sv = 0; if (a11 > 0 && D > 1e-9 * a11 * std::fabs(a22)) { su = -(gu_ * a22 - gv_ * a12) / D; sv = -(gv_ * a11 - gu_ * a12) / D; const double m = std::max({1.0, std::fabs(su), std::fabs(sv)}); su /= m; sv /= m; } else { su = gu_ > 0 ? -1 : gu_ < 0 ? 1 : 0; sv = gv_ > 0 ? -1 : gv_ < 0 ? 1 : 0; }
        const double fn = F(u + su * du, v + sv * dv); const double old = f; if (fn < f) { u += su * du; v += sv * dv; f = fn; } if (!(old - f > 1e-3 * std::fabs(old))) { du *= 0.35; dv *= 0.35; } if (std::max(du * 1, dv * 1) < 1e-9) break; if (it > 10 && f > 50 * tol && old - f < 0.02 * f) break; } }

// how far a point of a B-spline surface moves at most for one of u, and of v (from the control points; infinite where that does not say: a jump, a weight not above 0)
inline void slopes(const Surf& s, double& su, double& sv) {
  const int n = s.ku.count(), m = s.kv.count(); double w0 = 1, w1 = 1, D = 0; if (!s.w.empty()) { w0 = *std::min_element(s.w.begin(), s.w.end()); w1 = *std::max_element(s.w.begin(), s.w.end()); Box b; for (const P3& q : s.cp) b.add(q); D = b.size(); }
  su = sv = 0; if (!(w0 > 0)) { su = sv = 1e300; return; }
  auto one = [&](const Knots& k, int i, size_t a, size_t b, double& r) { const double e = norm(s.cp[b] - s.cp[a]) * w1 + (s.w.empty() ? 0 : std::fabs(s.w[b] - s.w[a]) * D), t = k.t[(size_t)(i + k.deg + 1)] - k.t[(size_t)i + 1]; if (e > 0) r = t > 0 ? std::max(r, k.deg * e / t / w0) : 1e300; };
  for (int i = 0; i < n; ++i) for (int j = 0; j < m; ++j) { const size_t a = (size_t)i * (size_t)m + (size_t)j; if (i + 1 < n) one(s.ku, i, a, a + (size_t)m, su); if (j + 1 < m) one(s.kv, j, a, a + 1, sv); } }

// the cells of the grid gu x gv that may come within far of the box (their numbers, i * nv + j, in order): halved again and again, a part whose middle is farther off than its points can be from that is left out
inline void cellsNear(const Surf& s, const std::vector<double>& gu, const std::vector<double>& gv, Box big, double far, std::vector<int>& near) {
  const int nu = (int)gu.size() - 1, nv = (int)gv.size() - 1; double su, sv; slopes(s, su, sv); near.clear(); auto beyond = [](bool closed, const Knots& k, const std::vector<double>& g) { const double e = 1e-9 * (k.hi() - k.lo()); return closed && (g.front() < k.lo() - e || g.back() > k.hi() + e); };
  if (!(su < 1e300 && sv < 1e300) || beyond(s.closedU, s.ku, gu) || beyond(s.closedV, s.kv, gv)) { for (int k = 0; k < nu * nv; ++k) near.push_back(k); return; }  // (over the seam: the two sides may be a little apart)
  big.grow(far); struct Part { int i0, i1, j0, j1; }; std::vector<Part> st{{0, nu, 0, nv}};
  while (!st.empty()) { const Part q = st.back(); st.pop_back(); const double u0 = gu[(size_t)q.i0], u1 = gu[(size_t)q.i1], v0 = gv[(size_t)q.j0], v1 = gv[(size_t)q.j1], ru = 0.5 * (u1 - u0) * su, rv = 0.5 * (v1 - v0) * sv, r = (ru + rv) * (1 + 1e-9); const P3 c = s.evalB(0.5 * (u0 + u1), 0.5 * (v0 + v1), nullptr);
    if (c.x + r < big.lo.x || c.x - r > big.hi.x || c.y + r < big.lo.y || c.y - r > big.hi.y || c.z + r < big.lo.z || c.z - r > big.hi.z) continue;
    const int a = q.i1 - q.i0, b = q.j1 - q.j0; const bool in = c.x - r >= big.lo.x && c.x + r <= big.hi.x && c.y - r >= big.lo.y && c.y + r <= big.hi.y && c.z - r >= big.lo.z && c.z + r <= big.hi.z;
    if (in || (a <= 2 && b <= 2)) { for (int i = q.i0; i < q.i1; ++i) for (int j = q.j0; j < q.j1; ++j) near.push_back(i * nv + j); continue; }
    if (b <= 1 || (a > 1 && ru >= rv)) { const int m = q.i0 + a / 2; st.push_back({q.i0, m, q.j0, q.j1}); st.push_back({m, q.i1, q.j0, q.j1}); } else { const int m = q.j0 + b / 2; st.push_back({q.i0, q.i1, q.j0, m}); st.push_back({q.i0, q.i1, m, q.j1}); } }
  std::sort(near.begin(), near.end()); }

// A: the surface that is walked over as a grid; G: a closed formula for the distance
inline void traceImplicit(const Patch& A, const Patch& G, const Box& box, double tol, Ssi& R) {
  const Surf &a = *A.s, &g = *G.s; std::vector<double> gu, gv; UV lo = A.lo, hi = A.hi; const double L = box.size(); double rm = std::min({minRadius(g), minRadius(a), 0.5 * L}); if (g.kind == Surf::Cone) { rm = std::min(rm, 0.25 * L); }
  std::vector<P3> own; const std::vector<P3>* pp = &own; bool few = false; static thread_local std::vector<P3> some; const Box *cb = nullptr; std::vector<Box> cbo; (void)cb;
  if (a.kind == Surf::BSpline) { const SurfMesh& M = A.mesh(); gu = M.gu; gv = M.gv; pp = &M.p;
    // cells longer than the other surface is round (a ruled face has one from end to end): it could go through between their corners
    // (also against a plane, where a cell is longer than the box is wide: the cut may cross the box between grid lines that are all outside it.
    // The width: the middle one of the three sides of the box, a plane's face being flat)
    { double e3[3] = {box.hi.x - box.lo.x, box.hi.y - box.lo.y, box.hi.z - box.lo.z}; std::sort(e3, e3 + 3); const double most = 0.7 * (g.kind == Surf::Plane ? e3[1] : std::min(minRadius(g), L)); double wu = 0, wv = 0; for (int i = 0; i <= M.nu(); ++i) for (int j = 0; j <= M.nv(); ++j) { if (i < M.nu()) wu = std::max(wu, dist(M.at(i, j), M.at(i + 1, j))); if (j < M.nv()) wv = std::max(wv, dist(M.at(i, j), M.at(i, j + 1))); }
      const int ku = std::min(64, (int)std::ceil(wu / most)), kv = std::min(64, (int)std::ceil(wv / most)); if ((ku > 1 || kv > 1) && (long long)M.nu() * ku * M.nv() * kv <= 40000) { auto fine = [](std::vector<double>& x, int k) { std::vector<double> y{x[0]}; for (size_t i = 1; i < x.size(); ++i) for (int j = 1; j <= k; ++j) y.push_back(j == k ? x[i] : x[i - 1] + (x[i] - x[i - 1]) * j / k); x.swap(y); }; fine(gu, ku); fine(gv, kv); few = true; if (some.size() < gu.size() * gv.size()) some.resize(gu.size() * gv.size()); pp = &some; } } }
  else { if (!A.wrapU && a.kind != Surf::Plane) { const double e = 0.02 * (hi.u - lo.u); lo.u -= e; hi.u += e; } if (!A.wrapV) { const double e = 0.02 * (hi.v - lo.v); lo.v -= e; hi.v += e; }
    if (a.kind == Surf::Sphere) { lo.v = std::max(lo.v, -PI / 2); hi.v = std::min(hi.v, PI / 2); } if (a.kind == Surf::Cone) { const double ap = -a.r / std::tan(a.r2); if (a.r2 > 0) lo.v = std::max(lo.v, ap); else hi.v = std::min(hi.v, ap); }
    if (a.kind == Surf::Cylinder || a.kind == Surf::Cone) { double x = -1e300, y = 1e300; const P3 z = a.f.z; double c0 = 1e300, c1 = -1e300; for (int k = 0; k < 8; ++k) { const P3 v{k & 1 ? box.hi.x : box.lo.x, k & 2 ? box.hi.y : box.lo.y, k & 4 ? box.hi.z : box.lo.z}; const double h = dot(v - a.f.o, z); c0 = std::min(c0, h); c1 = std::max(c1, h); } x = c0; y = c1; lo.v = std::max(lo.v, x); hi.v = std::min(hi.v, y); if (!(hi.v > lo.v)) return; }
    const double ru = a.kind == Surf::Torus ? a.r + a.r2 : a.kind == Surf::Cone ? std::max(std::fabs(a.r + lo.v * std::tan(a.r2)), std::fabs(a.r + hi.v * std::tan(a.r2))) : a.r; const double lu = (hi.u - lo.u) * ru, lv = (hi.v - lo.v) * (a.kind == Surf::Torus ? a.r2 : a.kind == Surf::Sphere ? a.r : 1);
    const int nu = std::min(96, std::max({6, (int)std::ceil((hi.u - lo.u) / 0.25), (int)std::ceil(lu / (0.4 * rm))})), nv = std::min(96, std::max({5, a.kind == Surf::Torus || a.kind == Surf::Sphere ? (int)std::ceil((hi.v - lo.v) / 0.25) : 5, (int)std::ceil(lv / (0.4 * rm))}));
    for (int i = 0; i <= nu; ++i) gu.push_back(lo.u + (hi.u - lo.u) * i / nu); for (int j = 0; j <= nv; ++j) gv.push_back(lo.v + (hi.v - lo.v) * j / nv);
    own.reserve(gu.size() * gv.size()); if (a.kind == Surf::BSpline) {} else { std::vector<double> cu, su; for (double u : gu) { cu.push_back(std::cos(u)); su.push_back(std::sin(u)); } std::vector<double> q, z; for (double v : gv) { if (a.kind == Surf::Cylinder) { q.push_back(a.r); z.push_back(v); } else if (a.kind == Surf::Cone) { q.push_back(a.r + v * std::tan(a.r2)); z.push_back(v); } else { const double R0 = a.kind == Surf::Torus ? a.r : 0, m = a.kind == Surf::Torus ? a.r2 : a.r; q.push_back(R0 + m * std::cos(v)); z.push_back(m * std::sin(v)); } }
        for (size_t i = 0; i < gu.size(); ++i) for (size_t j = 0; j < gv.size(); ++j) own.push_back(a.f.at(q[j] * cu[i], q[j] * su[i], z[j])); } }
  const std::vector<P3>& p = *pp; const int nu = (int)gu.size() - 1, nv = (int)gv.size() - 1; const size_t W = gv.size(); static thread_local std::vector<double> h; if (h.size() < p.size()) h.resize(p.size());
  // of a grid made finer only the points of the cells near the box are asked (it may be a small spot of a large face): what is found below lies within 1.5 rm of the box, or within a cell (and three tenths) of it. The others when they are wanted after all
  static thread_local std::vector<int> cells, points, asked; static thread_local int turn = 0; if (few) { double su, sv, du = 0, dv = 0; slopes(a, su, sv); for (int i = 0; i < nu; ++i) du = std::max(du, gu[(size_t)i + 1] - gu[(size_t)i]); for (int j = 0; j < nv; ++j) dv = std::max(dv, gv[(size_t)j + 1] - gv[(size_t)j]);
    cellsNear(a, gu, gv, box, std::max(1.5 * rm, 1.4 * (du * su + dv * sv)) * (1 + 1e-6) + 10 * tol + 1e-6 * L, cells); points.clear(); for (int k : cells) { const int q = k + k / nv; for (int x : {q, q + 1, q + nv + 1, q + nv + 2}) points.push_back(x); } std::sort(points.begin(), points.end()); points.erase(std::unique(points.begin(), points.end()), points.end());
    if (asked.size() < p.size() || turn == std::numeric_limits<int>::max()) { asked.assign(std::max(asked.size(), p.size()), 0); turn = 0; } ++turn; }
  else for (size_t i = 0; i < p.size(); ++i) h[i] = g.side(p[i]);
  auto want = [&](size_t k) { if (few && asked[k] != turn) { asked[k] = turn; some[k] = a.evalB(gu[k / W], gv[k % W], nullptr); h[k] = g.side(some[k]); } return k; }; const int np = few ? (int)points.size() : (nu + 1) * (nv + 1), nc = few ? (int)cells.size() : nu * nv;
  Box big = box; auto H = [&](int i, int j) { return h[want((size_t)i * W + (size_t)j)]; }; auto X = [&](int i, int j) -> const P3& { return p[want((size_t)i * W + (size_t)j)]; };
  // A sign change of the grid at the rim of a dent of one into the other that is no deeper than tol, and closed within a cell: the two touch there
  // (where no point of the grid lies in the dent, the search for the small ones below says so; a grid line through it must not make a curve of it)
  auto dent = [&](const UV& c) { const double du0 = (gu.back() - gu[0]) / nu * 0.5, dv0 = (gv.back() - gv[0]) / nv * 0.5;
    for (double s : {1.0, -1.0}) { auto F = [&](double uu, double vv) { return g.side(a.eval(uu, vv)) * s; }; double u = c.u, v = c.v, du = du0, dv = dv0, f = F(u, v); descend(F, u, v, du, dv, f, tol); if (!(std::fabs(f) <= tol)) continue;
      bool closed = true; for (int k = 0; k < 8 && closed; ++k) closed = F(u + 2 * du0 * std::cos(k * PI / 4), v + 2 * dv0 * std::sin(k * PI / 4)) > tol; if (!closed) continue;
      const P3 z = a.eval(u, v); Box qz; qz.add(z); if (qz.meets(big)) { bool dup = onChains(R, z, 10 * tol); for (const P3& o : R.touch) if (dist(o, z) < 100 * tol) dup = true; if (!dup) R.touch.push_back(z); } return true; }
    return false; };
  auto start = [&](double u, double v, double most = 1e300, bool rim = false) { Walk w; w.a = {u, v}; w.p = a.eval(u, v); w.b = g.nearest(w.p); w.p = Curve::onBoth(a, g, w.p, &w.a, &w.b); if (off(a, w.p, w.a) > 0.05 * tol || off(g, w.p, w.b) > 0.05 * tol) return; Box q; q.add(w.p); if (!q.meets(big) || !A.holds(w.a, 0.05) || !G.holds(w.b, 0.05)) return;
    double hm = 1e300; { P3 d[5]; a.eval(w.a.u, w.a.v, d); hm = std::min(0.8 * rm, 1.0 * std::max(norm(d[0]) * (gu.back() - gu[0]) / nu, norm(d[1]) * (gv.back() - gv[0]) / nv)); hm = std::min(std::max(hm, 1e-3 * L), std::max(most, 1e-6 * L)); }
    if (rim) { for (const P3& n : R.nodes) if (dist(n, w.p) < 1e-3 * hm) return; if (onChains(R, w.p, 10 * tol) || dent(w.a)) return; }  // (the first two: as walkOut does)
    walkOut(A, G, box, w, hm, tol, R); };
  // the walk may be cut short by the box of the face: every sign change must be near a chain
  for (int n = 0; n < np; ++n) { const int o = few ? points[(size_t)n] : n, i = o / (nv + 1), j = o % (nv + 1); const double x = H(i, j); for (int k = 0; k < 2; ++k) { const int i1 = i + (k == 0), j1 = j + (k == 1); if (i1 > nu || j1 > nv) continue; const double y = H(i1, j1); if ((x > 0) == (y > 0)) continue; Box q; q.add(X(i, j)); q.add(X(i1, j1)); q.grow(0.3 * dist(X(i, j), X(i1, j1))); if (!q.meets(big)) continue;
        double s0 = 0, s1 = 1, f0 = x; UV c; for (int it = 0; it < 30; ++it) { const double m = 0.5 * (s0 + s1); c = {gu[(size_t)i] + m * (gu[(size_t)i1] - gu[(size_t)i]), gv[(size_t)j] + m * (gv[(size_t)j1] - gv[(size_t)j])}; const double f = g.side(a.eval(c.u, c.v)); if (std::fabs(f) < 0.01 * tol) break; if ((f > 0) == (f0 > 0)) { s0 = m; f0 = f; } else s1 = m; } start(c.u, c.v, 1e300, true); } }
  // the small ones: an extremum of the distance with the wrong sign, or nearly 0
  auto dip = [&](double u, double v, double du, double dv, double x, double s) { double f = x * s; auto F = [&](double uu, double vv) { return g.side(a.eval(uu, vv)) * s; };
      descend(F, u, v, du, dv, f, tol);
      if (f < -tol) { // inside the small loop: go out from it to the zero
        double e = 1; for (int it = 0; it < 60; ++it) { if (F(u + e * du, v) > 0) break; e *= 1.7; } double s0 = 0, s1 = e; for (int it = 0; it < 60; ++it) { const double m = 0.5 * (s0 + s1); (F(u + m * du, v) > 0 ? s1 : s0) = m; } if (std::fabs(F(u + s0 * du, v)) < tol) start(u + s0 * du, v, dist(a.eval(u + s0 * du, v), a.eval(u, v))); }
      else if (f <= tol) { const P3 z = a.eval(u, v); Box qz; qz.add(z); if (!qz.meets(big)) return; bool dup = onChains(R, z, 10 * tol); for (const P3& o : R.touch) if (dist(o, z) < 100 * tol) dup = true; if (!dup) R.touch.push_back(z); }
  };
  for (int n = 0; n < np; ++n) { const int o = few ? points[(size_t)n] : n, i = o / (nv + 1), j = o % (nv + 1); const double x = H(i, j), s = x >= 0 ? 1 : -1; double mx = 0; bool low = true; 
      for (int di = -1; di <= 1 && low; ++di) for (int dj = -1; dj <= 1; ++dj) { if (!di && !dj) continue; int i1 = i + di, j1 = j + dj; if (i1 < 0 || i1 > nu) { if (!A.wrapU) continue; i1 = i1 < 0 ? nu - 1 : 1; } if (j1 < 0 || j1 > nv) { if (!A.wrapV) continue; j1 = j1 < 0 ? nv - 1 : 1; } const double y = H(i1, j1) * s; if (y < x * s) { low = false; break; } mx = std::max(mx, y - x * s); }
      if (!low || x * s > mx + tol) continue; Box q; q.add(X(i, j)); q.grow(1.5 * rm); if (!q.meets(big)) continue;
      dip(gu[(size_t)i], gv[(size_t)j], (gu.back() - gu[0]) / nu * 0.5, (gv.back() - gv[0]) / nv * 0.5, x, s); }
  // on a free form also those within one cell, which its corners do not show
  if (a.kind == Surf::BSpline) for (int o = 0; o < nc; ++o) { const int k = few ? cells[(size_t)o] : o, i = k / nv, j = k % nv; const double c[4] = {H(i, j), H(i + 1, j), H(i, j + 1), H(i + 1, j + 1)}, s = c[0] >= 0 ? 1 : -1; if (c[1] * s < 0 || c[2] * s < 0 || c[3] * s < 0) continue; const double low = std::min({c[0] * s, c[1] * s, c[2] * s, c[3] * s}), size = std::max(dist(X(i, j), X(i + 1, j + 1)), dist(X(i + 1, j), X(i, j + 1))); if (low > size) continue; Box q; q.add(X(i, j)); q.add(X(i + 1, j)); q.add(X(i, j + 1)); q.add(X(i + 1, j + 1)); q.grow(0.3 * size); if (!q.meets(big)) continue;
      const double du = gu[(size_t)i + 1] - gu[(size_t)i], dv = gv[(size_t)j + 1] - gv[(size_t)j]; double best = 1e300, bu = 0, bv = 0; for (double x : {0.2, 0.5, 0.8}) for (double y : {0.2, 0.5, 0.8}) { const double u = gu[(size_t)i] + x * du, v = gv[(size_t)j] + y * dv, f = g.side(a.eval(u, v)) * s; if (f < best) { best = f; bu = u; bv = v; } } if (best < low) dip(bu, bv, 0.15 * du, 0.15 * dv, best * s, s); } }

// two free-form surfaces: the pairs of cells that come near each other
inline void traceMesh(const Patch& A, const Patch& B, const Box& box, double tol, Ssi& R) {
  const SurfMesh &M = A.mesh(), &N = B.mesh(); const Surf &a = *A.s, &b = *B.s; struct Pr { int i, j; double d; Walk w; }; std::vector<Pr> pr; int near = 0, seen = 0;
  const_cast<SurfMesh&>(M).normals(a); const_cast<SurfMesh&>(N).normals(b);
  auto ctr = [](const SurfMesh& m, int k) { const int nv = m.nv(); const int i = k / nv, j = k % nv; return UV{0.5 * (m.gu[(size_t)i] + m.gu[(size_t)i + 1]), 0.5 * (m.gv[(size_t)j] + m.gv[(size_t)j + 1])}; };
  auto tri = [](const SurfMesh& m, int k, int h, P3 t[3]) { const int nv = m.nv(); const int i = k / nv, j = k % nv; if (h == 0) { t[0] = m.at(i, j); t[1] = m.at(i + 1, j); t[2] = m.at(i + 1, j + 1); } else { t[0] = m.at(i, j); t[1] = m.at(i + 1, j + 1); t[2] = m.at(i, j + 1); } };
  auto segTri = [](const P3& p, const P3& q, const P3 t[3], P3& x) { const P3 n = cross(t[1] - t[0], t[2] - t[0]); const double u = dot(p - t[0], n), v = dot(q - t[0], n); if ((u > 0) == (v > 0)) return false; x = p + (q - p) * (u / (u - v)); for (int k = 0; k < 3; ++k) if (dot(cross(t[(k + 1) % 3] - t[k], x - t[k]), n) < 0) return false; return true; };
  // the cells are flat only to a twentieth of their size: two of them cross beside the place where the surfaces do, and brought onto both from there the point may end beyond the border of a narrow face. Then along
  // the one surface, never over its border, to where the distance from the other is nothing. (Without this the curve was lost, and nobody told)
  auto slide = [&](const Surf& s, const Surf& o, UV q, UV h, double far, Walk& w, bool sa) { const P3 x0 = s.evalB(q.u, q.v, nullptr); const double pu = s.periodU(), pv = s.periodV();
    for (int it = 0; it < 20; ++it) { P3 d[5]; const P3 x = s.eval(q.u, q.v, d); if (dist(x, x0) > far) return false; h = o.nearest(x, &h); const P3 y = o.evalB(h.u, h.v, nullptr), n = o.normal(h.u, h.v); const double f = dot(x - y, n); if (dist(x, y) <= 0.02 * tol) { (sa ? w.a : w.b) = q; (sa ? w.b : w.a) = h; w.p = x; return true; }
      double gu = dot(d[0], n), gv = dot(d[1], n); for (int k = 0; k < 2; ++k) { const double lu = dot(d[0], d[0]) + 1e-300, lv = dot(d[1], d[1]) + 1e-300, g = gu * gu / lu + gv * gv / lv; if (!(g > 1e-6)) return false; const double su = -f * gu / lu / g, sv = -f * gv / lv / g;
        if (k == 0 && !s.closedU && ((q.u <= s.ku.lo() && su < 0) || (q.u >= s.ku.hi() && su > 0))) { gu = 0; continue; } if (k == 0 && !s.closedV && ((q.v <= s.kv.lo() && sv < 0) || (q.v >= s.kv.hi() && sv > 0))) { gv = 0; continue; }
        const double m = std::max({1.0, std::fabs(su) / (0.1 * pu), std::fabs(sv) / (0.1 * pv)}); q.u += su / m; q.v += sv / m; if (!s.closedU) q.u = std::min(std::max(q.u, s.ku.lo()), s.ku.hi()); if (!s.closedV) q.v = std::min(std::max(q.v, s.kv.lo()), s.kv.hi()); break; } }
    return false; };
  auto start = [&](Walk w, double most = 1e300) { const Walk w0 = w; w.p = Curve::onBoth(a, b, w.p, &w.a, &w.b); if (off(a, w.p, w.a) > 0.05 * tol || off(b, w.p, w.b) > 0.05 * tol) { const double far = std::max(M.big, N.big); if (!slide(a, b, a.nearest(w0.p), b.nearest(w0.p), far, w, true) && !slide(b, a, b.nearest(w0.p), a.nearest(w0.p), far, w, false)) return; } Box q; q.add(w.p); if (!q.meets(box)) return; if (onOne(R, w.p, tol)) return; Traced t; const double hm = std::min(most, 0.5 * std::min(M.big, N.big)); P3 T; if (crossing(a, b, w, T) < 1e-5) return; if (!trace(A, B, box, w, hm, tol, t)) throw FastError("near", "two free-form surfaces cross at a vanishing angle"); addTrace(A, B, t, tol, R, &box); };
  for (int i = 0; i < (int)M.cell.size(); ++i) { Box q = M.cell[(size_t)i]; if (!q.meets(box)) continue; q.grow(tol); N.tree.query(q, [&](int j) { ++seen; const UV ua = ctr(M, i); const P3 pa = a.evalB(ua.u, ua.v, nullptr); (void)pa; P3 x; bool hit = false; for (int h = 0; h < 2 && !hit; ++h) for (int k = 0; k < 2 && !hit; ++k) { P3 s[3], t[3]; tri(M, i, h, s); tri(N, j, k, t); for (int e = 0; e < 3 && !hit; ++e) hit = segTri(s[e], s[(e + 1) % 3], t, x) || segTri(t[e], t[(e + 1) % 3], s, x); }
        if (hit) { Walk w; w.p = x; w.a = ua; w.b = ctr(N, j); start(w); } else if (std::fabs(dot(M.cn[(size_t)i], N.cn[(size_t)j])) >= std::cos(std::min(0.5 * PI, M.cw[(size_t)i] + N.cw[(size_t)j])) && pr.size() < 4000) { Pr p; p.i = i; p.j = j; pr.push_back(p); } }); }
  // a loop shallower than the feet can tell: the point of a where its distance from b (with a sign) has no slope. A least
  // distance below 0, a largest above it: the two go through each other round that point; out from it to the crossing
  auto dip = [&](UV q) { UV h = b.nearest(a.evalB(q.u, q.v, nullptr)); const double pu = a.periodU(), pv = a.periodV(); struct G { double f, u, v; };
    auto at = [&](double u, double v) { P3 e[5]; const P3 x = a.eval(u, v, e); h = b.nearest(x, &h); const P3 n = b.normal(h.u, h.v); return G{dot(x - b.evalB(h.u, h.v, nullptr), n), dot(e[0], n), dot(e[1], n)}; };
    auto in = [&](double u, double v) { return (a.closedU || (u >= a.ku.lo() && u <= a.ku.hi())) && (a.closedV || (v >= a.kv.lo() && v <= a.kv.hi())); }; const double eu = 1e-5 * pu, ev = 1e-5 * pv; double uu = 0, vv = 0, uv = 0; G g{0, 0, 0}; bool still = false;
    for (int it = 0; it < 15 && !still; ++it) { g = at(q.u, q.v); const G x = at(q.u + eu, q.v), y = at(q.u, q.v + ev); uu = (x.u - g.u) / eu; vv = (y.v - g.v) / ev; uv = 0.5 * ((x.v - g.v) / eu + (y.u - g.u) / ev); const double D = uu * vv - uv * uv; if (!(D > 0)) return false;
      double su = -(g.u * vv - g.v * uv) / D, sv = -(g.v * uu - g.u * uv) / D; const double m = std::max({1.0, std::fabs(su) / (0.1 * pu), std::fabs(sv) / (0.1 * pv)}); su /= m; sv /= m; still = std::fabs(su) < 1e-7 * pu && std::fabs(sv) < 1e-7 * pv; q.u += su; q.v += sv; if (!in(q.u, q.v)) return false; }
    if (!still) return false; g = at(q.u, q.v); if (!(uu > 0 ? g.f < -0.2 * tol : g.f > 0.2 * tol)) return false; const bool neg = g.f < 0;
    const double du = std::sqrt(2 * std::fabs(g.f) / std::fabs(uu)); double s0 = 0, s1 = du; for (int it = 0;; ++it) { if (it > 12 || !in(q.u + s1, q.v)) return false; if ((at(q.u + s1, q.v).f < 0) != neg) break; s0 = s1; s1 *= 1.6; }
    for (int it = 0; it < 50; ++it) { const double m = 0.5 * (s0 + s1); ((at(q.u + m, q.v).f < 0) == neg ? s0 : s1) = m; } Walk w; w.a = {q.u + s1, q.v}; w.p = a.eval(w.a.u, w.a.v); w.b = b.nearest(w.p, &h); start(w, 2 * du * norm([&] { P3 e[5]; a.eval(q.u, q.v, e); return e[0]; }())); return true; };
  std::vector<P3> asked;
  // cells near each other without a crossing: the pair of points with one normal, for loops smaller than a cell and touches
  for (const Pr& p : pr) { if (++near > 400) break; UV qa = ctr(M, p.i), qb = ctr(N, p.j); P3 x = a.evalB(qa.u, qa.v, nullptr); bool ok = false; double dl = 1e300; for (int it = 0; it < 12; ++it) { qb = b.nearest(x, &qb); const P3 y = b.evalB(qb.u, qb.v, nullptr); const UV q0 = qa; qa = a.nearest(y, &qa); x = a.evalB(qa.u, qa.v, nullptr); { const double dn = dist(x, y); if (it > 1 && dn - 12 * (dl - dn) > tol) { dl = dn; break; } dl = dn; } if (std::fabs(q0.u - qa.u) < 1e-9 * a.periodU() && std::fabs(q0.v - qa.v) < 1e-9 * a.periodV()) { ok = true; break; } } const double d = dist(x, b.evalB(qb.u, qb.v, nullptr)); (void)ok;
    // the feet go to and fro towards a crossing at a small angle slowly, and not at all fast enough round a loop smaller than a cell
    // (two pipes that dip into each other a little: 00000047 with its moved copy): the crossing itself is asked, from where they are
    bool had = false; if (d > 0.05 * tol) { for (const P3& o : asked) if (dist(o, x) < 0.25 * std::min(M.big, N.big)) had = true; if (!had) asked.push_back(x); }  // (many pairs of cells end at one place: asked once)
    if (!had && d > 0.05 * tol && d <= std::max(M.big, N.big)) { Walk w; w.a = qa; w.b = qb; w.p = Curve::onBoth(a, b, (x + b.evalB(qb.u, qb.v, nullptr)) * 0.5, &w.a, &w.b); if (off(a, w.p, w.a) <= 0.05 * tol && off(b, w.p, w.b) <= 0.05 * tol && dist(w.p, x) <= 2 * std::max(M.big, N.big)) { P3 T; if (crossing(a, b, w, T) > 1e-4) { start(w); continue; } } }
    if (!ok && !had && d > 0.05 * tol && d <= std::max(M.big, N.big) && dip(qa)) continue;
    if (d <= 0.05 * tol) { Walk w; w.p = x; w.a = qa; w.b = qb; P3 T; if (crossing(a, b, w, T) > 1e-4) { start(w); continue; } }
    // the feet not quite come together, and one near here asked before: no touch, where the two plainly go through each other (a dent no deeper than tol is far flatter than that at its rim), but a curve of its own (00000122).
    // At a border of a face the point itself may not lie on both, but one a little along the curve, into the face
    else if (d <= tol) { P3 T; bool got = false; { Walk w; w.a = qa; w.b = qb; if (crossing(a, b, w, T) > 0.05) for (double h : {0.0, 1e-3, -1e-3}) { const P3 y = x + T * (h * std::min(M.big, N.big)); P3 t; w.a = qa; w.b = qb; w.p = Curve::onBoth(a, b, y, &w.a, &w.b); if (off(a, w.p, w.a) > 0.05 * tol || off(b, w.p, w.b) > 0.05 * tol || dist(w.p, y) > std::max(80 * tol, 0.5 * dist(x, y)) || crossing(a, b, w, t) < 0.05) continue; start(w); got = true; break; } } if (got) continue; }
    if (d <= tol) { bool dup = onChains(R, x, 10 * tol); for (const P3& o : R.touch) if (dist(o, x) < 100 * tol) dup = true; if (!dup) R.touch.push_back(x); } } }
// a curve that only crosses a narrow face runs between the lines of the grid; it ends on the edges, and there it is known
inline void fromSeed(const Patch& A, const Patch& B, const Box& box, double tol, const P3& p, Ssi& R) {
  if (onOne(R, p, tol)) return; const Surf &a = *A.s, &b = *B.s; Walk w; w.a = a.nearest(p); w.b = b.nearest(p); w.p = Curve::onBoth(a, b, p, &w.a, &w.b); if (off(a, w.p, w.a) > 0.05 * tol || off(b, w.p, w.b) > 0.05 * tol || dist(w.p, p) > 1e3 * tol) return; P3 T; if (crossing(a, b, w, T) < 1e-4) return;
  const double L = box.size(); double hm = 0.5 * L; for (const Patch* q : {&A, &B}) hm = std::min(hm, q->s->kind == Surf::BSpline ? 0.5 * q->mesh().big : 0.4 * minRadius(*q->s)); hm = std::max(hm, 1e-3 * L); if (a.kind == Surf::BSpline && b.kind == Surf::BSpline) { Traced t; if (!trace(A, B, box, w, hm, tol, t)) throw FastError("near", "two surfaces cross at a vanishing angle"); addTrace(A, B, t, tol, R, &box); return; }
  walkOut(A, B, box, w, hm, tol, R); }
}  // namespace ssi

inline Ssi surfSurf(const Patch& A, const Patch& B, const Box& box0, double tol, const std::vector<P3>& seeds = {}) {
  Ssi R; Box box = box0; box.grow(10 * tol + 0.01 * box.size()); const Surf &a = *A.s, &b = *B.s; const bool fa = a.kind == Surf::BSpline, fb_ = b.kind == Surf::BSpline;
  if (!fa && !fb_) { if (ssi::closedForm(a, b, box, tol, R)) return R; }
  else {  // one surface twice? the middles of the cells of the one that have a foot in the patch of the other; none (a small patch): the other way
    // (a second point beside the middle: a plane may go through the middles of all cells, across them)
    const Patch &M = fa ? A : B, &O = fa ? B : A; const SurfMesh& m = M.mesh(); const int NV = m.nv(); const size_t st = std::max<size_t>(1, m.cell.size() / 80); UV hint; bool have = false;
    // within tol of a free form at all: told by the boxes of its cells, before the foot is looked for
    auto by = [&](const Patch& P, const P3& c) { if (P.s->kind != Surf::BSpline) return true; Box q; q.add(c); q.grow(1.01 * tol); bool any = false; P.mesh().tree.query(q, [&](int) { any = true; }); return any; };
    auto foot = [&](const P3& c) { const UV u = O.s->nearest(c, O.s->kind == Surf::BSpline && have ? &hint : nullptr); const double d = dist(O.s->eval(u.u, u.v), c);  // -1: beside the patch, 0: off it, 1: on it
      if (O.s->kind == Surf::BSpline && d > tol && (u.u <= O.s->ku.lo() || u.u >= O.s->ku.hi() || u.v <= O.s->kv.lo() || u.v >= O.s->kv.hi())) return -1; if (!O.holds(u, 0)) return -1; if (d > tol) return 0; hint = u; have = true; return 1; };
    std::vector<P3> far; int on = 0; bool same = true; for (size_t i = 0; i < m.cell.size() && same; i += st) { if (!m.cell[i].meets(box)) continue; const int k = (int)i;
      for (int z = 0; z < 2 && same; ++z) { const double zu = z ? 0.31 : 0.5, zv = z ? 0.27 : 0.5; const P3 c = M.s->evalB(m.gu[(size_t)(k / NV)] + zu * (m.gu[(size_t)(k / NV) + 1] - m.gu[(size_t)(k / NV)]), m.gv[(size_t)(k % NV)] + zv * (m.gv[(size_t)(k % NV) + 1] - m.gv[(size_t)(k % NV)]), nullptr);
        if (!by(O, c)) { far.push_back(c); continue; } const int f = foot(c); if (f == 0) same = false; if (f == 1) ++on; } }
    if (same && on == 0) { UV h; bool got = false; for (double x : {0.23, 0.5, 0.81}) for (double y : {0.31, 0.5, 0.74}) { if (!same) break; const P3 c = O.s->eval(O.lo.u + x * (O.hi.u - O.lo.u), O.lo.v + y * (O.hi.v - O.lo.v)); if (!by(M, c)) { same = false; break; } const UV u = M.s->nearest(c, got ? &h : nullptr); if (dist(M.s->eval(u.u, u.v), c) <= tol) { h = u; got = true; } else same = false; } }
    for (size_t i = 0; i < far.size() && same; ++i) if (foot(far[i]) >= 0) same = false;  // (one with its foot in the patch, and off it)
    if (same) { R.same = true; return R; } }
  if (fa && fb_) { ssi::traceMesh(A, B, box, tol, R); for (const P3& p : seeds) ssi::fromSeed(A, B, box, tol, p, R); return R; }
  bool sw = fb_; if (!fa && !fb_) { auto rank = [](const Surf& s) { return s.kind == Surf::Plane ? 0 : s.kind == Surf::Torus ? 3 : s.kind == Surf::Cone ? 1 : 2; }; const int ra = rank(a), rb = rank(b); sw = rb > ra || (ra == rb && b.r < a.r); }
  ssi::traceImplicit(sw ? B : A, sw ? A : B, box, tol, R); for (const P3& p : seeds) ssi::fromSeed(A, B, box, tol, p, R); return R; }

}  // namespace fb
