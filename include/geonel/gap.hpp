// fast/fb_gap.hpp — how far things are from one another (Rhino: ClosestPt, Clash, PointDeviation, ThicknessAnalysis).
//
//   NearestPlace N(S), N(path)     prepared once for many points
//     Place N(p)                   the nearest place of all of it, the faces as they are cut: the point, how far, on which face, edge or vertex (strand of a path)
//   Gap gapBetween(A, B, most)     the least distance of two things (Thing: a solid or a sheet, a path, a point) and the two places. 0 where they touch or
//                                  cross; `inside`: one lies wholly within the other, a closed solid. most: beyond that nobody asks (d stays larger)
//   thickness(S, mesh)             for every point of the triangles: how far it is to the nearest place of the other side (of the triangles)
//
// The nearest place is looked for on every face whose box is near enough: the feet inside it (of a free form all of them, from a net of places),
// its edges, its corners. Two things: first their triangles, all pairs that can be the nearest within what triangles are off the surfaces; from each of
// those places to and fro between the two things themselves, till the distance no longer falls.
#pragma once
#include "fb_mesh.hpp"
#include "fb_pull.hpp"
#include <queue>

namespace fb {

struct Place { P3 p; double d = 1e300; int face = -1, edge = -1, vertex = -1; };
struct Thing { const Solid* s = nullptr; const Path* w = nullptr; const P3* p = nullptr; Thing(const Solid& x) : s(&x) {} Thing(const Path& x) : w(&x) {} Thing(const P3& x) : p(&x) {} };  // (what it points to has to stay)
struct Gap { double d = 1e300; P3 a, b; bool inside = false; };

namespace fgap {
inline double boxAway(const Box& b, const P3& p) { const double x = std::max({b.lo.x - p.x, p.x - b.hi.x, 0.0}), y = std::max({b.lo.y - p.y, p.y - b.hi.y, 0.0}), z = std::max({b.lo.z - p.z, p.z - b.hi.z, 0.0}); return std::sqrt(x * x + y * y + z * z); }
inline double boxAway(const Box& a, const Box& b) { const double x = std::max({a.lo.x - b.hi.x, b.lo.x - a.hi.x, 0.0}), y = std::max({a.lo.y - b.hi.y, b.lo.y - a.hi.y, 0.0}), z = std::max({a.lo.z - b.hi.z, b.lo.z - a.hi.z, 0.0}); return std::sqrt(x * x + y * y + z * z); }
}  // namespace fgap

class NearestPlace {
  const Solid* S = nullptr; const Path* W = nullptr; std::vector<Box> fb_, eb; std::vector<Domain> D; std::vector<fpull::Nearest> N; std::vector<std::vector<int>> edges; double tol = 0;
 public:
  double size = 0;
  explicit NearestPlace(const Solid& s) : S(&s) { edges.resize(s.f.size()); for (const Edge& e : s.e) eb.push_back(edgeBox(e)); Box all; for (size_t f = 0; f < s.f.size(); ++f) { fb_.push_back(faceBox(s, (int)f, &eb)); D.push_back(faceDomain(s, (int)f)); D.back().s = &s.f[f].s; N.emplace_back(s.f[f].s); all.add(fb_.back().lo); all.add(fb_.back().hi); for (const Ring& r : s.f[f].rings) for (const Half& h : r.h) edges[f].push_back(h.e); } size = all.size(); tol = s.tol > 0 ? s.tol : 1e-7 * size; }
  explicit NearestPlace(const Path& w) : W(&w) { Box all; for (const Strand& s : w) { eb.push_back(curveBox(s.c, s.t0, s.t1)); all.add(eb.back().lo); all.add(eb.back().hi); } size = all.size(); }
  explicit NearestPlace(Solid&&) = delete; explicit NearestPlace(Path&&) = delete;  // (it is not copied: it has to stay)
  NearestPlace(const NearestPlace&) = delete; NearestPlace& operator=(const NearestPlace&) = delete;

  // most: farther than that is not asked
  // (a foot beside the face, by however little, is not on it: its edges are asked for by themselves)
  Place operator()(const P3& p, double most = 1e300) const {
    Place r; r.d = most; if (W) { std::vector<std::pair<double, size_t>> o; for (size_t i = 0; i < W->size(); ++i) o.push_back({fgap::boxAway(eb[i], p), i}); std::sort(o.begin(), o.end()); for (const auto& x : o) { if (x.first >= r.d) break; const Strand& s = (*W)[x.second]; double d; const double t = fmeet::nearestOn(s.c, s.t0, s.t1, p, &d); if (d < r.d) { r.d = d; r.p = s.c.eval(t); r.edge = (int)x.second; } } if (r.edge < 0) r.d = 1e300; return r; }
    std::vector<std::pair<double, size_t>> o; for (size_t i = 0; i < fb_.size(); ++i) { const double d = fgap::boxAway(fb_[i], p); if (d < r.d) o.push_back({d, i}); } std::sort(o.begin(), o.end()); std::vector<int> seen; bool any = false;
    for (const auto& x : o) { if (x.first >= r.d) break; const int f = (int)x.second; const Surf& s = S->f[x.second].s;
      auto foot = [&](const UV& q) { const P3 y = s.eval(q.u, q.v); const double d = dist(y, p); if (d < r.d && D[x.second].whereUV(q, y, 1e-3 * tol, nullptr, true) >= 0) { r.d = d; r.p = y; r.face = f; r.edge = r.vertex = -1; any = true; } };
      if (s.kind == Surf::BSpline) N[x.second].feet(p, r.d, foot); else if (s.kind == Surf::Cone) { const P3 l = s.f.local(p); const double h = std::hypot(l.x, l.y), c = std::cos(s.r2), k = std::sin(s.r2), v = ((h - s.r) * k + l.z * c) * c, tip = -s.r / std::tan(s.r2); foot({h > 0 ? std::atan2(l.y, l.x) : 0, s.r + v * std::tan(s.r2) > 0 ? v : tip}); } else foot(s.nearest(p));
      for (int e : edges[x.second]) { if (fgap::boxAway(eb[(size_t)e], p) >= r.d || std::find(seen.begin(), seen.end(), e) != seen.end()) continue; if (seen.size() < 200) seen.push_back(e); const Edge& E = S->e[(size_t)e]; double d; const double t = fmeet::nearestOn(E.c, E.t0, E.t1, p, &d); if (d < r.d * (1 - 1e-15)) { r.d = d; r.p = E.c.eval(t); r.face = f; r.edge = e; r.vertex = -1; any = true; } } }
    if (!any) { r.d = 1e300; return r; } if (r.edge >= 0) { const Edge& E = S->e[(size_t)r.edge]; for (int v : {E.v0, E.v1}) if (dist(S->v[(size_t)v].p, r.p) <= tol) r.vertex = v; } return r; } };

namespace fgap {

struct Tri { P3 p[3]; };
inline double segSeg(const P3& a, const P3& b, const P3& c, const P3& d, P3& x, P3& y) {
  const P3 u = b - a, v = d - c, w = a - c; const double A = dot(u, u), B = dot(u, v), C = dot(v, v), D = dot(u, w), E = dot(v, w), K = A * C - B * B; double s = K > 1e-14 * A * C && A > 0 ? unit01((B * E - C * D) / K) : 0, t = C > 0 ? unit01((B * s + E) / C) : 0; if (A > 0) s = unit01((B * t - D) / A); if (C > 0) t = unit01((B * s + E) / C); x = a + u * s; y = c + v * t; return dist(x, y); }
// the nearest place of a triangle (Ericson, Real-Time Collision Detection, 5.1.5)
inline P3 onTri(const P3& p, const Tri& t) {
  const P3 &a = t.p[0], &b = t.p[1], &c = t.p[2], ab = b - a, ac = c - a, ap = p - a; const double d1 = dot(ab, ap), d2 = dot(ac, ap); if (d1 <= 0 && d2 <= 0) return a; const P3 bp = p - b; const double d3 = dot(ab, bp), d4 = dot(ac, bp); if (d3 >= 0 && d4 <= d3) return b; const double vc = d1 * d4 - d3 * d2; if (vc <= 0 && d1 >= 0 && d3 <= 0) return a + ab * (d1 - d3 > 0 ? d1 / (d1 - d3) : 0);
  const P3 cp = p - c; const double d5 = dot(ab, cp), d6 = dot(ac, cp); if (d6 >= 0 && d5 <= d6) return c; const double vb = d5 * d2 - d1 * d6; if (vb <= 0 && d2 >= 0 && d6 <= 0) return a + ac * (d2 - d6 > 0 ? d2 / (d2 - d6) : 0); const double va = d3 * d6 - d5 * d4; if (va <= 0 && d4 - d3 >= 0 && d5 - d6 >= 0) { const double z = (d4 - d3) + (d5 - d6); return b + (c - b) * (z > 0 ? (d4 - d3) / z : 0); } const double n = va + vb + vc; return n > 0 ? a + ab * (vb / n) + ac * (vc / n) : a; }
inline double triTri(const Tri& a, const Tri& b, P3& x, P3& y) {
  double best = 1e300; auto take = [&](const P3& u, const P3& v) { const double d = dist(u, v); if (d < best) { best = d; x = u; y = v; } }; for (int i = 0; i < 3; ++i) { take(a.p[i], onTri(a.p[i], b)); take(onTri(b.p[i], a), b.p[i]); } for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) { P3 u, v; segSeg(a.p[i], a.p[(i + 1) % 3], b.p[j], b.p[(j + 1) % 3], u, v); take(u, v); }
  auto pierce = [&](const Tri& s, const Tri& t) { const P3 n = cross(t.p[1] - t.p[0], t.p[2] - t.p[0]); if (!(norm(n) > 0)) return false; for (int i = 0; i < 3; ++i) { const P3 &p = s.p[i], &q = s.p[(i + 1) % 3]; const double u = dot(p - t.p[0], n), v = dot(q - t.p[0], n); if ((u > 0) == (v > 0) || u == v) continue; const P3 z = p + (q - p) * (u / (u - v)); bool in = true; for (int k = 0; k < 3; ++k) if (dot(cross(t.p[(k + 1) % 3] - t.p[k], z - t.p[k]), n) < 0) in = false; if (in) { best = 0; x = y = z; return true; } } return false; };
  if (best > 0) { if (!pierce(a, b)) pierce(b, a); } return best; }

struct Net { std::vector<Tri> t; std::vector<int> face; std::vector<Box> b; Bvh tree; double sag = 0, size = 0;  // the triangles (or the chords of a curve) with their boxes
  void done() { Box all; for (const Tri& q : t) { Box x; for (const P3& p : q.p) x.add(p); b.push_back(x); all.add(x.lo); all.add(x.hi); } size = all.size(); tree.build(b); }
  explicit Net(const Solid& S) { Box all = fmeet::boxOfAll(S); MeshOptions o; o.sag = sag = 1e-3 * all.size(); const SolidMesh M = meshSolid(S, o); for (size_t f = 0; f < M.f.size(); ++f) for (size_t i = 0; i + 2 < M.f[f].tri.size(); i += 3) { t.push_back({{M.f[f].p[(size_t)M.f[f].tri[i]], M.f[f].p[(size_t)M.f[f].tri[i + 1]], M.f[f].p[(size_t)M.f[f].tri[i + 2]]}}); face.push_back((int)f); }
    for (const auto& l : M.e) for (size_t i = 1; i < l.size(); ++i) { t.push_back({{l[i - 1], l[i], l[i]}}); face.push_back(-1); } done(); }  // (the edges too: they stand for a face whose triangles failed)
  explicit Net(const Path& w) { sag = 1e-3 * wireBox(w).size(); for (const Strand& s : w) { Samples m; sampleCurve(s.c, s.t0, s.t1, sag, m); for (size_t i = 1; i < m.p.size(); ++i) { t.push_back({{m.p[i - 1], m.p[i], m.p[i]}}); face.push_back(-1); } } done(); } };

struct Cand { double d; P3 a, b; };
// all pairs of triangles no farther apart than the nearest pair and `slack`
inline std::vector<Cand> pairs(const Net& A, const Net& B, double slack, double most) {
  std::vector<Cand> r; if (A.t.empty() || B.t.empty()) return r; struct Q { double d; int a, b; bool operator<(const Q& o) const { return d > o.d; } }; std::priority_queue<Q> q; double best = most; q.push({boxAway(A.tree.t[0].b, B.tree.t[0].b), 0, 0});
  while (!q.empty()) { const Q x = q.top(); q.pop(); if (x.d > best + slack) break; const Bvh::N &a = A.tree.t[(size_t)x.a], &b = B.tree.t[(size_t)x.b];
    if (a.l < 0 && b.l < 0) { for (int i = a.a; i < a.a + a.n; ++i) for (int j = b.a; j < b.a + b.n; ++j) { const size_t u = (size_t)A.tree.id[(size_t)i], v = (size_t)B.tree.id[(size_t)j]; if (boxAway(A.b[u], B.b[v]) > best + slack) continue; Cand c; c.d = triTri(A.t[u], B.t[v], c.a, c.b); if (c.d > best + slack) continue; best = std::min(best, c.d); r.push_back(c); } if (r.size() > 200000) { size_t w = 0; for (const Cand& c : r) if (c.d <= best + slack) r[w++] = c; r.resize(w); if (w > 150000) break; } continue; }
    const bool cutA = b.l < 0 || (a.l >= 0 && a.b.size() >= b.b.size()); for (int k = 0; k < 2; ++k) { const int u = cutA ? (k ? a.r : a.l) : x.a, v = cutA ? x.b : (k ? b.r : b.l); const double d = boxAway(A.tree.t[(size_t)u].b, B.tree.t[(size_t)v].b); if (d <= best + slack) q.push({d, u, v}); } }
  size_t w = 0; for (const Cand& c : r) if (c.d <= best + slack) r[w++] = c; r.resize(w); std::sort(r.begin(), r.end(), [](const Cand& x, const Cand& y) { return x.d < y.d; }); return r; }

// to and fro between two things from a place of the first
template <class FA, class FB> Gap swing(FA na, FB nb, P3 a, double size, double enough) {
  Gap g; Place b = nb(a), x = na(b.p); g = {x.d, x.p, b.p, false}; P3 before = g.a; int tries = 0;
  // when it creeps (two round faces that touch, or far from the origin, where a step is lost in the rounding of the coordinates): look along the
  // way it came (from where it began, or from where it last looked: a long way, which the rounding does not turn), from 1/64 to 64 times as far
  auto look = [&]() { const P3 way = g.a - before; before = g.a; if (++tries > 20 || !(norm(way) > 1e-14 * size)) return false; Gap best = g; for (double k = 1.0 / 64; k <= 64; k *= 2) { const Place u = na(g.a + way * k), v = nb(u.p), w = na(v.p); if (w.d < best.d) best = {w.d, w.p, v.p, false}; } if (!(best.d < g.d * 0.99)) return false; g = best; return true; };
  for (int it = 0; it < 200 && g.d > 1e-13 * size; ++it) { b = nb(g.a); x = na(b.p); const double was = g.d; const P3 step = x.p - g.a; if (x.d < g.d) { g.d = x.d; g.a = x.p; g.b = b.p; } if (it > 6 && g.d > enough && was - g.d < 0.002 * (g.d - enough) && !look()) break;
    // it creeps: farther along the same way, as long as that is nearer
    if (it > 2 && norm(step) > 1e-14 * size) { for (double k = 4; k < 1e7; k *= 4) { const Place u = na(g.a + step * k), v = nb(u.p), w = na(v.p); if (!(w.d < g.d * (1 - 1e-15))) break; g.d = w.d; g.a = w.p; g.b = v.p; } }
    if (was - g.d <= 1e-15 * (size + g.d) && (g.d <= 1e-13 * size || it < 3 || !look())) break; } return g; }

// the last steps by Newton's method in the parameters of both faces at once (the swing creeps where the gap is small to the bends of the faces):
// taken only when the two points are still on the two things and nearer than before
template <class FA, class FB> void polish(const Solid& SA, const Solid& SB, Gap& g, FA na, FB nb, double size) {
  const Place pa = na(g.a), pb = nb(g.b); if (pa.face < 0 || pb.face < 0 || pa.edge >= 0 || pb.edge >= 0 || pa.vertex >= 0 || pb.vertex >= 0) return; const Surf &s1 = SA.f[(size_t)pa.face].s, &s2 = SB.f[(size_t)pb.face].s;
  const UV a = s1.nearest(g.a), b = s2.nearest(g.b); double x[4] = {a.u, a.v, b.u, b.v}; auto keep = [](const Surf& s, double& u, double& v) { if (s.kind != Surf::BSpline) return; if (!s.closedU) u = std::min(std::max(u, s.ku.lo()), s.ku.hi()); if (!s.closedV) v = std::min(std::max(v, s.kv.lo()), s.kv.hi()); };
  P3 d1[5], d2[5], p1 = s1.eval(x[0], x[1], d1), p2 = s2.eval(x[2], x[3], d2); double F = dot(p1 - p2, p1 - p2), lam = 1e-9;
  for (int it = 0; it < 40 && F > 0; ++it) { const P3 r = p1 - p2, c[4] = {d1[0], d1[1], d2[0] * -1.0, d2[1] * -1.0}; double H[4][5]; for (int i = 0; i < 4; ++i) { for (int j = 0; j < 4; ++j) H[i][j] = dot(c[i], c[j]); H[i][4] = -dot(r, c[i]); }
    H[0][0] += dot(r, d1[2]); H[0][1] += dot(r, d1[3]); H[1][0] += dot(r, d1[3]); H[1][1] += dot(r, d1[4]); H[2][2] -= dot(r, d2[2]); H[2][3] -= dot(r, d2[3]); H[3][2] -= dot(r, d2[3]); H[3][3] -= dot(r, d2[4]);
    double top = 0; for (int i = 0; i < 4; ++i) top = std::max(top, std::fabs(H[i][i])); if (!(top > 0)) return; for (int i = 0; i < 4; ++i) H[i][i] += lam * (std::fabs(H[i][i]) + 1e-12 * top);
    bool ok = true; for (int k = 0; k < 4 && ok; ++k) { int m = k; for (int i = k + 1; i < 4; ++i) if (std::fabs(H[i][k]) > std::fabs(H[m][k])) m = i; if (!(std::fabs(H[m][k]) > 0)) { ok = false; break; } for (int j = 0; j < 5; ++j) std::swap(H[k][j], H[m][j]); for (int i = k + 1; i < 4; ++i) { const double f = H[i][k] / H[k][k]; for (int j = k; j < 5; ++j) H[i][j] -= f * H[k][j]; } }
    if (!ok) return; double dx[4]; for (int i = 3; i >= 0; --i) { double v = H[i][4]; for (int j = i + 1; j < 4; ++j) v -= H[i][j] * dx[j]; dx[i] = v / H[i][i]; }
    double y[4]; for (int i = 0; i < 4; ++i) y[i] = x[i] + dx[i]; keep(s1, y[0], y[1]); keep(s2, y[2], y[3]); P3 e1[5], e2[5]; const P3 q1 = s1.eval(y[0], y[1], e1), q2 = s2.eval(y[2], y[3], e2); const double G = dot(q1 - q2, q1 - q2);
    if (G < F) { for (int i = 0; i < 4; ++i) x[i] = y[i]; p1 = q1; p2 = q2; for (int i = 0; i < 5; ++i) { d1[i] = e1[i]; d2[i] = e2[i]; } const bool small = F - G <= 1e-30 * (size * size) + 1e-15 * F; F = G; lam = std::max(lam * 0.3, 1e-15); if (small) break; } else { lam *= 10; if (lam > 1e6) break; } }
  const double d = std::sqrt(F); if (!(d < g.d)) return; const double near = 1e-9 * size; if (!(na(p1).d <= near && nb(p2).d <= near)) return; g = {d, p1, p2, false}; }

// The same where an edge has part in it (or a strand of a path): there the swing creeps just as well, and the steps above, in two faces, do not see it. One to four parameters, of every pair of what
// lies by the two places: the face, the one beyond its edge, the nearest edges. A pair counts only when its two points are on the two things and nearer than before
struct Side { const Surf* s = nullptr; const Curve* c = nullptr; double t0 = 0, t1 = 0; double x[2] = {0, 0}; int n() const { return s ? 2 : 1; }
  P3 at(const double* y, P3* d, P3* dd) const {  // dd: uu, uv, vv
    if (s) { P3 q[5]; const P3 p = s->eval(y[0], y[1], q); d[0] = q[0]; d[1] = q[1]; dd[0] = q[2]; dd[1] = q[3]; dd[2] = q[4]; return p; }
    const P3 p = c->eval(y[0], &d[0]); if (c->kind == Curve::Line) dd[0] = {}; else if (c->kind == Curve::Circle || c->kind == Curve::Ellipse) dd[0] = c->f.o - p;
    else { const double h = 1e-4 * std::min(t1 - t0, c->kind == Curve::Chain ? 1.0 : t1 - t0), m = std::min(std::max(y[0], t0 + h), t1 - h); const P3 a = c->eval(m - h), b = c->eval(m + h), o = m == y[0] ? p : c->eval(m); dd[0] = (a + b - o * 2) * (1 / (h * h)); if (c->kind == Curve::Chain) d[0] = (b - a) * (0.5 / h) + dd[0] * (y[0] - m); }  // (a chain tells its chord, not how it runs)
    return p; }
  void keep(double* y) const { if (c) { y[0] = std::min(std::max(y[0], t0), t1); return; } if (s->kind != Surf::BSpline) return; if (!s->closedU) y[0] = std::min(std::max(y[0], s->ku.lo()), s->ku.hi()); if (!s->closedV) y[1] = std::min(std::max(y[1], s->kv.lo()), s->kv.hi()); } };
inline std::vector<Side> sidesAt(const Thing& T, const Place& at, double reach) {
  std::vector<Side> r; const P3& p = at.p; auto edge = [&](const Curve& c, double t0, double t1) { Side z; z.c = &c; z.t0 = t0; z.t1 = t1; double d; z.x[0] = fmeet::nearestOn(c, t0, t1, p, &d); return std::make_pair(d, z); }; if (T.w) { if (at.edge >= 0) { const Strand& s = (*T.w)[(size_t)at.edge]; r.push_back(edge(s.c, s.t0, s.t1).second); } return r; } if (!T.s || at.face < 0) return r;
  const Solid& S = *T.s; std::vector<int> f{at.face}; if (at.edge >= 0) for (size_t i = 0; i < S.f.size(); ++i) if ((int)i != at.face) for (const Ring& q : S.f[i].rings) for (const Half& h : q.h) if (h.e == at.edge && f.back() != (int)i) f.push_back((int)i);
  for (int i : f) { Side z; z.s = &S.f[(size_t)i].s; const UV q = z.s->nearest(p); z.x[0] = q.u; z.x[1] = q.v; r.push_back(z); }
  std::vector<std::pair<double, Side>> e; std::vector<int> had; for (int i : f) for (const Ring& q : S.f[(size_t)i].rings) for (const Half& h : q.h) { if (std::find(had.begin(), had.end(), h.e) != had.end()) continue; had.push_back(h.e); const Edge& E = S.e[(size_t)h.e]; if (boxAway(edgeBox(E), p) > reach) continue; auto z = edge(E.c, E.t0, E.t1); if (z.first <= reach) e.push_back(z); }
  std::sort(e.begin(), e.end(), [](const auto& a, const auto& b) { return a.first < b.first; }); for (size_t i = 0; i < e.size() && i < 3; ++i) r.push_back(e[i].second); return r; }
template <class FA, class FB> void polishEdges(const Thing& TA, const Thing& TB, Gap& g, FA na, FB nb, double size) {
  const std::vector<Side> A = sidesAt(TA, na(g.a), 0.02 * size), B = sidesAt(TB, nb(g.b), 0.02 * size); const double near = 1e-9 * size;
  for (const Side& a : A) for (const Side& b : B) { if (a.s && b.s) continue; const int m = a.n(), n = m + b.n(); double x[4] = {a.x[0], a.x[1], 0, 0}; for (int i = m; i < n; ++i) x[i] = b.x[i - m]; P3 d[4], dd[6]; P3 p = a.at(x, d, dd), q = b.at(x + m, d + m, dd + 3); double F = dot(p - q, p - q), lam = 1e-9; const double begun = std::sqrt(F); if (begun > g.d + 0.05 * size) continue;
    for (int it = 0; it < 40 && F > 0; ++it) { const P3 r = p - q; double H[4][5]; P3 c[4]; for (int i = 0; i < n; ++i) c[i] = i < m ? d[i] : d[i] * -1.0; for (int i = 0; i < n; ++i) { for (int j = 0; j < n; ++j) H[i][j] = dot(c[i], c[j]); H[i][n] = -dot(r, c[i]); }
      for (int i = 0; i < m; ++i) for (int j = 0; j < m; ++j) H[i][j] += dot(r, dd[i + j]); for (int i = m; i < n; ++i) for (int j = m; j < n; ++j) H[i][j] -= dot(r, dd[3 + i + j - 2 * m]);
      double top = 0; for (int i = 0; i < n; ++i) top = std::max(top, std::fabs(H[i][i])); if (!(top > 0)) break; for (int i = 0; i < n; ++i) H[i][i] += lam * (std::fabs(H[i][i]) + 1e-12 * top);
      bool ok = true; for (int k = 0; k < n && ok; ++k) { int w = k; for (int i = k + 1; i < n; ++i) if (std::fabs(H[i][k]) > std::fabs(H[w][k])) w = i; if (!(std::fabs(H[w][k]) > 0)) { ok = false; break; } for (int j = 0; j <= n; ++j) std::swap(H[k][j], H[w][j]); for (int i = k + 1; i < n; ++i) { const double f = H[i][k] / H[k][k]; for (int j = k; j <= n; ++j) H[i][j] -= f * H[k][j]; } }
      if (!ok) break; double y[4] = {0, 0, 0, 0}, dx[4]; for (int i = n - 1; i >= 0; --i) { double v = H[i][n]; for (int j = i + 1; j < n; ++j) v -= H[i][j] * dx[j]; dx[i] = v / H[i][i]; } for (int i = 0; i < n; ++i) y[i] = x[i] + dx[i]; a.keep(y); b.keep(y + m); P3 e[4], ee[6]; const P3 p1 = a.at(y, e, ee), q1 = b.at(y + m, e + m, ee + 3); const double G = dot(p1 - q1, p1 - q1);
      if (G < F) { std::copy(y, y + n, x); std::copy(e, e + 4, d); std::copy(ee, ee + 6, dd); p = p1; q = q1; const bool small = F - G <= 1e-30 * (size * size) + 1e-15 * F; F = G; lam = std::max(lam * 0.3, 1e-15); if (small) break; } else { lam *= 10; if (lam > 1e6) break; } }
    const double w = std::sqrt(F); if (w < g.d && na(p).d <= near && nb(q).d <= near) g = {w, p, q, false}; } }

inline bool shut(const Solid& S) { std::vector<int> u(S.e.size(), 0); for (const Face& f : S.f) for (const Ring& r : f.rings) for (const Half& h : r.h) ++u[(size_t)h.e]; for (int k : u) if (k == 1) return false; return !S.f.empty(); }

struct Ready { const Thing t; std::unique_ptr<NearestPlace> n; std::unique_ptr<Net> net; Box box; double size = 0;  // a thing with all that is asked of it
  explicit Ready(const Thing& x) : t(x) { if (t.s) { if (t.s->f.empty()) throw FastError("input", "an empty solid"); box = fmeet::boxOfAll(*t.s); } else if (t.w) { if (t.w->empty()) throw FastError("input", "an empty curve"); box = wireBox(*t.w); } else box.add(*t.p); size = box.size(); }
  const NearestPlace& near() { if (!n) n.reset(t.s ? new NearestPlace(*t.s) : new NearestPlace(*t.w)); return *n; } const Net& tris() { if (!net) net.reset(t.s ? new Net(*t.s) : new Net(*t.w)); return *net; }
  Place at(const P3& p) { if (t.p) { Place r; r.p = *t.p; r.d = dist(p, *t.p); return r; } return near()(p); }
  bool holds(const P3& p) const { if (!t.s || !shut(*t.s)) return false; Box q; q.add(p); if (!q.meets(box)) return false; try { return FastInside(*t.s)(p); } catch (const FastError&) { return false; } }
  P3 some() const { if (t.p) return *t.p; if (t.w) return (*t.w)[0].c.eval((*t.w)[0].t0); if (!t.s->v.empty()) return t.s->v[0].p; return t.s->f[0].s.eval(0.3, 0.2); } };

inline Gap between(Ready& A, Ready& B, double most) {
  Gap g; const double away = boxAway(A.box, B.box); if (away > most) { g.d = away; return g; } const double size = std::max({A.size, B.size, 1e-300}); auto na = [&](const P3& p) { return A.at(p); }; auto nb = [&](const P3& p) { return B.at(p); };
  if (A.t.p) { const Place b = B.at(*A.t.p); g.d = b.d; g.a = *A.t.p; g.b = b.p; } else if (B.t.p) { const Place a = A.at(*B.t.p); g.d = a.d; g.a = a.p; g.b = *B.t.p; }
  else { const Net &x = A.tris(), &y = B.tris(); const double slack = 4 * (x.sag + y.sag); const std::vector<Cand> l = pairs(x, y, slack, most < 1e299 ? most + slack : 1e300); if (l.empty()) { g.d = std::max(away, most * (1 + 1e-9) + 1e-300); return g; }
    std::vector<Cand> from; for (const Cand& c : l) { bool by = false; for (const Cand& o : from) if (dist(o.a, c.a) < 0.03 * size && dist(o.b, c.b) < 0.03 * size) { by = true; break; } if (!by) from.push_back(c); if (from.size() >= 40) break; }
    for (const Cand& c : from) { if (c.d > g.d + slack) break; const Gap z = swing(na, nb, c.a, size, g.d < 1e299 ? g.d : 0); if (z.d < g.d) g = z; if (g.d <= 1e-13 * size) break; } if (A.t.s && B.t.s && g.d > 1e-13 * size && g.d < 1e299) polish(*A.t.s, *B.t.s, g, na, nb, size); if (g.d > 1e-13 * size && g.d < 1e299) polishEdges(A.t, B.t, g, na, nb, size); }
  const double tol = 1e-7 * size; if (g.d <= tol) { g.d = 0; return g; } if (g.d > 0 && !B.t.p && B.holds(A.some())) g.inside = true; if (!g.inside && !A.t.p && A.holds(B.some())) g.inside = true; if (A.t.p && B.holds(*A.t.p)) g.inside = true; return g; }

}  // namespace fgap

inline Gap gapBetween(const Thing& A, const Thing& B, double most = 1e300) { fgap::Ready a(A), b(B); return fgap::between(a, b, most); }
inline Place closestPlace(const Thing& A, const P3& p) { fgap::Ready a(A); return a.at(p); }

struct Clash { int a = -1, b = -1; Gap g; };
// all pairs of the two lists nearer than `clear` (0: that touch, cross, or lie within one another)
inline std::vector<Clash> clashes(const std::vector<Thing>& A, const std::vector<Thing>& B, double clear = 0) {
  std::vector<std::unique_ptr<fgap::Ready>> a, b; for (const Thing& t : A) a.emplace_back(new fgap::Ready(t)); for (const Thing& t : B) b.emplace_back(new fgap::Ready(t)); std::vector<Clash> r; for (size_t i = 0; i < a.size(); ++i) for (size_t j = 0; j < b.size(); ++j) { const double lim = std::max(clear, 1e-7 * std::max(a[i]->size, b[j]->size)); Clash c; c.a = (int)i; c.b = (int)j; c.g = fgap::between(*a[i], *b[j], lim); if (c.g.d <= lim || c.g.inside) r.push_back(c); else if (c.g.d > lim && (b[j]->holds(a[i]->some()) || a[i]->holds(b[j]->some()))) { c.g = fgap::between(*a[i], *b[j], 1e300); c.g.inside = true; r.push_back(c); } } return r; }

// one number for every point of the mesh, face after face; 1e300 where nothing lies on the other side. The other side of a point: what looks away from
// it, by more than a right angle, and lies inwards of it (as Mesh.ComputeThickness of Rhino 8 has it)
inline std::vector<double> thickness(const Solid& S, const SolidMesh& M) {
  struct Tri { P3 p[3], n[3]; }; std::vector<Tri> t; std::vector<Box> b; std::vector<double> out; for (const FaceMesh& f : M.f) for (size_t i = 0; i + 2 < f.tri.size(); i += 3) { Tri x; Box q; for (int k = 0; k < 3; ++k) { const size_t v = (size_t)f.tri[i + (size_t)k]; x.p[k] = f.p[v]; x.n[k] = f.n[v]; q.add(x.p[k]); } t.push_back(x); b.push_back(q); } Bvh T; T.build(b); const double size = fmeet::boxOfAll(S).size(), least = 1e-7 * size;
  std::vector<Box> way(T.t.size()); for (size_t i = T.t.size(); i-- > 0;) { const Bvh::N& x = T.t[i]; if (x.l >= 0) for (int c : {x.l, x.r}) { way[i].add(way[(size_t)c].lo); way[i].add(way[(size_t)c].hi); } else for (int k = x.a; k < x.a + x.n; ++k) for (const P3& n : t[(size_t)T.id[(size_t)k]].n) way[i].add(n); }  // (the normals below every node: most of what is near looks the same way)
  // the nearest place of the part of a triangle that is on the other side
  auto part = [&](const Tri& q, const P3& p, const P3& n, double best) { struct C { P3 p, n; }; C a[8], z[8]; int m = 3; for (int k = 0; k < 3; ++k) a[k] = {q.p[k], q.n[k]}; for (int side = 0; side < 2; ++side) { auto v = [&](const C& c) { return side ? dot(c.p - p, n) + least : dot(c.n, n) + 1e-6; }; int o = 0; for (int k = 0; k < m; ++k) { const C &x = a[k], &y = a[(k + 1) % m]; const double g = v(x), h = v(y); if (g <= 0) z[o++] = x; if ((g < 0 && h > 0) || (g > 0 && h < 0)) { const double r = g / (g - h); z[o++] = {x.p + (y.p - x.p) * r, x.n + (y.n - x.n) * r}; } } m = o; for (int k = 0; k < m; ++k) a[k] = z[k]; if (!m) return best; }
    if (m < 3) { for (int k = 0; k < m; ++k) best = std::min(best, dist(a[k].p, p)); return best; } for (int k = 1; k + 1 < m; ++k) best = std::min(best, dist(fgap::onTri(p, {{a[0].p, a[k].p, a[k + 1].p}}), p)); return best; };
  for (const FaceMesh& f : M.f) { std::vector<char> have(f.p.size(), 0); for (int v : f.tri) have[(size_t)v] = 1; std::vector<std::pair<double, int>> st;
    for (size_t i = 0; i < f.p.size(); ++i) { double best = 1e300; if (have[i] && !T.t.empty()) { const P3 p = f.p[i], n = f.n[i]; st.assign(1, {0, 0}); while (!st.empty()) { const auto top = st.back(); st.pop_back(); if (top.first >= best) continue; const Box& g = way[(size_t)top.second]; if (std::min(n.x * g.lo.x, n.x * g.hi.x) + std::min(n.y * g.lo.y, n.y * g.hi.y) + std::min(n.z * g.lo.z, n.z * g.hi.z) > -1e-6) continue; const Bvh::N& x = T.t[(size_t)top.second]; if (std::min(n.x * (x.b.lo.x - p.x), n.x * (x.b.hi.x - p.x)) + std::min(n.y * (x.b.lo.y - p.y), n.y * (x.b.hi.y - p.y)) + std::min(n.z * (x.b.lo.z - p.z), n.z * (x.b.hi.z - p.z)) > -least) continue; if (x.l >= 0) { double l = fgap::boxAway(T.t[(size_t)x.l].b, p), r = fgap::boxAway(T.t[(size_t)x.r].b, p); const bool first = l <= r; st.push_back({first ? r : l, first ? x.r : x.l}); st.push_back({first ? l : r, first ? x.l : x.r}); continue; } for (int k = x.a; k < x.a + x.n; ++k) best = part(t[(size_t)T.id[(size_t)k]], p, n, best); } } out.push_back(best); } } return out; }

}  // namespace fb
