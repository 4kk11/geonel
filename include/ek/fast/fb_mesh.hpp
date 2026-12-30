// fast/fb_mesh.hpp — triangles of a solid of the fast B-rep, for the eye (the browser demo: demo/README.md).
//
//   SolidMesh meshSolid(S, options)     triangles with the normals of the surfaces, face by face, and a polyline an edge
//
// Nothing of the engine depends on this; what is shown is within `sag` of the solid, no judgement is made with it.
//   edges      every edge is sampled once, and both of its faces take these very points: the triangles close without a gap
//   (x, y)     the parameters of a face as fb_face.hpp lifts them (Domain), scaled so that a step of the grid is 1
//   periodic   a cylinder, a sphere, a ring is not cut open: the border and the grid are laid out over the period and half a
//              period on either side, triangulated, and the triangles whose middle lies in the one period are taken. For that
//              the triangulation has to repeat itself: no ties, so every point is moved by a hair (in the plane only) that depends on the point alone
//   poles      a pole or an apex inside the face is a side of its own in (x, y), all of whose points are one in space
//   inside     Delaunay with the border as constraints; the pieces it is parted into are asked one by one (Domain::odd)
//   finer      a face that comes out wrong (two edges nearer to one another than the sag cross as they are drawn) is drawn again with a finer one, and its neighbours with it
#pragma once
#include "fb_face.hpp"
#include "fb_volume.hpp"
#include <cstdint>
#include <map>

namespace fb {

struct MeshOptions { double sag = 0; double turn = 0.2; int most = 96; };                    // sag 0: 4e-4 of the size. turn: radians between neighbours. most: steps of the grid in one direction of a free form
struct FaceMesh { std::vector<P3> p, n; std::vector<int> tri; bool ok = false; std::string why; int crossed = 0; };  // n: outward. crossed: pieces of the border that ran into one another
struct SolidMesh { std::vector<FaceMesh> f; std::vector<std::vector<P3>> e; };

namespace fmesh {

// Delaunay triangulation with constraints, points in general position (the caller sees to that)
struct Cdt {
  struct T { int v[3], n[3]; bool c[3]; };  // n[i], c[i]: across from v[i]
  std::vector<UV> p; std::vector<T> t; std::vector<int> at, s; int last = 0, base = 0;
  static double turn(const UV& a, const UV& b, const UV& c) { return (b.u - a.u) * (c.v - a.v) - (b.v - a.v) * (c.u - a.u); }
  double turn(int a, int b, int c) const { return turn(p[(size_t)a], p[(size_t)b], p[(size_t)c]); }
  bool inCircle(int a, int b, int c, int d) const {
    const UV &D = p[(size_t)d], &A = p[(size_t)a], &B = p[(size_t)b], &C = p[(size_t)c]; const double ax = A.u - D.u, ay = A.v - D.v, bx = B.u - D.u, by = B.v - D.v, cx = C.u - D.u, cy = C.v - D.v;
    return (ax * ax + ay * ay) * (bx * cy - cx * by) - (bx * bx + by * by) * (ax * cy - cx * ay) + (cx * cx + cy * cy) * (ax * by - bx * ay) > 0; }
  int slot(int k, int nb) const { const T& q = t[(size_t)k]; return q.n[0] == nb ? 0 : q.n[1] == nb ? 1 : 2; }
  void link(int k, int was, int now) { if (k >= 0) t[(size_t)k].n[slot(k, was)] = now; }
  void own(int k) { for (int v : t[(size_t)k].v) at[(size_t)v] = k; }

  explicit Cdt(const std::vector<UV>& q) : p(q) {
    Box b; for (const UV& x : q) b.add({x.u, x.v, 0}); const double L = 30 * std::max(1.0, b.size()), x = 0.5 * (b.lo.x + b.hi.x), y = 0.5 * (b.lo.y + b.hi.y); base = (int)q.size();
    p.push_back({x - L, y - 0.7 * L}); p.push_back({x + L, y - 0.7 * L}); p.push_back({x, y + 1.1 * L}); at.assign(p.size(), 0); t.push_back({{base, base + 1, base + 2}, {-1, -1, -1}, {false, false, false}});
    // in rounds of twice as many, drawn by lot, each round along a curve that fills the square: the next point is near, and the triangles stay round (in strips, long ones lie along the front of what is done and are turned over again and again)
    std::vector<int> o(q.size()); std::vector<std::uint64_t> key(q.size()); const double w = 65535 / std::max(1e-300, std::max(b.hi.x - b.lo.x, b.hi.y - b.lo.y)); int rounds = 0; while ((q.size() >> rounds) > 64) ++rounds;
    for (size_t i = 0; i < o.size(); ++i) { o[i] = (int)i; std::uint32_t X = (std::uint32_t)((q[i].u - b.lo.x) * w), Y = (std::uint32_t)((q[i].v - b.lo.y) * w); std::uint64_t d = 0; for (std::uint32_t h = 32768; h; h >>= 1) { const std::uint32_t rx = (X & h) ? 1 : 0, ry = (Y & h) ? 1 : 0; d = 4 * d + ((3 * rx) ^ ry); if (!ry) { if (rx) { X = 65535 - X; Y = 65535 - Y; } std::swap(X, Y); } }
      std::uint64_t z = (std::uint64_t)i * 0x9e3779b97f4a7c15ull; z ^= z >> 31; z *= 0xbf58476d1ce4e5b9ull; z ^= z >> 29; int r = rounds; while (r > 0 && (z & 1)) { --r; z >>= 1; } key[i] = ((std::uint64_t)r << 32) | d; }
    std::sort(o.begin(), o.end(), [&](int i, int j) { return key[(size_t)i] != key[(size_t)j] ? key[(size_t)i] < key[(size_t)j] : i < j; }); t.reserve(2 * q.size() + 8);
    for (int i : o) add(i); }

  int locate(int i) const {
    int k = last; for (size_t guard = 0; guard < t.size() + 8; ++guard) { const T& q = t[(size_t)k]; int go = -1; for (int j = 0; j < 3 && go < 0; ++j) if (q.n[j] >= 0 && turn(q.v[(j + 1) % 3], q.v[(j + 2) % 3], i) < 0) go = q.n[j]; if (go < 0) return k; k = go; }
    return k; }
  void add(int i) {
    const int k = locate(i); const T q = t[(size_t)k]; const int a = q.v[0], b = q.v[1], c = q.v[2], k1 = (int)t.size(), k2 = k1 + 1;
    t[(size_t)k] = {{i, b, c}, {q.n[0], k1, k2}, {q.c[0], false, false}}; t.push_back({{i, c, a}, {q.n[1], k2, k}, {q.c[1], false, false}}); t.push_back({{i, a, b}, {q.n[2], k, k1}, {q.c[2], false, false}});
    link(q.n[1], k, k1); link(q.n[2], k, k2); own(k); own(k1); own(k2); last = k; s.assign({k, k1, k2});
    while (!s.empty()) { const int x = s.back(); s.pop_back(); const T& g = t[(size_t)x]; if (g.n[0] < 0 || g.c[0]) continue; const int y = g.n[0], z = t[(size_t)y].v[slot(y, x)]; if (inCircle(g.v[0], g.v[1], g.v[2], z) && flip(x, 0)) { s.push_back(x); s.push_back(y); } } }

  // the diagonal of the two triangles beside the edge across from v[i]: the other one. x: (p, a, q), its neighbour: (p, q, b). False where the four are not convex
  bool flip(int x, int i) {
    const T g = t[(size_t)x]; const int y = g.n[i]; const T h = t[(size_t)y]; const int j = slot(y, x), P = g.v[i], a = g.v[(i + 1) % 3], b = g.v[(i + 2) % 3], q = h.v[j]; if (!(turn(P, a, q) > 0 && turn(P, q, b) > 0)) return false;
    const int j1 = (j + 1) % 3, j2 = (j + 2) % 3, i1 = (i + 1) % 3, i2 = (i + 2) % 3;
    t[(size_t)x] = {{P, a, q}, {h.n[j1], y, g.n[i2]}, {h.c[j1], false, g.c[i2]}}; t[(size_t)y] = {{P, q, b}, {h.n[j2], g.n[i1], x}, {h.c[j2], g.c[i1], false}};
    link(h.n[j1], y, x); link(g.n[i1], x, y); own(x); own(y); return true; }

  // the triangle in which a -> b is an edge (across from v[i]); -1: none
  int edge(int a, int b, int& i) const {
    int k = at[(size_t)a]; const int first = k; for (int guard = 0; guard < 100000; ++guard) { const T& q = t[(size_t)k]; const int s = q.v[0] == a ? 0 : q.v[1] == a ? 1 : 2; if (q.v[(s + 1) % 3] == b) { i = (s + 2) % 3; return k; } k = q.n[(s + 1) % 3]; if (k == first) return -1; if (k < 0) break; }
    // (a corner of the outermost triangle: round it the other way too)
    k = first; for (int guard = 0; guard < 100000; ++guard) { const T& q = t[(size_t)k]; const int s = q.v[0] == a ? 0 : q.v[1] == a ? 1 : 2; if (q.v[(s + 1) % 3] == b) { i = (s + 2) % 3; return k; } k = q.n[(s + 2) % 3]; if (k < 0 || k == first) return -1; }
    return -1; }
  void mark(int k, int i) { t[(size_t)k].c[i] = true; const int y = t[(size_t)k].n[i]; if (y >= 0) t[(size_t)y].c[slot(y, k)] = true; }

  bool constrain(int a, int b) {
    if (a == b) return true; int i = 0, k = edge(a, b, i); if (k >= 0) { mark(k, i); return true; }
    k = at[(size_t)a]; const int first = k; bool found = false;
    for (int guard = 0; guard < 100000 && !found; ++guard) { const T& q = t[(size_t)k]; const int s = q.v[0] == a ? 0 : q.v[1] == a ? 1 : 2; if (turn(a, q.v[(s + 1) % 3], b) > 0 && turn(a, b, q.v[(s + 2) % 3]) > 0) { i = s; found = true; break; } k = q.n[(s + 1) % 3]; if (k < 0 || k == first) break; }
    if (!found) return false;
    std::vector<std::array<int, 2>> over, fresh; for (size_t guard = 0; guard < t.size() + 8; ++guard) { const T& q = t[(size_t)k]; if (q.c[i] || q.n[i] < 0) return false; const int r = q.v[(i + 1) % 3], l = q.v[(i + 2) % 3]; over.push_back({r, l});
      const int y = q.n[i], j = slot(y, k), z = t[(size_t)y].v[j]; if (z == b) break; k = y; i = turn(a, b, z) > 0 ? (j + 1) % 3 : (j + 2) % 3; }  // (z on the left: the way on is between it and the right one)
    size_t tries = 0; const size_t most = 200 + 40 * over.size() * over.size(); for (size_t h = 0; h < over.size(); ++h) { if (++tries > most) return false; const auto w = over[h]; const int x = edge(w[0], w[1], i); if (x < 0) continue; const int y = t[(size_t)x].n[i], P = t[(size_t)x].v[i], q = t[(size_t)y].v[slot(y, x)];
      if (!flip(x, i)) { over.push_back(w); continue; } const bool share = P == a || P == b || q == a || q == b; if (!share && (turn(a, b, P) > 0) != (turn(a, b, q) > 0)) over.push_back({P, q}); else fresh.push_back({P, q}); }
    k = edge(a, b, i); if (k < 0) return false; mark(k, i);
    for (int round = 0; round < 8; ++round) { bool any = false; for (auto& w : fresh) { const int x = edge(w[0], w[1], i); if (x < 0 || t[(size_t)x].c[i] || t[(size_t)x].n[i] < 0) continue; const T& g = t[(size_t)x]; const int y = g.n[i], P = g.v[i], q = t[(size_t)y].v[slot(y, x)]; if (inCircle(g.v[0], g.v[1], g.v[2], q) && flip(x, i)) { w = {P, q}; any = true; } } if (!any) break; }
    return true; }
};

inline double hair(std::uint64_t k) { k ^= k >> 30; k *= 0xbf58476d1ce4e5b9ull; k ^= k >> 27; k *= 0x94d049bb133111ebull; k ^= k >> 31; return (double)(k >> 11) * 0x1p-52 - 1; }  // -1 .. 1

// the points of an edge: within the sag, no sharper turn than `turn` between two pieces; the first and the last are its vertices
inline Samples sampleEdge(const Solid& S, const Edge& e, double sag, double turn) {
  std::vector<double> b; curveBreaks(e.c, e.t0, e.t1, b, turn); Samples d; auto bend = [](const P3& a, const P3& m, const P3& z) { const P3 x = m - a, y = z - m; return std::atan2(norm(cross(x, y)), dot(x, y)); };
  struct R { const Curve& c; double sag, turn; Samples& o; decltype(bend)& f; void go(double a, double z, const P3& pa, const P3& pz, int depth) { if (c.kind != Curve::Line && depth < 10) { const double m = 0.5 * (a + z); const P3 pm = c.eval(m); double off = norm(pm - (pa + pz) * 0.5); if (off <= sag) { const P3 w = unit(pz - pa); for (double k : {0.25, 0.75}) { const P3 v = c.eval(a + k * (z - a)) - pa; off = std::max(off, norm(v - w * dot(v, w))); } }  // (one that bends to and fro has its middle on the chord)
      if (off > sag || (f(pa, pm, pz) > 0.5 * turn && off > 0.02 * sag)) { go(a, m, pa, pm, depth + 1); go(m, z, pm, pz, depth + 1); return; } } o.t.push_back(z); o.p.push_back(pz); } } r{e.c, sag, turn, d, bend};
  d.t.push_back(b[0]); d.p.push_back(e.c.eval(b[0])); for (size_t i = 1; i < b.size(); ++i) { const P3 a = d.p.back(); r.go(b[i - 1], b[i], a, e.c.eval(b[i]), 0); }
  // a chain has far more points than the eye needs: as far on as they stay beside the chord
  Samples o; o.t.push_back(d.t[0]); o.p.push_back(d.p[0]); const size_t n = d.t.size(); const bool thin = e.c.kind == Curve::Chain || e.c.kind == Curve::BSpline;
  for (size_t i = 0; i + 1 < n;) { size_t j = i + 1; while (thin && j + 1 < n && j - i < 64) { const P3 g = unit(d.p[j + 1] - d.p[i]); bool ok = bend(d.p[i], d.p[i + 1], d.p[i + 1] + (d.p[j + 1] - d.p[j])) <= turn; for (size_t k = i + 1; k <= j && ok; ++k) { const P3 w = d.p[k] - d.p[i]; ok = norm(w - g * dot(w, g)) <= 0.5 * sag; } if (!ok) break; ++j; } o.t.push_back(d.t[j]); o.p.push_back(d.p[j]); i = j; }
  // points nearer to one another than a thousandth of the sag are one (a chain may end in two points all but on one another): a face would take
  // them as one and the face across as two, and the triangles would not meet. The ends stay
  { const double tiny = 1e-3 * sag; Samples c; for (size_t i = 0; i < o.p.size(); ++i) { if (!c.p.empty() && dist(o.p[i], c.p.back()) < tiny) { if (i + 1 < o.p.size()) continue; if (c.p.size() > 1) { c.t.back() = o.t[i]; c.p.back() = o.p[i]; continue; } } c.t.push_back(o.t[i]); c.p.push_back(o.p[i]); } o = std::move(c); }
  if (e.v0 == e.v1 && o.t.size() < 4) { o = Samples(); for (int i = 0; i <= 6; ++i) { o.t.push_back(e.t0 + (e.t1 - e.t0) * i / 6); o.p.push_back(e.c.eval(o.t.back())); } }
  if (e.v0 >= 0) o.p.front() = S.v[(size_t)e.v0].p;
  if (e.v1 >= 0) o.p.back() = S.v[(size_t)e.v1].p;
  return o; }

struct Node { UV q; P3 p; };             // q in (x, y)
struct Ref { int b = -1, kx = 0, ky = 0; };                 // a node, so many periods on

inline FaceMesh meshFace(const Solid& S, int f, const std::vector<Samples>& E, double sag, const MeshOptions& opt) {
  FaceMesh M; const Surf& s = S.f[(size_t)f].s; Domain D = faceDomain(S, f); const double Tx = D.Tx, Ty = D.Ty; if (Tx == 0) D.topIn = false;
  std::vector<Node> N; struct Path { std::vector<Ref> r; int wx = 0, wy = 0; double lo[2], hi[2]; }; std::vector<Path> L; std::vector<std::vector<Node>> raw;

  // the border: the points of the edges, at their parameters
  for (const Domain::Loop& l : D.loops) { std::vector<Node> w; const size_t n = l.seg.size();
    for (size_t i = 0; i < n;) { const int id = l.seg[i].arc; if (id < 0) { ++i; continue; }
      size_t j = i; auto more = [&] { size_t z = j; while (z < n && l.seg[z].arc < 0) ++z; return z < n && l.seg[z].arc == id; }; while (j < n && more()) ++j;  // (a step along a pole in the middle of an arc that runs through it is no end of the arc)
      const Arc& a = D.arcs[(size_t)id]; const Samples& e = E[(size_t)a.id]; const int m = (int)e.t.size(); size_t g = i;
      for (int k = 0; k < m; ++k) { const size_t z = (size_t)(a.rev ? m - 1 - k : k); Node x; x.p = e.p[z]; if (k == 0) x.q = l.q[i]; else if (k == m - 1) x.q = l.q[j]; else { const double t = e.t[z]; while (g + 1 < j && (l.seg[g].arc < 0 || (a.rev ? t < l.seg[g].tb : t > l.seg[g].tb))) ++g; const Domain::Seg& q = l.seg[g]; const double r = q.tb != q.ta ? unit01((t - q.ta) / (q.tb - q.ta)) : 0; const UV h{l.q[g].u + r * (l.q[g + 1].u - l.q[g].u), l.q[g].v + r * (l.q[g + 1].v - l.q[g].v)};
          const UV hu = D.uvOf(h.u, h.v); x.q = D.xyOf(s.nearest(x.p, &hu)); if ((Tx > 0 && std::fabs(x.q.u - h.u) > 0.2 * Tx) || (Ty > 0 && std::fabs(x.q.v - h.v) > 0.2 * Ty)) x.q = h;
          if (g + 2 < j && l.seg[g + 1].arc < 0 && std::fabs(t - q.tb) <= 1e-9 * std::fabs(a.t1 - a.t0)) { x.q = l.q[g + 1]; w.push_back(x); x.q = l.q[g + 2]; } }  // (at the pole itself: the point it comes in at and the one it goes on from)
        w.push_back(x); }
      i = j; }
    raw.push_back(std::move(w)); }

  // how far it reaches, and what lies beyond the last crossing: a pole
  double lo[2] = {1e300, 1e300}, hi[2] = {-1e300, -1e300}; for (const auto& w : raw) for (const Node& x : w) { lo[0] = std::min(lo[0], x.q.u); hi[0] = std::max(hi[0], x.q.u); lo[1] = std::min(lo[1], x.q.v); hi[1] = std::max(hi[1], x.q.v); }
  { size_t k = 0; for (Domain::Loop& l : D.loops) { const auto& w = raw[k++]; l.q.clear(); l.seg.clear(); l.boxed = false; for (const Node& x : w) l.q.push_back(x.q); if (l.q.empty()) continue; l.q.push_back({l.q[0].u + l.wx * Tx, l.q[0].v + l.wy * Ty}); } }  // (what is asked below is asked of the border as it is drawn)
  auto in = [&](double x, double y) { bool r = D.loops.empty() || (Ty == 0 ? D.topIn : D.refIn); for (const Domain::Loop& l : D.loops) { if (l.q.empty()) continue; const int k0 = D.kx(l.q[0].u, x); int k = k0; for (size_t i = 0; i + 1 < l.q.size(); ++i) { const int k1 = i + 2 == l.q.size() ? k0 + l.wx : D.kx(l.q[i + 1].u, x); if ((k != k1 || Ty > 0) && D.odd(x, y, l.q[i], l.q[i + 1], k, k1)) r = !r; k = k1; } } return r; };
  // a closed way that the border does not wind round is used only in part: its steps are counted in the part (a thin slice of a big ring).
  // Not where the face lies outside its border (a small hole in a ring: the face is the whole ring), which is asked at points of the part
  // that the border does not reach (else the grid of the whole ring was up to 16 times finer each way, and drawn again finer still)
  double fx = 1, fy = 1; { bool winds = raw.empty(); for (const Domain::Loop& l : D.loops) winds = winds || l.wx != 0 || l.wy != 0;
    if (!winds) { auto beyond = [&](bool alongX) { const double gap = alongX ? Tx - (hi[0] - lo[0]) : Ty - (hi[1] - lo[1]); if (!(gap > 0)) return false; for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) { const double a = (i + 0.5) / 3, b = (j + 0.5) / 3; const double x = alongX ? hi[0] + gap * a : lo[0] + (Tx > 0 ? Tx : hi[0] - lo[0]) * b, y = alongX ? lo[1] + (Ty > 0 ? Ty : hi[1] - lo[1]) * b : hi[1] + gap * a; if (in(x, y)) return true; } return false; };
      if (Tx > 0 && !beyond(true)) fx = Tx / std::max(hi[0] - lo[0], Tx / 256); if (Ty > 0 && !beyond(false)) fy = Ty / std::max(hi[1] - lo[1], Ty / 256);
      // (at most 256 times as many points of the grid as before in all: a slice thin one way only may have it all that way, as a slice of a big
      // free-form ring needs. With 16 each way, the lines in a slice of a thousandth of the ring were too far apart, coarser than with none)
      if (fx * fy > 256) { if (fx <= 16) fy = 256 / fx; else if (fy <= 16) fx = 256 / fy; else fx = fy = 16; } } }
  const bool none = raw.empty(); bool top = false, bottom = false; const double X0 = (none ? 0 : lo[0]) - 0.0137 * Tx, Y0 = (none ? 0 : lo[1]) - 0.0171 * Ty;
  if (none && Tx == 0) { M.why = "a face without a border on a surface that is not closed"; return M; }
  if (Ty == 0 && Tx > 0) { top = none || D.topIn; bottom = none || in(X0 + 0.4871 * Tx, -1e299); if (top) hi[1] = D.yHigh(); if (bottom) lo[1] = D.yLow(); if (std::fabs(lo[1]) > 1e299 || std::fabs(hi[1]) > 1e299) { M.why = "the face has no end"; return M; } }
  if (Tx > 0) { lo[0] = X0; hi[0] = X0 + Tx; }
  if (Ty > 0) { lo[1] = Y0; hi[1] = Y0 + Ty; }
  const double W = hi[0] - lo[0], H = hi[1] - lo[1]; if (!(W > 0 && H > 0)) { M.why = "a face of no width"; return M; }

  // the steps of the grid
  int nx = 1, ny = 1; double sx, sy; auto arc = [&](double r) { r = std::fabs(r); return std::min(opt.turn, r > sag ? 2 * std::acos(1 - sag / r) : opt.turn); }; auto steps = [](double w, double d, int most, double f) { return (int)std::min(std::floor(most * f), std::max(1.0, std::ceil(w / d - 1e-9))); };
  if (s.kind == Surf::Plane) sx = sy = 24 / std::max(W, H);
  else {
    if (s.kind == Surf::Cylinder || s.kind == Surf::Cone) { const double r = s.kind == Surf::Cone ? std::max(std::fabs(s.r + lo[1] * std::tan(s.r2)), std::fabs(s.r + hi[1] * std::tan(s.r2))) : s.r, a = arc(r); nx = steps(W, a, 256, fx);
      bool rims = true; for (const auto& w : raw) { double a0 = 1e300, a1 = -1e300; for (const Node& x : w) { a0 = std::min(a0, x.q.v); a1 = std::max(a1, x.q.v); } rims = rims && a1 - a0 < 1e-3 * H; } ny = rims ? 1 : std::min(12, std::max(2, (int)std::lround(H / (4 * r * a)))); }
    else if (s.kind == Surf::Sphere) { nx = steps(W, arc(s.r), 256, fx); ny = steps(H, arc(s.r), 256, fy); }
    else if (s.kind == Surf::Torus) { const double a = arc(s.r + s.r2), b = arc(s.r2); nx = steps(W, D.swap ? b : a, 256, fx); ny = steps(H, D.swap ? a : b, 256, fy); }
    else { double du = 1e300, dv = 1e300, twist = 0; const int m = 12; for (int i = 0; i < m; ++i) for (int j = 0; j < m; ++j) { const double x = lo[0] + W * (i + 0.5) / m, y = lo[1] + H * (j + 0.5) / m; const UV q = D.uvOf(x, y); P3 d[5]; s.eval(q.u, q.v, d); const P3 n = cross(d[0], d[1]); const double z = norm(n); if (!(z > 0)) continue;
          auto one = [&](const P3& a, const P3& b, double& o) { const double c = std::fabs(dot(b, n)) / z, l = norm(a); if (c > 1e-12 * l && l > 0) o = std::min(o, std::min(std::sqrt(8 * sag / c), opt.turn * l / c)); }; one(d[0], d[2], D.swap ? dv : du); one(d[1], d[4], D.swap ? du : dv); twist = std::max(twist, std::fabs(dot(d[3], n)) / z); }
      nx = steps(W, du, opt.most, fx); ny = steps(H, dv, opt.most, fy);
      // straight both ways and yet not flat (a ruled surface): the middle of a cell is off its diagonal
      { const double more = std::sqrt(W * H * twist / (4 * sag) / (nx * ny)); if (more > 1) { nx = std::min((int)std::floor(opt.most * fx), (int)std::ceil(nx * more)); ny = std::min((int)std::floor(opt.most * fy), (int)std::ceil(ny * more)); } }
      if (nx < 3 && ny > 6) nx = 3; if (ny < 3 && nx > 6) ny = 3; }
    if (Tx > 0) nx = std::max(nx, 6);
    if (Ty > 0) ny = std::max(ny, 6);
    sx = nx / W; sy = ny / H; }
  // the lines of the grid: evenly, or where a free form has creases (a knot as often as its degree) on them too, and evenly between. gx, gy: a parameter counted in lines
  std::vector<double> X, Y; if (s.kind == Surf::BSpline) for (int d = 0; d < 2; ++d) { const Knots& k = (d == 0) == !D.swap ? s.ku : s.kv; const double T = d ? Ty : Tx, a = lo[d], b = hi[d], w = b - a; std::vector<double> c; const int r = std::max(1, k.deg);
      for (int i = T > 0 ? 0 : k.deg + 1; i < (int)k.t.size(); ++i) { const double t = k.t[(size_t)i]; if ((c.empty() || t > c.back()) && t >= k.lo() && (T > 0 ? t < k.hi() : t < k.hi() && t > k.lo()) && (t == k.lo() || std::count(k.t.begin(), k.t.end(), t) >= r)) c.push_back(t); } if (T > 0 && !c.empty() && c[0] == k.lo() && c.size() == 1) c.clear();  // (a seam alone is no crease one need look for)
      std::vector<double> in_; for (double t : c) { if (T > 0) t += T * std::ceil((a - t) / T); if (t > a + 1e-6 * w && t < b - 1e-6 * w) in_.push_back(t); } if (in_.empty() || in_.size() > 2000) continue; std::sort(in_.begin(), in_.end()); in_.push_back(b); std::vector<double>& G = d ? Y : X; int& n = d ? ny : nx; const double st = w / n; G = {a}; for (double t : in_) { const double from = G.back(); const int m = std::max(1, (int)std::ceil((t - from) / st - 1e-9)); for (int i = 1; i <= m; ++i) G.push_back(i == m ? t : from + (t - from) * i / m); } n = (int)G.size() - 1; }
  if (!X.empty() && ny < 2) { ny = 2; } if (!Y.empty() && nx < 2) { nx = 2; } sx = s.kind == Surf::Plane ? sx : nx / W; sy = s.kind == Surf::Plane ? sy : ny / H;
  auto line = [](const std::vector<double>& G, double a, double w, int n, int i) { return G.empty() ? a + w * i / n : G[(size_t)i]; }; auto counted = [](const std::vector<double>& G, double a, double w, double s_, int n, double T, double x) { if (G.empty()) return (x - a) * s_; int turns = 0; if (T > 0) { turns = (int)std::floor((x - a) / T); x -= turns * T; } if (x <= a) return (x - a) * s_ + turns * n; if (x >= a + w) return n + (x - a - w) * s_ + turns * n; const size_t i = (size_t)(std::upper_bound(G.begin(), G.end(), x) - G.begin()) - 1, j = std::min(i, G.size() - 2); return (double)j + (x - G[j]) / (G[j + 1] - G[j]) + turns * n; };
  auto lx = [&](int i) { return line(X, lo[0], W, nx, i); }; auto ly = [&](int j) { return line(Y, lo[1], H, ny, j); }; auto gx = [&](double x) { return counted(X, lo[0], W, sx, nx, Tx, x); }; auto gy = [&](double y) { return counted(Y, lo[1], H, sy, ny, Ty, y); };

  // points that are one: where two pieces meet, where the border touches itself
  auto wrap = [](double x, double x0, double T, int& k) { k = 0; if (T > 0) { k = (int)std::floor((x - x0) / T); x -= k * T; } return x; };
  { struct At { double x, y; size_t l, i; int kx, ky; }; std::vector<At> v; for (size_t l = 0; l < raw.size(); ++l) for (size_t i = 0; i < raw[l].size(); ++i) { At a{0, 0, l, i, 0, 0}; a.x = wrap(raw[l][i].q.u, lo[0], Tx, a.kx); a.y = wrap(raw[l][i].q.v, lo[1], Ty, a.ky); v.push_back(a); }
    std::sort(v.begin(), v.end(), [](const At& a, const At& b) { return a.x < b.x; }); for (const auto& w : raw) { Path q; q.r.resize(w.size()); L.push_back(q); } std::vector<size_t> rep; const double eps = 2e-6; size_t from = 0;
    for (const At& a : v) { while (from < rep.size() && N[rep[from]].q.u < a.x - eps / sx) ++from; int hit = -1; for (size_t k = from; k < rep.size() && hit < 0; ++k) if (std::fabs(N[rep[k]].q.v - a.y) * sy < eps) hit = (int)rep[k]; if (hit < 0) { hit = (int)N.size(); Node x = raw[a.l][a.i]; x.q = {a.x, a.y}; N.push_back(x); rep.push_back((size_t)hit); } L[a.l].r[a.i] = {hit, a.kx, a.ky}; } }
  { size_t k = 0; for (Path& q : L) { const Domain::Loop& l = D.loops[k++]; q.wx = l.wx; q.wy = l.wy; q.lo[0] = q.lo[1] = 1e300; q.hi[0] = q.hi[1] = -1e300; for (const UV& x : l.q) { q.lo[0] = std::min(q.lo[0], x.u); q.hi[0] = std::max(q.hi[0], x.u); q.lo[1] = std::min(q.lo[1], x.v); q.hi[1] = std::max(q.hi[1], x.v); } if (!q.r.empty()) q.r.push_back({q.r[0].b, q.r[0].kx + q.wx, q.r[0].ky + q.wy}); } }
  auto pos = [&](const Ref& r) { const UV& q = N[(size_t)r.b].q; return UV{q.u + r.kx * Tx, q.v + r.ky * Ty}; };

  // the poles, then the grid where it is not too near to the border
  std::vector<std::vector<Ref>> polar; auto side = [&](double y) { std::vector<Ref> l; for (int i = 0; i <= nx; ++i) { if (i == nx) { l.push_back({l[0].b, 1, 0}); break; } Node x; x.q = {lx(i), y}; const UV u = D.uvOf(lo[0], y); x.p = s.eval(u.u, u.v); l.push_back({(int)N.size(), 0, 0}); N.push_back(x); } polar.push_back(l); };
  if (top) side(hi[1]);
  if (bottom) side(lo[1]);
  if (nx > 1 && ny > 1) { std::vector<char> near((size_t)(nx + 1) * (size_t)(ny + 1), 0); auto block = [&](double x, double y) { const double p = gx(x), q = gy(y); for (int i = (int)std::floor(p - 0.55); i <= (int)std::ceil(p + 0.55); ++i) for (int j = (int)std::floor(q - 0.55); j <= (int)std::ceil(q + 0.55); ++j) { if ((i - p) * (i - p) + (j - q) * (j - q) > 0.3) continue; int a = i, b = j; if (Tx > 0) a = ((a % nx) + nx) % nx; if (Ty > 0) b = ((b % ny) + ny) % ny; if (a >= 0 && a <= nx && b >= 0 && b <= ny) near[(size_t)a * (size_t)(ny + 1) + (size_t)b] = 1; } };
    for (const Domain::Loop& l : D.loops) for (size_t i = 0; i + 1 < l.q.size(); ++i) { const UV &a = l.q[i], &b = l.q[i + 1]; const int m = std::min(100000, 1 + (int)(4 * (X.empty() && Y.empty() ? std::hypot((b.u - a.u) * sx, (b.v - a.v) * sy) : std::max(std::hypot((b.u - a.u) * sx, (b.v - a.v) * sy), std::hypot(gx(b.u) - gx(a.u), gy(b.v) - gy(a.v)))))); for (int k = 0; k <= m; ++k) block(a.u + (b.u - a.u) * k / m, a.v + (b.v - a.v) * k / m); }
    // (a border that crossed the way from one point of the grid to the next would be near to one of them: two that are not near to it are inside, or outside, together. Only the first of each run is asked of the whole border)
    std::vector<char> is(near.size(), 0); for (int i = Tx > 0 ? 0 : 1; i < nx; ++i) for (int j = Ty > 0 ? 0 : 1; j < ny; ++j) { const size_t at = (size_t)i * (size_t)(ny + 1) + (size_t)j; if (near[at]) continue; Node x; x.q = {lx(i), ly(j)}; if (j && is[at - 1]) is[at] = is[at - 1]; else if (i && is[at - (size_t)(ny + 1)]) is[at] = is[at - (size_t)(ny + 1)]; else is[at] = in(x.q.u, x.q.v) ? 1 : 2; if (is[at] != 1) continue; const UV u = D.uvOf(x.q.u, x.q.v); x.p = s.eval(u.u, u.v); N.push_back(x); } }

  // laid out over the period and what is beside it
  const double mx = 0.55 * Tx, my = 0.55 * Ty; std::vector<UV> P; std::vector<Ref> who; std::map<std::array<int, 3>, int> made;
  auto beside = [&](const Ref& r) { const UV q = pos(r); return (Tx == 0 || (q.u >= lo[0] - mx && q.u <= hi[0] + mx)) && (Ty == 0 || (q.v >= lo[1] - my && q.v <= hi[1] + my)); };
  // the hair is 1e-5 of a step of the grid, and on the border far less than the way to the next point of it: a small hole in a big face (a ring
  // round an axis, a ring with a hair cut off) has its points much closer than that, and moved by the same hair they came out of order and the
  // border ran into itself. A way shorter than a thousandth of the mean of its border is not counted: that is where two edges meet a hair apart
  // and step back, and a hair that small would keep the step, so that the border ran into itself there
  std::vector<double> hairs(N.size(), 1e-5); for (const Path& q : L) { std::vector<double> d(q.r.size(), 0); double all = 0; for (size_t i = 1; i < q.r.size(); ++i) { const UV a = pos(q.r[i - 1]), b = pos(q.r[i]); all += d[i] = std::hypot(gx(a.u) - gx(b.u), gy(a.v) - gy(b.v)); } const double least = 1e-3 * all / (double)std::max<size_t>(1, q.r.size() - 1);
    for (size_t i = 1; i < q.r.size(); ++i) { if (!(d[i] > 0 && d[i] >= least)) continue; for (int k : {q.r[i - 1].b, q.r[i].b}) hairs[(size_t)k] = std::min(hairs[(size_t)k], 1e-2 * d[i]); } }
  auto point = [&](const Ref& r) { const UV q = pos(r); const auto it = made.insert({{r.b, r.kx, r.ky}, (int)P.size()}); if (it.second) { const double h = hairs[(size_t)r.b]; P.push_back({gx(q.u) + h * hair(2 * (std::uint64_t)r.b + 1), gy(q.v) + h * hair(2 * (std::uint64_t)r.b + 2)}); who.push_back(r); } return it.first->second; };
  std::vector<std::array<int, 2>> bars; auto lay = [&](const std::vector<Ref>& r, int kx, int ky) { for (size_t i = 1; i < r.size(); ++i) { const Ref a{r[i - 1].b, r[i - 1].kx + kx, r[i - 1].ky + ky}, b{r[i].b, r[i].kx + kx, r[i].ky + ky}; if (!beside(a) && !beside(b)) continue; const int x = point(a), y = point(b); if (x != y) bars.push_back({x, y}); } };  // (one end beside is enough: close to a pole a piece of the border may run over half the period)
  auto span = [](double a, double b, double x0, double x1, double T, int& k0, int& k1) { k0 = k1 = 0; if (T > 0) { k0 = (int)std::ceil((x0 - b) / T); k1 = (int)std::floor((x1 - a) / T); } };
  for (const Path& q : L) { int a, b, c, d; span(q.lo[0], q.hi[0], lo[0] - mx, hi[0] + mx, Tx, a, b); span(q.lo[1], q.hi[1], lo[1] - my, hi[1] + my, Ty, c, d); for (int i = a; i <= b; ++i) for (int j = c; j <= d; ++j) lay(q.r, i, j); }
  for (const auto& r : polar) for (int i = -1; i <= 1; ++i) lay(r, i, 0);
  for (size_t b = 0; b < N.size(); ++b) for (int i = Tx > 0 ? -1 : 0; i <= (Tx > 0 ? 1 : 0); ++i) for (int j = Ty > 0 ? -1 : 0; j <= (Ty > 0 ? 1 : 0); ++j) if (beside({(int)b, i, j})) point({(int)b, i, j});
  if (P.size() < 3) { M.why = "a face of fewer than three points"; return M; }
  Cdt C(P); for (const auto& b : bars) if (!C.constrain(b[0], b[1])) ++M.crossed;

  // which triangles: by the pieces the border parts them into, the largest triangle of a piece asked
  const size_t n = C.t.size(); std::vector<UV> mid(n); std::vector<char> st(n, 0); for (size_t k = 0; k < n; ++k) { const Cdt::T& q = C.t[k]; if (q.v[0] >= C.base || q.v[1] >= C.base || q.v[2] >= C.base) { st[k] = 4; continue; } UV m; for (int v : q.v) { const UV x = pos(who[(size_t)v]); m.u += x.u / 3; m.v += x.v / 3; } mid[k] = m; if ((Tx > 0 && (m.u < lo[0] - 0.5 * mx || m.u > hi[0] + 0.5 * mx)) || (Ty > 0 && (m.v < lo[1] - 0.5 * my || m.v > hi[1] + 0.5 * my))) st[k] = 3; }
  for (size_t k = 0; k < n; ++k) { if (st[k]) continue; if (M.crossed) { st[k] = in(mid[k].u, mid[k].v) ? 1 : 2; continue; }
    std::vector<int> part{(int)k}; st[k] = 2; bool outer = false; double most = -1; size_t big = k; for (size_t h = 0; h < part.size(); ++h) { const Cdt::T& q = C.t[(size_t)part[h]]; const double a = C.turn(q.v[0], q.v[1], q.v[2]); if (a > most) { most = a; big = (size_t)part[h]; } for (int i = 0; i < 3; ++i) if (!q.c[i] && q.n[i] >= 0 && st[(size_t)q.n[i]] == 4) outer = true; else if (!q.c[i] && q.n[i] >= 0 && !st[(size_t)q.n[i]]) { st[(size_t)q.n[i]] = 2; part.push_back(q.n[i]); } }
    if (outer) continue;  // (it hangs together with what is outside of all points: a sliver beside a straight border may be all there is of it)
    double y = mid[big].v; if (Ty == 0 && (top || bottom)) y = std::min(std::max(y, lo[1]), hi[1]); if (in(mid[big].u, y)) for (int h : part) st[(size_t)h] = 1; }
  const bool flip = S.f[(size_t)f].flip, turned = flip != D.swap; std::vector<int> id(N.size(), -1); auto put = [&](int v) { const int b = who[(size_t)v].b; if (id[(size_t)b] < 0) { id[(size_t)b] = (int)M.p.size(); const UV u = D.uvOf(N[(size_t)b].q.u, N[(size_t)b].q.v); M.p.push_back(N[(size_t)b].p); M.n.push_back(s.normal(u.u, u.v) * (flip ? -1 : 1)); } return id[(size_t)b]; };
  for (size_t k = 0; k < n; ++k) { if (st[k] != 1 || (Tx > 0 && (mid[k].u < lo[0] || mid[k].u >= hi[0])) || (Ty > 0 && (mid[k].v < lo[1] || mid[k].v >= hi[1]))) continue; const Cdt::T& q = C.t[k]; const P3 &a = N[(size_t)who[(size_t)q.v[0]].b].p, &b = N[(size_t)who[(size_t)q.v[1]].b].p, &c = N[(size_t)who[(size_t)q.v[2]].b].p; if (dist(a, b) == 0 || dist(b, c) == 0 || dist(c, a) == 0) continue;
    const int i = put(q.v[0]), j = put(q.v[1]), l = put(q.v[2]); M.tri.push_back(i); M.tri.push_back(turned ? l : j); M.tri.push_back(turned ? j : l); }
  M.ok = !M.tri.empty(); if (!M.ok) M.why = "no triangle lies in the face"; return M; }

}  // namespace fmesh

namespace fmesh {
// what is wrong with the triangles of a face: 0 nothing, else the more the worse. Not there; pieces of its border that cross as they are drawn; triangles (no slivers) that look another way than the surface
// (pieces that cross matter only where the triangles do not end at the edges: near a pole some are told and nothing is missing)
inline int wrong(const FaceMesh& f, const Solid& S, size_t which, const std::vector<Samples>& E) {
  if (!f.ok) return 100; int bad = 0; if (f.crossed) { typedef std::array<double, 3> At; auto at = [](const P3& p) { return At{{p.x + 0.0, p.y + 0.0, p.z + 0.0}}; }; std::map<std::pair<At, At>, int> side; auto add = [&](const P3& p, const P3& q, int k) { const At a = at(p), b = at(q); if (a < b) side[{a, b}] += k; else if (b < a) side[{b, a}] -= k; }; for (size_t i = 0; i < f.tri.size(); i += 3) for (int j = 0; j < 3; ++j) add(f.p[(size_t)f.tri[i + (size_t)j]], f.p[(size_t)f.tri[i + (size_t)((j + 1) % 3)]], 1);
    std::map<std::pair<At, At>, int> rim; std::swap(rim, side); std::map<int, int> n; for (const Ring& r : S.f[which].rings) for (const Half& h : r.h) n[h.e] += h.rev ? -1 : 1; for (const auto& e : n) if (e.second) { const auto& p = E[(size_t)e.first].p; for (size_t i = 0; i + 1 < p.size(); ++i) add(p[i], p[i + 1], 1); } int off = 0; for (const auto& s : rim) if (s.second) { const auto it = side.find(s.first); if (it == side.end() || std::abs(s.second) != std::abs(it->second)) ++off; } for (const auto& s : side) if (s.second) { const auto it = rim.find(s.first); if (it == rim.end() || !it->second) ++off; } if (off) bad = 10 * f.crossed; }
  for (size_t i = 0; i < f.tri.size(); i += 3) { const size_t x = (size_t)f.tri[i], y = (size_t)f.tri[i + 1], z = (size_t)f.tri[i + 2]; const P3 n = cross(f.p[y] - f.p[x], f.p[z] - f.p[x]); const double l = std::max({dist(f.p[x], f.p[y]), dist(f.p[y], f.p[z]), dist(f.p[z], f.p[x])}), a = norm(n); if (a < 0.02 * l * l) continue; const P3 m = f.n[x] + f.n[y] + f.n[z]; if (!(dot(n, m) > 0.5 * a * norm(m))) ++bad; } return std::min(bad, 99); }
}  // namespace fmesh

// Faces that are small or narrow beside the sag come out wrong with it: these, and the edges round them, are drawn finer, by and by, and the faces beside them once more with the
// same points. All others are as they were
inline SolidMesh meshSolid(const Solid& S, const MeshOptions& opt = {}) {
  using fmesh::wrong; SolidMesh M; if (S.f.empty()) return M; Box b = fvol::edgeBox(S); for (const Face& f : S.f) if (f.rings.empty()) { const Box q = surfBox(f.s); b.add(q.lo); b.add(q.hi); }
  // the size of the solid, of which the sag is a part: a face on a closed surface may reach far beyond its edges (a ring with a small hole: the
  // box of the edges was the hole, and the sag so small that the ring came out in 131,000 triangles, more slowly the smaller the hole). Such a
  // face is drawn once coarsely (a hundredth of the size of the whole surface: the box is then within a hundredth), and the box takes its points.
  // Only where the surface reaches more than a twentieth beyond the edges (the control points of a closed free form often a little)
  if (!(opt.sag > 0)) { Box big = b; std::vector<size_t> far; for (size_t f = 0; f < S.f.size(); ++f) { const Surf& u = S.f[f].s; if (S.f[f].rings.empty() || !(u.kind == Surf::Sphere || u.kind == Surf::Torus || (u.kind == Surf::BSpline && u.closedU && u.closedV))) continue; const Box q = surfBox(u); Box g = b; g.grow(0.05 * b.size()); if (q.lo.x >= g.lo.x && q.lo.y >= g.lo.y && q.lo.z >= g.lo.z && q.hi.x <= g.hi.x && q.hi.y <= g.hi.y && q.hi.z <= g.hi.z) continue; big.add(q.lo); big.add(q.hi); far.push_back(f); }
    if (!far.empty()) { MeshOptions o = opt; o.sag = 1e-2 * big.size(); o.turn = std::max(opt.turn, 0.6); std::vector<Samples> Ec(S.e.size()); for (size_t f : far) for (const Ring& r : S.f[f].rings) for (const Half& h : r.h) if (Ec[(size_t)h.e].p.empty()) Ec[(size_t)h.e] = fmesh::sampleEdge(S, S.e[(size_t)h.e], o.sag, o.turn);
      for (size_t f : far) { try { const FaceMesh m = fmesh::meshFace(S, (int)f, Ec, o.sag, o); if (m.ok) for (const P3& p : m.p) b.add(p); } catch (const std::exception&) {} } } }
  const double sag = opt.sag > 0 ? opt.sag : 4e-4 * b.size(); const size_t nf = S.f.size();
  std::vector<Samples> E; for (const Edge& e : S.e) { E.push_back(fmesh::sampleEdge(S, e, sag, opt.turn)); M.e.push_back(E.back().p); }
  // two edges between the same two corners, both drawn as the one line between them (a face as narrow as the sag): a point between on those that bend, or a side would have four triangles
  { std::map<std::pair<int, int>, std::vector<size_t>> g; for (size_t e = 0; e < S.e.size(); ++e) if (S.e[e].v0 != S.e[e].v1 && E[e].t.size() == 2) g[{std::min(S.e[e].v0, S.e[e].v1), std::max(S.e[e].v0, S.e[e].v1)}].push_back(e); for (const auto& q : g) if (q.second.size() > 1) for (size_t e : q.second) if (S.e[e].c.kind != Curve::Line) { const double t = 0.5 * (S.e[e].t0 + S.e[e].t1); const P3 p = S.e[e].c.eval(t); E[e].t.insert(E[e].t.begin() + 1, t); E[e].p.insert(E[e].p.begin() + 1, p); M.e[e] = E[e].p; } }
  auto face = [&](size_t f, double fine, double turn) { FaceMesh m; MeshOptions o = opt; o.turn = turn; try { m = fmesh::meshFace(S, (int)f, E, fine, o); } catch (const std::exception& e) { m = FaceMesh(); m.why = e.what(); } return m; };
  for (size_t f = 0; f < nf; ++f) M.f.push_back(face(f, sag, opt.turn)); std::vector<int> w(nf); int all = 0; for (size_t f = 0; f < nf; ++f) all += w[f] = wrong(M.f[f], S, f, E); if (!all) return M;
  std::vector<std::vector<int>> of(S.e.size()); for (size_t f = 0; f < nf; ++f) for (const Ring& r : S.f[f].rings) for (const Half& h : r.h) if (of[(size_t)h.e].empty() || of[(size_t)h.e].back() != (int)f) of[(size_t)h.e].push_back((int)f);
  std::vector<double> fs(nf, sag), ft(nf, opt.turn), es(S.e.size(), sag); SolidMesh best = M; int least = all, idle = 0; std::vector<size_t> room(nf); for (size_t f = 0; f < nf; ++f) room[f] = 8 * M.f[f].tri.size() + 12000;  // (three numbers a triangle)
  // (a surface that runs through itself, or one as thin as paper, does not get better: two rounds for nothing are enough, and no face grows without end)
  for (int round = 0; round < 5 && all && idle < 2; ++round) { std::vector<char> again(nf, 0); std::vector<int> worse; for (size_t f = 0; f < nf; ++f) if (w[f] && M.f[f].tri.size() <= room[f]) worse.push_back((int)f); if (worse.empty()) break;
    for (int f : worse) { again[(size_t)f] = 1; fs[(size_t)f] *= 0.2; ft[(size_t)f] *= 0.7; for (const Ring& r : S.f[(size_t)f].rings) for (const Half& h : r.h) { const size_t e = (size_t)h.e; if (es[e] <= fs[(size_t)f]) continue; es[e] = fs[(size_t)f]; Samples x = fmesh::sampleEdge(S, S.e[e], es[e], ft[(size_t)f]); if (x.t.size() <= E[e].t.size()) continue; E[e] = std::move(x); M.e[e] = E[e].p; for (int g : of[e]) again[(size_t)g] = 1; } }
    all = 0; for (size_t f = 0; f < nf; ++f) { if (again[f]) { M.f[f] = face(f, fs[f], ft[f]); w[f] = wrong(M.f[f], S, f, E); } all += w[f]; } if (all < least) { least = all; best = M; idle = 0; } else ++idle; }
  return best; }

// how the triangles stand to the solid: the volume they enclose, and how many of their sides have no other triangle on them
struct MeshReport { double volume = 0; size_t triangles = 0, open = 0, failed = 0, crossed = 0; std::string why; };
inline MeshReport checkMesh(const SolidMesh& M) {
  MeshReport r; std::map<std::array<double, 3>, int> id; std::map<std::array<int, 2>, int> side; P3 o; for (const FaceMesh& f : M.f) if (!f.p.empty()) { o = f.p[0]; break; }
  for (size_t k = 0; k < M.f.size(); ++k) { const FaceMesh& f = M.f[k]; r.crossed += (size_t)f.crossed; if (!f.ok) { ++r.failed; r.why = "face " + std::to_string(k) + ": " + f.why; continue; } r.triangles += f.tri.size() / 3; auto of = [&](int i) { const P3& p = f.p[(size_t)i]; return id.insert({{p.x + 0.0, p.y + 0.0, p.z + 0.0}, (int)id.size()}).first->second; };
    for (size_t i = 0; i < f.tri.size(); i += 3) { const P3 a = f.p[(size_t)f.tri[i]] - o, b = f.p[(size_t)f.tri[i + 1]] - o, c = f.p[(size_t)f.tri[i + 2]] - o; r.volume += dot(a, cross(b, c)) / 6; const int v[3] = {of(f.tri[i]), of(f.tri[i + 1]), of(f.tri[i + 2])}; for (int j = 0; j < 3; ++j) { const int x = v[j], y = v[(j + 1) % 3]; if (x != y) side[{std::min(x, y), std::max(x, y)}] += x < y ? 1 : -1; } } }
  for (const auto& s : side) r.open += (size_t)std::abs(s.second); return r; }

}  // namespace fb
