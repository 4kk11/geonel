// fast/fb_holed.hpp — a loft or a sweep of sections with holes in them, in one go.
//
//   fastLoftHoled(outside, holes, opt)          outside: the sections, as for fastLoft. holes: for each hole its sections, as many as those of the outside
//   fastSweepHoled(rail, outside, holes, opt)   outside: the section, as for fastSweep1. holes: for each hole its section
//   hollowed(S, holes)                          S with the solids `holes` taken out of it
//
// The outside and the holes are made each by itself. Where the two ends of a hole lie in the two ends of the outside, and its walls are shown to stay clear of all the others, nothing has to be
// cut: the holes are turned over and the rings of their ends put into the ends of the outside. Where that is not shown (they cross, they touch, they are too near, or the ends do not lie in one
// another) the holes are taken off by the Boolean, with its answers and its refusals. HoledReport says which way it went.
#pragma once
#include "fb_boolean.hpp"
#include "fb_cross.hpp"
#include "fb_skin.hpp"
#include "fb_sweep.hpp"

namespace fb {

struct HoledReport { bool joined = false; std::string why; };  // joined: put together without a Boolean. why: why not

namespace fholed {

// A face as pieces, each within the hull of a few points: of a spline the control points of its spans; of a cylinder, a cone, a ball or a ring an arc within its ends and the place where the tangents
// there meet; of a plane those of its edges. A piece is halved where that is not good enough
struct Hulls {
  struct Rim { int e; double a, b; P3 p, q; };  // a stretch of an edge, or (e < 0) the straight line p q where the plane was cut
  struct Node { std::vector<P3> p; Box b; int kid[2] = {-1, -1}; int i0 = 0, i1 = 0, j0 = 0, j1 = 0; UV lo, hi; int surf = -1; bool none = false; std::vector<Rim> rim; };  // none: nothing of the face lies there. rim: of a plane, what goes round it
   // i, j: the spans of a spline; surf: a part of one span by itself
  const Solid& S; fcross::Asker& Q; std::vector<Node> n; std::vector<Surf> cut; std::vector<std::vector<int>> top; std::vector<char> made; std::vector<int> face; double margin; int left = 20000;
  Hulls(const Solid& s, fcross::Asker& q) : S(s), Q(q), top(s.f.size()), made(s.f.size(), 0) { margin = Q.tol; for (const Edge& e : S.e) margin = std::max(margin, e.tol); margin *= 10; }
  int add(Node x, int f) { for (const P3& p : x.p) x.b.add(p); n.push_back(std::move(x)); face.push_back(f); return (int)n.size() - 1; }
  static bool curveHull(const Curve& c, double t0, double t1, bool all, std::vector<P3>& o) {  // all: the whole edge
    if (c.kind == Curve::Line) { o.push_back(c.eval(t0)); o.push_back(c.eval(t1)); return true; } if (c.kind == Curve::BSpline) { for (double w : c.w) if (!(w > 0)) return false; const Curve q = all ? c : nurbs::part(c, std::max(t0, c.k.lo()), std::min(t1, c.k.hi())); o.insert(o.end(), q.cp.begin(), q.cp.end()); return true; }
    if (c.kind != Curve::Circle) return false; const int m = std::max(1, (int)std::ceil((t1 - t0) / 0.8)); const double h = (t1 - t0) / m; o.push_back(c.eval(t0)); for (int i = 0; i < m; ++i) { o.push_back(c.f.o + (c.eval(t0 + (i + 0.5) * h) - c.f.o) * (1 / std::cos(0.5 * h))); o.push_back(c.eval(t0 + (i + 1) * h)); } return true; }
  // the part of a plane on one side of a line: within the hull of what goes round it there, and of the line itself between the outermost places where that meets it (without it, a part cut twice would
  // lack the corner where the two cuts meet). A stretch that goes over the line is halved, and in the end counts for both sides
  bool halved(const Surf& s, const Node& x, Node& a, Node& b) const { const P3 d = x.b.hi - x.b.lo, m = (x.b.lo + x.b.hi) * 0.5, k = d.x >= d.y && d.x >= d.z ? P3{1, 0, 0} : d.y >= d.z ? P3{0, 1, 0} : P3{0, 0, 1}, z = s.f.z, up = k - z * dot(k, z); const double uu = dot(up, up); if (!(uu > 1e-6)) return false; const P3 way = unit(cross(z, up)); auto h = [&](const P3& p) { return dot(p - m, k); };
    P3 end[2]; double far[2] = {1e300, -1e300}; auto over = [&](const P3& p) { const P3 q = p - up * (h(p) / uu); const double t = dot(q - m, way); if (t < far[0]) { far[0] = t; end[0] = q; } if (t > far[1]) { far[1] = t; end[1] = q; } };
    auto put = [&](const Rim& r, const std::vector<P3>& p, bool left) { Node& n = left ? a : b; if (p.size() == 2 && !n.p.empty() && p[0].x == p[1].x && p[0].y == p[1].y && p[0].z == p[1].z) return; n.rim.push_back(r); n.p.insert(n.p.end(), p.begin(), p.end()); };
    std::vector<std::pair<Rim, int>> st; for (const Rim& r : x.rim) st.push_back({r, 0}); while (!st.empty()) { const auto q = st.back(); st.pop_back(); const Rim r = q.first; std::vector<P3> p; if (r.e < 0) p = {r.p, r.q}; else { const Edge& E = S.e[(size_t)r.e]; if (!curveHull(E.c, r.a, r.b, r.a == E.t0 && r.b == E.t1, p)) return false; } double lo = 1e300, hi = -1e300; for (const P3& y : p) { lo = std::min(lo, h(y)); hi = std::max(hi, h(y)); }
      if (hi < 0) { put(r, p, true); continue; } if (lo > 0) { put(r, p, false); continue; }
      if (p.size() == 2) { const double u = h(p[0]), v = h(p[1]); if (!(u * v < 0)) { for (const P3& y : p) if (h(y) == 0) over(y); if (lo < 0 || hi == 0) put(r, p, true); if (hi > 0 || lo == 0) put(r, p, false); continue; } const P3 c = p[0] + (p[1] - p[0]) * (u / (u - v)); over(c); Rim one{-1, 0, 0, p[0], c}, two{-1, 0, 0, c, p[1]}; put(one, {p[0], c}, u < 0); put(two, {c, p[1]}, v < 0); continue; }
      if (q.second < 5) { const double t = 0.5 * (r.a + r.b); Rim one = r, two = r; one.b = two.a = t; st.push_back({one, q.second + 1}); st.push_back({two, q.second + 1}); continue; }
      for (const P3& y : p) over(y); put(r, p, true); put(r, p, false); }
    if (far[0] <= far[1]) for (bool left : {true, false}) put({-1, 0, 0, end[0], end[1]}, {end[0], end[1]}, left);
    if (a.p.empty() || b.p.empty() || a.rim.size() + b.rim.size() > 200) return false; Box u, v; for (const P3& p : a.p) u.add(p); for (const P3& p : b.p) v.add(p); return u.size() < 0.95 * x.b.size() || v.size() < 0.95 * x.b.size(); }
  // between two rulings of a cylinder or a cone the face goes no farther along them than its border does there
  void along(int f, Node& x) const { const Domain& D = Q.at(f).D; double lo = 1e300, hi = -1e300, dev = 0; if (D.loops.empty() || D.swap) return; for (const auto& l : D.loops) for (size_t i = 0; i < l.seg.size(); ++i) { UV a = l.q[i], b = l.q[i + 1]; dev = std::max(dev, l.seg[i].dev); if (a.u > b.u) std::swap(a, b); const double k = TWO_PI * std::ceil((x.lo.u - b.u) / TWO_PI); for (double z = k; a.u + z <= x.hi.u; z += TWO_PI) { const double p = std::max(x.lo.u, a.u + z), q = std::min(x.hi.u, b.u + z), w = b.u - a.u; for (double t : {p, q}) { const double v = w > 0 ? a.v + (b.v - a.v) * std::min(1.0, std::max(0.0, (t - z - a.u) / w)) : a.v; lo = std::min(lo, v); hi = std::max(hi, v); } if (!(w > 0)) { lo = std::min(lo, b.v); hi = std::max(hi, b.v); } } }
    if (!(lo <= hi)) return; if (lo - 2 * dev > x.hi.v || hi + 2 * dev < x.lo.v) { x.none = true; return; } x.lo.v = std::max(x.lo.v, lo - 2 * dev); x.hi.v = std::max(x.lo.v, std::min(x.hi.v, hi + 2 * dev)); }
  bool round(const Surf& s, Node& x) const {  // over lo .. hi, at most a quarter each way
    std::vector<std::array<double, 2>> pr; auto at = [&](double v) { const P3 l = s.f.local(s.eval(x.lo.u, v)); return std::array<double, 2>{std::hypot(l.x, l.y), l.z}; }; pr.push_back(at(x.lo.v)); pr.push_back(at(x.hi.v));
    if (s.kind == Surf::Sphere || s.kind == Surf::Torus) { const double R = s.kind == Surf::Torus ? s.r : 0, k = 1 / std::cos(0.5 * (x.hi.v - x.lo.v)); const auto m = at(0.5 * (x.lo.v + x.hi.v)); pr.push_back({R + (m[0] - R) * k, m[1] * k}); if (s.kind == Surf::Torus && !(s.r > s.r2)) return false; }
    const double h = 0.5 * (x.hi.u - x.lo.u), k = 1 / std::cos(h); for (const auto& q : pr) { if (!(q[0] >= -1e-12 * std::fabs(q[1]))) return false; for (int i = 0; i < 3; ++i) { const double a = x.lo.u + i * h, r = i == 1 ? q[0] * k : q[0]; x.p.push_back(s.f.o + s.f.x * (r * std::cos(a)) + s.f.y * (r * std::sin(a)) + s.f.z * q[1]); } } return true; }
  void spans(const Surf& s, Node& x) const { const int N = s.kv.count(); for (int i = x.i0 - s.ku.deg; i <= x.i1; ++i) for (int j = x.j0 - s.kv.deg; j <= x.j1; ++j) x.p.push_back(s.cp[(size_t)(i * N + j)]); }
  const std::vector<int>* of(int f) {  // nullptr: not a face this can tell about
    auto& t = top[(size_t)f]; if (made[(size_t)f]) return made[(size_t)f] == 1 ? &t : nullptr; made[(size_t)f] = 2; const Face& F = S.f[(size_t)f]; const Surf& s = F.s;
    if (s.kind == Surf::Plane) { Node x; for (const Ring& r : F.rings) for (const Half& h : r.h) { const Edge& e = S.e[(size_t)h.e]; if (!curveHull(e.c, e.t0, e.t1, true, x.p)) return nullptr; x.rim.push_back({h.e, e.t0, e.t1, {}, {}}); } if (x.p.empty()) return nullptr; t.push_back(add(std::move(x), f)); }
    else if (s.kind == Surf::BSpline) { for (double w : s.w) if (!(w > 0)) return nullptr; Node x; x.i0 = s.ku.deg; x.i1 = s.ku.count() - 1; x.j0 = s.kv.deg; x.j1 = s.kv.count() - 1; if (s.cp.size() != (size_t)s.ku.count() * (size_t)s.kv.count()) return nullptr; spans(s, x); t.push_back(add(std::move(x), f)); }
    else { const Patch& P = Q.at(f).P; UV a = P.lo, b = P.hi; if (P.wrapU) b.u = a.u + TWO_PI; if (P.wrapV) b.v = a.v + TWO_PI; const bool two = s.kind == Surf::Sphere || s.kind == Surf::Torus; if (!(b.u > a.u) || !(b.v > a.v) || !std::isfinite(b.u - a.u) || !std::isfinite(b.v - a.v)) return nullptr;
      const int m = std::max(1, (int)std::ceil((b.u - a.u) / 1.6)), k = two ? std::max(1, (int)std::ceil((b.v - a.v) / 1.6)) : 1; for (int i = 0; i < m; ++i) for (int j = 0; j < k; ++j) { Node x; x.lo = {a.u + (b.u - a.u) * i / m, a.v + (b.v - a.v) * j / k}; x.hi = {a.u + (b.u - a.u) * (i + 1) / m, a.v + (b.v - a.v) * (j + 1) / k}; if (!two) along(f, x); if (x.none) continue; if (!round(s, x)) return nullptr; t.push_back(add(std::move(x), f)); } }
    made[(size_t)f] = 1; return &t; }
  bool split(int id) {  // into two, once; false: it cannot be
    if (n[(size_t)id].kid[0] >= 0) return true; const int f = face[(size_t)id]; const Surf& s = S.f[(size_t)f].s; Node a, b;
    { const Node& x = n[(size_t)id]; a.i0 = b.i0 = x.i0; a.i1 = b.i1 = x.i1; a.j0 = b.j0 = x.j0; a.j1 = b.j1 = x.j1; a.lo = b.lo = x.lo; a.hi = b.hi = x.hi;
      if (s.kind == Surf::Plane) { if (!halved(s, x, a, b)) return false; }
      else if (s.kind != Surf::BSpline) { const double r = s.kind == Surf::Torus ? s.r + s.r2 : s.r; const bool u = s.kind == Surf::Cylinder || s.kind == Surf::Cone ? x.hi.u - x.lo.u > 0.3 || r * (x.hi.u - x.lo.u) >= x.hi.v - x.lo.v : s.kind == Surf::Torus ? r * (x.hi.u - x.lo.u) * (x.hi.u - x.lo.u) >= s.r2 * (x.hi.v - x.lo.v) * (x.hi.v - x.lo.v) : x.hi.u - x.lo.u >= x.hi.v - x.lo.v; if (u) a.hi.u = b.lo.u = 0.5 * (x.lo.u + x.hi.u); else a.hi.v = b.lo.v = 0.5 * (x.lo.v + x.hi.v); if (s.kind == Surf::Cylinder || s.kind == Surf::Cone) { along(f, a); along(f, b); } if ((!a.none && !round(s, a)) || (!b.none && !round(s, b))) return false; }
      else if (x.surf < 0 && (x.i1 > x.i0 || x.j1 > x.j0)) { if (x.i1 - x.i0 >= x.j1 - x.j0) { a.i1 = (x.i0 + x.i1) / 2; b.i0 = a.i1 + 1; } else { a.j1 = (x.j0 + x.j1) / 2; b.j0 = a.j1 + 1; } spans(s, a); spans(s, b); }
      else { Surf q = x.surf >= 0 ? cut[(size_t)x.surf] : Surf(); if (x.surf < 0) { if (!(s.ku.t[(size_t)x.i0 + 1] > s.ku.t[(size_t)x.i0]) || !(s.kv.t[(size_t)x.j0 + 1] > s.kv.t[(size_t)x.j0])) { q = Surf(); a.p = b.p = {x.p[0]}; } else q = nurbs::part(s, s.ku.t[(size_t)x.i0], s.ku.t[(size_t)x.i0 + 1], s.kv.t[(size_t)x.j0], s.kv.t[(size_t)x.j0 + 1]); }
        if (a.p.empty()) { const size_t N = (size_t)q.kv.count(), M = (size_t)q.ku.count(); double du = 0, dv = 0; for (size_t i = 0; i < M; ++i) for (size_t j = 0; j < N; ++j) { if (i + 1 < M) du = std::max(du, dist(q.cp[i * N + j], q.cp[(i + 1) * N + j])); if (j + 1 < N) dv = std::max(dv, dist(q.cp[i * N + j], q.cp[i * N + j + 1])); } const int way = du * (double)M >= dv * (double)N ? 0 : 1; const Knots& k = way ? q.kv : q.ku; const double lo = k.lo(), hi = k.hi(), m = 0.5 * (lo + hi); if (!(m > lo && m < hi)) return false;
          cut.push_back(nurbs::partAlong(q, way, lo, m)); a.surf = (int)cut.size() - 1; a.p = cut.back().cp; cut.push_back(nurbs::partAlong(q, way, m, hi)); b.surf = (int)cut.size() - 1; b.p = cut.back().cp; } } }
    const int ka = add(std::move(a), f), kb = add(std::move(b), f); n[(size_t)id].kid[0] = ka; n[(size_t)id].kid[1] = kb; return true; }
  // is there a plane between the two hulls, with the margin? (the point of the difference of the two nearest to nought is drawn nearer and nearer; Gilbert 1966)
  bool plane(const Node& a, const Node& b) const {
    const P3 g = {std::max(a.b.lo.x - b.b.hi.x, b.b.lo.x - a.b.hi.x), std::max(a.b.lo.y - b.b.hi.y, b.b.lo.y - a.b.hi.y), std::max(a.b.lo.z - b.b.hi.z, b.b.lo.z - a.b.hi.z)}; if (std::max({g.x, g.y, g.z}) > margin) return true; if (a.p.size() + b.p.size() > 60) return false;
    P3 v = (a.b.lo + a.b.hi) * 0.5 - (b.b.lo + b.b.hi) * 0.5; if (!(norm(v) > margin)) v = a.p[0] - b.p[0]; for (int it = 0; it < 12; ++it) { const double l = norm(v); if (!(l > margin)) return false; double da = 1e300, db = -1e300; const P3 *pa = nullptr, *pb = nullptr; for (const P3& p : a.p) { const double d = dot(p, v); if (d < da) { da = d; pa = &p; } } for (const P3& p : b.p) { const double d = dot(p, v); if (d > db) { db = d; pb = &p; } }
      if (da - db > margin * l) return true; const P3 w = *pa - *pb, e = w - v; const double ee = dot(e, e); if (!(ee > 0)) return false; const double t = std::min(1.0, std::max(0.0, -dot(v, e) / ee)); if (!(t > 0)) return false; v = v + e * t; }
    return false; }
  // are the faces a and b shown to be apart? cap: b is a plane, and what comes to it lies on its inner side, but for points on it (the ring that a wall ends in): that counts as apart
  bool apart(int a, int b, bool cap = false) { try { return told(a, b, cap); } catch (const FastError&) { return false; } }  // (a piece too short to be halved)
  bool told(int a, int b, bool cap) {
    const std::vector<int>*x = of(a), *y = of(b); if (!x || !y) return false; x = &top[(size_t)a]; y = &top[(size_t)b]; std::vector<std::pair<int, int>> st; for (int i : *x) for (int j : *y) st.push_back({i, j}); const Face& F = S.f[(size_t)b]; const P3 z = F.s.f.z * (F.flip ? -1 : 1), o = F.s.f.o; int most = 1500;
    while (!st.empty()) { const auto q = st.back(); st.pop_back(); if (--left < 0 || --most < 0) return false; const Node &A = n[(size_t)q.first], &B = n[(size_t)q.second]; if (A.none || B.none || plane(A, B)) continue; if (cap) { bool in = true; for (const P3& p : A.p) { const double d = dot(p - o, z); in = in && (std::fabs(d) <= 0.1 * margin || d < -margin); } if (in) continue; }
      int s = q.first, r = q.second; if (B.b.size() > A.b.size()) std::swap(s, r); if (!split(s)) { std::swap(s, r); if (!split(s)) return false; } for (int k : n[(size_t)s].kid) st.push_back(s == q.first ? std::make_pair(k, r) : std::make_pair(r, k)); }
    return true; } };

// does anything of the face a come to the face b, crossing it or touching it, as far as can be told? (facesCross lets pass what only touches)
inline bool comes(fcross::Asker& Q, int a, int b) {
  P3 p; Q.brushed = false; if (Q.pierced(a, b, p) || Q.pierced(b, a, p) || Q.brushed) return true; const fcross::Asked &A = Q.at(a), &B = Q.at(b);
  if (A.n.a >= 0 && B.n.a >= 0 && Q.noneLeft(a, b)) return false; const Ssi R = surfSurf(A.P, B.P, Q.shared(a, b), Q.tol); if (R.same) return true;
  for (const SsiCurve& c : R.c) for (int i = 0; i < 17; ++i) { p = c.c.eval(c.t0 + (c.t1 - c.t0) * i / 16); if (A.D.where(p, A.lim) >= 0 && B.D.where(p, B.lim) >= 0) return true; }
  for (const auto* l : {&R.nodes, &R.touch}) for (const P3& x : *l) if (A.D.where(x, A.lim) >= 0 && B.D.where(x, B.lim) >= 0) return true; return false; }

// put together without a Boolean, or false and why not
inline bool joined(const Solid& S, const std::vector<Solid>& holes, Solid& R, std::string& why) {
  auto no = [&](const char* m) { why = m; return false; }; R = S; std::vector<int> from(S.f.size(), 0); if (S.f.size() < 3) return no("no two ends"); const size_t end = S.f.size() - 2; double size = boxOf(S).size(), tol = S.tol > 0 ? S.tol : 1e-7 * size;
  for (size_t k = 0; k < 2; ++k) if (S.f[end + k].s.kind != Surf::Plane || S.f[end + k].rings.size() != 1) return no("no two ends");
  auto out = [](const Face& f) { return f.flip ? f.s.f.z * -1 : f.s.f.z; };
  for (size_t i = 0; i < holes.size(); ++i) { const Solid& H = holes[i]; if (H.f.size() < 3) return no("a hole without two ends"); const int nv = (int)R.v.size(), ne = (int)R.e.size(); tol = std::max(tol, H.tol); int cap[2] = {-1, -1};
    for (size_t k = 0; k < 2; ++k) { const Face& c = H.f[H.f.size() - 2 + k]; if (c.s.kind != Surf::Plane || c.rings.size() != 1) return no("a hole without two ends"); for (size_t j = 0; j < 2; ++j) { const Face& o = S.f[end + j]; bool in = cap[j] < 0 && dot(out(o), out(c)) > 0; for (const Half& h : c.rings[0].h) { const Edge& e = H.e[(size_t)h.e]; for (int q = 0; q < 4 && in; ++q) in = std::fabs(dot(e.c.eval(e.t0 + (e.t1 - e.t0) * q / 4) - o.s.f.o, o.s.f.z)) <= tol; } if (in) { cap[j] = (int)k; break; } } }
    if (cap[0] < 0 || cap[1] < 0) return no("the ends of a hole are not in the ends");
    R.v.insert(R.v.end(), H.v.begin(), H.v.end()); for (Edge e : H.e) { e.v0 += nv; e.v1 += nv; R.e.push_back(std::move(e)); }
    auto turned = [&](Ring r) { if (r.pole >= 0) r.pole += nv; std::reverse(r.h.begin(), r.h.end()); for (Half& h : r.h) { h.e += ne; h.rev = !h.rev; } return r; };
    for (size_t f = 0; f + 2 < H.f.size(); ++f) { Face g = H.f[f]; g.flip = !g.flip; for (Ring& r : g.rings) r = turned(r); R.f.push_back(std::move(g)); from.push_back((int)i + 1); }
    for (size_t j = 0; j < 2; ++j) R.f[end + j].rings.push_back(turned(H.f[H.f.size() - 2 + (size_t)cap[j]].rings[0])); }
  R.tol = tol; try { fcross::Asker Q(R); Hulls X(R, Q); for (int a = 0; a < (int)R.f.size(); ++a) for (int b = std::max(a + 1, (int)S.f.size()); b < (int)R.f.size(); ++b) { if (from[(size_t)a] == from[(size_t)b] || a == (int)end || a == (int)end + 1 || !Q.fbx[(size_t)a].meets(Q.fbx[(size_t)b])) continue; if (!X.apart(a, b) && comes(Q, a, b)) return no("a hole comes to another wall"); }
      for (int a : {(int)end, (int)end + 1}) for (int b = 0; b < (int)R.f.size(); ++b) { P3 p; if (b != a && from[(size_t)b] && Q.fbx[(size_t)a].meets(Q.fbx[(size_t)b]) && !X.apart(b, a, true) && Q.crossed(a, b, p)) return no("a hole goes through an end"); } } catch (const FastError&) { return no("not to be told"); }
  return true; }
}  // namespace fholed

inline Solid hollowed(const Solid& S, const std::vector<Solid>& holes, bool check = true, HoledReport* report = nullptr) {
  HoledReport rep; Solid R; if (holes.empty()) return S; rep.joined = fholed::joined(S, holes, R, rep.why); std::string bad; if (rep.joined && !fastCheck(R, &bad)) { rep.joined = false; rep.why = bad; }
  if (!rep.joined) { R = S; Options o; o.merge = 0; o.check = check; for (const Solid& H : holes) R = fastBoolean(R, H, Op::Difference, o); } if (report) *report = rep; return R; }

namespace fholed {
// made: a part, with its own fastCheck (true) or without. First without, for that of the whole looks at the same faces and edges; anything that is found then is asked again the long way, so that what is said is said of the part
template <class F> inline Solid whole(size_t holes, bool check, HoledReport* report, F made) {
  if (check && holes) { try { const Solid S = made(0, false); std::vector<Solid> H; for (size_t i = 1; i <= holes; ++i) H.push_back(made(i, false)); HoledReport rep; Solid R; if ((rep.joined = joined(S, H, R, rep.why)) && fastCheck(R)) { if (report) *report = rep; return R; } } catch (const FastError&) {} }
  const Solid S = made(0, true); std::vector<Solid> H; for (size_t i = 1; i <= holes; ++i) H.push_back(made(i, true)); return hollowed(S, H, check, report); }
}  // namespace fholed

inline Solid fastLoftHoled(const std::vector<Path>& outside, const std::vector<std::vector<Path>>& holes, const LoftOptions& opt = {}, HoledReport* report = nullptr) {
  for (const auto& h : holes) if (h.size() != outside.size()) throw FastError("sections", "a hole with another number of sections than the outside");
  return fholed::whole(holes.size(), opt.check, report, [&](size_t i, bool check) { LoftOptions o = opt; o.later = !check; return fastLoft(i ? holes[i - 1] : outside, o); }); }

inline Solid fastSweepHoled(const Path& rail, const Path& outside, const std::vector<Path>& holes, const SweepOptions& opt = {}, HoledReport* report = nullptr) {
  return fholed::whole(holes.size(), opt.check, report, [&](size_t i, bool check) { SweepOptions o = opt; o.check = opt.check && check; return fastSweep1(rail, i ? holes[i - 1] : outside, o); }); }

}  // namespace fb
