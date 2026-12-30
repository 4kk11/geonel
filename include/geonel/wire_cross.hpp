// fast/fb_wire_cross.hpp — where curves meet, each other and themselves, and what is cut there (Rhino: Intersect, IntersectSelf, Split, Trim,
// SubCrv, DeleteSubCrv, ExtractSubCrv of curves).
//
// A place on a Path is one number u: i + k is the share k (0 .. 1) of its piece i, as the path runs. A closed path goes on over its start.
//
//   wireAt(path, u, &d)                 the point (d: the derivative by u).   wireFoot(path, p, &d): the place nearest to p
//   crossWires(a, b, options)           every place where they come within tol of one another, once: a point, or a stretch they have in common
//                                       (overlap: from u0 to u1 on a, from v0 to v1 on b; v1 < v0 where they run against each other).
//                                       options.along: as seen in that direction (Rhino: apparent intersections)
//   crossSelf(a, options)               the same of a path with itself, u < v. Corners and the point where it closes are none; where it turns back and
//                                       runs over itself (a spike: out and home the same way), that is a stretch, from u at its foot to the tip
//                                       (both want paths without chains: plainWire)
//   wirePart(path, a, b)                from a to b; on a closed path b < a goes over its start (and a == b: all of it, from there)
//   splitWire(path, places)             cut there: the parts in the order of the path. trimWire(path, places, away): cut there, and the parts
//                                       that hold a place of `away` are left out; what still hangs together stays one curve
//
// How. Every piece as rational Bezier arcs, halved until two of them either cross at an angle that no two directions of theirs undercut (then
// they meet once: Newton on the curves themselves), or are so flat that the distance along one is convex (then the stretch within tol is found by
// halving), or lie on one another at more places than two such arcs can meet (then the stretch they share). Places that belong together - all
// between them within tol - become one, so that a touching is one point however flat it is. A stretch is told from a flat touching by its ends:
// it runs from a joint or an end of one of the curves to another; a touching comes and goes by itself.
#pragma once
#include "fb_wire.hpp"
#include <map>
#include <queue>
#include <tuple>

namespace fb {

struct CrossOptions { double tol = 0; P3 along{}; };                                        // tol 0: 1e-6 of the size of what is given
struct WireCross { double u0 = 0, u1 = 0, v0 = 0, v1 = 0; P3 p, q; double gap = 0; bool overlap = false; bool touch = false; };  // p on a at u0, q on b at v0. touch: they run the same way there

// ---- places
inline double wireLocal(const Strand& s, double k) { return s.rev ? s.t1 - k * (s.t1 - s.t0) : s.t0 + k * (s.t1 - s.t0); }
inline double wireShare(const Strand& s, double t) { const double k = (t - s.t0) / (s.t1 - s.t0); return std::min(1.0, std::max(0.0, s.rev ? 1 - k : k)); }
inline size_t wirePiece(const Path& p, double u) { return std::min(p.size() - 1, (size_t)std::max(0.0, std::floor(u))); }
inline P3 wireAt(const Path& p, double u, P3* d = nullptr) { const size_t i = wirePiece(p, u); const Strand& s = p[i]; const P3 x = s.c.eval(wireLocal(s, std::min(1.0, std::max(0.0, u - (double)i))), d); if (d) *d = *d * ((s.t1 - s.t0) * (s.rev ? -1 : 1)); return x; }
inline double wireFoot(const Path& p, const P3& x, double* d = nullptr);

namespace fwx {

struct H { P3 p; double w = 1; };                                                           // a point times its weight, and the weight
inline H operator+(const H& a, const H& b) { return {a.p + b.p, a.w + b.w}; }
inline H operator*(const H& a, double s) { return {a.p * s, a.w * s}; }
inline P3 real(const H& a) { return a.w == 1 ? a.p : a.p * (1 / a.w); }

// a rational Bezier arc of a piece of a path: from t = a to b of its curve
struct Arc { std::vector<H> h; size_t i = 0; double a = 0, b = 1; bool cone = false, r0 = true, r1 = true; };  // cone: a and b are angles. r0, r1: its ends are knots or joints
// a part of one of them, x0 .. x1 of it, and what is known of it
struct Bit { std::vector<H> h; std::vector<P3> p; int arc = 0; double x0 = 0, x1 = 1; Box box; P3 way; double open = 0, sag = 0, len = 0, turn = 0; };  // way: its chord. open: how far (radians) its legs turn away from that. turn: all its turning

inline double at(const Arc& A, double x) { if (x <= 0) return A.a; if (x >= 1) return A.b; if (!A.cone) return A.a + x * (A.b - A.a); const double h = 0.25 * (A.b - A.a); return 0.5 * (A.a + A.b) + 2 * std::atan(std::tan(h) * (2 * x - 1)); }

inline double lean(const P3& a, const P3& b) { return std::atan2(norm(cross(a, b)), dot(a, b)); }  // the angle between two directions
inline double toSegment(const P3& p, const P3& a, const P3& d, double dd) { const double f = dd > 0 ? std::min(1.0, std::max(0.0, dot(p - a, d) / dd)) : 0; return dist(p, a + d * f); }

inline void look(Bit& B) {
  B.p.clear(); B.box = Box(); for (const H& q : B.h) { B.p.push_back(real(q)); B.box.add(B.p.back()); } const size_t n = B.p.size(); B.way = B.p[n - 1] - B.p[0]; B.len = norm(B.way); const double dd = dot(B.way, B.way); B.sag = B.open = B.turn = 0; const double big = B.box.size();
  for (size_t i = 1; i + 1 < n; ++i) B.sag = std::max(B.sag, toSegment(B.p[i], B.p[0], B.way, dd)); P3 l; bool had = false; for (size_t i = 0; i + 1 < n; ++i) { const P3 d = B.p[i + 1] - B.p[i]; if (!(norm(d) > 1e-13 * big)) continue; B.open = std::max(B.open, B.len > 0 ? lean(B.way, d) : PI); if (had) B.turn += lean(l, d); l = d; had = true; } }
inline void halve(const Bit& B, Bit& L, Bit& R) { std::vector<H> q = B.h; const size_t n = q.size(); L.h.resize(n); R.h.resize(n); for (size_t r = 0; r < n; ++r) { L.h[r] = q[0]; R.h[n - 1 - r] = q[n - 1 - r]; for (size_t i = 0; i + 1 + r < n; ++i) q[i] = (q[i] + q[i + 1]) * 0.5; } L.arc = R.arc = B.arc; const double m = 0.5 * (B.x0 + B.x1); L.x0 = B.x0; L.x1 = R.x0 = m; R.x1 = B.x1; look(L); look(R); }
inline Bit whole(const Arc& A, int k) { Bit B; B.h = A.h; B.arc = k; look(B); return B; }

// a piece as arcs, each short enough to turn by less than half a radian to either side of its chord: on such an arc a distance has few least places
inline void arcsOf(const Strand& s, size_t i, const P3& along, std::vector<Arc>& out) {
  const Curve& c = s.c; const P3 n = norm(along) > 0 ? unit(along) : P3{}; auto drop = [&](Arc& A) { for (H& q : A.h) q.p = q.p - n * dot(q.p, n); };
  typedef std::function<Arc(double, double)> Make; std::function<void(const Make&, double, double, bool, bool, int)> fine = [&](const Make& make, double a, double b, bool r0, bool r1, int deep) { Arc A = make(a, b); drop(A); A.r0 = r0; A.r1 = r1; if (deep < 12 && whole(A, 0).open > 0.5) { const double m = 0.5 * (a + b); fine(make, a, m, r0, false, deep + 1); fine(make, m, b, false, r1, deep + 1); return; } out.push_back(A); };
  if (c.kind == Curve::Line) { Arc A; A.i = i; A.a = s.t0; A.b = s.t1; A.h = {{c.eval(s.t0), 1}, {c.eval(s.t1), 1}}; drop(A); out.push_back(A); }
  else if (c.kind == Curve::Circle || c.kind == Curve::Ellipse) { const int k = std::max(1, (int)std::ceil((s.t1 - s.t0) / (0.25 * PI) - 1e-9)); auto make = [&](double a, double b) { Arc A; A.i = i; A.a = a; A.b = b; A.cone = true; const double m = 0.5 * (a + b), w = std::cos(0.5 * (b - a)); A.h = {{c.eval(a), 1}, {c.f.o * w + c.f.x * (c.r * std::cos(m)) + c.f.y * (c.r2 * std::sin(m)), w}, {c.eval(b), 1}}; return A; };
    for (int j = 0; j < k; ++j) fine(make, j ? s.t0 + (s.t1 - s.t0) * j / k : s.t0, j + 1 < k ? s.t0 + (s.t1 - s.t0) * (j + 1) / k : s.t1, j == 0, j + 1 == k, 0); }
  else if (c.kind == Curve::BSpline) { const Knots& k = c.k; const int d = k.deg; const double all = k.hi() - k.lo(); for (int j = d; j < k.count(); ++j) { const double lo = k.t[(size_t)j], hi = k.t[(size_t)j + 1]; if (!(hi > lo)) continue; const double t0 = std::max(lo, s.t0), t1 = std::min(hi, s.t1); if (!(t1 - t0 > 1e-12 * all)) continue;
      auto make = [&](double a, double b) { Arc A; A.i = i; A.a = a; A.b = b; for (int m = 0; m <= d; ++m) { H q[26]; for (int r = 0; r <= d; ++r) { const size_t z = (size_t)(j - d + r); const double w = c.w.empty() ? 1 : c.w[z]; q[r] = {c.cp[z] * w, w}; }  // the polar form at d - m times a and m times b
        for (int r = 1; r <= d; ++r) { const double x = r <= d - m ? a : b; for (int z = d; z >= r; --z) { const double x0 = k.t[(size_t)(j - d + z)], x1 = k.t[(size_t)(j + 1 + z - r)], f = (x - x0) / (x1 - x0); q[z] = q[z - 1] * (1 - f) + q[z] * f; } } A.h.push_back(q[d]); } return A; }; fine(make, t0, t1, true, true, 0); } }
  else throw FastError("input", "a curve of this kind has to be made a B-spline first"); }
inline H value(const std::vector<H>& h, double x) { H q[26]; const size_t n = h.size(); for (size_t i = 0; i < n; ++i) q[i] = h[i]; for (size_t r = 1; r < n; ++r) for (size_t i = 0; i + r < n; ++i) q[i] = q[i] * (1 - x) + q[i + 1] * x; return q[0]; }

inline double toBox(const Box& b, const P3& p) { const double x = std::max({b.lo.x - p.x, p.x - b.hi.x, 0.0}), y = std::max({b.lo.y - p.y, p.y - b.hi.y, 0.0}), z = std::max({b.lo.z - p.z, p.z - b.hi.z, 0.0}); return std::sqrt(x * x + y * y + z * z); }

// what two paths have in common, as it is found: from u0 to u1 on the one, v0 at u0 and v1 at u1 on the other; the nearest place (u, v), d apart
// same: a stretch that was found as such. part: the pieces it was put together from (u0, u1, v0, v1), where it is more than one
struct Hit { double u0, u1, v0, v1, u, v, d; bool same; std::vector<std::array<double, 4>> part;
  void move(double du, double dv) { u0 += du; u1 += du; u += du; v0 += dv; v1 += dv; v += dv; for (auto& p : part) { p[0] += du; p[1] += du; p[2] += dv; p[3] += dv; } }
  // where on the one (first: on the second) what belongs to a place of the other can be
  void range(double x, bool first, double& lo, double& hi) const { const double e = 1e-6; bool any = false; const size_t a = first ? 0 : 2, b = first ? 2 : 0; for (const auto& p : part) if (x >= std::min(p[a], p[a + 1]) - e && x <= std::max(p[a], p[a + 1]) + e) { const double y = std::min(p[b], p[b + 1]), z = std::max(p[b], p[b + 1]); lo = any ? std::min(lo, y) : y; hi = any ? std::max(hi, z) : z; any = true; } if (!any) { lo = first ? std::min(v0, v1) : u0; hi = first ? std::max(v0, v1) : u1; } } };

struct Finder {
  const Path &A, &B; const bool self; P3 along; double tol = 0, size = 0; bool ca, cb; std::vector<Arc> a, b; std::vector<Box> xa, xb; std::vector<std::array<double, 2>> ra, rb; std::vector<size_t> fa, fb; std::vector<Hit> hits; size_t spent = 0;  // fa, fb: where the arcs of each piece begin
  Finder(const Path& p, const Path& q, const CrossOptions& o, bool own) : A(p), B(q), self(own), along(norm(o.along) > 0 ? unit(o.along) : P3{}) {
    if (p.empty() || q.empty()) throw FastError("input", "no curve is given"); for (const Path* w : {&p, &q}) for (const Strand& s : *w) if (!(s.t1 > s.t0) || !std::isfinite(s.t1 - s.t0)) throw FastError("input", "a curve of no range");
    for (size_t i = 0; i < p.size(); ++i) arcsOf(p[i], i, along, a); if (!own) for (size_t i = 0; i < q.size(); ++i) arcsOf(q[i], i, along, b); Box x; for (const auto* l : {&a, &b}) for (const Arc& r : *l) { Box y; for (const H& h : r.h) { const P3 z = real(h); if (!(std::fabs(z.x) < 1e100 && std::fabs(z.y) < 1e100 && std::fabs(z.z) < 1e100)) throw FastError("input", "a point that is no number, or out of all bounds"); x.add(z); y.add(z); } (l == &a ? xa : xb).push_back(y); const double g = uAt(l == &a ? p : q, r, r.a), k = uAt(l == &a ? p : q, r, r.b); (l == &a ? ra : rb).push_back({std::min(g, k), std::max(g, k)}); }
    size = x.size(); if (!(size > 0)) throw FastError("input", "it has no length"); tol = o.tol > 0 ? o.tol : 1e-6 * size; ca = wireClosed(p); cb = wireClosed(q);
    for (int k = 0; k < 2; ++k) { const auto& l = k ? b : a; auto& f = k ? fb : fa; f.assign((k ? q : p).size() + 1, l.size()); for (size_t j = l.size(); j-- > 0;) f[l[j].i] = j; for (size_t i = f.size() - 1; i-- > 0;) f[i] = std::min(f[i], f[i + 1]); }
    if (!a.empty()) grow(ta, xa, ra, 0, a.size()); if (!b.empty()) grow(tb, xb, rb, 0, b.size());
    for (int k = 0; k < 2; ++k) { const auto& r = k && !rb.empty() ? rb : ra; auto& z = k ? sb : sa; for (const auto& x : r) z.push_back(x[0]); std::sort(z.begin(), z.end()); } }
  std::vector<double> sa, sb;  // where the arcs begin, in order: how many a stretch reaches
  // the arcs of each path in a tree of their boxes, by their order along it (each node: its box, the places it reaches, which arcs, its two halves)
  struct Node { Box b; double u0, u1; size_t lo, hi, kid[2]; };
  std::vector<Node> ta, tb;
  static size_t grow(std::vector<Node>& t, const std::vector<Box>& bx, const std::vector<std::array<double, 2>>& r, size_t lo, size_t hi) { const size_t at = t.size(); t.push_back({}); Node x; x.lo = lo; x.hi = hi; x.kid[0] = x.kid[1] = 0;
    if (hi - lo == 1) { x.b = bx[lo]; x.u0 = r[lo][0]; x.u1 = r[lo][1]; } else { const size_t m = lo + (hi - lo) / 2; x.kid[0] = grow(t, bx, r, lo, m); x.kid[1] = grow(t, bx, r, m, hi); x.b = t[x.kid[0]].b; x.b.add(t[x.kid[1]].b.lo); x.b.add(t[x.kid[1]].b.hi); x.u0 = std::min(t[x.kid[0]].u0, t[x.kid[1]].u0); x.u1 = std::max(t[x.kid[0]].u1, t[x.kid[1]].u1); }
    t[at] = x; return at; }
  size_t arcsIn(const std::vector<double>& z, double lo, double hi, double n, bool closed) const { if (hi < lo) std::swap(lo, hi); size_t c = 1; for (double k : {-n, 0.0, n}) if (k == 0 || closed) c += (size_t)(std::upper_bound(z.begin(), z.end(), hi + k) - std::lower_bound(z.begin(), z.end(), lo + k)); return c; }

  P3 flat(const P3& p) const { return p - along * dot(p, along); }
  P3 pa(double u) const { return flat(wireAt(A, u)); }
  P3 pb(double v) const { return flat(wireAt(B, v)); }
  const std::vector<Arc>& second() const { return self ? a : b; }
  static double uAt(const Path& w, const Arc& r, double t) { return (double)r.i + wireShare(w[r.i], t); }
  double uOf(const std::vector<Arc>& l, const Path& w, int k, double x) const { const Arc& r = l[(size_t)k]; return (double)r.i + wireShare(w[r.i], at(r, x)); }

  // the places nearest to one another on two pieces, begun at s and t and kept within a range of each. Newton with the second derivatives where it goes downhill, without them elsewhere
  double settle(const Strand& P, double& s, double s0, double s1, const Strand& Q, double& t, double t0, double t1) const {
    auto jet = [&](const Strand& c, double x) { fsweep::Jet j = fsweep::jet(c.c, x); j.p = flat(j.p); j.d = flat(j.d); j.dd = flat(j.dd); return j; }; fsweep::Jet x = jet(P, s), y = jet(Q, t); P3 r = x.p - y.p; double f = dot(r, r);
    for (int it = 0; it < 60 && f > 0; ++it) {
      const double g0 = dot(r, x.d), g1 = -dot(r, y.d), n0 = dot(x.d, x.d), n1 = dot(y.d, y.d), m = -dot(x.d, y.d); double h0 = n0 + dot(r, x.dd), h1 = n1 - dot(r, y.dd); if (!(h0 > 0 && h1 > 0 && h0 * h1 - m * m > 1e-10 * h0 * h1)) { h0 = n0 * (1 + 1e-12) + 1e-300; h1 = n1 * (1 + 1e-12) + 1e-300; }
      const double D = h0 * h1 - m * m; double ds = 0, dt = 0; if (D > 0) { ds = -(g0 * h1 - g1 * m) / D; dt = -(g1 * h0 - g0 * m) / D; } auto wall = [](double x0, double d, double lo, double hi) { return (x0 <= lo && d < 0) || (x0 >= hi && d > 0); }; const bool ws = wall(s, ds, s0, s1), wt = wall(t, dt, t0, t1); if (ws) { ds = 0; dt = h1 > 0 ? -g1 / h1 : 0; } if (wt) { dt = 0; ds = ws ? 0 : h0 > 0 ? -g0 / h0 : 0; }
      if (wall(s, ds, s0, s1)) ds = 0; if (wall(t, dt, t0, t1)) dt = 0; bool ok = false; double step = 0;
      // (a step cut off at an end of a range may lead uphill: then one of the two alone)
      const double way[3][2] = {{ds, dt}, {h0 > 0 ? -g0 / h0 : 0, 0}, {0, h1 > 0 ? -g1 / h1 : 0}}; for (int k = 0; k < 3 && !ok; ++k) { ds = way[k][0]; dt = way[k][1]; for (int half = 0; half < 24 && !ok; ++half, ds *= 0.5, dt *= 0.5) { const double sn = std::min(s1, std::max(s0, s + ds)), tn = std::min(t1, std::max(t0, t + dt)); const fsweep::Jet xn = jet(P, sn), yn = jet(Q, tn); const P3 q = xn.p - yn.p; const double e = dot(q, q); if (e < f) { step = std::max(std::fabs(sn - s) / (P.t1 - P.t0), std::fabs(tn - t) / (Q.t1 - Q.t0)); s = sn; t = tn; x = xn; y = yn; r = q; f = e; ok = true; } } } if (!ok || step < 1e-15) break; }
    return std::sqrt(f); }

  // the distance from a point to a path between two places of it (a little more at both ends). Where it is as near at two places, as where a curve closes: the one next to `want`.
  // Arc by arc, those first whose box is nearest; on each every place where the distance has a least value
  double away(const Path& w, const P3& p, double v0, double v1, double* where = nullptr, double want = NAN, double e = 1e-3) const {
    if (v1 < v0) std::swap(v0, v1); const auto& l = &w == &A ? a : b; const auto& bx = &w == &A ? xa : xb; const auto& range = &w == &A ? ra : rb; const auto& first = &w == &A ? fa : fb; double best = 1e300, at0 = v0; const double eps = 1e-3 * tol; auto take = [&](double d, double v) { if (d < best - eps || (d <= best + eps && (std::isnan(want) ? d < best : std::fabs(v - want) < std::fabs(at0 - want) - 1e-9))) at0 = v; best = std::min(best, d); };
    // (a little beyond the range, by e; only the pieces that the range reaches have arcs in it; they are taken nearest first, each pair once: as in the order of a sort, without sorting them all)
    const double np = (double)(first.size() - 1); const size_t i0 = (size_t)std::min(np, std::max(0.0, std::ceil(v0 - e) - 1)), i1 = (size_t)std::min(np, std::max(0.0, std::floor(v1 + e) + 1));
        // (by the tree: a node is opened when nothing is nearer, and before an arc as near: so the arcs come in the order of their distance and number, as in one heap of them all)
    const auto& tree = &w == &A ? ta : tb; const size_t k0 = first[i0], k1 = first[i1]; typedef std::tuple<double, int, size_t> Q; static thread_local std::vector<Q> o; o.clear(); const std::greater<Q> later;
    auto put = [&](size_t i) { const Node& x = tree[i]; if (x.hi <= k0 || x.lo >= k1 || x.u0 > v1 + e || x.u1 < v0 - e) return; if (x.hi - x.lo == 1) o.push_back(Q{toBox(bx[x.lo], p), 1, x.lo}); else o.push_back(Q{toBox(x.b, p), 0, i}); std::push_heap(o.begin(), o.end(), later); };
    if (!tree.empty() && k1 > k0) put(0);
    while (!o.empty()) { std::pop_heap(o.begin(), o.end(), later); const Q q = o.back(); o.pop_back(); if (std::get<0>(q) > best + eps) break; if (std::get<1>(q) == 0) { put(tree[std::get<2>(q)].kid[0]); put(tree[std::get<2>(q)].kid[1]); continue; } const size_t k = std::get<2>(q); const Arc& r = l[k]; const Strand& s = w[r.i]; const double z0 = wireLocal(s, std::max(0.0, std::min(1.0, v0 - e - (double)r.i))), z1 = wireLocal(s, std::max(0.0, std::min(1.0, v1 + e - (double)r.i))), t0 = std::max(r.a, std::min(z0, z1)), t1 = std::min(r.b, std::max(z0, z1)); if (!(t1 >= t0)) continue; const double shift = (double)r.i;
      auto far = [&](double t) { return dist(flat(s.c.eval(t)), p); }; const int n = s.c.kind == Curve::Line ? 1 : s.c.kind == Curve::BSpline ? 4 * std::max(1, s.c.k.deg) : 6; double f[128]; f[0] = 1e300; auto T = [&](int i) { return i >= n ? t1 : t0 + (t1 - t0) * i / n; }; for (int i = 0; i <= n; ++i) f[i] = far(T(i)); take(f[0], shift + wireShare(s, t0)); take(f[n], shift + wireShare(s, t1));
      for (int i = 0; i <= n; ++i) if ((i == 0 || f[i] <= f[i - 1]) && (i == n || f[i] <= f[i + 1])) { double d; const double t = under(s, T(std::max(0, i - 1)), T(std::min(n, i + 1)), p, T(i), d); take(d, shift + wireShare(s, t)); } }
    if (where) *where = at0; return best; }
  // the place of least distance next to t, between t0 and t1
  double under(const Strand& s, double t0, double t1, const P3& p, double t, double& d) const { double best = dist(flat(s.c.eval(t)), p);
    for (int it = 0; it < 40; ++it) { fsweep::Jet j = fsweep::jet(s.c, t); j.p = flat(j.p); j.d = flat(j.d); j.dd = flat(j.dd); const P3 r = j.p - p; const double g = dot(r, j.d), n = dot(j.d, j.d), h = n + dot(r, j.dd); if (!(n > 0)) break; double st = -g / (h > 0.1 * n ? h : n); bool ok = false; for (int k = 0; k < 12 && !ok; ++k, st *= 0.5) { const double x = std::min(t1, std::max(t0, t + st)), e = dist(flat(s.c.eval(x)), p); if (e < best) { ok = std::fabs(x - t) > 1e-15 * (t1 - t0); best = e; t = x; } } if (!ok) break; } d = best; return t; }

  // no point of the one within tol of one of the other: told by a direction in which they lie apart
  bool apart(const Bit& P, const Bit& Q) const {
    Box x = P.box; x.grow(tol); if (!x.meets(Q.box)) return true; auto told = [&](const P3& n) { double pl = 1e300, ph = -1e300, ql = 1e300, qh = -1e300; for (const P3& p : P.p) { const double d = dot(p, n); pl = std::min(pl, d); ph = std::max(ph, d); } for (const P3& p : Q.p) { const double d = dot(p, n); ql = std::min(ql, d); qh = std::max(qh, d); } return pl > qh + tol || ql > ph + tol; };
    const P3 m = (P.box.lo + P.box.hi - Q.box.lo - Q.box.hi) * 0.5; for (const Bit* k : {&P, &Q}) { if (!(k->len > 0)) continue; const P3 w = k->way * (1 / k->len); if (told(w)) return true; const P3 n = m - w * dot(m, w); if (norm(n) > 1e-9 * size && told(unit(n))) return true; const P3 c = cross(w, unit(P.len > 0 && Q.len > 0 ? cross(P.way, Q.way) : P3{0, 0, 1})); if (norm(c) > 0.5 && told(unit(c))) return true; }
    const P3 c = cross(P.way, Q.way); return norm(c) > 1e-9 * P.len * Q.len && told(unit(c)); }

  void put(const Bit& P, double x0, double x1, const Bit& Q, double y0, double y1, double x, double y, double d, bool same) {
    const auto& l = second(); auto U = [&](double z) { return uOf(a, A, P.arc, P.x0 + z * (P.x1 - P.x0)); }; auto V = [&](double z) { return uOf(l, B, Q.arc, Q.x0 + z * (Q.x1 - Q.x0)); }; Hit h{U(x0), U(x1), V(y0), V(y1), U(x), V(y), d, same, {}}; if (h.u1 < h.u0) { std::swap(h.u0, h.u1); std::swap(h.v0, h.v1); } hits.push_back(h);
    if (hits.size() > 200000) throw FastError("budget", "the curves meet at too many places"); }

  // where a point lies on a nearly straight bit: its share by the way along the chord
  static double along1(const Bit& P, const P3& p) { const double dd = dot(P.way, P.way); if (!(dd > 0)) return 0.5; const double f = std::min(1.0, std::max(0.0, dot(p - P.p[0], P.way) / dd)); if (P.h.size() == 2 && P.h[0].w == P.h[1].w) return f; double lo = 0, hi = 1; for (int i = 0; i < 50; ++i) { const double m = 0.5 * (lo + hi); (dot(real(value(P.h, m)) - P.p[0], P.way) < f * dd ? lo : hi) = m; } return 0.5 * (lo + hi); }

  // two bits all but straight and all but along one another: the distance from a point running along the one to the other is convex
  void flatPair(const Bit& P, const Bit& Q) {
    const P3 &a0 = P.p[0], &b0 = Q.p[0]; const double qq = dot(Q.way, Q.way); auto f = [&](double x) { return toSegment(a0 + P.way * x, b0, Q.way, qq); }; double lo = 0, hi = 1; const double G = 0.6180339887498949; for (int i = 0; i < 70; ++i) { const double x = hi - G * (hi - lo), y = lo + G * (hi - lo); if (f(x) <= f(y)) hi = y; else lo = x; } double m = 0.5 * (lo + hi); for (double x : {0.0, 1.0}) if (f(x) < f(m)) m = x; const double lim = tol; if (f(m) > lim) return;
    auto edge = [&](double in, double out) { if (f(out) <= lim) return out; for (int i = 0; i < 60; ++i) { const double z = 0.5 * (in + out); (f(z) <= lim ? in : out) = z; } return in; }; const double x0 = edge(m, 0), x1 = edge(m, 1); auto X = [&](double x) { return along1(P, a0 + P.way * x); }; auto Y = [&](double x) { return along1(Q, a0 + P.way * x); }; put(P, X(x0), X(x1), Q, Y(x0), Y(x1), X(m), Y(m), f(m), false); }

  // do they lie on one another? Then the stretch they share goes from an end of one of them to another
  bool lies(const Bit& P, const Bit& Q) {
    const auto& l = second(); const Arc &ra = a[(size_t)P.arc], &rb = l[(size_t)Q.arc]; const Strand &S = A[ra.i], &T = B[rb.i]; const double s0 = at(ra, P.x0), s1 = at(ra, P.x1), t0 = at(rb, Q.x0), t1 = at(rb, Q.x1), near = 0.9 * tol; double most = 0, lo = 1e300, hi = -1e300; if (!(s1 > s0 && t1 > t0)) return false;
    auto on = [&](const Strand& W, double w0, double w1, const P3& p, double& w) { double d, best = 1e300, z = w0; for (int i = 0; i <= 4; ++i) { const double t = i == 4 ? w1 : w0 + (w1 - w0) * i / 4, e = dist(flat(W.c.eval(t)), p); if (e < best) { best = e; z = t; } } w = under(W, w0, w1, p, z, d); if (d > near) return false; most = std::max(most, d); return true; }; auto take = [&](double s) { lo = std::min(lo, s); hi = std::max(hi, s); }; double w; int n = 0; for (double s : {s0, s1}) if (on(T, t0, t1, flat(S.c.eval(s)), w)) { take(s); ++n; } for (double t : {t0, t1}) if (on(S, s0, s1, flat(T.c.eval(t)), w)) { take(w); ++n; } if (n < 2) return false;
    if (dist(flat(S.c.eval(lo)), flat(S.c.eval(hi))) <= 8 * tol) return false; const int k = (int)std::min<size_t>(24, 2 * (P.h.size() + Q.h.size())); for (int i = 1; i < k; ++i) if (!on(T, t0, t1, flat(S.c.eval(lo + (hi - lo) * i / k)), w)) return false;
    double v0, v1, m; on(T, t0, t1, flat(S.c.eval(lo)), v0); on(T, t0, t1, flat(S.c.eval(hi)), v1); on(T, t0, t1, flat(S.c.eval(0.5 * (lo + hi))), m); auto U = [&](double s) { return (double)ra.i + wireShare(S, s); }; auto V = [&](double t) { return (double)rb.i + wireShare(T, t); }; Hit h{U(lo), U(hi), V(v0), V(v1), U(0.5 * (lo + hi)), V(m), dist(flat(S.c.eval(0.5 * (lo + hi))), flat(T.c.eval(m))), most <= 0.1 * tol, {}}; if (h.u1 < h.u0) { std::swap(h.u0, h.u1); std::swap(h.v0, h.v1); } hits.push_back(h); return true; }

  void meet(const Bit& P, const Bit& Q, int depth) {
    if (++spent > 20000000) throw FastError("budget", "the curves run too close to one another for too long"); if (apart(P, Q)) return; const double sum = P.open + Q.open; double th = lean(P.way, Q.way); th = std::min(th, PI - th);
    if (sum < 0.6 && P.len > 0 && Q.len > 0) {
      if (th > sum + 1e-9 && std::sin(th - sum) * std::max(P.len, Q.len) > 0.01 * tol) {  // they cross at an angle, whatever part of them it is: one place at most
        const auto& l = second(); const Arc &ra = a[(size_t)P.arc], &rb = l[(size_t)Q.arc]; const double s0 = at(ra, P.x0), s1 = at(ra, P.x1), t0 = at(rb, Q.x0), t1 = at(rb, Q.x1); double s = 0.5 * (s0 + s1), t = 0.5 * (t0 + t1); const double d = settle(A[ra.i], s, s0, s1, B[rb.i], t, t0, t1); if (d <= tol) { const double u = (double)ra.i + wireShare(A[ra.i], s), v = (double)rb.i + wireShare(B[rb.i], t); hits.push_back({u, u, v, v, u, v, d, false, {}}); if (hits.size() > 200000) throw FastError("budget", "the curves meet at too many places"); } return; }
      if (P.sag + Q.sag > 0.1 * tol && lies(P, Q)) return; }
    if ((P.sag + Q.sag <= 0.1 * tol && P.open < 1.5 && Q.open < 1.5) || std::max(P.box.size(), Q.box.size()) <= 0.2 * tol || depth > 90) return flatPair(P, Q);
    // the one that bends more is halved, both where they are alike
    const double p = P.sag + 1e-3 * P.box.size(), q = Q.sag + 1e-3 * Q.box.size(); const bool hp = p >= 0.3 * q, hq = q >= 0.3 * p; Bit L[2], R[2]; if (hp) halve(P, L[0], L[1]); if (hq) halve(Q, R[0], R[1]);
    for (int i = 0; i < (hp ? 2 : 1); ++i) for (int j = 0; j < (hq ? 2 : 1); ++j) meet(hp ? L[i] : P, hq ? R[j] : Q, depth + 1); }

  // ---- a curve with itself: one that turns by less than half a circle in all does not come back
  static constexpr double BACK = 3.0;
  void own(const Bit& P, int depth) { if (P.turn < BACK || depth > 60) return; Bit L, R; halve(P, L, R); own(L, depth + 1); own(R, depth + 1); joint(L, R, depth + 1); }
  static double corner(const Bit& L, const Bit& R) { const double e = 1e-13 * (L.box.size() + R.box.size()); P3 x, y; for (size_t i = L.p.size() - 1; i > 0; --i) { x = L.p[i] - L.p[i - 1]; if (norm(x) > e) break; } for (size_t i = 0; i + 1 < R.p.size(); ++i) { y = R.p[i + 1] - R.p[i]; if (norm(y) > e) break; } return lean(x, y); }
  void joint(const Bit& L, const Bit& R, int depth) { if (L.turn + R.turn + corner(L, R) < BACK || (L.box.size() <= tol && R.box.size() <= tol) || depth > 90) return; Bit l[2], r[2]; halve(L, l[0], l[1]); halve(R, r[0], r[1]); meet(l[0], r[0], 0); meet(l[0], r[1], 0); meet(l[1], r[1], 0); joint(l[1], r[0], depth + 1); }

  void find() {
    std::vector<Bit> p, q; for (size_t i = 0; i < a.size(); ++i) p.push_back(whole(a[i], (int)i)); if (self) { const int n = (int)p.size(); for (const Bit& x : p) own(x, 0); std::vector<Box> bx; for (const Bit& x : p) bx.push_back(x.box); Bvh T; T.build(bx);
      for (int i = 0; i < n; ++i) { Box w = bx[(size_t)i]; w.grow(tol); T.query(w, [&](int j) { if (j <= i) return; const bool next = j == i + 1, over = ca && i == 0 && j == n - 1; if (next && over) { Bit l[2], r[2]; halve(p[0], l[0], l[1]); halve(p[1], r[0], r[1]); meet(l[0], r[0], 0); meet(l[1], r[1], 0); joint(l[1], r[0], 0); std::swap(l[0], r[0]); std::swap(l[1], r[1]); joint(l[1], r[0], 0); } else if (next) joint(p[(size_t)i], p[(size_t)j], 0); else if (over) joint(p[(size_t)j], p[(size_t)i], 0); else meet(p[(size_t)i], p[(size_t)j], 0); }); }
      for (Hit& h : hits) if (h.u > h.v) { std::swap(h.u, h.v); std::swap(h.u0, h.v0); std::swap(h.u1, h.v1); if (h.u1 < h.u0) { std::swap(h.u0, h.u1); std::swap(h.v0, h.v1); } } return; }
    std::vector<Box> bx; for (size_t i = 0; i < b.size(); ++i) { q.push_back(whole(b[i], (int)i)); bx.push_back(q.back().box); } Bvh T; T.build(bx); for (const Bit& x : p) { Box w = x.box; w.grow(tol); T.query(w, [&](int j) { meet(x, q[(size_t)j], 0); }); } }

  // ---- what belongs together
  static double wrap(double d, double n, bool closed) { return closed ? d - n * std::round(d / n) : d; }
  double inside(double u, double n, bool closed) const { if (!closed) return std::min(n, std::max(0.0, u)); u -= n * std::floor(u / n); return u >= n ? 0 : u; }
  // the place on the second path that belongs to u on the first, within what a hit says of it (over the start of a closed one too)
  double partner(const Hit& h, double u, double& v) const {
    const double na = (double)A.size(), nb = (double)B.size(); double lo, hi; h.range(u, true, lo, hi); const double want = h.u1 > h.u0 ? h.v0 + (h.v1 - h.v0) * (u - h.u0) / (h.u1 - h.u0) : h.v; const P3 p = pa(inside(u, na, ca)); double best = 1e300; v = h.v;
    for (double k : {-nb, 0.0, nb}) { if ((k != 0 && !cb) || hi + k < 0 || lo + k > nb) continue; double w; const double d = away(B, p, std::max(0.0, lo + k), std::min(nb, hi + k), &w, want + k); if (d < best - 1e-3 * tol || (d < best + 1e-3 * tol && std::fabs(w - k - want) < std::fabs(v - want) - 1e-9)) { v = w - k; } best = std::min(best, d); } return best; }
  // all between two hits within tol? y is moved by whole rounds to where it goes on from x
  bool together(const Hit& x, Hit& y) const {
    const double na = (double)A.size(), nb = (double)B.size(); for (double ku : {0.0, -na, na}) { if (ku != 0 && !ca) continue; for (double kv : {0.0, -nb, nb}) { if (kv != 0 && !cb) continue; Hit z = y; z.move(ku, kv); double u0, v0, u1, v1;
      if (z.u0 > x.u1) { u0 = x.u1; v0 = x.v1; u1 = z.u0; v1 = z.v0; } else if (z.u1 < x.u0) { u0 = x.u0; v0 = x.v0; u1 = z.u1; v1 = z.v1; } else { u0 = u1 = 0.5 * (std::max(x.u0, z.u0) + std::min(x.u1, z.u1)); partner(x, u0, v0); partner(z, u1, v1); }
      if (std::fabs(u1 - u0) > (ca ? 0.5 * na : na) || std::fabs(v1 - v0) > (cb ? 0.5 * nb : nb)) continue; if (joined(u0, v0, u1, v1)) { y = z; return true; } } } return false; }
  // the places 1 .. n - 1 at uneven steps (i times the golden ratio, less its whole part), in their order along the stretch: the same for every n, so kept
  mutable std::map<int, std::vector<int>> kept;
  const std::vector<int>& steps(int n) const { auto it = kept.find(n); if (it != kept.end()) return it->second; std::vector<std::pair<double, int>> o; for (int i = 1; i < n; ++i) o.push_back({i * 0.6180339887498949 - std::floor(i * 0.6180339887498949), i}); std::sort(o.begin(), o.end());
    std::vector<int>& r = kept[n]; for (const auto& x : o) r.push_back(x.second); return r; }
  bool joined(double u0, double v0, double u1, double v1) const {
    const double na = (double)A.size(), nb = (double)B.size(); auto off = [&](const Path& w, double n, bool c, const P3& p, double x, double y, double& at) { double d = 1e300; if (x > y) std::swap(x, y); for (double k : {-n, 0.0, n}) { if ((k != 0 && !c) || y + k < 0 || x + k > n) continue; double z; const double e = away(w, p, std::max(0.0, x + k), std::min(n, y + k), &z); if (e < d) { d = e; at = z - k; } } return d; };
    if (self) for (double k : {-na, 0.0, na}) if ((k == 0 || ca) && std::max(u0, u1) + k >= std::min(v0, v1) && std::max(v0, v1) >= std::min(u0, u1) + k) return false;  // (there it would only be compared with itself)
    // (at uneven steps: a zigzag meets another at every even one)
    // (and 2 for each arc on the way on both: a little loop within a piece of many knots goes between the places otherwise)
    const int n = 8 + 2 * (int)std::ceil(std::fabs(u1 - u0) + std::fabs(v1 - v0)) + 2 * (int)std::min<size_t>(100000, arcsIn(sa, u0, u1, na, ca) + arcsIn(sb, v0, v1, nb, cb)); typedef std::array<double, 3> Z;
    // and what is nearest goes one way along both, as from (u0, v0) to (u1, v1): else the two are not one stretch, but places where it comes by again (as a curve
    // that crosses itself does with its copy: (u, v) and (v, u), and all between them on both). The places are looked at in their order along it, each with the one
    // before (so that one that goes back ends it there), at uneven steps (a zigzag meets another at every even one)
    auto back = [&](const Z& x, const Z& y, size_t c, double from, double to, const Path& w, double m, bool closed) { return (y[c] - x[c]) * (to >= from ? 1 : -1) < 0 && dist(flat(wireAt(w, inside(x[c], m, closed))), flat(wireAt(w, inside(y[c], m, closed)))) > 2 * tol; };
    auto apart = [&](const Z& x, const Z& y) { return back(x, y, 1, u0, u1, A, na, ca) || back(x, y, 2, v0, v1, B, nb, cb); };
    auto look = [&](int i, Z& z) { const double f = i == 0 ? 0 : i == n ? 1 : i * 0.6180339887498949 - std::floor(i * 0.6180339887498949); const P3 p = pa(inside(u0 + (u1 - u0) * f, na, ca)), q = pb(inside(v0 + (v1 - v0) * f, nb, cb)); if (dist(p, q) <= tol) return 0; double wa = 0, wb = 0; if (off(B, nb, cb, p, v0, v1, wb) > 1.05 * tol || off(A, na, ca, q, u0, u1, wa) > 1.05 * tol) return -1; z = {f, wa, wb}; return 1; };
    const std::vector<int>& order = steps(n);
    Z last; { std::vector<Z> e{{0, u0, v0}}; Z z; const int k = look(0, z); if (k < 0) return false; if (k) e.push_back(z); std::sort(e.begin(), e.end()); if (e.size() > 1 && apart(e[0], e[1])) return false; last = e.back(); }
    for (const int i : order) { Z z; const int k = look(i, z); if (k < 0) return false; if (k) { if (apart(last, z)) return false; last = z; } }
    { std::vector<Z> e{{1, u1, v1}}; Z z; const int k = look(n, z); if (k < 0) return false; if (k) e.push_back(z); std::sort(e.begin(), e.end()); if (apart(last, e[0]) || (e.size() > 1 && apart(e[0], e[1]))) return false; } return true; }
  // for a curve with itself: is this only the neighbourhood of one point of it (a corner, a sharp turn, the point where it closes)?
  bool near1(const Hit& h) const { const double n = (double)A.size(); double u = h.u, d = h.v - h.u; if (ca && d > 0.5 * n) { u = h.v; d = n - d; } double s = 0; P3 l = pa(inside(u, n, ca)); for (int i = 1; i <= 32; ++i) { const P3 q = pa(inside(u + d * i / 32, n, ca)); s += dist(l, q); l = q; } if (s <= 4 * tol) return true; const double m = u + 0.5 * d; if (h.u1 - h.u0 > 0 && h.same) return false;
    for (int i = 1; i <= 16; ++i) { const double f = 0.5 * d * i / 16; double e = dist(pa(inside(m - f, n, ca)), pa(inside(m + f, n, ca))); if (e > tol) { const double lo = m, hi = u + d; e = 1e300; for (double k : {-n, 0.0, n}) { if (k != 0 && !ca) continue; if (hi + k < 0 || lo + k > n) continue; e = std::min(e, away(A, pa(inside(m - f, n, ca)), std::max(0.0, lo + k), std::min(n, hi + k), nullptr, NAN, 0)); } if (e > 2 * tol) return false; } } return true; }

  // (those further back than a few are tried too where they reach to one another along the first path: many places between them where it comes by again
  // must not keep apart what is one stretch)
  bool touches(const Hit& x, const Hit& y) const { const double na = (double)A.size(), e = 1e-6; for (double k : {-na, 0.0, na}) if ((k == 0 || ca) && y.u0 + k <= x.u1 + e && y.u1 + k >= x.u0 - e) return true; return false; }
  // all of a path between x and x - d within 2 tol of p: one place, not two where the path comes by again (a little loop of it)
  bool by(const Path& w, double n, bool closed, double x, double d, const P3& p) const { for (int i = 1; i < 8; ++i) if (dist(flat(wireAt(w, inside(x - d * i / 8, n, closed))), flat(p)) > 2 * tol) return false; return true; }
  std::vector<WireCross> gather() {
    if (self) { std::vector<Hit> k; for (const Hit& h : hits) if (!near1(h)) k.push_back(h); hits = k; } std::sort(hits.begin(), hits.end(), [](const Hit& x, const Hit& y) { return x.u0 != y.u0 ? x.u0 < y.u0 : x.v0 < y.v0; });
    // neighbours along the first path become one, again and again until nothing changes
    std::vector<Hit> g; for (const Hit& h : hits) { bool in = false; for (size_t k = g.size(); k-- > 0 && !in;) { if (g.size() - k > 24 && !touches(g[k], h)) continue; Hit z = h; if (together(g[k], z)) { join(g[k], z); in = true; } } if (!in) g.push_back(h); }
    for (bool more = true; more;) { more = false; for (size_t i = 0; i < g.size() && !more; ++i) for (size_t j = i + 1; j < g.size() && !more; ++j) { if (dist(pa(g[i].u0), pa(g[j].u0)) > size) continue; if (j > i + 24 && !(ca && i < 24 && j + 24 > g.size()) && !touches(g[i], g[j])) continue; Hit z = g[j]; if (together(g[i], z)) { join(g[i], z); g.erase(g.begin() + (long long)j); more = true; } } }
    std::vector<WireCross> r; for (const Hit& h : g) say(h, r); std::vector<WireCross> o; for (const WireCross& x : r) { bool twice = false; for (WireCross& y : o) { if (x.overlap || y.overlap) { if (x.overlap != y.overlap) { const WireCross &l = x.overlap ? x : y, &p = x.overlap ? y : x; for (int e = 0; e < 2 && !twice; ++e) if (dist(pa(e ? l.u1 : l.u0), pa(p.u0)) <= 4 * tol && std::fabs(wrap((e ? l.u1 : l.u0) - p.u0, (double)A.size(), ca)) < 0.5 && std::fabs(wrap((e ? l.v1 : l.v0) - p.v0, (double)B.size(), cb)) < 0.5) { twice = true; if (x.overlap) y = x; } } continue; }
        const double du = wrap(x.u0 - y.u0, (double)A.size(), ca), dv = wrap(x.v0 - y.v0, (double)B.size(), cb); if (dist(x.p, y.p) <= 2 * tol && dist(x.q, y.q) <= 2 * tol && std::fabs(du) < 1.5 && std::fabs(dv) < 1.5 && by(A, (double)A.size(), ca, x.u0, du, x.p) && by(B, (double)B.size(), cb, x.v0, dv, x.q)) { twice = true; if (x.gap < y.gap) y = x; } } if (!twice) o.push_back(x); }
    std::sort(o.begin(), o.end(), [](const WireCross& x, const WireCross& y) { return x.u0 != y.u0 ? x.u0 < y.u0 : x.v0 < y.v0; }); return o; }
  void join(Hit& x, const Hit& z) const { const double na = (double)A.size(), nb = (double)B.size(); if (x.part.empty()) x.part.push_back({x.u0, x.u1, x.v0, x.v1}); if (z.part.empty()) x.part.push_back({z.u0, z.u1, z.v0, z.v1}); else x.part.insert(x.part.end(), z.part.begin(), z.part.end()); if (z.u0 < x.u0) { x.u0 = z.u0; x.v0 = z.v0; } if (z.u1 > x.u1) { x.u1 = z.u1; x.v1 = z.v1; } if (x.u1 <= x.u0) { if (std::fabs(z.v1 - z.v0) > std::fabs(x.v1 - x.v0)) { x.v0 = z.v0; x.v1 = z.v1; } if (std::fabs(z.v - x.v) > std::fabs(x.v1 - x.v0)) { x.v0 = x.v; x.v1 = z.v; } } if (z.d < x.d && !x.same) { x.u = z.u; x.v = z.v; x.d = z.d; } x.same = x.same || z.same;
    if (ca && x.u1 - x.u0 >= na) { const double s = x.v1 > x.v0 ? 1 : -1; double v; partner(x, na * std::ceil(x.u0 / na - 1e-9), v); x.u0 = 0; x.u1 = na; x.v0 = v - nb * std::floor((s > 0 ? v : v - nb) / nb + 1e-9); if (cb) x.v1 = x.v0 + s * nb; x.u = 0.5 * na; if (cb) for (auto& p : x.part) { const double k = std::floor(0.5 * (p[0] + p[1]) / na); p[0] -= k * na; p[1] -= k * na; const double m = 0.5 * (p[2] + p[3]), e = (x.v0 + s * nb * 0.5 * (p[0] + p[1]) / na), j = nb * std::round((e - m) / nb); p[2] += j; p[3] += j; } else x.part.clear(); } }  // all round: from its start

  // the joints and knots of a path, as places
  std::vector<double> marks(const std::vector<Arc>& l, const Path& w) const { std::vector<double> m; for (const Arc& r : l) for (int e = 0; e < 2; ++e) if (e ? r.r1 : r.r0) m.push_back((double)r.i + wireShare(w[r.i], e ? r.b : r.a)); std::sort(m.begin(), m.end()); std::vector<double> o; for (double x : m) if (o.empty() || x > o.back() + 1e-12) o.push_back(x); return o; }
  std::vector<double> ma, mb;
  // a place that is a joint but for tol becomes the joint
  double snap(const std::vector<double>& m, const Path& w, double u, double far) const { double best = far, r = u; for (double x : m) { if (std::fabs(x - u) > 1) continue; const double d = dist(flat(wireAt(w, x)), flat(wireAt(w, u))); if (d <= best && dist(flat(wireAt(w, 0.5 * (x + u))), flat(wireAt(w, u))) <= far) { best = d; r = x; } } return r; }

  void say(const Hit& h, std::vector<WireCross>& out) {
    if (ma.empty()) { ma = marks(a, A); mb = self ? ma : marks(b, B); } const double na = (double)A.size(), nb = (double)B.size(); auto onB = [&](double u, double& v) { return partner(h, u, v); };
    // where a joint, a knot or an end of one of them lies within the stretch: (place on a, on b, how far apart)
    struct M { double u, v, d; bool end; }; std::vector<M> m; const double slack = 1e-9; for (double k : {-na, 0.0, na}) { if (k != 0 && !ca) continue; for (double x : ma) { const double u = x + k; if (u < h.u0 - slack || u > h.u1 + slack) continue; double v; const double d = onB(u, v); if (d <= tol * 1.01) m.push_back({u, v, d, !ca && (x == 0 || x == na)}); } }
    { const double lo = std::min(h.v0, h.v1), hi = std::max(h.v0, h.v1); for (double k : {-nb, 0.0, nb}) { if (k != 0 && !cb) continue; for (double x : mb) { const double v = x + k; if (v < lo - slack || v > hi + slack) continue; const P3 q = pb(x); double u = h.u, best = 1e300, l0, h0; h.range(v, false, l0, h0); for (double j : {-na, 0.0, na}) { if (j != 0 && !ca) continue; if (h0 + j < 0 || l0 + j > na) continue; double w; const double d = away(A, q, std::max(0.0, l0 + j), std::min(na, h0 + j), &w, (std::fabs(h.v1 - h.v0) > 0 ? h.u0 + (h.u1 - h.u0) * (v - h.v0) / (h.v1 - h.v0) : h.u) + j); if (d < best) { best = d; u = w - j; } } if (best <= tol * 1.01) m.push_back({u, v, best, !cb && (x == 0 || x == nb)}); } } }
    std::sort(m.begin(), m.end(), [](const M& x, const M& y) { return x.u < y.u; });
    if (m.size() > 1 && m.back().u > m[0].u) {  // a stretch from the first of them to the last?
      const double u0 = m[0].u, u1 = m.back().u; double len = 0, off = 0; P3 l = pa(inside(u0, na, ca)); for (size_t z = 0; z + 1 < m.size(); ++z) for (double f : {0.13, 0.38, 0.5, 0.71, 1.0}) { if (!(m[z + 1].u > m[z].u)) continue; const double u = m[z].u + (m[z + 1].u - m[z].u) * f; const P3 q = pa(inside(u, na, ca)); len += dist(l, q); l = q; if (f < 1) { double v; off = std::max(off, onB(u, v)); } }
      if (len > 4 * tol && off <= 1.05 * tol) { auto step = [&](double x, double y) { return dist(pa(inside(x, na, ca)), pa(inside(y, na, ca))) <= 2 * tol; }; if (off <= 0.1 * tol || (step(u0, h.u0) && step(u1, h.u1))) { WireCross w; w.overlap = true; w.touch = true; w.u0 = u0; w.u1 = u1; w.v0 = m[0].v; w.v1 = m.back().v; place(w, out); return; } } }
    // one place: an end of one of them if there is one, a joint, else the nearest
    double u = h.u, v = h.v, d = h.d; const bool wide = dist(pa(inside(h.u0, na, ca)), pa(inside(h.u1, na, ca))) > 1e-3 * tol; if (wide) middle(h, u, v, d); polish(u, v, d); const M* pick = nullptr; for (const M& x : m) if (x.d <= d + 0.05 * tol && (!pick || (x.end && !pick->end) || (x.end == pick->end && x.d < pick->d))) pick = &x; if (pick) { u = pick->u; v = pick->v; }
    WireCross w; w.u0 = w.u1 = u; w.v0 = w.v1 = v; w.touch = wide; place(w, out); }

  // the two ends of an answer: brought into the range of the paths, onto the joints that are there
  void place(WireCross w, std::vector<WireCross>& out) const {
    const double na = (double)A.size(), nb = (double)B.size(); auto fix = [&](double x, double n, bool closed, const std::vector<double>& m, const Path& p) { x = inside(x, n, closed); x = snap(m, p, x, tol); return closed && x >= n ? 0 : x; };
    if (!w.overlap) { w.u0 = w.u1 = fix(w.u0, na, ca, ma, A); w.v0 = w.v1 = fix(w.v0, nb, cb, mb, B); if (self && w.v0 < w.u0) { std::swap(w.u0, w.v0); w.u1 = w.u0; w.v1 = w.v0; } if (self && near1({w.u0, w.u0, w.v0, w.v0, w.u0, w.v0, 0, false, {}})) return; w.p = wireAt(A, w.u0); w.q = wireAt(B, w.v0); w.gap = dist(flat(w.p), flat(w.q)); out.push_back(w); return; }
    // a stretch keeps its direction on a: over the start of a closed path it goes on (u1 beyond the end)
    auto pair = [&](double& x0, double& x1, double n, bool closed, const std::vector<double>& m, const Path& p) { auto one = [&](double x) { const double k = closed ? n * std::floor(x / n) : 0; double y = x - k; if (y < 0) y = 0; y = snap(m, p, std::min(y, n), tol); return y + k; }; x0 = one(x0); x1 = one(x1); const double k = closed ? n * std::floor(std::min(x0, x1) / n + 1e-12) : 0; x0 -= k; x1 -= k; }; pair(w.u0, w.u1, na, ca, ma, A); pair(w.v0, w.v1, nb, cb, mb, B); w.p = wireAt(A, inside2(w.u0, na)); w.q = wireAt(B, inside2(w.v0, nb)); w.gap = dist(flat(w.p), flat(w.q)); out.push_back(w); }
  static double inside2(double u, double n) { return u > n ? u - n : u; }

  void polish(double& u, double& v, double& d) const { const double na = (double)A.size(), nb = (double)B.size(); const double x = inside(u, na, ca), y = inside(v, nb, cb); const size_t i = wirePiece(A, x), j = wirePiece(B, y); const Strand &S = A[i], &T = B[j]; double s = wireLocal(S, x - (double)i), t = wireLocal(T, y - (double)j); const double e = settle(S, s, S.t0, S.t1, T, t, T.t0, T.t1); const double u1 = (double)i + wireShare(S, s), v1 = (double)j + wireShare(T, t); if (e <= d && dist(pa(u1), pa(x)) <= 100 * tol + 1e-3 * size) { u += u1 - x; v += v1 - y; d = e; } }
  // where two that run along one another come nearest: there their directions are the same; the distance itself is too flat to tell
  void middle(const Hit& h, double& u, double& v, double& d) const {
    const double na = (double)A.size(), nb = (double)B.size(); auto foot = [&](double x, double& w) { return partner(h, x, w); };
    const int n = 32; double best = 1e300; int at0 = 0; std::vector<double> f; for (int i = 0; i <= n; ++i) { double w; f.push_back(foot(h.u0 + (h.u1 - h.u0) * i / n, w)); if (f.back() < best) { best = f.back(); at0 = i; } } double lo = h.u0 + (h.u1 - h.u0) * std::max(0, at0 - 1) / n, hi = h.u0 + (h.u1 - h.u0) * std::min(n, at0 + 1) / n, w; const double G = 0.6180339887498949; for (int i = 0; i < 40; ++i) { const double x = hi - G * (hi - lo), y = lo + G * (hi - lo); double q; if (foot(x, q) <= foot(y, q)) hi = y; else lo = x; } const double m = 0.5 * (lo + hi), e = foot(m, w); if (e <= d) { u = m; v = w; d = e; }
    P3 N; auto turn = [&](double x) { double z; foot(x, z); P3 g, k; wireAt(A, inside(x, na, ca), &g); wireAt(B, inside(z, nb, cb), &k); const P3 c = cross(unit(flat(g)), unit(flat(k))); if (norm(N) == 0) { N = c; return norm(c); } return dot(c, N); }; double x0 = h.u0, x1 = h.u1; const double f0 = turn(x0), f1 = turn(x1); if (!(norm(N) > 0) || !(f0 * f1 < 0)) return; for (int i = 0; i < 60; ++i) { const double z = 0.5 * (x0 + x1); (turn(z) * f0 > 0 ? x0 : x1) = z; } const double z = 0.5 * (x0 + x1), g = foot(z, w); if (g <= d + 0.01 * tol) { u = z; v = w; d = g; } }
};

// the place nearest to a point: piece by piece and arc by arc, those first whose box is nearest. Near: a path made ready to be asked that many times (its arcs
// are made once). Each asking takes them nearest box first (as far apart, in the order of the path), from a heap: only the first few are looked at
struct Near {
  struct Q { size_t i; Arc a; Box b; }; const Path& p; std::vector<Q> l;
  // boxes over runs of arcs, halved down to one arc: a run's box holds its arcs' boxes, so it is never farther
  struct Run { Box b; size_t lo, hi, kid[2]; }; std::vector<Run> t;
  size_t run(size_t lo, size_t hi) { const size_t r = t.size(); t.push_back({Box{}, lo, hi, {0, 0}}); if (hi - lo > 1) { const size_t m = lo + (hi - lo) / 2, a = run(lo, m), b = run(m, hi); t[r].kid[0] = a; t[r].kid[1] = b; t[r].b = t[a].b; t[r].b.add(t[b].b.lo); t[r].b.add(t[b].b.hi); } else t[r].b = l[lo].b; return r; }
  explicit Near(const Path& w) : p(w) { if (p.empty()) throw FastError("input", "no curve is given"); for (size_t i = 0; i < p.size(); ++i) { const Strand& s = p[i]; if (s.c.kind == Curve::Chain || s.c.kind == Curve::Line) continue; std::vector<Arc> a; arcsOf(s, i, {}, a); for (Arc& r : a) { Box b; for (const H& h : r.h) b.add(real(h)); l.push_back({i, std::move(r), b}); } } if (!l.empty()) run(0, l.size()); }
  double at(const P3& x, double* d) const {
    double best = 1e300, at0 = 0; for (size_t i = 0; i < p.size(); ++i) { const Strand& s = p[i]; if (s.c.kind == Curve::Chain || s.c.kind == Curve::Line) { double e; const double t = closestOnCurve(s.c, s.t0, s.t1, x, &e); if (e < best) { best = e; at0 = (double)i + wireShare(s, t); } } }
    // the arcs nearest first, by (distance to the box, number), as one heap of all of them would give them: a run
    // comes out before any arc it holds (it is no farther, and a run goes first at the same distance)
    using E = std::tuple<double, int, size_t>; std::priority_queue<E, std::vector<E>, std::greater<E>> o; auto put = [&](size_t r) { if (t[r].hi - t[r].lo == 1) o.emplace(toBox(l[t[r].lo].b, x), 1, t[r].lo); else o.emplace(toBox(t[r].b, x), 0, r); }; if (!t.empty()) put(0);
    while (!o.empty()) { const E z = o.top(); o.pop(); if (std::get<0>(z) >= best) break; if (std::get<1>(z) == 0) { put(t[std::get<2>(z)].kid[0]); put(t[std::get<2>(z)].kid[1]); continue; } const Q& q = l[std::get<2>(z)]; const Strand& s = p[q.i]; const int span = s.c.kind == Curve::BSpline ? s.c.k.span(0.5 * (q.a.a + q.a.b)) : -1; /* (at a corner in a knot: the derivatives of this side) */ auto far = [&](double t) { return dist(s.c.eval(t), x); }; const int n = 4 * std::max(2, s.c.k.deg); auto T = [&](int i) { return i >= n ? q.a.b : q.a.a + (q.a.b - q.a.a) * i / n; }; std::vector<double> f; for (int i = 0; i <= n; ++i) f.push_back(far(T(i)));
      for (int i = 0; i <= n; ++i) { if ((i && f[(size_t)i] > f[(size_t)i - 1]) || (i < n && f[(size_t)i] > f[(size_t)i + 1])) continue; double t = T(i), e = f[(size_t)i]; const double lo = T(std::max(0, i - 1)), hi = T(std::min(n, i + 1)); for (int it = 0; it < 40; ++it) { const fsweep::Jet j = fsweep::jet(s.c, t, span); const P3 r = j.p - x; const double g = dot(r, j.d), m = dot(j.d, j.d), h = m + dot(r, j.dd); if (!(m > 0)) break; double st = -g / (h > 0.1 * m ? h : m); bool ok = false; for (int k = 0; k < 12 && !ok; ++k, st *= 0.5) { const double z2 = std::min(hi, std::max(lo, t + st)), w = far(z2); if (w < e) { ok = std::fabs(z2 - t) > 1e-15 * (hi - lo); e = w; t = z2; } } if (!ok) break; } if (e < best) { best = e; at0 = (double)q.i + wireShare(s, t); } } }
    if (d) *d = best; return at0; } };
inline double nearest(const Path& p, const P3& x, double* d) { return Near(p).at(x, d); }

inline Path plain(const Path& p, double tol) {  // no chains: the lines where two surfaces meet, as they come off a solid
  bool any = false; for (const Strand& s : p) any = any || s.c.kind == Curve::Chain; if (!any) return p; Path r; for (const Strand& s : p) { if (s.c.kind != Curve::Chain) { r.push_back(s); continue; } double t = tol; Path one{s}; one[0].rev = false; const fsweep::Clean c = fsweep::clean(one, "the curve", false, t); Path q = c.p; if (s.rev) q = fsweep::backwards(q); r.insert(r.end(), q.begin(), q.end()); } return r; }

}  // namespace fwx

inline double wireFoot(const Path& p, const P3& x, double* d) { return fwx::nearest(p, x, d); }
// a path without chains (the lines where two surfaces meet, as they come off a solid): only such a one can be asked here. Its places are its own
inline Path plainWire(const Path& p) { return fwx::plain(p, 0); }
inline std::vector<WireCross> crossWires(const Path& a, const Path& b, const CrossOptions& o = {}) { fwx::Finder F(a, b, o, false); F.find(); return F.gather(); }
// ---- a path that turns back over itself
namespace fwx {

// a part of a path between two places (b > a; over the start of a closed one: b beyond the end), and what its places are on the whole
struct Stretch { Path w; std::vector<std::array<double, 2>> at; double whole(double x) const { const size_t i = wirePiece(w, x); return at[i][0] + (at[i][1] - at[i][0]) * (x - (double)i); } };
inline Stretch stretchOf(const Path& p, double a, double b) {
  Stretch r; const size_t n = p.size(); for (size_t i = (size_t)std::floor(a); (double)i < b; ++i) { const double k0 = std::max(0.0, a - (double)i), k1 = std::min(1.0, b - (double)i); if (!(k1 - k0 > 1e-12)) continue; Strand s = p[i % n]; const double x = wireLocal(s, k0), y = wireLocal(s, k1); s.t0 = std::min(x, y); s.t1 = std::max(x, y); if (!(s.t1 > s.t0)) continue; r.w.push_back(s); r.at.push_back({(double)i + k0, (double)i + k1}); } return r; }

// the places where it turns back and lies on itself from there on
inline std::vector<double> tipsOf(const Finder& F, const Path& p, const CrossOptions& o) {
  const double n = (double)p.size(); const size_t m = F.a.size(); std::vector<double> may; std::vector<Bit> bit; if (!m) return may; for (size_t k = 0; k < m; ++k) bit.push_back(whole(F.a[k], (int)k)); auto uAt = [&](size_t k, bool end) { const Arc& r = F.a[k]; return Finder::uAt(p, r, end != p[r.i].rev ? r.b : r.a); };
  // the last leg of an arc and the first of the next, as the path runs
  auto leg = [&](size_t k, bool end) { const auto& q = bit[k].p; const bool back = end != p[F.a[k].i].rev; const P3 x = back ? q.back() : q[0]; P3 d; for (size_t i = 1; i < q.size() && !(norm(d) > 0); ++i) { const P3 e = (back ? q[q.size() - 1 - i] : q[i]) - x; if (norm(e) > 1e-9 * bit[k].box.size()) d = unit(e); } return d; };
  std::vector<size_t> run(m); { size_t k = 0; for (size_t i = 0; i < p.size(); ++i) { size_t e = k; while (e < m && F.a[e].i == i) ++e; for (size_t j = k; j < e; ++j) run[j] = p[i].rev ? k + e - 1 - j : j; k = e; } }
  for (size_t j = F.ca ? 0 : 1; j < m; ++j) if (dot(leg(run[(j + m - 1) % m], true), leg(run[j], false)) > 0.9) may.push_back(uAt(run[j], false));
  // and within an arc that is a straight line run to and fro (those next to the turn are tiny: straight but for rounding)
  double off = 0; for (const Bit& b : bit) for (const P3& q : b.p) off = std::max(off, norm(q)); const double blur = 1e-12 * F.size + 1e-14 * off;
  for (size_t k = 0; k < m; ++k) { const auto& q = bit[k].p; if (q.size() < 3 || bit[k].turn < 3) continue; P3 d; for (const P3& x : q) if (norm(x - q[0]) > norm(d)) d = x - q[0]; bool line = norm(d) > 0; for (const P3& x : q) line = line && norm(cross(d, x - q[0])) <= norm(d) * (1e-9 * norm(d) + blur); if (!line) continue; const Arc& r = F.a[k]; const Strand& s = p[r.i];
    auto way = [&](double t) { P3 v; s.c.eval(t, &v); return dot(v, d); }; double x = r.a + 1e-6 * (r.b - r.a), w = way(x); for (int g = 1; g <= 64; ++g) { const double y = r.a + (r.b - r.a) * std::min(1 - 1e-6, g / 64.0), z = way(y); if (w * z < 0) { double u = x, v = y; for (int i = 0; i < 60; ++i) { const double c = 0.5 * (u + v); (way(c) * w > 0 ? u : v) = c; } may.push_back(Finder::uAt(p, r, 0.5 * (u + v))); } x = y; if (z != 0) w = z; } }
  if (may.empty()) return may; std::sort(may.begin(), may.end()); if (F.ca && may.back() >= n) { may.back() = 0; std::sort(may.begin(), may.end()); }
  // each held against the way before and after it, as far as the next joint or turn: a sharp corner is no tip
  std::vector<double> cut = may; for (size_t i = 0; i <= p.size(); ++i) cut.push_back((double)i); std::sort(cut.begin(), cut.end()); std::vector<double> tips; CrossOptions c; c.tol = F.tol; c.along = o.along; const double e = 1e-9;
  for (double t : may) { if (!tips.empty() && t - tips.back() < e) continue; double x = -1, y = -1; for (double z : cut) { if (z < t - e) x = z; if (y < 0 && z > t + e) y = z; } if (x < 0) { if (!F.ca) continue; for (double z : cut) if (z < n - e) x = z; t += n; y = y < 0 ? y : y + n; } if (y < 0) { if (!F.ca) continue; for (double z : cut) if (z > e) { y = z + n; break; } }
    const Stretch a = stretchOf(p, x, t), b = stretchOf(p, t, y); if (a.w.empty() || b.w.empty()) continue; const Path back = fsweep::backwards(a.w); bool on = false; for (const WireCross& w : crossWires(back, b.w, c)) on = on || (w.overlap && w.u0 <= e && w.v0 <= e && w.v1 > w.v0); if (on) tips.push_back(t >= n ? t - n : t); }
  std::sort(tips.begin(), tips.end()); return tips; }

// cut at the tips: no part turns back, and each is held against itself and every other. (Within one path, what goes on both ways from a tip is not told from the
// neighbourhood of one point, and with it goes whatever is met close to the foot)
inline std::vector<WireCross> crossRuns(const Path& p, const std::vector<double>& tips, double tol, const CrossOptions& o) {
  const double n = (double)p.size(), e = 1e-9; const bool closed = wireClosed(p); CrossOptions c; c.tol = tol; c.along = o.along; std::vector<WireCross> out;
  // (a closed one with a single tip is cut once more, where nothing is met if there is such a place)
  const std::array<double, 6> tries{0.5, 0.3819, 0.6180, 0.2771, 0.7236, 0.4472}; for (double share : tries) {
    out.clear(); std::vector<double> at = tips; double extra = -1; if (closed) { if (at.size() == 1) { extra = at[0] + share * n; at.push_back(extra); } at.push_back(at[0] + n); } else { at.insert(at.begin(), 0.0); at.push_back(n); } std::vector<Stretch> l; for (size_t i = 0; i + 1 < at.size(); ++i) { l.push_back(stretchOf(p, at[i], at[i + 1])); if (l.back().w.empty()) l.pop_back(); }
    auto point = [&](double u) { return wireAt(p, closed ? u - n * std::floor(u / n) : u); }; auto settle = [&](double u) { for (double t : at) { bool one = std::fabs(u - t) < 0.5; const P3 x = point(t); for (int i = 0; i <= 8 && one; ++i) one = dist(point(t + (u - t) * i / 8), x) <= 2 * tol; if (one) return t; } return u; };
    bool clean = true; auto met = [&](double u) { if (extra >= 0 && std::fabs(u - extra) < e) clean = false; }; auto in = [&](double u) { return closed && u >= n - 1e-12 ? std::max(0.0, u - n) : u; };
    auto take = [&](const Stretch& a, const Stretch& b, const std::vector<WireCross>& r, bool own) { for (WireCross w : r) { w.u0 = a.whole(w.u0); w.u1 = a.whole(w.u1); w.v0 = b.whole(w.v0); w.v1 = b.whole(w.v1);
        if (w.overlap) { for (double u : {w.u0, w.u1, w.v0, w.v1}) met(u); if (std::min(w.v0, w.v1) < std::min(w.u0, w.u1)) { std::swap(w.u0, w.v0); std::swap(w.u1, w.v1); } if (w.u1 < w.u0) { std::swap(w.u0, w.u1); std::swap(w.v0, w.v1); } if (closed) { const double k = n * std::floor(std::min(w.u0, w.u1) / n + 1e-12), j = n * std::floor(std::min(w.v0, w.v1) / n + 1e-12); w.u0 -= k; w.u1 -= k; w.v0 -= j; w.v1 -= j; if (std::min(w.v0, w.v1) < std::min(w.u0, w.u1)) { std::swap(w.u0, w.v0); std::swap(w.u1, w.v1); if (w.u1 < w.u0) { std::swap(w.u0, w.u1); std::swap(w.v0, w.v1); } } } }
        else { w.u0 = settle(w.u0); w.v0 = settle(w.v0); const double d = std::fabs(w.u0 - w.v0); if (!own && (d < e || (closed && std::fabs(d - n) < e))) continue; /* (the one tip, or the place it was cut at) */ met(w.u0); met(w.v0); w.u0 = in(w.u0); w.v0 = in(w.v0); if (w.v0 < w.u0) std::swap(w.u0, w.v0); w.u1 = w.u0; w.v1 = w.v0; }
        w.p = point(w.u0); w.q = point(w.v0); const P3 g = w.p - w.q; w.gap = norm(g - o.along * dot(g, o.along)); bool twice = false; for (const WireCross& x : out) twice = twice || (x.overlap == w.overlap && std::fabs(x.u0 - w.u0) < e && std::fabs(x.u1 - w.u1) < e && std::fabs(x.v0 - w.v0) < e && std::fabs(x.v1 - w.v1) < e); if (!twice) out.push_back(w); } };
    for (size_t i = 0; i < l.size(); ++i) { Finder F(l[i].w, l[i].w, c, true); F.find(); take(l[i], l[i], F.gather(), true); for (size_t j = i + 1; j < l.size(); ++j) take(l[i], l[j], crossWires(l[i].w, l[j].w, c), false); /* (two tips in one place) */ if (wireClosed(l[i].w) && l.size() > 1) { WireCross w; w.v0 = w.v1 = (double)l[i].w.size(); take(l[i], l[i], {w}, false); } }
    if (clean) break; }
  std::sort(out.begin(), out.end(), [](const WireCross& x, const WireCross& y) { return x.u0 != y.u0 ? x.u0 < y.u0 : x.v0 < y.v0; }); return out; }

}  // namespace fwx

inline std::vector<WireCross> crossSelf(const Path& a, const CrossOptions& o = {}) { fwx::Finder F(a, a, o, true); const std::vector<double> t = fwx::tipsOf(F, a, o); if (!t.empty()) return fwx::crossRuns(a, t, F.tol, o); F.find(); return F.gather(); }

// ---- parts
inline Path wirePart(const Path& p, double a, double b) {
  if (p.empty()) throw FastError("input", "no curve is given"); const double n = (double)p.size(), e = 1e-12 * n; const bool closed = wireClosed(p); if (!closed) { a = std::min(n, std::max(0.0, a)); b = std::min(n, std::max(0.0, b)); if (!(b - a > e)) throw FastError("input", "a part of no length"); }
  else { a -= n * std::floor(a / n); b -= n * std::floor(b / n); if (b <= a + e) b += n; }
  Path r; for (size_t i = (size_t)std::floor(a); (double)i < b; ++i) { const Strand& s = p[i % p.size()]; const double k0 = std::max(0.0, a - (double)i), k1 = std::min(1.0, b - (double)i); if (!(k1 - k0 > 1e-12)) continue; Strand q = s; const double x = k0 == 0 ? (s.rev ? s.t1 : s.t0) : wireLocal(s, k0), y = k1 == 1 ? (s.rev ? s.t0 : s.t1) : wireLocal(s, k1); q.t0 = std::min(x, y); q.t1 = std::max(x, y); if (!(q.t1 > q.t0)) continue;
    // round a whole circle, over its start: one arc
    if (!r.empty() && p.size() == 1 && (s.c.kind == Curve::Circle || s.c.kind == Curve::Ellipse)) { Strand& l = r.back(); if (s.rev) { l.t0 = q.t0 - TWO_PI; } else l.t1 = q.t1 + TWO_PI; continue; } r.push_back(q); }
  if (r.empty()) throw FastError("input", "a part of no length"); return r; }

// places in order, those that are one but for their last digits once
inline std::vector<double> wirePlaces(const Path& p, std::vector<double> u) {
  const double n = (double)p.size(); const bool closed = wireClosed(p); const double near = 1e-9 * wireBox(p).size(); std::vector<double> r; for (double& x : u) if (closed) { x -= n * std::floor(x / n); if (x >= n) x = 0; } std::sort(u.begin(), u.end());
  // one place, and not two where the curve only comes by again: nothing between them is anywhere else
  auto one = [&](double x, double y) { const P3 a = wireAt(p, x); for (double f : {1.0, 0.5, 0.29, 0.77}) { double z = x + (y - x) * f; if (z > n) z -= n; if (dist(a, wireAt(p, z)) > near) return false; } return true; };
  for (double x : u) { if (!closed && (one(0, x) || one(x, n))) continue; if (!r.empty() && one(r.back(), x)) continue; r.push_back(x); } if (closed && r.size() > 1 && one(r.back(), r[0] + n)) r.pop_back(); return r; }
inline std::vector<Path> splitWire(const Path& p, const std::vector<double>& places) {
  if (p.empty()) throw FastError("input", "no curve is given"); const std::vector<double> u = wirePlaces(p, places); const bool closed = wireClosed(p); std::vector<Path> r; if (u.empty()) return {p}; if (closed) { for (size_t i = 0; i < u.size(); ++i) r.push_back(wirePart(p, u[i], u[(i + 1) % u.size()])); return r; }
  double a = 0; for (double x : u) { r.push_back(wirePart(p, a, x)); a = x; } r.push_back(wirePart(p, a, (double)p.size())); return r; }
inline std::vector<Path> trimWire(const Path& p, const std::vector<double>& places, const std::vector<double>& away) {
  if (p.empty()) throw FastError("input", "no curve is given"); const std::vector<double> u = wirePlaces(p, places); const bool closed = wireClosed(p); const double n = (double)p.size(); if (u.empty()) throw FastError("miss", "nothing cuts the curve"); std::vector<double> b = u; if (!closed) { b.insert(b.begin(), 0.0); b.push_back(n); } const size_t m = closed ? b.size() : b.size() - 1; std::vector<char> out(m, 0);
  for (double x : away) { if (closed) { x -= n * std::floor(x / n); size_t k = m - 1; for (size_t i = 0; i + 1 < b.size(); ++i) if (x >= b[i] && x < b[i + 1]) k = i; out[k] = 1; } else { size_t k = 0; while (k + 1 < m && x >= b[k + 1]) ++k; out[k] = 1; } }
  std::vector<Path> r; size_t first = 0; if (closed) { while (first < m && !out[first]) ++first; if (first == m) return {p}; } for (size_t z = 0; z < m;) { const size_t i = (first + z) % m; if (out[i]) { ++z; continue; } size_t k = 0; while (z + k < m && !out[(first + z + k) % m]) ++k; r.push_back(wirePart(p, b[i], closed ? b[(i + k) % b.size()] : b[i + k])); z += k; } return r; }

}  // namespace fb
