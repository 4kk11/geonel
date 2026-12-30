// fast/fb_contact.hpp — the places where a solid touches itself, or two solids of one result each other, without
// hanging together there: a point, or a stretch of a line (fb.hpp: Contact, Solid::contacts).
//
// A Boolean gives them only where it is asked to (Options::contacts); not asked, it refuses such a result as before.
//
//   placeOf(a, b, p, ...)       two surfaces that touch near p: the point, or the line and how far it goes; false: neither can be told
//   stretches(c, ...)           the stretches of a line on which something holds, told at the borders that cross it
//   holds(S, contact, tol)      does the solid still touch itself there, between those two faces
//   follow(was, R, l, tol)      the numbers of the faces after faces were joined, left out or put in another order; throws
//                               (config) where a place is not there any more as a whole
//   keeping(S, edges, f)        an operation that knows nothing of such places (a rounding): refused where one of the edges
//                               runs into one, else done, and the places looked for in what comes out
//
// How a touch is told: over the plane that both lie along, each surface is a height; the gap is the difference of the two.
// It is smallest where its slope is nothing; how it bends says whether it opens every way (a point) or stays shut one
// way (a line, then followed step by step). A saddle is no touch: there the surfaces go through one another.
#pragma once
#include "fb_face.hpp"
#include "fb_fit.hpp"
#include <algorithm>
#include <array>
#include <functional>
#include <map>
#include <memory>
#include <set>

namespace fb {
namespace ftouch {

inline double between(const Curve& a, double a0, double a1, const Curve& b, double b0, double b1, int starts, const std::function<void(double, double, double)>& tell) {  // where two curves come nearest, from several places of b: tell(ta, tb, distance)
  double best = 1e300; for (int i = 0; i < starts; ++i) { double t = b0 + (b1 - b0) * (i + 0.5) / starts, s = a0, d = 1e300, was = 1e300; for (int it = 0; it < 60; ++it) { s = closestOnCurve(a, a0, a1, b.eval(t), &d); t = closestOnCurve(b, b0, b1, a.eval(s), &d); if (!(d < was * (1 - 1e-12))) break; was = d; } best = std::min(best, d); if (tell) tell(s, t, d); }
  return best; }

inline P3 at(const Contact& c, double k) { return c.line ? c.c.eval(c.t0 + k * (c.t1 - c.t0)) : c.p; }
inline double away(const Contact& c, const P3& p) { if (!c.line) return dist(c.p, p); double d; closestOnCurve(c.c, c.t0, c.t1, p, &d); return d; }
inline double length(const Curve& c, double t0, double t1) { double l = 0; P3 a = c.eval(t0); for (int i = 1; i <= 16; ++i) { const P3 b = c.eval(t0 + (t1 - t0) * i / 16); l += dist(a, b); a = b; } return l; }
inline double offSurf(const Surf& s, const P3& p) { const UV q = s.nearest(p); return dist(s.eval(q.u, q.v), p); }
inline P3 outward(const Face& f, const P3& p) { const UV q = f.s.nearest(p); return f.s.normal(q.u, q.v) * (f.flip ? -1.0 : 1.0); }

// ---- the two surfaces near a place
struct Spot { P3 p, n, e1, e2; double gap = 0, l1 = 0, l2 = 0; bool flat1 = false, flat2 = false; };  // e1, e2: the ways it bends most and least; flat: it stays shut that way

// the height of a surface over the plane through o along x and y, and its slope there
struct Height { const Surf* s; double fine; UV h; bool have = false;
  bool operator()(const P3& o, const P3& x, const P3& y, const P3& n, double u, double v, double& z, double& zx, double& zy) {
    const P3 q = o + x * u + y * v; z = 0; P3 m{0, 0, 0}; double k = 0; for (int it = 0; it < 12; ++it) { const P3 w = q + n * z; h = s->nearest(w, have ? &h : nullptr); have = true; const P3 f = s->eval(h.u, h.v); m = s->normal(h.u, h.v); k = dot(m, n); if (!(std::fabs(k) > 0.3)) return false; const double d = dot(f - w, m) / k; z += d; if (std::fabs(d) <= 1e-14 * (1 + norm(w))) break; }
    const P3 w = q + n * z; h = s->nearest(w, &h); if (dist(s->eval(h.u, h.v), w) > fine) return false; zx = -dot(m, x) / k; zy = -dot(m, y) / k; return true; } };

inline bool settle(const Surf& a, const Surf& b, const P3& from, double L, double tol, Spot& o) {
  P3 p = from; Height A{&a, 1e-2 * tol, {}, false}, B{&b, 1e-2 * tol, {}, false}; const double d = 2e-3 * L; { const UV q = a.nearest(p); o.n = a.normal(q.u, q.v); }
  for (int it = 0; it < 40; ++it) { const P3 n = o.n, x = unit(std::fabs(n.x) < 0.6 ? P3{1, 0, 0} - n * n.x : P3{0, 1, 0} - n * n.y), y = cross(n, x); double h[5], gx[5], gy[5]; const double at[5][2] = {{0, 0}, {d, 0}, {-d, 0}, {0, d}, {0, -d}}; double mid = 0;
    for (int i = 0; i < 5; ++i) { double za, zb, ax, ay, bx, by; if (!A(p, x, y, n, at[i][0], at[i][1], za, ax, ay) || !B(p, x, y, n, at[i][0], at[i][1], zb, bx, by)) return false; h[i] = za - zb; gx[i] = ax - bx; gy[i] = ay - by; if (!i) mid = 0.5 * (za + zb); }
    const double xx = (gx[1] - gx[2]) / (2 * d), yy = (gy[3] - gy[4]) / (2 * d), xy = 0.25 * ((gy[1] - gy[2]) + (gx[3] - gx[4])) / d, m = 0.5 * (xx + yy), r = std::hypot(0.5 * (xx - yy), xy), w = 0.5 * std::atan2(2 * xy, xx - yy);
    P3 e = x * std::cos(w) + y * std::sin(w), f = cross(n, e); double l1 = m + r, l2 = m - r; double g1 = gx[0] * std::cos(w) + gy[0] * std::sin(w), g2 = -gx[0] * std::sin(w) + gy[0] * std::cos(w); if (std::fabs(l2) > std::fabs(l1)) { std::swap(l1, l2); std::swap(e, f); std::swap(g1, g2); }
    o.p = p + n * mid; o.e1 = e; o.e2 = f; o.l1 = l1; o.l2 = l2; o.gap = std::fabs(h[0]); o.flat1 = 0.5 * std::fabs(l1) * L * L <= 4 * tol; o.flat2 = 0.5 * std::fabs(l2) * L * L <= 4 * tol; if (o.flat1) return false;
    P3 s = e * std::max(-0.3 * L, std::min(0.3 * L, -g1 / l1)); if (!o.flat2) s = s + f * std::max(-0.3 * L, std::min(0.3 * L, -g2 / l2)); p = o.p + s; if (norm(s) <= 1e-5 * L) return o.gap <= 2 * tol; }
  return false; }

// does the gap open every way within L of the spot
inline bool opens(const Surf& a, const Surf& b, const Spot& s, double L, double tol) { Height A{&a, 1e-2 * tol, {}, false}, B{&b, 1e-2 * tol, {}, false}; int side = 0; for (int i = 0; i < 16; ++i) { const double w = TWO_PI * i / 16; double za, zb, u, v; if (!A(s.p, s.e1, s.e2, s.n, L * std::cos(w), L * std::sin(w), za, u, v) || !B(s.p, s.e1, s.e2, s.n, L * std::cos(w), L * std::sin(w), zb, u, v)) return false; const double g = za - zb; if (!(std::fabs(g) > 4 * tol)) return false; const int k = g > 0 ? 1 : -1; if (side && k != side) return false; side = k; } return true; }

// a line or a circle through the points where it is one
inline bool plainCurve(const std::vector<P3>& p, bool closed, double eps, Curve& c, double& t0, double& t1) {
  const size_t n = p.size(); if (n < 3) return false; if (!closed) { const P3 u = unit(p.back() - p[0]); bool on = true; for (const P3& q : p) if (norm(cross(q - p[0], u)) > eps) on = false; if (on) { c = Curve(); c.f.o = p[0]; c.f.x = u; c.f.y = unit(cross(u, std::fabs(u.x) < 0.6 ? P3{1, 0, 0} : P3{0, 1, 0})); c.f.z = cross(c.f.x, c.f.y); t0 = 0; t1 = dist(p.back(), p[0]); return t1 > 0; } }
  const P3 A = p[n / 3] - p[0], B = p[2 * n / 3] - p[0], z = cross(A, B); const double zz = dot(z, z); if (!(zz > 1e-12 * dot(A, A) * dot(B, B))) return false; const P3 o = p[0] + (cross(z, A) * dot(B, B) + cross(B, z) * dot(A, A)) * (1 / (2 * zz)); const double r = dist(o, p[0]); P3 k = unit(z); for (const P3& q : p) if (std::fabs(dist(q, o) - r) > eps || std::fabs(dot(q - o, k)) > eps) return false;
  c = Curve(); c.kind = Curve::Circle; c.r = c.r2 = r; c.f.o = o; c.f.x = unit(p[0] - o); if (dot(cross(k, c.f.x), p[1] - p[0]) < 0) k = k * -1; c.f.z = k; c.f.y = cross(k, c.f.x); t0 = 0; if (closed) { t1 = TWO_PI; return true; } double t = 0; for (size_t i = 1; i < n; ++i) { const P3 l = c.f.local(p[i]); double u = std::atan2(l.y, l.x); while (u <= t) u += TWO_PI; t = u; } t1 = t; return t1 < TWO_PI; }

// L: how far round is looked. box: where both faces are
inline bool placeOf(const Surf& a, const Surf& b, const P3& p, double tol, double L0, const Box& box, Contact& out, bool& closed) {
  closed = false; auto in = [&](const P3& q) { return q.x >= box.lo.x && q.y >= box.lo.y && q.z >= box.lo.z && q.x <= box.hi.x && q.y <= box.hi.y && q.z <= box.hi.z; };
  for (double k : {1.0, 0.3, 0.1}) { const double L = k * L0; Spot s; if (!settle(a, b, p, L, tol, s) || dist(s.p, p) > 2 * L) continue; out = Contact(); out.p = s.p; out.tol = std::max(tol, s.gap); if (opens(a, b, s, L, tol)) return true; if (!s.flat2) continue;
    // a line: followed both ways
    std::vector<P3> l[2]; bool bad = false; double gap = s.gap; for (int w = 0; w < 2 && !closed && !bad; ++w) { P3 q = s.p, way = s.e2 * (w ? -1.0 : 1.0); double h = 0.5 * L; for (int n = 0;; ++n) { if (n > 2000) { bad = true; break; } Spot z; bool ok = settle(a, b, q + way * h, L, tol, z) && z.flat2 && dist(z.p, q + way * h) < 0.5 * h; if (!ok) { if (h <= 1e-3 * L) break; h *= 0.5; continue; }
          const P3 to = z.e2 * (dot(z.e2, way) < 0 ? -1.0 : 1.0); if (dot(to, way) < 0.9) { if (h <= 1e-3 * L) { bad = true; break; } h *= 0.5; continue; } gap = std::max(gap, z.gap); if (!w && l[0].size() > 3 && dist(z.p, s.p) < 1.2 * h && dot(to, s.e2) > 0 && dot(s.p - q, way) > 0 && dist(s.p, q) < 1.2 * h) { closed = true; break; } l[w].push_back(z.p); q = z.p; way = to; if (!in(q)) break; }
      if (!closed && !bad && in(q)) { double x = 0, y = 8e-3 * L; for (int it = 0; it < 40; ++it) { const double m = 0.5 * (x + y); const P3 e = q + way * m; (offSurf(a, e) <= tol && offSurf(b, e) <= tol ? x : y) = m; } if (x > 1e-6 * L) l[w].push_back(q + way * x); } }  // (the last bit to the end of a surface, where it cannot be looked at from both hands)
    if (bad) continue; std::vector<P3> q(l[1].rbegin(), l[1].rend()); q.push_back(s.p); q.insert(q.end(), l[0].begin(), l[0].end()); if (q.size() < 3) continue; Curve c; double t0 = 0, t1 = 0; const double eps = 0.2 * tol;
    if (!plainCurve(q, closed, eps, c, t0, t1)) { if (closed) q.push_back(q[0]); const double m = (double)q.size() - 1; auto on = [&](double t, P3& x, P3& d) { const size_t i = std::min(q.size() - 2, (size_t)std::max(0.0, std::floor(t))); const double f = t - (double)i; Spot z; if (!settle(a, b, q[i] * (1 - f) + q[i + 1] * f, L, tol, z) || !z.flat2) { x = q[i] * (1 - f) + q[i + 1] * f; d = unit(q[i + 1] - q[i]); return offSurf(a, x) <= tol && offSurf(b, x) <= tol; } x = z.p; d = z.e2 * (dot(z.e2, q[i + 1] - q[i]) < 0 ? -1.0 : 1.0); return true; };
      std::vector<double> br; const int parts = (int)std::min(64.0, std::max(2.0, std::ceil(m / 4))); for (int i = 0; i <= parts; ++i) br.push_back(m * i / parts); double off = 0; if (!fitCurve(on, br, eps, c, &off, 800)) continue; gap += off; t0 = c.k.lo(); t1 = c.k.hi(); }
    out.line = true; out.c = c; out.t0 = t0; out.t1 = t1; out.tol = std::max(tol, gap); return true; }
  return false; }

// Places where two faces touch and no curve of theirs tells it: from every place of a grid over the one from which the other is nearer than from those
// round it, down to where the gap is smallest. tell(p): a touch there (placeOf says which). Two that go through one another there: no touch
inline void seek(const Surf& a, const Surf& b, UV lo, UV hi, const Box& box, double tol, double L, const std::function<void(const P3&)>& tell) {
  const int N = 16; std::vector<double> d((size_t)((N + 1) * (N + 1))); std::vector<P3> q(d.size()); for (int i = 0; i <= N; ++i) for (int j = 0; j <= N; ++j) { const size_t k = (size_t)(i * (N + 1) + j); q[k] = a.eval(lo.u + (hi.u - lo.u) * (i + 0.013) / (N + 0.026), lo.v + (hi.v - lo.v) * (j + 0.013) / (N + 0.026)); }
  // how far off the other is asked only of the places the box lets through, and of those round them
  std::vector<char> had(d.size(), 0); const auto off = [&](size_t k) { if (!had[k]) { had[k] = 1; d[k] = offSurf(b, q[k]); } return d[k]; };
  Box w = box; w.grow(10 * tol); for (int i = 0; i <= N; ++i) for (int j = 0; j <= N; ++j) { const size_t k = (size_t)(i * (N + 1) + j); double far = 0; const auto round = [&](const auto& f) { for (int x = std::max(0, i - 1); x <= std::min(N, i + 1); ++x) for (int y = std::max(0, j - 1); y <= std::min(N, j + 1); ++y) f((size_t)(x * (N + 1) + y)); }; round([&](size_t m) { far = std::max(far, dist(q[m], q[k])); });
      { Box z = w; z.grow(2 * far); Box p; p.add(q[k]); if (!p.meets(z)) continue; } bool least = true; round([&](size_t m) { if (least && off(m) < off(k)) least = false; }); if (!least) continue;
      for (double s : {1.0, 0.2, 0.04}) { Spot o; if (!settle(a, b, q[k], s * L, tol, o)) continue; if (!o.flat2 && o.l1 * o.l2 < 0) break; Box p; p.add(o.p); if (p.meets(w)) tell(o.p); break; } } }

// ---- on which stretches of a line something holds. key(p, band): -1 no; else what it is that holds (a stretch ends where that changes). band: how far
// from a border counts as on it. marks: parameters at which borders come near the line. Closed and round once: may go on over the end (circles)
struct Stretch { double t0, t1; int key; };
inline std::vector<Stretch> stretches(const Curve& c, double t0, double t1, bool closed, std::vector<double> marks, const std::function<int(const P3&, double)>& key, double tol) {
  const double T = t1 - t0; std::vector<double> m; for (double t : marks) if (t > t0 && t < t1) m.push_back(t); for (int i = 0; i <= 24; ++i) m.push_back(t0 + T * i / 24); std::sort(m.begin(), m.end()); std::vector<double> k{m[0]}; for (double t : m) if (dist(c.eval(t), c.eval(k.back())) > 4 * tol) k.push_back(t); if (k.size() < 2) return {}; k.back() = t1;
  std::vector<int> on; for (size_t i = 0; i + 1 < k.size(); ++i) { int a = key(c.eval(k[i] + 0.5 * (k[i + 1] - k[i])), 1.5 * tol); for (double f : {0.13, 0.87}) if (a < 0) a = key(c.eval(k[i] + f * (k[i + 1] - k[i])), 1.5 * tol); on.push_back(a); }
  auto edge = [&](double in, double out, int w) { for (int it = 0; it < 60; ++it) { const double x = 0.5 * (in + out); (key(c.eval(x), 0) == w ? in : out) = x; } return in; };  // from a place where it holds to one where it does not
  std::vector<Stretch> r; for (size_t i = 0; i < on.size(); ++i) { if (on[i] < 0) continue; size_t j = i; while (j + 1 < on.size() && on[j + 1] == on[i]) ++j; Stretch s{k[i], k[j + 1], on[i]}; auto hold = [&](size_t q, double& x) { for (double f : {0.5, 0.13, 0.87}) { x = k[q] + f * (k[q + 1] - k[q]); if (key(c.eval(x), 0) == on[i]) return true; } return false; }; double x;
    if (hold(i, x)) s.t0 = i || key(c.eval(k[0]), 0) != on[i] ? edge(x, i ? k[i - 1] + 0.5 * (k[i] - k[i - 1]) : k[0], on[i]) : k[0]; if (hold(j, x)) s.t1 = j + 1 < on.size() || key(c.eval(k.back()), 0) != on[i] ? edge(x, j + 1 < on.size() ? k[j + 1] + 0.5 * (k[j + 2] - k[j + 1]) : k.back(), on[i]) : k.back(); r.push_back(s); i = j; }
  // one that stops within a hair of the next: one
  for (size_t i = 0; i + 1 < r.size();) if (r[i].key == r[i + 1].key && dist(c.eval(r[i].t1), c.eval(r[i + 1].t0)) <= 10 * tol) { r[i].t1 = r[i + 1].t1; r.erase(r.begin() + (long long)i + 1); } else ++i;
  if (closed && c.kind == Curve::Circle && r.size() > 1 && r[0].key == r.back().key && r[0].t0 <= t0 && r.back().t1 >= t1) { r[0].t0 = r.back().t0 - T; r.pop_back(); } return r; }
struct Border { const Curve* c; double t0, t1; };
inline void marksOf(const Curve& c, double t0, double t1, const std::vector<Border>& l, double tol, std::vector<double>& out) { Box b = curveBox(c, t0, t1); b.grow(10 * tol); for (const Border& e : l) { if (!curveBox(*e.c, e.t0, e.t1).meets(b)) continue; between(c, t0, t1, *e.c, e.t0, e.t1, e.c->kind == Curve::Line && c.kind == Curve::Line ? 1 : 12, [&](double t, double, double d) { if (d <= 10 * tol) out.push_back(t); }); } }

// ---- a solid and its places
inline void add(std::vector<Contact>& to, const std::vector<Contact>& l, int faces) { for (Contact c : l) { c.fa += faces; c.fb += faces; to.push_back(std::move(c)); } }

struct Faces { const Solid& S; std::vector<std::unique_ptr<Domain>> d; std::vector<Box> b; explicit Faces(const Solid& s) : S(s), d(s.f.size()) { for (size_t f = 0; f < s.f.size(); ++f) b.push_back(faceBox(s, (int)f)); }
  // 1 inside, 0 on the border, -1 not on it
  int on(int f, const P3& p, double band) { if (f < 0 || f >= (int)S.f.size()) return -1; Box q = b[(size_t)f]; q.grow(band); if (p.x < q.lo.x || p.y < q.lo.y || p.z < q.lo.z || p.x > q.hi.x || p.y > q.hi.y || p.z > q.hi.z) return -1; if (offSurf(S.f[(size_t)f].s, p) > band) return -1; auto& D = d[(size_t)f]; if (!D) D.reset(new Domain(faceDomain(S, f))); return D->where(p, band); }
  bool holds(int f, const Contact& c, double band) { if (!c.line) return on(f, c.p, band) >= 0; int rim = 0; for (int i = 0; i <= 12; ++i) { const int w = on(f, at(c, i / 12.0), band); if (w < 0) return false; if (w == 0 && i && i < 12) ++rim; } return rim == 0 || rim == 11; } };  // (all inside, or all along an edge)
inline bool holds(const Solid& S, const Contact& c, double tol) { Faces F(S); const double band = 2 * std::max(tol, c.tol); return c.fa != c.fb && F.holds(c.fa, c, band) && F.holds(c.fb, c, band); }

// kept: of each face of R its number in `was` (empty: not told)
inline void follow(const Solid& was, const Solid& R, std::vector<Contact>& l, double tol, const std::vector<int>& kept = {}) {
  if (l.empty()) return; Faces F(R); std::map<int, int> to; if (!kept.empty()) for (size_t i = 0; i < kept.size(); ++i) to[kept[i]] = (int)i; const bool alike = kept.empty() && was.f.size() == R.f.size();
  for (Contact& c : l) { const double band = 2 * std::max(tol, c.tol); const P3 m = at(c, 0.47); auto same = [&](int g, int old) { return g >= 0 && g < (int)R.f.size() && F.holds(g, c, band) && dot(outward(R.f[(size_t)g], m), outward(was.f[(size_t)old], m)) > 1 - 1e-6; };
    std::vector<int> cand[2]; for (int z = 0; z < 2; ++z) { const int old = z ? c.fb : c.fa; int g = alike ? old : -1; const auto it = to.find(old); if (it != to.end()) g = it->second; if (g >= 0 && same(g, old)) { cand[z] = {g}; continue; } for (int f = 0; f < (int)R.f.size(); ++f) if (same(f, old)) cand[z].push_back(f); }
    // (two that share an edge there belong together: no touch between those)
    auto joined = [&](int x, int y) { if (c.line) return false; std::set<int> e; for (const Ring& r : R.f[(size_t)x].rings) for (const Half& h : r.h) { double d; const Edge& q = R.e[(size_t)h.e]; closestOnCurve(q.c, q.t0, q.t1, c.p, &d); if (d <= band) e.insert(h.e); } for (const Ring& r : R.f[(size_t)y].rings) for (const Half& h : r.h) if (e.count(h.e)) return true; return false; };
    int a = -1, b = -1; for (int strict = 1; strict >= 0 && a < 0; --strict) for (int x : cand[0]) { for (int y : cand[1]) if (x != y && a < 0 && (!strict || !joined(x, y))) { a = x; b = y; } }
    if (a < 0) throw FastError("config", "a place where the solid touches itself is not there any more as a whole"); c.fa = a; c.fb = b; } }

// an operation that knows nothing of the places. edges: those it works on; none of them may come near one
template <class F> Solid keeping(const Solid& S, const std::vector<int>& edges, F f) {
  Solid A = S; std::vector<Contact> l = std::move(A.contacts); A.contacts.clear(); for (int e : edges) if (e >= 0 && e < (int)S.e.size()) for (const Contact& c : l) { const Edge& q = S.e[(size_t)e]; const double near = 10 * std::max({S.tol, q.tol, c.tol}); double d; if (c.line) d = between(c.c, c.t0, c.t1, q.c, q.t0, q.t1, 12, nullptr); else closestOnCurve(q.c, q.t0, q.t1, c.p, &d); if (d <= near) throw FastError("config", "the edge runs into a place where the solid touches itself"); }
  Solid R = f(A); follow(S, R, l, S.tol); R.contacts = std::move(l); return R; }
// the places of S over the parts it fell into: each goes to the one that has it whole. false: one of them is in none
inline bool share(const Solid& S, const std::vector<Solid*>& parts) { bool all = true; for (Solid* p : parts) p->contacts.clear(); for (const Contact& c : S.contacts) { bool had = false; for (Solid* p : parts) { if (had) break; std::vector<Contact> one{c}; try { follow(S, *p, one, S.tol); } catch (const FastError&) { continue; } p->contacts.push_back(one[0]); had = true; } all = all && had; } return all; }
// for those that do not carry the places on
inline void none(const Solid& S, const char* what) { if (!S.contacts.empty()) throw FastError("config", std::string(what) + ": the solid touches itself in a line or a point, which this operation does not carry on"); }

}  // namespace ftouch
}  // namespace fb
