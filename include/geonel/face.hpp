// geonel/face.hpp — a face of the fast B-rep in its (u, v): the rings as polylines, inside or outside, a point inside,
// boxes, samples. Used by the Boolean (boolean.hpp), the check and the volume.
//
//   sampleCurve(c, t0, t1, sag, out)   parameters and points along a curve, the chord off by at most about sag
//   edgeBox(edge)                      a box that holds the edge (not always the smallest)
//   closestOnCurve(c, t0, t1, p, &d)   the parameter of the point of c in [t0, t1] nearest to p (d: the distance)
//   faceArcs(solid, f)                 the rings of a face as arcs, the SEAMS taken out: an edge that the face uses both
//                                      ways is no border of it. A cylinder with a seam becomes two circles; a sphere
//                                      with a seam nothing at all (= the whole surface).
//   Domain(surface, flip, loops, sag)  the region of the surface to the left of the loops (seen from outside)
//     .loops[i].q                      loop i as a polyline of (u, v), UNWRAPPED: it runs on over the seam, so the last point
//                                      is the first plus a whole number of periods; .seg[k]: which arc, which t, how far
//                                      the straight segment in (u, v) is from the arc in space
//     .where(p, tol, &hit)             1 inside, 0 on the border (nearer than max(tol, the arc's own) in space), -1 outside;
//                                      p is a point on (or near) the surface. Near the border the true curve decides.
//     .inside(q, p)                    a point well inside (the best of some scan lines); false: none found
//     .lines(x)                        the crossings of the loops with one scan line (see below)
//     .topIn                           is the end of the scan lines (v = +infinity, the north pole, the apex) inside
//   faceDomain(solid, f, sag)          the same for a face of a solid
//   faceBox(solid, f)                  a box that holds the face
//
// How inside is told: a scan line x = const runs from the point to the end of the domain, every crossing of a loop
// changes the side. x is u and y is v; for a surface closed in v only they are exchanged (swap). On a sphere the
// scan line ends in the north pole, on a cone it may run through the apex: a loop round the pole is a closed curve of
// the (u, v) cylinder like any other, `topIn` tells what is above it. On a torus (closed both ways) the path goes up to a fixed
// line and along it to a fixed point whose side is known.
#pragma once
#include <array>
#include <cstring>
#include "core.hpp"
#include <memory>

namespace geonel {

struct Samples { std::vector<double> t; std::vector<P3> p; };

inline double curveScale(const Curve& c) { return c.kind == Curve::Circle || c.kind == Curve::Ellipse ? std::max(std::fabs(c.r), std::fabs(c.r2)) : 0; }

// first parameters: enough that a segment is a simple arc (the surface side refines further)
inline void curveBreaks(const Curve& c, double t0, double t1, std::vector<double>& t, double turn = 0.8) {
  t.clear(); t.push_back(t0);
  if (c.kind == Curve::Circle || c.kind == Curve::Ellipse) { const int n = std::max(1, (int)std::ceil((t1 - t0) / turn)); for (int i = 1; i < n; ++i) t.push_back(t0 + (t1 - t0) * i / n); }
  else if (c.kind == Curve::BSpline) { const int m = c.k.deg <= 1 ? 1 : c.k.deg; for (int i = c.k.deg; i < c.k.count(); ++i) { const double a = c.k.t[(size_t)i], b = c.k.t[(size_t)i + 1]; if (!(b > a)) continue; for (int j = 0; j < m; ++j) { const double x = a + (b - a) * j / m; if (x > t0 + 1e-9 * (t1 - t0) && x < t1 - 1e-9 * (t1 - t0)) t.push_back(x); } } }
  else if (c.kind == Curve::Chain) { for (int i = (int)std::floor(t0) + 1; i < t1; ++i) if (i > t0 + 1e-6 && i < t1 - 1e-6) t.push_back(i); }
  t.push_back(t1); }

inline void sampleCurve(const Curve& c, double t0, double t1, double sag, Samples& o) {
  std::vector<double> b; curveBreaks(c, t0, t1, b); o.t.clear(); o.p.clear(); o.t.push_back(t0); o.p.push_back(c.eval(t0));
  struct R { static void go(const Curve& c, double sag, double a, double b, const P3& pa, const P3& pb, int depth, Samples& o) {
      if (c.kind != Curve::Line && depth < 14) { const double m = 0.5 * (a + b); const P3 pm = c.eval(m); if (norm(pm - (pa + pb) * 0.5) > sag) { go(c, sag, a, m, pa, pm, depth + 1, o); go(c, sag, m, b, pm, pb, depth + 1, o); return; } }
      o.t.push_back(b); o.p.push_back(pb); } };
  for (size_t i = 1; i < b.size(); ++i) { const P3 pa = o.p.back(); R::go(c, sag, b[i - 1], b[i], pa, c.eval(b[i]), 0, o); } }

inline Box curveBox(const Curve& c, double t0, double t1) {
  Box B; B.add(c.eval(t0)); B.add(c.eval(t1));
  if (c.kind == Curve::Circle || c.kind == Curve::Ellipse) { const double ax[3] = {c.f.x.x * c.r, c.f.x.y * c.r, c.f.x.z * c.r}, ay[3] = {c.f.y.x * c.r2, c.f.y.y * c.r2, c.f.y.z * c.r2};
    for (int k = 0; k < 3; ++k) { const double e = std::atan2(ay[k], ax[k]); for (int h = 0; h < 2; ++h) { double t = e + h * PI; t += TWO_PI * std::ceil((t0 - t) / TWO_PI); if (t < t1) B.add(c.eval(t)); } } }
  else if (c.kind == Curve::BSpline) { const int a = c.k.span(std::min(std::max(t0, c.k.lo()), c.k.hi())), b = c.k.span(std::min(std::max(t1, c.k.lo()), c.k.hi())); for (int i = a - c.k.deg; i <= b; ++i) B.add(c.cp[(size_t)i]); }
  else if (c.kind == Curve::Chain) { double L = 0; for (int i = std::max(0, (int)std::floor(t0)); i <= std::min((int)c.pts.size() - 1, (int)std::ceil(t1)); ++i) { B.add(c.pts[(size_t)i]); if (i) L = std::max(L, dist(c.pts[(size_t)i], c.pts[(size_t)i - 1])); } B.grow(0.05 * L); }
  return B; }
inline Box edgeBox(const Edge& e) { Box B = curveBox(e.c, e.t0, e.t1); B.grow(e.tol); return B; }

inline double unit01(double f) { return !(f > 0) ? 0 : f < 1 ? f : 1; }  // also of 0 / 0: a side of no length
inline double closestFromSample(const Curve& c, const std::vector<double>& b, size_t k, double best, double t0, double t1, const P3& p, double* d);
// A B-spline that bends sharply in few spans: three places to a span do not tell on which bend the foot lies. b: the places that were looked at, t: the answer, best: how far. Between two neighbours the curve is off
// its chord by no more than h h / 8 of its greatest second derivative (the control points of that): where a chord less that is not nearer than the answer, nothing is. What is left is halved. Only a foot that is clearly nearer
// takes the place of the answer
// box: every 32 of the stretches from one place to the next (stretch i: from i - 1 to i) in a ball; most: the largest bulge of one of them, once m is known
struct CurveLooks {
  static constexpr size_t Many = 32; struct Ball { P3 o; double r = 0; mutable double most = 0; }; std::vector<Ball> ball;
  void balls() { ball.clear(); for (size_t a = 1; a < q.size(); a += Many) { const size_t e = std::min(q.size(), a + Many); Box x; for (size_t i = a - 1; i < e; ++i) x.add(q[i]); Ball B; B.o = (x.lo + x.hi) * 0.5; for (size_t i = a - 1; i < e; ++i) B.r = std::max(B.r, dist(q[i], B.o)); B.r *= 1 + 1e-9; ball.push_back(B); } }
  std::vector<double> b; std::vector<P3> q; std::vector<double> len; mutable std::vector<double> m, reach, bend; mutable double l = -1; };  // the places, the points there, and how far each is from the one before. m, reach, l: closestElsewhere's, the same for every point that is asked for: how much the curve bends at most from each place to the next, how far it can go from the first of the two, and how long it is
// How much the curve bends at most (its second derivative) over the span s, by its own control points alone: told from the middle one of them, O. A(t) = the sum of w (P - O), w(t): C - O = A / w, so
// C' = (A' - w' (C - O)) / w and C'' = (A'' - 2 w' C' - w'' (C - O)) / w. Each of the derivatives is no more than the greatest of its control points
inline double bendOver(const Curve& c, int s) {
  const int g = c.k.deg; const std::vector<double>& K = c.k.t; const bool even = c.w.empty(); const P3 O = c.cp[(size_t)(s - g / 2)]; double R = 0, low = 1e300, A[3] = {0, 0, 0}, W[3] = {0, 0, 0}; auto w = [&](int j) { return even ? 1.0 : c.w[(size_t)j]; }; auto a = [&](int j) { return (c.cp[(size_t)j] - O) * w(j); };
  auto a1 = [&](int j) { const double l = K[(size_t)(j + g + 1)] - K[(size_t)(j + 1)]; return l > 0 ? (a(j + 1) - a(j)) * (g / l) : P3{}; }; auto w1 = [&](int j) { const double l = K[(size_t)(j + g + 1)] - K[(size_t)(j + 1)]; return l > 0 ? (w(j + 1) - w(j)) * (g / l) : 0; };
  for (int j = s - g; j <= s; ++j) { R = std::max(R, dist(c.cp[(size_t)j], O)); low = std::min(low, w(j)); } for (int j = s - g; j < s; ++j) { A[1] = std::max(A[1], norm(a1(j))); W[1] = std::max(W[1], std::fabs(w1(j))); }
  for (int j = s - g; j + 2 <= s; ++j) { const double l = K[(size_t)(j + g + 1)] - K[(size_t)(j + 2)]; if (l > 0) { A[2] = std::max(A[2], norm(a1(j + 1) - a1(j)) * ((g - 1) / l)); W[2] = std::max(W[2], std::fabs(w1(j + 1) - w1(j)) * ((g - 1) / l)); } }
  if (!(low > 0)) return 1e300; const double C1 = (A[1] + W[1] * R) / low; return (A[2] + 2 * W[1] * C1 + W[2] * R) / low; }
// The same search to its end, for the few points where the one below stops short: every stretch is halved till nothing on it can be nearer than the answer by a millionth
// (and by tiny: on the curve or almost, the last digits would only be stirred). (A stretch as good as straight is not done
// with one descent: far from the curve the nearest place of it may not be at the foot of the first slope. L.bend: below 0 where nothing is to be looked for)
inline double closestToTheEnd(const Curve& c, const CurveLooks& L, double t, double& best, const P3& p, double tiny) {
  const std::vector<double>& b = L.b; if (L.bend.size() != b.size()) { L.bend.assign(b.size(), 0); int span = -1; double m = 0; for (size_t i = 1; i < b.size(); ++i) { const int s = c.k.span(0.5 * (b[i - 1] + b[i])); if (s != span) { span = s; m = bendOver(c, s); } L.bend[i] = m; } }
  struct Piece { double a, b, m; P3 pa, pb; double low; }; static thread_local std::vector<Piece> q; q.clear(); auto low = [&](Piece& x) { const P3 w = x.pb - x.pa; const double ww = dot(w, w), f = ww > 0 ? unit01(dot(p - x.pa, w) / ww) : 0, h = x.b - x.a; x.low = dist(x.pa + w * f, p) - 0.125 * h * h * x.m; }; auto open = [&](const Piece& x) { return x.low < best - std::max(1e-6 * best, tiny); }; auto later = [](const Piece& x, const Piece& y) { return x.low > y.low; };
  for (size_t i = 1; i < b.size(); ++i) { if (L.bend[i] < 0) continue; Piece x{b[i - 1], b[i], L.bend[i], L.q[i - 1], L.q[i], 0}; low(x); if (open(x)) q.push_back(x); } std::make_heap(q.begin(), q.end(), later);
  for (int n = 0; n < 20000 && !q.empty() && open(q.front()); ++n) { std::pop_heap(q.begin(), q.end(), later); const Piece x = q.back(); q.pop_back(); const double u = 0.5 * (x.a + x.b); if (!(u > x.a && u < x.b)) continue; const P3 pm = c.eval(u); const double du = dist(pm, p);
    if (du < best - std::max(1e-6 * best, tiny)) { double v = u, dv = du; for (int it = 0; it < 24; ++it) { P3 w; const P3 z = c.eval(v, &w); const double ww = dot(w, w); if (!(ww > 0)) break; double st = -dot(z - p, w) / ww, n_ = v, dn = dv; for (int k = 0; k < 8; ++k, st *= 0.5) { n_ = std::min(b.back(), std::max(b[0], v + st)); dn = dist(c.eval(n_), p); if (dn < dv) break; } if (!(dn < dv)) break; const double went = std::fabs(n_ - v); v = n_; dv = dn; if (went <= 1e-14 * (b.back() - b[0])) break; } best = dv; t = v; }
    for (Piece y : {Piece{x.a, u, x.m, x.pa, pm, 0}, Piece{u, x.b, x.m, pm, x.pb, 0}}) { low(y); if (open(y)) { q.push_back(y); std::push_heap(q.begin(), q.end(), later); } } }
  return t; }
inline double closestElsewhere(const Curve& c, const CurveLooks& L, double t, double& best, const P3& p) {
  const std::vector<double>& b = L.b; const int g = c.k.deg; if (g < 1 || b.size() < 2 || L.q.size() != b.size()) return t; { if (L.l < 0) { L.l = 0; for (size_t i = 1; i < b.size(); ++i) L.l += dist(L.q[i - 1], L.q[i]); } if (best <= 1e-10 * L.l) return t; }  // (on it: nothing is nearer)
  if (g < 2) return closestToTheEnd(c, L, t, best, p, 1e-9 * L.l);  // (straight from place to place)
  const std::vector<double>& K = c.k.t; struct Piece { double a, b, m; P3 pa, pb; }; static thread_local std::vector<Piece> q; q.clear(); int budget = 400; double left = 1e300;  // (left: how near what was let go may still be)
  if (L.m.size() != b.size()) { L.m.assign(b.size(), 0); L.reach.assign(b.size(), 0); double wide = 1; if (!c.w.empty()) { double lo = 1e300, hi = 0; for (double w : c.w) { lo = std::min(lo, w); hi = std::max(hi, w); } wide = lo > 0 ? hi / lo : 1e3; wide = std::min(1e3, wide * wide * (1 + 4 * (wide - 1))); }
    int span = -1; double m = 0; for (size_t i = 1; i < b.size(); ++i) { const int s = c.k.span(0.5 * (b[i - 1] + b[i])); if (s != span) { span = s; m = 0; auto one = [&](int j) { const double l = K[(size_t)(j + g + 1)] - K[(size_t)(j + 1)]; return l > 0 ? (c.cp[(size_t)j + 1] - c.cp[(size_t)j]) * (g / l) : P3{}; }; for (int j = s - g; j + 2 <= s; ++j) { const double l = K[(size_t)(j + g + 1)] - K[(size_t)(j + 2)]; if (l > 0) m = std::max(m, norm(one(j + 1) - one(j)) * ((g - 1) / l)); } m *= wide; } L.m[i] = m; const double h = b[i] - b[i - 1]; L.reach[i] = (dist(L.q[i - 1], L.q[i]) + 0.125 * h * h * m) * (1 + 1e-9); }
    for (size_t j = 0; j < L.ball.size(); ++j) { L.ball[j].most = 0; for (size_t i = 1 + j * CurveLooks::Many; i < std::min(b.size(), 1 + (j + 1) * CurveLooks::Many); ++i) { const double h = b[i] - b[i - 1]; L.ball[j].most = std::max(L.ball[j].most, 0.125 * h * h * L.m[i] * (1 + 1e-9)); } } }
  auto off = [&](const Piece& x) { const P3 w = x.pb - x.pa; const double ww = dot(w, w), f = ww > 0 ? unit01(dot(p - x.pa, w) / ww) : 0, h = x.b - x.a; return dist(x.pa + w * f, p) - 0.125 * h * h * x.m; }; auto open = [&](const Piece& x) { return off(x) < best * (1 - 1e-6); };
  for (size_t i = 1; i < b.size(); ++i) { if (i % CurveLooks::Many == 1 && i / CurveLooks::Many < L.ball.size()) { const CurveLooks::Ball& B = L.ball[i / CurveLooks::Many]; const P3 a = p - B.o; const double far = best + B.r + B.most; if (dot(a, a) > far * far * (1 + 1e-9)) { i += CurveLooks::Many - 1; continue; } }
    const P3 a = p - L.q[i - 1]; const double far = best + L.reach[i]; if (dot(a, a) > far * far * (1 + 1e-9)) continue; const Piece x{b[i - 1], b[i], L.m[i], L.q[i - 1], L.q[i]}; if (open(x)) q.push_back(x); }
  while (!q.empty() && budget > 0) { const Piece x = q.back(); q.pop_back(); if (!open(x)) continue; const double h = x.b - x.a, bulge = 0.125 * h * h * x.m, len = dist(x.pa, x.pb); if (bulge <= 0.02 * len || bulge <= 1e-3 * best) { double u = x.a + h * 0.5, du = dist(c.eval(u), p); for (int it = 0; it < 12; ++it) { P3 w; const P3 z = c.eval(u, &w); const double ww = dot(w, w); if (!(ww > 0)) break; const double n = std::min(x.b, std::max(x.a, u - dot(z - p, w) / ww)), dn = dist(c.eval(n), p); if (!(dn < du)) break; const double st = std::fabs(n - u); u = n; du = dn; if (st <= 1e-14 * h) break; } for (const auto& z : {std::make_pair(x.a, dist(x.pa, p)), std::make_pair(x.b, dist(x.pb, p))}) if (z.second < du) { u = z.first; du = z.second; } budget -= 6; if (du < best * (1 - 1e-6)) { best = du; t = u; } left = std::min(left, off(x)); continue; }
    const double u = 0.5 * (x.a + x.b); const P3 pm = c.eval(u); --budget; for (const Piece& y : {Piece{x.a, u, x.m, x.pa, pm}, Piece{u, x.b, x.m, pm, x.pb}}) if (open(y)) q.push_back(y); }
  for (const Piece& x : q) if (open(x)) left = 0;
  return left < best - std::max(1e-6 * best, 1e-9 * L.l) ? closestToTheEnd(c, L, t, best, p, 1e-9 * L.l) : t; }
// The places and the points of a B-spline from t0 to t1. One curve is asked for the feet of many points, one after another: those of the last few curves are kept, by each thread for itself, and taken again only
// for a curve that is the same in every number
inline const CurveLooks& looksOf(const Curve& c, double t0, double t1) {
  struct Kept { double t0 = 0, t1 = 0; int deg = -1; std::vector<double> t, w; std::vector<P3> cp; CurveLooks L; }; static thread_local std::array<Kept, 16> kept; static thread_local unsigned turn = 0; static thread_local size_t last = 0;
  auto same = [](const auto& a, const auto& b) { return a.size() == b.size() && (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof a[0]) == 0); };
  for (size_t i = 0; i < kept.size(); ++i) { const size_t j = (last + i) % kept.size(); const Kept& k = kept[j]; if (k.deg == c.k.deg && k.t0 == t0 && k.t1 == t1 && same(k.cp, c.cp) && same(k.t, c.k.t) && same(k.w, c.w)) { last = j; return k.L; } }
  last = turn++ % kept.size(); Kept& k = kept[last]; k.deg = -1; k.L.m.clear(); k.L.bend.clear(); k.L.len.clear(); k.L.l = -1; curveBreaks(c, t0, t1, k.L.b, 0.4); k.L.q.clear(); for (double t : k.L.b) { k.L.q.push_back(c.eval(t)); const size_t n = k.L.q.size(); k.L.len.push_back(n > 1 ? dist(k.L.q[n - 2], k.L.q[n - 1]) : 0); } k.L.balls(); k.t0 = t0; k.t1 = t1; k.t = c.k.t; k.w = c.w; k.cp = c.cp; k.deg = c.k.deg; return k.L; }
inline double closestOnCurve1(const Curve& c, double t0, double t1, const P3& p, double* d, int cuts, const CurveLooks* seen = nullptr);
// An ellipse: the nearest place of all of it lies in the quarter that p is over, and in that quarter there is one place only from which the way to p goes square off. Is it that one (cheap to ask; from within, on an axis or almost, the end of the axis is square off too, but
// farthest of all beside it)? If not, the search to the end:
// the second derivative is no longer than the long half axis
inline double closestOnEllipse(const Curve& c, double t0, double t1, double t, double& best, const P3& p) {
  const double r = std::max(std::fabs(c.r), std::fabs(c.r2)); if (best <= 1e-9 * r) return t; if (t > t0 && t < t1) { P3 g; const P3 w = c.eval(t, &g) - p; const double s = dot(w, g), x = dot(p - c.f.o, c.f.x), y = dot(p - c.f.o, c.f.y); if (s * s <= 1e-8 * best * best * dot(g, g) && dot(g, g) - dot(w, w + p - c.f.o) > 1e-6 * dot(g, g) && x * c.r * std::cos(t) >= 0 && y * c.r2 * std::sin(t) >= 0) return t; }
  CurveLooks L; curveBreaks(c, t0, t1, L.b, 0.4); for (double x : L.b) L.q.push_back(c.eval(x)); L.bend.assign(L.b.size(), r); return closestToTheEnd(c, L, t, best, p, 1e-9 * r); }
// A chain of points: from one to the next it is a curve that turns no more than its chords do about there. Past the two stretches beside the answer: may one of the others be nearer?
inline double closestOnChain(const Curve& c, double t0, double t1, double t, double& best, const P3& p) {
  const int n = (int)c.pts.size(), i0 = std::max(0, (int)std::floor(t0)), i1 = std::min(n - 1, (int)std::ceil(t1)); if (i1 - i0 < 3) return t; double all = 0; for (int i = i0; i < i1; ++i) all += dist(c.pts[(size_t)i], c.pts[(size_t)i + 1]); if (best <= 1e-9 * all) return t; auto turn = [&](int i) { if (i < 1 || i + 1 >= n) return 0.0; const P3 a = c.pts[(size_t)i] - c.pts[(size_t)i - 1], b = c.pts[(size_t)i + 1] - c.pts[(size_t)i]; return norm(cross(a, b)) / std::max(1e-300, dot(a, b) > 0 ? dot(a, b) : 1e-300); };
  // is the answer at the bottom there (the way to p square off, or the way on from an end uphill)? Else its own two stretches are looked through as well
  bool down = true; { const double h = 1e-4, a = std::max(t0, t - h), e = std::min(t1, t + h); const P3 x = c.eval(a), y = c.eval(e), g = y - x; if (a > t0 && e < t1) { const double s = dot(c.eval(t) - p, g); down = s * s <= 1e-7 * best * best * dot(g, g); } else down = std::min(dist(x, p), dist(y, p)) >= best * (1 - 1e-9); }
  CurveLooks L; for (int i = i0; i < i1; ++i) { if (down && i + 1 > t - 1 && i < t + 1) continue; const P3 &a = c.pts[(size_t)i], w = c.pts[(size_t)i + 1] - a; const double ww = dot(w, w), f = ww > 0 ? unit01(dot(p - a, w) / ww) : 0, far = dist(a + w * f, p), len = std::sqrt(ww); if (far - 0.25 * len >= best * (1 - 1e-6)) continue; const double bulge = len * std::min(0.25, 0.25 * std::max(turn(i), turn(i + 1))); if (far - bulge >= best * (1 - 1e-6)) continue;
    const double u = std::max(t0, (double)i), v = std::min(t1, i + 1.0); if (!(v - u > 1e-9)) continue; if (L.b.empty() || L.b.back() != u) { L.b.push_back(u); L.q.push_back(c.eval(u)); L.bend.push_back(-1); } L.b.push_back(v); L.q.push_back(c.eval(v)); L.bend.push_back(8 * bulge); }
  return L.b.empty() ? t : closestToTheEnd(c, L, t, best, p, 1e-9 * all); }
inline double closestOnCurve(const Curve& c, double t0, double t1, const P3& p, double* d = nullptr, int cuts = 0) {
  if (!cuts && (c.kind == Curve::Ellipse || c.kind == Curve::Chain)) { double best = 0; double t = closestOnCurve1(c, t0, t1, p, &best, 0); t = c.kind == Curve::Ellipse ? closestOnEllipse(c, t0, t1, t, best, p) : closestOnChain(c, t0, t1, t, best, p); if (d) *d = best; return t; }
  if (c.kind != Curve::BSpline || cuts) return closestOnCurve1(c, t0, t1, p, d, cuts); const CurveLooks& seen = looksOf(c, t0, t1); double best = 0; const double t = closestOnCurve1(c, t0, t1, p, &best, 0, &seen), u = closestElsewhere(c, seen, t, best, p); if (d) *d = best; return u; }
inline double closestOnCurve1(const Curve& c, double t0, double t1, const P3& p, double* d, int cuts, const CurveLooks* seen) {
  if (c.kind == Curve::Line) { const double t = std::min(std::max(dot(p - c.f.o, c.f.x), t0), t1); if (d) *d = dist(c.eval(t), p); return t; }
  if (c.kind == Curve::Circle) { const P3 l = c.f.local(p); double t = std::atan2(l.y, l.x); const double m = 0.5 * (t0 + t1); t += TWO_PI * std::round((m - t) / TWO_PI);
    if (t < t0 || t > t1) { const double a = dist(c.eval(t0), p), b = dist(c.eval(t1), p); if (d) *d = std::min(a, b); return a <= b ? t0 : t1; } if (d) *d = dist(c.eval(t), p); return t; }
  std::vector<double> own; if (seen) {} else if (cuts > 0) { for (int i = 0; i <= cuts; ++i) own.push_back(t0 + (t1 - t0) * i / cuts); } else curveBreaks(c, t0, t1, own, 0.4); const std::vector<double>& b = seen ? seen->b : own;
  // the nearest sample, then golden section round it, then Newton on the chord derivative
  size_t k = 0, side = 0; double best = 1e300, chord = 1e300, best2 = 1e300, chord2 = 1e300, was = 0; P3 last;  // (best2, chord2: what is more than that, squared, is surely farther; else the distance itself is asked)
  // (seen: near is no less than the way to the nearest place. A ball farther off than that holds neither the nearest place nor the nearest stretch, so nothing is told otherwise without it)
  double near = 1e300; if (seen) for (const CurveLooks::Ball& B : seen->ball) near = std::min(near, dist(p, B.o) + B.r);
  for (size_t i = 0; i < b.size(); ++i) { if (seen && i % CurveLooks::Many == 1 && i / CurveLooks::Many < seen->ball.size()) { const CurveLooks::Ball& B = seen->ball[i / CurveLooks::Many]; const P3 a = p - B.o; const double far = near * (1 + 1e-9) + B.r; if (dot(a, a) > far * far * (1 + 1e-9)) { i = std::min(b.size(), i + CurveLooks::Many) - 1; last = seen->q[i]; const P3 z = last - p; was = dot(z, z); continue; } }
    const P3 q = seen ? seen->q[i] : c.kind == Curve::Chain && b[i] == std::floor(b[i]) ? c.pts[(size_t)b[i]] : c.eval(b[i]); const P3 a = q - p; const double aa = dot(a, a), before = was; was = aa; if (!(aa > best2)) { const double x = norm(a); if (x < best) { best = x; k = i; best2 = x * x * (1 + 1e-12); } } if (i) { if (seen) { const double far = chord + seen->len[i]; if (before > far * far * (1 + 1e-9)) { last = q; continue; } } const P3 w = q - last; const double f = unit01(dot(p - last, w) / dot(w, w)); const P3 g = last + w * f - p; if (!(dot(g, g) > chord2)) { const double y = norm(g); if (y < chord) { chord = y; side = i; chord2 = y * y * (1 + 1e-12); } } } last = q; }
  // a closed curve: the foot may lie on the other side of the point where it closes
  if (k == 0 && b.size() > 2 && dist(c.eval(b.back()), p) <= best * (1 + 1e-9) + 1e-300) { double d1, d2; const double t2 = closestOnCurve(c, b[b.size() - 2], t1, p, &d2, 1), a1 = closestOnCurve(c, t0, b[1], p, &d1, 1); if (d) *d = std::min(d1, d2); return d2 < d1 ? t2 : a1; }
  // a long stretch that goes by p, while the nearest sample lies on another bend (the two arms of a thin ellipse): both are looked at
  if (cuts == 0 && side != k && side != k + 1 && chord < best * (1 - 1e-9)) { double d1, d2; const double a = closestFromSample(c, b, k, best, t0, t1, p, &d1), e = closestOnCurve(c, b[side - 1], b[side], p, &d2, c.kind == Curve::Chain ? 1 : 3); if (d) *d = std::min(d1, d2); return d2 < d1 ? e : a; }
  return closestFromSample(c, b, k, best, t0, t1, p, d); }
// from b[k], the nearest of the samples b, at the distance best
inline double closestFromSample(const Curve& c, const std::vector<double>& b, size_t k, double best, double t0, double t1, const P3& p, double* d) {
  double lo = b[k ? k - 1 : 0], hi = b[std::min(k + 1, b.size() - 1)], t = b[k];
  if (c.kind == Curve::Chain) {  // the foot on the two neighbouring chords, then along the true curve
    for (int it = 0; it < 12; ++it) { const double h = 1e-3; double a = std::max(t0, t - h), e = std::min(t1, t + h);
      // within one chord: the parameter runs at another speed on the next. At a point between two: the one towards p
      const double nd = std::round(t); if (nd > a && nd < e && !(nd - a > 1e-9 && e - nd > 1e-9)) (e - nd > 1e-9 ? a : e) = nd;  // (the range ends a hair past a point: what is beyond has no length to be led by)
      else if (nd > a && nd < e) { const P3 pn = c.eval(nd); bool up = t > nd; if (std::fabs(t - nd) < 1e-9) up = dot(p - pn, c.eval(e) - pn) > 0; (up ? a : e) = nd; }
      const P3 pa = c.eval(a), pe = c.eval(e), g = pe - pa; const double g2 = dot(g, g); if (!(g2 > 0)) break;
      const double s = dot(p - pa, g) / g2; double tn = std::min(std::max(a + s * (e - a), lo), hi), dn = dist(c.eval(tn), p); for (int half = 0; half < 6 && dn > best; ++half) { tn = 0.5 * (tn + t); dn = dist(c.eval(tn), p); } const double st = std::fabs(tn - t), was = best; if (dn <= best) { best = dn; t = tn; } else break; if (st < 1e-9 || was - best <= 1e-9 * was) break; }
    if (d) *d = best; return t; }
  double g0 = lo, g3 = hi; const double G = 0.6180339887498949;
  for (int it = 0; it < 12; ++it) { const double x1 = g3 - G * (g3 - g0), x2 = g0 + G * (g3 - g0); if (dist(c.eval(x1), p) < dist(c.eval(x2), p)) g3 = x2; else g0 = x1; }
  { const double m = 0.5 * (g0 + g3), dm = dist(c.eval(m), p); if (dm < best) { best = dm; t = m; } }
  for (int it = 0; it < 8; ++it) { P3 g; const P3 q = c.eval(t, &g); const double g2 = dot(g, g); if (!(g2 > 0)) break; const double tn = std::min(std::max(t - dot(q - p, g) / g2, lo), hi); const double dn = dist(c.eval(tn), p); if (!(dn < best)) break; const double st = std::fabs(tn - t); best = dn; t = tn; if (st <= 1e-14 * (hi - lo)) break; }
  if (d) *d = best; return t; }

struct Arc { const Curve* c = nullptr; double t0 = 0, t1 = 1; bool rev = false; double tol = 0; int id = -1; };  // one oriented piece of a border

// the rings of a face without its seams; `poles`: the vertices that are rings of their own (apex), the ones a seam ended in included
inline std::vector<std::vector<Half>> ringsNoSeam(const Face& F, const std::vector<Edge>& E, std::vector<int>* poles = nullptr) {
  std::vector<std::vector<Half>> out; std::vector<Half> h; std::vector<int> nx; bool twin = false;
  for (const Ring& r : F.rings) { if (r.h.empty()) { if (r.pole >= 0 && poles) poles->push_back(r.pole); continue; } const int b = (int)h.size(), n = (int)r.h.size(); for (int i = 0; i < n; ++i) { h.push_back(r.h[(size_t)i]); nx.push_back(b + (i + 1) % n); } }
  std::vector<int> tw(h.size(), -1);
  if (h.size() < 48) { for (size_t i = 0; i < h.size(); ++i) for (size_t j = i + 1; j < h.size(); ++j) if (h[i].e == h[j].e && h[i].rev != h[j].rev) { tw[i] = (int)j; tw[j] = (int)i; twin = true; } }
  else { std::vector<size_t> o(h.size()); for (size_t i = 0; i < o.size(); ++i) o[i] = i; std::sort(o.begin(), o.end(), [&](size_t a, size_t b) { return h[a].e < h[b].e; }); for (size_t i = 0; i + 1 < o.size(); ++i) if (h[o[i]].e == h[o[i + 1]].e && h[o[i]].rev != h[o[i + 1]].rev) { tw[o[i]] = (int)o[i + 1]; tw[o[i + 1]] = (int)o[i]; twin = true; } }
  if (!twin) { for (const Ring& r : F.rings) if (!r.h.empty()) out.push_back(r.h); return out; }
  std::vector<char> done(h.size(), 0); std::vector<int> kept;
  for (size_t i = 0; i < h.size(); ++i) { if (done[i] || tw[i] >= 0) continue; std::vector<Half> l; size_t j = i;
    do { done[j] = 1; l.push_back(h[j]); size_t k = (size_t)nx[j]; int guard = 0; while (tw[k] >= 0 && ++guard < 10000) k = (size_t)nx[(size_t)tw[k]]; j = k; } while (j != i && !done[j]);
    out.push_back(l); }
  if (poles && F.s.kind == Surf::Cone) { std::vector<int> used; for (const auto& l : out) for (const Half& x : l) { used.push_back(E[(size_t)x.e].v0); used.push_back(E[(size_t)x.e].v1); }
    for (size_t i = 0; i < h.size(); ++i) if (tw[i] >= 0) for (int v : {E[(size_t)h[i].e].v0, E[(size_t)h[i].e].v1}) if (std::find(used.begin(), used.end(), v) == used.end() && std::find(poles->begin(), poles->end(), v) == poles->end()) poles->push_back(v); }
  return out; }

inline std::vector<std::vector<Arc>> faceArcs(const Solid& S, int f) {
  std::vector<std::vector<Arc>> L; for (const auto& r : ringsNoSeam(S.f[(size_t)f], S.e)) { L.emplace_back(); for (const Half& h : r) { const Edge& e = S.e[(size_t)h.e]; L.back().push_back({&e.c, e.t0, e.t1, h.rev, e.tol, h.e}); } }
  return L; }

struct Domain {
  struct Seg { int loop = 0, arc = 0; double ta = 0, tb = 0; double dev = 0; };           // arc: index in arcs; ta -> tb along the loop
  struct Loop { std::vector<UV> q; std::vector<Seg> seg; std::vector<int> arcs; int wx = 0, wy = 0; UV lo, hi; double dev = 0, tol = 0; bool boxed = false; };  // q in (x, y); wx, wy: how many periods it winds. lo, hi: the box of q; dev, tol: the largest of its pieces; boxed: these are told (bound(), again after q was changed)
  struct Cross { double y; int dir; int loop; int seg; };                                    // dir +1: the loop runs towards +x there
  const Surf* s = nullptr; bool flip = false, swap = false; double Tx = 0, Ty = 0; int left = 1;  // left: +1 the region is on the left in (x, y)
  std::vector<Arc> arcs; std::vector<Loop> loops; bool topIn = true; double refx = 0, refy = 0; bool refIn = true; double sag = 0; bool settled = false, told = false; unsigned long long stamp = 0;  // settled: what settle() said; stamp: of this build, no two alike (0: nothing is kept of it)

  UV uvOf(double x, double y) const { return swap ? UV{y, x} : UV{x, y}; }
  UV xyOf(const UV& q) const { return swap ? UV{q.v, q.u} : q; }

  Domain() {}
  Domain(const Surf& sf, bool fl, const std::vector<std::vector<Arc>>& L, double sg, bool told_ = false) : told(told_) { build(sf, fl, L, sg); }

  static bool atPole(const Surf& s, const P3& p, double len = 0) {  // u is not told there (len: how long the edge is that ends in p. An end that misses the pole by a hair of it is in the pole: the u of the hair is noise)
    if (s.kind == Surf::Sphere) { const P3 l = s.f.local(p); return std::hypot(l.x, l.y) < std::max(1e-9 * s.r, 1e-5 * len); }
    if (s.kind == Surf::Cone) { const P3 l = s.f.local(p); return std::hypot(l.x, l.y) < 1e-5 * len || std::hypot(l.x, l.y) < 1e-9 * (std::fabs(s.r) + std::fabs(l.z) + 1e-300) || std::fabs(s.r + l.z * std::tan(s.r2)) < 1e-9 * (std::fabs(s.r) + 1e-300); }
    if (s.kind == Surf::BSpline) return poleB(s, s.nearest(p)) != 0;
    return false; }
  static int poleB(const Surf& s, const UV& q0) { UV q = q0; if (s.closedU) q.u -= s.periodU() * std::floor((q.u - s.ku.lo()) / s.periodU()); if (s.closedV) q.v -= s.periodV() * std::floor((q.v - s.kv.lo()) / s.periodV()); P3 d[5]; s.evalB(q.u, q.v, d); return norm(d[0]) * s.periodU() < 1e-7 * norm(d[1]) * s.periodV() ? 1 : norm(d[1]) * s.periodV() < 1e-7 * norm(d[0]) * s.periodU() ? 2 : 0; }  // 1: u is not told there, 2: v

  // the (u, v) of an arc, from `at` on: the points after the first are appended. told: the feet may be told (Follow), not searched for. They differ in the last digits, and what is made from a domain can hang on those (a cut pulled
  // onto a wavy face ended 1e-6 further on, with a hook): only a check, which makes nothing, asks for it
  // an end of an arc of a free form that runs a hair past a pole lies on the other side of it, half a turn from the rest of the arc: the border would run to and fro over half the
  // period there. As the arc comes in (`by`, a place on it close to the end), if that is the same place in space
  void settle(UV& e, const UV& by, const P3& p, double tol) const {
    for (int d = 0; d < 2; ++d) { if (!(d ? s->closedV : s->closedU)) continue; const double T = d ? s->periodV() : s->periodU(); double &x = d ? e.v : e.u, w = (d ? by.v : by.u); const double off = x - w - T * std::round((x - w) / T); if (!(std::fabs(off) > 0.2 * T)) continue;
      UV q = e; (d ? q.v : q.u) = x - off; if (dist(s->evalB(q.u, q.v, nullptr), p) <= std::max(2 * tol, 2 * dist(s->evalB(e.u, e.v, nullptr), p))) x = w; } }

  void trace(const Arc& a, int id, UV* hint, std::vector<UV>& q, std::vector<Seg>& sgs, int loop) {
    std::vector<double> b; curveBreaks(*a.c, a.t0, a.t1, b); if (a.rev) std::reverse(b.begin(), b.end()); Follow line(*s); const bool round = s->closedU || s->closedV;  // (settle() has nothing to do but on a surface that is closed)
    const bool plane = s->kind == Surf::Plane, straight = a.c->kind == Curve::Line && (plane || s->kind == Surf::Cylinder || s->kind == Surf::Cone);
    std::vector<P3> p(b.size()); for (size_t i = 0; i < b.size(); ++i) p[i] = a.c->eval(b[i]);
    double len = 0; for (size_t i = 1; i < p.size(); ++i) len += dist(p[i - 1], p[i]);
    UV h; bool have = false; const bool polar = s->kind == Surf::Sphere || s->kind == Surf::Cone; const bool free = s->kind == Surf::BSpline; if (free) h = told && hint && line.is(*hint, p[0]) ? *hint : s->nearest(p[0], hint); const bool p0 = !plane && (polar ? atPole(*s, p[0], len) : free && poleB(*s, h) != 0);
    if (p0) { const double tm = b[0] + (b[1] - b[0]) * 0.02; h = s->nearest(a.c->eval(tm), free ? nullptr : hint); UV z = s->nearest(p[0], &h); const int k = polar ? 1 : poleB(*s, z); if (k == 1) z.u = h.u; if (k == 2) z.v = h.v; if (free && hint) { if (s->closedU) z.u += s->periodU() * std::round((hint->u - z.u) / s->periodU()); if (s->closedV) z.v += s->periodV() * std::round((hint->v - z.v) / s->periodV()); }
      h = z; have = true; }
    else { if (!free) h = s->nearest(p[0], hint); else if (b.size() > 1) { if (told) line.from(*a.c, b[0], h); if (round) { const double t = b[0] + (b[1] - b[0]) * 0.02; const P3 x = a.c->eval(t); UV by; if (!line.at(t, x, by)) { settle(h, s->nearest(x), p[0], a.tol); } } if (hint) { if (s->closedU) h.u += s->periodU() * std::round((hint->u - h.u) / s->periodU()); if (s->closedV) h.v += s->periodV() * std::round((hint->v - h.v) / s->periodV()); } } have = true; }
    (void)have;
    if (q.empty() || p0 || dist2(q.back(), h) > 0) q.push_back(h);  // (a jump at a pole or a gap at a vertex: a segment of its own, tied to no arc)
    while (sgs.size() + 1 < q.size()) { Seg z; z.loop = loop; z.arc = -1; z.dev = 0; sgs.push_back(z); }
    for (size_t i = 1; i < b.size(); ++i) { UV hh = q.back(); const bool pe = i + 1 == b.size() && polar && atPole(*s, p[i], len); UV e;
      if (pe) { hh = s->nearest(a.c->eval(b[i] + (b[i - 1] - b[i]) * 0.02), &hh); e = s->nearest(p[i], &hh); e.u = hh.u; } else { if (!line.at(b[i], p[i], e)) e = near(p[i], hh, a.tol); const int k = free && i + 1 == b.size() ? poleB(*s, e) : 0; if (k) { hh = s->nearest(a.c->eval(b[i] + (b[i - 1] - b[i]) * 0.02), &hh); e = near(p[i], hh, a.tol); if (k == 1) e.u = hh.u; else e.v = hh.v; } else if (free && round && !line.told() && i + 1 == b.size()) settle(e, s->nearest(a.c->eval(b[i] + (b[i - 1] - b[i]) * 0.02), &hh), p[i], a.tol); }
      go(a, id, loop, b[i - 1], b[i], p[i - 1], p[i], e, straight ? 99 : 0, q, sgs); } }
  static double dist2(const UV& a, const UV& b) { return (a.u - b.u) * (a.u - b.u) + (a.v - b.v) * (a.v - b.v); }
  // the foot of a point of an arc, from the foot before. A small hook in a corner of a free form (1e-6 m, 00000247) holds every
  // search begun there: a foot far off for an arc that lies on the surface is looked for once more from everywhere
  UV near(const P3& p, const UV& h, double tol) const { const UV q = s->nearest(p, &h); if (s->kind != Surf::BSpline) return q; const double d = dist(s->evalB(q.u, q.v, nullptr), p); if (d <= 20 * tol || d <= 1e-3 * sag) return q;
    UV r = s->nearest(p); if (!(dist(s->evalB(r.u, r.v, nullptr), p) < 0.1 * d)) return q; if (s->periodicU()) r.u += s->periodU() * std::round((h.u - r.u) / s->periodU()); if (s->periodicV()) r.v += s->periodV() * std::round((h.v - r.v) / s->periodV()); return r; }
  void go(const Arc& a, int id, int loop, double ta, double tb, P3 pa, const P3& pb, const UV& e, int depth, std::vector<UV>& q, std::vector<Seg>& sgs, double was = 0) {  // pa, pb: the points at ta and tb. was: how far off the piece was that this one is cut from
    double dev = 0; const UV b = q.back();
    if (depth < 99) { const double tm = 0.5 * (ta + tb); const P3 pm = a.c->eval(tm); dev = dist(s->eval(0.5 * (b.u + e.u), 0.5 * (b.v + e.v)), pm);
      const bool wide = (s->periodicU() && std::fabs(e.u - b.u) > 0.45 * s->periodU()) || (s->periodicV() && std::fabs(e.v - b.v) > 0.45 * s->periodV());
      if ((dev > sag || (wide && dev > 1e-3 * sag)) && depth < 24 && (depth < 4 || dist(pa, pb) > dev) && !(depth >= 1 && dev > 0.5 * was && [&] { const UV m = near(pm, b, a.tol); return dist(s->eval(m.u, m.v), s->eval(0.5 * (b.u + e.u), 0.5 * (b.v + e.v))) <= 0.25 * sag; }())) {  // (shorter than it is off: the arc lies that far from the surface; or on the surface the middle is where it should be: an edge that runs on past a corner of the surface stays in that corner however fine it is cut)
        const int k = dev > sag * 6 && depth < 3 ? std::min(6, (int)std::ceil(std::sqrt(dev / sag))) : 2;
        for (int i = 1; i < k; ++i) { const double t = ta + (tb - ta) * i / k, t_ = ta + (tb - ta) * (i - 1) / k; const P3 p = t == tm ? pm : a.c->eval(t); const UV m = near(p, q.back(), a.tol); go(a, id, loop, t_, t, pa, p, m, depth + 1, q, sgs, dev); pa = p; }
        UV z = e; { const UV& l = q.back(); if (s->periodicU()) z.u += s->periodU() * std::round((l.u - z.u) / s->periodU()); if (s->periodicV()) z.v += s->periodV() * std::round((l.v - z.v) / s->periodV()); }
        go(a, id, loop, ta + (tb - ta) * (k - 1) / k, tb, pa, pb, z, depth + 1, q, sgs, dev); return; } }
    if (depth < 99 && !(s->kind == Surf::Plane && (a.c->kind == Curve::Circle || a.c->kind == Curve::Ellipse))) dev = std::max(dev, dist(s->eval(b.u + 0.25 * (e.u - b.u), b.v + 0.25 * (e.v - b.v)), a.c->eval(ta + 0.25 * (tb - ta))));  // (an arc that bends one way and then the other is on its chord in the middle, and off it on both sides. Of a cubic the larger of the two is at least 1 / 2.25 of the most it is off: within the 1.6 here times the 1.5 of whereUV)
    q.push_back(e); Seg z; z.loop = loop; z.arc = id; z.ta = ta; z.tb = tb; z.dev = 1.6 * dev; sgs.push_back(z); }

  // a step along a pole (a sphere's, the apex of a cone) is no way in space: it goes the way that has the region on the left (at the top of v towards
  // lower u, at the bottom towards higher), not the shorter. Half a turn exactly (two lines through the apex of a cone, a great circle through both poles
  // of a sphere) the shorter way is the same for a loop and the loop the other way round, and two regions came out over one another
  void alongPoles(Loop& O) const {
    if (s->kind != Surf::Sphere && s->kind != Surf::Cone) return; const double T = s->periodU();  // (u along x: these are not swapped)
    auto pole = [&](const UV& q) { return atPole(*s, s->eval(q.u, q.v)); };
    // a pole in the middle of an arc (a great circle through it): its u is that of the point before it, and the step on to another u is one of its own
    for (size_t i = 1; i + 1 < O.q.size(); ++i) { if (!pole(O.q[i]) || pole(O.q[i - 1]) || pole(O.q[i + 1])) continue; O.q[i].u = O.q[i - 1].u; if (!(std::fabs(O.q[i + 1].u - O.q[i].u) > 1e-9 * T)) continue;
      Seg z; z.loop = O.seg[i].loop; z.arc = -1; O.q.insert(O.q.begin() + (long long)i + 1, UV{O.q[i + 1].u, O.q[i].v}); O.seg.insert(O.seg.begin() + (long long)i, z); ++i; }
    for (size_t i = 0; i + 1 < O.q.size(); ++i) { const double k = poleTurn(O.q[i], O.q[i + 1]); if (k != 0) for (size_t j = i + 1; j < O.q.size(); ++j) O.q[j].u += k; } }
  // a -> b along a pole the wrong way: the period to add to b (else 0)
  double poleTurn(const UV& a, const UV& b) const {
    if (s->kind != Surf::Sphere && s->kind != Surf::Cone) return 0; const double T = s->periodU(), d = b.u - a.u; if (!(std::fabs(d) > 1e-9 * T) || std::fabs(b.v - a.v) > 1e-9 * (1 + std::fabs(a.v))) return 0;
    if (!atPole(*s, s->eval(a.u, a.v)) || !atPole(*s, s->eval(b.u, b.v))) return 0;
    const bool top = s->kind == Surf::Sphere ? a.v > 0 : std::tan(s->r2) < 0;  // (a cone lies where its radius r + v tan r2 is above 0: the apex below it or above)
    const int want = (top ? -1 : 1) * (flip ? -1 : 1); return (d > 0 ? 1 : -1) == want ? 0 : -std::copysign(T, d); }

  void build(const Surf& sf, bool fl, const std::vector<std::vector<Arc>>& L, double sg) {
    s = &sf; flip = fl; sag = sg; arcs.clear(); loops.clear();
    for (const auto& l : L) { if (l.empty()) continue; Loop O; UV h; bool have = false; const int li = (int)loops.size();
      for (const Arc& a : l) { const int id = (int)arcs.size(); arcs.push_back(a); O.arcs.push_back(id); trace(a, id, have ? &h : nullptr, O.q, O.seg, li); h = O.q.back(); have = true; }
      alongPoles(O); h = O.q.back();
      UV e = O.q.front(); int wu = 0, wv = 0; if (s->periodicU()) { wu = (int)std::llround((h.u - e.u) / s->periodU()); e.u += wu * s->periodU(); const double k = poleTurn(h, e); if (k != 0) { e.u += k; wu += k > 0 ? 1 : -1; } } if (s->periodicV()) { wv = (int)std::llround((h.v - e.v) / s->periodV()); e.v += wv * s->periodV(); }
      { Seg z; z.loop = li; z.arc = -1; O.q.push_back(e); O.seg.push_back(z); }
      O.wx = wu; O.wy = wv; loops.push_back(std::move(O)); }
    swap = s->periodicV() && !s->periodicU();
    if (s->periodicU() && s->periodicV()) { double mx = 0, my = 0; for (const Loop& l : loops) for (size_t i = 0; i + 1 < l.q.size(); ++i) { mx = std::max(mx, std::fabs(l.q[i + 1].u - l.q[i].u) / s->periodU()); my = std::max(my, std::fabs(l.q[i + 1].v - l.q[i].v) / s->periodV()); } swap = my > mx; }
    if (swap) for (Loop& l : loops) { for (UV& q : l.q) std::swap(q.u, q.v); std::swap(l.wx, l.wy); }
    Tx = swap ? (s->periodicV() ? s->periodV() : 0) : (s->periodicU() ? s->periodU() : 0); Ty = swap ? (s->periodicU() ? s->periodU() : 0) : (s->periodicV() ? s->periodV() : 0);
    left = (flip ? -1 : 1) * (swap ? -1 : 1); bLow = -1e300; bHigh = 1e300;
    if (s->kind == Surf::BSpline && Tx > 0 && Ty == 0) { const Knots &kx_ = swap ? s->kv : s->ku, &ky = swap ? s->ku : s->kv; auto at = [&](double k, double y) { const UV q = uvOf(kx_.lo() + k * Tx, y); return s->eval(q.u, q.v); }; for (double y : {ky.lo(), ky.hi()}) { const P3 a = at(0.03, y); const double ref = dist(at(0.03, ky.lo()), at(0.03, 0.5 * (ky.lo() + ky.hi()))) + dist(at(0.03, ky.hi()), at(0.03, 0.5 * (ky.lo() + ky.hi()))); double w = 0; for (double k : {0.23, 0.47, 0.71, 0.88}) w = std::max(w, dist(at(k, y), a)); if (w <= 1e-6 * ref) (y == ky.lo() ? bLow : bHigh) = y; } }
    static std::atomic<unsigned long long> made{0}; stamp = ++made; bound(); settled = settle(); }
  // most questions are far from most loops (a plate with hundreds of holes): these are passed over by their boxes. (A few loops of a few pieces are sooner looked at than their boxes)
  void bound() { for (Loop& l : loops) { l.boxed = l.q.size() > 8 || loops.size() > 4; if (!l.boxed) continue; l.lo = {1e300, 1e300}; l.hi = {-1e300, -1e300}; l.dev = l.tol = 0; for (const UV& q : l.q) { l.lo.u = std::min(l.lo.u, q.u); l.lo.v = std::min(l.lo.v, q.v); l.hi.u = std::max(l.hi.u, q.u); l.hi.v = std::max(l.hi.v, q.v); } for (const Seg& g : l.seg) { l.dev = std::max(l.dev, g.dev); if (g.arc >= 0) l.tol = std::max(l.tol, arcs[(size_t)g.arc].tol); } } }
  // no more than the square of the distance from q to any point of the loop, in the metric E, F, G at q (the nearest of its copies, where the surface is closed)
  double away2(const Loop& l, const UV& q, double E, double F, double G) const { if (!l.boxed) return 0; auto far = [](double c, double h, double T) { if (T > 0) c -= T * std::round(c / T); return std::max(0.0, std::fabs(c) - h * (1 + 1e-9)); }; const double x = far(0.5 * (l.lo.u + l.hi.u) - q.u, 0.5 * (l.hi.u - l.lo.u), Tx), y = far(0.5 * (l.lo.v + l.hi.v) - q.v, 0.5 * (l.hi.v - l.lo.v), Ty), k = F == 0 ? 1 : E * G > 0 ? 1 - std::fabs(F) / std::sqrt(E * G) : 0; return k > 0 ? k * (E * x * x + G * y * y) * (1 - 1e-9) : 0; }

  // what is beyond the last crossing (or, closed both ways, at the reference point): told by the direction of the loops
  bool settle() {
    refx = refy = 0; topIn = refIn = true; if (loops.empty()) return true;
    struct C { double w; double x; }; std::vector<C> c; for (const Loop& l : loops) for (size_t i = 0; i + 1 < l.q.size(); ++i) { const double w = std::fabs(l.q[i + 1].u - l.q[i].u); if (w > 0) c.push_back({w, l.q[i].u + 0.487 * (l.q[i + 1].u - l.q[i].u)}); }
    if (c.empty()) return false; size_t n = std::min<size_t>(5, c.size()); std::partial_sort(c.begin(), c.begin() + (long long)n, c.end(), [](const C& a, const C& b) { return a.w > b.w; });
    while (n > 1 && c[n - 1].w < 5e-3 * c[0].w) --n;  // (narrow ones: often no more than the gap at a vertex)
    int vin = 0, vout = 0, win = 0, wout = 0; double gap = -1;  // win, wout: from lines whose two last crossings are nearer than the polylines are good for; heard only where no other line speaks
    const size_t more = Ty == 0 ? std::min<size_t>(40, c.size()) : 0;  // (the widest may all lie where two arcs touch: then others, from all over the border)
    std::vector<Cross> r; for (size_t k = 0; k < n + more; ++k) { if (k >= n && vin + vout >= (k == n ? 1 : 3)) break; const C& ck = c[k < n ? k : (k - n) * c.size() / more]; if (ck.w < 5e-3 * c[0].w) continue; const double x = ck.x; lines(x, r); if (r.empty()) continue;
      if (Ty == 0) { bool sure = true; if (r.size() > 1) { const Cross &a = r.back(), &b = r[r.size() - 2]; const UV top = uvOf(x, a.y); double E, F, G; metric(top, E, F, G); auto lean = [&](const Cross& z) { const UV &p = loops[(size_t)z.loop].q[(size_t)z.seg], &q = loops[(size_t)z.loop].q[(size_t)z.seg + 1]; const double du = std::fabs(q.u - p.u) * std::sqrt(E), dv = std::fabs(q.v - p.v) * std::sqrt(G), l = std::hypot(du, dv); return l > 0 ? du / l : 0.0; };  // (steep: the two are nearer than they look along the line; nor is nearer than the rounding of the coordinates sure: a spike, out and home the same way, crosses twice at one place, in either order)
          sure = (a.y - b.y) * std::sqrt(G) * std::min(lean(a), lean(b)) > loops[(size_t)a.loop].seg[(size_t)a.seg].dev + loops[(size_t)b.loop].seg[(size_t)b.seg].dev + 1e-14 * norm(s->eval(top.u, top.v)); } const bool up = r.back().dir * left > 0; if (!sure) { (up ? win : wout)++; continue; } (up ? vin : vout)++; if (k == 0 && r.size() > 1 && r.back().y - r[r.size() - 2].y < 1e-12) { vin = vout = 0; } }
      else for (size_t i = 0; i < r.size(); ++i) { const double y1 = i + 1 < r.size() ? r[i + 1].y : r[0].y + Ty; const int d1 = i + 1 < r.size() ? r[i + 1].dir : r[0].dir; const bool a = r[i].dir * left > 0, b = d1 * left < 0; if (a == b && y1 - r[i].y > gap) { gap = y1 - r[i].y; refx = x; refy = r[i].y + 0.5 * gap; refIn = a; } } }
    if (Ty == 0) { if (vin + vout == 0) { vin = win; vout = wout; } topIn = vin > vout; return vin == 0 || vout == 0; } return gap > 0; }

  int kx(double qx, double x) const { return Tx > 0 ? (int)std::floor((qx - x) / Tx) : (qx >= x ? 0 : -1); }

  // the crossings of the scan line x = const with all loops, sorted along y (closed in y: brought into one period [0, Ty))
  std::vector<Cross> lines(double x) const { std::vector<Cross> r; lines(x, r); return r; }
  void lines(double x, std::vector<Cross>& r) const {
    r.clear(); for (size_t li = 0; li < loops.size(); ++li) { const Loop& l = loops[li]; if (l.boxed && !l.wx && kx(l.lo.u, x) == kx(l.hi.u, x)) continue; const size_t n = l.q.size(); int k0 = kx(l.q[0].u, x), k = k0;
      for (size_t i = 0; i + 1 < n; ++i) { const int k1 = i + 2 == n ? k0 + l.wx : kx(l.q[i + 1].u, x); if (k1 != k) { const int d = k1 > k ? 1 : -1; for (int j = k; j != k1; j += d) { const double X = Tx > 0 ? x + Tx * (d > 0 ? j + 1 : j) : x; 
              const double f = (X - l.q[i].u) / (l.q[i + 1].u - l.q[i].u); double y = l.q[i].v + unit01(f) * (l.q[i + 1].v - l.q[i].v); if (Ty > 0) y -= Ty * std::floor(y / Ty); r.push_back({y, d, (int)li, (int)i}); } }
        k = k1; } }
    std::sort(r.begin(), r.end(), [](const Cross& a, const Cross& b) { return a.y < b.y; }); }
  // for many scan lines over one long border (not closed in x): the pieces over each of some equal strips of x, in the order they are in. The same crossings in the same order as lines()
  struct Strips { double lo = 0, w = 1; int m = 1; std::vector<int> at; std::vector<std::pair<int, int>> p; int of(double x) const { const double k = std::floor((x - lo) / w); return k < 0 ? 0 : k >= m ? m - 1 : (int)k; } };
  Strips strips(double lo, double hi) const {
    Strips T; size_t n = 0; for (const Loop& l : loops) n += l.q.size(); T.lo = lo; T.m = hi > lo ? (int)std::min<size_t>(1024, std::max<size_t>(1, n / 2)) : 1;
    auto each = [&](auto f) { for (size_t li = 0; li < loops.size(); ++li) { const Loop& l = loops[li]; for (size_t i = 0; i + 1 < l.q.size(); ++i) { const double a = l.q[i].u, b = i + 2 == l.q.size() ? l.q[0].u : l.q[i + 1].u; if (a != b) f((int)li, (int)i, T.of(std::min(a, b)), T.of(std::max(a, b))); } } };
    for (;; T.m /= 2) { T.w = T.m > 1 ? (hi - lo) / T.m : 1; if (!(T.w > 0)) { T.m = 1; T.w = 1; } size_t c = 0; each([&](int, int, int a, int b) { c += (size_t)(b - a + 1); }); if (T.m == 1 || c <= 8 * n) break; }  // (a comb: every piece over all the strips)
    T.at.assign((size_t)T.m + 1, 0); each([&](int, int, int a, int b) { for (int k = a; k <= b; ++k) ++T.at[(size_t)k + 1]; }); for (size_t k = 0; k < (size_t)T.m; ++k) T.at[k + 1] += T.at[k];
    T.p.resize((size_t)T.at.back()); std::vector<int> to(T.at.begin(), T.at.end() - 1); each([&](int li, int i, int a, int b) { for (int k = a; k <= b; ++k) T.p[(size_t)to[(size_t)k]++] = {li, i}; }); return T; }
  void lines(const Strips& T, double x, std::vector<Cross>& r) const {
    r.clear(); const int k = T.of(x); for (int j = T.at[(size_t)k]; j < T.at[(size_t)k + 1]; ++j) { const auto& e = T.p[(size_t)j]; const Loop& l = loops[(size_t)e.first]; const size_t i = (size_t)e.second; const int k0 = kx(l.q[i].u, x), k1 = kx(i + 2 == l.q.size() ? l.q[0].u : l.q[i + 1].u, x); if (k0 == k1) continue;
      const double f = (x - l.q[i].u) / (l.q[i + 1].u - l.q[i].u); double y = l.q[i].v + unit01(f) * (l.q[i + 1].v - l.q[i].v); if (Ty > 0) y -= Ty * std::floor(y / Ty); r.push_back({y, k1 > k0 ? 1 : -1, e.first, e.second}); }
    std::sort(r.begin(), r.end(), [](const Cross& a, const Cross& b) { return a.y < b.y; }); }

  // does the path from (x, y) (up; closed both ways: to the reference point) cross the segment a -> b an odd number of times
  bool odd(double x, double y, const UV& a, const UV& b, int ka, int kb) const {
    bool r = false;
    if (Ty == 0) { if (ka != kb) { const int d = kb > ka ? 1 : -1; for (int j = ka; j != kb; j += d) { const double X = Tx > 0 ? x + Tx * (d > 0 ? j + 1 : j) : x; const double f = (X - a.u) / (b.u - a.u); if (a.v + unit01(f) * (b.v - a.v) > y) r = !r; } } return r; }
    // the path goes up to the height of the reference point and then across to it. On which side of its corner a segment passes is asked of the way up and of the way across; where the border lies along the
    // way up (a place farther on in the line of a rim: 2026-12-27, two rounds and the wall that they both touch were told to cross) rounding would tell the one yes and the other no: so near, one answer is for both
    const double Ly = refy - y - Ty * std::floor((refy - y) / Ty), ex = 1e-14 * (std::fabs(x) + Tx), ey = 1e-14 * (std::fabs(y) + std::fabs(refy) + Ty); const int ja = (int)std::floor((a.v - refy) / Ty), jb = (int)std::floor((b.v - refy) / Ty); int under = -1;  // under: 1 where the segment passes the corner below it, 0 above
    if (ka != kb) { const int d = kb > ka ? 1 : -1; for (int j = ka; j != kb; j += d) { const double X = x + Tx * (d > 0 ? j + 1 : j); const double f = (X - a.u) / (b.u - a.u); const double yy = a.v + unit01(f) * (b.v - a.v) - y; const double w = yy - Ty * std::floor(yy / Ty); bool c = w < Ly; if (std::fabs(w - Ly) < ey) { if (ja == jb) c = ja < (int)std::lround((a.v - refy) / Ty); under = c; } if (c) r = !r; } }
    if (ja != jb) { const double Lx = refx - x - Tx * std::floor((refx - x) / Tx); const int d = jb > ja ? 1 : -1; for (int j = ja; j != jb; j += d) { const double Y = refy + Ty * (d > 0 ? j + 1 : j); const double f = (Y - a.v) / (b.v - a.v); const double xx = a.u + unit01(f) * (b.u - a.u) - x; const double w = xx - Tx * std::floor(xx / Tx); bool c = w < Lx;
        if (std::min(w, Tx - w) < ex) { if (ka == kb) c = ka >= (int)std::lround((a.u - x) / Tx); else { if (under < 0) { const double X = x + Tx * std::round((a.u + unit01(f) * (b.u - a.u) - x) / Tx); under = a.v + unit01((X - a.u) / (b.u - a.u)) * (b.v - a.v) < Y; } c = (under == 1) == ((b.u > a.u) == (b.v > a.v)); } } if (c) r = !r; } }
    return r; }

  struct Hit { int arc = -1; double t = 0; double d = 1e300; };  // where on the border (arc: index in arcs), or the nearest border told so far

  void metric(const UV& uv, double& E, double& F, double& G) const {
    if (s->kind == Surf::Plane) { E = G = 1; F = 0; return; } P3 d[5]; if (s->kind == Surf::BSpline) s->evalB1(uv.u, uv.v, d); else s->eval(uv.u, uv.v, d); if (swap) std::swap(d[0], d[1]); E = dot(d[0], d[0]); F = dot(d[0], d[1]); G = dot(d[1], d[1]); }

  // the places on the surface of a piece of the border divided into m. A line that comes to the border is halved again and again, and asks for the same ones each time: those of the last pieces are kept,
  // by each thread for itself, and only for the same build, piece, number and beginning (swap: a copy may be turned the other way round)
  const std::vector<UV>& divided(int loop, int seg, int m) const {
    struct Kept { unsigned long long stamp = 0; int loop = 0, seg = 0, m = 0; bool swap = false; UV a; std::vector<UV> q; }; static thread_local std::vector<Kept> kept(256); const Loop& l = loops[(size_t)loop]; const Seg& sg = l.seg[(size_t)seg]; const UV a = l.q[(size_t)seg];
    Kept& k = kept[(size_t)((stamp * 0x9E3779B97F4A7C15ull + (unsigned long long)loop * 8191 + (unsigned long long)seg * 131 + (unsigned long long)m) % 251)]; if (stamp && k.stamp == stamp && k.loop == loop && k.seg == seg && k.m == m && k.swap == swap && k.a.u == a.u && k.a.v == a.v) return k.q;
    k.stamp = 0; k.q.clear(); const Curve& c = *arcs[(size_t)sg.arc].c; UV b = a; Follow line(*s); if (told && m > 1) line.from(c, sg.ta, uvOf(a.u, a.v)); for (int i = 1; i < m; ++i) { const UV u0 = uvOf(b.u, b.v); const double t = sg.ta + (sg.tb - sg.ta) * i / m; const P3 x = c.eval(t); UV e; b = xyOf(line.at(t, x, e) ? e : s->nearest(x, &u0)); k.q.push_back(b); } k.loop = loop; k.seg = seg; k.m = m; k.swap = swap; k.a = a; k.stamp = stamp; return k.q; }

  // strict: on the border only where nearer than both tol and the tolerance of the arc
  int where(const P3& p, double tol, Hit* hit = nullptr, const UV* hint = nullptr, bool strict = false) const { return whereUV(s->nearest(p, hint), p, tol, hit, strict); }
  int whereUV(const UV& uv, const P3& p, double tol, Hit* hit = nullptr, bool strict = false) const {
    if (loops.empty()) return 1; const UV q = xyOf(uv); double E, F, G; metric(uv, E, F, G); bool in = Ty == 0 ? topIn : refIn;
    struct Near { int loop, seg, ka, kb; }; Near nb[64]; int nn = 0;
    for (size_t li = 0; li < loops.size(); ++li) { const Loop& l = loops[li]; if (l.boxed && Ty == 0 && !l.wx) { const double m = l.dev * 1.5 + 1.2 * std::max(tol, l.tol); if (away2(l, q, E, F, G) > m * m) continue; }  // (all above or all below: crossed an even number of times)
      const size_t n = l.q.size(); const int k0 = kx(l.q[0].u, q.u); int k = k0;
      for (size_t i = 0; i + 1 < n; ++i) { const int k1 = i + 2 == n ? k0 + l.wx : kx(l.q[i + 1].u, q.u); const UV &a = l.q[i], &b = l.q[i + 1]; const Seg& sg = l.seg[i];
        if (sg.arc >= 0) { double ax = a.u - q.u, ay = a.v - q.v; const double dx = b.u - a.u, dy = b.v - a.v; if (Tx > 0) ax -= Tx * std::round((ax + 0.5 * dx) / Tx); if (Ty > 0) ay -= Ty * std::round((ay + 0.5 * dy) / Ty);
          const double dd = E * dx * dx + 2 * F * dx * dy + G * dy * dy, da = E * ax * dx + F * (ax * dy + ay * dx) + G * ay * dy; const double f = dd > 0 ? std::min(std::max(-da / dd, 0.0), 1.0) : 0; const double ex = ax + f * dx, ey = ay + f * dy;
          const double d2 = E * ex * ex + 2 * F * ex * ey + G * ey * ey, m = sg.dev * 1.5 + 1.2 * std::max(tol, arcs[(size_t)sg.arc].tol);
          if (d2 <= m * m && nn < 64) { nb[nn++] = {(int)li, (int)i, k, k1}; k = k1; continue; } }
        if ((k != k1 || Ty > 0) && odd(q.u, q.v, a, b, k, k1)) in = !in; k = k1; } }
    if (nn) { Hit h; bool on = false;
      for (int j = 0; j < nn; ++j) { const Seg& sg = loops[(size_t)nb[j].loop].seg[(size_t)nb[j].seg]; const Arc& a = arcs[(size_t)sg.arc]; double d; const double t = closestOnCurve(*a.c, std::min(sg.ta, sg.tb), std::max(sg.ta, sg.tb), p, &d, a.c->kind == Curve::Chain ? 0 : 3); if (d < h.d) { h.d = d; h.arc = sg.arc; h.t = t; } if (d <= (strict ? std::min(tol, a.tol) : std::max(tol, a.tol))) on = true; }
      if (hit) *hit = h; if (on) return 0;
      for (int j = 0; j < nn; ++j) { const Loop& l = loops[(size_t)nb[j].loop]; const Seg& sg = l.seg[(size_t)nb[j].seg]; const int m = sg.dev > 0.2 * h.d ? (int)std::min(200.0, 1 + std::ceil(std::sqrt(8 * sg.dev / h.d))) : 1; UV pa = l.q[(size_t)nb[j].seg]; int ka = nb[j].ka; const std::vector<UV>* mid = m > 1 ? &divided(nb[j].loop, nb[j].seg, m) : nullptr;
        for (int i = 1; i <= m; ++i) { UV pb; int kb; if (i == m) { pb = l.q[(size_t)nb[j].seg + 1]; kb = nb[j].kb; } else { pb = (*mid)[(size_t)i - 1]; kb = kx(pb.u, q.u); }
          if (odd(q.u, q.v, pa, pb, ka, kb)) in = !in; pa = pb; ka = kb; } } }
    return in ? 1 : -1; }

  double bLow = -1e300, bHigh = 1e300;  // free form, closed the one way: the ends in y that are drawn together to a point
  double yLow() const { return s->kind == Surf::BSpline ? bLow : s->kind == Surf::Sphere ? -PI / 2 : s->kind == Surf::Cone && s->r2 > 0 ? -s->r / std::tan(s->r2) : -1e300; }
  double yHigh() const { return s->kind == Surf::BSpline ? bHigh : s->kind == Surf::Sphere ? PI / 2 : s->kind == Surf::Cone && s->r2 < 0 ? -s->r / std::tan(s->r2) : 1e300; }

  // how far q is from the border. Whoever looks for a place farther off than one that is known (more) is told 0 as soon as this is no such place, and a, b say where to look first (the crossings on
  // both sides of it): in a ring as thin as a hair nearly all places are done with at the first piece
  double clearance(const UV& q, double more = 0, const Cross* a_ = nullptr, const Cross* b_ = nullptr) const {
    double E, F, G; metric(uvOf(q.u, q.v), E, F, G); double best = 1e300; const double least = more * more * (1 - 1e-14);
    auto to = [&](const Loop& l, size_t i) { if (l.seg[i].arc < 0) return; const UV &a = l.q[i], &b = l.q[i + 1]; double ax = a.u - q.u, ay = a.v - q.v; const double dx = b.u - a.u, dy = b.v - a.v; if (Tx > 0) ax -= Tx * std::round((ax + 0.5 * dx) / Tx); if (Ty > 0) ay -= Ty * std::round((ay + 0.5 * dy) / Ty);
        const double dd = E * dx * dx + 2 * F * dx * dy + G * dy * dy, da = E * ax * dx + F * (ax * dy + ay * dx) + G * ay * dy; const double f = dd > 0 ? std::min(std::max(-da / dd, 0.0), 1.0) : 0; const double ex = ax + f * dx, ey = ay + f * dy; best = std::min(best, E * ex * ex + 2 * F * ex * ey + G * ey * ey - l.seg[i].dev * l.seg[i].dev); };
    for (const Cross* c : {a_, b_}) if (c) { to(loops[(size_t)c->loop], (size_t)c->seg); if (best <= 0 || best < least) return 0; }
    for (const Loop& l : loops) if (!l.boxed || !(away2(l, q, E, F, G) - l.dev * l.dev >= best)) for (size_t i = 0; i + 1 < l.q.size(); ++i) { to(l, i); if (best <= 0 || best < least) return 0; }
    return std::sqrt(best); }

  // a point in the middle of a plane ring between two whole circles, where it is widest: told by the circles, however thin the ring is against the polylines. Only where the one lies in the other
  // and more than 2 least from it all round; false: another shape, ask inside()
  bool inRing(double least, UV& uv, P3& p) const {
    if (s->kind != Surf::Plane || loops.size() != 2) return false; const Curve* c[2] = {nullptr, nullptr};
    for (int k = 0; k < 2; ++k) { double turn = 0; for (int id : loops[(size_t)k].arcs) { const Arc& a = arcs[(size_t)id]; if (a.c->kind != Curve::Circle) return false; turn += a.rev ? a.t0 - a.t1 : a.t1 - a.t0; least = std::max(least, a.tol); if (!c[k]) c[k] = a.c;
        const double lean = norm(cross(a.c->f.z, s->f.z)); if (!(lean * a.c->r <= 0.1 * least && std::fabs(dot(a.c->f.o - s->f.o, s->f.z)) <= least && dist(a.c->f.o, c[k]->f.o) + std::fabs(a.c->r - c[k]->r) <= 0.1 * least && dot(a.c->f.z, c[k]->f.z) > 0)) return false; }
      if (!c[k] || std::fabs(std::fabs(turn) - TWO_PI) > 1e-6) return false; }
    if (c[0]->r < c[1]->r) std::swap(c[0], c[1]); const P3 z = s->f.z; P3 w = c[0]->f.o - c[1]->f.o; w = w - z * dot(w, z); const double d = norm(w); if (!(c[0]->r - c[1]->r - d > 2 * least)) return false;
    const P3 u = d > 1e-3 * least ? w * (1 / d) : unit(c[0]->f.x - z * dot(c[0]->f.x, z)); const P3 m = (c[0]->f.o + u * c[0]->r + c[1]->f.o + u * c[1]->r) * 0.5; uv = s->nearest(m); p = s->eval(uv.u, uv.v); return true; }

  // a point well inside: the middles of the inner stretches of some scan lines, the one farthest from the border
  bool inside(UV& uv, P3& p, double* clear = nullptr) const {
    if (loops.empty()) { uv = s->kind == Surf::BSpline ? UV{s->ku.lo() + 0.4371 * s->periodU(), s->kv.lo() + 0.4517 * s->periodV()} : UV{1.1371, 0.4517}; p = s->eval(uv.u, uv.v); if (clear) *clear = 1e300; return true; }
    std::vector<double> xs; double lo = 1e300, hi = -1e300; for (const Loop& l : loops) for (const UV& q : l.q) { lo = std::min(lo, q.u); hi = std::max(hi, q.u); } if (Tx > 0 && hi - lo > Tx) hi = lo + Tx;
    for (double f : {0.4871, 0.2713, 0.7391, 0.1237, 0.8841, 0.3779, 0.6163, 0.0419, 0.9607}) xs.push_back(lo + f * (hi - lo));
    { double w = 0, x = 0; for (const Loop& l : loops) for (size_t i = 0; i + 1 < l.q.size(); ++i) { const double z = std::fabs(l.q[i + 1].u - l.q[i].u); if (z > w) { w = z; x = l.q[i].u + 0.487 * (l.q[i + 1].u - l.q[i].u); } } if (w > 0) xs.push_back(x); }
    double best = 0; UV bq; std::vector<Cross> r;
    for (int round = 0; round < 2 && best <= 0; ++round) {
      if (round == 1) { xs.clear(); for (const Loop& l : loops) for (size_t i = 0; i + 1 < l.q.size() && xs.size() < 200; ++i) if (l.q[i + 1].u != l.q[i].u) xs.push_back(l.q[i].u + 0.487 * (l.q[i + 1].u - l.q[i].u)); }
      Strips T; size_t all = 0; for (const Loop& l : loops) all += l.q.size(); const bool many = Tx == 0 && xs.size() > 4 && all > 64; if (many) T = strips(lo, hi);
      for (double x : xs) { if (many) lines(T, x, r); else lines(x, r); const size_t n = r.size(); auto tryIt = [&](double a, double b, const Cross* ca, const Cross* cb) { if (!(b > a)) return; for (double f : {0.5, 0.31}) { const UV q{x, a + f * (b - a)}; const double c = clearance(q, best, ca, cb); if (c > best) { best = c; bq = q; } } };
        for (size_t i = 0; i + 1 < n; ++i) if (r[i].dir * left > 0 && r[i + 1].dir * left < 0) tryIt(r[i].y, r[i + 1].y, &r[i], &r[i + 1]);
        if (Ty > 0) { if (n && r[n - 1].dir * left > 0 && r[0].dir * left < 0) tryIt(r[n - 1].y, r[0].y + Ty, &r[n - 1], &r[0]); else if (!n) { const UV w = uvOf(x, 0.5 * Ty); if (whereUV(w, s->eval(w.u, w.v), 0) > 0) tryIt(0, Ty, nullptr, nullptr); } }  // (a line that meets no border: all in or all out)
        else if (s->kind == Surf::Sphere || s->kind == Surf::Cone || bLow > -1e299 || bHigh < 1e299) { const double yl = yLow(), yh = yHigh(); if (!n) { if (topIn && yl > -1e299 && yh < 1e299) tryIt(yl, yh, nullptr, nullptr); } else { if (r[n - 1].dir * left > 0 && yh < 1e299) tryIt(r[n - 1].y, yh, &r[n - 1], nullptr); if (r[0].dir * left < 0 && yl > -1e299) tryIt(yl, r[0].y, nullptr, &r[0]); } } } }
    if (!(best > 0)) return false; uv = uvOf(bq.u, bq.v); p = s->eval(uv.u, uv.v); if (clear) *clear = best; return true; }
};

inline double defaultSag(const Box& b) { return 3e-4 * (b.size() > 0 ? b.size() : 1); }

inline Domain faceDomain(const Solid& S, int f, double sag = 0, bool told = false) {  // told: Domain::trace
 
  const Face& F = S.f[(size_t)f]; const auto L = faceArcs(S, f); if (!(sag > 0)) { Box b; for (const auto& l : L) for (const Arc& a : l) { const Box c = curveBox(*a.c, a.t0, a.t1); b.add(c.lo); b.add(c.hi); } sag = std::max(defaultSag(b), 0.5 * S.tol); }
  return Domain(F.s, F.flip, L, sag, told); }

inline Box surfBox(const Surf& s) {  // of a whole closed surface; free form: of its control points
  Box b; if (s.kind == Surf::BSpline) { for (const P3& p : s.cp) b.add(p); return b; }
  if (s.kind == Surf::Sphere) { b.add(s.f.o); b.grow(s.r); return b; }
  if (s.kind == Surf::Torus) { const P3 z = s.f.z; const P3 h{s.r * std::sqrt(std::max(0.0, 1 - z.x * z.x)) + s.r2, s.r * std::sqrt(std::max(0.0, 1 - z.y * z.y)) + s.r2, s.r * std::sqrt(std::max(0.0, 1 - z.z * z.z)) + s.r2}; b.add(s.f.o - h); b.add(s.f.o + h); return b; }
  b.lo = {-1e300, -1e300, -1e300}; b.hi = {1e300, 1e300, 1e300}; return b; }

// A plane, a cylinder, a cone: every point lies on a line of the surface that ends on the border (or in the apex), so
// the border's box holds the face. The others: the whole surface, cut down by the (u, v) box where that is small.
inline Box faceBox(const Solid& S, int f, const std::vector<Box>* eb = nullptr) {
  const Face& F = S.f[(size_t)f]; Box b; for (const Ring& r : F.rings) { if (r.pole >= 0) b.add(S.v[(size_t)r.pole].p); for (const Half& h : r.h) { const Box c = eb ? (*eb)[(size_t)h.e] : edgeBox(S.e[(size_t)h.e]); b.add(c.lo); b.add(c.hi); } }
  if (F.s.kind == Surf::Cone) {  // an apex within the face that the file has no vertex for
    const double ya = -F.s.r / std::tan(F.s.r2); const P3 a = F.s.eval(0, ya); Box ba; ba.add(a); bool pole = b.meets(ba); for (const Ring& r : F.rings) if (r.pole >= 0) pole = true;
    if (!pole) { const Domain D = faceDomain(S, f, 1e-2 * b.size()); if (!D.loops.empty() && (F.s.r2 < 0 ? D.topIn : D.whereUV(UV{D.loops[0].q[0].u + 0.123, ya}, a, 0) > 0)) b.add(a); } }
  if (F.s.kind == Surf::Plane || F.s.kind == Surf::Cylinder || F.s.kind == Surf::Cone) return b;
  const Box w = surfBox(F.s); if (F.rings.empty() || F.s.kind == Surf::BSpline || !(b.size() < 0.6 * w.size())) return w;
  const Domain D = faceDomain(S, f, 2e-3 * b.size()); if (D.loops.empty() || D.Tx == 0) return w; double lo[2] = {1e300, 1e300}, hi[2] = {-1e300, -1e300};
  for (const auto& l : D.loops) { if (l.wx || l.wy) return w; for (const UV& q0 : l.q) { const UV q = D.uvOf(q0.u, q0.v); lo[0] = std::min(lo[0], q.u); hi[0] = std::max(hi[0], q.u); lo[1] = std::min(lo[1], q.v); hi[1] = std::max(hi[1], q.v); } }
  if (D.loops.size() > 1 || (F.s.kind == Surf::Sphere && D.topIn)) return w;  // (loops in different periods; the pole inside)
  if (F.s.kind == Surf::Torus && D.whereUV(UV{0.5 * (lo[0] + hi[0]) + PI, 0.5 * (lo[1] + hi[1]) + PI}, F.s.eval(0.5 * (lo[0] + hi[0]) + PI, 0.5 * (lo[1] + hi[1]) + PI), 0) >= 0) return w;
  const int n = 6; const double du = (hi[0] - lo[0]) / n, dv = (hi[1] - lo[1]) / n; for (int i = 0; i <= n; ++i) for (int j = 0; j <= n; ++j) b.add(F.s.eval(lo[0] + i * du, lo[1] + j * dv));
  const double R = F.s.kind == Surf::Sphere ? F.s.r : F.s.r + F.s.r2, m = F.s.kind == Surf::Sphere ? F.s.r : F.s.r2; b.grow(0.13 * (R * du * du + m * dv * dv) + R * du * m * 0 + 1e-12 * R); return b; }

}  // namespace geonel
