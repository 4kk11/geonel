// fast/fb_meet.hpp — where two shapes meet, as curves (Rhino: Section, Contour, Intersect, IntersectTwoSets, Project).
//
//   Meet            meetSolids(A, B, options)              what the faces of A and of B have in common: pieces of curves between vertices, and single points.
//                                                          A and B: solids or sheets, in any mix. Every piece tells the faces it lies on
//   vector<OnWire>  meetWires(meet, options)               the pieces one after the other as paths (fb_sweep.hpp)
//   vector<OnWire>  sectionWires(S, o, n, options)         cut by the plane through o square to n (with `from` and `to`: only between these two points)
//   vector<Slice>   contourWires(S, o, n, step, options)   the same for all planes a step apart, both ways from o
//   vector<OnWire>  projectWire(path, S, d, options)       a curve moved along d, both ways, on to every face it meets
//
// The steps are those of the Boolean (fb_boolean.hpp, 1 - 5): it decides which things are the same, so the curves of two faces that share an
// edge end in one vertex, and nothing is put together by distance. A curve lies only where both faces are, not on what was cut away of them.
//   an edge that runs in a face of the other belongs to what they have in common. Two faces that lie on one another: the outline of what they share
//   a line of touch is a piece as well; a single point of touch is told in `touch`
// A projection is the same thing: the curve is drawn out along d to a wall, and the wall meets S. A wall that would run through itself, or lie on
// itself, is taken in parts. What is seen as a point along d (a piece of the curve along d) gives nothing.
//
// The curves: lines, circles and ellipses where the surfaces have them, and on a plane the projected curve itself. Everything else is one cubic
// B-spline that bends on (two derivatives), within `eps` (0: the tolerance, 1e-7 of the size) of both surfaces.
// Looked at before it is given out: a crossing between points of a face on either side of the other must be a known one; round every vertex the
// sides of the other have to fit. Refused as in the Boolean ("near", ...), and tried again with a finer and a coarser tolerance.
#pragma once
#include "fb_boolean.hpp"
#include "fb_nurbs.hpp"
#include "fb_wire.hpp"

namespace fb {

struct MeetOptions { double tol = 0, eps = 0; bool retry = true; const P3 *from = nullptr, *to = nullptr; int only = -1; };  // only: this face of S alone (projectWire)
struct MeetPiece { Curve c; double t0 = 0, t1 = 1; int v0 = -1, v1 = -1; int a[2] = {-1, -1}, b[2] = {-1, -1}; bool touch = false; };  // a, b: the faces of A and of B it lies on (two: along an edge). touch: A comes to B there and goes back, on the same side
struct Meet { std::vector<P3> v, touch; std::vector<MeetPiece> p; double tol = 0; };
struct OnWire { Path w; std::vector<int> a, b; bool closed = false; };                                                         // a, b: the faces of A and of B under every strand (the first of them where it runs over several)
struct Slice { double at = 0; std::vector<OnWire> w; };

namespace fmeet {

// the nearest place of a curve of any shape: closestOnCurve (fb_face.hpp) looks from a few places only, and may end beside another bend
inline double nearestOn(const Curve& c, double t0, double t1, const P3& p, double* d = nullptr) {
  if (c.kind == Curve::Line || c.kind == Curve::Circle) return closestOnCurve(c, t0, t1, p, d); std::vector<double> b, t, e; curveBreaks(c, t0, t1, b, 0.2); const int m = c.kind == Curve::BSpline ? 6 : c.kind == Curve::Chain ? 1 : 2; for (size_t i = 0; i + 1 < b.size(); ++i) for (int k = 0; k < m; ++k) t.push_back(b[i] + (b[i + 1] - b[i]) * k / m); t.push_back(t1); std::vector<P3> q; for (double x : t) { q.push_back(c.eval(x)); e.push_back(dist(q.back(), p)); }
  double best = 1e300, at = t0; auto take = [&](double x, double w) { if (w < best) { best = w; at = x; } }; for (size_t i = 0; i < t.size(); ++i) take(t[i], e[i]);
  // no place of a stretch is nearer than (the distances of its ends - its length) / 2. Cut in halves, the nearest first, till a stretch is all but straight: there is one foot on it
  struct Part { double a, b, low; P3 p, q; double e, f; int deep; }; std::vector<Part> l; auto add = [&](double a, double z, const P3& u, const P3& v, double e0, double e1, int deep) { const double m = 0.5 * (a + z); const P3 x = c.eval(m); const double r = dist(u, x) + dist(x, v), w = dist(x, p); take(m, w); const double low = 0.5 * (e0 + e1 - 1.15 * r); if (low >= best) return; if (deep < 30 && dist(x, (u + v) * 0.5) > 0.02 * dist(u, v)) { l.push_back({a, z, low, u, v, e0, e1, deep}); std::push_heap(l.begin(), l.end(), [](const Part& x_, const Part& y) { return x_.low > y.low; }); return; }
    if (c.kind == Curve::Chain) { double g; const double h = closestOnCurve(c, a, z, p, &g, 2); take(h, g); return; } double lo = a, hi = z, y = m; for (int it = 0; it < 60; ++it) { const fsweep::Jet j = fsweep::jet(c, y); const P3 n = j.p - p; take(y, norm(n)); const double g = dot(n, j.d), h = dot(j.d, j.d) + dot(n, j.dd); if (g == 0) break; (g > 0 ? hi : lo) = y; double k = h > 0 ? y - g / h : lo - 1; if (!(k > lo && k < hi)) k = 0.5 * (lo + hi); if (std::fabs(k - y) <= 1e-16 * (1 + std::fabs(y))) break; y = k; } };
  for (size_t i = 0; i + 1 < t.size(); ++i) add(t[i], t[i + 1], q[i], q[i + 1], e[i], e[i + 1], 0);
  while (!l.empty()) { std::pop_heap(l.begin(), l.end(), [](const Part& x, const Part& y) { return x.low > y.low; }); const Part s = l.back(); l.pop_back(); if (s.low >= best) break; const double m = 0.5 * (s.a + s.b); const P3 x = c.eval(m); const double w = dist(x, p); add(s.a, m, s.p, x, s.e, w, s.deep + 1); add(m, s.b, x, s.q, w, s.f, s.deep + 1); }
  if (d) *d = best; return at; }

// ---- a curve known point by point, as one cubic B-spline with two derivatives. at(t, p, d): the point and the direction there.
// closed: the end is the start, and it goes on there without a corner. false: not within eps by `most` points
inline bool splineThrough(const CurveAt& at, std::vector<double> t, bool closed, double eps, Curve& out, int most = 1500) {
  struct K { double t; P3 p, d; }; std::vector<K> k; for (double x : t) { K q; q.t = x; if (!at(x, q.p, q.d)) return false; k.push_back(q); } if (k.size() < 2) return false;
  while (k.size() < (closed ? 5u : 3u)) { std::vector<K> n; for (size_t i = 0; i + 1 < k.size(); ++i) { n.push_back(k[i]); K q; q.t = 0.5 * (k[i].t + k[i + 1].t); if (!at(q.t, q.p, q.d)) return false; n.push_back(q); } n.push_back(k.back()); k.swap(n); }
  if (closed) { k.back().p = k[0].p; k.back().d = k[0].d; } double all = 0; for (size_t i = 0; i + 1 < k.size(); ++i) all += dist(k[i].p, k[i + 1].p); if (!(all > 0)) return false;
  auto slope = [](const K& a, const K& b, const P3& d) { const double w = fsweep::angle(d, b.p - a.p); return d * (w < 1e-7 || w > 1 ? 1.0 : w / std::sin(w)); };  // the parameter runs as the chords do: by how much the way is longer than the chord beside it
  std::vector<char> fine(k.size(), 0);  // spans that were found good and whose neighbours stayed the same need no second look: kept simple, all are looked at
  for (int round = 0; round < 40; ++round) {
    std::vector<P3> p; for (const K& q : k) p.push_back(q.p); for (size_t i = 0; i + 1 < p.size(); ++i) if (!(dist(p[i], p[i + 1]) > 1e-8 * all)) return false;
    const P3 d0 = slope(k[0], k[1], k[0].d), d1 = slope(k[k.size() - 2], k.back(), k.back().d); const Curve c = interpPath(p, closed, closed ? nullptr : &d0, closed ? nullptr : &d1)[0].c; if (c.kind != Curve::BSpline) return false;
    std::vector<K> n; bool good = true; for (size_t i = 0; i + 1 < k.size(); ++i) { n.push_back(k[i]); const double u0 = c.k.t[i + 3], h = c.k.t[i + 4] - u0; double far = 0; K mid; for (double f : {0.5, 0.2, 0.8}) { K q; q.t = k[i].t + f * (k[i + 1].t - k[i].t); if (!at(q.t, q.p, q.d)) return false; if (f == 0.5) mid = q;
        double u = u0 + f * h, best = 1e300; for (int it = 0; it < 8; ++it) { const fsweep::Jet j = fsweep::jet(c, u); const P3 e = j.p - q.p; best = std::min(best, norm(e)); const double g = dot(j.d, j.d); if (!(g > 0)) break; const double st = dot(e, j.d) / g; u = std::min(std::max(u - st, c.k.lo()), c.k.hi()); if (std::fabs(st) < 1e-12 * h) break; } far = std::max(far, best); if (far > eps) break; }
      if (far > eps) { good = false; n.push_back(mid); } } n.push_back(k.back());
    if (good) { out = c; return true; } if ((int)n.size() > most) return false; k.swap(n); }
  return false; }

// all of the points on one line, on one circle? p0 .. pn in a row, none of them far from the next
inline bool asLineOrArc(const std::vector<P3>& p, bool closed, double eps, Strand& out) {
  const size_t n = p.size(); if (n < 4) return false; const P3 a = p[0], b = p.back();
  if (!closed) { const P3 u = unit(b - a); bool line = dist(a, b) > 0; double last = -1; for (const P3& q : p) { const double s = dot(q - a, u); if (norm(q - a - u * s) > eps || !(s > last)) line = false; last = s; } if (line) { out = strandOf(lineCurve(a, b), 0, dist(a, b)); return true; } }
  const P3 A = p[n / 3] - a, B = p[2 * n / 3] - a, N = cross(A, B); const double nn = dot(N, N); if (!(nn > 1e-12 * dot(A, A) * dot(B, B))) return false; const P3 c = a + (cross(N, A) * dot(B, B) + cross(B, N) * dot(A, A)) * (1 / (2 * nn)); const double r = dist(c, a); if (!(r < 1e4 * norm(A))) return false;
  Frame f; f.o = c; f.z = unit(N); f.x = unit(a - c); f.y = cross(f.z, f.x); double t = 0; for (size_t i = 1; i < n; ++i) { const P3 l = f.local(p[i]); if (std::fabs(l.z) > eps || std::fabs(std::hypot(l.x, l.y) - r) > eps) return false; if (closed && i + 1 == n) break; double w = std::atan2(l.y, l.x); while (w <= t) w += TWO_PI; if (w > TWO_PI * (1 + 1e-9)) return false; t = w; }
  out = strandOf(circleCurve(f, r), 0, closed ? TWO_PI : t); return true; }

// the point and the direction on a chain (an intersection of two surfaces)
inline bool onChain(const Curve& c, double t, double t0, double t1, P3& p, P3& d) {
  p = c.eval(t); const int n = (int)c.pts.size() - 1, i = std::min(std::max((int)std::floor(t), 0), n - 1); const P3 chord = c.pts[(size_t)i + 1] - c.pts[(size_t)i]; const double f = t - i; UV a, b; const bool have = c.qa.size() == c.pts.size(); if (have) { a = c.qa[(size_t)(f < 0.5 ? i : i + 1)]; b = c.qb[(size_t)(f < 0.5 ? i : i + 1)]; }
  a = c.sa.nearest(p, have ? &a : nullptr); b = c.sb.nearest(p, have ? &b : nullptr); const P3 z = cross(c.sa.normal(a.u, a.v), c.sb.normal(b.u, b.v)); if (norm(z) > 1e-3) { d = unit(z); if (dot(d, chord) < 0) d = d * -1; return std::isfinite(dot(p, p)); }
  const double h = 0.02 * std::min(1.0, t1 - t0), x = std::max(t0, t - h), y = std::min(t1, t + h); d = unit(c.eval(y) - c.eval(x)); return std::isfinite(dot(p, p) + dot(d, d)); }

struct Run { const Curve* c; double t0, t1; bool rev; };                                    // a stretch of a chain; one after the other, without a corner between them
inline Strand strandOfRuns(const std::vector<Run>& r, bool closed, double eps) {
  auto of = [&](double x, size_t& i) { i = std::min(r.size() - 1, (size_t)std::max(0.0, std::floor(x))); const Run& q = r[i]; const double f = std::min(1.0, x - (double)i); return q.rev ? q.t1 - f * (q.t1 - q.t0) : q.t0 + f * (q.t1 - q.t0); };
  const CurveAt at = [&](double x, P3& p, P3& d) { size_t i; const double t = of(x, i); if (!onChain(*r[i].c, t, r[i].t0, r[i].t1, p, d)) return false; if (r[i].rev) d = d * -1; return true; };
  std::vector<double> t{0}; for (size_t i = 0; i < r.size(); ++i) { const int n = std::max(1, (int)std::ceil((r[i].t1 - r[i].t0) / 3)); for (int k = 1; k <= n; ++k) t.push_back((double)i + (double)k / n); }
  { std::vector<P3> p; const size_t n = std::max<size_t>(t.size() - 1, 12); for (size_t i = 0; i <= n; ++i) { size_t j; const double x = of((double)r.size() * (double)i / (double)n, j); p.push_back(r[j].c->eval(x)); } Strand s; if (asLineOrArc(p, closed, 0.3 * eps, s)) return s; }
  Curve c; if (splineThrough(at, t, closed, eps, c)) return strandOf(c, c.k.lo(), c.k.hi()); if (fitCurve(at, t, eps, c)) return strandOf(c, c.k.lo(), c.k.hi()); throw FastError("budget", "a curve of the two surfaces is not smooth enough to be written down"); }

// ---- what two shapes have in common: the Boolean as far as its fifth step
struct Missed { int a, b; P3 p; double near; };                                          // faces of A and of B that cross at p, where no curve was found; near: how far away a point of the face lies on the one side

struct Job : fbool::Job {
  std::vector<Missed> seeds;                                                                // where curves were missed before: they are walked from there
  bool walked(int fa, int fb_, Ssi& R) {
    bool any = false; for (const Missed& m : seeds) any = any || (m.a == fa && m.b == fb_); if (!any) return false; const fbool::Ctx &A = face(0, fa), &B = face(1, fb_); Box box = common(fa, fb_); std::vector<P3> at_; for (int v : commonV(fa, fb_)) at_.push_back(at(v)); R = surfSurf(A.P, B.P, box, tol, at_); box.grow(10 * tol + 0.01 * box.size());
    for (const Missed& m : seeds) if (m.a == fa && m.b == fb_) { if (ssi::onChains(R, m.p, 10 * tol)) continue; ssi::Walk w; w.a = A.P.s->nearest(m.p); w.b = B.P.s->nearest(m.p); w.p = Curve::onBoth(*A.P.s, *B.P.s, m.p, &w.a, &w.b); for (double k : {0.5, 0.1, 0.02}) { ssi::Traced t; if (ssi::trace(A.P, B.P, box, w, k * m.near, tol, t, &R.nodes)) { ssi::addTrace(A.P, B.P, t, tol, R); break; } } }
    return true; }
  int faceOf(int s, int e, int k) const { return ef[s][(size_t)e][(size_t)k]; }
  // a point of the face f a little way from x, into the face across the piece (dir: along the surface)
  double sideAway(int s, int f, const P3& x, const P3& dir, double rho, int g) { const Surf &a = S[s]->f[(size_t)f].s, &b = S[1 - s]->f[(size_t)g].s; const UV h = a.nearest(x), q = a.nearest(x + dir * rho, &h); return b.side(a.eval(q.u, q.v)); }

  // a crossing that was missed: from points of every face, those on either side of a face of the other
  void probe() {
    for (int s = 0; s < 2; ++s) for (int f = 0; f < (int)S[s]->f.size(); ++f) { if (mate[s][(size_t)f].empty()) continue; const Surf& a = S[s]->f[(size_t)f].s; std::vector<UV> at_; const Domain* D = nullptr;
      for (int g : mate[s][(size_t)f]) { const Surf& b = S[1 - s]->f[(size_t)g].s; if ((a.kind == Surf::Plane && b.kind == Surf::Plane) || has(flush[s][(size_t)f], g)) continue; const fbool::Ctx& C = face(1 - s, g);
        if (!D) { D = &face(s, f).D; UV lo = face(s, f).P.lo, hi = face(s, f).P.hi; const auto on = [&](const UV& z) { return D->whereUV(z, a.eval(z.u, z.v), 0) > 0; }; if (a.kind == Surf::Cone) { const UV tip{lo.u + 0.3, -a.r / std::tan(a.r2)}; if (on(tip)) at_.push_back(tip); }
          for (const auto& o : D->loops) { const size_t n = o.q.size(), st = std::max<size_t>(1, n / 8); for (size_t i = 0; i < n && at_.size() < 40; i += st) at_.push_back(D->uvOf(o.q[i].u, o.q[i].v)); } for (int x = 0; x < 5; ++x) for (int y = 0; y < 5; ++y) { const UV z{lo.u + (0.1 + 0.2 * x) * (hi.u - lo.u), lo.v + (0.1 + 0.2 * y) * (hi.v - lo.v)}; if (on(z)) at_.push_back(z); } }
        UV hint; auto side = [&](const UV& z, bool& in) { const P3 x = a.eval(z.u, z.v); hint = b.nearest(x); const double h = b.kind == Surf::BSpline ? dot(x - b.eval(hint.u, hint.v), b.normal(hint.u, hint.v)) : b.side(x); in = C.P.holds(hint, 0.02); return h; };
        std::vector<double> h; std::vector<char> in; for (const UV& z : at_) { bool i; h.push_back(side(z, i)); in.push_back(i); } int asked = 0;
        for (size_t i = 0; i < at_.size() && asked < 10; ++i) for (size_t j = at_.size(); j-- > i + 1 && asked < 10;) { if (!in[i] || !in[j] || (h[i] > 0) == (h[j] > 0) || std::min(std::fabs(h[i]), std::fabs(h[j])) <= 20 * tol) continue; ++asked; const UV p = at_[i], q = at_[j]; auto on = [&](double t) { return UV{p.u + t * (q.u - p.u), p.v + t * (q.v - p.v)}; }; double t0 = 0, h0 = h[i]; bool o;
          for (int z = -2; z <= 12; ++z) { const double t1 = z == -2 ? 0.003 : z == -1 ? 0.012 : z == 0 ? 0.04 : z / 12.0, h1 = side(on(t1), o); if ((h1 > 0) == (h0 > 0)) { t0 = t1; h0 = h1; continue; } double x0 = t0, x1 = t1; for (int it = 0; it < 45; ++it) { const double m = 0.5 * (x0 + x1); ((side(on(m), o) > 0) == (h0 > 0) ? x0 : x1) = m; } const UV w = on(x0); const P3 x = a.eval(w.u, w.v); const double e = side(w, o); t0 = t1; h0 = h1;
            if (std::fabs(e) > tol || dist(b.eval(hint.u, hint.v), x) > tol || D->whereUV(w, x, 20 * tol) <= 0 || C.D.where(x, 20 * tol) <= 0) continue; bool known = false; for (int k : extra[s][(size_t)f]) { double gap; const fbool::Piece& y = pc[(size_t)k]; nearestOn(*y.c, y.t0, y.t1, x, &gap); if (gap <= 1e3 * tol) { known = true; break; } } if (!known) throw Missed{s ? g : f, s ? f : g, x, std::min(dist(x, a.eval(p.u, p.v)), dist(x, a.eval(q.u, q.v)))}; } } } } }

  // round a vertex where neither shape ends, A goes from one side of B to the other as often as back
  std::vector<char> back;                                                                   // the pieces where A only touches B
  void round(const std::vector<char>& in) {
    back.assign(pc.size(), 0);
    std::vector<char> open_(V.size(), 0); std::vector<int> n(V.size(), 0); for (int s = 0; s < 2; ++s) for (size_t e = 0; e < pieces[s].size(); ++e) if (ef[s][e][1] < 0) for (const fbool::Dart& d : pieces[s][e]) open_[(size_t)root(pc[(size_t)d.pc].v0)] = open_[(size_t)root(pc[(size_t)d.pc].v1)] = 1;
    for (size_t i = 0; i < pc.size(); ++i) { if (!in[i]) continue; const fbool::Piece& p = pc[i]; const int v0 = root(p.v0), v1 = root(p.v1); auto none = [&] { open_[(size_t)v0] = open_[(size_t)v1] = 1; }; if (p.side == 1) { none(); continue; } int g = -1, f1 = -1, f2 = -1; bool rim = false; for (int k : conOf[i]) { const fbool::Contact& c = con[(size_t)k]; if (c.side == 1) { g = c.face; rim = rim || c.rim; } else if (p.side < 0) f1 = c.face; } if (p.side == 0) { f1 = ef[0][(size_t)p.edge][0]; f2 = ef[0][(size_t)p.edge][1]; } if (rim || g < 0 || f1 < 0 || (p.side == 0 && f2 < 0)) { none(); continue; }
      P3 t; const P3 x = p.c->eval(p.t0 + 0.47 * (p.t1 - p.t0), &t); t = unit(t); double len = 0; for (double k : {0.0, 0.25, 0.75, 1.0}) len = std::max(len, dist(x, p.c->eval(p.t0 + k * (p.t1 - p.t0)))); int s1 = 0, s2 = 0; bool sure = false;
      auto into = [&](int f) { const P3 w = cross(outward(0, f, x), t); for (const Ring& r : S[0]->f[(size_t)f].rings) for (const Half& h : r.h) if (h.e == p.edge) return w * (h.rev ? -1.0 : 1.0); return w; };
      for (double k : {0.02, 0.1, 0.004}) { const double rho = k * len; const P3 nb = outward(1, g, x); auto sg = [&](int f, const P3& d) { if (has(flush[0][(size_t)f], g)) return -1; const double lean_ = dot(d, nb); if (std::fabs(lean_) > 0.01) return (lean_ > 0) != S[1]->f[(size_t)g].flip ? 1 : -1; if (!(rho > 50 * tol)) return 0; const double h = sideAway(0, f, x, d, rho, g); return std::fabs(h) <= 2 * tol ? 0 : h > 0 ? 1 : -1; }; if (p.side < 0) { const P3 d = cross(outward(0, f1, x), t); s1 = sg(f1, d); s2 = sg(f1, d * -1); } else { s1 = sg(f1, into(f1)); s2 = sg(f2, into(f2)); } if (s1 && s2) { sure = true; break; } }
      if (!sure) { none(); continue; } if (s1 != s2) { ++n[(size_t)v0]; ++n[(size_t)v1]; } else back[i] = 1; }
    for (size_t v = 0; v < V.size(); ++v) if (!open_[v] && n[v] % 2) throw FastError("near", "a curve of the two ends where neither of them does"); }

  Meet run(const Solid& A, const Solid& B) {
    S[0] = &A; S[1] = &B; open = openA = lines = true; op = Op::Intersection; tol = opt.tol > 0 ? opt.tol : std::max(A.tol, B.tol); Meet M; if (A.f.empty() || B.f.empty()) return M; boxes(); if (!(tol > 0)) { Box b; for (const Box& x : eb[0]) { b.add(x.lo); b.add(x.hi); } for (const Face& f : A.f) if (f.rings.empty()) { const Box w = surfBox(f.s); b.add(w.lo); b.add(w.hi); } tol = 1e-7 * b.size(); }
    M.tol = tol; if (!pairUp()) return M; vertices(); if (lean) { bool any = false; for (int s = 0; s < 2; ++s) for (int e : candE[s]) if (te[s][(size_t)e] > 2 * tol) any = true; if (!any) throw FastError("near", "no loose edges"); } edgesFaces(); edgePieces(); sections(); pierced(); probe();
    std::vector<char> in(pc.size(), 0); for (size_t i = 0; i < pc.size(); ++i) { const fbool::Piece& p = pc[i]; if (p.side < 0) { in[i] = 1; continue; } std::vector<int> f[2]; int rims = 0; for (int k : conOf[i]) if (con[(size_t)k].side != p.side) { put(f[con[(size_t)k].side], con[(size_t)k].face); rims += con[(size_t)k].rim; } if (f[1 - p.side].empty()) continue; in[i] = 1;
      // between two faces that lie on the other shape on both sides: inside what they share, not its outline
      for (int k = 0; k < 2; ++k) if (faceOf(p.side, p.edge, k) >= 0) put(f[p.side], faceOf(p.side, p.edge, k)); if (faceOf(p.side, p.edge, 1) < 0 || rims == 1) continue; bool some = false; for (int x : f[0]) for (int y : f[1]) some = some || has(flush[0][(size_t)x], y); if (!some) continue;
      P3 t; const P3 x0 = p.c->eval(p.t0 + 0.47 * (p.t1 - p.t0), &t); t = unit(t); auto into = [&](int s, int x) { for (const Ring& r : S[s]->f[(size_t)x].rings) for (const Half& h : r.h) for (const fbool::Dart& d : pieces[s][(size_t)h.e]) if (d.pc == (int)i) return cross(outward(s, x, x0), t) * (d.rev != h.rev ? -1.0 : 1.0); return P3(); };  // (0: the piece runs within the face, which lies on both sides of it)
      bool all = true; for (int s = 0; s < 2; ++s) for (int x : f[s]) { const P3 u = into(s, x); bool any = false; for (int y : f[1 - s]) any = any || (has(flush[s][(size_t)x], y) && dot(u, into(1 - s, y)) >= 0); all = all && any; } if (all) in[i] = 0; }
    round(in); std::vector<int> id(V.size(), -1), used(V.size(), 0); auto vtx = [&](int v) { v = root(v); if (id[(size_t)v] < 0) { id[(size_t)v] = (int)M.v.size(); M.v.push_back(V[(size_t)v].p); } used[(size_t)v] = 1; return id[(size_t)v]; };
    for (size_t i = 0; i < pc.size(); ++i) { if (!in[i]) continue; const fbool::Piece& p = pc[i]; if (root(p.v0) == root(p.v1)) { double len = 0; for (double k : {0.3, 0.6}) len = std::max(len, dist(at(p.v0), mid(p, k))); if (len <= 4 * tol) continue; } MeetPiece q; q.touch = back[i] != 0; q.c = *p.c; q.t0 = p.t0; q.t1 = p.t1; q.v0 = vtx(p.v0); q.v1 = vtx(p.v1); auto add = [&](int s, int f) { int* l = s ? q.b : q.a; if (f < 0 || l[0] == f || l[1] == f) return; (l[0] < 0 ? l[0] : l[1]) = f; };
      if (p.side >= 0) for (int k = 0; k < 2; ++k) add(p.side, faceOf(p.side, p.edge, k)); for (int k : conOf[i]) add(con[(size_t)k].side, con[(size_t)k].face); M.p.push_back(std::move(q)); }
    auto told = [&](const P3& p) { for (const P3& q : M.touch) if (dist(p, q) <= 100 * tol) return true; for (const MeetPiece& q : M.p) { double d; closestOnCurve(q.c, q.t0, q.t1, p, &d); if (d <= 100 * tol) return true; } return false; };
    for (const Touch& t : touches) if (!told(t.p)) M.touch.push_back(t.p); for (size_t v = 0; v < V.size(); ++v) if (root((int)v) == (int)v && !used[v] && !V[v].on[0].empty() && !V[v].on[1].empty() && !told(V[v].p)) M.touch.push_back(V[v].p);
    return M; } };

inline bool sameFaces(const int* x, const int* y) { return (x[0] == y[0] && x[1] == y[1]) || (x[0] == y[1] && x[1] == y[0]); }
inline P3 leaves(const MeetPiece& p, bool end) {  // the direction away from an end, into the piece
  const double L = p.t1 - p.t0; P3 q, d; if (p.c.kind == Curve::Chain) { onChain(p.c, end ? p.t1 : p.t0, p.t0, p.t1, q, d); const P3 w = p.c.eval(end ? p.t1 - 0.01 * std::min(1.0, L) : p.t0 + 0.01 * std::min(1.0, L)) - q; return dot(d, w) < 0 ? d * -1 : d; } const Strand s = strandOf(p.c, p.t0, p.t1); return fsweep::way(s, end) * (end ? -1.0 : 1.0); }

// two pieces of one line, one circle or one curve, one after the other
inline bool unite(const Strand& a, const Strand& b, double tol, Strand& out) {
  if (a.c.kind != b.c.kind) return false; const P3 p = fsweep::first(a), q = fsweep::last(a), r = fsweep::last(b);
  if (a.c.kind == Curve::Line) { const P3 u = unit(r - p); if (!(dot(fsweep::way(a, true), fsweep::way(b, false)) > 0.99) || norm(q - p - u * dot(q - p, u)) > tol) return false; out = strandOf(lineCurve(p, r), 0, dist(p, r)); return true; }
  if (a.c.kind == Curve::BSpline) { const Curve &x = a.c, &y = b.c; if (a.rev != b.rev || x.k.t != y.k.t || x.cp.size() != y.cp.size() || x.w != y.w) return false; for (size_t i = 0; i < x.cp.size(); ++i) if (dist(x.cp[i], y.cp[i]) > 1e-3 * tol) return false; const double e = 1e-7 * (x.k.hi() - x.k.lo()); if (std::fabs(a.rev ? a.t0 - b.t1 : a.t1 - b.t0) > e) return false; out = a; (a.rev ? out.t0 : out.t1) = a.rev ? b.t0 : b.t1; return true; }  // (two stretches of one curve)
  if ((a.c.kind != Curve::Circle && a.c.kind != Curve::Ellipse) || dist(a.c.f.o, b.c.f.o) > tol || std::fabs(a.c.r - b.c.r) + std::fabs(a.c.r2 - b.c.r2) > tol || norm(cross(a.c.f.z, b.c.f.z)) * a.c.r > tol || (a.c.kind == Curve::Ellipse && norm(cross(a.c.f.x, b.c.f.x)) * std::fabs(a.c.r - a.c.r2) > tol) || !(dot(fsweep::way(a, true), fsweep::way(b, false)) > 0.99)) return false;
  const double w = (a.t1 - a.t0) + (b.t1 - b.t0); if (w > TWO_PI * (1 + 1e-9)) return false; out = a; if (a.rev) out.t0 = a.t1 - w; else out.t1 = a.t0 + w; if (std::fabs(w - TWO_PI) < 1e-9) out.t1 = out.t0 + TWO_PI; return true; }

// an end of a curve moved by a hair on to a point (false: an arc)
inline bool moveEnd(Strand& s, bool last, const P3& to) {
  const bool hi = last != s.rev; if (s.c.kind == Curve::Line) { const P3 a = hi ? s.c.eval(s.t0) : to, b = hi ? to : s.c.eval(s.t1); if (!(dist(a, b) > 0)) return false; s = strandOf(lineCurve(a, b), 0, dist(a, b), s.rev); return true; }
  if (s.c.kind != Curve::BSpline) { const double L = s.t1 - s.t0, at = hi ? s.t1 : s.t0; double e; const double t = fmeet::nearestOn(s.c, at - 0.01 * L, at + 0.01 * L, to, &e); if (e < dist(s.c.eval(at), to)) (hi ? s.t1 : s.t0) = t; return dist(s.c.eval(hi ? s.t1 : s.t0), to) <= 1e-10 * std::max(s.c.r, s.c.r2); }
  s.c = nurbs::part(s.c, s.t0, s.t1); s.t0 = s.c.k.lo(); s.t1 = s.c.k.hi(); (hi ? s.c.cp.back() : s.c.cp.front()) = to; return true; }
// where one curve of a path ends and the next begins (by more than 2e-7 of its size: faces of a file that lie apart along their edge): an end is moved there, or a short line put between
inline void bridge(OnWire& w) {
  Box b; for (const Strand& s : w.w) { b.add(fsweep::first(s)); b.add(s.c.eval(0.5 * (s.t0 + s.t1))); b.add(fsweep::last(s)); } const double tol = 2e-7 * b.size(), most = 1e-3 * b.size(); for (size_t i = 0; i < w.w.size(); ++i) { const size_t j = (i + 1) % w.w.size(); if (j == 0 && !w.closed) break; const P3 x = fsweep::last(w.w[i]), y = fsweep::first(w.w[j]); const double d = dist(x, y); if (d <= tol || d > most) continue;
    if (d <= 1e-5 * b.size() && (w.w[j].c.kind == Curve::Line || w.w[j].c.kind == Curve::BSpline ? moveEnd(w.w[j], false, x) : w.w[i].c.kind == Curve::Line || w.w[i].c.kind == Curve::BSpline ? moveEnd(w.w[i], true, y) : false)) continue; w.w.insert(w.w.begin() + (long long)i + 1, strandOf(lineCurve(x, y), 0, d)); w.a.insert(w.a.begin() + (long long)i + 1, w.a[i]); w.b.insert(w.b.begin() + (long long)i + 1, w.b[i]); ++i; } }
inline Box boxOfAll(const Solid& S) { Box b; for (int f = 0; f < (int)S.f.size(); ++f) { const Box q = faceBox(S, f); b.add(q.lo); b.add(q.hi); } return b; }
inline Solid planeSheet(const Frame& f, double x0, double x1, double y0, double y1) {
  Solid S; const P3 p[4] = {f.at(x0, y0, 0), f.at(x1, y0, 0), f.at(x1, y1, 0), f.at(x0, y1, 0)}; for (const P3& q : p) S.v.push_back({q, 0}); Face F; F.s.kind = Surf::Plane; F.s.f = f; Ring r; for (int i = 0; i < 4; ++i) { S.e.push_back(lineEdge(i, (i + 1) % 4, p[i], p[(i + 1) % 4])); r.h.push_back({i, false}); } F.rings = {r}; S.f.push_back(F); return S; }

}  // namespace fmeet

typedef std::function<bool(int, int, double, Ssi&)> MeetKnown;  // the curves of a face of A and one of B, where the caller has them already (the third: the tolerance)
inline Meet meetSolids(const Solid& A, const Solid& B, const MeetOptions& opt = {}, const MeetKnown& known = nullptr) {
  double tol = 0; std::vector<fmeet::Missed> seeds; auto once = [&](double k, int lean) { fmeet::Job j; j.seeds = seeds; if (known || !seeds.empty()) j.known = [&](int a, int b, Ssi& R) { return (known && known(a, b, j.tol, R)) || j.walked(a, b, R); }; j.opt.tol = tol > 0 ? tol * k : opt.tol; j.lean = lean; try { return j.run(A, B); } catch (...) { if (!(tol > 0)) tol = j.tol; throw; } };
  auto go = [&](double k, int lean) { seeds.clear(); for (int i = 0;; ++i) { try { return once(k, lean); } catch (const fmeet::Missed& m) { if (i >= 8) throw FastError("near", "a face goes through another where no curve was found"); seeds.push_back(m); } } };
  try { return go(1, 0); } catch (const FastError& e) { if (opt.retry && tol > 0 && e.kind != "input" && e.kind != "budget") { for (double k : {0.23, 4.3}) try { return go(k, 0); } catch (const FastError&) {} for (int l : {1, 2}) try { return go(1, l); } catch (const FastError&) {} } throw; } }

// sameB: faces of B with one number go on in one another without a corner (the parts of a wall over one curve)
inline std::vector<OnWire> meetWires(const Meet& M, const MeetOptions& opt = {}, const std::vector<int>* sameB = nullptr) {
  using namespace fmeet; const double eps = opt.eps > 0 ? opt.eps : M.tol; const size_t n = M.p.size(); struct End { int p = -1; bool end = false; }; std::vector<std::vector<End>> at(M.v.size()); std::vector<std::array<End, 2>> link(n);
  for (size_t i = 0; i < n; ++i) { at[(size_t)M.p[i].v0].push_back({(int)i, false}); at[(size_t)M.p[i].v1].push_back({(int)i, true}); } auto tie = [&](const End& a, const End& b) { link[(size_t)a.p][a.end] = b; link[(size_t)b.p][b.end] = a; };
  auto knot = [&](const std::vector<End>& l) { if (l.size() == 2) { tie(l[0], l[1]); return; } if (l.size() < 3) return;  // more than two: those that go straight on in one another
    std::vector<P3> d; for (const End& e : l) d.push_back(leaves(M.p[(size_t)e.p], e.end)); std::vector<std::array<double, 3>> c; for (size_t i = 0; i < l.size(); ++i) for (size_t j = i + 1; j < l.size(); ++j) { const double w = fsweep::angle(d[i], d[j] * -1); if (w < 0.02) c.push_back({w, (double)i, (double)j}); } std::sort(c.begin(), c.end()); std::vector<char> got(l.size(), 0); for (const auto& x : c) { const size_t i = (size_t)x[1], j = (size_t)x[2]; if (got[i] || got[j]) continue; got[i] = got[j] = 1; tie(l[i], l[j]); }
    std::vector<size_t> rest; for (size_t i = 0; i < l.size(); ++i) if (!got[i]) rest.push_back(i); if (rest.size() == 2) tie(l[rest[0]], l[rest[1]]); };
  for (const auto& l : at) { std::vector<End> x, y; for (const End& e : l) (M.p[(size_t)e.p].touch ? y : x).push_back(e); knot(x); knot(y); if (x.size() == 1 && y.size() == 1) tie(x[0], y[0]); }  // (a line of touch is no part of an outline that it runs into)
  auto cls = [&](int f) { return f >= 0 && sameB ? (*sameB)[(size_t)f] : f; }; auto alike = [&](const MeetPiece& x, const MeetPiece& y) { const int p[2] = {cls(x.b[0]), cls(x.b[1])}, q[2] = {cls(y.b[0]), cls(y.b[1])}; return x.c.kind == Curve::Chain && y.c.kind == Curve::Chain && sameFaces(x.a, y.a) && sameFaces(p, q); };
  std::vector<OnWire> out; std::vector<char> used(n, 0); struct Step { int p; bool rev; };
  auto follow = [&](size_t i0, bool rev0) { std::vector<Step> s; int i = (int)i0; bool rev = rev0; for (;;) { used[(size_t)i] = 1; s.push_back({i, rev}); const End e = link[(size_t)i][!rev]; if (e.p < 0 || used[(size_t)e.p]) break; i = e.p; rev = e.end; } return s; };
  auto make = [&](std::vector<Step> s, bool closed) {
    // a closed one begins at a corner, where it has one
    auto joint = [&](size_t i) { const Step &a = s[(i + s.size() - 1) % s.size()], &b = s[i]; return alike(M.p[(size_t)a.p], M.p[(size_t)b.p]) && fsweep::angle(leaves(M.p[(size_t)a.p], !a.rev) * -1, leaves(M.p[(size_t)b.p], b.rev)) < 1e-3; }; if (closed) for (size_t i = 0; i < s.size(); ++i) if (!joint(i)) { std::rotate(s.begin(), s.begin() + (long long)i, s.end()); break; }
    OnWire w; w.closed = closed; const bool whole = closed && joint(0); for (size_t i = 0; i < s.size();) { const MeetPiece& p = M.p[(size_t)s[i].p]; size_t j = i + 1; Strand g; if (p.c.kind == Curve::Chain) { while (j < s.size() && joint(j)) ++j; std::vector<Run> r; for (size_t k = i; k < j; ++k) { const MeetPiece& q = M.p[(size_t)s[k].p]; r.push_back({&q.c, q.t0, q.t1, s[k].rev}); } g = strandOfRuns(r, whole && i == 0 && j == s.size(), eps); } else g = strandOf(p.c, p.t0, p.t1, s[i].rev);
      Strand u; if (!w.w.empty() && unite(w.w.back(), g, 0.5 * eps, u)) w.w.back() = u; else { w.w.push_back(g); w.a.push_back(p.a[0]); w.b.push_back(p.b[0]); } i = j; }
    while (closed && w.w.size() > 1) { Strand u; if (!unite(w.w.back(), w.w[0], 0.5 * eps, u)) break; w.w[0] = u; w.w.pop_back(); w.a.pop_back(); w.b.pop_back(); } out.push_back(std::move(w)); };
  for (size_t i = 0; i < n; ++i) for (int e = 0; e < 2; ++e) if (!used[i] && link[i][(size_t)e].p < 0) { const auto s = follow(i, e == 1); make(s, false); }
  for (size_t i = 0; i < n; ++i) if (!used[i]) make(follow(i, false), true);
  for (OnWire& w : out) if (!w.closed && dist(fsweep::first(w.w[0]), fsweep::last(w.w.back())) <= 4 * M.tol) w.closed = true;  // (round and back to a point where others meet)
  for (OnWire& w : out) fmeet::bridge(w);
  return out; }

inline std::vector<OnWire> sectionWires(const Solid& S, const P3& o, const P3& n, const MeetOptions& opt = {}) {
  if (!(norm(n) > 0)) throw FastError("input", "a plane needs a direction"); if (S.f.empty()) return {}; const Box b = fmeet::boxOfAll(S); const P3 c = (b.lo + b.hi) * 0.5, z = unit(n), p = c - z * dot(c - o, z); if (std::fabs(dot(c - o, z)) > 0.51 * b.size()) return {}; Frame f = frameZ(p, z); const double r = 0.6 * b.size(); double x0 = -r, x1 = r;
  if (opt.from && opt.to) { const P3 w = *opt.to - *opt.from, d = w - z * dot(w, z); if (!(norm(d) > 0)) throw FastError("input", "two different points are needed"); f = frameZ(p, z, d); x0 = std::max(-r, f.local(*opt.from).x); x1 = std::min(r, f.local(*opt.to).x); if (!(x1 > x0)) return {}; }
  return meetWires(meetSolids(S, fmeet::planeSheet(f, x0, x1, -r, r), opt), opt); }

// lo, hi: only planes from lo to hi along n from o
inline std::vector<Slice> contourWires(const Solid& S, const P3& o, const P3& n, double step, const MeetOptions& opt = {}, double lo = -1e300, double hi = 1e300, int most = 2000) {
  if (!(step > 0) || !(norm(n) > 0)) throw FastError("input", "contours need a direction and a distance"); std::vector<Slice> out; if (S.f.empty()) return out; const Box b = fmeet::boxOfAll(S); const P3 z = unit(n); double a = 1e300, e = -1e300; for (int k = 0; k < 8; ++k) { const double h = dot(P3{k & 1 ? b.hi.x : b.lo.x, k & 2 ? b.hi.y : b.lo.y, k & 4 ? b.hi.z : b.lo.z} - o, z); a = std::min(a, h); e = std::max(e, h); }
  a = std::max(a, lo) - 1e-7 * b.size(); e = std::min(e, hi) + 1e-7 * b.size(); const double k0 = std::ceil(a / step), k1 = std::floor(e / step); if (k1 - k0 > most) throw FastError("budget", "too many contours");
  for (double k = k0; k <= k1; k += 1) { Slice s; s.at = k * step; s.w = sectionWires(S, o + z * s.at, z, opt); if (!s.w.empty()) out.push_back(std::move(s)); } return out; }

namespace fmeet {

// ---- a curve seen along d: on the plane through o square to d
struct Look { P3 o, n, d; double k = 1; Look(const P3& o_, const P3& n_, const P3& d_) : o(o_), n(n_), d(d_), k(1 / dot(n_, d_)) {} P3 at(const P3& p) const { return p + d * (dot(o - p, n) * k); } P3 dir(const P3& v) const { return v - d * (dot(v, n) * k); } };  // along d on to the plane (o, n)
// false: it is seen as a line, or a point
inline bool seen(const Curve& c, double& t0, double& t1, const Look& L, Curve& out, double small) {
  if (c.kind == Curve::Line) { const P3 a = L.at(c.eval(t0)), b = L.at(c.eval(t1)); if (dist(a, b) <= small) return false; out = lineCurve(a, b); t0 = 0; t1 = dist(a, b); return true; }
  if (c.kind == Curve::Circle || c.kind == Curve::Ellipse) { const P3 U = L.dir(c.f.x * c.r), V = L.dir(c.f.y * c.r2); double w = 0.5 * std::atan2(2 * dot(U, V), dot(U, U) - dot(V, V)); if (std::hypot(2 * dot(U, V), dot(U, U) - dot(V, V)) <= 1e-13 * (dot(U, U) + dot(V, V))) w = 0; const P3 P = U * std::cos(w) + V * std::sin(w), Q = V * std::cos(w) - U * std::sin(w); const double p = norm(P), q = norm(Q); if (q <= small || p <= small) return false; out = Curve(); out.f.o = L.at(c.f.o); out.f.x = P * (1 / p); out.f.y = Q * (1 / q); out.f.z = cross(out.f.x, out.f.y); out.r = p; out.r2 = q; out.kind = std::fabs(p - q) <= 1e-12 * p ? Curve::Circle : Curve::Ellipse; if (out.kind == Curve::Circle) out.r2 = p; t0 -= w; t1 -= w; return true; }
  out = c; for (P3& p : out.cp) p = L.at(p); const P3 a = out.cp[0]; P3 far; for (const P3& p : out.cp) if (norm(p - a) > norm(far)) far = p - a; if (norm(far) <= small) return false; const P3 u = unit(far); for (const P3& p : out.cp) if (norm(p - a - u * dot(p - a, u)) > small) return true; return false; }

struct Atom { Strand q; int from = 0; };                                                    // a stretch of the curve as it is seen, and the strand it comes from
struct Seen { std::vector<Atom> a; bool closed = false; };

// what is seen as a line may go to and fro: the stretches between its turns
inline void turns(const Strand& s, const Look& L, double small, int from, std::vector<Atom>& out) {
  Samples m; std::vector<double> b; curveBreaks(s.c, s.t0, s.t1, b, 0.2); std::vector<double> t; for (size_t i = 0; i + 1 < b.size(); ++i) for (int k = 0; k < 8; ++k) t.push_back(b[i] + (b[i + 1] - b[i]) * k / 8); t.push_back(s.t1); const P3 a = L.at(s.c.eval(s.t0)); P3 far; for (double x : t) { const P3 w = L.at(s.c.eval(x)) - a; if (norm(w) > norm(far)) far = w; } if (norm(far) <= small) return; const P3 u = unit(far); auto h = [&](double x) { return dot(L.at(s.c.eval(x)) - a, u); };
  std::vector<double> e{h(s.t0)}; for (size_t i = 1; i + 1 < t.size(); ++i) { const double x = h(t[i - 1]), y = h(t[i]), z = h(t[i + 1]), sg = y > x ? 1 : -1; if ((y - x) * (z - y) > 0 || y == x) continue; double g0 = t[i - 1], g3 = t[i + 1]; for (int it = 0; it < 80; ++it) { const double p = g0 + 0.382 * (g3 - g0), q = g0 + 0.618 * (g3 - g0); if (h(p) * sg > h(q) * sg) g3 = q; else g0 = p; } e.push_back(h(0.5 * (g0 + g3))); } e.push_back(h(s.t1));
  if (s.rev) std::reverse(e.begin(), e.end()); for (size_t i = 0; i + 1 < e.size(); ++i) { const P3 p = a + u * e[i], q = a + u * e[i + 1]; if (dist(p, q) > small) out.push_back({strandOf(lineCurve(p, q), 0, dist(p, q)), from}); } }

inline Seen look(const Path& path, const Look& L, double small) {
  Seen R; std::vector<Atom> l; for (size_t i = 0; i < path.size(); ++i) { Strand s = path[i]; if (s.c.kind == Curve::Chain) s = strandOfRuns({{&path[i].c, s.t0, s.t1, s.rev}}, false, 0.1 * small); Curve c; double t0 = s.t0, t1 = s.t1; if (seen(s.c, t0, t1, L, c, small)) l.push_back({strandOf(c, t0, t1, s.rev), (int)i}); else turns(s, L, small, (int)i, l); } if (l.empty()) return R;
  // all of it in one line: that line, once
  { bool line = true; const P3 a = fsweep::first(l[0].q); P3 far; for (const Atom& x : l) { if (x.q.c.kind != Curve::Line) line = false; const P3 w = fsweep::last(x.q) - a; if (norm(w) > norm(far)) far = w; } if (line && l.size() > 1) { const P3 u = unit(far); double lo = 0, hi = 0; for (const Atom& x : l) { const P3 w = fsweep::last(x.q) - a; if (norm(w - u * dot(w, u)) > small) line = false; lo = std::min(lo, dot(w, u)); hi = std::max(hi, dot(w, u)); } if (line) { R.a.push_back({strandOf(lineCurve(a + u * lo, a + u * hi), 0, hi - lo), l[0].from}); return R; } } }
  R.closed = dist(fsweep::first(l[0].q), fsweep::last(l.back().q)) <= small && (l.size() > 1 || l[0].q.c.kind != Curve::Line);
  // where a curve almost stops as it is seen (it runs along d there, and turns quickly): cut. One that closes by itself: two walls (a circle is one all round)
  for (const Atom& x : l) { const Strand& s = x.q; std::vector<double> cut; if (s.c.kind == Curve::BSpline) { std::vector<double> t, v; double most = 0; for (int i = s.c.k.deg; i < s.c.k.count(); ++i) { const double p = std::max(s.t0, s.c.k.t[(size_t)i]), q = std::min(s.t1, s.c.k.t[(size_t)i + 1]); if (q > p) for (int k = 0; k < 16; ++k) t.push_back(p + (q - p) * k / 16); } t.push_back(s.t1); for (double y : t) { v.push_back(norm(fsweep::jet(s.c, y).d)); most = std::max(most, v.back()); }
      for (size_t i = 1; i + 1 < t.size(); ++i) { if (v[i] > v[i - 1] || v[i] > v[i + 1] || v[i] > 0.2 * most) continue; double g0 = t[i - 1], g3 = t[i + 1]; for (int it = 0; it < 70; ++it) { const double p = g0 + 0.382 * (g3 - g0), q = g0 + 0.618 * (g3 - g0); if (norm(fsweep::jet(s.c, p).d) < norm(fsweep::jet(s.c, q).d)) g3 = q; else g0 = p; } const double m = 0.5 * (g0 + g3); if (norm(fsweep::jet(s.c, m).d) < 0.03 * most) cut.push_back(m); } }
    if (cut.empty() && l.size() == 1 && R.closed && s.c.kind != Curve::Circle) cut.push_back(0.5 * (s.t0 + s.t1)); cut.push_back(s.t1); double a = s.t0; std::vector<Atom> o; for (double c : cut) { if (!(c - a > 1e-9 * (s.t1 - s.t0))) continue; Atom y = x; y.q.t0 = a; y.q.t1 = c; o.push_back(y); a = c; } if (s.rev) std::reverse(o.begin(), o.end()); R.a.insert(R.a.end(), o.begin(), o.end()); }
  return R; }

// a piece of such a curve as a stretch of the curve itself
inline void plainly(MeetPiece& p, const Atom& a, const Surf& s, const P3& d, double tol) {
  if (s.kind != Surf::Plane || p.c.kind != Curve::BSpline || a.q.c.kind == Curve::Line || a.q.c.kind == Curve::Circle || !(std::fabs(dot(s.f.z, d)) > 1e-3)) return; Curve c; double t0 = a.q.t0, t1 = a.q.t1; if (!seen(a.q.c, t0, t1, Look(s.f.o, s.f.z, d), c, 0)) return; double x = p.t0, y = p.t1;
  if (c.kind == Curve::BSpline) { x = std::max(x, t0); y = std::min(y, t1); } else { auto angle = [&](double t) { const P3 l = c.f.local(p.c.eval(t)); double w = std::atan2(l.y / c.r2, l.x / c.r); return w + TWO_PI * std::round((t0 + (t1 - t0) * t - w) / TWO_PI); }; x = p.t0 <= 0 ? t0 : angle(p.t0); y = p.t1 >= 1 ? t1 : angle(p.t1); }
  if (!(y > x) || dist(c.eval(x), p.c.eval(p.t0)) > tol || dist(c.eval(y), p.c.eval(p.t1)) > tol || dist(c.eval(0.5 * (x + y)), p.c.eval(0.5 * (p.t0 + p.t1))) > 0.2 * dist(c.eval(x), c.eval(y)) + dist(c.eval(x), c.eval(0.5 * (x + y)))) return; p.c = c; p.t0 = x; p.t1 = y; }

struct Group { std::vector<Atom> a; bool closed = false; };
// a wall must not meet itself: all of it where the curve, as it is seen, does not; else stretches that turn less than half round
inline std::vector<Group> groups(const Seen& s, double small) {
  struct Seg { P3 a, b; size_t atom; double t0, t1; }; std::vector<Seg> g; for (size_t i = 0; i < s.a.size(); ++i) { const Strand& q = s.a[i].q; std::vector<double> t; Samples m; const Box b = curveBox(q.c, q.t0, q.t1); sampleCurve(q.c, q.t0, q.t1, 1e-3 * b.size(), m); const size_t n = m.t.size(); for (size_t k = 0; k + 1 < n; ++k) { const size_t x = q.rev ? n - 1 - k : k, y = q.rev ? x - 1 : x + 1; g.push_back({m.p[x], m.p[y], i, m.t[x], m.t[y]}); } }
  const size_t n = g.size(); std::vector<Box> bx(n); double sag = 0; for (const Atom& a : s.a) if (a.q.c.kind != Curve::Line) sag = std::max(sag, 1.5e-3 * curveBox(a.q.c, a.q.t0, a.q.t1).size()); for (size_t i = 0; i < n; ++i) { bx[i].add(g[i].a); bx[i].add(g[i].b); bx[i].grow(sag + small); } Bvh T; T.build(bx); bool simple = true;
  auto apart = [](const Seg& x, const Seg& y) { const P3 u = x.b - x.a, v = y.b - y.a, w = x.a - y.a; const double A = dot(u, u), B = dot(u, v), C = dot(v, v), D = dot(u, w), E = dot(v, w), K = A * C - B * B; double best = 1e300; auto pt = [&](double p, double q) { p = std::min(std::max(p, 0.0), 1.0); q = std::min(std::max(q, 0.0), 1.0); best = std::min(best, norm(w + u * p - v * q)); }; if (K > 1e-14 * A * C) { const double p = (B * E - C * D) / K, q = (A * E - B * D) / K; if (p >= 0 && p <= 1 && q >= 0 && q <= 1) pt(p, q); } for (double p : {0.0, 1.0}) pt(p, C > 0 ? (E + p * B) / C : 0); for (double q : {0.0, 1.0}) pt(A > 0 ? (q * B - D) / A : 0, q); return best; };
  for (size_t i = 0; i < n && simple; ++i) { T.query(bx[i], [&](int jj) { const size_t j = (size_t)jj; if (j <= i || !simple) return; const bool next = j == i + 1, wrap = s.closed && i == 0 && j == n - 1; if (next || wrap) { const Seg &x = next ? g[i] : g[j], &y = next ? g[j] : g[i]; if (fsweep::angle(x.b - x.a, y.b - y.a) > 3.0) simple = false; return; } if (apart(g[i], g[j]) <= (g[i].atom == g[j].atom || s.a[g[i].atom].q.c.kind != Curve::Line || s.a[g[j].atom].q.c.kind != Curve::Line ? 2 * sag : 0) + small && (j - i > 3 || g[i].atom != g[j].atom)) { double way = 0; for (size_t k = i + 1; k < j && way <= 8 * (sag + small); ++k) way += dist(g[k].a, g[k].b); if (way > 8 * (sag + small)) simple = false; } }); }
  std::vector<Group> out; if (simple) { out.push_back({s.a, s.closed}); return out; }
  Group now; double turn = 0; size_t last = 0; double from = g.empty() ? 0 : g[0].t0; auto close = [&](size_t i) { Atom a = s.a[g[i].atom]; const double x = from, y = g[i].t1; a.q.t0 = std::min(x, y); a.q.t1 = std::max(x, y); now.a.push_back(a); };
  for (size_t i = 0; i < n; ++i) { if (i > 0) { const bool other = g[i].atom != g[last].atom; const double w = fsweep::angle(g[last].b - g[last].a, g[i].b - g[i].a); if (other) { close(last); from = g[i].t0; } if (turn + w > 2.6) { if (!other) { close(last); from = g[i].t0; } out.push_back(now); now = Group(); turn = 0; } else turn += w; } last = i; }
  if (n) { close(n - 1); out.push_back(now); } return out; }

// the curve of a group drawn out along d from lo to hi. The faces are its strands one after the other
inline Solid wall(const Group& G, const P3& d, double lo, double hi) {
  Solid S; const size_t n = G.a.size(), nv = G.closed ? n : n + 1; for (size_t i = 0; i < nv; ++i) { const P3 p = i < n ? fsweep::first(G.a[i].q) : fsweep::last(G.a[n - 1].q); S.v.push_back({p + d * lo, 0}); S.v.push_back({p + d * hi, 0}); }
  for (size_t i = 0; i < nv; ++i) S.e.push_back(lineEdge((int)(2 * i), (int)(2 * i + 1), S.v[2 * i].p, S.v[2 * i + 1].p));
  for (size_t i = 0; i < n; ++i) { const Strand& q = G.a[i].q; const int a = (int)i, b = (int)((i + 1) % nv); int e[2]; for (int k = 0; k < 2; ++k) { Edge x; x.c = q.c; const P3 w = d * (k ? hi : lo); x.c.f.o = x.c.f.o + w; for (P3& p : x.c.cp) p = p + w; x.t0 = q.t0; x.t1 = q.t1; x.v0 = 2 * (q.rev ? b : a) + k; x.v1 = 2 * (q.rev ? a : b) + k; e[k] = (int)S.e.size(); S.e.push_back(std::move(x)); }
    Face F; if (q.c.kind == Curve::Line) { const P3 x = fsweep::way(q, false); F.s.kind = Surf::Plane; F.s.f.o = fsweep::first(q); F.s.f.x = x; F.s.f.y = d; F.s.f.z = cross(x, d); } else if (q.c.kind == Curve::Circle) { F.s.kind = Surf::Cylinder; F.s.f = q.c.f; F.s.r = q.c.r; F.flip = (dot(q.c.f.z, d) < 0) != q.rev; }
    else {  // the surface goes on a little beyond both ends of the face: a curve that comes to an end there at a small angle is walked across it
      Strand w = q; const double more = 0.03 * (q.t1 - q.t0); if (q.c.kind == Curve::BSpline) { w.c = nurbs::extend(nurbs::part(q.c, q.t0, q.t1), q.t0 - more, q.t1 + more); w.t0 = w.c.k.lo(); w.t1 = w.c.k.hi(); } else { w.t0 -= more; w.t1 += more; } const fin::Spline s = fsweep::splineOf(w); F.s.kind = Surf::BSpline; F.s.ku = s.k; F.s.kv.deg = 1; F.s.kv.t = {lo, lo, hi, hi}; for (size_t k = 0; k < s.cp.size(); ++k) for (double z : {lo, hi}) { F.s.cp.push_back(s.cp[k] + d * z); if (!s.w.empty()) F.s.w.push_back(s.w[k]); } }
    Ring r; r.h = {{e[0], q.rev}, {b, false}, {e[1], !q.rev}, {a, true}}; F.rings = {r}; S.f.push_back(std::move(F)); }
  return S; }

// on a plane the projected curve is known, and needs not be looked for: the curve as it is seen, moved along d on to the plane. A plane along d: lines
inline bool onPlane(const Atom& a, const Surf& s, const P3& d, double h, double size, double tol, Ssi& R) {
  if (s.kind != Surf::Plane || a.q.c.kind == Curve::Line || a.q.c.kind == Curve::Circle) return false; const double k = std::fabs(dot(s.f.z, d)); const Curve& c = a.q.c; const double t0 = a.q.t0, t1 = a.q.t1;
  if (k > 1e-3) { const Look L(s.f.o, s.f.z, d); SsiCurve q; q.t0 = t0; q.t1 = t1; if (!seen(c, q.t0, q.t1, L, q.c, 0)) return false; if (q.c.kind != Curve::BSpline) { const fin::Spline z = fsweep::splineOf(strandOf(q.c, q.t0, q.t1)); q.c = Curve(); q.c.kind = Curve::BSpline; q.c.k = z.k; q.c.cp = z.cp; q.c.w = z.w; q.t0 = 0; q.t1 = 1; }
    // with many short spans: the Boolean looks for the nearest place of a curve from a few places in each
    Curve d_ = q.c; for (int i = q.c.k.deg; i < q.c.k.count(); ++i) { const double x = q.c.k.t[(size_t)i], y = q.c.k.t[(size_t)i + 1]; if (y > x) for (int z = 1; z < 8; ++z) d_ = nurbs::insertKnot(d_, x + (y - x) * z / 8, 1); } q.c = d_; R.c.push_back(q); return true; }
  if (k * size > 0.1 * tol) return false; std::vector<double> b, t, v; curveBreaks(c, t0, t1, b, 0.2); for (size_t i = 0; i + 1 < b.size(); ++i) for (int j = 0; j < 8; ++j) t.push_back(b[i] + (b[i + 1] - b[i]) * j / 8); t.push_back(t1); auto f = [&](double x) { return dot(c.eval(x) - s.f.o, s.f.z); }; int near = 0; for (double x : t) { v.push_back(f(x)); near += std::fabs(v.back()) <= tol; } if (near > 3) return false;  // (it runs along the plane for a while)
  CurveHits H; rootsOf(t, v, f, tol, c, H); for (const CurveHit& x : H.h) { SsiCurve q; q.c = lineCurve(x.p - d * h, x.p + d * h); q.t1 = 2 * h; q.tangent = x.touch; R.c.push_back(q); } return true; }

}  // namespace fmeet

// OnWire::b: which strand of the path every strand comes from
inline std::vector<OnWire> projectWire(const Path& path, const Solid& S0, const P3& dir, const MeetOptions& opt = {}) {
  using namespace fmeet; if (path.empty()) throw FastError("input", "no curve is given"); if (!(norm(dir) > 0)) throw FastError("input", "a direction is needed"); Solid one; if (opt.only >= 0) { if (opt.only >= (int)S0.f.size()) throw FastError("input", "no such face"); one = S0; one.f = {S0.f[(size_t)opt.only]}; ftidy::compact(one); } const Solid& S = opt.only >= 0 ? one : S0; if (S.f.empty()) return {};
  const P3 d = unit(dir); const Box b = boxOfAll(S); const P3 o = (b.lo + b.hi) * 0.5; const double size = b.size(), tol = opt.tol > 0 ? opt.tol : S.tol > 0 ? S.tol : 1e-7 * size; const Look L(o, d, d); const Seen s = look(path, L, 0.01 * tol); if (s.a.empty()) return {};
  std::vector<Atom> atom; Meet M; M.tol = tol; std::vector<int> cls; struct Joint { P3 p; int group; }; std::vector<Joint> ends; std::vector<int> of;
  const std::vector<Group> gs = groups(s, 10 * tol); for (size_t g = 0; g < gs.size(); ++g) { const Group& G = gs[g]; const Solid W = wall(G, d, -0.6 * size, 0.6 * size); MeetOptions q = opt; q.tol = tol; Meet m = meetSolids(S, W, q, [&](int f, int w, double t, Ssi& R) { return onPlane(G.a[(size_t)w], S.f[(size_t)f].s, d, 0.6 * size, size, t, R); }); const int nv = (int)M.v.size(), na = (int)atom.size(); M.tol = std::max(M.tol, m.tol); for (const Atom& a : G.a) { atom.push_back(a); cls.push_back(a.from); }
    for (const P3& p : m.v) { M.v.push_back(p); of.push_back((int)g); } M.touch.insert(M.touch.end(), m.touch.begin(), m.touch.end());
    for (MeetPiece& p : m.p) { P3 a = L.at(p.c.eval(p.t0)); double len = 0; for (double k : {0.3, 0.6, 1.0}) len = std::max(len, dist(a, L.at(p.c.eval(p.t0 + k * (p.t1 - p.t0))))); if (len <= 20 * tol) { double real = 0; for (double k : {0.3, 0.6, 1.0}) real = std::max(real, dist(p.c.eval(p.t0), p.c.eval(p.t0 + k * (p.t1 - p.t0)))); if (real > 3 * len) continue; }  // (seen as a point)
      if (p.b[0] >= 0 && p.a[1] < 0 && p.b[1] < 0) plainly(p, G.a[(size_t)p.b[0]], S.f[(size_t)p.a[0]].s, d, tol); p.v0 += nv; p.v1 += nv; for (int& x : p.b) if (x >= 0) x += na; if (opt.only >= 0) for (int& x : p.a) if (x >= 0) x = opt.only; M.p.push_back(std::move(p)); }
    if (gs.size() > 1) { ends.push_back({fsweep::first(G.a[0].q), (int)g}); ends.push_back({fsweep::last(G.a.back().q), (int)g}); } }
  // the parts of a wall that was taken in parts: the curves go on over the lines where it was cut
  if (gs.size() > 1) { std::vector<int> to(M.v.size()); for (size_t i = 0; i < to.size(); ++i) to[i] = (int)i; const size_t ng = gs.size(); for (size_t g = 0; g < ng; ++g) { const size_t h = (g + 1) % ng; if (h == 0 && !s.closed) break; const P3 j = ends[2 * g + 1].p; std::vector<int> x, y; for (size_t v = 0; v < M.v.size(); ++v) { if (dist(L.at(M.v[v]), j) > 10 * tol) continue; if (of[v] == (int)g) x.push_back((int)v); if (of[v] == (int)h) y.push_back((int)v); } for (int u : x) { int best = -1; double bd = 1e3 * tol; for (int v : y) if (v != u && dist(M.v[(size_t)u], M.v[(size_t)v]) < bd) { bd = dist(M.v[(size_t)u], M.v[(size_t)v]); best = v; } if (best >= 0) { int r = u; while (to[(size_t)r] != r) r = to[(size_t)r]; int q = best; while (to[(size_t)q] != q) q = to[(size_t)q]; to[(size_t)std::max(r, q)] = std::min(r, q); } } }
    for (MeetPiece& p : M.p) for (int* v : {&p.v0, &p.v1}) while (to[(size_t)*v] != *v) *v = to[(size_t)*v]; }
  std::vector<OnWire> r = meetWires(M, opt, &cls); for (OnWire& w : r) for (int& x : w.b) if (x >= 0) x = cls[(size_t)x]; return r; }

}  // namespace fb
