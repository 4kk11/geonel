// fast/fb_hidden.hpp — a drawing of bodies seen along a direction: flat lines, those one sees apart from the hidden ones (Rhino: Make2D).
//
//   Drawing hiddenLines(bodies, d, up, options)    d: from the bodies to the eye. The drawing lies in z = 0: x to the right, y up (up: what is up in it; none: z, or y where one looks along z).
//                                                  A point p of space lies at (p . x, p . y) of drawingFrame(d, up)
//   array<Drawing, 3> threeViews(bodies, options)  the front (seen from -y), the top and the right side, side by side and in line: in the third angle (the top over the front, the right side to
//                                                  the right of it) or the first (the top below, the right side to the left)
//
// The lines are the outline of bent faces, the edges with an angle and the free edges (fb_silhouette.hpp), and the smooth edges where asked (tangent). All bodies, solids and sheets, hide one another.
// Where lines fall on one another in the drawing one is given, and it is seen if one of them is. Bodies that run into one another hide one another rightly, but the line where they
// meet is not drawn.
//
// How. Every line is pressed flat, its parameter kept, and cut: where it goes straight to the eye (the cusps of an outline, the two ends of a circle seen from its edge), before it has turned by more
// than a right angle, wherever it meets another line or begins or ends to run along one, and where it goes through another body. Between two cuts it is seen or hidden as a whole. That is asked at places within: a little to the left and to
// the right of the line, nearer than any other line is, a ray goes to the eye through the faces themselves (no triangles). A face that does not hold the place hides it if it is met in front. One that holds
// it, the line's own, is met at a depth that goes to nothing with the step aside; if it does not, that is another part of the same face, in front. Covered on both sides: hidden. On one side only: what
// covers it ends just there, so that its border, which is seen, lies on this line: seen. Where the places within do not agree the change is looked for and cut there.
//
// Refused (FastError): input: no body, no direction, a number that is none; loose: a body whose tolerance, or that of an edge of it, is more than 1.25e-4 of its own size: its lines are too far off its faces to tell
// (of its own, not of the whole drawing: a small rough body beside a large one would else pass, with lines that are off by much of it); unsure: whether a line is seen cannot be told (the place is in the words), or two lines were found to cross where they are not cut
// (by another way than the cuts were found); budget: too much work.
// Lines nearer to one another than 1.25e-4 of the size need not be told apart: where it cannot be told between them, one that lies by a line that is seen is put to it (Drawing::joined: where; none that is seen is put to a hidden
// one), and what is left is seen if one side of all of them is free, and hidden if one face lies in front of all of them. What is in front of a line by less than 2.5e-6 of the size counts as touching it, not as hiding it.
// What is not told but taken from beside it on the same line, no stretch longer than 1e-3 of the size, nor 1e-2 all together: a bit shorter than 5e-5 of the size (four times the tolerance if that is
// more), a bit all of which lies within 1.25e-4 of the size of other lines (by a cusp, where lines touch), and the place where a line goes under right by a cusp. Drawing::untold: where these are; bits: how
// long they are together. These bounds hold however loose the bodies are: what would need more is refused.
#pragma once
#include "fb_silhouette.hpp"
#include "fb_wire_cross.hpp"

namespace fb {

struct HiddenOptions { double tol = 0; bool hidden = true, tangent = false; double most = 4e7; bool first = false; double gap = 0; };  // tol 0: 1e-6 of the size, more where the bodies are loose, up to six times what the edges are loose, and 1.25e-4, where it cannot be told otherwise: lines so near in the drawing are one. hidden: false: those are left out. tangent: smooth edges too. most: work for each outline. first, gap: of threeViews (0: a fifth of the size)
// a stretch of a line of which it was not told whether it is seen, and that was given the answer of what is beside it on its line. w: where it is in the drawing. from, to: its ends in space.
// line: which of `hidden` (hidden) or else of `seen` holds it (its beginning), -1: none, it was left out. change: the line goes from seen to hidden somewhere in it
struct Untold { Path w; P3 from, to; double length = 0; bool hidden = false, change = false; int line = -1; };
struct Drawing { std::vector<Path> seen, hidden; std::vector<Untold> untold, joined; double all = 0, doubled = 0, bits = 0, tol = 0; };  // all: the length of all lines as pressed flat; doubled: of those left out because another lies there; tol: how near lines were taken for one

inline Frame drawingFrame(const P3& d, P3 up = {0, 0, 0}) {
  if (!(norm(d) > 0) || !std::isfinite(norm(d)) || !std::isfinite(norm(up))) throw FastError("input", "a direction is needed");
  Frame f; f.z = unit(d); if (!(norm(cross(up, f.z)) > 1e-9 * norm(up))) up = std::hypot(f.z.x, f.z.y) > 1e-9 ? P3{0, 0, 1} : P3{0, 1, 0};
  f.x = unit(cross(up, f.z)); f.y = cross(f.z, f.x); return f; }

namespace fhid {

constexpr double Rough = 1.25e-4;  // how loose a body may be, and how near lines may be taken for one, as a share of the size
enum State { Clear = 0, Aside = 1, Both = 2, Unsure = 3 };

// a curve and its picture: the picture at mul t + add is that of the curve at t
struct Line { Strand s; Curve c; double mul = 1, add = 0; size_t path = 0, body = 0; std::array<size_t, 2> side{0, 0}; double of(double t) const { return mul * t + add; } double back(double t) const { return (t - add) / mul; } };
// a part of a picture that turns by a right angle at most and nowhere stops. even: straight, but not with an even parameter: its own straight line (w), from there to there
struct Piece { size_t line = 0; double a = 0, b = 1; bool even = false; Path w; Box box; std::vector<P3> z; double sag = 0, len = 0; };
struct Bit { size_t piece = 0; double u0 = 0, u1 = 1; double len = 0; State s = Unsure; int group = -1; bool small = false, under = false, asked = false; };
struct Taken { size_t piece = 0; double u0 = 0, u1 = 1; bool change = false; };

struct Scene {
  struct Side { Domain D; Patch P; double tol = 0; size_t body = 0; double x0 = 1e300, y0 = 1e300, x1 = -1e300, y1 = -1e300; };
  Frame f; double size = 0, tol = 0, low = 0, high = 0, eps = 0, least = 0; std::vector<Side> face; std::vector<Line> line; std::vector<Piece> piece; std::vector<std::vector<double>> cut; std::vector<Piece> quiet; bool silent = false; size_t bodies = 0; struct Same { size_t i, j; double u0, u1, v0, v1; }; std::vector<Same> same; std::vector<std::vector<size_t>> sameOf;
  P3 flat(const P3& p) const { const P3 q = p - f.o; return {dot(q, f.x), dot(q, f.y), 0}; } P3 turned(const P3& v) const { return {dot(v, f.x), dot(v, f.y), 0}; } double depth(const P3& p) const { return dot(p - f.o, f.z); }

  Scene(const std::vector<const Solid*>& S, const Frame& view, double tol_) : f(view) {
    Box all; double most = 0; for (const Solid* s : S) { if (s->f.empty()) continue; const Box b = fmeet::boxOfAll(*s); all.add(b.lo); all.add(b.hi); most = std::max(most, s->tol); } size = all.size(); if (!(size > 0) || !std::isfinite(size)) throw FastError("input", "a body with a size is needed");
    f.o = (all.lo + all.hi) * 0.5; tol = std::max(tol_ > 0 ? tol_ : 1e-6 * size, std::min(6 * most, Rough * size)); eps = std::max(most, 1e-7 * size); least = std::min(std::max(5e-5 * size, 4 * tol), longest()); low = -0.51 * size - 10 * tol; high = -low;
    size_t n = 0; for (const Solid* s : S) n += s->f.size(); face.resize(n); n = 0; for (const Solid* s : S) { ++bodies; for (size_t i = 0; i < s->f.size(); ++i) { Side& q = face[n++]; q.body = bodies; q.D = faceDomain(*s, (int)i); q.P.s = &s->f[i].s; q.P.box = faceBox(*s, (int)i); q.tol = std::max(s->tol, 1e-9 * size); for (const Arc& a : q.D.arcs) q.tol = std::max(q.tol, a.tol); q.P.box.grow(2 * q.tol); patchRange(q.D, q.P);
      for (int k = 0; k < 8; ++k) { const P3 c = flat({k & 1 ? q.P.box.hi.x : q.P.box.lo.x, k & 2 ? q.P.box.hi.y : q.P.box.lo.y, k & 4 ? q.P.box.hi.z : q.P.box.lo.z}); q.x0 = std::min(q.x0, c.x); q.x1 = std::max(q.x1, c.x); q.y0 = std::min(q.y0, c.y); q.y1 = std::max(q.y1, c.y); } } } }

  // ---- lines and their pictures
  void add(const Strand& s, size_t path, size_t body = 0) {
    Line l; l.s = s; l.path = path; l.body = body; const Curve& c = s.c; const double L = s.t1 - s.t0; if (!(L > 0)) return; std::vector<double> at;  // at: where it is cut, in the parameter of the picture
    if (c.kind == Curve::Line) { const P3 v = turned(c.f.x); const double n = norm(v); if (n * L <= tol) return; l.c.kind = Curve::Line; l.c.f.o = flat(c.f.o); l.c.f.x = v * (1 / n); l.c.f.y = P3{-l.c.f.x.y, l.c.f.x.x, 0}; l.mul = n; at = {l.of(s.t0), l.of(s.t1)}; }
    else if (c.kind == Curve::Circle || c.kind == Curve::Ellipse) {  // two radii of the picture that belong together, then its axes
      const P3 X = turned(c.f.x) * c.r, Y = turned(c.f.y) * c.r2; const double w = 0.5 * std::atan2(2 * dot(X, Y), dot(X, X) - dot(Y, Y)); const P3 A = X * std::cos(w) + Y * std::sin(w), B = Y * std::cos(w) - X * std::sin(w); l.add = -w; l.c.kind = norm(A) - norm(B) <= 1e-12 * norm(A) ? Curve::Circle : Curve::Ellipse;
      l.c.f.o = flat(c.f.o); l.c.f.x = unit(A); l.c.f.z = {0, 0, A.x * B.y - A.y * B.x < 0 ? -1.0 : 1.0}; l.c.f.y = cross(l.c.f.z, l.c.f.x); l.c.r = norm(A); l.c.r2 = l.c.kind == Curve::Circle ? l.c.r : norm(B); const double a = l.of(s.t0), b = l.of(s.t1); at.push_back(a); for (double q = 0.5 * PI * std::ceil(a / (0.5 * PI)); q < b; q += 0.5 * PI) if (q > a + 1e-9 && q < b - 1e-9) at.push_back(q); at.push_back(b); }
    else if (c.kind == Curve::BSpline) { l.c = c; for (P3& p : l.c.cp) p = flat(p);
      std::vector<double> t; { std::vector<double> k{s.t0}; for (double x : c.k.t) if (x > k.back() + 1e-12 * L && x < s.t1 - 1e-12 * L) k.push_back(x); k.push_back(s.t1); const int n = std::max(4 * c.k.deg, 32 / (int)k.size()); for (size_t i = 0; i + 1 < k.size(); ++i) for (int j = 0; j < n; ++j) t.push_back(k[i] + (k[i + 1] - k[i]) * j / n); t.push_back(s.t1); }
      auto slow = [&](double x) { P3 d; c.eval(x, &d); const double n = norm(d); return n > 0 ? norm(turned(d)) / n : 0; }; std::vector<double> v; for (double x : t) v.push_back(slow(x)); std::vector<double> stop;
      for (size_t i = 0; i < t.size(); ++i) { if ((i && v[i] > v[i - 1]) || (i + 1 < t.size() && v[i] > v[i + 1]) || v[i] > 0.3) continue; double a = t[i ? i - 1 : 0], b = t[std::min(i + 1, t.size() - 1)]; for (int k = 0; k < 50; ++k) { const double x = a + 0.381966 * (b - a), y = b - 0.381966 * (b - a); if (slow(x) < slow(y)) b = y; else a = x; } const double x = 0.5 * (a + b); if (x > s.t0 + 1e-7 * L && x < s.t1 - 1e-7 * L && (stop.empty() || x > stop.back() + 1e-7 * L)) stop.push_back(x); }
      at.push_back(s.t0); size_t k = 0; double turn = 0; P3 was; bool have = false; for (size_t i = 0; i < t.size(); ++i) { while (k < stop.size() && stop[k] <= t[i]) { at.push_back(stop[k++]); turn = 0; have = false; } P3 d; l.c.eval(t[i], &d); if (!(norm(d) > 0)) continue; if (have) { const double g = std::fabs(std::atan2(was.x * d.y - was.y * d.x, dot(was, d))); if (turn + g > 1.5 && i + 1 < t.size() && t[i - 1] > at.back() + 1e-9 * L) { at.push_back(t[i - 1]); turn = 0; } turn += g; } was = d; have = true; } at.push_back(s.t1); }
    else throw FastError("input", "a line of an unknown kind");
    line.push_back(l); for (size_t i = 0; i + 1 < at.size(); ++i) part(line.size() - 1, at[i], at[i + 1]); }
  void part(size_t i, double a, double b) {
    const Line& l = line[i]; Piece p; p.line = i; p.a = a; p.b = b; const int n = l.c.kind == Curve::Line ? 1 : 64; for (int k = 0; k <= n; ++k) p.z.push_back(l.c.eval(a + (b - a) * k / n)); const P3 A = p.z[0], B = p.z.back(); const double c = dist(A, B); if (l.c.kind == Curve::Line) { p.len = c; p.w = {strandOf(l.c, a, b)}; }
    else { bool even = c > 0; for (const P3& q : p.z) { p.len += dist(q, &q == &p.z[0] ? q : *(&q - 1)); if (even && fwx::toSegment(q, A, B - A, c * c) > 0.1 * tol) even = false; } if (p.len <= tol) return; if (even && p.len <= c + tol) { p.even = true; p.len = c; p.w = linePath({A, B}); p.z = {A, B}; } else { p.w = {strandOf(l.c, a, b)}; for (int k = 0; k < n; ++k) p.sag = std::max(p.sag, 1.5 * dist(l.c.eval(a + (b - a) * (k + 0.5) / n), (p.z[(size_t)k] + p.z[(size_t)k + 1]) * 0.5)); } }
    if (p.len <= tol) return; for (const P3& q : p.z) p.box.add(q); p.box.grow(p.sag + tol); (silent ? quiet : piece).push_back(std::move(p)); }

  // the place of a piece nearest to q, as a share of it. (wireFoot of fb_wire_cross.hpp misses it on an ellipse as thin as a circle seen from its edge, where the arc begins a hair past the tip)
  double foot(const Piece& p, const P3& q, double* d) const {
    const size_t n = p.z.size() - 1; double best = 1e300; size_t at_ = 0; for (size_t i = 0; i < n; ++i) { const P3 v = p.z[i + 1] - p.z[i]; const double e = fwx::toSegment(q, p.z[i], v, dot(v, v)); if (e < best) { best = e; at_ = i; } }
    if (n == 1) { const P3 v = p.z[1] - p.z[0]; *d = best; return std::min(1.0, std::max(0.0, dot(q - p.z[0], v) / dot(v, v))); }
    // near-by bits as good but for how far the line is off them, each looked into
    const Curve& c = line[p.line].c; auto off = [&](double u) { return dist(c.eval(p.a + u * (p.b - p.a)), q); }; double u = 0, e = off(0); if (off(1) < e) { u = 1; e = off(1); } const double lim = best + 2 * p.sag; for (size_t i = 0; i < n; ++i) { if (i != at_) { const P3 v = p.z[i + 1] - p.z[i]; if (fwx::toSegment(q, p.z[i], v, dot(v, v)) > lim) continue; }
      double a = std::max(0.0, ((double)i - 0.5) / (double)n), b = std::min(1.0, ((double)i + 1.5) / (double)n); for (int k = 0; k < 45; ++k) { const double x = a + 0.381966 * (b - a), y = b - 0.381966 * (b - a); if (off(x) < off(y)) b = y; else a = x; } const double x = 0.5 * (a + b), w = off(x); if (w < e) { e = w; u = x; } }
    *d = e; return u; }

  // the parameter of the picture at a share u of a piece
  double at(const Piece& p, double u) const { if (u <= 0) return p.a; if (u >= 1) return p.b; if (!p.even) return p.a + u * (p.b - p.a); const Curve& c = line[p.line].c; const P3 A = p.z[0], d = unit(p.z[1] - A); const double x = u * p.len; double a = p.a, b = p.b; for (int k = 0; k < 60; ++k) { const double m = 0.5 * (a + b); (dot(c.eval(m) - A, d) < x ? a : b) = m; } return 0.5 * (a + b); }

  // a smooth edge that is not drawn: no step aside may go over it, for the face beyond it does not hold the place
  void beyond(const Strand& s, size_t f, size_t g) { silent = true; const size_t n = line.size(); add(s, 0); silent = false; if (line.size() > n) line.back().side = {f, g}; }

  // ---- where they meet
  void meet() {
    cut.assign(piece.size(), {}); sameOf.assign(piece.size(), {}); std::vector<size_t> o(piece.size()); for (size_t i = 0; i < o.size(); ++i) o[i] = i; std::sort(o.begin(), o.end(), [&](size_t a, size_t b) { return piece[a].box.lo.x < piece[b].box.lo.x; });
    std::vector<std::pair<size_t, size_t>> two; std::vector<size_t> live; for (size_t j : o) { size_t n = 0; for (size_t i : live) if (piece[i].box.hi.x >= piece[j].box.lo.x) { live[n++] = i; if (piece[i].box.meets(piece[j].box)) two.push_back({std::min(i, j), std::max(i, j)}); } live.resize(n); live.push_back(j); }
    std::sort(two.begin(), two.end()); if (two.size() > 4000000) throw FastError("budget", "too many lines cross"); std::vector<std::vector<WireCross>> got(two.size()); CrossOptions c; c.tol = tol;
    par::each(two.size(), [&](size_t k) { const Piece &p = piece[two[k].first], &q = piece[two[k].second]; const bool lp = p.z.size() == 2, lq = q.z.size() == 2;
      if (lp && lq) {  // two straight ones at an angle: a formula
        const P3 a = p.z[1] - p.z[0], b = q.z[1] - q.z[0], g = q.z[0] - p.z[0]; const double D = a.x * b.y - a.y * b.x; if (std::fabs(D) > 1e-3 * p.len * q.len) { const double u = (g.x * b.y - g.y * b.x) / D, v = (g.x * a.y - g.y * a.x) / D, eu = 2 * tol / p.len, ev = 2 * tol / q.len; if (u >= -eu && u <= 1 + eu && v >= -ev && v <= 1 + ev) { WireCross x; x.u0 = x.u1 = std::min(1.0, std::max(0.0, u)); x.v0 = x.v1 = std::min(1.0, std::max(0.0, v)); got[k] = {x}; } return; }
        // all but in line: where the one is within the tolerance of the other
        const double L = p.len * p.len, M = q.len * q.len, w0 = dot(g, a) / L, w1 = dot(q.z[1] - p.z[0], a) / L; double lo = std::max(0.0, std::min(w0, w1)), hi = std::min(1.0, std::max(w0, w1)); const double s0 = (g.x * b.y - g.y * b.x) / q.len, by = -D / q.len; if (std::fabs(by) > 0) { const double x = (tol - s0) / by, y = (-tol - s0) / by; lo = std::max(lo, std::min(x, y)); hi = std::min(hi, std::max(x, y)); } else if (std::fabs(s0) > tol) return;
        if (hi < lo - 2 * tol / p.len) return; if (hi < lo) lo = hi = 0.5 * (lo + hi); auto on = [&](double u) { return std::min(1.0, std::max(0.0, dot(p.z[0] + a * u - q.z[0], b) / M)); }; WireCross x; x.u0 = std::min(1.0, std::max(0.0, lo)); x.u1 = std::min(1.0, std::max(0.0, hi)); x.v0 = on(x.u0); x.v1 = on(x.u1); x.overlap = (x.u1 - x.u0) * p.len > 4 * tol; got[k] = {x}; return; }
      got[k] = crossWires(p.w, q.w, c); });
    for (size_t k = 0; k < two.size(); ++k) for (const WireCross& x : got[k]) { const size_t i = two[k].first, j = two[k].second; if (x.overlap) { if ((x.u1 - x.u0) * piece[i].len > 4 * tol) { sameOf[i].push_back(same.size()); sameOf[j].push_back(same.size()); same.push_back({i, j, x.u0, x.u1, x.v0, x.v1}); } for (double u : {x.u0, x.u1}) cut[i].push_back(u); for (double v : {x.v0, x.v1}) cut[j].push_back(v); } else { cut[i].push_back(0.5 * (x.u0 + x.u1)); cut[j].push_back(0.5 * (x.v0 + x.v1)); } }
    pierce();
    // lines that lie on one another are cut at the same places
    for (int pass = 0; pass < 3; ++pass) if (!carry()) break; }
  // where a line goes through a face of another body
  void pierce() {
    if (bodies < 2) return; std::vector<std::vector<double>> at_(piece.size()); par::each(piece.size(), [&](size_t i) { const Piece& p = piece[i]; const Line& l = line[p.line]; const double t0 = l.back(p.a), t1 = l.back(p.b); Box b = curveBox(l.s.c, t0, t1); b.grow(tol); for (const Side& s : face) { if (s.body == l.body || !b.meets(s.P.box)) continue; for (const CurveHit& h : curveSurf(l.s.c, t0, t1, s.P, s.tol).h) if (s.D.where(h.p, 2 * s.tol) >= 0) { const double t = l.of(h.t); at_[i].push_back(p.even ? dot(l.c.eval(t) - p.z[0], p.z[1] - p.z[0]) / (p.len * p.len) : (t - p.a) / (p.b - p.a)); } } });
    for (size_t i = 0; i < piece.size(); ++i) for (double u : at_[i]) if (u > 0 && u < 1) cut[i].push_back(u); }
  bool carry() {
    bool any = false; for (const Same& s : same) for (int way = 0; way < 2; ++way) { const size_t i = way ? s.j : s.i, j = way ? s.i : s.j; const double lo = way ? std::min(s.v0, s.v1) : s.u0, hi = way ? std::max(s.v0, s.v1) : s.u1; const std::vector<double> l = cut[i]; for (double u : l) if (u > lo && u < hi) { double d; const double v = foot(piece[j], wireAt(piece[i].w, u), &d); bool have = v * piece[j].len <= 2 * tol || (1 - v) * piece[j].len <= 2 * tol; for (double x : cut[j]) have = have || std::fabs(x - v) * piece[j].len <= 2 * tol; if (!have) { cut[j].push_back(v); any = true; } } } return any; }

  // ---- is a place seen
  struct Ray { double top = -1e300, own = -1e300, slack = 0; size_t by = 0; bool doubt = false; };  // top: the deepest in front of a face that does not hold the place; own: of one that does and is bent (slack: nearer than that its loose border may be all there is to it)
  // whether a face holds the place p, asked once for each face and place
  struct Place { P3 p; double z; std::vector<std::pair<size_t, char>> holds; };
  bool holds(Place& P, size_t k) const { for (const auto& h : P.holds) if (h.first == k) return h.second != 0; const Side& q = face[k]; const double e = std::max(4 * q.tol, 2.5 * tol); const UV w = q.P.s->nearest(P.p); const bool r = dist(q.P.s->eval(w.u, w.v), P.p) <= e && q.D.whereUV(w, P.p, e) >= 0; P.holds.push_back({k, (char)r}); return r; }
  Ray ray(Place& P, const P3& q, double by) const {
    Ray r; Curve l; l.kind = Curve::Line; l.f.o = f.o + f.x * q.x + f.y * q.y + f.z * low; l.f.x = f.z; const double L = high - low; for (size_t k = 0; k < face.size(); ++k) { const Side& s = face[k]; if (q.x < s.x0 || q.x > s.x1 || q.y < s.y0 || q.y > s.y1) continue; double a = 0, b = L; if (!clipLine(l.f.o, l.f.x, s.P.box, a, b) || b + low < P.z) continue;
      const CurveHits H = curveSurf(l, 0, L, s.P, std::min(s.tol, 1e-7 * size));  // (how loose the edges are says nothing of the surface: with that a ray that passes beside the outline would touch it)
      if (H.on) { r.doubt = true; continue; } for (const CurveHit& h : H.h) { const double z = h.t + low; if (z <= P.z) continue; const int w = s.D.where(h.p, 2 * s.tol); if (w < 0) continue; if (holds(P, k)) { if (s.P.s->kind == Surf::Plane) continue; if (w == 0 && by < 4 * s.tol && z - P.z >= 20 * s.tol) { r.doubt = true; continue; } if (by < 2 * s.tol && z - P.z < 20 * s.tol) r.doubt = true; if (z > r.own) { r.own = z; r.slack = 20 * s.tol; } continue; } if (w == 0 && by < 4 * s.tol) { r.doubt = true; continue; } if (z > r.top) { r.top = z; r.by = k; } } }
    return r; }
  // is it covered a step h to one side (way): 1, 0, or -1: not to be told
  int covered(Place& P, const P3& q, const P3& way, double h, double room) const {
// (what is in doubt is a border near by: it may let the place be free, but takes nothing from what covers it well in front)
    const Ray a = ray(P, q + way * h, h); if (a.top > P.z + 2 * eps) return 1; const int none = a.doubt || a.top > P.z ? -1 : 0; const double g = a.own - P.z; if (!(g > 0) || g <= 1e-9 * size) return none; const double big = std::min(16 * h, room); if (big < 3 * h) return -1;
    const Ray b = ray(P, q + way * big, big), c = ray(P, q + way * (0.25 * h), 0.25 * h); if (!(b.own > P.z)) return -1; if (c.own < P.z) return none; const double x = g / (b.own - P.z), y = (c.own - P.z) / g; if (x > 0.8 || y > 0.85) return y > 0.7 && !(a.doubt && g < a.slack) ? 1 : -1; return x < 0.6 && y < 0.75 && !b.doubt && !c.doubt ? none : -1; }
  // where a smooth edge lies under the place in the drawing (the outline of a rounding by the wall it runs into), both its faces belong to the place, though it may be some way off along the view
  void beside(Place& P, const P3& q) const { for (const Piece& p : quiet) { if (q.x < p.box.lo.x - 2 * tol || q.x > p.box.hi.x + 2 * tol || q.y < p.box.lo.y - 2 * tol || q.y > p.box.hi.y + 2 * tol) continue; double d; const double u = foot(p, q, &d); if (d > 2 * tol) continue; const Line& l = line[p.line]; if (std::fabs(depth(l.s.c.eval(l.back(at(p, u)))) - P.z) > 0.02 * size) continue; for (size_t f : l.side) P.holds.push_back({f, 1}); } }
  // the way to the nearest other line of the drawing (those that lie on this one do not count)
  double room(size_t i, double u, double u0, double u1, const P3& q) const {
    double best = 0.05 * size; best = std::min({best, dist(q, wireAt(piece[i].w, u0)), dist(q, wireAt(piece[i].w, u1))}); for (size_t j = 0; j < piece.size(); ++j) { const Piece& p = piece[j]; if (j == i || q.x < p.box.lo.x - best || q.x > p.box.hi.x + best || q.y < p.box.lo.y - best || q.y > p.box.hi.y + best) continue; bool on = false; for (size_t k : sameOf[i]) { const Same& s = same[k]; if (s.i == i && s.j == j && u >= s.u0 && u <= s.u1) on = true; if (s.j == i && s.i == j && u >= std::min(s.v0, s.v1) && u <= std::max(s.v0, s.v1)) on = true; } if (on) continue;
      double d = 1e300; for (size_t k = 0; k + 1 < p.z.size(); ++k) { const P3 v = p.z[k + 1] - p.z[k]; d = std::min(d, fwx::toSegment(q, p.z[k], v, dot(v, v))); } if (d - p.sag >= best) continue; if (d > 4 * p.sag) d -= p.sag; else foot(p, q, &d); best = std::min(best, d); }
    for (const Piece& p : quiet) { if (q.x < p.box.lo.x - best || q.x > p.box.hi.x + best || q.y < p.box.lo.y - best || q.y > p.box.hi.y + best) continue; double d = 1e300; for (size_t k = 0; k + 1 < p.z.size(); ++k) { const P3 v = p.z[k + 1] - p.z[k]; d = std::min(d, fwx::toSegment(q, p.z[k], v, dot(v, v))); } if (d < best && d <= 4 * (p.sag + tol)) foot(p, q, &d); if (d > 2 * tol) best = std::min(best, d); }
    return best; }
  State look(size_t i, double u, double u0, double u1) const {
    const Piece& p = piece[i]; const Line& l = line[p.line]; const double t = at(p, u); Place P; P.p = l.s.c.eval(l.back(t)); P.z = depth(P.p); P3 d; const P3 q = flat(P.p); if (p.even || l.c.kind == Curve::Line) d = p.z[1] - p.z[0]; else l.c.eval(t, &d); if (!(norm(d) > 0)) return Unsure; const P3 n = unit(P3{-d.y, d.x, 0}); const double far = 0.3 * room(i, u, u0, u1, q); beside(P, q);
    // a small step first, larger and smaller ones where that does not tell
    bool open = false; const double h0 = std::min(far / 16, 1e-5 * size); for (double h : {h0, 4 * h0, 16 * h0, 0.25 * h0, 0.6 * far}) { if (h > 0.6 * far || h < 0.02 * eps) continue; const int a = covered(P, q, n, h, 2 * far), b = covered(P, q, n * -1, h, 2 * far); if (h < 2 * eps) {  // so near the line only this is told: covered on both sides, and that as far out as the line may be off its place
        auto front = [&](double way) { const Ray r = ray(P, q + n * (way * 2.5 * eps), 2.5 * eps); return std::max(r.top, r.own) > P.z + 20 * eps; }; if (a != 1 || b != 1 || !front(1) || !front(-1)) continue; }
      if (a >= 0 && b >= 0) return (State)(a + b); open = open || a == 0 || b == 0; } return open ? Aside : Unsure; }  // (free on one side is seen, whatever the other is)

  // ---- all bits of the lines
  std::vector<Bit> bit; std::vector<Taken> taken, joined; std::vector<size_t> begin;  // begin: of each piece its first bit
  void split() {
    bit.clear(); begin.clear(); for (size_t i = 0; i < piece.size(); ++i) { begin.push_back(bit.size()); std::vector<double> c = cut[i]; std::sort(c.begin(), c.end()); const double L = piece[i].len, e = 2 * tol / L; std::vector<double> k{0}; for (double x : c) if (x > k.back() + e && x < 1 - e) k.push_back(x); k.push_back(1); for (size_t j = 0; j + 1 < k.size(); ++j) { Bit b; b.piece = i; b.u0 = k[j]; b.u1 = k[j + 1]; b.len = lengthOf(i, k[j], k[j + 1]); b.small = b.len < least; bit.push_back(b); } } begin.push_back(bit.size()); }
  double lengthOf(size_t i, double u0, double u1) const { const Piece& p = piece[i]; if (p.z.size() == 2) return p.len * (u1 - u0); return wireLength({strandOf(line[p.line].c, at(p, u0), at(p, u1))}); }

  // the state of a bit; where it changes within, the places of that come in `change`
  void ask(Bit& b, std::vector<double>& change, std::vector<Taken>& wide) const {
    auto see = [&](double k) { return look(b.piece, b.u0 + k * (b.u1 - b.u0), b.u0, b.u1); }; std::vector<std::pair<double, State>> l; for (double k : {0.5, 0.21, 0.83, 0.03, 0.97}) { const bool end = k < 0.06 || k > 0.94; if (k == 0.03 && b.len < 20 * least) break;
      const State s = see(k); if (s != Unsure && !(end && s == Aside)) l.push_back({k, s}); if (b.small && !l.empty()) break; }
    if (l.size() < 2 && !(b.small && !l.empty())) for (double k : {0.35, 0.67, 0.09, 0.93}) { const State s = see(k); if (s != Unsure) l.push_back({k, s}); if (l.size() > 1) break; }
    if (l.empty()) { b.s = Unsure; return; } std::sort(l.begin(), l.end()); b.s = l[0].second; for (size_t i = 0; i + 1 < l.size(); ++i) { if (l[i].second == l[i + 1].second) continue; double x = l[i].first, y = l[i + 1].first; for (int k = 0; k < 40 && (y - x) * b.len > tol; ++k) { State s = Unsure; double m = 0; for (double w : {0.5, 0.4, 0.6, 0.25, 0.75}) { m = x + w * (y - x); s = see(m); if (s != Unsure) break; } if (s == Unsure) break; (s == l[i].second ? x : y) = m; } const double off = lengthOf(b.piece, b.u0 + x * (b.u1 - b.u0), b.u0 + y * (b.u1 - b.u0)); if (off > least) { if (off > longest()) { b.s = Unsure; return; } wide.push_back({b.piece, b.u0 + x * (b.u1 - b.u0), b.u0 + y * (b.u1 - b.u0), true}); } change.push_back(b.u0 + 0.5 * (x + y) * (b.u1 - b.u0)); } }

  void judge() {
    split(); for (int pass = 0;; ++pass) { std::vector<std::vector<double>> c(bit.size()); std::vector<std::vector<Taken>> wide(bit.size()); std::vector<Bit> old = bit; par::each(bit.size(), [&](size_t k) { if (bit[k].s == Unsure && bit[k].group != -2) ask(bit[k], c[k], wide[k]); }); for (const auto& l : wide) taken.insert(taken.end(), l.begin(), l.end()); bool more = false; for (size_t k = 0; k < bit.size(); ++k) for (double u : c[k]) { cut[bit[k].piece].push_back(u); more = true; } if (!more) break; if (pass >= 6) { for (size_t k = 0; k < bit.size(); ++k) if (!c[k].empty()) bit[k].s = Unsure; break; }
      while (carry()) {} old = bit; const std::vector<size_t> from = begin; split(); for (size_t i = 0; i < piece.size(); ++i) for (size_t k = begin[i]; k < begin[i + 1]; ++k) for (size_t o = from[i]; o < from[i + 1]; ++o) if (old[o].u0 == bit[k].u0 && old[o].u1 == bit[k].u1 && c[o].empty()) { bit[k].s = old[o].s; if (old[o].s == Unsure) bit[k].group = -2; } }
    for (Bit& b : bit) b.group = -1; }

  // the last check, by another way than the cuts were found: wherever the pictures of two lines, as short straight bits, go through one another, both of them are cut there
  void proof() const {
    std::vector<size_t> o(piece.size()); for (size_t i = 0; i < o.size(); ++i) o[i] = i; std::sort(o.begin(), o.end(), [&](size_t a, size_t b) { return piece[a].box.lo.x < piece[b].box.lo.x; }); std::vector<std::pair<size_t, size_t>> two; std::vector<size_t> live; for (size_t j : o) { size_t n = 0; for (size_t i : live) if (piece[i].box.hi.x >= piece[j].box.lo.x) { live[n++] = i; if (piece[i].box.meets(piece[j].box)) two.push_back({i, j}); } live.resize(n); live.push_back(j); }
    auto side = [](const P3& u, const P3& v, const P3& x) { return (v.x - u.x) * (x.y - u.y) - (v.y - u.y) * (x.x - u.x); };
    // the crossings of two chains of straight bits (but for what is within the tolerance along the other): f(which bits, the place, the angle)
    auto through = [&](const std::vector<P3>& p, const std::vector<P3>& q, auto&& f_) { Box B; for (const P3& x : q) B.add(x); for (size_t i = 0; i + 1 < p.size(); ++i) { const P3 &a = p[i], &b = p[i + 1]; if (std::max(a.x, b.x) < B.lo.x || std::min(a.x, b.x) > B.hi.x || std::max(a.y, b.y) < B.lo.y || std::min(a.y, b.y) > B.hi.y) continue;
      for (size_t j = 0; j + 1 < q.size(); ++j) { const P3 &c = q[j], &d = q[j + 1]; const double s0 = side(c, d, a), s1 = side(c, d, b), r0 = side(a, b, c), r1 = side(a, b, d); if (!(s0 * s1 < 0 && r0 * r1 < 0)) continue; const P3 u = b - a, v = d - c; f_(i, j, a + u * (s0 / (s0 - s1)), std::fabs(u.x * v.y - u.y * v.x) / (norm(u) * norm(v))); } } };
    auto finer = [&](const Piece& p, size_t i) { if (p.z.size() == 2) return p.z; const double n = (double)p.z.size() - 1, lo = std::max(0.0, ((double)i - 2) / n), hi = std::min(1.0, ((double)i + 3) / n); std::vector<P3> z; for (int k = 0; k <= 320; ++k) z.push_back(line[p.line].c.eval(at(p, lo + (hi - lo) * k / 320))); return z; };
    std::vector<char> bad(two.size(), 0); par::each(two.size(), [&](size_t t) { const size_t I[2] = {two[t].first, two[t].second}; const Piece &p = piece[I[0]], &q = piece[I[1]]; for (size_t m : sameOf[I[0]]) if (same[m].i == I[1] || same[m].j == I[1]) return;
      auto cutAt = [&](const P3& x, double far) { for (int k = 0; k < 2; ++k) { const Piece& g = piece[I[k]]; bool have = dist(x, g.z[0]) <= far || dist(x, g.z.back()) <= far; for (size_t m = begin[I[k]]; m < begin[I[k] + 1] && !have; ++m) have = dist(x, wireAt(g.w, bit[m].u0)) <= far; if (!have) return false; } return true; };
      // from there to a cut the two stay within ten times the tolerance of one another: it belongs to that meeting (loose edges of a file that weave about each other)
      auto touching = [&](size_t g, size_t h, const P3& x) { double d; const double u = foot(piece[g], x, &d) ; std::vector<double> c{0, 1}; for (size_t m = begin[g]; m < begin[g + 1]; ++m) c.push_back(bit[m].u0); for (double e : c) { bool near = true; for (int k = 1; k <= 8 && near; ++k) { double o; foot(piece[h], wireAt(piece[g].w, u + (e - u) * k / 8), &o); near = o <= 10 * tol; } if (near) return true; } return false; };
      through(p.z, q.z, [&](size_t i, size_t j, const P3& x, double angle) { if (bad[t] || cutAt(x, 6 * tol / std::max(angle, 1e-3))) return; through(finer(p, i), finer(q, j), [&](size_t, size_t, const P3& y, double w) { if (w > 1e-5 && !cutAt(y, 6 * tol / std::max(w, 1e-3)) && !(touching(I[0], I[1], y) && touching(I[1], I[0], y))) bad[t] = 1; }); }); });
    for (size_t t = 0; t < two.size(); ++t) if (bad[t]) throw FastError("unsure", "two lines cross where neither was cut"); }

  // those that lie on one another: one stays, and it is seen if one of them is
  std::vector<char> gone; void once() {
    std::vector<size_t> up(bit.size()); for (size_t i = 0; i < up.size(); ++i) up[i] = i; std::function<size_t(size_t)> root = [&](size_t i) { while (up[i] != i) i = up[i] = up[up[i]]; return i; };
    for (const Same& s : same) for (size_t a = begin[s.i]; a < begin[s.i + 1]; ++a) { const double m = 0.5 * (bit[a].u0 + bit[a].u1); if (m < s.u0 || m > s.u1) continue; const P3 p = wireAt(piece[s.i].w, m); double d; const double v = foot(piece[s.j], p, &d); if (d > 3 * tol) continue; for (size_t b = begin[s.j]; b < begin[s.j + 1]; ++b) if (v >= bit[b].u0 && v <= bit[b].u1) { const double n = 0.5 * (bit[b].u0 + bit[b].u1); double e; const double w = foot(piece[s.i], wireAt(piece[s.j].w, n), &e); if (e <= 3 * tol && w >= bit[a].u0 && w <= bit[a].u1) up[root(b)] = root(a); break; } }
    std::vector<std::vector<size_t>> g(bit.size()); for (size_t i = 0; i < bit.size(); ++i) g[root(i)].push_back(i); gone.assign(bit.size(), 0);
    for (const auto& l : g) { if (l.empty()) continue; bool clear = false, both = false, open = false; for (size_t i : l) { clear = clear || bit[i].s == Clear || bit[i].s == Aside; both = both || bit[i].s == Both; open = open || bit[i].s == Unsure; } const State s = clear ? Clear : both && !open ? Both : Unsure;
      // the one in front if there is one (then what goes on in the drawing goes on in one curve), a straight one, a long one
      size_t keep = l[0]; for (size_t i : l) { if ((bit[i].s == Clear) != (bit[keep].s == Clear)) { if (bit[i].s == Clear) keep = i; continue; } const Piece &p = piece[bit[i].piece], &k = piece[bit[keep].piece]; if (p.z.size() == 2 && k.z.size() > 2) keep = i; else if ((p.z.size() == 2) == (k.z.size() == 2) && p.len > k.len * (1 + 1e-9)) keep = i; } for (size_t i : l) { gone[i] = i != keep; bit[i].s = s; bit[i].under = both; } } }

  // Lines that all but lie on one another (a part that stands ever so little aslant, seen from above: the upper and the lower rim of a hole): too near to be looked at between, too far apart, or crossing, to be one within
  // the tolerance. What is within Rough of a place is stepped over together. Free on one side: a border that is seen lies there, and this line is drawn for it. Covered on both by one face in front of all of them: hidden
  State band(size_t k) const {
    const Bit& b = bit[k]; const Piece& p = piece[b.piece]; const Line& l = line[p.line]; int free_ = 0, cover = 0, asked = 0; for (double w : {0.5, 0.2, 0.8, 0.35, 0.65, 0.1, 0.9}) { const double u = b.u0 + w * (b.u1 - b.u0), t = at(p, u); Place P; P.p = l.s.c.eval(l.back(t)); P.z = depth(P.p); const P3 q = flat(P.p); P3 g; if (p.z.size() == 2) g = p.z[1] - p.z[0]; else l.c.eval(t, &g); if (!(norm(g) > 0)) continue; const P3 n = unit(P3{-g.y, g.x, 0});
      struct By { double d, z; }; std::vector<By> by; const double reach = 40 * Rough * size; auto look_ = [&](const Piece& o) { if (q.x < o.box.lo.x - reach || q.x > o.box.hi.x + reach || q.y < o.box.lo.y - reach || q.y > o.box.hi.y + reach) return; double d; const double v = foot(o, q, &d); if (d >= reach) return; const Line& m = line[o.line]; by.push_back({d, depth(m.s.c.eval(m.back(at(o, v))))}); };
      for (size_t i = 0; i < piece.size(); ++i) if (i != b.piece) look_(piece[i]); for (const Piece& o : quiet) look_(o); std::sort(by.begin(), by.end(), [](const By& x, const By& y) { return x.d < y.d; }); by.push_back({reach, 0});
      double near = 0, front = P.z; for (size_t i = 0; i < by.size(); ++i) { const double h = std::max(4 * near, 2 * eps); if (near <= Rough * size && by[i].d >= 6 * h) {
          ++asked; beside(P, q); const Ray x = ray(P, q + n * h, h), y = ray(P, q - n * h, h); auto clear = [&](const Ray& r) { return !r.doubt && !(r.top > P.z) && !(r.own > P.z); }; if (clear(x) || clear(y)) ++free_; else if (!x.doubt && !y.doubt && x.by == y.by && std::min(x.top, y.top) > front + 2 * eps + 4 * h) ++cover; break; }
        near = by[i].d; front = std::max(front, by[i].z); if (near > Rough * size) break; } }
    return free_ > 1 && free_ == asked ? Aside : cover > 1 && cover == asked ? Both : Unsure; }  // (all places that can be asked have to say the same: one alone tells of itself, not of all the way)

  // is all of a bit as near to other lines (seen: that are seen) as if it lay on them: the side of a rod seen all but from above, the two lines that come together in a cusp
  bool along(size_t k, bool seen, double off = 0) const {
    if (!(off > 0)) off = 2 * tol;
    const Bit& b = bit[k]; const bool wide = off > 2 * tol; const int n = wide ? 24 : 4; for (int m = 0; m <= n; ++m) { const double x = wide ? 0.5 - 0.5 * std::cos(PI * m / n) : 0.02 + 0.24 * m; const P3 q = wireAt(piece[b.piece].w, b.u0 + x * (b.u1 - b.u0)); bool on = false; for (size_t i = 0; i < piece.size() && !on; ++i) { const Piece& p = piece[i]; if (q.x < p.box.lo.x - off || q.x > p.box.hi.x + off || q.y < p.box.lo.y - off || q.y > p.box.hi.y + off) continue; double d; const double u = foot(p, q, &d); if (d > off) continue; for (size_t j = begin[i]; j < begin[i + 1] && !on; ++j) on = j != k && (seen ? bit[j].s == Clear : i != b.piece) && u >= bit[j].u0 && u <= bit[j].u1; } if (!on) return false; } return true; }

  // how long a bit may be at most that is given the answer of its neighbour: a longer one is refused
  double longest() const { return 1e-3 * size; }

  // bits too short to be asked, or all of them on other lines but for the tolerance, go with what is beside them on their line
  void settle() {
    // the bits in the order of their paths (within a strand that runs backwards they are turned round); from where to where each path goes in it
    const size_t n = bit.size(); auto lineOf = [&](size_t k) { return piece[bit[k].piece].line; }; std::vector<size_t> row(n), pos(n), low(n), high(n); for (size_t k = 0; k < n; ++k) row[k] = k; for (size_t a = 0; a < n;) { size_t b = a; while (b < n && lineOf(b) == lineOf(a)) ++b; if (line[lineOf(a)].s.rev) std::reverse(row.begin() + (long long)a, row.begin() + (long long)b); a = b; } for (size_t i = 0; i < n; ++i) pos[row[i]] = i;
    for (size_t a = 0; a < n;) { size_t b = a; while (b < n && line[lineOf(row[b])].path == line[lineOf(row[a])].path) ++b; for (size_t i = a; i < b; ++i) { low[i] = a; high[i] = b; } a = b; }
    std::vector<char> given(n, 0); for (int go = 0, more = 1; go < 2 || more; go = more ? 0 : go + 1) { more = 0; const bool last = go > 0; for (size_t k = 0; k < n; ++k) if (bit[k].s == Unsure && !gone[k]) {
      Bit& b = bit[k]; const bool dot_ = b.len <= 8 * Rough * size;  // (so short a line is drawn if it is seen: put to another it would be lost: the end of a thin rod)
      if (along(k, true, dot_ ? 0 : 0.9 * Rough * size)) { gone[k] = 1; more = 1; joined.push_back({b.piece, b.u0, b.u1, false}); continue; } if (go == 0 && !b.asked) { b.asked = true; const State s = band(k); if (s != Unsure) { b.s = s == Both ? Both : Clear; more = 1; continue; } } if (dot_ && along(k, true, 0.9 * Rough * size)) { gone[k] = 1; more = 1; joined.push_back({b.piece, b.u0, b.u1, false}); continue; }
      const bool tiny = b.small; if (!b.small) b.small = b.len <= longest() && (along(k, false) || along(k, false, 0.9 * Rough * size)); State s = Unsure; const size_t at0 = pos[k];
      if (b.small) for (int way : {-1, 1}) for (long long i = (long long)at0 + way; i >= (long long)low[at0] && i < (long long)high[at0] && s == Unsure; i += way) { const Bit& o = bit[row[(size_t)i]]; if (o.s != Unsure) s = o.s; else if (!o.small) break; }
      if (s == Unsure && b.under) s = Both;  // (one that lies there with it is hidden)
      if (s == Unsure && !last) { b.small = tiny; continue; }  // (what lies beside it may be told yet)
      if (s == Unsure && !tiny) refuse(b); if (s != Unsure) b.s = s; else gone[k] = 1; given[k] = 1; more = 1; } }
    // those that follow on one another are one stretch, over the start of a path as well
    for (size_t a = 0; a < n; a = high[a]) { double run = 0; const size_t m = high[a] - a; for (size_t i = 0; i < 2 * m; ++i) { const size_t k = row[a + i % m]; if (!given[k]) { run = 0; if (i >= m) break; continue; } run += bit[k].len; if (run > longest()) refuse(bit[k]); if (i + 1 == m && m == (size_t)std::count_if(row.begin() + (long long)a, row.begin() + (long long)high[a], [&](size_t x) { return given[x] != 0; })) break; } }
    for (size_t k = 0; k < n; ++k) if (given[k]) taken.push_back({bit[k].piece, bit[k].u0, bit[k].u1, false}); }
  P3 place(size_t i, double u) const { const Piece& p = piece[i]; const Line& l = line[p.line]; return l.s.c.eval(l.back(at(p, u))); }
  [[noreturn]] void refuse(const Bit& b) const { const P3 x = place(b.piece, 0.5 * (b.u0 + b.u1)); char t[200]; std::snprintf(t, sizeof t, "whether a line is seen cannot be told, at %.6g %.6g %.6g (a bit of it %.3g long)", x.x, x.y, x.z, b.len); throw FastError("unsure", t); }

  // the bits of a path that go on in one another and are of one kind, as paths; back at the place of the drawing
  void write(Drawing& R) const {
    struct Run { size_t line; double a, b; bool even; size_t piece; State s; double u0, u1; size_t bit; }; std::vector<size_t> held; std::vector<int> where(bit.size(), -1); const P3 shift{dot(f.o, f.x), dot(f.o, f.y), 0}; size_t k = 0; while (k < bit.size()) { const size_t path = line[piece[bit[k].piece].line].path; std::vector<Run> l; std::vector<char> on;
      // in the order of the path: within a strand that runs backwards the bits are turned round
      while (k < bit.size() && line[piece[bit[k].piece].line].path == path) { const size_t s = piece[bit[k].piece].line; std::vector<Run> r; std::vector<char> o; for (; k < bit.size() && piece[bit[k].piece].line == s; ++k) { const Piece& p = piece[bit[k].piece]; r.push_back({s, at(p, bit[k].u0), at(p, bit[k].u1), p.even, bit[k].piece, bit[k].s, bit[k].u0, bit[k].u1, k}); o.push_back(!gone[k]); } if (line[s].s.rev) { std::reverse(r.begin(), r.end()); std::reverse(o.begin(), o.end()); } l.insert(l.end(), r.begin(), r.end()); on.insert(on.end(), o.begin(), o.end()); }
      const size_t n = l.size(); auto ends = [&](const Run& r, bool last) { const Line& q = line[r.line]; return q.c.eval(last != q.s.rev ? r.b : r.a); }; auto joins = [&](size_t i, size_t j) { return on[i] && on[j] && l[i].s == l[j].s && dist(ends(l[i], true), ends(l[j], false)) <= 4 * tol; }; size_t from = 0; if (n > 1 && joins(n - 1, 0)) for (size_t i = 1; i < n; ++i) if (!joins(i - 1, i)) { from = i; break; }
      Path w; std::vector<Run> run; auto line2 = [&](const P3& a, const P3& b) { if (!w.empty() && w.back().c.kind == Curve::Line) { const P3 o = fsweep::first(w.back()), m = fsweep::last(w.back()); if (dist(m, a) <= tol && dot(m - o, b - a) > 0 && fwx::toSegment(m, o, b - o, dot(b - o, b - o)) <= 1e-9 * size) { w.back() = linePath({o, b})[0]; return; } } for (const Strand& x : linePath({a, b})) w.push_back(x); };
      auto put = [&](State s) { for (const Run& r : run) { const Line& q = line[r.line]; if (r.even) { const P3 a = wireAt(piece[r.piece].w, r.u0) + shift, b = wireAt(piece[r.piece].w, r.u1) + shift; if (q.s.rev) line2(b, a); else line2(a, b); continue; } Curve c = q.c; c.f.o = c.f.o + shift; if (c.kind == Curve::BSpline) for (P3& p : c.cp) p = p + shift; w.push_back(strandOf(c, r.a, r.b, q.s.rev)); } if (!w.empty()) { auto& to = s == Clear ? R.seen : R.hidden; for (size_t b : held) where[b] = (int)to.size(); to.push_back(std::move(w)); } w.clear(); run.clear(); held.clear(); };
      for (size_t i = 0; i < n; ++i) { const Run& r = l[(from + i) % n]; if (!on[(from + i) % n]) { if (!run.empty()) put(run.back().s); continue; } if (!run.empty() && !joins((from + i + n - 1) % n, (from + i) % n)) put(run.back().s);
        held.push_back(r.bit);
        if (!run.empty() && run.back().line == r.line) { Run& o = run.back(); if (o.even && r.even && o.piece == r.piece) { if (line[r.line].s.rev) o.u0 = r.u0; else o.u1 = r.u1; continue; } if (!o.even && !r.even) { const Curve& c = line[r.line].c; const bool rev = line[r.line].s.rev, round = c.kind == Curve::Circle || c.kind == Curve::Ellipse; const double T = round ? TWO_PI : 0, e = 1e-9 * std::max(1.0, std::fabs(o.b)); if (!rev) { const double m = round ? T * std::round((o.b - r.a) / T) : 0; if (std::fabs(o.b - r.a - m) <= e) { o.b = r.b + m; continue; } } else { const double m = round ? T * std::round((o.a - r.b) / T) : 0; if (std::fabs(o.a - r.b - m) <= e) { o.a = r.a + m; continue; } } } }
        run.push_back(r); }
      if (!run.empty()) put(run.back().s); }
    // what was not told, and which line holds it
    for (const auto* l : {&taken, &joined}) for (const Taken& t : *l) { const Piece& p = piece[t.piece]; Untold u; u.change = t.change; u.from = place(t.piece, t.u0); u.to = place(t.piece, t.u1); u.length = lengthOf(t.piece, t.u0, t.u1); Path w = p.z.size() == 2 ? linePath({wireAt(p.w, t.u0), wireAt(p.w, t.u1)}) : Path{strandOf(line[p.line].c, at(p, t.u0), at(p, t.u1))}; Frame m; m.o = shift; u.w = movedWire(w, m);
      size_t b = begin[t.piece]; while (b + 1 < begin[t.piece + 1] && bit[b].u1 <= t.u0 + 1e-12) ++b; u.line = where[b]; u.hidden = bit[b].s == Both; if (l == &joined) { u.line = -1; R.joined.push_back(std::move(u)); continue; } R.bits += u.length; R.untold.push_back(std::move(u)); } }
};

// The same body, with tolerances no larger than what its edges are really off its faces and one another (twice the most that is measured at 17 places of each edge, and at its ends). What a file or an operation only says of
// itself would else be taken for what is so: faces near by would count as touching a line, and outlines close to an edge as that edge
inline Solid measured(const Solid& S) {
  Solid R = S; const double size = fmeet::boxOfAll(S).size(), least = 1e-7 * size; std::vector<double> off(S.e.size(), 0); std::vector<std::vector<size_t>> of(S.e.size()); for (size_t f = 0; f < S.f.size(); ++f) for (const Ring& g : S.f[f].rings) for (const Half& h : g.h) if (of[(size_t)h.e].empty() || of[(size_t)h.e].back() != f) of[(size_t)h.e].push_back(f);
  par::each(S.e.size(), [&](size_t i) { const Edge& E = S.e[i]; if (E.tol <= least && S.tol <= least) return; for (int k = 0; k <= 16; ++k) { const P3 p = E.c.eval(E.t0 + (E.t1 - E.t0) * k / 16); for (size_t f : of[i]) { const Surf& s = S.f[f].s; const UV q = s.nearest(p); off[i] = std::max(off[i], dist(s.eval(q.u, q.v), p)); } } if (E.v0 >= 0) off[i] = std::max(off[i], dist(E.c.eval(E.t0), S.v[(size_t)E.v0].p)); if (E.v1 >= 0) off[i] = std::max(off[i], dist(E.c.eval(E.t1), S.v[(size_t)E.v1].p)); });
  double most = 0; for (size_t i = 0; i < off.size(); ++i) { most = std::max(most, off[i]); R.e[i].tol = std::min(S.e[i].tol, std::max(least, 2 * off[i])); } R.tol = std::min(S.tol, std::max(least, 2 * most)); return R; }

// the smooth edges: between two faces, with no angle
struct Smooth { Strand s; size_t f, g; };
inline std::vector<Smooth> smooth(const Solid& S) {
  std::vector<std::vector<size_t>> of(S.e.size()); for (size_t f = 0; f < S.f.size(); ++f) for (const Ring& r : S.f[f].rings) for (const Half& h : r.h) of[(size_t)h.e].push_back(f); std::vector<Smooth> l;
  for (size_t e = 0; e < of.size(); ++e) { if (of[e].size() != 2 || of[e][0] == of[e][1]) continue; const Edge& E = S.e[e]; double most = 0; for (double k : {0.1, 0.5, 0.9}) { const P3 p = E.c.eval(E.t0 + k * (E.t1 - E.t0)); P3 n[2]; for (size_t i = 0; i < 2; ++i) { const Face& F = S.f[of[e][i]]; const UV q = F.s.nearest(p); n[i] = F.s.normal(q.u, q.v) * (F.flip ? -1.0 : 1.0); } most = std::max(most, norm(cross(n[0], n[1])) + (dot(n[0], n[1]) < 0 ? 1 : 0)); } if (most <= 1e-3) l.push_back({strandOf(E), of[e][0], of[e][1]}); } return l; }

// The same body for fb_silhouette.hpp, which leaves out an outline that runs within four times what an edge of its face is loose of one: no more than what lies within Rough may go that way, for that is all that is taken for one line here
inline Solid closer(const Solid& S) { Solid R = S; const double most = 0.25 * Rough * fmeet::boxOfAll(S).size(); for (Edge& e : R.e) e.tol = std::min(e.tol, most); R.tol = std::min(R.tol, most); return R; }

}  // namespace fhid

namespace fhid {
inline Drawing drawn(const std::vector<const Solid*>& S, const Frame& f, const std::vector<std::vector<Path>>& lines, const std::vector<std::vector<Smooth>>& soft, double tol) {
  Scene A(S, f, tol); size_t n = 0, from = 0; for (size_t i = 0; i < S.size(); ++i) { for (const Path& p : lines[i]) { ++n; for (const Strand& x : p) A.add(x, n, i + 1); } for (const Smooth& p : soft[i]) A.beyond(p.s, from + p.f, from + p.g); from += S[i]->f.size(); }
  if (A.piece.size() > 60000) throw FastError("budget", "too many lines"); Drawing R; R.tol = A.tol; A.meet(); A.judge(); A.proof(); for (const Bit& b : A.bit) R.all += b.len; A.once(); A.settle(); for (size_t i = 0; i < A.bit.size(); ++i) if (A.gone[i]) R.doubled += A.bit[i].len; A.write(R); return R; }
}  // namespace fhid

inline Drawing hiddenLines(const std::vector<const Solid*>& bodies, const P3& d, const P3& up = {0, 0, 0}, const HiddenOptions& opt = {}) {
  const Frame f = drawingFrame(d, up); std::vector<const Solid*> S; for (const Solid* s : bodies) if (s && !s->f.empty()) S.push_back(s); if (S.empty()) throw FastError("input", "a body is needed"); SilhouetteOptions o; o.creases = true; o.most = opt.most;
  for (const Solid* s : S) { double t = s->tol; for (const Edge& e : s->e) t = std::max(t, e.tol); if (t > fhid::Rough * fmeet::boxOfAll(*s).size()) throw FastError("loose", "the edges of a body are too far off its faces to tell what is seen"); }
  std::vector<Solid> own; own.reserve(S.size()); for (const Solid*& s : S) { own.push_back(fhid::measured(*s)); s = &own.back(); }
  std::vector<std::vector<Path>> lines; std::vector<std::vector<fhid::Smooth>> soft; for (const Solid* s : S) { lines.emplace_back(); soft.emplace_back(); for (const Path& p : silhouette(fhid::closer(*s), View(f.z), o)) lines.back().push_back(plainWire(p)); for (const fhid::Smooth& p : fhid::smooth(*s)) { const Path w = plainWire({p.s}); if (opt.tangent) lines.back().push_back(w); else for (const Strand& x : w) soft.back().push_back({x, p.f, p.g}); } }
  // the edges of a file may be off their places by more than the tolerance: where it cannot be told what is seen, or much is taken from beside, lines a little farther apart are taken for one, but no farther than the edges are loose
  // (six times that: else what is thin would be lost, and nothing told of it), and the best of these answers is given
  Box b; double loose = 0; for (const Solid* s : S) { const Box c = fmeet::boxOfAll(*s); b.add(c.lo); b.add(c.hi); for (const Edge& e : s->e) loose = std::max(loose, e.tol); } const double size = b.size(), most = std::min(6 * loose, fhid::Rough * size); double tol = opt.tol; Drawing R; bool have = false; std::string why;
  for (int go = 0; go < 4 && !(have && R.bits <= 1e-3 * size); ++go) { try { Drawing D = fhid::drawn(S, f, lines, soft, tol); if (D.bits > 1e-2 * size) throw FastError("unsure", "of too many short bits of lines it cannot be told whether they are seen"); if (!have || D.bits < 0.5 * R.bits) R = std::move(D); have = true; } catch (const FastError& e) { if (e.kind != "unsure") throw; if (why.empty()) why = e.what(); }
    const double next = std::min(std::max(tol, 1e-6 * size) * 5, most); if (!(next > 1.5 * std::max(tol, 1e-6 * size))) break; tol = next; }
  if (!have) throw FastError("unsure", why); if (!opt.hidden) { R.hidden.clear(); for (Untold& u : R.untold) if (u.hidden) u.line = -1; } return R; }
inline Drawing hiddenLines(const Solid& S, const P3& d, const P3& up = {0, 0, 0}, const HiddenOptions& opt = {}) { return hiddenLines(std::vector<const Solid*>{&S}, d, up, opt); }

inline std::array<Drawing, 3> threeViews(const std::vector<const Solid*>& S, const HiddenOptions& opt = {}) {
  std::array<Drawing, 3> r{hiddenLines(S, {0, -1, 0}, {0, 0, 1}, opt), hiddenLines(S, {0, 0, 1}, {0, 1, 0}, opt), hiddenLines(S, {1, 0, 0}, {0, 0, 1}, opt)}; std::array<Box, 3> b; Box all; for (size_t i = 0; i < 3; ++i) { for (const auto* l : {&r[i].seen, &r[i].hidden}) for (const Path& p : *l) for (const Strand& x : p) { const Box q = curveBox(x.c, x.t0, x.t1); b[i].add(q.lo); b[i].add(q.hi); } if (!(b[i].lo.x <= b[i].hi.x)) b[i].add(P3{}); all.add(P3{}); all.add(b[i].hi - b[i].lo); }
  const double g = opt.gap > 0 ? opt.gap : 0.2 * std::max(all.hi.x, all.hi.y); auto move = [&](Drawing& D, const P3& v) { Frame m; m.o = v; for (auto* l : {&D.seen, &D.hidden}) for (Path& p : *l) p = movedWire(p, m); for (Untold& u : D.untold) u.w = movedWire(u.w, m); };
  move(r[1], {0, opt.first ? b[0].lo.y - g - b[1].hi.y : b[0].hi.y + g - b[1].lo.y, 0}); move(r[2], {opt.first ? b[0].lo.x - g - b[2].hi.x : b[0].hi.x + g - b[2].lo.x, 0, 0}); return r; }

}  // namespace fb
