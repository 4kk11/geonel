// fast/fb_wire.hpp — curves as things of their own: a Path (fb_sweep.hpp) is made, measured, joined, moved, and taken from a solid
// (Rhino: Line, Polyline, Arc, Circle, Ellipse, Polygon, InterpCrv, Helix, Spiral, Join, Explode, CloseCrv, FilletCorners, DupEdge, DupBorder).
//
//   linePath, splinePath, circlePath, outlinePath    fb_sweep.hpp: corners; control points; a circle; lines and arcs in a plane
//   arcPath, ellipsePath, polygonPath     in the plane x, y of a frame
//   interpPath(points, closed)            the cubic curve through the points: two derivatives go on at each of them, a free end leaves along the parabola through its three points;
//                                         its parameter runs as the straight ways between the points (chord lengths; `power` of them: 0.5 their roots, 0 evenly)
//   helixPath(frame, r0, r1, h, turns)    round z from the radius r0 to r1 while it rises by h; h = 0: a flat spiral; turns < 0: the other way round.
//                                         One curve that bends on everywhere (so that a pipe along it is one face), within 2e-6 of its largest radius
//   wireLength, wireClosed, wireBox, movedWire(path, frame, k)
//   joinWires(paths, tol)                 those whose ends meet within tol become one, turned round where needed. Where more than two ends meet
//                                         the first two of them are taken
//   closeWire(path)                       a straight piece from its end to its start, if there is a gap
//   filletCorners(path, r)                an arc for every corner of a path of straight pieces. Refused (radius): it does not fit between two corners
//   edgeWires(S, edges), borderWires(S, face), rimWires(S)    edges of a solid or a sheet, joined: any of them; round a face; those of one face only
// What cannot be done is refused (FastError "input", "radius").
#pragma once
#include "fb_path.hpp"

namespace fb {

// the numbers of a path are numbers, and within all bounds (as those of a file that is read, fb_step_in.hpp): else refused
inline void saneWire(const Path& p) {
  auto ok = [](double x) { return std::fabs(x) < 1e100; }; auto okP = [&](const P3& v) { return ok(v.x) && ok(v.y) && ok(v.z); };
  for (const Strand& s : p) { const Curve& c = s.c; bool good = ok(s.t0) && ok(s.t1) && okP(c.f.o) && okP(c.f.x) && okP(c.f.y) && okP(c.f.z) && ok(c.r) && ok(c.r2); for (const P3& q : c.cp) good = good && okP(q);
    for (double w : c.w) good = good && w > 0 && w < 1e100; for (double t : c.k.t) good = good && ok(t); for (const P3& q : c.pts) good = good && okP(q); if (!good) throw FastError("input", "a curve whose numbers are no numbers, or out of all bounds"); } }

inline Path arcPath(const Frame& f, double r, double from, double to) {
  if (!(r > 0) || !(to > from) || to - from > TWO_PI * (1 + 1e-12)) throw FastError("input", "an arc needs a radius and an angle up to once round");
  return {strandOf(circleCurve(f, r), from, std::min(to, from + TWO_PI))}; }
inline Path ellipsePath(const Frame& f, double a, double b) {
  if (!(a > 0) || !(b > 0)) throw FastError("input", "an ellipse needs two radii"); if (a == b) return circlePath(f, a);
  Curve c; c.kind = Curve::Ellipse; c.f = f; c.r = a; c.r2 = b; return {strandOf(c, 0, TWO_PI)}; }
inline Path polygonPath(const Frame& f, int n, double r) {
  if (n < 3 || !(r > 0)) throw FastError("input", "a polygon needs three sides and a radius"); if (n > 100000) throw FastError("budget", "too many sides");
  std::vector<P3> p; for (int i = 0; i < n; ++i) p.push_back(f.at(r * std::cos(TWO_PI * i / n), r * std::sin(TWO_PI * i / n), 0)); return linePath(p, true); }

// d0, d1: the slopes at free ends, where they are known (else as Rhino has them: the way the parabola through the three points there sets out, by chord lengths, of the length 1)
inline Path interpPath(std::vector<P3> p, bool closed = false, const P3* d0 = nullptr, const P3* d1 = nullptr, double power = 1) {
  if (closed && p.size() > 1 && dist(p[0], p.back()) == 0) p.pop_back();
  const size_t n = p.size(); if (n < (closed ? 3u : 2u)) throw FastError("input", "a curve through too few points"); if (n == 2 && !d0 && !d1) return linePath(p); if (closed) p.push_back(p[0]);
  const size_t m = p.size() - 1; std::vector<double> h(m), t(m + 1, 0); for (size_t i = 0; i < m; ++i) { h[i] = dist(p[i], p[i + 1]); t[i + 1] = t[i] + h[i]; } for (double x : h) if (!(x > 1e-9 * t[m])) throw FastError("input", "a curve through the same point twice in a row"); const std::vector<double> way = h; if (power != 1) for (size_t i = 0; i < m; ++i) { h[i] = std::pow(h[i], power); t[i + 1] = t[i] + h[i]; }
  P3 e0, e1; if (!closed) { auto out = [&](const P3& a, const P3& b, double ha, double hb) { const P3 u = a * (1 / ha), v = b * (1 / hb); return unit(u + (u - v) * (ha / (ha + hb))); }; if (n == 2) e0 = e1 = unit(p[1] - p[0]); else { e0 = out(p[1] - p[0], p[2] - p[1], way[0], way[1]); e1 = out(p[m] - p[m - 1], p[m - 1] - p[m - 2], way[m - 1], way[m - 2]); } if (power != 1) { e0 = e0 * (way[0] / h[0]); e1 = e1 * (way[m - 1] / h[m - 1]); } if (!d0) d0 = &e0; if (!d1) d1 = &e1; }
  // the slopes at the points: a second derivative that goes on. Each weighs twice what the two beside it do together, so that going round settles
  std::vector<P3> s(m + 1), d(m); for (size_t i = 0; i < m; ++i) d[i] = (p[i + 1] - p[i]) * (1 / h[i]); for (size_t i = 0; i <= m; ++i) s[i] = d[std::min(i, m - 1)];
  for (int it = 0; it < 200; ++it) { double off = 0;
    for (size_t i = 0; i <= m; ++i) { P3 x; if (!closed && i == 0) x = *d0; else if (!closed && i == m) x = *d1; else if (i == m) x = s[0]; else { const size_t a = i ? i - 1 : m - 1; const P3 before = i ? s[i - 1] : s[m - 1]; x = ((d[a] * h[i] + d[i] * h[a]) * 3 - before * h[i] - s[i + 1] * h[a]) * (1 / (2 * (h[a] + h[i]))); }
      off = std::max(off, norm(x - s[i])); s[i] = x; }
    if (off < 1e-15) break; }
  // the points that pull it: the polar form of the cubic pieces at three knots in a row
  Curve c; c.kind = Curve::BSpline; c.k.deg = 3; c.k.t.assign(3, t[0]); c.k.t.insert(c.k.t.end(), t.begin(), t.end()); c.k.t.insert(c.k.t.end(), 3, t[m]);
  for (size_t j = 0; j < m + 3; ++j) { const double u = c.k.t[j + 1], v = c.k.t[j + 2], w = c.k.t[j + 3]; size_t i = 0; while (i + 1 < m && t[i + 1] <= v) ++i;
    const double q = h[i], a = u - t[i], b = v - t[i], e = w - t[i]; const P3 A = (d[i] * 3 - s[i] * 2 - s[i + 1]) * (1 / q), B = (s[i] + s[i + 1] - d[i] * 2) * (1 / (q * q)); c.cp.push_back(p[i] + s[i] * ((a + b + e) / 3) + A * ((a * b + b * e + e * a) / 3) + B * (a * b * e)); }
  if (closed) c.cp.back() = c.cp[0]; return {strandOf(c, c.k.lo(), c.k.hi())}; }

inline Path helixPath(const Frame& f, double r0, double r1, double h, double turns) {
  const double big = std::max(r0, r1), n = std::fabs(turns); if (!(r0 >= 0 && r1 >= 0 && big > 0) || !(n > 1e-6) || !(n <= 400) || !std::isfinite(h)) throw FastError("input", "a helix needs a radius and up to 400 turns");
  const double way = TWO_PI * turns, e = r1 - r0; const int k = std::max(4, (int)std::ceil(72 * n)); auto at = [&](double t) { const double r = r0 + e * t; return f.at(r * std::cos(way * t), r * std::sin(way * t), h * t); };
  auto slope = [&](double t, double from) { const double r = r0 + e * t, c = std::cos(way * t), s = std::sin(way * t); const P3 v = f.x * (e * c - r * way * s) + f.y * (e * s + r * way * c) + f.z * h; return v * (1.0 / (k * dist(at(from), at(from + 1.0 / k)))); };  // by the length of the chord beside it
  std::vector<P3> p; for (int i = 0; i <= k; ++i) p.push_back(at((double)i / k)); const P3 a = slope(0, 0), b = slope(1, 1 - 1.0 / k); return interpPath(p, false, &a, &b); }

inline double wireLength(const Path& p) {
  static const double X[8] = {-0.9602898564975363, -0.7966664774136267, -0.5255324099163290, -0.1834346424956498, 0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363}, W[8] = {0.1012285362903763, 0.2223810344533745, 0.3137066458778873, 0.3626837833783620, 0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763};
  double l = 0; for (const Strand& s : p) {
    if (s.c.kind == Curve::Line) { l += s.t1 - s.t0; continue; } if (s.c.kind == Curve::Circle) { l += s.c.r * (s.t1 - s.t0); continue; }
    if (s.c.kind == Curve::Chain) { Samples q; sampleCurve(s.c, s.t0, s.t1, 1e-7 * std::max(dist(s.c.eval(s.t0), s.c.eval(0.5 * (s.t0 + s.t1))), 1e-300), q); for (size_t i = 1; i < q.p.size(); ++i) l += dist(q.p[i], q.p[i - 1]); continue; }
    // halved until the halves say the same: where the curve all but stops, its speed has a corner. (eps: what rounding makes of it, or halving would never end.
    // A speed that is no number never settles: refused. So is a curve that would be halved more than `left` times: some 100 times what any curve of the tests takes)
    struct Sum { const Curve& c; double eps; mutable long long left; double of(double a, double b) const { double v = 0; for (int g = 0; g < 8; ++g) v += W[g] * norm(fsweep::jet(c, 0.5 * (a + b) + 0.5 * (b - a) * X[g]).d); if (!std::isfinite(v)) throw FastError("input", "a curve whose points are no numbers, or too large"); return 0.5 * (b - a) * v; }
      double go(double a, double b, double v, int deep) const { const double m = 0.5 * (a + b), x = of(a, m), y = of(m, b); if (deep > 40 || std::fabs(x + y - v) <= std::max(1e-13 * v, eps)) return x + y; if (--left < 0) throw FastError("budget", "the length of the curve does not settle"); return go(a, m, x, deep + 1) + go(m, b, y, deep + 1); } };
    std::vector<double> b{s.t0}; if (s.c.kind == Curve::BSpline) for (double k : s.c.k.t) if (k > b.back() && k < s.t1) b.push_back(k); if (s.c.kind == Curve::Ellipse) for (int i = 1; i < 8; ++i) b.push_back(s.t0 + (s.t1 - s.t0) * i / 8); b.push_back(s.t1); Sum q{s.c, 0, 10000 + 1000 * (long long)b.size()}; { double all = 0, far = norm(s.c.eval(s.t0)); for (size_t i = 0; i + 1 < b.size(); ++i) all += q.of(b[i], b[i + 1]); q.eps = 1e-15 * (all + far); } for (size_t i = 0; i + 1 < b.size(); ++i) l += q.go(b[i], b[i + 1], q.of(b[i], b[i + 1]), 0); }
  return l; }
inline Box wireBox(const Path& p) { Box b; for (const Strand& s : p) { const int n = s.c.kind == Curve::Line ? 1 : 64; for (int i = 0; i <= n; ++i) b.add(s.c.eval(s.t0 + (s.t1 - s.t0) * i / n)); } return b; }
inline bool wireClosed(const Path& p) { return !p.empty() && dist(fsweep::first(p[0]), fsweep::last(p.back())) <= 1e-9 * wireBox(p).size(); }

inline Path movedWire(const Path& p, const Frame& m, double k = 1) { Solid S; for (const Strand& s : p) { Edge e; e.c = s.c; e.t0 = s.t0; e.t1 = s.t1; S.e.push_back(e); } S = moved(S, m, k); Path r; for (size_t i = 0; i < p.size(); ++i) r.push_back(strandOf(S.e[i], p[i].rev)); return r; }

inline std::vector<Path> joinWires(const std::vector<Path>& in, double tol) {
  std::vector<Path> out; std::vector<char> used(in.size(), 0); auto closed = [&](const Path& p) { return dist(fsweep::first(p[0]), fsweep::last(p.back())) <= tol && (p.size() > 1 || wireBox(p).size() > 4 * tol); };
  for (size_t i = 0; i < in.size(); ++i) { if (used[i] || in[i].empty()) continue; used[i] = 1; Path p = in[i];
    for (bool more = true; more && !closed(p);) { more = false;
      for (size_t j = 0; j < in.size() && !more; ++j) { if (used[j] || in[j].empty() || closed(in[j])) continue; const P3 a = fsweep::first(p[0]), b = fsweep::last(p.back()), c = fsweep::first(in[j][0]), d = fsweep::last(in[j].back()); Path q = in[j]; bool before = false;
        if (dist(b, c) <= tol) {} else if (dist(b, d) <= tol) q = fsweep::backwards(q); else if (dist(a, d) <= tol) before = true; else if (dist(a, c) <= tol) { q = fsweep::backwards(q); before = true; } else continue;
        used[j] = 1; more = true; if (before) { q.insert(q.end(), p.begin(), p.end()); p = q; } else p.insert(p.end(), q.begin(), q.end()); } }
    out.push_back(p); }
  return out; }

inline Path closeWire(Path p) {
  if (p.empty()) throw FastError("input", "no curve is given"); if (wireClosed(p)) return p; if (p.size() == 1 && p[0].c.kind == Curve::Line) throw FastError("input", "a straight line cannot be closed");
  const P3 a = fsweep::last(p.back()), b = fsweep::first(p[0]); p.push_back(linePath({a, b})[0]); return p; }

inline Path filletCorners(const Path& p, double r) {
  if (!(r > 0)) throw FastError("input", "a rounding needs a radius"); if (p.empty()) throw FastError("input", "no curve is given"); std::vector<P3> c; for (const Strand& s : p) { if (s.c.kind != Curve::Line) throw FastError("input", "only a path of straight pieces has corners to round"); c.push_back(fsweep::first(s)); }
  const bool closed = wireClosed(p); if (!closed) c.push_back(fsweep::last(p.back())); const size_t n = c.size(), m = closed ? n : n - 1; std::vector<double> cut(n, 0), th(n, 0); auto way = [&](size_t i) { return unit(c[(i + 1) % n] - c[i]); }; bool any = false;
  for (size_t i = closed ? 0 : 1; i < (closed ? n : n - 1); ++i) { th[i] = fsweep::angle(way((i + n - 1) % n), way(i)); if (th[i] < 1e-9) { th[i] = 0; continue; } if (th[i] > PI - 1e-6) throw FastError("radius", "the path turns straight back"); cut[i] = r * std::tan(0.5 * th[i]); any = true; }
  if (!any) throw FastError("input", "the path has no corner");
  Path out; for (size_t i = 0; i < m; ++i) { const size_t j = (i + 1) % n; const P3 v = way(i); const double l = dist(c[i], c[j]), left = l - cut[i] - cut[j]; if (left < -1e-9 * l) throw FastError("radius", "the radius does not fit between two corners"); if (left > 1e-9 * l) out.push_back(linePath({c[i] + v * cut[i], c[j] - v * cut[j]})[0]);
    if (th[j] > 0) { const P3 w = way(j), q = unit(w - v * dot(w, v)); Frame f; f.o = c[j] - v * cut[j] + q * r; f.x = q * -1; f.y = v; f.z = cross(f.x, f.y); out.push_back(strandOf(circleCurve(f, r), 0, th[j])); } }
  return out; }

inline std::vector<Path> edgeWires(const Solid& S, const std::vector<int>& edges) { std::vector<Path> p; for (int e : edges) { if (e < 0 || e >= (int)S.e.size()) throw FastError("input", "no such edge"); p.push_back({strandOf(S.e[(size_t)e])}); } if (p.empty()) throw FastError("input", "no edge is chosen"); return joinWires(p, std::max(4 * S.tol, 1e-7 * boxOf(S).size())); }
inline std::vector<Path> borderWires(const Solid& S, int face) {  // (a seam is no border)
  if (face < 0 || face >= (int)S.f.size()) throw FastError("input", "no such face"); std::map<int, int> u; for (const Ring& r : S.f[(size_t)face].rings) for (const Half& h : r.h) ++u[h.e];
  std::vector<int> e; for (const auto& k : u) if (k.second == 1) e.push_back(k.first); if (e.empty()) throw FastError("input", "this face has no border"); return edgeWires(S, e); }
inline std::vector<Path> rimWires(const Solid& S) { std::vector<int> u(S.e.size(), 0), e; for (const Face& f : S.f) for (const Ring& r : f.rings) for (const Half& h : r.h) ++u[(size_t)h.e]; for (size_t i = 0; i < u.size(); ++i) if (u[i] == 1) e.push_back((int)i); if (e.empty()) throw FastError("input", "there is no open edge"); return edgeWires(S, e); }

}  // namespace fb
