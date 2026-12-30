// fast/fb_wire_draw.hpp — curves drawn from points that are there, and drawn on (Rhino: CurveThroughPt, CurveThroughPolyline, LineThroughPt, ContinueCurve,
// ContinueInterpCrv, Sketch).
//
//   fitLine(points)                          the straight line nearest to them (the squares of the distances), as long as they reach along it
//   continuePulled(path, last, points, shut) the points go on as control points from an end: the curve keeps its degree, its start and its knots; the last few spans move, as
//                                            their end is let go. shut: closed smoothly, all round
//   continueThrough(path, last, points, shut)  the curve goes on through the points. One that was made through points is made anew through all of them, else what
//                                            was there stays and the new piece leaves it in its direction
//   sketchPath(points, tol, shut)            a line drawn by hand: one smooth curve within tol of its points, with as few points of its own as go
#pragma once
#include "fb_nurbs.hpp"
#include "fb_wire_cross.hpp"

namespace fb {

inline Path fitLine(const std::vector<P3>& p) {
  if (p.size() < 2) throw FastError("input", "two points are needed"); P3 c; for (const P3& x : p) c = c + x * (1.0 / (double)p.size()); double far = 0; for (const P3& x : p) far = std::max(far, dist(x, c)); if (!(far > 0)) throw FastError("input", "the points are one point");
  // the way they spread most: the matrix of their spread, squared again and again, turns any direction into it
  double M[3][3] = {}; for (const P3& x : p) { const P3 d = (x - c) * (1 / far); const double v[3] = {d.x, d.y, d.z}; for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) M[i][j] += v[i] * v[j]; } for (int it = 0; it < 60; ++it) { double N[3][3] = {}, top = 0; for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) { for (int k = 0; k < 3; ++k) N[i][j] += M[i][k] * M[k][j]; top = std::max(top, std::fabs(N[i][j])); } for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) M[i][j] = N[i][j] / top; }
  P3 u; for (int j = 0; j < 3; ++j) { const P3 x{M[0][j], M[1][j], M[2][j]}; if (norm(x) > norm(u)) u = x; } u = unit(u); if (dot(p.back() - p[0], u) < 0) u = u * -1; double lo = 1e300, hi = -1e300; for (const P3& x : p) { lo = std::min(lo, dot(x - c, u)); hi = std::max(hi, dot(x - c, u)); } return linePath({c + u * lo, c + u * hi}); }

namespace fdraw {
inline std::vector<P3> clean(const P3* from, const std::vector<P3>& p) { std::vector<P3> r; Box b; for (const P3& x : p) b.add(x); if (from) b.add(*from); const double e = 1e-9 * b.size(); if (from) r.push_back(*from); for (const P3& x : p) { if (!std::isfinite(x.x + x.y + x.z)) throw FastError("input", "a point that is no number"); if (r.empty() || dist(r.back(), x) > e) r.push_back(x); } if (r.size() < 2) throw FastError("input", "a point is needed"); return r; }
inline Curve last(const Path& p) { const Strand& s = p.back(); if (s.c.kind == Curve::BSpline) { Curve c = nurbs::part(s.c, s.t0, s.t1); return s.rev ? nurbs::reversed(c) : c; } const fin::Spline q = fsweep::splineOf(s); Curve c; c.kind = Curve::BSpline; c.k = q.k; c.cp = q.cp; c.w = q.w; return c; }
inline Path at(const Path& path, bool end) { if (path.empty() || wireClosed(path)) throw FastError("input", "an open curve is expected"); const Path p = plainWire(path); return end ? p : fsweep::backwards(p); }
}  // namespace fdraw

inline Path continuePulled(const Path& path, bool last, const std::vector<P3>& points, bool shut = false) {
  Path p = fdraw::at(path, last); Curve c = fdraw::last(p); const P3 end = c.cp.back(); std::vector<P3> q = fdraw::clean(&end, points); q.erase(q.begin()); const bool straight = c.k.deg == 1; if (shut) { if (p.size() > 1) throw FastError("input", "a curve of one piece is expected"); std::vector<P3> l = c.cp; l.insert(l.end(), q.begin(), q.end()); if (!c.w.empty()) c.w.insert(c.w.end(), q.size(), c.w.back()); if (l.size() < 3) throw FastError("input", "a closed curve needs three points"); const Path r = splinePath(l, straight ? 3 : c.k.deg, true, c.w); return last ? r : fsweep::backwards(r); }
  // a line grows into a curve of the degree 3, as one that is drawn from its first point
  if (straight && c.cp.size() == 2) { std::vector<P3> l = c.cp; l.insert(l.end(), q.begin(), q.end()); p.pop_back(); const Path r = splinePath(l); p.insert(p.end(), r.begin(), r.end()); return last ? p : fsweep::backwards(p); }
  const size_t d = (size_t)c.k.deg, n = c.cp.size(); const double T = c.k.hi(), before = c.k.t[n - 1], h = T - before; std::vector<double> t(c.k.t.begin(), c.k.t.begin() + (long long)n + 1); for (size_t i = 1; i <= q.size(); ++i) t.push_back(T + h * (double)i); c.cp.insert(c.cp.end(), q.begin(), q.end()); if (!c.w.empty()) c.w.insert(c.w.end(), q.size(), c.w.back());
  t.resize(n + q.size()); const double e = t.empty() ? 1 : t.back() + h; t.insert(t.end(), d + 1, e); c.k.t = t; if (c.k.count() != (int)c.cp.size()) throw FastError("check", "the knots do not fit the points"); p.back() = strandOf(c, c.k.lo(), c.k.hi()); return last ? p : fsweep::backwards(p); }

inline Path continueThrough(const Path& path, bool last, const std::vector<P3>& points, bool shut = false) {
  Path p = fdraw::at(path, last); const P3 end = fsweep::last(p.back()); std::vector<P3> q = fdraw::clean(&end, points); const Strand s = p.back();
  // made through points: a cubic without weights, its knots single, each as far from the one before as the points lie apart
  if (p.size() == 1 && ((s.c.kind == Curve::BSpline && s.c.k.deg == 3 && s.c.w.empty()) || s.c.kind == Curve::Line)) { const Curve c = fdraw::last(p); std::vector<P3> l; bool through = true; double k0 = -1e300; std::vector<double> h; if (c.k.deg == 1) l = c.cp; else for (double t : c.k.t) if (t > k0) { l.push_back(c.eval(t)); if (l.size() > 1) h.push_back(t - k0); k0 = t; } if (c.k.deg == 3) { through = c.k.t.size() == l.size() + 6; const double r = h.empty() ? 1 : h[0] / dist(l[0], l[1]); for (size_t i = 0; i < h.size(); ++i) through = through && std::fabs(h[i] - r * dist(l[i], l[i + 1])) <= 1e-6 * h[i]; }
    if (through) { const size_t old = l.size(); l.insert(l.end(), q.begin() + 1, q.end()); if (shut) { const Path r = interpPath(l, true); return last ? r : fsweep::backwards(r); } P3 d; bool bent = c.k.deg == 3; if (bent) { const fsweep::Jet j = fsweep::jet(c, c.k.lo()); d = j.d * (h[0] / dist(l[0], l[1])); if (old == 2) bent = false; } const Path r = interpPath(l, false, bent ? &d : nullptr); return last ? r : fsweep::backwards(r); } }
  if (shut) q.push_back(fsweep::first(p[0])); const P3 a = unit(fsweep::way(s, true)), b = unit(fsweep::way(p[0], false)); if (q.size() == 2 && !shut && fsweep::angle(q[1] - q[0], a) < 1e-9) { p.push_back(linePath(q)[0]); } else { const Path r = interpPath(q, false, &a, shut ? &b : nullptr); p.insert(p.end(), r.begin(), r.end()); } return last ? p : fsweep::backwards(p); }

namespace fdraw {
inline Path drawn(const std::vector<P3>& points, double tol, bool shut) {
  std::vector<P3> q = fdraw::clean(nullptr, points); if (!(tol > 0)) throw FastError("input", "a tolerance is missing"); if (shut && q.size() > 3 && dist(q[0], q.back()) <= 2 * tol) q.pop_back(); if (shut && q.size() < 3) throw FastError("input", "a closed curve needs three points");
  // steps smaller than the tolerance are the trembling of the hand, or of the screen
  std::vector<P3> l{q[0]}; for (size_t i = 1; i < q.size(); ++i) if (dist(q[i], l.back()) >= tol || i + 1 == q.size()) l.push_back(q[i]); if (l.size() > 2 && dist(l.back(), l[l.size() - 2]) < 0.5 * tol) l.erase(l.end() - 2); if (l.size() == 2) return linePath(l); { const P3 u = unit(l.back() - l[0]); bool line = !shut; for (const P3& x : l) line = line && norm(cross(x - l[0], u)) <= 0.5 * tol && dot(x - l[0], u) >= -tol; if (line) return linePath({l[0], l.back()}); }
  // a middle of each three of them, twice; then through all, and knots away while it stays near
  for (int it = 0; it < 2; ++it) { std::vector<P3> m = l; for (size_t i = shut ? 0 : 1; i + (shut ? 0 : 1) < l.size(); ++i) { const P3 v = (l[(i + l.size() - 1) % l.size()] + l[i] * 2 + l[(i + 1) % l.size()]) * 0.25; if (dist(v, l[i]) <= 0.5 * tol) m[i] = v; } l = m; }
  // a closed one: through so many of its places, evenly along it, that it stays near (taking knots away would leave a corner where it closes)
  if (shut) { const Path all = linePath(l, true); std::vector<double> s{0}; for (const Strand& x : all) s.push_back(s.back() + x.t1 - x.t0); for (int m = 5; m < (int)l.size(); m += 1 + m / 4) { std::vector<P3> k; size_t i = 0; for (int j = 0; j < m; ++j) { const double at = s.back() * j / m; while (i + 2 < s.size() && s[i + 1] <= at) ++i; k.push_back(all[i].c.eval(at - s[i])); } const Path r = interpPath(k, true); bool near = true; for (const P3& x : l) { double d; wireFoot(r, x, &d); if (d > 0.5 * tol) { near = false; break; } } if (near) return r; } return interpPath(l, true); }
  const Path r = interpPath(l, shut); const Curve c = nurbs::fewer(r[0].c, 0.5 * tol); return {strandOf(c, c.k.lo(), c.k.hi())}; }
}  // namespace fdraw
// (looked at before it is given out: smoothing and leaving out may add up to more than was asked)
inline Path sketchPath(const std::vector<P3>& points, double tol, bool shut = false) { for (double k : {1.0, 0.6, 0.3, 0.1}) { const Path r = fdraw::drawn(points, k * tol, shut); bool near = true; for (const P3& x : points) { double d; wireFoot(r, x, &d); if (d > tol) { near = false; break; } } if (near) return r; } return interpPath(fdraw::clean(nullptr, points), shut); }

}  // namespace fb
