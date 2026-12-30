// fast/fb_between.hpp — curves out of curves (Rhino: TweenCurves, CSec, Crv2View).
//
//   vector<Path>  tweenWires(a, b, n, how)        n curves between two: each point on the straight way from the one to the other. how: 0 the curves are laid along one another
//                                                 as the sections of a loft (corner to corner, no twist); 1 they are not turned nor begun elsewhere
//   vector<Path>  crossSections(profiles, o, n, closed)   where the profiles, in their order, go through the plane through o square to n: a curve through those places.
//                                                 A profile that goes through it several times: as many curves, if all of them do so as often
//   vector<Path>  fromTwoViews(a, b)              the curve that looks like a seen square to the plane of a, and like b square to that of b: where the walls over the two meet
// Refused (FastError): input; sections: one open and one closed, two in one place; miss: a profile that does not reach the plane; flat: a view that lies in no plane
#pragma once
#include "fb_pull.hpp"
#include "fb_skin.hpp"

namespace fb {

inline std::vector<Path> tweenWires(const Path& a, const Path& b, int n, int how = 0) {
  using namespace fskin; if (n < 1 || n > 1000) throw FastError("input", "from 1 to 1000 curves between"); LoftOptions o; o.asGiven = how == 1; const Laid L = lay({a, b}, o); LoftReport rep; std::vector<Path> r((size_t)n); for (size_t j = 0; j + 1 < L.cut[0].size(); ++j) { const std::vector<Net> c = column(L, j, 3e-8 * L.size, rep); for (int i = 1; i <= n; ++i) { const double t = (double)i / (n + 1); Net q = c[0]; for (size_t k = 0; k < q.c.size(); ++k) for (size_t x = 0; x < 4; ++x) q.c[k][x] = c[0].c[k][x] * (1 - t) + c[1].c[k][x] * t; const Curve z = nurbs::curveOf(q); double l = 0; for (const P3& p : z.cp) l = std::max(l, dist(p, z.cp[0])); if (!(l > 1e-9 * L.size)) throw FastError("sections", "half way the curve is a point"); const Edge e = fpatch::edgeOf(z, 1e-7 * L.size); r[(size_t)i - 1].push_back(strandOf(e)); } } return r; }

namespace fbetween {
// where a curve goes through a plane, in its order
inline std::vector<P3> through(const Path& p, const P3& o, const P3& n) {
  double size = wireBox(p).size(); std::vector<P3> r; auto put = [&](const P3& q) { for (const P3& x : r) if (dist(x, q) <= 1e-7 * size) return; r.push_back(q); }; for (const Strand& s : p) { std::vector<double> t; curveBreaks(s.c, s.t0, s.t1, t); std::vector<double> g; for (size_t i = 0; i + 1 < t.size(); ++i) for (int k = 0; k < 8; ++k) g.push_back(t[i] + (t[i + 1] - t[i]) * k / 8); g.push_back(s.t1); if (g.size() < 2) g = {s.t0, s.t1}; if (s.rev) std::reverse(g.begin(), g.end()); auto f = [&](double x) { return dot(s.c.eval(x) - o, n); };
    double a = g[0], fa = f(a); if (std::fabs(fa) <= 1e-10 * size) put(s.c.eval(a)); for (size_t i = 1; i < g.size(); ++i) { const double b = g[i], fb_ = f(b); if (std::fabs(fb_) <= 1e-10 * size) put(s.c.eval(b)); else if (std::fabs(fa) > 1e-10 * size && (fa > 0) != (fb_ > 0)) { double lo = a, hi = b; for (int k = 0; k < 60; ++k) { const double m = 0.5 * (lo + hi); ((f(m) > 0) == (fa > 0) ? lo : hi) = m; } put(s.c.eval(0.5 * (lo + hi))); } a = b; fa = fb_; } }
  return r; }
}  // namespace fbetween

inline std::vector<Path> crossSections(const std::vector<Path>& profiles, const P3& o, const P3& normal, bool closed = false) {
  if (!(norm(normal) > 0)) throw FastError("input", "a direction is missing"); if (profiles.size() < 2 || (closed && profiles.size() < 3)) throw FastError("input", "two profiles at least, three for a closed curve"); const P3 n = unit(normal); std::vector<std::vector<P3>> at; size_t least = 1000, most = 0; for (const Path& p : profiles) { if (p.empty()) throw FastError("input", "no curve is given"); at.push_back(fbetween::through(p, o, n)); least = std::min(least, at.back().size()); most = std::max(most, at.back().size()); } if (!least) throw FastError("miss", "a profile that does not reach the plane");
  // several times each: nearest to the one before
  std::vector<Path> r; const size_t k = least == most ? least : 1; for (size_t i = 0; i < k; ++i) { std::vector<P3> l{at[0][i]}; for (size_t j = 1; j < at.size(); ++j) { size_t b = 0; double d = 1e300; for (size_t x = 0; x < at[j].size(); ++x) { const double q = dist(at[j][x], l.back()); if (q < d) { d = q; b = x; } } l.push_back(at[j][b]); at[j].erase(at[j].begin() + (long long)b); } r.push_back(interpPath(l, closed)); } return r; }

inline std::vector<Path> fromTwoViews(const Path& a, const Path& b) {
  P3 n[2]; Box all; for (int k = 0; k < 2; ++k) { const Path& p = k ? b : a; if (p.empty()) throw FastError("input", "no curve is given"); const Box x = wireBox(p); all.add(x.lo); all.add(x.hi); } const double size = all.size(); bool line[2] = {false, false}; for (int k = 0; k < 2; ++k) { double t = 0; const fsweep::Clean c = fsweep::clean(k ? b : a, "a view", false, t); const fsweep::Plane q = fsweep::planeOf(c); if (q.is) { n[k] = q.n; continue; } bool straight = true; const P3 d = fsweep::last(c.p.back()) - fsweep::first(c.p[0]); for (const Strand& s : c.p) for (int i = 0; i <= 8; ++i) straight = straight && norm(cross(s.c.eval(s.t0 + (s.t1 - s.t0) * i / 8) - fsweep::first(c.p[0]), unit(d))) <= 1e-7 * size; if (!straight) throw FastError("flat", "a view that lies in no plane"); line[k] = true; n[k] = unit(d); }
  // a straight line lies in many planes: that which is seen square to the other
  if (line[0] && line[1]) throw FastError("flat", "two straight lines have no plane of their own"); for (int k = 0; k < 2; ++k) if (line[k]) { const P3 z = cross(n[k], n[1 - k]); if (!(norm(z) > 1e-6)) throw FastError("flat", "a straight line along the other view"); n[k] = unit(z); } if (norm(cross(n[0], n[1])) < 1e-6) throw FastError("flat", "both lie in one plane");
  const P3 p = fsweep::first(b[0]); double lo = 1e300, hi = -1e300; for (const Strand& s : a) for (int i = 0; i <= 64; ++i) { const double h = dot(s.c.eval(s.t0 + (s.t1 - s.t0) * i / 64) - p, n[1]); lo = std::min(lo, h); hi = std::max(hi, h); } const double more = 0.05 * size; Frame down; down.o = n[1] * (lo - more); const Solid wall = fastSweep1(linePath({p + n[1] * (lo - more), p + n[1] * (hi + more)}), movedWire(b, down), {}, nullptr, 0); std::vector<Path> r; for (const OnWire& w : projectWire(a, wall, n[0])) r.push_back(w.w); if (r.empty()) throw FastError("miss", "nothing looks like both of them"); return r; }

}  // namespace fb
