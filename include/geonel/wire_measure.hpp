// fast/fb_wire_measure.hpp — curves measured (Rhino: Divide, SubCrv by a length, Radius, Diameter, Angle, CrvDeviation, GCon). Places: fb_wire_cross.hpp.
//
//   WireRuler r(path)                     r.length(); r.place(s): the place at the length s from the start; r.upTo(u): the length up to a place
//   divideWire(path, n)                   the places that cut it into n parts of one length: the ends too; a closed one gives its start once
//   divideWireBy(path, d, fromEnd)        one every d, from the start (or the end) as far as it goes
//   divideWireByChord(path, d)            each d from the one before, straight across: the next place along the curve where it is that far away
//   wireEnd(path, last)                   the end nearest to the start (last: to the end): point, the way it leaves the curve, curvature
//   joinOf(a, b)                          two ends beside one another: gap, angle, how the curvatures differ, and the grade: -1 apart, 0 they meet,
//                                         1 in one direction, 2 bent alike
//   deviationOf(a, b)                     how far two curves are apart where they run beside one another: least and most, with the places
#pragma once
#include "fb_curvature.hpp"
#include "fb_wire_cross.hpp"

namespace fb {

class WireRuler {
  struct Cell { size_t i; double k0, k1, s0, s1; }; Path p; std::vector<Cell> c;
  double part(const Cell& x, double k) const { const Strand& s = p[x.i]; const double a = wireLocal(s, x.k0), b = wireLocal(s, k); return a == b ? 0 : wireLength({strandOf(s.c, std::min(a, b), std::max(a, b))}); }
public:
  explicit WireRuler(const Path& path) : p(plainWire(path)) { double l = 0; for (size_t i = 0; i < p.size(); ++i) { std::vector<fwx::Arc> a; fwx::arcsOf(p[i], i, {}, a); if (p[i].rev) std::reverse(a.begin(), a.end()); for (const auto& r : a) { Cell x; x.i = i; const double u = wireShare(p[i], r.a), v = wireShare(p[i], r.b); x.k0 = std::min(u, v); x.k1 = std::max(u, v); x.s0 = l; l += part(x, x.k1); x.s1 = l; c.push_back(x); } } if (c.empty() || !(l > 0)) throw FastError("input", "it has no length"); }
  const Path& path() const { return p; }
  double length() const { return c.back().s1; }
  double upTo(double u) const { for (const Cell& x : c) if (u <= (double)x.i + x.k1 || &x == &c.back()) return x.s0 + part(x, std::min(x.k1, std::max(x.k0, u - (double)x.i))); return length(); }
  double place(double s) const {
    if (s <= 0) return 0; if (s >= length()) return (double)p.size(); size_t lo = 0, hi = c.size() - 1; while (lo < hi) { const size_t m = (lo + hi) / 2; if (c[m].s1 < s) lo = m + 1; else hi = m; } const Cell& x = c[lo]; const double want = s - x.s0; double a = x.k0, b = x.k1, k = a + (b - a) * want / (x.s1 - x.s0);
    for (int it = 0; it < 60; ++it) { const double f = part(x, k) - want; if (std::fabs(f) <= 1e-15 * length()) break; (f > 0 ? b : a) = k; P3 d; wireAt(p, (double)x.i + std::min(k, 1 - 1e-16), &d); const double v = norm(d); double z = v > 0 ? k - f / v : a - 1; if (!(z > a && z < b)) z = 0.5 * (a + b); if (std::fabs(z - k) <= 1e-16) break; k = z; } return (double)x.i + k; }
};

inline std::vector<double> divideWire(const Path& path, int n) { if (n < 1) throw FastError("input", "into how many parts?"); if (n > 100000) throw FastError("budget", "too many places"); const WireRuler r(path); std::vector<double> u; for (int i = 0; i < n + (wireClosed(path) ? 0 : 1); ++i) u.push_back(r.place(r.length() * i / n)); return u; }
inline std::vector<double> divideWireBy(const Path& path, double d, bool fromEnd = false) {
  const WireRuler r(path); const double l = r.length(); if (!(d > 0) || d > l * (1 + 1e-12)) throw FastError("input", "a step longer than the curve"); if (l / d > 100000) throw FastError("budget", "too many places"); std::vector<double> u; const bool closed = wireClosed(path); for (int i = 0; i * d <= l * (1 + 1e-12); ++i) { if (closed && i * d >= l * (1 - 1e-12)) break; u.push_back(r.place(fromEnd ? l - i * d : i * d)); } return u; }
inline std::vector<double> divideWireByChord(const Path& path, double d, bool fromEnd = false) {
  if (path.empty()) throw FastError("input", "no curve is given"); const Path p = plainWire(fromEnd ? fsweep::backwards(path) : path); if (!(d > 0)) throw FastError("input", "a distance is missing"); if (wireLength(p) / d > 100000) throw FastError("budget", "too many places"); const double n = (double)p.size(); std::vector<double> g; for (size_t i = 0; i < p.size(); ++i) { std::vector<fwx::Arc> a; fwx::arcsOf(p[i], i, {}, a); for (const auto& r : a) for (int k = 0; k <= 8; ++k) g.push_back((double)i + wireShare(p[i], r.a + (r.b - r.a) * k / 8)); } std::sort(g.begin(), g.end());
  std::vector<double> u{0}; for (P3 from = wireAt(p, 0);;) { double a = u.back(), b = -1; for (auto it = std::upper_bound(g.begin(), g.end(), a); it != g.end(); ++it) { if (dist(wireAt(p, *it), from) >= d) { b = *it; break; } a = *it; } if (b < 0) break; for (int i = 0; i < 100 && b - a > 1e-16 * n; ++i) { const double m = 0.5 * (a + b); (dist(wireAt(p, m), from) >= d ? b : a) = m; } u.push_back(b); from = wireAt(p, b); if (u.size() > 100000) throw FastError("budget", "too many places"); }
  if (u.size() < 2) throw FastError("input", "the curve does not reach that far"); if (wireClosed(p) && dist(wireAt(p, u.back()), wireAt(p, 0)) < 1e-9 * wireBox(p).size()) u.pop_back(); if (fromEnd) for (double& x : u) x = n - x; return u; }

struct WireEnd { P3 p, out, bend; };                                                        // out: the way on, out of the curve. bend: towards the centre, 1 / radius long
inline WireEnd wireEnd(const Path& p, bool last) { if (p.empty()) throw FastError("input", "no curve is given"); const Strand& s = last ? p.back() : p[0]; WireEnd e; e.p = last ? fsweep::last(s) : fsweep::first(s); e.out = unit(fsweep::way(s, last)) * (last ? 1 : -1); const CurveBend b = curveBend(s.c, last != s.rev ? s.t1 : s.t0); if (b.ok) e.bend = b.n * b.k; return e; }
struct WireJoin { double gap = 0, angle = 0, bend = 0, ra = 0, rb = 0; int grade = -1; };     // angle: between the way out of one and the way into the other. bend: the difference of the curvatures; ra, rb: the radii (0: straight)
inline WireJoin joinOf(const WireEnd& a, const WireEnd& b, double tol, double angleTol = 1e-3, double bendTol = 0.05) {
  WireJoin j; j.gap = dist(a.p, b.p); j.angle = fsweep::angle(a.out, b.out * -1); j.bend = norm(a.bend - b.bend); const double ka = norm(a.bend), kb = norm(b.bend); j.ra = ka > 0 ? 1 / ka : 0; j.rb = kb > 0 ? 1 / kb : 0; if (j.gap <= tol) { j.grade = 0; if (j.angle <= angleTol) { j.grade = 1; if (j.bend <= bendTol * std::max(ka, kb) || j.bend * tol < 1e-12) j.grade = 2; } } return j; }

struct WireGap { bool any = false; double least = 0, most = 0; P3 leastA, leastB, mostA, mostB, a0, a1, b0, b1; };  // a0 .. a1, b0 .. b1: where they run beside one another
inline WireGap deviationOf(const Path& ga, const Path& gb) {
  const Path a = plainWire(ga), b = plainWire(gb); const double na = (double)a.size(), nb = (double)b.size(); const bool ca = wireClosed(a), cb = wireClosed(b); WireGap r; const double size = std::max(wireBox(a).size(), wireBox(b).size());
  // the part of a that has a foot on b: a place on b that is no end of it, or an end straight across
  auto good = [&](double u) { if (cb) return true; double d; const double v = wireFoot(b, wireAt(a, u), &d), e = 1e-9 * nb; if (v > e && v < nb - e) return true; P3 t; const P3 q = wireAt(b, v, &t); return std::fabs(dot(wireAt(a, u) - q, unit(t))) <= 1e-9 * size; };
  double lo = 0, hi = na; if (ca && !cb) { lo = wireFoot(a, wireAt(b, 0)); hi = wireFoot(a, wireAt(b, nb)); const double m = wireFoot(a, wireAt(b, 0.5 * nb)); if (hi < lo) std::swap(lo, hi); if (m < lo || m > hi) { const double x = lo; lo = hi; hi = x + na; } }
  else if (!cb) { std::vector<double> k{0, na}; for (size_t i = 0; i < a.size(); ++i) { std::vector<fwx::Arc> l; fwx::arcsOf(a[i], i, {}, l); for (const auto& x : l) for (int z = 0; z <= 12; ++z) k.push_back((double)i + wireShare(a[i], x.a + (x.b - x.a) * z / 12)); } for (double e : {0.0, nb}) k.push_back(wireFoot(a, wireAt(b, e))); std::sort(k.begin(), k.end()); size_t p = 0, q = k.size() - 1; while (p < k.size() && !good(k[p])) ++p; if (p == k.size()) return r; while (!good(k[q])) --q;
    auto edge = [&](double in, double out) { for (int i = 0; i < 60; ++i) { const double m = 0.5 * (in + out); (good(m) ? in : out) = m; } return in; }; lo = p ? edge(k[p], k[p - 1]) : k[p]; hi = q + 1 < k.size() ? edge(k[q], k[q + 1]) : k[q]; if (!(hi > lo) || dist(wireAt(a, lo), wireAt(a, hi)) <= 1e-9 * size) return r; }
  auto at = [&](double u) { return u > na ? u - na : u; }; auto far = [&](double u) { double d; wireFoot(b, wireAt(a, at(u)), &d); return d; }; std::vector<double> g{lo}; for (int round = 0; round < 2; ++round) for (size_t i = 0; i < a.size(); ++i) { if (round && !ca) break; std::vector<fwx::Arc> l; fwx::arcsOf(a[i], i, {}, l); for (const auto& x : l) for (int k = 0; k <= 12; ++k) { const double u = (double)i + round * na + wireShare(a[i], x.a + (x.b - x.a) * k / 12); if (u > lo && u < hi) g.push_back(u); } }
  { std::vector<double> feet; for (size_t i = 0; i <= b.size(); ++i) { const double u = wireFoot(a, wireAt(b, (double)i)); for (double x : {u, u + na}) if (x > lo && x < hi && (x <= na || ca)) feet.push_back(x); } g.insert(g.end(), feet.begin(), feet.end()); } g.push_back(hi); std::sort(g.begin(), g.end()); g.erase(std::unique(g.begin(), g.end()), g.end());
  std::vector<double> f; for (double u : g) f.push_back(far(u)); double ul = g[0], um = g[0]; r.least = r.most = f[0]; const double G = 0.6180339887498949; for (int sg : {1, -1}) { for (size_t i = 0; i < g.size(); ++i) { if ((i && sg * f[i] < sg * f[i - 1]) || (i + 1 < g.size() && sg * f[i] < sg * f[i + 1])) continue; double x0 = g[i ? i - 1 : 0], x1 = g[std::min(i + 1, g.size() - 1)], u = g[i], best = f[i]; for (int it = 0; it < 48; ++it) { const double y = x1 - G * (x1 - x0), z = x0 + G * (x1 - x0), fy = far(y), fz = far(z); if (sg * fy > sg * best) { best = fy; u = y; } if (sg * fz > sg * best) { best = fz; u = z; } if (sg * fy > sg * fz) x1 = z; else x0 = y; } if (sg > 0 ? best > r.most : best < r.least) { (sg > 0 ? r.most : r.least) = best; (sg > 0 ? um : ul) = u; } } }
  r.any = true; for (const WireCross& c : crossWires(a, b)) { double u = c.u0; if (ca && u < lo) u += na; if (u >= lo && u <= hi) { ul = u; r.least = 0; break; } } auto foot = [&](double u) { return wireAt(b, wireFoot(b, wireAt(a, at(u)))); }; r.leastA = wireAt(a, at(ul)); r.leastB = foot(ul); if (r.least > 0) r.least = dist(r.leastA, r.leastB); r.mostA = wireAt(a, at(um)); r.mostB = foot(um); r.a0 = wireAt(a, at(lo)); r.a1 = wireAt(a, at(hi)); r.b0 = foot(lo); r.b1 = foot(hi); return r; }

}  // namespace fb
