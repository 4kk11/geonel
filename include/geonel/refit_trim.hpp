// fast/fb_refit_trim.hpp — a trimmed edge that becomes a natural one: the surface is laid down anew over what is left of it (Rhino: RefitTrim, SplitRefitSurface).
//
//   refitTrim(S, e, options, &report)         S: a sheet of one face, e: an edge of it that runs all the way across its surface, from the one side to the other (or once round).
//                                             The new surface has that edge, and the one across from it, as its sides, and needs no trim any more
//   splitRefit(S, curve, options, &report)    the face cut along a curve that runs all the way across (it is laid on the surface first), and both parts laid down anew.
//                                             They share the points along the cut and the knots there, so that their sides are one curve to the last digit
//
// How. Between the edges the surface is a function P(s, t) = S(a(t) + s (b(t) - a(t)), t). It is fitted by least squares, along t first and then along s, on the knots the
// surface has, and more where it is farther off than options.tol. What was a natural side of the surface comes out as it was.
// report.off: how far apart the two are at most, measured at many places. Refused (FastError): input; miss: the edge is a natural side already; partway: it does not run all the
// way across, there is a hole, or the sides beside it are not lines of the surface; kinked: it has a corner; far: not within tol
#pragma once
#include "fb_local.hpp"
#include "fb_meet.hpp"
#include "fb_patches.hpp"
#include "fb_pull.hpp"
#include "fb_rework.hpp"
#include "fb_trim.hpp"

namespace fb {

struct RefitTrimOptions { double tol = 0; int degS = 0, degT = 0; P3 along; };                    // tol 0: 1e-5 of the size. deg: across from side to side, and along the edge (0: that of the surface, 3 at least where it is no spline)
// along: the curve of splitRefit is laid on the face in this direction (0 0 0: to the nearest place)
struct RefitTrimReport { double off = 0; int addedS = 0, addedT = 0; bool along = false; };  // added: knots put in. along: the edge runs along u (else along v)

namespace frt {

// what is left of a surface, as the stretch between two of its lines for every t. dir 1: t is v, dir 0: t is u
struct Span {
  Surf s; int dir = 1; bool flip = false, round = false; double t0 = 0, t1 = 0, size = 0; struct Bit { double a, b; UV p, q; int edge; }; std::vector<Bit> bit; Solid own;
  double T(const UV& q) const { return dir ? q.v : q.u; }
  double W(const UV& q) const { return dir ? q.u : q.v; }
  UV at(double w, double t) const { return dir ? UV{w, t} : UV{t, w}; }

  // the places where the border has this t, in order
  std::vector<std::pair<double, int>> cross(double t) const {
    const double P = round ? t1 - t0 : 0; std::vector<std::pair<double, int>> r; for (const Bit& x : bit) { double u = T(x.p), v = T(x.q); const double k = P > 0 ? P * std::ceil((std::min(u, v) - t) / P - 1e-15) : 0; const double z = t + k; if (!((u <= z && z < v) || (v <= z && z < u))) continue; if (x.edge < 0) continue; const Curve& C = own.e[(size_t)x.edge].c;
      double a = x.a, b = x.b; UV h{x.p.u + (x.q.u - x.p.u) * (z - u) / (v - u), x.p.v + (x.q.v - x.p.v) * (z - u) / (v - u)}, qa = x.p, qb = x.q; double fa = u - z, fb_ = v - z; UV best = h; auto put = [&](double c) { UV q = s.nearest(C.eval(c), &h); if (s.periodicU()) q.u += s.periodU() * std::round((h.u - q.u) / s.periodU()); if (s.periodicV()) q.v += s.periodV() * std::round((h.v - q.v) / s.periodV()); return q; };
      for (int it = 0; it < 60; ++it) { double c = it % 3 == 2 ? 0.5 * (a + b) : a + (b - a) * fa / (fa - fb_); if (!(c > std::min(a, b) && c < std::max(a, b))) c = 0.5 * (a + b); const UV q = put(c); best = q; const double f = T(q) - z; if (std::fabs(f) <= 1e-15 * (t1 - t0) || std::fabs(b - a) <= 1e-15 * (std::fabs(a) + std::fabs(b))) break; if ((f < 0) == (fa < 0)) { a = c; fa = f; qa = q; } else { b = c; fb_ = f; qb = q; } } (void)qa; (void)qb; r.push_back({W(best), x.edge}); }
    std::sort(r.begin(), r.end()); return r; }

  // the two sides at t; the ends themselves are looked at from a hair inside
  std::pair<double, double> sides(double t) const { const double L = t1 - t0, e = 1e-9 * L, z = round ? t : std::min(t1 - e, std::max(t0 + e, t)); size_t n = 0; for (double off : {0.0, 1e-11, -1e-11, 1e-9}) { const auto l = cross(z + off * L); if (l.size() == 2) return {l[0].first, l[1].first}; n = l.size(); }  // (just where two pieces of the border meet both may claim the place, or neither)
    throw FastError("partway", n < 2 ? "the face ends on the way" : "the edge turns back, or there is more than one"); }
  P3 point(double x, double t, const std::pair<double, double>& w) const { const UV q = at(w.first + x * (w.second - w.first), t); return s.eval(q.u, q.v); } };

inline Span spanOf(const Solid& in, int dir) {
  Span R; R.own = in; R.s = in.f[0].s; R.flip = in.f[0].flip; R.dir = dir; R.size = fcap::sizeOf(in); const Domain D = faceDomain(in, 0, 1e-6 * R.size); if (D.loops.empty()) throw FastError("miss", "the face has no edge"); R.t0 = 1e300; R.t1 = -1e300; int winds = 0; for (const auto& l : D.loops) { const bool w = dir == (D.swap ? 0 : 1) ? l.wy != 0 : l.wx != 0, other = dir == (D.swap ? 0 : 1) ? l.wx != 0 : l.wy != 0; if (other) throw FastError("partway", "the face goes round the other way"); winds += w; }
  if (winds && winds != (int)D.loops.size()) throw FastError("partway", "there is a hole in the face"); if (winds ? D.loops.size() != 2 : D.loops.size() != 1) throw FastError("partway", winds ? "the face does not end on both sides" : "there is a hole in the face"); R.round = winds > 0;
  for (const auto& l : D.loops) for (size_t i = 0; i + 1 < l.q.size(); ++i) { Span::Bit b; const auto& g = l.seg[i]; b.p = D.uvOf(l.q[i].u, l.q[i].v); b.q = D.uvOf(l.q[i + 1].u, l.q[i + 1].v); b.edge = g.arc < 0 ? -1 : D.arcs[(size_t)g.arc].id; b.a = g.ta; b.b = g.tb; R.bit.push_back(b); for (const UV& q : {b.p, b.q}) { R.t0 = std::min(R.t0, R.T(q)); R.t1 = std::max(R.t1, R.T(q)); } }
  if (R.round) { const double P = dir ? R.s.periodV() : R.s.periodU(); R.t0 = R.s.kind == Surf::BSpline ? (dir ? R.s.kv.lo() : R.s.ku.lo()) : 0; R.t1 = R.t0 + P; } if (!(R.t1 > R.t0)) throw FastError("partway", "the face has no length that way"); return R; }

// the ends of the stretch have to be lines of the surface, and either side one smooth curve
inline void looked(const Span& R, double tol) {
  const Solid& S = R.own; const double L = R.t1 - R.t0; if (!R.round) for (int k = 0; k < 2; ++k) { const double t = k ? R.t1 : R.t0; const auto w = R.sides(t); auto off = [&](double z) { const UV q = R.at(z, t); return R.s.eval(q.u, q.v); }; const P3 a = off(w.first), b = off(w.second); if (!(dist(a, b) > 10 * tol)) throw FastError("partway", "the face comes to a point there"); const auto x = R.sides(R.t0 + (k ? 1 - 1e-4 : 1e-4) * L); const double wide = std::fabs(w.second - w.first); if (std::fabs(x.first - w.first) > 0.05 * wide || std::fabs(x.second - w.second) > 0.05 * wide) throw FastError("partway", "a side beside the edge is no line of the surface"); }
  std::map<int, int> n; for (const Ring& r : S.f[0].rings) for (size_t i = 0; i < r.h.size() && r.h.size() > 1; ++i) { const Half &a = r.h[i], &b = r.h[(i + 1) % r.h.size()]; const Edge &x = S.e[(size_t)a.e], &y = S.e[(size_t)b.e]; const P3 p = x.c.eval(a.rev ? x.t0 : x.t1); const UV q = R.s.nearest(p); const double t = R.T(q); if (!R.round && (t - R.t0 < 1e-6 * L || R.t1 - t < 1e-6 * L)) continue; if (fsweep::angle(fsweep::way(strandOf(x, a.rev), true), fsweep::way(strandOf(y, b.rev), false)) > 2e-3) throw FastError("kinked", "the edge has a corner, which a natural side cannot have"); } (void)n; }

// knots of the surface between the ends, as shares; whole spans where it has none
inline nurbs::Space spaceOver(const Span& R, bool alongT, int deg, double lo, double hi) {
  nurbs::Space s; s.deg = deg; const Knots& k = (alongT == (R.dir == 1)) ? R.s.kv : R.s.ku; s.t = {0}; s.m = {1}; if (R.s.kind == Surf::BSpline) { const double T = k.hi() - k.lo(); const bool wrap = alongT ? R.round : false; for (size_t i = 0; i < k.t.size();) { size_t j = i; while (j < k.t.size() && k.t[j] == k.t[i]) ++j; double x = k.t[i]; if (x >= k.lo() && x <= k.hi()) { double z = (x - lo) / (hi - lo); if (wrap) z -= std::floor(z); (void)T; if (z > 1e-6 && z < 1 - 1e-6) { s.t.push_back(z); s.m.push_back(std::min(deg, std::max(1, (int)(j - i) + deg - k.deg))); } } i = j; } }
  else if (alongT) { const bool bent = R.s.kind != Surf::Plane && (R.dir == 0 || R.s.kind == Surf::Sphere || R.s.kind == Surf::Torus); const int n = bent ? std::max(1, (int)std::ceil((hi - lo) / (PI / 4))) : 1; for (int i = 1; i < n; ++i) { s.t.push_back((double)i / n); s.m.push_back(1); } } s.t.push_back(1); s.m.push_back(1); std::vector<size_t> o(s.t.size()); std::iota(o.begin(), o.end(), 0); std::sort(o.begin(), o.end(), [&](size_t a, size_t b) { return s.t[a] < s.t[b]; }); nurbs::Space r; r.deg = deg; for (size_t i : o) { if (!r.t.empty() && s.t[i] - r.t.back() < 1e-9) continue; r.t.push_back(s.t[i]); r.m.push_back(s.m[i]); } return r; }

struct Fit { Surf s; double off = 0; int added = 0; };
inline std::vector<double> places(const nurbs::Space& k, int each, bool end) { std::vector<double> x; for (size_t i = 0; i + 1 < k.t.size(); ++i) for (int j = 0; j < each; ++j) x.push_back(k.t[i] + (k.t[i + 1] - k.t[i]) * j / each); if (end) x.push_back(1); return x; }
inline size_t spanAt(const nurbs::Space& k, double x) { size_t i = 0; while (i + 2 < k.t.size() && k.t[i + 1] <= x) ++i; return i; }
inline bool halved(nurbs::Space& k, const std::vector<double>& e, double tol) { bool any = false; for (size_t i = e.size(); i-- > 0;) if (e[i] > tol) { k.t.insert(k.t.begin() + (long long)i + 1, 0.5 * (k.t[i] + k.t[i + 1])); k.m.insert(k.m.begin() + (long long)i + 1, 1); any = true; } return any; }

// how many knots along the edge it takes for these stretches (more than one: they share the edge, and the knots with it)
inline nurbs::Space alongEdge(const std::vector<Span>& l, nurbs::Space k, double tol, int& added) {
  for (int it = 0; it < 12; ++it) { const int each = std::max(6, 2 * k.deg + 3); const std::vector<double> t = places(k, each, !k.round); std::vector<double> e(k.t.size() - 1, 0); for (const Span& R : l) { std::vector<P3> q; std::vector<double> x; for (int i = 0; i <= 16; ++i) x.push_back(i / 16.0);  // (what bends only weakly at a knot does so along slanting lines here: many rows)
       for (double a : t) { const double v = R.t0 + a * (R.t1 - R.t0); const auto w = R.sides(v); for (double b : x) q.push_back(R.point(b, v, w)); } const nurbs::Net n = leastFit(nurbs::knotsOf(k), t, q, (int)x.size(), k.round); for (size_t j = 0; j < x.size(); ++j) { Curve c; c.kind = Curve::BSpline; c.k = n.k; for (int i = 0; i < n.rows(); ++i) c.cp.push_back(fcoons::lowP(n.at(i, (int)j))); const double lo = c.k.lo(), T = c.k.hi() - lo; for (size_t i = 0; i < t.size(); ++i) { const double z = i + 1 < t.size() ? 0.5 * (t[i] + t[i + 1]) : t[i], v = R.t0 + z * (R.t1 - R.t0); e[spanAt(k, z)] = std::max(e[spanAt(k, z)], dist(c.eval(lo + T * z), R.point(x[j], v, R.sides(v)))); } } }
    const size_t was = k.t.size(); if (!halved(k, e, tol)) return k; added += (int)(k.t.size() - was); if (k.t.size() > 400) break; }
  throw FastError("far", "it does not come within the tolerance along the edge"); }

inline Fit laid(const Span& R, const nurbs::Space& kt, nurbs::Space ks, double tol) {
  Fit F; double last = 1e300; for (int it = 0; it < 12; ++it) { const std::vector<double> x = places(ks, std::max(6, 2 * ks.deg + 3), true), t = places(kt, std::max(6, 2 * kt.deg + 3), !kt.round); std::vector<P3> q; std::vector<std::pair<double, double>> w; for (double a : t) { const double v = R.t0 + a * (R.t1 - R.t0); w.push_back(R.sides(v)); for (double b : x) q.push_back(R.point(b, v, w.back())); }
    const nurbs::Net a = leastFit(nurbs::knotsOf(kt), t, q, (int)x.size(), kt.round); std::vector<P3> m; for (size_t j = 0; j < x.size(); ++j) for (int i = 0; i < a.rows(); ++i) m.push_back(fcoons::lowP(a.at(i, (int)j))); const nurbs::Net b = leastFit(nurbs::knotsOf(ks), x, m, a.rows(), false); Surf s; s.kind = Surf::BSpline; s.ku = b.k; s.kv = a.k; s.closedV = kt.round; for (int i = 0; i < b.rows(); ++i) for (int j = 0; j < b.wide; ++j) s.cp.push_back(fcoons::lowP(b.at(i, j)));
    std::vector<double> e(ks.t.size() - 1, 0); F.off = 0; const double lo = s.kv.lo(), T = s.kv.hi() - lo; for (size_t i = 0; i < t.size(); ++i) { const double z = i + 1 < t.size() ? 0.5 * (t[i] + t[i + 1]) : t[i], v = R.t0 + z * (R.t1 - R.t0); const auto h = R.sides(v); for (size_t j = 0; j < x.size(); ++j) { const double y = j + 1 < x.size() ? 0.5 * (x[j] + x[j + 1]) : 1; const double d = dist(s.eval(y, lo + T * z), R.point(y, v, h)); F.off = std::max(F.off, d); e[spanAt(ks, y)] = std::max(e[spanAt(ks, y)], d); } } F.s = s; if (F.off <= tol) return F; if (it > 2 && F.off > 0.8 * last) break; last = F.off; const size_t was = ks.t.size(); if (!halved(ks, e, tol) || ks.t.size() > 200) break; F.added += (int)(ks.t.size() - was); }
  throw FastError("far", "it does not come within the tolerance from side to side"); }

inline Solid sheet(const Span& R, const Surf& s) { Solid S = sheetOf(s); const double lo = s.kv.lo(), t = lo + 0.37 * (s.kv.hi() - lo); const auto w = R.sides(R.t0 + 0.37 * (R.t1 - R.t0)); const UV q = R.at(0.5 * (w.first + w.second), R.t0 + 0.37 * (R.t1 - R.t0)); const P3 n = R.s.normal(q.u, q.v) * (R.flip ? -1.0 : 1.0); const Face& F = S.f[0]; const P3 m = F.s.normal(F.s.nearest(s.eval(0.5, t)).u, F.s.nearest(s.eval(0.5, t)).v) * (F.flip ? -1.0 : 1.0); if (dot(n, m) < 0) fcap::turn(S.f[0]); S.unit = R.own.unit; S.unitInMetres = R.own.unitInMetres; return S; }

// a flat face has no lines of its own: they are taken along the sides beside the edge
inline Solid squared(const Solid& in, int e) {
  Solid S = in; if (S.f[0].s.kind != Surf::Plane) return S; for (const Ring& r : S.f[0].rings) for (size_t i = 0; i < r.h.size(); ++i) if (r.h[i].e == e && r.h.size() >= 3) for (size_t j : {(i + 1) % r.h.size(), (i + r.h.size() - 1) % r.h.size()}) { const Edge& x = S.e[(size_t)r.h[j].e]; if (x.c.kind != Curve::Line) continue; Frame& f = S.f[0].s.f; f.x = unit(x.c.f.x - f.z * dot(x.c.f.x, f.z)); f.y = cross(f.z, f.x); return S; } return S; }

// which way the edge runs: that way first in which it is the longer part of the face. Other edges may go on from it, as long as there is no corner
inline Span chosen(const Solid& S, int e, double tol) {
  std::string why = "the edge does not run all the way across", kind = "partway"; struct Way { Span R; double part; }; std::vector<Way> l; for (int dir : {1, 0}) { try { Span R = spanOf(S, dir); double lo = 1e300, hi = -1e300; for (const auto& b : R.bit) if (b.edge == e) for (const UV& q : {b.p, b.q}) { lo = std::min(lo, R.T(q)); hi = std::max(hi, R.T(q)); } l.push_back({R, (hi - lo) / (R.t1 - R.t0)}); } catch (const FastError& x) { why = x.what(); kind = x.kind; } }
  std::stable_sort(l.begin(), l.end(), [](const Way& a, const Way& b) { return a.part > b.part + 1e-9; }); bool first = true; for (const Way& w : l) { if (!(w.part > 1e-6)) continue; try { looked(w.R, tol); return w.R; } catch (const FastError& x) { if (first || x.kind == "kinked") { kind = x.kind; why = x.what(); } first = false; } } throw FastError(kind, why); }
inline double toleranceOf(const Solid& S, double tol) { return tol > 0 ? tol : 1e-5 * fcap::sizeOf(S); }
inline int degreeOf(const Span& R, bool alongT, int want) { const int d = R.s.kind == Surf::BSpline ? (alongT == (R.dir == 1) ? R.s.kv.deg : R.s.ku.deg) : R.s.kind == Surf::Plane && !alongT ? 1 : 3; if (want > 11) throw FastError("input", "a degree up to 11"); return std::max(d, want); }
inline std::pair<double, double> middle(const Span& R) { double a = 0, b = 0; for (int i = 0; i < 16; ++i) { const auto w = R.sides(R.t0 + (i + 0.5) / 16 * (R.t1 - R.t0)); a += w.first / 16; b += w.second / 16; } return {a, b}; }

inline std::vector<Solid> run(const std::vector<Span>& l, const RefitTrimOptions& opt, double tol, RefitTrimReport* rep) {
  RefitTrimReport q; q.along = l[0].dir == 0; nurbs::Space kt = spaceOver(l[0], true, degreeOf(l[0], true, opt.degT), l[0].t0, l[0].t1); kt.round = l[0].round; if (kt.round) kt.m.front() = kt.m.back() = 1; kt = alongEdge(l, kt, 0.5 * tol, q.addedT); 
  // (where it does not come near enough from side to side, the knots along the edge are too few after all: twice as many)
  for (int again = 0;; ++again) { try { std::vector<Solid> r; q.off = 0; q.addedS = 0; for (const Span& R : l) { const auto m = middle(R); const Fit F = laid(R, kt, spaceOver(R, false, degreeOf(R, false, opt.degS), m.first, m.second), 0.95 * tol); q.off = std::max(q.off, F.off); q.addedS += F.added; r.push_back(sheet(R, F.s)); } if (rep) *rep = q; return r; } catch (const FastError& e) { if (e.kind != "far" || again == 3 || kt.t.size() > 200) throw; const int more = (int)kt.t.size() - 1; halved(kt, std::vector<double>((size_t)more, 1), 0); q.addedT += more; } } }
}  // namespace frt

inline Solid refitTrim(const Solid& in, int e, const RefitTrimOptions& opt = {}, RefitTrimReport* report = nullptr) {
  if (in.f.size() != 1) throw FastError("input", "a sheet of one face is expected"); if (e < 0 || e >= (int)in.e.size()) throw FastError("input", "no such edge"); Surf w; if (wholeFace(in, 0, w)) throw FastError("miss", "every edge is a natural side already"); const double tol = frt::toleranceOf(in, opt.tol); const Solid S = frt::squared(in, e); return frt::run({frt::chosen(S, e, tol)}, opt, tol, report)[0]; }

inline std::vector<Solid> splitRefit(const Solid& in, const Path& curve, const RefitTrimOptions& opt = {}, RefitTrimReport* report = nullptr) {
  if (in.f.size() != 1) throw FastError("input", "a sheet of one face is expected"); const double tol = frt::toleranceOf(in, opt.tol); Drawn d; PullOptions po; po.eps = 1e-3 * tol; if (norm(opt.along) > 0) { MeetOptions mo; for (const OnWire& w : projectWire(curve, in, opt.along, mo)) d.w.push_back(w.w); } else { d.w = pullWire(curve, in, 0, po); if (d.w.size() > 1) for (const Path& w : d.w) { bool free = false; for (const P3& p : {fsweep::first(w[0]), fsweep::last(w.back())}) { double b = 1e300; for (const Edge& e : in.e) { double z; closestOnCurve(e.c, e.t0, e.t1, p, &z); b = std::min(b, z); } free = free || b > 10 * tol; } if (free) throw FastError("apart", "the curve is too far from the face to be laid on it: a direction is needed"); } } d.off = std::max(2e-3 * tol, 1e-6 * fcap::sizeOf(in)); if (d.w.empty()) throw FastError("miss", "the curve does not lie over the face"); const std::vector<Solid> p = splitSheet(in, {}, {}, d); if (p.size() != 2) throw FastError("partway", "the curve has to cut the face in two, not " + std::to_string(p.size()));
  // the edge they share: that of the one which lies along the curve
  std::vector<frt::Span> l; for (const Solid& q0 : p) { int e = -1; double best = 1e300, len = 0; for (size_t i = 0; i < q0.e.size(); ++i) { const Edge& E = q0.e[i]; double far = 0; for (int k = 0; k <= 8; ++k) { double n = 1e300; const P3 x = E.c.eval(E.t0 + (E.t1 - E.t0) * k / 8); for (const Path& w : d.w) n = std::min(n, fsweep::nearTo(w, x).d); far = std::max(far, n); } if (far < best) { best = far; e = (int)i; } } (void)len; if (e < 0) throw FastError("partway", "the cut is not told"); const Solid q = frt::squared(q0, e); l.push_back(frt::chosen(q, e, tol)); }
  if (l[0].dir != l[1].dir || std::fabs(l[0].t0 - l[1].t0) + std::fabs(l[0].t1 - l[1].t1) > 1e-9 * (l[0].t1 - l[0].t0)) { if (in.f[0].s.kind != Surf::Plane) throw FastError("partway", "the curve does not run from one side to the one across from it"); std::vector<Solid> r; RefitTrimReport q; for (const auto& R : l) { RefitTrimReport x; r.push_back(frt::run({R}, opt, tol, &x)[0]); q.off = std::max(q.off, x.off); q.addedS += x.addedS; q.addedT += x.addedT; } if (report) *report = q; return r; }
  return frt::run(l, opt, tol, report); }

}  // namespace fb
