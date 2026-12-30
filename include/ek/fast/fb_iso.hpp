// fast/fb_iso.hpp — the lines u = const and v = const of faces, and control points (Rhino: ExtractIsocurve, ExtractWireframe, ExtractPt, CurveThroughSrfControlPt).
//
//   vector<Path>   isoLines(S, face, dir, at, options)       the line of the surface at u = at (dir 1: it runs along v) or v = at (dir 0: along u), as far as it lies in the face
//   vector<Path>   isoThrough(S, face, p, dir, options)      the one through (the place nearest to) a point
//   vector<double> isoPlaces(S, face, dir, density)          where a wireframe has them, as Rhino does: 0 where the spans of the surface meet; from 1 on every span is cut into
//                                                            that many parts, a direction of one span into two at least
//   vector<Path>   wireframe(S, options)                     the edges and these lines
//   vector<P3>     controlPoints(S), controlPoints(path)     every control point once. What is no B-spline: those of the exact rational one, as Rhino has it
//   ControlRow     controlRow(S, face, p, dir)               the row of control points along u (dir 0) or v (dir 1) that has the one nearest to p
//
// The curves are exact: lines, circles, and a B-spline's own lines with its own knots, cut where the border of the face crosses them.
// Spans of what is no B-spline: quarter turns from u = 0, a ball from pole to equator, a ring by quarters both ways; planes, rods and cones along v: one.
// Refused (FastError): input.
#pragma once
#include "fb_affine.hpp"
#include "fb_local.hpp"
#include "fb_pull.hpp"

namespace fb {

struct IsoOptions { bool trims = true; double tol = 0; };                                    // trims: false: over all of the surface (of a plane, a rod, a cone: the box of the face)
struct WireOptions { int density = 1; bool edges = true, flat = true; double tol = 0; };     // density -1: none but the edges; flat: planes too
struct ControlRow { std::vector<P3> p; std::vector<double> w; bool closed = false; int deg = 1; double at = 0; };  // at: the parameter of the row the other way

namespace fiso {
// the range in which the face lies; round: all the way round
struct Range { double lo = 0, hi = 1; bool round = false; };
struct Ready { Domain D; Patch P; double size = 0; Ready(const Solid& S, int f) : D(faceDomain(S, f)) { P.s = &S.f[(size_t)f].s; P.box = faceBox(S, f); patchRange(D, P); } Ready(const Ready&) = delete; Ready& operator=(const Ready&) = delete; };
inline Range rangeOf(const Ready& R, int dir) {  // dir 0: of u, 1: of v
  const Surf& s = *R.P.s; Range r{dir ? R.P.lo.v : R.P.lo.u, dir ? R.P.hi.v : R.P.hi.u, dir ? R.P.wrapV : R.P.wrapU}; if (s.kind == Surf::Sphere && dir) { r.lo = std::max(r.lo, -PI / 2); r.hi = std::min(r.hi, PI / 2); }
  if (s.kind == Surf::BSpline && !(dir ? s.periodicV() : s.periodicU())) { const Knots& K = dir ? s.kv : s.ku; r.lo = std::max(r.lo, K.lo()); r.hi = std::min(r.hi, K.hi()); } return r; }
// (the border is known there by points of it; here where it truly turns back)
inline Range rangeOf(const Solid& S, int f, const Ready& R, int dir) {
  Range r = rangeOf(R, dir); const Surf& s = *R.P.s; if (r.round || s.kind == Surf::BSpline || S.f[(size_t)f].rings.empty()) return r; const double lo = r.lo, hi = r.hi, mid = 0.5 * (lo + hi), T = (dir ? s.periodicV() : s.periodicU()) ? TWO_PI : 0, e = 1e-9 * (hi - lo);
  for (const Ring& g : S.f[(size_t)f].rings) for (const Half& h : g.h) { const Edge& E = S.e[(size_t)h.e]; if (E.c.kind == Curve::Line) { for (double t : {E.t0, E.t1}) { const UV q = s.nearest(E.c.eval(t)); double x = dir ? q.v : q.u; if (T > 0) x += T * std::round((mid - x) / T); r.lo = std::min(r.lo, x); r.hi = std::max(r.hi, x); } continue; }
      auto at = [&](double t) { const UV q = s.nearest(E.c.eval(t)); const double x = dir ? q.v : q.u; return T > 0 ? x + T * std::round((mid - x) / T) : x; }; std::vector<double> b, t; curveBreaks(E.c, E.t0, E.t1, b, 0.2); for (size_t i = 0; i + 1 < b.size(); ++i) for (int k = 0; k < 4; ++k) t.push_back(b[i] + (b[i + 1] - b[i]) * k / 4); t.push_back(E.t1); std::vector<double> x; for (double y : t) x.push_back(at(y));
      for (int sg : {1, -1}) for (size_t i = 0; i < t.size(); ++i) { const double y = x[i] * sg; const double room = 0.2 * (hi - lo); if (y < (sg > 0 ? hi : -lo) - room || (i && x[i - 1] * sg > y) || (i + 1 < t.size() && x[i + 1] * sg > y)) continue; double a = t[i ? i - 1 : 0], c = t[std::min(i + 1, t.size() - 1)]; for (int it = 0; it < 60; ++it) { const double p = a + 0.382 * (c - a), q = a + 0.618 * (c - a); (at(p) * sg > at(q) * sg ? c : a) = at(p) * sg > at(q) * sg ? q : p; } const double z = std::max(y, at(0.5 * (a + c)) * sg); if (sg > 0) r.hi = std::max(r.hi, z); else r.lo = std::min(r.lo, -z); } }
  if (r.lo < lo - 0.2 * (hi - lo) - e || r.hi > hi + 0.2 * (hi - lo) + e) return {lo, hi, false}; return r; }
inline Range rangeOf(const Solid& S, int f, int dir) { return rangeOf(S, f, Ready(S, f), dir); }
// the parts of a line of the surface that lie in the face or along its border. at: where it is at t (both parameters)
template <class At> std::vector<std::array<double, 2>> inside(const Ready& R, double t0, double t1, double tol, double size, At at) {
  const Domain& D = R.D; const Surf& s = *R.P.s; if (D.loops.empty()) return {{t0, t1}}; double loose = tol; for (const Arc& a : D.arcs) loose = std::max(loose, 20 * a.tol);  // (an edge of a file may lie well off the surface: inside is told as far as that beyond it)
  const double L = t1 - t0, least = 1e-4 * size; auto pt = [&](double t, UV& q) { q = at(t); return s.eval(q.u, q.v); }; auto deep = [&](double t, double e) { UV q; const P3 p = pt(t, q); return D.whereUV(q, p, e) >= 0; };
  std::vector<std::array<double, 2>> r; double t = t0, h = L / 64, from = t0; UV q; P3 p = pt(t, q); bool now = deep(t, 2 * tol);
  auto half = [&](double a, double b, bool like) { for (int i = 0; i < 60 && b - a > 1e-14 * L; ++i) { const double m = 0.5 * (a + b); (deep(m, 2 * tol) == like ? a : b) = m; } return like ? a : b; };
  // from the edge of the band round the border to the border itself
  auto last = [&](double a, double b, auto&& is) { for (int i = 0; i < 60 && std::fabs(b - a) > 1e-16 * L; ++i) { const double m = 0.5 * (a + b); (is(m) ? b : a) = m; } return b; };
  auto trim = [&](double x, double way, double lim) { const auto tight = [&](double t) { return deep(t, 1e-3 * tol); }; const auto in = [&](double t) { UV q; const P3 p = pt(t, q); return D.whereUV(q, p, 0, nullptr, true) > 0; }; double b = x, was = x; bool got = false; for (double w = 1e-13 * L; (lim - x - way * w) * way > 0; w *= 8) { b = x + way * w; if (tight(b)) { got = true; break; } was = b; } if (!got) return x; b = last(was, b, tight);
    UV z; const P3 o = pt(b, z); was = b; for (double v = 1e-14 * L; (lim - b - way * v) * way > 0; v *= 2) { const double d = b + way * v; if (dist(pt(d, z), o) > loose) break; if (in(d)) return last(was, d, in); was = d; } return b; };
  auto put = [&](double a, double b) { if (!(b > a)) return; const double m = 0.5 * (a + b); if (a > t0) a = trim(a, 1, m); if (b < t1) b = trim(b, -1, m); UV z; const P3 x = pt(a, z), y = pt(b, z); if (dist(x, y) + dist(x, pt(0.5 * (a + b), z)) > 10 * tol) r.push_back({a, b}); };
  while (t < t1) { const double room = std::max(least, 0.7 * D.clearance(D.xyOf(q))); double e = std::min(t1, t + h); UV z; P3 y = pt(e, z); auto on = [&] { return D.whereUV(z, y, 2 * tol) >= 0; }; bool o = on(); double w = dist(p, y); int c = 0; while ((w > room || o != now) && w > least && e - t > 1e-9 * L && c < 60) { e = t + 0.5 * (e - t); y = pt(e, z); o = on(); w = dist(p, y); ++c; }
    if (o != now) { const double x = half(t, e, now); if (now) put(from, x); else from = x; now = o; } t = e; q = z; p = y; h = std::min(L / 16, c ? std::max(2 * h * std::pow(0.5, c), 1e-7 * L) : 1.7 * h); }
  if (now) put(from, t1); return r; }
inline const Face& face(const Solid& S, int f, int dir) { if (f < 0 || f >= (int)S.f.size() || dir < 0 || dir > 1) throw FastError("input", "no such face"); return S.f[(size_t)f]; }
inline double lengthOf(const Curve& c, double a, double b) { double l = 0; P3 p = c.eval(a); for (int i = 1; i <= 16; ++i) { const P3 q = c.eval(a + (b - a) * i / 16); l += dist(p, q); p = q; } return l; }
}  // namespace fiso

inline std::vector<Path> isoLines(const Solid& S, int f, int dir, double at, const IsoOptions& opt = {}, const fiso::Ready* ready = nullptr) {  // ready: the face, where many are asked for
  const Surf& s = fiso::face(S, f, dir).s; if (!std::isfinite(at)) throw FastError("input", "a parameter is not a number"); const double size = ready && ready->size > 0 ? ready->size : std::max(fpull::sizeOf(S), 1e-300), tol = opt.tol > 0 ? opt.tol : S.tol > 0 ? S.tol : 1e-7 * size; const bool per = dir ? s.periodicV() : s.periodicU(), across = dir ? s.periodicU() : s.periodicV();
  if (s.kind == Surf::BSpline) { const Knots& O = dir ? s.ku : s.kv; const double T = O.hi() - O.lo(); if (across) at -= T * std::floor((at - O.lo()) / T); else if (at < O.lo() - 1e-9 * T || at > O.hi() + 1e-9 * T) return {}; else at = std::min(std::max(at, O.lo()), O.hi()); }
  if (!dir && s.kind == Surf::Sphere && std::fabs(at) >= PI / 2) return {};
  std::unique_ptr<fiso::Ready> own; if (!ready) { own.reset(new fiso::Ready(S, f)); ready = own.get(); } const fiso::Ready& Q = *ready; if (!dir && s.kind == Surf::Cone && (s.r + at * std::tan(s.r2)) * (s.r + 0.5 * (Q.P.lo.v + Q.P.hi.v) * std::tan(s.r2)) <= 0) return {};  // (the other half of the cone)
  fiso::Range r = opt.trims ? fiso::rangeOf(Q, dir) : fiso::rangeOf(S, f, Q, dir); const double m = opt.trims ? 0.02 * (r.hi - r.lo) : 0; double a = r.lo, b = r.hi;
  if (s.kind == Surf::BSpline) { const Knots& K = dir ? s.kv : s.ku; if (per || !opt.trims) { a = K.lo(); b = K.hi(); } else { a = std::max(a - m, K.lo()); b = std::min(b + m, K.hi()); } }
  else if (per) { if (r.round || !opt.trims) b = a + TWO_PI; else { const double g = std::min(m, 0.4 * (TWO_PI - (b - a))); a -= g; b += g; } }
  else { a -= m; b += m; if (s.kind == Surf::Sphere) { a = opt.trims ? std::max(a, -PI / 2) : -PI / 2; b = opt.trims ? std::min(b, PI / 2) : PI / 2; } if (s.kind == Surf::Cone && dir) { const double tip = -s.r / std::tan(s.r2); if (r.lo >= tip - 1e-9 * size) a = std::max(a, tip); if (r.hi <= tip + 1e-9 * size) b = std::min(b, tip); } }
  if (!(b > a)) return {}; const Edge e = flocal::isoEdge(s, dir, at, a, b); if (!(fiso::lengthOf(e.c, e.t0, e.t1) > 10 * tol)) return {}; const Path w{strandOf(e)}; if (!opt.trims) return {w};
  const double k = (b - a) / (e.t1 - e.t0); std::vector<Path> l; bool from = false, to = false; for (const auto& x : fiso::inside(Q, e.t0, e.t1, tol, size, [&](double t) { const double y = a + k * (t - e.t0); return dir ? UV{at, y} : UV{y, at}; })) { from = from || x[0] <= e.t0; to = x[1] >= e.t1; l.push_back({strandOf(e.c, x[0], x[1])}); }
  // once round, begun in the middle of a piece
  if (l.size() > 1 && from && to && per && dist(e.c.eval(e.t0), e.c.eval(e.t1)) <= tol) { Strand u; if (fmeet::unite(l.back()[0], l[0][0], tol, u)) l[0] = {u}; else l[0].insert(l[0].begin(), l.back()[0]); l.pop_back(); } return l; }

inline std::vector<Path> isoThrough(const Solid& S, int f, const P3& p, int dir, const IsoOptions& opt = {}) {
  const Surf& s = fiso::face(S, f, dir).s; const fpull::Nearest N(s); UV q = N(p); if (s.kind == Surf::BSpline) N.settle(p, q); return isoLines(S, f, dir, dir ? q.u : q.v, opt); }

// dir as for isoLines: 1: values of u, 0: values of v. None on the border
inline std::vector<double> isoPlaces(const Solid& S, int f, int dir, int density = 1) {
  const Surf& s = fiso::face(S, f, dir).s; std::vector<double> r; if (density < 0) return r; if (density > 1000) throw FastError("input", "too many lines"); const fiso::Range R = fiso::rangeOf(S, f, 1 - dir); std::vector<double> k; const bool per = dir ? s.periodicU() : s.periodicV();
  if (s.kind == Surf::BSpline) { const Knots& O = dir ? s.ku : s.kv; for (int i = O.deg; i <= O.count(); ++i) if (k.empty() || O.t[(size_t)i] > k.back() + 1e-9 * (O.hi() - O.lo())) k.push_back(O.t[(size_t)i]); }
  else if (per) { for (int i = 0; i <= 4; ++i) k.push_back(i * PI / 2); } else if (s.kind == Surf::Sphere) k = {-PI / 2, 0, PI / 2}; else k = {R.lo, R.hi};
  const int parts = density < 1 ? 1 : k.size() == 2 && !per ? std::max(2, density) : density; const double T = k.back() - k[0]; std::vector<double> all; for (size_t i = 0; i + 1 < k.size(); ++i) for (int j = 0; j < parts; ++j) all.push_back(k[i] + (k[i + 1] - k[i]) * j / parts); all.push_back(k.back());
  const double e = 1e-7 * (R.hi - R.lo); if (!per) { for (double x : all) if (x > R.lo + e && x < R.hi - e) r.push_back(x); return r; }
  all.pop_back(); for (double x : all) for (double y = x + T * std::ceil((R.lo - x - e) / T); y < R.hi + e; y += T) if (R.round ? y < R.lo + T - e : y > R.lo + e && y < R.hi - e) r.push_back(y); std::sort(r.begin(), r.end()); return r; }

inline std::vector<Path> wireframe(const Solid& S, const WireOptions& opt = {}) {
  std::vector<Path> r; if (opt.edges) { std::vector<char> used(S.e.size(), 0); for (const Face& f : S.f) for (const Ring& g : f.rings) for (const Half& h : g.h) used[(size_t)h.e] = 1; for (size_t e = 0; e < S.e.size(); ++e) if (used[e]) r.push_back({strandOf(S.e[e])}); }
  const double size = std::max(fpull::sizeOf(S), 1e-300), tol = opt.tol > 0 ? opt.tol : S.tol > 0 ? S.tol : 1e-7 * size; IsoOptions o; o.tol = opt.tol;
  for (int f = 0; f < (int)S.f.size(); ++f) { const Face& F = S.f[(size_t)f]; if (F.s.kind == Surf::Plane && !opt.flat) continue; fiso::Ready Q(S, f); Q.size = size; std::map<int, Box> room; for (const Ring& g : F.rings) for (const Half& h : g.h) { Box b = edgeBox(S.e[(size_t)h.e]); b.grow(10 * tol); room[h.e] = b; } for (int dir = 0; dir < 2; ++dir) for (double at : isoPlaces(S, f, dir, opt.density)) for (Path& w : isoLines(S, f, dir, at, o, &Q)) {
        // along an edge there is a line already
        bool twice = false; for (const Ring& g : F.rings) for (const Half& h : g.h) { const Edge& E = S.e[(size_t)h.e]; bool on = !twice; for (double k : {0.5, 0.03, 0.97, 0.3, 0.7}) { if (!on) break; const Strand& x = w[0]; const P3 p = x.c.eval(x.t0 + k * (x.t1 - x.t0)); const Box& b = room[h.e]; if (p.x < b.lo.x || p.y < b.lo.y || p.z < b.lo.z || p.x > b.hi.x || p.y > b.hi.y || p.z > b.hi.z) { on = false; break; } double d; closestOnCurve(E.c, E.t0, E.t1, p, &d); on = d <= 10 * tol; } twice = twice || on; } if (!twice) r.push_back(std::move(w)); } }
  return r; }

namespace fiso {
inline void once(std::vector<P3>& p, double e) { std::vector<P3> r; std::map<std::array<long long, 3>, std::vector<int>> at; const double h = 4 * e; for (const P3& x : p) { const std::array<long long, 3> c{(long long)std::floor(x.x / h), (long long)std::floor(x.y / h), (long long)std::floor(x.z / h)}; bool dup = false; for (int i = 0; i < 27 && !dup; ++i) { const auto it = at.find({c[0] + i % 3 - 1, c[1] + i / 3 % 3 - 1, c[2] + i / 9 - 1}); if (it != at.end()) for (int k : it->second) dup = dup || dist(r[(size_t)k], x) <= e; } if (!dup) { at[c].push_back((int)r.size()); r.push_back(x); } } p = std::move(r); }
}  // namespace fiso
inline std::vector<P3> controlPoints(const Path& w) { std::vector<P3> p; Box b; for (const Strand& s : w) { if (s.c.kind == Curve::BSpline && s.t0 <= s.c.k.lo() && s.t1 >= s.c.k.hi()) p.insert(p.end(), s.c.cp.begin(), s.c.cp.end()); else { const auto z = fsweep::splineOf(s); p.insert(p.end(), z.cp.begin(), z.cp.end()); } } for (const P3& x : p) b.add(x); if (!p.empty()) fiso::once(p, 1e-9 * std::max(b.size(), 1e-300)); return p; }
inline std::vector<P3> controlPoints(const Solid& S) { std::vector<P3> p; Box b; for (int f = 0; f < (int)S.f.size(); ++f) { const Surf s = S.f[(size_t)f].s.kind == Surf::BSpline ? S.f[(size_t)f].s : nurbsOf(S, f); p.insert(p.end(), s.cp.begin(), s.cp.end()); } for (const P3& x : p) b.add(x); if (!p.empty()) fiso::once(p, 1e-9 * std::max(b.size(), 1e-300)); return p; }

inline ControlRow controlRow(const Solid& S, int f, const P3& p, int dir) {
  const Face& F = fiso::face(S, f, dir); const Surf s = F.s.kind == Surf::BSpline ? F.s : nurbsOf(S, f); const int nu = s.ku.count(), nv = s.kv.count(); int bi = 0, bj = 0; double best = 1e300; for (int i = 0; i < nu; ++i) for (int j = 0; j < nv; ++j) { const double d = dist(s.cp[(size_t)(i * nv + j)], p); if (d < best * (1 - 1e-12)) { best = d; bi = i; bj = j; } }
  ControlRow r; const Knots &K = dir ? s.kv : s.ku, &O = dir ? s.ku : s.kv; r.deg = K.deg; const int n = dir ? nv : nu, o = dir ? bi : bj; for (int k = 1; k <= O.deg; ++k) r.at += O.t[(size_t)(o + k)] / O.deg; for (int i = 0; i < n; ++i) { const size_t id = (size_t)(dir ? bi * nv + i : i * nv + bj); r.p.push_back(s.cp[id]); r.w.push_back(s.w.empty() ? 1 : s.w[id]); }
  if (dir ? s.closedV : s.closedU) { r.closed = true; double z = 0; for (const P3& x : r.p) z = std::max(z, dist(x, r.p[0])); int m = 1; for (int k = K.deg; k >= 1; --k) { if (k >= n) continue; bool same = true; for (int i = 0; i < k; ++i) same = same && dist(r.p[(size_t)i], r.p[(size_t)(n - k + i)]) <= 1e-9 * z; if (same) { m = k; break; } } r.p.resize((size_t)(n - m)); r.w.resize((size_t)(n - m)); } return r; }

}  // namespace fb
