// fast/fb_place.hpp — frames to put things at: along a curve, on a face (Rhino: OrientOnCrv, OrientOnSrf, ArrayCrv, ArraySrf, ArrayCrvOnSrf; the holes of fb_hole.hpp).
//
//   carried(from, to, k)                      the rigid move (moved() of fb_make.hpp takes it), k times as large, that takes what stands at the one frame to the other
//   frameAlong(path, s, up, way)              at the length s of the path; nearLength(path, p): the length at which it passes nearest to p
//   framesAlong(path, places, up, way)        all of them together: Ride::Free needs the way between them
//       Ride::Road   x ahead, z as near to `up` as that allows (it climbs, and does not roll)      Ride::Stair  x ahead but level, z = up (it only turns)
//       Ride::Free   turned as little as can be on the way from the first place (it rolls too)     Ride::Still  never turned: the axes of the world, z = up
//   evenPlaces(path, n), stepPlaces(path, d)  the lengths of n places from end to end (a closed one: the first is not given twice); one every d as far as it reaches
//   frameOn(S, face, p, ahead)                at the point of the face nearest to p: z out of the face, x as near to `ahead` as that allows (none: the way u runs)
//   onFace(S, face, p)                        is that point on the face itself, or beside it, or in a hole
//   gridOn(S, face, nu, nv, byLength, on)     nu x nv frames over the part of the surface that the face takes; round a closed one evenly, without the first twice. byLength: even along
//                                             its lines rather than in its parameters. on: is the place on the face (not in a hole, not beside it)
// Refused (FastError): input; "place": nothing tells which way is ahead there (the curve runs along `up`, a pole).
#pragma once
#include "fb_affine.hpp"
#include "fb_sweep.hpp"

namespace fb {

inline Frame carried(const Frame& a, const Frame& b, double k = 1) {  // x -> b.o + k R (x - a.o), R: the axes of a to those of b
  Frame m; auto R = [&](const P3& p) { return b.x * dot(p, a.x) + b.y * dot(p, a.y) + b.z * dot(p, a.z); }; m.x = R({1, 0, 0}); m.y = R({0, 1, 0}); m.z = R({0, 0, 1}); m.o = b.o - R(a.o) * k; return m; }

enum class Ride { Road, Stair, Free, Still };

namespace fplace {
// a path by its length, to the last digits: the place is found on the curve itself, by Newton on the length of its beginning
struct Way { struct At { P3 p, T; }; fsweep::Clean c; std::vector<double> l; double len = 0;
  static fsweep::Clean clean(const Path& p) { double t = 0; return fsweep::clean(p, "the curve", false, t); }
  explicit Way(const Path& p) : c(clean(p)) { for (const Strand& s : c.p) { l.push_back(len); len += wireLength({s}); } l.push_back(len); }
  At of(const Strand& s, double t) const { const double e = 1e-9 * (s.t1 - s.t0); if (t <= s.t0 + e || t >= s.t1 - e) { const bool hi = t >= s.t1 - e; return {s.c.eval(hi ? s.t1 : s.t0), fsweep::way(s, hi != s.rev)}; } const fsweep::Jet j = fsweep::jet(s.c, t); return {j.p, norm(j.d) > 0 ? unit(j.d) * (s.rev ? -1 : 1) : fsweep::way(s, false)}; }
  At at(double x) const { double t; const size_t j = where(x, t); return of(c.p[j], t); }
  size_t where(double x, double& at) const { if (c.closed && (x < 0 || x > len)) x -= len * std::floor(x / len); x = std::min(len, std::max(0.0, x)); size_t j = 0; while (j + 1 < c.p.size() && x >= l[j + 1] * (1 - 1e-14)) ++j; const Strand& s = c.p[j]; const double want = std::min(x - l[j], l[j + 1] - l[j]), all = l[j + 1] - l[j]; if (want <= 0) { at = s.rev ? s.t1 : s.t0; return j; }
    double a = 0, b = s.t1 - s.t0, t = b * want / all; auto part = [&](double u) { Strand q = s; if (s.rev) q.t0 = s.t1 - u; else q.t1 = s.t0 + u; return u > 0 ? wireLength({q}) : 0.0; }; for (int it = 0; it < 60; ++it) { const double g = part(t) - want; if (std::fabs(g) <= 1e-13 * all) break; (g > 0 ? b : a) = t; const double v = norm(fsweep::jet(s.c, s.rev ? s.t1 - t : s.t0 + t).d); double n = v > 0 ? t - g / v : 0.5 * (a + b); if (!(n > a && n < b)) n = 0.5 * (a + b); if (b - a <= 1e-15 * (s.t1 - s.t0)) break; t = n; } at = s.rev ? s.t1 - t : s.t0 + t; return j; } };
inline Frame framed(const P3& o, const P3& x, const P3& z) { Frame f; f.o = o; f.x = unit(x); f.z = unit(z - f.x * dot(z, f.x)); f.y = cross(f.z, f.x); return f; }
// the outer normal of a face; at a point where its sides come together (the tip of a cone, a pole) that of a place a little way in
inline P3 outward(const Face& F, UV q, double v0, double v1) { const Surf& s = F.s; P3 d[5]; s.eval(q.u, q.v, d); if (norm(d[0]) <= 1e-9 * (norm(d[1]) + 1e-300) * std::max(1.0, std::fabs(v1 - v0))) q.v += 1e-6 * (0.5 * (v0 + v1) - q.v); return s.normal(q.u, q.v) * (F.flip ? -1 : 1); }
inline P3 upward(const P3& up) { if (!(norm(up) > 0) || !std::isfinite(norm(up))) throw FastError("input", "a direction is missing"); return unit(up); }
}  // namespace fplace

inline double nearLength(const Path& path, const P3& p) {
  const fplace::Way w(path); double best = 1e300, s = 0; for (size_t j = 0; j < w.c.p.size(); ++j) { const Strand& q = w.c.p[j]; const int n = q.c.kind == Curve::Line ? 1 : 24 + 8 * (q.c.kind == Curve::BSpline ? q.c.k.count() : 0); auto D = [&](double x) { return dist(q.c.eval(x), p); }; std::vector<double> d, t; for (int i = 0; i <= n; ++i) { t.push_back(q.t0 + (q.t1 - q.t0) * i / n); d.push_back(D(t.back())); }
    for (int k = 0; k <= n; ++k) { if ((k && d[(size_t)k - 1] < d[(size_t)k]) || (k < n && d[(size_t)k + 1] < d[(size_t)k])) continue; double a = t[(size_t)std::max(0, k - 1)], b = t[(size_t)std::min(n, k + 1)]; for (int i = 0; i < 80; ++i) { const double x = a + (b - a) * 0.382, y = a + (b - a) * 0.618; if (D(x) < D(y)) b = y; else a = x; }
      for (double x : {q.t0, q.t1, 0.5 * (a + b)}) if (D(x) < best * (1 - 1e-12)) { best = D(x); Strand z = q; if (q.rev) z.t0 = x; else z.t1 = x; s = w.l[j] + (z.t1 > z.t0 ? wireLength({z}) : 0); } } } return s; }

inline std::vector<double> evenPlaces(const Path& path, int n) {
  if (n < 1 || n > 100000) throw FastError("input", "a number of places from 1 to 100000"); const fplace::Way w(path); std::vector<double> s; for (int i = 0; i < n; ++i) s.push_back(n == 1 ? 0 : w.c.closed ? w.len * i / n : w.len * i / (n - 1)); return s; }
inline std::vector<double> stepPlaces(const Path& path, double d) {
  const fplace::Way w(path); if (!(d > 0) || !(w.len / d < 100000)) throw FastError("input", "a distance between the places"); std::vector<double> s; const int n = (int)std::floor(w.len / d * (1 + 1e-12)); for (int i = 0; i <= n; ++i) if (!(w.c.closed && i * d > w.len * (1 - 1e-9))) s.push_back(std::min(w.len, i * d)); return s; }

inline std::vector<Frame> framesAlong(const Path& path, const std::vector<double>& places, const P3& up, Ride way = Ride::Road) {
  const P3 z = fplace::upward(up); const fplace::Way w(path); std::vector<Frame> r; auto need = [](bool ok) { if (!ok) throw FastError("place", "the curve runs along the upward direction: nothing tells which way is ahead"); };
  if (way == Ride::Still) { const Frame f = frameZ({}, z); for (double s : places) { Frame g = f; g.o = w.at(s).p; r.push_back(g); } return r; }
  if (way == Ride::Free) {  // from the lowest place on by short steps, each by two reflections (Wang, Juettler, Zheng, Liu 2008); then all turned so that the first one stands as on a road
    if (places.empty()) return r; std::vector<size_t> o; for (size_t i = 0; i < places.size(); ++i) o.push_back(i); auto low = [&](size_t i) { double x = places[i]; if (w.c.closed && (x < 0 || x > w.len)) x -= w.len * std::floor(x / w.len); return x; }; std::sort(o.begin(), o.end(), [&](size_t a, size_t b) { return low(a) < low(b); }); r.resize(places.size()); double t = 0; size_t j = w.where(low(o[0]), t); fplace::Way::At a = w.of(w.c.p[j], t); P3 U = fin::anyPerp(a.T);
    auto step = [&](const fplace::Way::At& b) { fsweep::One::Node n; n.p = a.p; n.T = a.T; n.U = U; U = norm(b.p - a.p) > 0 ? fsweep::One::carry(n, b.p, b.T) : fsweep::One::turned(U, a.T, b.T); U = unit(U - b.T * dot(U, b.T)); a = b; };
    for (size_t i : o) { double to = 0; const size_t k = w.where(low(i), to); while (true) { const Strand& s = w.c.p[j]; const double end = j == k ? to : s.rev ? s.t0 : s.t1, dir = end > t ? 1 : -1; while (t != end) { const double all = s.t1 - s.t0; double h = std::fabs(end - t); if (s.c.kind != Curve::Line) { const fsweep::Jet q = fsweep::jet(s.c, t); const double v = norm(q.d), bend = v > 0 ? norm(cross(q.d, q.dd)) / (v * v) : 1e300; h = std::min(h, std::min(all / 64, bend > 0 ? 0.01 / bend : 1e300)); h = std::max(h, 1e-6 * all); } for (;; h *= 0.5) { const double n = std::fabs(end - t) <= h * (1 + 1e-9) ? end : t + dir * h; const fplace::Way::At b = w.of(s, n); if (h > 1e-6 * all && fsweep::angle(a.T, b.T) > 0.015) continue; t = n; step(b); break; } } if (j == k) break; ++j; const Strand& n = w.c.p[j]; t = n.rev ? n.t1 : n.t0; step(w.of(n, t)); }
      r[i].o = a.p; r[i].x = a.T; r[i].y = U; r[i].z = cross(a.T, U); }
    const Frame f = r[0]; if (norm(cross(f.x, z)) > 1e-3) { const Frame b = fplace::framed(f.o, f.x, z); const double cs = dot(f.y, b.y), sn = dot(f.z, b.y); for (Frame& g : r) { g.y = g.y * cs + g.z * sn; g.z = cross(g.x, g.y); } } return r; }
  for (double s : places) { const auto a = w.at(s); if (way == Ride::Road) { need(norm(cross(a.T, z)) > 1e-6); r.push_back(fplace::framed(a.p, a.T, z)); } else { const P3 h = a.T - z * dot(a.T, z); need(norm(h) > 1e-6); Frame f; f.o = a.p; f.z = z; f.x = unit(h); f.y = cross(f.z, f.x); r.push_back(f); } } return r; }
inline Frame frameAlong(const Path& path, double s, const P3& up, Ride way = Ride::Road) { return framesAlong(path, {s}, up, way)[0]; }

inline Frame frameOn(const Solid& S, int face, const P3& p, const P3& ahead = {}, P3* at = nullptr) {
  if (face < 0 || face >= (int)S.f.size()) throw FastError("input", "no such face"); const Face& F = S.f[(size_t)face]; const UV q = F.s.nearest(p); P3 d[5]; UV mid = q; { double w = 0; for (const Ring& g : F.rings) for (const Half& h : g.h) { const Edge& e = S.e[(size_t)h.e]; const UV m = F.s.nearest(e.c.eval(0.5 * (e.t0 + e.t1))); if (std::fabs(m.v - q.v) > w) { w = std::fabs(m.v - q.v); mid = m; } } } const P3 x = F.s.eval(q.u, q.v, d), n = fplace::outward(F, q, mid.v, mid.v); if (at) *at = x; P3 h = ahead - n * dot(ahead, n); if (!(norm(h) > 1e-6 * norm(ahead))) h = d[0] - n * dot(d[0], n); if (!(norm(h) > 1e-9 * (norm(d[1]) + 1e-300)) || !(norm(h) > 0)) h = d[1] - n * dot(d[1], n); if (!(norm(h) > 0)) throw FastError("place", "nothing tells which way is ahead at this point of the face"); return fplace::framed(x, h, n); }

// is the point of the surface nearest to p on the face itself, not in a hole of it and not beside it
inline bool onFace(const Solid& S, int face, const P3& p) { const Face& F = S.f[(size_t)face]; if (F.rings.empty()) return true; const Domain D = faceDomain(S, face); const UV q = F.s.nearest(p); return D.whereUV(q, F.s.eval(q.u, q.v), 10 * S.tol) >= 0; }

struct Spot { Frame f; UV q; bool on = true; };
inline std::vector<Spot> gridOn(const Solid& S, int face, int nu, int nv, bool byLength = false, double size = 0) {  // size: that of S, where it is known already
  if (face < 0 || face >= (int)S.f.size()) throw FastError("input", "no such face"); if (nu < 1 || nv < 1 || (long long)nu * nv > 1000000) throw FastError("input", "a number of places both ways"); const Face& F = S.f[(size_t)face]; Surf s = F.s; 
  if (s.kind == Surf::Plane) {  // the way its longest straight edge runs: a plane has none of its own
    double l = 0; P3 x = s.f.x; for (const Ring& r : F.rings) for (const Half& h : r.h) { const Edge& e = S.e[(size_t)h.e]; if (e.c.kind == Curve::Line && e.t1 - e.t0 > l * (1 + 1e-9)) { l = e.t1 - e.t0; x = e.c.f.x; } } const Frame g = fplace::framed(s.f.o, x, s.f.z); s.f = g; }
  faff::Range r; if (s.kind == Surf::BSpline) r = {s.ku.lo(), s.ku.hi(), s.kv.lo(), s.kv.hi()}; else r = faff::rangeOf(S, F, s, 0, size); const bool cu = s.periodicU() && r.u1 - r.u0 > s.periodU() * (1 - 1e-9), cv = s.periodicV() && r.v1 - r.v0 > s.periodV() * (1 - 1e-9); auto share = [](int i, int n, bool closed) { return n == 1 ? (closed ? 0.0 : 0.5) : closed ? (double)i / n : (double)i / (n - 1); };
  // the parameter at a share of the length of a line of the surface
  auto even = [&](bool alongU, double other, const std::vector<double>& f) { const double a = alongU ? r.u0 : r.v0, b = alongU ? r.u1 : r.v1; std::vector<double> l{0}, t{a}; const Knots& K = alongU ? s.ku : s.kv; const int n = s.kind == Surf::BSpline ? std::max(64, 16 * K.count()) : 64; P3 p = alongU ? s.eval(a, other) : s.eval(other, a); for (int i = 1; i <= n; ++i) { const double x = a + (b - a) * i / n; double m = 0; P3 z = p; for (int k = 1; k <= 8; ++k) { const double y = x - (b - a) / n * (8 - k) / 8; const P3 q = alongU ? s.eval(y, other) : s.eval(other, y); m += dist(q, z); z = q; } p = z; l.push_back(l.back() + m); t.push_back(x); }
    std::vector<double> o; for (double x : f) { if (!(l.back() > 0)) { o.push_back(a + x * (b - a)); continue; } const double w = x * l.back(); size_t k = (size_t)(std::upper_bound(l.begin(), l.end(), w) - l.begin()); k = std::min(std::max<size_t>(k, 1), l.size() - 1); const double g = l[k] - l[k - 1]; o.push_back(g > 0 ? t[k - 1] + (t[k] - t[k - 1]) * std::min(1.0, (w - l[k - 1]) / g) : t[k]); } return o; };
  std::vector<double> fu, fv; for (int i = 0; i < nu; ++i) fu.push_back(share(i, nu, cu)); for (int j = 0; j < nv; ++j) fv.push_back(share(j, nv, cv)); std::vector<double> V; if (byLength) V = even(false, 0.5 * (r.u0 + r.u1), fv); else for (double x : fv) V.push_back(r.v0 + x * (r.v1 - r.v0));
  Solid T = S; T.f[(size_t)face].s = s; const Domain D = faceDomain(T, face); std::vector<Spot> out; for (int j = 0; j < nv; ++j) { std::vector<double> U; if (byLength) U = even(true, V[(size_t)j], fu); else for (double x : fu) U.push_back(r.u0 + x * (r.u1 - r.u0));
    for (int i = 0; i < nu; ++i) { Spot q; q.q = {U[(size_t)i], V[(size_t)j]}; P3 d[5]; const P3 p = s.eval(q.q.u, q.q.v, d), n = fplace::outward(T.f[(size_t)face], q.q, r.v0, r.v1); P3 h = d[0] - n * dot(d[0], n); const double big = norm(d[1]) * (r.v1 - r.v0) + norm(d[0]) * (r.u1 - r.u0); if (!(norm(h) * (r.u1 - r.u0) > 1e-9 * big)) h = cross(d[1], n); if (!(norm(h) > 0)) h = fin::anyPerp(n); q.f = fplace::framed(p, h, n); q.on = F.rings.empty() || D.whereUV(q.q, p, 10 * S.tol) >= 0; out.push_back(q); } } return out; }

}  // namespace fb
