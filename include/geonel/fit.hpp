// geonel/fit.hpp — a curve that is known point by point (an intersection of two surfaces) as one cubic B-spline.
//
//   fitCurve(at, breaks, eps, out)      at(t, p, T): the point and the direction there. Cubic pieces between the exact
//                                       points with the exact directions, smooth (C1) where they meet; a piece that is
//                                       farther than eps from the curve - measured at three places - is halved.
//                                       plain: at gives the same point for the same t, however often and in whatever order it is asked.
//                                       Then a piece that is too far is halved at the first place that says so, and its middle is not
//                                       asked again. The curve and off are the same to the bit.
//   curveOfSurfaces(a, b, guide, ...)   the intersection of two surfaces along a guide curve that way: the line or the circle
//                                       where it is one
#pragma once
#include "core.hpp"
#include <functional>

namespace geonel {

typedef std::function<bool(double, P3&, P3&)> CurveAt;

// breaks: rising parameters, the first and last the ends. off: the largest distance measured. false: not within eps by `most` pieces
inline bool fitCurve(const CurveAt& at, const std::vector<double>& breaks, double eps, Curve& out, double* off = nullptr, int most = 4000, bool plain = false) {
  struct K { double t; P3 p, d; }; std::vector<K> k; for (double t : breaks) { K q; q.t = t; if (!at(t, q.p, q.d)) return false; k.push_back(q); } if (k.size() < 2) return false;
  struct S { double h; bool good; K mid; }; const double least = 1e-9 * (breaks.back() - breaks.front()); auto span = [&](const K& a, const K& b, S& s) -> double {  // the handle that is right for an arc; how far it is off
    const double c = dist(a.p, b.p), co = std::min(1.0, std::max(-1.0, dot(a.d, b.d))), th = std::acos(co); s.h = c * (th < 1e-6 ? 1.0 / 3 : (2.0 / 3) * std::tan(th / 4) / std::sin(th / 2)); if (th > 2.0) return 1e300; const P3 q[4] = {a.p, a.p + a.d * s.h, b.p - b.d * s.h, b.p}; double far = 0;
    for (double x : {0.5, 0.21, 0.79}) { P3 p, d; const double t = a.t + (b.t - a.t) * x; if (!at(t, p, d)) return -1; if (x == 0.5) s.mid = {t, p, d}; double u = x, e = 1e300; for (int it = 0; it < 6; ++it) { const double v = 1 - u; const P3 r = q[0] * (v * v * v) + q[1] * (3 * v * v * u) + q[2] * (3 * v * u * u) + q[3] * (u * u * u), D = (q[1] - q[0]) * (3 * v * v) + (q[2] - q[1]) * (6 * v * u) + (q[3] - q[2]) * (3 * u * u), w = r - p; e = std::min(e, norm(w)); const double n = dot(D, d); if (!(std::fabs(n) > 0)) break; const double st = dot(w, d) / n; if (std::fabs(st) < 1e-14) break; u = std::min(1.0, std::max(0.0, u - st)); } far = std::max(far, e); if (plain && far > eps && b.t - a.t > least) return far; }
    return far; };
  std::vector<K> done{k[0]}; std::vector<double> hs; double worst = 0; std::vector<K> st(k.rbegin(), k.rend() - 1); int n = 0;
  while (!st.empty()) { const K a = done.back(), b = st.back(); S s; const double e = span(a, b, s); if (e < 0) return false; if (e <= eps || (b.t - a.t) <= least) { if (!(s.h > 0)) return false; worst = std::max(worst, e); hs.push_back(s.h); done.push_back(b); st.pop_back(); if (++n > most) return false; continue; }
    if ((int)st.size() + n > most) return false; K m; m.t = 0.5 * (a.t + b.t); if (plain && e < 1e300 && m.t == s.mid.t) m = s.mid; else if (!at(m.t, m.p, m.d)) return false; st.push_back(m); }
  if (off) *off = worst; if (!(worst <= 100 * eps)) return false;
  out = Curve(); out.kind = Curve::BSpline; out.k.deg = 3; double t = 0; out.k.t.assign(4, 0); out.cp.push_back(done[0].p); for (size_t i = 0; i < hs.size(); ++i) { out.cp.push_back(done[i].p + done[i].d * hs[i]); out.cp.push_back(done[i + 1].p - done[i + 1].d * hs[i]); t += 3 * hs[i]; out.k.t.insert(out.k.t.end(), i + 1 < hs.size() ? 2 : 4, t); }
  out.cp.push_back(done.back().p); return true; }

// The curve of a and b that the guide runs along from t0 to t1: every point of the guide moved onto both. move: the most
// a point may move. least: the sine of the smallest angle the two may cross at. The ends come out where the two surfaces are nearest to `from` and `to`.
// anew: where the search from the place before leads astray, once more from everywhere (else that is an answer: no). For walls that bend round.
inline bool curveOfSurfaces(const Surf& a, const Surf& b, const Curve& g, double t0, double t1, const P3& from, const P3& to, double move, double eps, Curve& out, double& s0, double& s1, double least = 0.1, bool anew = false) {
  UV ha, hb; bool have = false; const double dt = t1 - t0; auto once = [&](double t, P3& p, P3& d) { P3 gd; const P3 q = t <= t0 ? from : t >= t1 ? to : g.eval(t, &gd); if (t <= t0 || t >= t1) g.eval(t, &gd); if (!have) { ha = a.nearest(q); hb = b.nearest(q); have = true; } p = Curve::onBoth(a, b, q, &ha, &hb); if (!(dist(p, q) <= move)) return false;
    if (dist(a.eval(ha.u, ha.v), p) > 1e-2 * move + eps || dist(b.eval(hb.u, hb.v), p) > 1e-2 * move + eps) return false; const P3 n = cross(a.normal(ha.u, ha.v), b.normal(hb.u, hb.v)); if (!(norm(n) > least)) return false; d = unit(n); const double c = dot(d, unit(gd)); if (std::fabs(c) < 0.7) return false; if (c < 0) d = d * -1; return true; };
  // (from the place asked for before; where that leads astray, as from the one end to the other of a wall that bends round, from everywhere)
  auto at = [&](double t, P3& p, P3& d) { if (once(t, p, d)) return true; if (!anew) return false; have = false; return once(t, p, d); };
  std::vector<P3> p, d; const int N = 12; for (int i = 0; i <= N; ++i) { P3 x, y; if (!at(t0 + dt * i / N, x, y)) return false; p.push_back(x); d.push_back(y); }
  for (int i = 0; i < N; ++i) if (!(dot(p[(size_t)i + 1] - p[(size_t)i], d[(size_t)i]) > 0)) return false;
  if (dist(p.back(), p[0]) > 0.5 * dist(p[6], p[0])) { bool line = true; const P3 u = unit(p.back() - p[0]); for (const P3& q : p) if (norm(cross(q - p[0], u)) > 0.1 * eps) line = false; if (line) { out = Curve(); out.f.o = p[0]; out.f.x = u; out.f.y = unit(cross(u, std::fabs(u.x) < 0.6 ? P3{1, 0, 0} : P3{0, 1, 0})); out.f.z = cross(out.f.x, out.f.y); s0 = 0; s1 = dist(p.back(), p[0]); return s1 > 0; } }
  { const P3 A = p[4] - p[0], B = p[8] - p[0], n = cross(A, B); const double nn = dot(n, n); if (nn > 1e-12 * dot(A, A) * dot(B, B)) { const P3 c = p[0] + (cross(n, A) * dot(B, B) + cross(B, n) * dot(A, A)) * (1 / (2 * nn)); const double r = dist(c, p[0]); P3 z = unit(n); bool round = r > 0 && r < 1e6 * norm(A); for (const P3& q : p) if (std::fabs(dist(q, c) - r) > 0.1 * eps || std::fabs(dot(q - c, z)) > 0.1 * eps) round = false;
      if (round) { out = Curve(); out.kind = Curve::Circle; out.r = out.r2 = r; out.f.o = c; out.f.z = z; out.f.x = unit(p[0] - c); if (dot(cross(z, out.f.x), d[0]) < 0) out.f.z = z * -1; out.f.y = cross(out.f.z, out.f.x); double t = 0; for (int i = 1; i <= N; ++i) { const P3 l = out.f.local(p[(size_t)i]); double u = std::atan2(l.y, l.x); while (u <= t) u += TWO_PI; t = u; } s0 = 0; s1 = t; return t <= TWO_PI * (1 + 1e-9); } } }
  std::vector<double> br; if (g.kind == Curve::BSpline) for (int i = g.k.deg; i <= g.k.count(); ++i) { const double t = g.k.t[(size_t)i]; if (t > t0 + 1e-6 * dt && t < t1 - 1e-6 * dt && (br.empty() || t > br.back() + 0.12 * dt)) br.push_back(t); } br.insert(br.begin(), t0); if (br.size() < 3) br.push_back(0.5 * (t0 + t1)); std::sort(br.begin(), br.end()); if (br.back() > t1 - 1e-3 * dt) br.pop_back(); br.push_back(t1); br.erase(std::unique(br.begin(), br.end()), br.end());
  if (!fitCurve(at, br, eps, out, nullptr, 400)) return false; s0 = out.k.lo(); s1 = out.k.hi(); return true; }

}  // namespace geonel
