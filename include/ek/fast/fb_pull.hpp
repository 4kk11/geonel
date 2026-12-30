// fast/fb_pull.hpp — a curve and one face (Rhino: Pull, InterpCrvOnSrf), a curve and a whole shape (Intersect, Project of points).
//
//   vector<Path>  pullWire(path, S, face, options)          every point of the curve goes to the nearest point of the surface of the face; what falls
//                                                           beside the face is left out (on its border it ends)
//   Path          curveOnFace(S, face, points, closed)      a curve on the surface through points of it: the curve through them (interpPath), pulled.
//                                                           It bends on everywhere, and may run over a hole of the face, as the surface does
//   WireMeet      wireMeets(path, S, options)               where the curve goes through the faces (points), and where it runs in them (curves)
//   vector<P3>    projectPoint(S, p, d), bool pullPoint     a point along d on to every face; to the nearest place of a face
//
// Nearest is the nearest of all: where that changes over to another part of the surface (a curve through the axis of a pipe) the curve breaks off
// and goes on there. The way along the curve is walked in steps no longer than the border of the face is away, so that no small hole is missed.
// The curves: exact on a plane, a line or an arc where it is one, else one cubic B-spline with two derivatives for every piece of the path.
#pragma once
#include "fb_meet.hpp"

namespace fb {

struct PullOptions { double tol = 0, eps = 0; };
struct WireMeet { std::vector<P3> p; std::vector<Path> w; };

namespace fpull {

// the nearest place of a surface from everywhere. Surf::nearest begins at the few nearest points of a coarse net, and may miss a place on the
// border; here at every point of a finer net that is nearer than its neighbours, as far as it can be the least
struct Nearest {
  const Surf& s; std::vector<double> gu, gv; std::vector<P3> g; double step = 0;
  explicit Nearest(const Surf& s_) : s(s_) { if (s.kind != Surf::BSpline) return; auto axis = [](const Knots& k) { std::vector<double> x; int spans = 0; for (int i = k.deg; i < k.count(); ++i) spans += k.t[(size_t)i + 1] > k.t[(size_t)i]; const int m = k.deg == 1 ? 1 : std::max(std::min(2 * k.deg, 8), 16 / std::max(1, spans)); for (int i = k.deg; i < k.count(); ++i) { const double a = k.t[(size_t)i], b = k.t[(size_t)i + 1]; if (b > a) for (int j = 0; j < m; ++j) x.push_back(a + (b - a) * j / m); } x.push_back(k.hi()); return x; };
    gu = axis(s.ku); gv = axis(s.kv); for (double u : gu) for (double v : gv) g.push_back(s.evalB(u, v, nullptr)); const size_t W = gv.size(); for (size_t i = 0; i + 1 < gu.size(); ++i) for (size_t j = 0; j + 1 < W; ++j) step = std::max({step, dist(g[i * W + j], g[(i + 1) * W + j + 1]), dist(g[i * W + j + 1], g[(i + 1) * W + j])}); }
  // down from q to the least distance near by; at a side along the side. The distance never grows
  double settle(const P3& p, UV& q) const {
    const double lo[2] = {s.ku.lo(), s.kv.lo()}, hi[2] = {s.ku.hi(), s.kv.hi()}, T[2] = {s.periodU(), s.periodV()}; const bool shut[2] = {s.closedU, s.closedV}; double x[2] = {q.u, q.v}; P3 d[5]; P3 e = s.evalB(x[0], x[1], d) - p; double f = dot(e, e);
    for (int it = 0; it < 60; ++it) { const double g[2] = {dot(e, d[0]), dot(e, d[1])}, a = dot(d[0], d[0]), c = dot(d[1], d[1]), b = dot(d[0], d[1]); double h[3] = {a + dot(e, d[2]), b + dot(e, d[3]), c + dot(e, d[4])}; bool stay[2]; for (int k = 0; k < 2; ++k) stay[k] = !shut[k] && ((x[k] <= lo[k] && g[k] > 0) || (x[k] >= hi[k] && g[k] < 0)); double st[2] = {0, 0};
      if (!stay[0] && !stay[1]) { double D = h[0] * h[2] - h[1] * h[1]; if (!(h[0] > 0 && D > 1e-12 * a * c)) { h[0] = a * (1 + 1e-9) + 1e-300; h[1] = b; h[2] = c * (1 + 1e-9) + 1e-300; D = h[0] * h[2] - h[1] * h[1]; } if (!(D > 0)) break; st[0] = -(g[0] * h[2] - g[1] * h[1]) / D; st[1] = -(g[1] * h[0] - g[0] * h[1]) / D; }
      else for (int k = 0; k < 2; ++k) if (!stay[k]) { const double w = k ? h[2] : h[0], z = k ? c : a; st[k] = -g[k] / (w > 1e-9 * z ? w : z + 1e-300); }
      double k = std::min(1.0, 0.25 / std::max({std::fabs(st[0]) / T[0], std::fabs(st[1]) / T[1], 1e-300})); bool down = false; for (int half = 0; half < 40; ++half, k *= 0.5) { double y[2]; for (int i = 0; i < 2; ++i) { y[i] = x[i] + k * st[i]; if (!shut[i]) y[i] = std::min(std::max(y[i], lo[i]), hi[i]); } P3 n[5]; const P3 w = s.evalB(y[0], y[1], n) - p; const double v = dot(w, w); if (v <= f) { down = v < f || half > 0; const double moved = std::max(std::fabs(y[0] - x[0]) / T[0], std::fabs(y[1] - x[1]) / T[1]); x[0] = y[0]; x[1] = y[1]; e = w; f = v; for (int i = 0; i < 5; ++i) d[i] = n[i]; if (moved < 1e-15) down = false; break; } }
      if (!down) break; }
    q = {x[0], x[1]}; return std::sqrt(f); }
  // every place of a free form that is nearer than all places round it, as far as it may be nearer than `most` (which may fall while it is asked)
  template <class F> void feet(const P3& p, const double& most, F f) const {
    const int nu = (int)gu.size(), nv = (int)gv.size(); std::vector<std::pair<double, int>> l; std::vector<double> d(g.size()); for (size_t i = 0; i < g.size(); ++i) d[i] = dist(g[i], p); for (int i = 0; i < nu; ++i) for (int j = 0; j < nv; ++j) { const double x = d[(size_t)(i * nv + j)]; if (x - step > most) continue; bool least = true; for (int a = -1; a <= 1 && least; ++a) for (int b = -1; b <= 1; ++b) { const int k = i + a, m = j + b; if (k >= 0 && m >= 0 && k < nu && m < nv && d[(size_t)(k * nv + m)] < x) { least = false; break; } } if (least) l.push_back({x, i * nv + j}); }
    std::sort(l.begin(), l.end()); UV q = s.nearest(p); settle(p, q); f(q); for (const auto& x : l) { if (x.first - step > most) break; q = {gu[(size_t)(x.second / nv)], gv[(size_t)(x.second % nv)]}; settle(p, q); f(q); } }
  UV operator()(const P3& p) const {
    if (s.kind != Surf::BSpline) return s.nearest(p); const int nu = (int)gu.size(), nv = (int)gv.size(); static thread_local std::vector<double> d; d.resize(g.size()); double low = 1e300; for (size_t i = 0; i < g.size(); ++i) { d[i] = dist(g[i], p); low = std::min(low, d[i]); }
    UV best = s.nearest(p); double bd = settle(p, best); for (int i = 0; i < nu; ++i) for (int j = 0; j < nv; ++j) { const double x = d[(size_t)(i * nv + j)]; if (x > low + 0.6 * step || x - 0.6 * step > bd) continue; bool least = true; for (int a = -1; a <= 1 && least; ++a) for (int b = -1; b <= 1; ++b) { const int k = i + a, l = j + b; if (k >= 0 && l >= 0 && k < nu && l < nv && d[(size_t)(k * nv + l)] < x) { least = false; break; } } if (!least) continue; UV q{gu[(size_t)i], gv[(size_t)j]}; const double y = settle(p, q); if (y < bd * (1 - 1e-12)) { bd = y; best = q; } }
    return best; } };

struct Foot { UV q; P3 x, d; bool good = false, in = false, sure = false, deep = false, tight = false; double off = 0; };  // d: how x moves when the curve does. in: in the face or on its border; sure: truly inside; deep: by more than rounding; tight: in, or on the border but for rounding. good: the way there is square to the surface

struct Puller {
  const Solid& S; const int f; const Surf& s; Domain D; Nearest near; double tol, size; bool all;                                         // all: the whole surface, whatever was cut away
  Puller(const Solid& S_, int f_, double tol_, double size_, bool all_ = false) : S(S_), f(f_), s(S_.f[(size_t)f_].s), D(faceDomain(S_, f_)), near(s), tol(tol_), size(size_), all(all_) {}

  Foot at(const P3& p, const P3& v, const UV* hint) const {
    Foot r; r.q = hint ? s.nearest(p, hint) : near(p); if (hint && s.kind == Surf::BSpline) { const UV z = near(p); if (dist(s.evalB(z.u, z.v, nullptr), p) < dist(s.evalB(r.q.u, r.q.v, nullptr), p) - 1e-9 * size) r.q = z; }
    if (s.kind == Surf::BSpline) near.settle(p, r.q);  // (the search ends where the distance no longer falls much: the foot is known better)
    bool tip = false; if (s.kind == Surf::Cone) { const P3 l = s.f.local(p); const double h = std::hypot(l.x, l.y), c = std::cos(s.r2), k = std::sin(s.r2), v_ = ((h - s.r) * k + l.z * c) * c; tip = s.r + v_ * std::tan(s.r2) <= 0; if (!tip) { r.q.v = v_; r.q.u = h > 0 ? std::atan2(l.y, l.x) : hint ? hint->u : 0; if (hint) r.q.u += TWO_PI * std::round((hint->u - r.q.u) / TWO_PI); } else r.q.v = -s.r / std::tan(s.r2); }  // (the half with the face on it; beyond its tip the tip is nearest, and that is no foot)
    P3 d[5]; r.x = s.eval(r.q.u, r.q.v, d); const P3 e = p - r.x; r.off = norm(e); const double lu = norm(d[0]), lv = norm(d[1]); const double side = std::max(lu > 0 ? std::fabs(dot(e, d[0])) / lu : 0, lv > 0 ? std::fabs(dot(e, d[1])) / lv : 0); r.good = !tip && (s.kind != Surf::BSpline || side <= 1e-6 * r.off + 0.1 * tol);
    const double a = dot(d[0], d[0]) - dot(e, d[2]), b = dot(d[0], d[1]) - dot(e, d[3]), c = dot(d[1], d[1]) - dot(e, d[4]), g = dot(v, d[0]), h = dot(v, d[1]), K = a * c - b * b; r.d = std::fabs(K) > 1e-12 * lu * lu * lv * lv ? d[0] * ((g * c - h * b) / K) + d[1] * ((h * a - g * b) / K) : P3();
    r.in = r.good && (all || D.whereUV(r.q, r.x, 2 * tol) >= 0); r.sure = r.good && (all || D.whereUV(r.q, r.x, 0, nullptr, true) > 0); r.deep = r.sure && (all || D.whereUV(r.q, r.x, 0.2 * tol) > 0); r.tight = r.deep || (r.good && (all || D.whereUV(r.q, r.x, 1e-3 * tol) >= 0)); return r; }

  struct Stretch { double t0, t1; };
  // the stretches of a curve whose feet lie in the face. by > 0: and no farther from it than that
  std::vector<Stretch> walk(const Curve& c, double t0, double t1, double by = 0) const {
    std::vector<Stretch> out; const double L = t1 - t0; auto foot = [&](double t, const UV* h) { P3 v; const P3 p = c.eval(t, &v); Foot r = at(p, v, h); if (by > 0 && r.off > by) r.in = r.sure = r.deep = r.tight = false; return r; }; Box b; for (int i = 0; i <= 32; ++i) b.add(c.eval(t0 + L * i / 32)); const double big = 0.04 * std::min(size, std::max(b.size(), 1e-300)), least = std::min(1e-4 * size, 1e-3 * std::max(b.size(), 1e-300));
    double t = t0, h = L / 64; Foot a = foot(t, nullptr); bool on = a.in; double from = t0;
    auto edge = [&](double x, double y, const Foot& fx) { UV q = fx.q; for (int it = 0; it < 60 && std::fabs(y - x) > 1e-15 * L; ++it) { const double m = 0.5 * (x + y); const Foot z = foot(m, &q); if (z.in == fx.in && dist(z.x, fx.x) <= 4 * big) { x = m; q = z.q; } else y = m; } return x; };  // the last place that is like x
    auto trim = [&](double x, double dir, double lim) {  // from the edge of the band round the border to the border itself
      double w = 1e-12 * L, along = x; bool got = false; const P3 p = foot(x, nullptr).x; auto half = [&](double lo, double hi, bool Foot::*is) { for (int k = 0; k < 60 && std::fabs(hi - lo) > 1e-15 * L; ++k) { const double m = 0.5 * (lo + hi); (foot(m, nullptr).*is ? hi : lo) = m; } return hi; };
      for (int i = 0; i < 40; ++i, w *= 2) { const double y = x + dir * w; if ((y - lim) * dir > 0) break; const Foot z = foot(y, nullptr); if (dist(z.x, p) > 1e3 * tol) break; if (z.deep) return half(x, y, &Foot::sure); if (z.tight && !got) { got = true; along = half(x, y, &Foot::tight); } } return along; };
    // an end at which the nearest place changes over: so far in that the search gives the near side of it
    auto firm = [&](double x, double dir) { double w = 0; for (int i = 0; i < 30; ++i, w = i == 1 ? 1e-14 * L : 2 * w) { const double y = x + dir * w; const Foot z = foot(y, nullptr); if (z.in && dist(z.x, foot(y + dir * std::max(w, 1e-14 * L), nullptr).x) <= 1e3 * tol) return y; } return x; };
    auto put = [&](double x, double y) { if (x > t0) x = firm(x, 1); if (y < t1) y = firm(y, -1); if (!(y > x)) return; if (!all && x > t0) x = trim(x, 1, y); if (!all && y < t1) y = trim(y, -1, x); if (y - x > 1e-9 * L && dist(c.eval(x), c.eval(y)) + dist(c.eval(x), c.eval(0.5 * (x + y))) > 4 * tol) out.push_back({x, y}); };
    for (int n = 0; t < t1; ++n) { if (n > 200000) throw FastError("budget", "a curve of too many steps");
      double room = big; if (!all && !D.loops.empty() && a.good) room = std::min(big, std::max(least, 0.7 * D.clearance(D.xyOf(a.q)))); double e = std::min(t1, t + h); if (s.kind == Surf::Cone) { const double tip = dist(a.x, s.f.at(0, 0, -s.r / std::tan(s.r2))); room = std::min(room, std::max(least, 0.5 * tip)); if (tip < 0.02 * size) e = std::min(e, t + L / 4096); }  // (by the tip a stretch without a foot is short in space, not along the curve)
      Foot z = foot(e, &a.q); double w = dist(a.x, z.x); int cut = 0; while ((w > room || z.in != a.in) && e - t > 1e-7 * L && w > least && cut < 60) { e = t + 0.5 * (e - t); z = foot(e, &a.q); w = dist(a.x, z.x); ++cut; }
      const bool jump = w > 4 * big || (w > least && e - t <= 2e-7 * L && w > 1e3 * dist(c.eval(t), c.eval(e)));
      if (jump) { const double x = edge(t, e, a); if (on) put(from, x); Foot y = foot(std::min(e, x + 1e-13 * L), nullptr); on = z.in; from = e; { double lo = x, hi = e; for (int it = 0; it < 60 && hi - lo > 1e-15 * L; ++it) { const double m = 0.5 * (lo + hi); (dist(foot(m, &z.q).x, z.x) <= 2 * big && foot(m, &z.q).in == z.in ? hi : lo) = m; } from = hi; } (void)y; }
      else if (z.in != a.in) { const double x = edge(t, e, a); if (on) put(from, x); else from = edge(e, t, z); on = z.in; }
      t = e; a = z; h = cut ? std::max(1e-9 * L, 1.2 * (e - t + h) * std::pow(0.5, cut)) : std::min(L / 16, 1.6 * h); if (cut) h = std::max(h, 1e-7 * L); }
    if (on) put(from, t1); return out; }

  // the pull of a stretch: one curve, or several where it all but stops and turns back (a cusp)
  Path pulledAll(const Curve& c, double t0, double t1, double eps, bool closed) const {
    std::vector<double> cut; if (s.kind != Surf::Plane) { const int n = 256; std::vector<double> v; auto speed = [&](double t) { P3 g; const P3 p = c.eval(t, &g); return norm(at(p, g, nullptr).d); }; for (int i = 0; i <= n; ++i) v.push_back(speed(t0 + (t1 - t0) * i / n)); std::vector<double> w = v; std::nth_element(w.begin(), w.begin() + n / 2, w.end()); const double usual = w[(size_t)n / 2];
      for (int i = 1; i < n; ++i) { if (v[(size_t)i] > v[(size_t)i - 1] || v[(size_t)i] > v[(size_t)i + 1] || v[(size_t)i] > 0.3 * usual) continue; double a = t0 + (t1 - t0) * (i - 1) / n, b = t0 + (t1 - t0) * (i + 1) / n; for (int it = 0; it < 60; ++it) { const double x = a + 0.382 * (b - a), y = a + 0.618 * (b - a); if (speed(x) < speed(y)) b = y; else a = x; } if (speed(0.5 * (a + b)) < 0.1 * usual) cut.push_back(0.5 * (a + b)); } }
    if (cut.empty()) return {pulled(c, t0, t1, eps, closed)}; cut.push_back(t1); Path r; double a = t0; for (double b : cut) { if (b - a > 1e-7 * (t1 - t0)) r.push_back(pulled(c, a, b, eps, false)); a = b; } return r; }

  Strand pulled(const Curve& c, double t0, double t1, double eps, bool closed) const {
    if (s.kind == Surf::Plane) { const fmeet::Look L(s.f.o, s.f.z, s.f.z); Curve q; double a = t0, b = t1; if (c.kind != Curve::Chain && fmeet::seen(c, a, b, L, q, 0.01 * tol)) return strandOf(q, a, b); }
    UV hint; bool have = false; double last = t0; const CurveAt at_ = [&](double t, P3& p, P3& d) { P3 v; const P3 x = c.eval(t, &v); if (c.kind == Curve::Chain) fmeet::onChain(c, t, t0, t1, p, v); const Foot r = at(x, v, have && std::fabs(t - last) < 0.2 * (t1 - t0) ? &hint : nullptr); hint = r.q; have = true; last = t; p = r.x; d = r.d; if (!(norm(d) > 1e-9 * norm(v))) { const double h = 1e-5 * (t1 - t0), a = std::max(t0, t - h), b = std::min(t1, t + h); d = at(c.eval(b), v, nullptr).x - at(c.eval(a), v, nullptr).x; } const double l = norm(d); if (!(l > 0)) return false; d = d * (1 / l); return std::isfinite(dot(p, p)); };
    std::vector<double> b; curveBreaks(c, t0, t1, b, 0.5); if (b.size() > 400) { std::vector<double> z; for (size_t i = 0; i < b.size(); i += (b.size() + 399) / 400) z.push_back(b[i]); if (z.back() < t1) z.push_back(t1); b = z; } while (b.size() < 7) { std::vector<double> z; for (size_t i = 0; i + 1 < b.size(); ++i) { z.push_back(b[i]); z.push_back(0.5 * (b[i] + b[i + 1])); } z.push_back(b.back()); b = z; }
    { std::vector<P3> p; const int n = 24; for (int i = 0; i <= n; ++i) { P3 x, d; if (!at_(t0 + (t1 - t0) * i / n, x, d)) break; p.push_back(x); } double len = 0; for (const P3& x : p) len = std::max(len, dist(x, p[0])); if (p.size() == 25 && len <= 4 * tol) throw FastError("miss", "the curve is pulled together to a point"); Strand g; if (p.size() == 25 && fmeet::asLineOrArc(p, closed, 0.3 * eps, g)) return g; }
    Curve q; if (fmeet::splineThrough(at_, b, closed, eps, q)) return strandOf(q, q.k.lo(), q.k.hi()); if (fitCurve(at_, b, eps, q)) return strandOf(q, q.k.lo(), q.k.hi()); throw FastError("budget", "the pulled curve is not smooth enough to be written down"); }
};

inline double sizeOf(const Solid& S) { return fmeet::boxOfAll(S).size(); }
inline double tolOf(const Solid& S, const PullOptions& o, double size) { return o.tol > 0 ? o.tol : S.tol > 0 ? S.tol : 1e-7 * size; }

// the stretches of a path in a face, one after the other as paths; as: what is made of a stretch
template <class F> std::vector<Path> stretches(const Path& path, const Puller& P, double near, F as) {
  std::vector<Path> out; bool running = false; const size_t n = path.size(); bool whole = true; for (const Strand& s : path) { std::vector<Puller::Stretch> l = P.walk(s.c, s.t0, s.t1, near); if (s.rev) std::reverse(l.begin(), l.end()); const double e = 1e-9 * (s.t1 - s.t0); bool to = false; if (l.size() != 1 || l[0].t0 > s.t0 + e || l[0].t1 < s.t1 - e) whole = false;
    for (const auto& x : l) { const bool first = s.rev ? x.t1 >= s.t1 - e : x.t0 <= s.t0 + e, last = s.rev ? x.t0 <= s.t0 + e : x.t1 >= s.t1 - e; Path g = as(s, x.t0, x.t1, n == 1 && first && last); if (g.empty()) continue; if (s.rev) g = fsweep::backwards(g); if (first && running && dist(fsweep::last(out.back().back()), fsweep::first(g[0])) <= 10 * P.tol) out.back().insert(out.back().end(), g.begin(), g.end()); else out.push_back(g); if (last) to = true; } running = to; }
  // begun in the middle of a stretch of a closed path
  if (!whole && out.size() > 1 && dist(fsweep::first(path[0]), fsweep::last(path.back())) <= 10 * P.tol && dist(fsweep::last(out.back().back()), fsweep::first(out[0][0])) <= 10 * P.tol) { out.back().insert(out.back().end(), out[0].begin(), out[0].end()); out[0] = std::move(out.back()); out.pop_back(); }
  return out; }

}  // namespace fpull

inline std::vector<Path> pullWire(const Path& path, const Solid& S, int face, const PullOptions& opt = {}) {
  using namespace fpull; if (path.empty()) throw FastError("input", "no curve is given"); if (face < 0 || face >= (int)S.f.size()) throw FastError("input", "no such face"); const double size = std::max(sizeOf(S), 1e-300), tol = tolOf(S, opt, size), eps = opt.eps > 0 ? opt.eps : tol; const Puller P(S, face, tol, size);
  return stretches(path, P, 0, [&](const Strand& s, double a, double b, bool all) { return P.pulledAll(s.c, a, b, eps, all && wireClosed(path) && fsweep::angle(fsweep::way(s, true), fsweep::way(s, false)) < 1e-6); }); }

inline Path curveOnFace(const Solid& S, int face, std::vector<P3> p, bool closed = false, const PullOptions& opt = {}) {
  using namespace fpull; if (face < 0 || face >= (int)S.f.size()) throw FastError("input", "no such face"); const double size = std::max(sizeOf(S), 1e-300), tol = tolOf(S, opt, size), eps = opt.eps > 0 ? opt.eps : tol; const Puller P(S, face, tol, size, true);
  for (P3& x : p) { const Foot r = P.at(x, P3(), nullptr); if (r.off > 1e-3 * size) throw FastError("input", "a point does not lie on the face"); x = r.x; } if (closed && p.size() > 1 && dist(p[0], p.back()) <= tol) p.pop_back();
  // where the surface turns a good deal between two points, a point of it half way: the curve through them would cut deep into it
  const Path w = interpPath(p, closed); if (P.s.kind == Surf::Plane) return w; const Strand& s = w[0]; const auto l = P.walk(s.c, s.t0, s.t1); if (l.size() != 1 || l[0].t0 > s.t0 || l[0].t1 < s.t1) throw FastError("far", "the points are too far apart for a curve on this surface: more of them are needed"); return P.pulledAll(s.c, s.t0, s.t1, eps, closed); }

inline WireMeet wireMeets(const Path& path, const Solid& S, const PullOptions& opt = {}) {
  using namespace fpull; WireMeet R; if (S.f.empty() || path.empty()) return R; const double size = std::max(sizeOf(S), 1e-300), tol = tolOf(S, opt, size); std::vector<Path> on;
  for (int f = 0; f < (int)S.f.size(); ++f) { const Domain D = faceDomain(S, f); Patch P; P.s = &S.f[(size_t)f].s; P.box = faceBox(S, f); P.box.grow(2 * tol); patchRange(D, P); bool runs = false;
    for (const Strand& s : path) { Box b = curveBox(s.c, s.t0, s.t1); b.grow(2 * tol); if (!b.meets(P.box)) continue; const CurveHits H = curveSurf(s.c, s.t0, s.t1, P, tol); if (H.on) runs = true; for (const CurveHit& h : H.h) if (D.where(h.p, 1.5 * tol) >= 0) R.p.push_back(h.p); for (double t : {s.t0, s.t1}) { const P3 p = s.c.eval(t); const UV q = P.s->nearest(p); if (dist(P.s->eval(q.u, q.v), p) <= tol && D.where(p, 1.5 * tol) >= 0) R.p.push_back(p); } }
    if (runs) { const Puller Q(S, f, tol, size); for (Path& w : stretches(path, Q, 2 * tol, [&](const Strand& s, double a, double b, bool) { return Path{strandOf(s.c, a, b)}; })) on.push_back(std::move(w)); } }
  // along an edge it runs in both faces: once
  for (Path& w : on) { bool dup = false; for (const Path& o : R.w) { bool in = true; for (const Strand& s : w) for (double k : {0.02, 0.3, 0.5, 0.98}) if (fsweep::nearTo(o, s.c.eval(s.t0 + k * (s.t1 - s.t0))).d > 10 * tol) in = false; if (in) dup = true; } if (!dup) R.w.push_back(std::move(w)); } R.w = joinWires(R.w, 10 * tol);
  std::vector<P3> p; for (const P3& x : R.p) { bool dup = false; for (const P3& y : p) if (dist(x, y) <= 10 * tol) dup = true; for (const Path& w : R.w) if (!dup && fsweep::nearTo(w, x).d <= 10 * tol) dup = true; if (!dup) p.push_back(x); } R.p = p; return R; }

inline std::vector<P3> projectPoint(const Solid& S, const P3& p, const P3& d) {
  if (!(norm(d) > 0)) throw FastError("input", "a direction is needed"); if (S.f.empty()) return {}; const P3 u = unit(d); const Box b = fmeet::boxOfAll(S); const P3 c = (b.lo + b.hi) * 0.5, q = p + u * dot(c - p, u); const double r = b.size(); const WireMeet M = wireMeets(linePath({q - u * r, q + u * r}), S); std::vector<P3> l = M.p; for (const Path& w : M.w) { l.push_back(fsweep::first(w[0])); l.push_back(fsweep::last(w.back())); } return l; }
// false: the nearest place of the surface lies beside the face
inline bool pullPoint(const Solid& S, int face, const P3& p, P3& out) { if (face < 0 || face >= (int)S.f.size()) throw FastError("input", "no such face"); const double size = std::max(fpull::sizeOf(S), 1e-300); const fpull::Puller P(S, face, fpull::tolOf(S, {}, size), size); const fpull::Foot r = P.at(p, P3(), nullptr); out = r.x; return r.in; }

}  // namespace fb
