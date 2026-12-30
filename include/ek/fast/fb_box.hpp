// fast/fb_box.hpp — how far a shape goes in a direction, and the box round it, true to rounding (Rhino: BoundingBox; the sizes the app shows).
//
//   Extent   farthest(S | path | curve, t0, t1, d)   the greatest height along d (of length 1), and a place that has it
//   Box      exactBox(S | path)                      the box square to the axes;  exactBox(S | path, frame): square to the axes of the frame, told in it
//
// Heights are greatest on an edge, where the normal of a face looks along d, on a crease of a free form or at a tip. Lines, circles, balls, rings:
// formulas. B-splines: Bezier pieces, halved, the highest hull first. A piece is done with when its hull is no higher than what was found, when the
// height goes one way only all over it, or when it lies beside the face. So `off`, how much higher it may be than told, is known: 1e-10 of the size,
// and more only where a piece of the surface all but lies in a plane square to d and is not flat.
// Refused (FastError): input: nothing there.
#pragma once
#include "fb_iso.hpp"
#include <queue>

namespace fb {

struct Extent { double h = -1e300, off = 0; P3 p; void take(double x, const P3& q) { if (x > h) { h = x; p = q; } } void take(const Extent& o) { off = std::max(off, o.off); take(o.h, o.p); } };

namespace fbox {
// a Bezier piece of a surface (nv = 1: of a curve): heights times weights, and weights
struct Cell { int nu = 1, nv = 1; std::vector<double> n, w; double u0 = 0, u1 = 1, v0 = 0, v1 = 1, top = 0; void hull() { top = -1e300; for (size_t i = 0; i < n.size(); ++i) top = std::max(top, n[i] / w[i]); }
  // may the slope along u (v) be 0 somewhere in it?
  bool turns(bool alongV) const { const int m = alongV ? nv : nu, o = alongV ? nu : nv; if (m < 2) return true; double mid = 0; { double a = 1e300, b = -1e300; for (size_t i = 0; i < n.size(); ++i) { a = std::min(a, n[i] / w[i]); b = std::max(b, n[i] / w[i]); } mid = 0.5 * (a + b); } double big = 0, dw = 0, lo = 1e300, hi = -1e300, w0 = 1e300, w1 = 0; for (size_t i = 0; i < n.size(); ++i) { big = std::max(big, std::fabs(n[i] - mid * w[i])); w0 = std::min(w0, w[i]); w1 = std::max(w1, w[i]); }
    for (int j = 0; j < o; ++j) for (int i = 0; i + 1 < m; ++i) { const size_t a = (size_t)(alongV ? j * nv + i : i * nv + j), b = (size_t)(alongV ? j * nv + i + 1 : (i + 1) * nv + j); const double x = (n[b] - mid * w[b]) - (n[a] - mid * w[a]); lo = std::min(lo, x); hi = std::max(hi, x); dw = std::max(dw, std::fabs(w[b] - w[a])); } const double e = big * dw; (void)w1; return !(lo * w0 > e || hi * w0 < -e); }
  double bend(bool alongV) const { const int m = alongV ? nv : nu, o = alongV ? nu : nv; double r = 0; for (int j = 0; j < o; ++j) for (int i = 0; i + 1 < m; ++i) { auto h = [&](int k) { const size_t a = (size_t)(alongV ? j * nv + k : k * nv + j); return n[a] / w[a]; }; if (i + 2 < m) r = std::max(r, std::fabs(h(i + 2) - 2 * h(i + 1) + h(i))); } return r; }
  void halves(bool alongV, Cell& a, Cell& b) const { a = b = *this; const int m = alongV ? nv : nu, o = alongV ? nu : nv; for (int k = 0; k < 2; ++k) for (int j = 0; j < o; ++j) { double t[26]; const std::vector<double>& s = k ? w : n; std::vector<double>&x = k ? a.w : a.n, &y = k ? b.w : b.n; auto id = [&](int i) { return (size_t)(alongV ? j * nv + i : i * nv + j); }; for (int i = 0; i < m; ++i) t[i] = s[id(i)]; for (int r = 0; r < m; ++r) { x[id(r)] = t[0]; y[id(m - 1 - r)] = t[m - 1 - r]; for (int i = 0; i + 1 < m - r; ++i) t[i] = 0.5 * (t[i] + t[i + 1]); } } if (alongV) a.v1 = b.v0 = 0.5 * (v0 + v1); else a.u1 = b.u0 = 0.5 * (u0 + u1); a.hull(); b.hull(); } };
inline nurbs::Net pieces(const nurbs::Net& n) { nurbs::Space s = nurbs::spaceOf(nurbs::clampedNet(n)); for (int& m : s.m) m = std::max(m, s.deg); s.round = false; return nurbs::onto(nurbs::clampedNet(n), s); }
inline std::vector<double> marks(const Knots& k) { std::vector<double> r; for (int i = k.deg; i <= k.count(); ++i) if (r.empty() || k.t[(size_t)i] > r.back()) r.push_back(k.t[(size_t)i]); return r; }

// the highest place of the pieces. at: the point and its two slopes; in: is it there (0 no, 1 yes)?; out: is none of the piece there?
template <class At, class In, class Out> void highest(std::vector<Cell>& c, const P3& d, double size, Extent& best, At at, In in, Out out) {
  const double eps = 1e-10 * size; auto less = [](const Cell& a, const Cell& b) { return a.top < b.top; }; std::priority_queue<Cell, std::vector<Cell>, decltype(less)> q(less); for (Cell& x : c) if (x.top > best.h + eps) q.push(std::move(x)); int n = 0;
  while (!q.empty()) { const Cell x = q.top(); q.pop(); if (x.top <= best.h + eps) break; if (!x.turns(false) || (x.nv > 1 && !x.turns(true)) || out(x)) continue; if (++n > 30000) { best.off = std::max(best.off, x.top - best.h); break; }
    // straight to the top from the middle
    double u = 0.5 * (x.u0 + x.u1), v = 0.5 * (x.v0 + x.v1); for (int it = 0; it < 8; ++it) { P3 e[5]; const P3 p = at(u, v, e); const double h = dot(p, d); if (h > best.h && in(u, v, p)) best.take(h, p); const double g = dot(e[0], d), k = x.nv > 1 ? dot(e[1], d) : 0, a = dot(e[2], d), b = x.nv > 1 ? dot(e[3], d) : 0, f = x.nv > 1 ? dot(e[4], d) : 0; double du, dv = 0; if (x.nv > 1) { const double D = a * f - b * b; if (!(std::fabs(D) > 1e-14 * (std::fabs(a * f) + b * b)) || !(a < 0)) break; du = -(g * f - k * b) / D; dv = -(a * k - b * g) / D; } else { if (!(a < 0)) break; du = -g / a; } const double U = u + du, V = v + dv, su = 2 * (x.u1 - x.u0), sv = 2 * (x.v1 - x.v0); if (U < x.u0 - su || U > x.u1 + su || V < x.v0 - sv || V > x.v1 + sv) break; u = U; v = V; if (std::fabs(du) < 1e-13 * su && std::fabs(dv) <= 1e-13 * sv) break; }
    if (x.top <= best.h + eps) continue; const double a = x.nu > 1 ? x.bend(false) : -1, b = x.nv > 1 ? x.bend(true) : -1; bool alongV = b > a; if (a <= eps && b <= eps) alongV = x.nv > 1 && (x.nu < 2 || (n & 1)); Cell l, r; x.halves(alongV, l, r); if (l.top > best.h + eps) q.push(std::move(l)); if (r.top > best.h + eps) q.push(std::move(r)); } }
inline double tall(const std::vector<P3>& p, const P3& d) { double h = -1e300; for (const P3& x : p) h = std::max(h, dot(x, d)); return h; }
}  // namespace fbox

// best: what is known already (nothing lower is looked for)
inline void farthest(const Curve& c, double t0, double t1, const P3& d, Extent& best) {
  using namespace fbox; for (double t : {t0, t1}) { const P3 p = c.eval(t); best.take(dot(p, d), p); } if (c.kind == Curve::Line) return;
  if (c.kind == Curve::Circle || c.kind == Curve::Ellipse) { double t = std::atan2((c.kind == Curve::Circle ? c.r : c.r2) * dot(c.f.y, d), c.r * dot(c.f.x, d)); t += TWO_PI * std::ceil((t0 - t) / TWO_PI); if (t < t1) { const P3 p = c.eval(t); best.take(dot(p, d), p); } return; }
  if (c.kind == Curve::Chain) { std::vector<double> t, h; const int m = (int)std::ceil((t1 - t0) * 4); for (int i = 0; i <= m; ++i) { t.push_back(t0 + (t1 - t0) * i / m); h.push_back(dot(c.eval(t.back()), d)); } double top = *std::max_element(h.begin(), h.end()), step = 0; for (size_t i = 0; i + 1 < h.size(); ++i) step = std::max(step, std::fabs(h[i + 1] - h[i])); for (size_t i = 0; i < t.size(); ++i) { if (h[i] < top - 0.5 * step || (i && h[i - 1] > h[i]) || (i + 1 < t.size() && h[i + 1] > h[i])) continue; double a = t[i ? i - 1 : 0], b = t[std::min(i + 1, t.size() - 1)]; for (int k = 0; k < 50; ++k) { const double x = a + 0.382 * (b - a), y = a + 0.618 * (b - a); if (dot(c.eval(x), d) > dot(c.eval(y), d)) b = y; else a = x; } for (double x : {t[i], 0.5 * (a + b)}) { const P3 p = c.eval(x); best.take(dot(p, d), p); } } return; }
  if (tall(c.cp, d) <= best.h) return; Box b; for (const P3& p : c.cp) b.add(p); const nurbs::Net n = pieces(nurbs::netOf(c)); const std::vector<double> m = marks(n.k); const int g = n.k.deg; std::vector<Cell> l;
  for (size_t i = 0; i + 1 < m.size(); ++i) { if (m[i + 1] <= t0 || m[i] >= t1) continue; Cell x; x.nu = g + 1; x.u0 = m[i]; x.u1 = m[i + 1]; for (int k = 0; k <= g; ++k) { const nurbs::P4& p = n.c[i * (size_t)g + (size_t)k]; x.n.push_back(p[0] * d.x + p[1] * d.y + p[2] * d.z); x.w.push_back(p[3]); } x.hull(); l.push_back(std::move(x)); if (m[i] > t0) { const P3 p = c.eval(m[i]); best.take(dot(p, d), p); } }
  highest(l, d, b.size(), best, [&](double u, double, P3* e) { P3 a, z; const double h = 1e-5 * (c.k.hi() - c.k.lo()); const P3 p = c.eval(u, e); const double u0 = std::max(u - h, c.k.lo()), u1 = std::min(u + h, c.k.hi()); c.eval(u0, &a); c.eval(u1, &z); e[2] = (z - a) * (1 / (u1 - u0)); return p; }, [&](double u, double, const P3&) { return u >= t0 && u <= t1; }, [&](const Cell& x) { return x.u1 < t0 || x.u0 > t1; }); }

namespace fbox {
// a solid made ready: a free form is cut into its pieces once for all directions
struct Ready { const Solid& S; std::vector<std::unique_ptr<fiso::Ready>> f; std::vector<std::unique_ptr<Surf>> z; std::vector<std::vector<Path>> crease; std::vector<char> done; explicit Ready(const Solid& s) : S(s), f(s.f.size()), z(s.f.size()), crease(s.f.size()), done(s.f.size(), 0) {}
  const fiso::Ready& face(size_t i) { if (!f[i]) f[i].reset(new fiso::Ready(S, (int)i)); return *f[i]; }
  const Surf& cut(size_t i) { if (!z[i]) z[i].reset(new Surf(nurbs::along(nurbs::along(S.f[i].s, 0, pieces), 1, pieces))); return *z[i]; }
  const std::vector<Path>& creases(size_t i) { if (!done[i]) { done[i] = 1; const Surf& s = S.f[i].s; for (int dir = 0; dir < 2; ++dir) { const Knots& k = dir ? s.ku : s.kv; const std::vector<double> m = marks(k); for (size_t j = 1; j + 1 < m.size(); ++j) if (std::count(k.t.begin(), k.t.end(), m[j]) >= k.deg) for (Path& w : fiso::rangeOf(face(i), 1 - dir).lo <= m[j] ? isoLines(S, (int)i, dir, m[j]) : std::vector<Path>()) crease[i].push_back(std::move(w)); } } return crease[i]; }

  Extent top(const P3& d) {
    Extent best; if (S.f.empty()) throw FastError("input", "nothing is there"); std::vector<char> used(S.e.size(), 0); for (const Face& g : S.f) for (const Ring& r : g.rings) for (const Half& h : r.h) used[(size_t)h.e] = 1; std::vector<size_t> later; for (size_t e = 0; e < S.e.size(); ++e) if (used[e]) { const Edge& E = S.e[e]; for (double t : {E.t0, E.t1}) { const P3 p = E.c.eval(t); best.take(dot(p, d), p); } later.push_back(e); } for (size_t e : later) farthest(S.e[e].c, S.e[e].t0, S.e[e].t1, d, best);
    for (size_t i = 0; i < S.f.size(); ++i) { const Surf& s = S.f[i].s; if (s.kind == Surf::Plane || s.kind == Surf::Cylinder) continue; auto offer = [&](const P3& p) { if (dot(p, d) > best.h && (face(i).D.loops.empty() || face(i).D.where(p, 0) > 0)) best.take(dot(p, d), p); };
      if (s.kind == Surf::Sphere) { offer(s.f.o + d * s.r); continue; } if (s.kind == Surf::Torus) { P3 e = d - s.f.z * dot(d, s.f.z); e = norm(e) > 1e-12 ? unit(e) : s.f.x; offer(s.f.o + e * s.r + d * s.r2); offer(s.f.o + e * s.r - d * s.r2); continue; }
      if (s.kind == Surf::Cone) { const double v = -s.r / std::tan(s.r2); const P3 p = s.f.at(0, 0, v); if (dot(p, d) > best.h) { const Patch& P = face(i).P; if (P.wrapU && std::min(std::fabs(P.lo.v - v), std::fabs(P.hi.v - v)) <= 1e-9 * (P.hi.v - P.lo.v)) best.take(dot(p, d), p); } continue; }
      if (tall(s.cp, d) <= best.h) continue; const fiso::Ready& R = face(i); const Domain& D = R.D; auto in = [&](double u, double v, const P3& p) { if (!s.closedU && (u < s.ku.lo() || u > s.ku.hi())) return false; if (!s.closedV && (v < s.kv.lo() || v > s.kv.hi())) return false; return D.loops.empty() || D.whereUV({u, v}, p, 0) > 0; };
      const Surf& z = cut(i); Box b; for (const P3& p : s.cp) b.add(p); const std::vector<double> mu = marks(z.ku), mv = marks(z.kv); const size_t nv = (size_t)z.kv.count(), p = (size_t)z.ku.deg, q = (size_t)z.kv.deg; std::vector<Cell> l;
      // the creases (knots as many as the degree: a kink may be there), as curves of their own: in the Bezier pieces a crease is a row of the net
      bool lost = false; for (int dir = 0; dir < 2; ++dir) { const Knots& k = dir ? s.ku : s.kv; const std::vector<double> m = marks(k); const std::vector<double>& along = dir ? mv : mu, &at = dir ? mu : mv; const size_t g = dir ? q : p;  // dir 0: v = m[j], along u; 1: u = m[j], along v
        for (size_t j = 1; j + 1 < m.size(); ++j) { if (std::count(k.t.begin(), k.t.end(), m[j]) < k.deg) continue; const size_t r = (size_t)(std::lower_bound(at.begin(), at.end(), m[j]) - at.begin()); if (r >= at.size() || at[r] != m[j]) { lost = true; continue; } const double c = m[j]; std::vector<Cell> e;
          for (size_t a = 0; a + 1 < along.size(); ++a) { Cell x; x.nu = (int)g + 1; x.u0 = along[a]; x.u1 = along[a + 1]; for (size_t h = 0; h <= g; ++h) { const size_t o = dir ? (r * p) * nv + a * q + h : (a * p + h) * nv + r * q; const double w = z.w.empty() ? 1 : z.w[o]; x.n.push_back(dot(z.cp[o], d) * w); x.w.push_back(w); } x.hull(); if (x.top > best.h) e.push_back(std::move(x)); }
          auto uv = [&](double t, double& u, double& v) { u = dir ? c : t; v = dir ? t : c; if (!s.closedU) u = std::min(std::max(u, s.ku.lo()), s.ku.hi()); if (!s.closedV) v = std::min(std::max(v, s.kv.lo()), s.kv.hi()); };
          highest(e, d, b.size(), best, [&](double t, double, P3* x) { double u, v; uv(t, u, v); P3 y[5]; const P3 o = s.eval(u, v, y); x[0] = y[dir ? 1 : 0]; x[2] = y[dir ? 4 : 2]; return o; }, [&](double t, double, const P3& o) { return in(dir ? c : t, dir ? t : c, o); },
            [&](const Cell& x) { if (D.loops.empty()) return false; double u, v; uv(0.5 * (x.u0 + x.u1), u, v); const P3 o = s.eval(u, v); if (D.whereUV({u, v}, o, 0) >= 0) return false; double R = 0; for (double t : {x.u0, x.u1}) { double a, w; uv(t, a, w); R = std::max(R, dist(o, s.eval(a, w))); } return D.clearance(D.xyOf({u, v})) > 1.5 * R; }); } }
      if (lost) for (const Path& w : creases(i)) for (const Strand& x : w) farthest(x.c, x.t0, x.t1, d, best);  // (a crease not found among the pieces: as curves cut out of the face)
      for (size_t a = 0; a + 1 < mu.size(); ++a) for (size_t c = 0; c + 1 < mv.size(); ++c) { double t = -1e300; for (size_t x = 0; x <= p; ++x) for (size_t y = 0; y <= q; ++y) t = std::max(t, dot(z.cp[(a * p + x) * nv + c * q + y], d)); if (t <= best.h) continue; Cell g; g.nu = (int)p + 1; g.nv = (int)q + 1; g.u0 = mu[a]; g.u1 = mu[a + 1]; g.v0 = mv[c]; g.v1 = mv[c + 1]; for (size_t x = 0; x <= p; ++x) for (size_t y = 0; y <= q; ++y) { const size_t o = (a * p + x) * nv + c * q + y; const double w = z.w.empty() ? 1 : z.w[o]; g.n.push_back(dot(z.cp[o], d) * w); g.w.push_back(w); } g.top = t; for (size_t x : {(size_t)0, p}) for (size_t y : {(size_t)0, q}) { const P3 k = z.cp[(a * p + x) * nv + c * q + y]; if (dot(k, d) > best.h && in(x ? g.u1 : g.u0, y ? g.v1 : g.v0, k)) best.take(dot(k, d), k); } l.push_back(std::move(g)); }
      highest(l, d, b.size(), best, [&](double u, double v, P3* e) { if (!s.closedU) u = std::min(std::max(u, s.ku.lo()), s.ku.hi()); if (!s.closedV) v = std::min(std::max(v, s.kv.lo()), s.kv.hi()); return s.eval(u, v, e); }, in,
        [&](const Cell& x) { if (D.loops.empty()) return false; const UV m{0.5 * (x.u0 + x.u1), 0.5 * (x.v0 + x.v1)}; const P3 c = s.eval(m.u, m.v); if (D.whereUV(m, c, 0) >= 0) return false; double r = 0; for (double u : {x.u0, x.u1}) for (double v : {x.v0, x.v1}) r = std::max(r, dist(c, s.eval(u, v))); return D.clearance(D.xyOf(m)) > 1.5 * r; }); }
    return best; } };
template <class Top> Box boxBy(const Frame* f, Top top) { const P3 a[3] = {f ? f->x : P3{1, 0, 0}, f ? f->y : P3{0, 1, 0}, f ? f->z : P3{0, 0, 1}}; double lo[3], hi[3]; for (int k = 0; k < 3; ++k) { const double o = f ? dot(f->o, a[k]) : 0; hi[k] = top(a[k]) - o; lo[k] = -top(a[k] * -1) - o; } Box b; b.add({lo[0], lo[1], lo[2]}); b.add({hi[0], hi[1], hi[2]}); return b; }
}  // namespace fbox

inline Extent farthest(const Solid& S, const P3& d) { fbox::Ready R(S); return R.top(unit(d)); }
inline Extent farthest(const Path& w, const P3& d) { if (w.empty()) throw FastError("input", "nothing is there"); Extent e; for (const Strand& s : w) farthest(s.c, s.t0, s.t1, unit(d), e); return e; }
inline Box exactBox(const Solid& S) { fbox::Ready R(S); return fbox::boxBy(nullptr, [&](const P3& d) { return R.top(d).h; }); }
inline Box exactBox(const Solid& S, const Frame& f) { fbox::Ready R(S); return fbox::boxBy(&f, [&](const P3& d) { return R.top(d).h; }); }
inline Box exactBox(const Path& w) { return fbox::boxBy(nullptr, [&](const P3& d) { return farthest(w, d).h; }); }
inline Box exactBox(const Path& w, const Frame& f) { return fbox::boxBy(&f, [&](const P3& d) { return farthest(w, d).h; }); }

}  // namespace fb
