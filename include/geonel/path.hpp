// fast/fb_path.hpp - what a path is (curves one after the other) and how it is made ready to work with: circlePath, linePath, outlinePath, splinePath; fsweep::first, last, way, jet, splineOf, clean, Rail (by its length), planeOf, nearTo, startAt.
// Out of fb_sweep.hpp, so that a sweep can look at its section with what is made of paths (fb_outline.hpp).
#pragma once
#include "fb_check.hpp"
#include "fb_fit.hpp"
#include "fb_make.hpp"
#include "fb_ssi.hpp"
#include "fb_step_in.hpp"

namespace fb {

struct Strand { Curve c; double t0 = 0, t1 = 1; bool rev = false; };                       // a piece of a path; rev: from t1 to t0
typedef std::vector<Strand> Path;
// ---- paths
inline Strand strandOf(const Curve& c, double t0, double t1, bool rev = false) { Strand s; s.c = c; s.t0 = t0; s.t1 = t1; s.rev = rev; return s; }
inline Strand strandOf(const Edge& e, bool rev = false) { return strandOf(e.c, e.t0, e.t1, rev); }
inline Path circlePath(const Frame& f, double r) { return {strandOf(circleCurve(f, r), 0, TWO_PI)}; }
inline Path linePath(const std::vector<P3>& p, bool closed = false) { Path r; const size_t n = p.size(); for (size_t i = 0; i + (closed ? 0 : 1) < n; ++i) { const P3 &a = p[i], &b = p[(i + 1) % n]; if (dist(a, b) > 0) r.push_back(strandOf(lineCurve(a, b), 0, dist(a, b))); } return r; }
// an outline in the plane x, y of a frame: corners and bulges as makePrism takes them
inline Path outlinePath(const Frame& f, const std::vector<std::array<double, 2>>& c, const std::vector<double>& bulge = {}) {
  Path r; const size_t n = c.size(); for (size_t i = 0; i < n; ++i) { const auto &p = c[i], &q = c[(i + 1) % n]; const double b = bulge.empty() ? 0 : bulge[i], dx = q[0] - p[0], dy = q[1] - p[1], L = std::hypot(dx, dy); if (!(L > 0)) continue; if (b == 0) { r.push_back(strandOf(lineCurve(f.at(p[0], p[1], 0), f.at(q[0], q[1], 0)), 0, L)); continue; }
    const double h = (1 - b * b) / (4 * b), cx = 0.5 * (p[0] + q[0]) - h * dy, cy = 0.5 * (p[1] + q[1]) + h * dx; Frame g = f; g.o = f.at(cx, cy, 0); double a0 = std::atan2(p[1] - cy, p[0] - cx), a1 = std::atan2(q[1] - cy, q[0] - cx); if (b < 0) std::swap(a0, a1); while (a1 <= a0) a1 += TWO_PI; r.push_back(strandOf(circleCurve(g, L * (1 + b * b) / (4 * std::fabs(b))), a0, a1, b < 0)); } return r; }
// a B-spline by its control points (even knots); closed: smooth all round
inline Path splinePath(std::vector<P3> cp, int deg = 3, bool closed = false, std::vector<double> w = {}) {
  Curve c; c.kind = Curve::BSpline; const int n = (int)cp.size(); if (closed) { if (n < 3) return {}; deg = std::min(deg, n - 1); for (int i = 0; i < deg; ++i) { cp.push_back(cp[(size_t)i]); if (!w.empty()) w.push_back(w[(size_t)i]); } c.k.deg = deg; for (int i = 0; i <= n + 2 * deg; ++i) c.k.t.push_back(i); }
  else { if (n < 2) return {}; deg = std::min(deg, n - 1); c.k.deg = deg; for (int i = 0; i <= n + deg; ++i) c.k.t.push_back(std::min(std::max(i - deg, 0), n - deg)); }
  c.cp = cp; c.w = w; return {strandOf(c, c.k.lo(), c.k.hi())}; }

namespace fsweep {

struct Jet { P3 p, d, dd; };                                                                // a point with two derivatives
struct Aff { P3 o, x, y, z; P3 at(const P3& p) const { return o + x * p.x + y * p.y + z * p.z; } P3 dir(const P3& p) const { return x * p.x + y * p.y + z * p.z; } };
inline Aff operator+(const Aff& a, const Aff& b) { return {a.o + b.o, a.x + b.x, a.y + b.y, a.z + b.z}; }
inline Aff operator-(const Aff& a, const Aff& b) { return {a.o - b.o, a.x - b.x, a.y - b.y, a.z - b.z}; }
inline Aff operator*(const Aff& a, double s) { return {a.o * s, a.x * s, a.y * s, a.z * s}; }
struct Map { Aff m, d; };                                                                   // M(v) and its derivative
inline double angle(const P3& a, const P3& b) { return std::atan2(norm(cross(a, b)), dot(a, b)); }

inline Jet jet(const Curve& c, double t, int span = -1) {  // span: the knot span to take (one side of a knot)
  if (c.kind == Curve::Line) return {c.f.o + c.f.x * t, c.f.x, {}};
  if (c.kind == Curve::Chain) { P3 v; const P3 p = c.eval(t, &v); return {p, v, {}}; }  // (where it goes, but not how it bends)
  if (c.kind == Curve::Circle || c.kind == Curve::Ellipse) { const double x = std::cos(t), y = std::sin(t); return {c.f.o + c.f.x * (c.r * x) + c.f.y * (c.r2 * y), c.f.x * (-c.r * y) + c.f.y * (c.r2 * x), c.f.x * (-c.r * x) - c.f.y * (c.r2 * y)}; }
  t = std::min(std::max(t, c.k.lo()), c.k.hi()); const int s = span >= 0 ? span : c.k.span(t); double B[3][26]; c.k.basis(s, t, B); P3 A[3]; double W[3] = {0, 0, 0}; for (int i = 0; i <= c.k.deg; ++i) { const size_t q = (size_t)(s - c.k.deg + i); const double w = c.w.empty() ? 1 : c.w[q]; for (int k = 0; k < 3; ++k) { A[k] = A[k] + c.cp[q] * (B[k][i] * w); W[k] += B[k][i] * w; } }
  if (c.w.empty()) return {A[0], A[1], A[2]}; Jet j; const double z = 1 / W[0]; j.p = A[0] * z; j.d = (A[1] - j.p * W[1]) * z; j.dd = (A[2] - j.d * (2 * W[1]) - j.p * W[2]) * z; return j; }

inline P3 first(const Strand& s) { return s.c.eval(s.rev ? s.t1 : s.t0); }
inline P3 last(const Strand& s) { return s.c.eval(s.rev ? s.t0 : s.t1); }
inline P3 way(const Strand& s, bool end) {  // the direction at an end; where the curve starts from rest, a little on
  const bool hi = end != s.rev; const double L = s.t1 - s.t0; double far = 0; for (double k : {0.21, 0.5, 0.83}) far = std::max(far, norm(jet(s.c, s.t0 + k * L).d)); for (double e : {0.0, 1e-6, 1e-4, 1e-2}) { const Jet j = jet(s.c, hi ? s.t1 - e * L : s.t0 + e * L); if (norm(j.d) > 1e-4 * far) return unit(j.d) * (s.rev ? -1 : 1); } throw FastError("input", "a curve of no length"); }

// the part a .. b of a curve as a clamped B-spline, turned round where asked: its parameters 0 .. 1
inline fin::Spline splineOf(const Strand& q) {
  fin::Spline s; const Curve& c = q.c; const double a = q.t0, b = q.t1; if (c.kind == Curve::Chain) throw FastError("input", "a chain of points has to be made a curve first");  // (it has no knots to read)
  if (c.kind == Curve::Line) { s.k.deg = 1; s.k.t = {0, 0, 1, 1}; s.cp = {c.eval(a), c.eval(b)}; }
  else if (c.kind == Curve::Circle || c.kind == Curve::Ellipse) { const int n = std::max(1, (int)std::ceil((b - a) / (0.5 * PI) - 1e-9)); const double h = (b - a) / (2 * n), w = std::cos(h); s.k.deg = 2; s.k.t = {0, 0, 0}; for (int i = 0; i < n; ++i) { const double m = a + (2 * i + 1) * h; s.cp.push_back(c.eval(a + 2 * i * h)); s.w.push_back(1); s.cp.push_back(c.f.o + c.f.x * (c.r * std::cos(m) / w) + c.f.y * (c.r2 * std::sin(m) / w)); s.w.push_back(w); if (i) { s.k.t.push_back((double)i / n); s.k.t.push_back((double)i / n); } } s.cp.push_back(c.eval(b)); s.w.push_back(1); s.k.t.insert(s.k.t.end(), 3, 1.0); }
  else { s.k = c.k; s.cp = c.cp; s.w = c.w; const int p = s.k.deg; const double all = s.k.hi() - s.k.lo(); auto snap = [&](double t) { for (double k : s.k.t) if (std::fabs(k - t) <= 1e-12 * all) return k; return t; }; const double x = snap(a), y = snap(b); for (double t : {x, y}) { int m = 0; for (double k : s.k.t) m += k == t; if (m < p) { fin::Spline z = s; if (t == s.k.t.back()) continue; fin::insertKnot(z, t, p - m); s = z; } }
    size_t i = 0; while (s.k.t[i] != x) ++i; while (i < s.k.t.size() && s.k.t[i] == x) ++i; size_t j = i; while (s.k.t[j] != y) ++j; const size_t c0 = i - 1 - (size_t)p, c1 = j - 1; std::vector<double> t((size_t)p + 1, x); t.insert(t.end(), s.k.t.begin() + (long long)i, s.k.t.begin() + (long long)j); t.insert(t.end(), (size_t)p + 1, y);
    if (c1 >= s.cp.size() || c0 > c1) throw FastError("input", "a curve that is not a B-spline over its range"); s.cp = std::vector<P3>(s.cp.begin() + (long long)c0, s.cp.begin() + (long long)c1 + 1); if (!s.w.empty()) s.w = std::vector<double>(s.w.begin() + (long long)c0, s.w.begin() + (long long)c1 + 1); s.k.t = t; for (double& k : s.k.t) k = (k - x) / (y - x); }
  if (q.rev) { std::reverse(s.cp.begin(), s.cp.end()); std::reverse(s.w.begin(), s.w.end()); std::reverse(s.k.t.begin(), s.k.t.end()); for (double& k : s.k.t) k = 1 - k; } return s; }

// a path as it is worked with: no chains, no curve with a corner inside it (bends: nor one whose curvature jumps), one after the other
struct Clean { Path p; bool closed = false; double len = 0; };
inline Clean clean(const Path& in, const char* what, bool bends, double& tol) {
  const std::string nm = what; if (in.empty()) throw FastError("input", nm + ": no curve is given"); Clean r; Box b; Path q;
  for (Strand s : in) { if (!(s.t1 > s.t0) || !std::isfinite(s.t1 - s.t0)) throw FastError("input", nm + ": a curve of no range"); if (s.c.kind == Curve::BSpline && (s.c.cp.size() < 2 || (int)s.c.cp.size() != s.c.k.count() || (!s.c.w.empty() && s.c.w.size() != s.c.cp.size()) || s.c.k.deg < 1 || s.c.k.deg > 25)) throw FastError("input", nm + ": a B-spline whose knots and points do not agree"); for (double w : s.c.w) if (!(w > 0)) throw FastError("input", nm + ": a weight that is not positive");
    for (int i = 0; i <= 16; ++i) { const P3 p = s.c.eval(s.t0 + (s.t1 - s.t0) * i / 16); if (!std::isfinite(p.x + p.y + p.z)) throw FastError("input", nm + ": a point that is no number"); b.add(p); } q.push_back(std::move(s)); }
  if (!(tol > 0)) tol = 1e-5 * b.size(); const double near = std::max(1e-9 * b.size(), std::min(tol, 1e-6 * b.size())); if (!(b.size() > 0)) throw FastError("input", nm + ": it has no length");
  for (Strand& s : q) if (s.c.kind == Curve::Chain) { const Curve c = s.c; std::vector<double> br; curveBreaks(c, s.t0, s.t1, br); if (br.size() > 9) { std::vector<double> z; for (size_t i = 0; i < 9; ++i) z.push_back(br[i * (br.size() - 1) / 8]); br = z; } Curve o; const double h = 1e-3; if (!fitCurve([&](double t, P3& p, P3& T) { p = c.eval(t); const double a = std::max(s.t0, t - h), e = std::min(s.t1, t + h); T = unit(c.eval(e) - c.eval(a)); return true; }, br, 0.1 * tol, o)) throw FastError("input", nm + ": a chain of points that is no smooth curve"); s = strandOf(o, o.k.lo(), o.k.hi(), s.rev); }
  Path cut; for (const Strand& s : q) { std::vector<double> t{s.t0}; if (s.c.kind == Curve::BSpline) { const Knots& k = s.c.k; for (int i = k.deg + 1; i < k.count(); ++i) { const double u = k.t[(size_t)i]; if (u == k.t[(size_t)i - 1] || !(u > s.t0 + 1e-9 * (s.t1 - s.t0) && u < s.t1 - 1e-9 * (s.t1 - s.t0))) continue; int m = 0; for (double z : k.t) m += z == u; if (m < k.deg - (bends ? 1 : 0)) continue; const int hi = k.span(u); int lo = hi; while (k.t[(size_t)lo] >= u) --lo;
          const Jet a = jet(s.c, u, lo), z = jet(s.c, u, hi); const double la = norm(a.d), lz = norm(z.d); if (dist(a.p, z.p) > near) throw FastError("input", nm + ": a curve with a gap"); bool is = !(la > 0 && lz > 0) || angle(a.d, z.d) > 1e-6; if (!is && bends) { const P3 ka = cross(a.d, a.dd) * (1 / (la * la * la)), kz = cross(z.d, z.dd) * (1 / (lz * lz * lz)); is = norm(ka - kz) * b.size() > 1e-6; } if (is) t.push_back(u); } }
    t.push_back(s.t1); std::vector<Strand> v; for (size_t i = 0; i + 1 < t.size(); ++i) { Strand x = s; x.t0 = t[i]; x.t1 = t[i + 1]; v.push_back(x); } if (s.rev) std::reverse(v.begin(), v.end()); for (Strand& x : v) { double l = 0; P3 p = first(x); for (int i = 1; i <= 8; ++i) { const double f = i / 8.0; const P3 z = x.c.eval(x.rev ? x.t1 + (x.t0 - x.t1) * f : x.t0 + (x.t1 - x.t0) * f); l += dist(p, z); p = z; } if (l > near) cut.push_back(std::move(x)); } }
  if (cut.empty()) throw FastError("input", nm + ": it has no length"); for (size_t i = 0; i + 1 < cut.size(); ++i) if (dist(last(cut[i]), first(cut[i + 1])) > near) throw FastError("input", nm + ": its curves do not follow one another"); r.closed = dist(last(cut.back()), first(cut[0])) <= near && (cut.size() > 1 || b.size() > 4 * near); r.p = cut; return r; }

inline Path backwards(Path p) { std::reverse(p.begin(), p.end()); for (Strand& s : p) s.rev = !s.rev; return p; }

constexpr double CORNER = 1e-6;                                                             // radians

// a rail by its length: cells over which the parameter is a cubic of the length (value and slope right at both ends)
struct Rail {
  struct Cell { double s0, s1, t0, t1, d0, d1; }; struct Piece { Strand s; double s0, s1; size_t c0, c1; }; std::vector<Cell> cell; std::vector<Piece> piece; bool closed = false; double len = 0;
  static double speed(const Strand& s, double t) { return norm(jet(s.c, t).d); }
  void cut(const Strand& s, double a, double b, int depth) {  // a -> b as the path runs
    static const double X[5] = {0.04691007703066800, 0.23076534494715845, 0.5, 0.76923465505284155, 0.95308992296933200}, W[5] = {0.11846344252809454, 0.23931433524968324, 0.28444444444444444, 0.23931433524968324, 0.11846344252809454}; const double lo = std::min(a, b), hi = std::max(a, b), sg = b > a ? 1 : -1; double l = 0, mn = 1e300, mx = 0;
    if (s.c.kind == Curve::Line) l = hi - lo; else if (s.c.kind == Curve::Circle) l = (hi - lo) * std::fabs(s.c.r);
    else { P3 d[5]; for (int i = 0; i < 5; ++i) { d[i] = jet(s.c, lo + X[i] * (hi - lo)).d; const double v = norm(d[i]); l += W[i] * v * (hi - lo); mn = std::min(mn, v); mx = std::max(mx, v); } if (depth < 12 && (mx > 1.25 * mn || angle(d[0], d[2]) + angle(d[2], d[4]) > 0.15)) { const double m = 0.5 * (a + b); cut(s, a, m, depth + 1); cut(s, m, b, depth + 1); return; } }
    if (!(l > 0)) return; auto slope = [&](double t) { const double v = speed(s, t); return sg / std::max(v, 0.2 * l / (hi - lo)); }; Cell c{len, len + l, a, b, slope(a), slope(b)}; cell.push_back(c); len += l; }
  explicit Rail(const Clean& c) : closed(c.closed) {
    for (const Strand& s : c.p) { Piece p; p.s = s; p.s0 = len; p.c0 = cell.size(); std::vector<double> b{s.t0}; if (s.c.kind == Curve::BSpline) { for (double k : s.c.k.t) if (k > b.back() + 1e-9 * (s.t1 - s.t0) && k < s.t1 - 1e-9 * (s.t1 - s.t0)) b.push_back(k); b.push_back(s.t1); } else { const int n = s.c.kind == Curve::Line ? 1 : std::max(1, (int)std::ceil((s.t1 - s.t0) / 0.15)); for (int i = 1; i <= n; ++i) b.push_back(s.t0 + (s.t1 - s.t0) * i / n); }
      if (s.rev) std::reverse(b.begin(), b.end()); for (size_t i = 0; i + 1 < b.size(); ++i) cut(s, b[i], b[i + 1], 0); p.c1 = cell.size(); p.s1 = len; if (p.c1 == p.c0) throw FastError("input", "a rail with a piece of no length"); piece.push_back(p); } }
  // at the length s in a piece: the point, the first two derivatives by s, the direction and its derivative
  struct At { P3 p, d, dd, T, K; };
  At at(size_t j, double s) const { const Piece& P = piece[j]; size_t lo = P.c0, hi = P.c1 - 1; while (lo < hi) { const size_t m = (lo + hi + 1) / 2; if (cell[m].s0 <= s) lo = m; else hi = m - 1; } const Cell& c = cell[lo]; const double h = c.s1 - c.s0, u = std::min(1.0, std::max(0.0, (s - c.s0) / h)), a = c.d0 * h, b = c.d1 * h, D = c.t1 - c.t0;
    const double t = c.t0 + u * (a + u * (3 * D - 2 * a - b + u * (a + b - 2 * D))), t1 = (a + u * (2 * (3 * D - 2 * a - b) + 3 * u * (a + b - 2 * D))) / h, t2 = (2 * (3 * D - 2 * a - b) + 6 * u * (a + b - 2 * D)) / (h * h); const Jet q = jet(P.s.c, t); At r; r.p = q.p; r.d = q.d * t1; r.dd = q.dd * (t1 * t1) + q.d * t2; const double v = norm(r.d); if (!(v > 1e-3)) { r.T = way(P.s, u > 0.5); r.K = {}; return r; } r.T = r.d * (1 / v); r.K = (r.dd - r.T * dot(r.T, r.dd)) * (1 / v); return r; }
  size_t pieceAt(double s) const { size_t j = 0; while (j + 1 < piece.size() && s >= piece[j].s1) ++j; return j; }
  P3 point(double s) const { return at(pieceAt(s), s).p; } };

// where along a sweep the section stands: where its plane is crossed, nearest to the middle of it
struct Plane { P3 o, n; bool is = false; };
inline Plane planeOf(const Clean& c) { std::vector<P3> l; for (const Strand& s : c.p) for (int i = 0; i <= 12; ++i) l.push_back(s.c.eval(s.t0 + (s.t1 - s.t0) * i / 12)); Plane q; for (const P3& p : l) q.o = q.o + p * (1.0 / (double)l.size()); P3 far; for (const P3& p : l) if (norm(p - q.o) > norm(far)) far = p - q.o; double most = 0; for (const P3& p : l) { const P3 x = cross(far, p - q.o); if (norm(x) > most) { most = norm(x); q.n = x; } } if (!(most > 1e-6 * dot(far, far))) return q; q.n = unit(q.n); q.is = true; for (const P3& p : l) if (std::fabs(dot(p - q.o, q.n)) > 1e-6 * norm(far)) q.is = false; return q; }
template <class F> double crossing(const Plane& q, const std::vector<double>& brk, F&& at, double size) {  // -1: none
  double best = 1e300, v = -1; auto look = [&](double x) { const double d = dist(at(x), q.o); if (d < best * (1 - 1e-9)) { best = d; v = x; } }; for (size_t j = 0; j + 1 < brk.size(); ++j) { const int n = 24; double a = brk[j], fa = dot(at(a) - q.o, q.n); if (std::fabs(fa) <= 1e-7 * size) look(a); for (int i = 1; i <= n; ++i) { double b = brk[j] + (brk[j + 1] - brk[j]) * i / n; const double fb = dot(at(b) - q.o, q.n); if (std::fabs(fb) <= 1e-7 * size) look(b); else if ((fa > 0) != (fb > 0) && std::fabs(fa) > 1e-7 * size) { double lo = a, hi = b; for (int k = 0; k < 52; ++k) { const double m = 0.5 * (lo + hi); ((dot(at(m) - q.o, q.n) > 0) == (fa > 0) ? lo : hi) = m; } look(0.5 * (lo + hi)); } a = b; fa = fb; } } return v; }
template <class F> double closest(const P3& p, const std::vector<double>& brk, F&& at) { double best = 1e300, v = 0, w = 0; for (size_t j = 0; j + 1 < brk.size(); ++j) for (int i = 0; i <= 24; ++i) { const double x = brk[j] + (brk[j + 1] - brk[j]) * i / 24, d = dist(at(x), p); if (d < best) { best = d; v = x; w = (brk[j + 1] - brk[j]) / 24; } } double a = std::max(brk[0], v - w), b = std::min(brk.back(), v + w); for (int k = 0; k < 60; ++k) { const double x = a + (b - a) * 0.382, y = a + (b - a) * 0.618; if (dist(at(x), p) < dist(at(y), p)) b = y; else a = x; } const double x = 0.5 * (a + b); return dist(at(x), p) < best * (1 - 1e-9) ? x : v; }

// a place on a path, and a closed path made to start there
struct Place { size_t i = 0; double t = 0, d = 1e300; };
inline Place nearTo(const Path& p, const P3& x) { Place r; for (size_t i = 0; i < p.size(); ++i) { double d; const double t = closestOnCurve(p[i].c, p[i].t0, p[i].t1, x, &d); if (d < r.d) r = {i, t, d}; } return r; }
inline Place crossing(const Path& p, const Plane& q) { std::vector<double> b; for (size_t i = 0; i <= p.size(); ++i) b.push_back((double)i); auto of = [&](double v, size_t& i) { i = std::min(p.size() - 1, (size_t)v); const Strand& s = p[i]; const double f = v - (double)i; return s.rev ? s.t1 - f * (s.t1 - s.t0) : s.t0 + f * (s.t1 - s.t0); }; Box x; for (const Strand& s : p) for (int i = 0; i <= 4; ++i) x.add(s.c.eval(s.t0 + (s.t1 - s.t0) * i / 4)); const double v = crossing(q, b, [&](double z) { size_t i; const double t = of(z, i); return p[i].c.eval(t); }, x.size()); if (v < 0) throw FastError("rails", "the section does not lie across both rails"); Place r; r.t = of(v, r.i); r.d = 0; return r; }
inline Path startAt(const Path& p, const Place& x) {
  const Strand& s = p[x.i]; const double L = s.t1 - s.t0, w = 1e-7 * L; Path r; if (p.size() == 1 && s.c.kind == Curve::Circle && std::fabs(L - TWO_PI) < 1e-9) { r = p; r[0].t0 = x.t; r[0].t1 = x.t + TWO_PI; return r; }
  const bool in = x.t > s.t0 + w && x.t < s.t1 - w; size_t g = x.i; if (in) { Strand a = s, b = s; a.t1 = x.t; b.t0 = x.t; if (s.rev) std::swap(a, b); r.push_back(b); for (size_t i = 1; i < p.size(); ++i) r.push_back(p[(x.i + i) % p.size()]); r.push_back(a); return r; }
  if ((x.t <= s.t0 + w) == s.rev) ++g; for (size_t i = 0; i < p.size(); ++i) r.push_back(p[(g + i) % p.size()]); return r; }

}  // namespace fsweep

}  // namespace fb
