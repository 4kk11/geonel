// fast/fb_nurbs.hpp — the knots and the degree of B-spline curves and surfaces: put in, cut out, raised, made alike, taken away again.
// Everything here takes a curve and a surface alike, with weights or without, closed ones too. (Rhino: InsertKnot, SubCrv, ChangeDegree,
// SrfSeam, Reparameterize, Dir, Extend by its own curve, RemoveKnot, MakeUniform, MakePeriodic.)
//
//   nurbs::insertKnot(c, t, times)            nurbs::insertKnot(s, dir, t, times)        the shape stays. dir: 0 along u, 1 along v
//   nurbs::part(c, a, b)                      nurbs::part(s, u0, u1, v0, v1)             the piece from a to b with the same parameters, its ends clamped.
//                                             Closed ones: over the seam too (b up to a + once round)
//   nurbs::extend(c, a, b)                    nurbs::extend(s, u0, u1, v0, v1)           the same with a, b outside: the end pieces go on as they are (the same polynomials)
//   nurbs::raise(c, deg)                      nurbs::raise(s, degU, degV)                a higher degree, the shape stays
//   nurbs::reversed(c)                        nurbs::reversed(s, dir), swapped(s)        run the other way round; u and v exchanged
//   nurbs::onRange(c, a, b)                   nurbs::onRange(s, dir, a, b)               the same with parameters from a to b
//   nurbs::seamAt(c, t)                       nurbs::seamAt(s, dir, t)                   a closed one that begins at t
//   nurbs::clamped(c)                         nurbs::clamped(s)                          the ends of the knots written deg + 1 times
//   nurbs::removeKnot(c, t, times, &off)      nurbs::removeKnot(s, dir, t, times, &off)  the shape changes where it has to, the ends do not: by the least squares of the
//                                             control points. off: a bound for how far any point moves
//   nurbs::lower(c, deg, &off)                nurbs::lower(s, degU, degV, &off)          a lower degree in the same way
//   nurbs::fewer(c, tol, &off)                nurbs::fewer(s, tol, &off)                 as many knots away as can go within tol
//   nurbs::alike(curves)                      one degree, one range, the same knots: as sections of one surface need them. The shapes stay
//
// How. A new control point is the polar form of the old polynomial at knots of the new vector (Ramshaw), so that every one of these is a matrix
// from the old points to the new ones (Lin): it is made once and used for every row of a surface. What is taken away is the least-squares inverse
// of the matrix that would put it back. The weights go with the points (x w, y w, z w, w).
// What cannot be done is refused (FastError "input").
#pragma once
#include "fb.hpp"

namespace fb {
namespace nurbs {

typedef std::array<double, 4> P4;                                                           // x w, y w, z w, w
// rows of control points along one direction: a curve has rows of one point, a surface of as many as the other direction has
struct Net { Knots k; int wide = 1; std::vector<P4> c; bool rat = false; int rows() const { return (int)c.size() / std::max(1, wide); } P4& at(int i, int j) { return c[(size_t)i * (size_t)wide + (size_t)j]; } const P4& at(int i, int j) const { return c[(size_t)i * (size_t)wide + (size_t)j]; } };

inline void sound(const Knots& k, size_t n, const std::vector<double>& w) {
  if (k.deg < 1 || k.deg > 24 || (int)k.t.size() < 2 * k.deg + 2 || (int)n != k.count() || !(k.hi() > k.lo())) throw FastError("input", "a B-spline whose knots and points do not agree");
  for (size_t i = 0; i < k.t.size(); ++i) if (!std::isfinite(k.t[i]) || (i && k.t[i] < k.t[i - 1])) throw FastError("input", "knots that do not rise");
  int m = 0; for (size_t i = 0; i < k.t.size(); ++i) { m = i && k.t[i] == k.t[i - 1] ? m + 1 : 1; if (m > k.deg && k.t[i] > k.lo() && k.t[i] < k.hi()) throw FastError("input", "a B-spline that comes apart at a knot"); }
  for (double x : w) if (!(x > 0)) throw FastError("input", "a weight that is not positive"); }
inline P4 lift(const P3& p, double w) { return {p.x * w, p.y * w, p.z * w, w}; }

inline Net netOf(const Curve& c) {
  if (c.kind != Curve::BSpline) throw FastError("input", "a B-spline curve is expected"); if (!c.w.empty() && c.w.size() != c.cp.size()) throw FastError("input", "a B-spline whose weights and points do not agree"); sound(c.k, c.cp.size(), c.w);
  Net n; n.k = c.k; n.rat = !c.w.empty(); for (size_t i = 0; i < c.cp.size(); ++i) n.c.push_back(lift(c.cp[i], n.rat ? c.w[i] : 1)); return n; }
inline Net netOf(const Surf& s, int dir) {
  if (s.kind != Surf::BSpline) throw FastError("input", "a B-spline surface is expected"); const int nu = s.ku.count(), nv = s.kv.count(); if (nu < 2 || nv < 2 || s.cp.size() != (size_t)nu * (size_t)nv || (!s.w.empty() && s.w.size() != s.cp.size())) throw FastError("input", "a B-spline whose knots and points do not agree"); sound(s.ku, (size_t)nu, s.w); sound(s.kv, (size_t)nv, {});
  Net n; n.rat = !s.w.empty(); n.k = dir ? s.kv : s.ku; n.wide = dir ? nu : nv; n.c.resize(s.cp.size()); for (int i = 0; i < nu; ++i) for (int j = 0; j < nv; ++j) { const size_t q = (size_t)i * (size_t)nv + (size_t)j; (dir ? n.at(j, i) : n.at(i, j)) = lift(s.cp[q], n.rat ? s.w[q] : 1); } return n; }
inline double lowered(const P4& h, P3& p) { if (!(h[3] > 0)) throw FastError("input", "a weight would not be positive"); p = P3{h[0], h[1], h[2]} * (1 / h[3]); return h[3]; }
inline void plain(std::vector<double>& w) { for (double x : w) if (std::fabs(x - w[0]) > 1e-15 * std::fabs(w[0])) return; w.clear(); }  // (all the same: none)
inline Curve curveOf(const Net& n) { Curve c; c.kind = Curve::BSpline; c.k = n.k; for (const P4& h : n.c) { P3 p; if (!n.rat) c.cp.push_back({h[0], h[1], h[2]}); else { c.w.push_back(lowered(h, p)); c.cp.push_back(p); } } plain(c.w); return c; }
// the surface s with the rows of n along dir (s gives the knots across)
inline Surf surfOf(const Net& n, int dir, const Surf& s) {
  Surf r; r.kind = Surf::BSpline; r.ku = dir ? s.ku : n.k; r.kv = dir ? n.k : s.kv; r.closedU = s.closedU; r.closedV = s.closedV; const int a = n.rows(), b = n.wide, nu = dir ? b : a, nv = dir ? a : b; r.cp.resize((size_t)nu * (size_t)nv); if (n.rat) r.w.resize(r.cp.size());
  for (int i = 0; i < nu; ++i) for (int j = 0; j < nv; ++j) { const P4& h = dir ? n.at(j, i) : n.at(i, j); const size_t q = (size_t)i * (size_t)nv + (size_t)j; if (n.rat) r.w[q] = lowered(h, r.cp[q]); else r.cp[q] = {h[0], h[1], h[2]}; } plain(r.w); return r; }

// ---- what splines there are: the places where the pieces meet and how often each is written
struct Space { int deg = 1; bool round = false; std::vector<double> t; std::vector<int> m; };  // t: from one end of the range to the other. round: periodic, the last is the first again; else the ends are clamped, whatever m says of them

// is the vector (and are the points) one that goes round smoothly: no clamped ends, and what is after the end is what is after the start
inline bool periodic(const Net& n) {
  const Knots& k = n.k; const int p = k.deg, N = k.count() - p; const double T = k.hi() - k.lo(), e = 1e-12 * T; if (N < 1 || (k.t[0] == k.lo() && k.t[1] == k.lo() && p > 1) || (p == 1 && k.t[0] == k.lo())) return false;
  for (int i = 0; i < 2 * p + 1; ++i) if (std::fabs(k.t[(size_t)(i + N)] - k.t[(size_t)i] - T) > e) return false;
  double big = 0; for (const P4& h : n.c) for (double x : h) big = std::max(big, std::fabs(x)); for (int i = 0; i < p; ++i) for (int j = 0; j < n.wide; ++j) for (size_t q = 0; q < 4; ++q) if (std::fabs(n.at(i, j)[q] - n.at(i + N, j)[q]) > 1e-9 * big) return false; return true; }
inline Space spaceOf(const Net& n) {
  Space s; s.deg = n.k.deg; s.round = periodic(n); const double a = n.k.lo(), b = n.k.hi(); for (double t : n.k.t) if (t >= a && t <= b) { if (!s.t.empty() && s.t.back() == t) ++s.m.back(); else { s.t.push_back(t); s.m.push_back(1); } }
  if (s.round) { const int k = std::max(s.m.front(), s.m.back()); s.m.front() = s.m.back() = std::min(k, s.deg); } else s.m.front() = s.m.back() = s.deg + 1; return s; }
inline Knots knotsOf(const Space& s) {
  Knots k; k.deg = s.deg; std::vector<double> in; for (size_t i = 1; i < s.t.size(); ++i) for (int j = 0; j < (!s.round && i + 1 == s.t.size() ? s.deg + 1 : s.m[i]); ++j) in.push_back(s.t[i]);
  if (!s.round) { k.t.assign((size_t)s.deg + 1, s.t[0]); k.t.insert(k.t.end(), in.begin(), in.end()); return k; }
  const int N = (int)in.size(), p = s.deg; const double T = s.t.back() - s.t.front(); auto at = [&](int i) { int q = 0; while (i < 0) { i += N; --q; } while (i >= N) { i -= N; ++q; } const double v = in[(size_t)i]; return v != s.t.back() ? v + q * T : q == 0 ? v : q == -1 ? s.t.front() : s.t.back() + q * T; };  // (the end is the start again: to the last bit)
  for (int i = -1 - p; i < N + p; ++i) k.t.push_back(at(i)); k.t[(size_t)p] = s.t.front(); k.t[(size_t)(p + N)] = s.t.back(); return k; }

// ---- the matrices
struct Lin { struct Row { int first = 0; std::vector<double> a; }; std::vector<Row> r; int from = 0, round = 0; };  // new point i = the sum of a[j] times the old point first + j (round > 0: that, modulo round)
// The weights of the points span - p ... span in the polar form of that piece at x[0 .. p - 1]. The answer grows: how large the numbers become on the way
inline double polar(const Knots& k, int span, const double* x, double* N) {
  const int p = k.deg; const double* T = k.t.data() + span; double grown = 1; N[0] = 1; for (int j = 1; j <= p; ++j) { double keep = 0, all = 0; const double u = x[j - 1]; for (int i = 0; i < j; ++i) { const double hi = T[i + 1], lo = T[i + 1 - j], q = N[i] / (hi - lo); N[i] = keep + (hi - u) * q; keep = (u - lo) * q; all += std::fabs(N[i]); } N[j] = keep; grown = std::max(grown, all + std::fabs(keep)); } return grown; }
// The same value comes out of every piece that a point has a say in, but not with the same rounding: the piece and the order of x where the numbers stay smallest
// (from the narrow knots near the piece outwards). Added to `row`, whose first entry stands for the point `first`
inline void polarBest(const Knots& k, int s0, int s1, const double* x, double f, int first, std::vector<double>& row) {
  const int p = k.deg; double best = 1e300, N[26], M[26], y[26]; int at = -1; for (int s = s0; s <= s1 && best > 1 + 1e-12; ++s) { const double lo = k.t[(size_t)s], hi = k.t[(size_t)s + 1]; if (!(hi > lo)) continue; int a = 0; while (a < p && x[a] <= lo) ++a; int b = a; for (int i = 0; i < p; ++i) { const bool left = a > 0 && (b >= p || lo - x[a - 1] <= x[b] - hi); y[i] = left ? x[--a] : x[b++]; } const double w = polar(k, s, y, M); if (w < best) { best = w; at = s; std::copy(M, M + p + 1, N); } }
  if (at < 0) throw FastError("input", "knots that do not hold one another"); for (int j = 0; j <= p; ++j) row[(size_t)(at - p + j - first)] += f * N[j]; }

// the row of a new point of the same degree: x its knots, s0 to s1 the pieces of a that it has a say in. It is made of the knots a.t[s0 - p + 1 .. s1 + p] alone
inline void rowOf(const Knots& a, const double* x, int s0, int s1, Lin::Row& R) { const int p = a.deg; R.a.clear(); for (int j = std::max(0, s0 - p); j <= std::min(s1, a.count() - 1); ++j) if (std::equal(x, x + p, a.t.begin() + j + 1)) { R.first = j; R.a.assign(1, 1.0); return; }
  R.first = s0 - p; R.a.assign((size_t)(s1 - s0 + p + 1), 0); polarBest(a, s0, s1, x, 1, R.first, R.a); while (R.a.size() > 1 && std::fabs(R.a.back()) < 1e-17) R.a.pop_back(); }
// from the splines on `a` to those on `b`, of the same degree or one more; those of b have to hold those of a on the range of b. rows: which points of b
inline Lin between(const Knots& a, const Knots& b, int from = 0, int to = -1) {
  const int p = a.deg, q = b.deg, up = q - p; if (up < 0 || up > 1) throw FastError("input", "from degree to degree by one"); if (to < 0) to = b.count(); Lin L; L.from = a.count(); std::vector<double> y((size_t)p); const double lo = b.lo(), hi = b.hi();
  for (int i = from; i < to; ++i) { const double *x = b.t.data() + i + 1, m0 = std::max(lo, b.t[(size_t)i]), m1 = std::min(hi, b.t[(size_t)(i + q + 1)]); const int n = a.count();
    int s0 = (int)(std::upper_bound(a.t.begin() + p, a.t.begin() + n, m0) - a.t.begin()) - 1, s1 = (int)(std::lower_bound(a.t.begin() + p + 1, a.t.begin() + n, m1) - a.t.begin()) - 1; s0 = std::min(std::max(s0, p), n - 1); while (s0 > p && !(a.t[(size_t)s0 + 1] > a.t[(size_t)s0])) --s0; s1 = std::max(s0, std::min(s1, n - 1));
    Lin::Row R; if (!up) { rowOf(a, x, s0, s1, R); L.r.push_back(std::move(R)); continue; }
    if (R.a.empty()) { R.first = s0 - p; R.a.assign((size_t)(s1 - s0 + p + 1), 0); for (int z = 0; z < q;) { int same = 1; while (z + same < q && x[z + same] == x[z]) ++same; for (int j = 0, h = 0; j < q; ++j) if (j != z) y[(size_t)h++] = x[j]; polarBest(a, s0, s1, y.data(), (double)same / q, R.first, R.a); z += same; } while (R.a.size() > 1 && std::fabs(R.a.back()) < 1e-17) R.a.pop_back(); }
    L.r.push_back(std::move(R)); }
  return L; }
// both periodic: the matrix in the middle one of three rounds, where every piece has its neighbours
inline Knots thrice(const Knots& k) { const int p = k.deg, N = k.count() - p; const double T = k.hi() - k.lo(); Knots r; r.deg = p; for (int i = 0; i < 3 * N + 2 * p + 1; ++i) { const int j = i - N; int q = 0, h = j; while (h < p) { h += N; --q; } while (h >= p + N) { h -= N; ++q; } r.t.push_back(q ? h == p ? (q == 1 ? k.hi() : k.lo() + q * T) : k.t[(size_t)h] + q * T : k.t[(size_t)h]); } return r; }
inline Lin betweenRound(const Knots& a, const Knots& b) { const int N = b.count() - b.deg, M = a.count() - a.deg; Lin L = between(thrice(a), thrice(b), N, 2 * N); L.from = a.count(); L.round = M; for (Lin::Row& r : L.r) r.first %= M; for (int i = 0; i < b.deg; ++i) L.r.push_back(L.r[(size_t)(i % N)]); return L; }
inline int turnedInto(int i, int n) { return i < n ? i : i % n; }
inline Net operator*(const Lin& L, const Net& n) { Net r; r.wide = n.wide; r.rat = n.rat; r.c.assign(L.r.size() * (size_t)n.wide, P4{0, 0, 0, 0}); for (size_t i = 0; i < L.r.size(); ++i) { const Lin::Row& R = L.r[i]; for (size_t a = 0; a < R.a.size(); ++a) for (int j = 0; j < n.wide; ++j) { const P4& h = n.at(L.round ? turnedInto(R.first + (int)a, L.round) : R.first + (int)a, j); P4& o = r.c[i * (size_t)n.wide + (size_t)j]; for (size_t q = 0; q < 4; ++q) o[q] += R.a[a] * h[q]; } } if (!n.rat) for (P4& h : r.c) h[3] = 1; return r; }
inline Net onto(const Net& n, const Knots& k) { Net r = between(n.k, k) * n; r.k = k; return r; }
// the points past the end of a periodic one are those of its start, to the last bit
inline void wrap(Net& n) { const int N = n.rows() - n.k.deg; for (int i = N; i < n.rows(); ++i) for (int j = 0; j < n.wide; ++j) n.at(i, j) = n.at(i % N, j); }
inline Net onto(const Net& n, const Space& s) { const Knots k = knotsOf(s); if (!s.round) return onto(n, k); Net r = betweenRound(n.k, k) * n; r.k = k; wrap(r); return r; }

// ---- whether, and where, it closes
inline double extent(const Net& n) { Box b; for (const P4& h : n.c) b.add(P3{h[0], h[1], h[2]} * (1 / h[3])); return b.size(); }
inline bool closed(const Net& n) { if (periodic(n)) return true; if (n.k.t[0] != n.k.t[(size_t)n.k.deg]) return false; const double e = 1e-8 * extent(n); const int l = n.rows() - 1; for (int j = 0; j < n.wide; ++j) { const P4 &a = n.at(0, j), &b = n.at(l, j); if (dist(P3{a[0], a[1], a[2]} * (1 / a[3]), P3{b[0], b[1], b[2]} * (1 / b[3])) > e) return false; } return e > 0; }
inline double snapped(const Knots& k, double t) { const double e = 1e-12 * (k.hi() - k.lo()); for (double x : k.t) if (std::fabs(x - t) <= e) return x; return t; }
inline Net clampedNet(const Net& n) { Space s = spaceOf(n); const Knots k0 = n.k; s.round = false; const Knots k = knotsOf(s); if (k.t == k0.t) return n; return onto(n, k); }
// once more round after the first: the places of the start again, as smooth as they are written
inline Net twice(const Net& n) {
  const double T = n.k.hi() - n.k.lo(); Space s = spaceOf(n); if (s.round) { Space d = s; const size_t m = s.t.size(); for (size_t i = 1; i < m; ++i) { d.t.push_back(i + 1 == m ? n.k.lo() + 2 * T : s.t[i] + T); d.m.push_back(s.m[i]); } Net r; r.k = knotsOf(d); r.wide = n.wide; r.rat = n.rat; const int N = n.rows() - s.deg; for (int i = 0; i < 2 * N + s.deg; ++i) for (int j = 0; j < n.wide; ++j) r.c.push_back(n.at(i % N, j)); return r; }
  Net a = clampedNet(n), r = a; const int p = a.k.deg, l = a.rows() - 1; double f = 0; for (int j = 0; j < a.wide; ++j) f += a.at(l, j)[3] / a.at(0, j)[3] / a.wide; r.k.t.pop_back(); for (size_t i = (size_t)p + 1; i < a.k.t.size(); ++i) r.k.t.push_back(a.k.t[i] + T); for (int i = 1; i <= l; ++i) for (int j = 0; j < a.wide; ++j) { P4 h = a.at(i, j); for (double& x : h) x *= f; r.c.push_back(h); } return r; }

// a knot less, or a lower degree: the points whose spline, written with the old knots again, is nearest to the old points. The first and the last row stay
// (periodic: they go round). off: the largest distance any point of the shape may move
// the best points on k for those of n, by least squares. row(i): the first and the weights of row i of the matrix, rows of them; m: how many points there are on k
// had, same: what was worked out for another k, whose first `same` unknowns stand in the very same rows, with the same numbers: so do the first rows of what follows from them.
// enough: once it is sure that off is more than this, how much more is not asked
struct LeastWork { std::vector<int> at, col, id, low; std::vector<double> val, M, F, B, b; std::vector<char> fix; size_t U = 0; };  // F: B on the way, before the last step
struct LeastSize { double least = 1e300, big = 0; P3 mid; explicit LeastSize(const Net& n) { for (const P4& h : n.c) { least = std::min(least, h[3]); mid = mid + P3{h[0], h[1], h[2]} * (1 / (h[3] * (double)n.c.size())); } for (const P4& h : n.c) big = std::max(big, dist(P3{h[0], h[1], h[2]} * (1 / h[3]), mid)); } };
template <class At> inline Net leastOf(size_t all, const At& row, int m, const Net& n, const Knots& k, bool round, double* off, LeastWork& w, const LeastSize* size = nullptr, const LeastWork* had = nullptr, int same = 0, double enough = 1e300) {
  const int N = round ? m - k.deg : m; const size_t S = (size_t)n.wide, Q = n.rat ? 4 : 3, W = S * Q;  // (Q: a weight that is one everywhere is not solved for)
  w.at.assign(1, 0); w.col.clear(); w.val.clear(); const size_t rows = round ? all - (size_t)n.k.deg : all;  // (rows that go round twice as periodic ones count once)
  for (size_t i = 0; i < rows; ++i) { const Lin::Row& R = row(i); const size_t from = w.col.size(), len = R.a.size(); for (size_t a = 0; a < len; ++a) if (R.a[a] != 0) { const int c = turnedInto(R.first + (int)a, N); bool in = false; if (len > (size_t)N) for (size_t e = from; e < w.col.size(); ++e) if (w.col[e] == c) { w.val[e] += R.a[a]; in = true; } if (!in) { w.col.push_back(c); w.val.push_back(R.a[a]); } } w.at.push_back((int)w.col.size()); }
  Net r; r.k = k; r.wide = n.wide; r.rat = n.rat; r.c.assign((size_t)m * S, P4{0, 0, 0, 0}); w.fix.assign((size_t)N, 0); if (!round) { w.fix[0] = w.fix[(size_t)N - 1] = 1; for (int j = 0; j < n.wide; ++j) { r.at(0, j) = n.at(0, j); r.at(N - 1, j) = n.at(n.rows() - 1, j); } }
  // A^T A x = A^T b, symmetric, each row of it from its first place that is not nothing (low); only that much of it is written
  w.id.assign((size_t)N, -1); int u = 0; for (int i = 0; i < N; ++i) if (!w.fix[(size_t)i]) w.id[(size_t)i] = u++;
  w.U = (size_t)u; if (u) { const size_t U = (size_t)u, S0 = had ? std::min({(size_t)std::max(0, same), had->U, U}) : 0; w.low.assign(U, u); for (size_t i = 0; i < rows; ++i) { int least = u; for (int e = w.at[i]; e < w.at[i + 1]; ++e) { const int c = w.id[(size_t)w.col[(size_t)e]]; if (c >= 0) least = std::min(least, c); } for (int e = w.at[i]; e < w.at[i + 1]; ++e) { const int c = w.id[(size_t)w.col[(size_t)e]]; if (c >= 0) w.low[(size_t)c] = std::min(w.low[(size_t)c], least); } }
    if (w.M.size() < U * U) w.M.resize(U * U); double* const M = w.M.data(); w.F.resize(U * W); w.b.resize(W); double *B = w.F.data(), *const b = w.b.data();
    for (size_t i = 0; i < S0; ++i) { w.low[i] = had->low[i]; const size_t l = (size_t)w.low[i]; std::copy(had->M.data() + i * had->U + l, had->M.data() + i * had->U + i + 1, M + i * U + l); } std::copy(had ? had->F.data() : B, had ? had->F.data() + S0 * W : B, B); std::fill(B + S0 * W, B + U * W, 0.0);
    for (size_t i = S0; i < U; ++i) { w.low[i] = std::min(w.low[i], (int)i); std::fill(M + i * U + (size_t)w.low[i], M + i * U + i + 1, 0.0); }
    for (size_t i = 0; i < rows; ++i) { const int e0 = w.at[i], e1 = w.at[i + 1]; if (S0) { bool any = false; for (int e = e0; e < e1; ++e) any = any || w.id[(size_t)w.col[(size_t)e]] >= (int)S0; if (!any) continue; } for (size_t j = 0; j < S; ++j) for (size_t q = 0; q < Q; ++q) { double v = n.at((int)i, (int)j)[q]; if (!round) for (int e = e0; e < e1; ++e) if (w.fix[(size_t)w.col[(size_t)e]]) v -= w.val[(size_t)e] * r.at(w.col[(size_t)e], (int)j)[q]; b[j * Q + q] = v; }
      for (int e = e0; e < e1; ++e) { const int a = w.id[(size_t)w.col[(size_t)e]]; if (a < (int)S0) continue; const double f = w.val[(size_t)e]; double *const Ma = M + (size_t)a * U, *const Ba = B + (size_t)a * W; for (int g = e0; g < e1; ++g) { const int c = w.id[(size_t)w.col[(size_t)g]]; if (c >= 0 && c <= a) Ma[c] += f * w.val[(size_t)g]; } for (size_t x = 0; x < W; ++x) Ba[x] += f * b[x]; } }
    for (size_t i = S0; i < U; ++i) { size_t j = (size_t)w.low[i]; while (j < i && M[i * U + j] == 0) ++j; w.low[i] = (int)j; }
    for (size_t i = S0; i < U; ++i) { double* const Mi = M + i * U; const size_t li = (size_t)w.low[i]; for (size_t j = li; j <= i; ++j) { const double* const Mj = M + j * U; double s = Mi[j]; for (size_t h = std::max(li, (size_t)w.low[j]); h < j; ++h) s -= Mi[h] * Mj[h]; if (i == j) { if (!(s > 0)) throw FastError("input", "knots that cannot be taken away"); Mi[i] = std::sqrt(s); } else Mi[j] = s / Mj[j]; } }
    for (size_t i = S0; i < U; ++i) { double* const Bi = B + i * W; for (size_t h = (size_t)w.low[i]; h < i; ++h) { const double f = M[i * U + h]; if (f != 0) { const double* const Bh = B + h * W; for (size_t x = 0; x < W; ++x) Bi[x] -= f * Bh[x]; } } for (size_t x = 0; x < W; ++x) Bi[x] /= M[i * U + i]; }
    w.B = w.F; B = w.B.data(); for (size_t i = U; i-- > 0;) { double* const Bi = B + i * W; for (size_t x = 0; x < W; ++x) Bi[x] /= M[i * U + i]; for (size_t h = (size_t)w.low[i]; h < i; ++h) { const double f = M[i * U + h]; if (f != 0) { double* const Bh = B + h * W; for (size_t x = 0; x < W; ++x) Bh[x] -= f * Bi[x]; } } }
    for (int i = 0; i < N; ++i) if (w.id[(size_t)i] >= 0) for (size_t j = 0; j < S; ++j) for (size_t q = 0; q < Q; ++q) r.at(i, (int)j)[q] = B[(size_t)w.id[(size_t)i] * W + j * Q + q]; }
  if (round) wrap(r); if (!n.rat) for (P4& h : r.c) h[3] = 1;
  if (off) { const LeastSize z = size ? *size : LeastSize(n); double far = 0, least_ = z.least; const double big = z.big; const P3 mid = z.mid;
    for (size_t i = 0; i < all; ++i) { const Lin::Row& R = row(i); for (size_t j = 0; j < S; ++j) { P4 e{0, 0, 0, 0}; for (size_t a = 0; a < R.a.size(); ++a) { const P4& h = r.at(round ? turnedInto(R.first + (int)a, N) : R.first + (int)a, (int)j); for (size_t q = 0; q < Q; ++q) e[q] += R.a[a] * h[q]; } if (!n.rat) e[3] = 1; const double at = e[3]; const P4& was = n.c[i * S + j]; for (size_t q = 0; q < 4; ++q) e[q] -= was[q]; if (n.rat) least_ = std::min(least_, at); far = std::max(far, norm(P3{e[0], e[1], e[2]} - mid * e[3]) + big * std::fabs(e[3])); } if (far > enough * least_ && far / least_ > enough) break; }
    *off = least_ > 0 ? far / least_ : 1e300; }  // (|a/u - b/w| <= (|a - b| + |b/w| |u - w|) / u, the origin in the middle)
  return r; }
inline Net least(const Lin& L, const Net& n, const Knots& k, bool round, double* off) { LeastWork w; return leastOf(L.r.size(), [&](size_t i) -> const Lin::Row& { return L.r[i]; }, L.from, n, k, round, off, w); }

// `times` less of the place i of the space
inline Net lessKnot(const Net& n, size_t i, int times, double* off) { Space s = spaceOf(n), z = s; z.m[i] -= times; if (s.round && (i == 0 || i + 1 == s.t.size())) z.m.front() = z.m.back() = z.m[i]; if (z.m[i] <= 0 && i > 0 && i + 1 < s.t.size()) { z.t.erase(z.t.begin() + (long long)i); z.m.erase(z.m.begin() + (long long)i); } const Knots k = knotsOf(z), was = knotsOf(s); Net a = n; if (was.t != n.k.t) a = onto(n, s); return least(s.round ? betweenRound(k, was) : between(k, was), a, k, s.round, off); }
inline Net lessDegree(const Net& n, double* off) {
  Net a = n; Space s = spaceOf(n); if (s.deg < 2) throw FastError("input", "a degree below one"); Space z = s; --z.deg; bool more = false; for (size_t i = s.round ? 0 : 1; i + (s.round ? 0 : 1) < s.t.size(); ++i) { z.m[i] = std::max(1, s.m[i] - 1); more = more || s.m[i] < 2; } if (!s.round) z.m.front() = z.m.back() = z.deg + 1;
  // single knots stay single: the old spline is written with one more of each, so that it holds those of the lower degree raised
  if (more) for (size_t i = s.round ? 0 : 1; i + (s.round ? 0 : 1) < s.t.size(); ++i) s.m[i] = z.m[i] + 1; const Knots was = knotsOf(s), k = knotsOf(z); if (was.t != n.k.t) a = onto(n, s); return least(s.round ? betweenRound(k, was) : between(k, was), a, k, s.round, off); }

inline Net raisedOnce(const Net& n) { Space s = spaceOf(n); ++s.deg; for (int& m : s.m) ++m; return onto(n, s); }
inline Net insertedNet(const Net& n, double t, int times) {
  Space s = spaceOf(n); t = snapped(n.k, t); if (times < 1 || !(t >= s.t.front() && t <= s.t.back())) throw FastError("input", "a knot outside of the range"); if (!s.round && (t == s.t.front() || t == s.t.back())) throw FastError("input", "the ends of the knots are full already"); size_t i = 0; while (s.t[i] < t) ++i; if (s.t[i] == t) { if (s.m[i] + times > s.deg) throw FastError("input", "a knot as often as the degree already"); s.m[i] += times; if (s.round && (i == 0 || i + 1 == s.t.size())) s.m.front() = s.m.back() = s.m[i]; } else { if (times > s.deg) throw FastError("input", "a knot more often than the degree"); s.t.insert(s.t.begin() + (long long)i, t); s.m.insert(s.m.begin() + (long long)i, times); }
  return onto(n, s); }
// [a, b] of it, clamped. on: a, b may lie outside, where the end pieces go on
inline Net partNet(const Net& in, double a, double b, bool on = false) {
  Net n = in; const double lo = n.k.lo(), hi = n.k.hi(), T = hi - lo; if (!std::isfinite(a) || !(b - a > 1e-12 * T)) throw FastError("input", "a piece of no length"); const double e = 1e-12 * T; if (std::fabs(a - lo) <= e) a = lo; if (std::fabs(b - hi) <= e) b = hi;
  if (!on && (a < lo || b > hi)) { if (!closed(n)) throw FastError("input", "a piece outside of the range"); if (b - a > T + e) throw FastError("input", "a piece of more than once round"); const double k = T * std::floor((a - lo) / T + 1e-12); a -= k; b -= k; if (std::fabs(a - lo) <= e) a = lo; if (std::fabs(b - lo - T) <= e) b = hi; if (std::fabs(b - lo - 2 * T) <= e) b = lo + 2 * T; Net r = n; if (b > hi) r = twice(n); r = partNet(r, a, b); if (k != 0) for (double& t : r.k.t) t += k; return r; }
  a = snapped(n.k, a); b = snapped(n.k, b); const Space s = spaceOf(n); Space z; z.deg = s.deg; z.t = {a}; z.m = {1}; for (size_t i = 0; i < s.t.size(); ++i) { const bool end = i == 0 || i + 1 == s.t.size(); if (s.t[i] > a && s.t[i] < b && !end) { z.t.push_back(s.t[i]); z.m.push_back(s.m[i]); } } z.t.push_back(b); z.m.push_back(1); const Knots k = knotsOf(z); if (k.t == n.k.t) return n; return onto(n, k); }
// the place t is as smooth as it is written or smoother: its knots away as far as nothing moves
inline Net tidied(const Net& n, double t, double eps) { Net r = n; for (;;) { const Space s = spaceOf(r); size_t i = 0; while (i < s.t.size() && s.t[i] != t) ++i; if (i == 0 || i + 1 >= s.t.size()) return r; double off = 0; const Net q = lessKnot(r, i, 1, &off); if (!(off <= eps)) return r; r = q; } }
inline Net seamNet(const Net& n, double t) {
  if (!closed(n)) throw FastError("input", "only a closed one has a seam to move"); const double lo = n.k.lo(), hi = n.k.hi(), T = hi - lo; t -= T * std::floor((t - lo) / T); t = snapped(n.k, t); if (t == lo || t == hi) return n; const Space s = spaceOf(n);
  if (s.round) { Space z; z.deg = s.deg; z.round = true; std::vector<std::pair<double, int>> v; for (size_t i = 0; i + 1 < s.t.size(); ++i) v.push_back({s.t[i] < t ? s.t[i] + T : s.t[i], s.m[i]}); std::sort(v.begin(), v.end()); if (v[0].first != t) v.insert(v.begin(), {t, 1}); for (const auto& q : v) { z.t.push_back(q.first); z.m.push_back(q.second); } z.t.push_back(t + T); z.m.push_back(z.m[0]);
    // (t put in first, as a knot of the curve as it is: then every piece of the new one has its knots among those of the old, and its points are copied. Asked of the
    // old net at once, a narrow piece beside a wide one is gone through far outside itself, and the last digits grow: 1e-10 of the size, seen on a curve of 1e4)
    return onto(twice(v[0].first == t && !std::count(s.t.begin(), s.t.end(), t) ? insertedNet(n, t, 1) : n), z); }
  return tidied(partNet(n, t, t + T), hi, 1e-11 * extent(n)); }
inline Net reversedNet(const Net& n) { Net r = n; const double s = n.k.lo() + n.k.hi(); for (size_t i = 0; i < n.k.t.size(); ++i) r.k.t[i] = s - n.k.t[n.k.t.size() - 1 - i]; for (int i = 0; i < n.rows(); ++i) for (int j = 0; j < n.wide; ++j) r.at(i, j) = n.at(n.rows() - 1 - i, j); return r; }
inline void rerange(Knots& k, double a, double b) { if (!(b > a) || !std::isfinite(b - a)) throw FastError("input", "a range of no length"); const double lo = k.lo(), hi = k.hi(), f = (b - a) / (hi - lo); for (double& t : k.t) t = t == lo ? a : t == hi ? b : a + (t - lo) * f; }
// about how far the points would move if one of the knots t went (Tiller: from both sides inwards, and how far the two are apart). Only to tell which goes first
inline double apartAt(const Net& n, double t, bool round) {
  const int p = n.k.deg, N = round ? n.rows() - p : 0; const double T = n.k.hi() - n.k.lo(); int r = (int)(std::upper_bound(n.k.t.begin(), n.k.t.end(), t) - n.k.t.begin()) - 1, s = 0; auto K = [&](int i) { double q = 0; if (round) { while (i < p) { i += N; q -= T; } while (i >= p + N) { i -= N; q += T; } } return n.k.t[(size_t)i] + q; }; auto P = [&](int i, int j) -> const P4& { return n.at(round ? (i >= 0 && i < N ? i : ((i % N) + N) % N) : i, j); }; while (K(r - s) == n.k.t[(size_t)r] && s <= p) ++s;
  double far = 0; std::vector<P4> a((size_t)(2 * p + 3)); for (int w = 0; w < n.wide; ++w) { int i = r - p, j = r - s, x = 1; const int off = i - 1; int y = j - off; a[0] = P(off, w); a[(size_t)(j + 1 - off)] = P(j + 1, w); auto mix = [&](const P4& u, double f, const P4& v, double g) { P4 o; for (size_t q = 0; q < 4; ++q) o[q] = u[q] * f + v[q] * g; return o; };
    while (j > i) { const double f = (t - K(i)) / (K(i + p + 1) - K(i)), g = (t - K(j)) / (K(j + p + 1) - K(j)); a[(size_t)x] = mix(P(i, w), 1 / f, a[(size_t)x - 1], -(1 - f) / f); a[(size_t)y] = mix(P(j, w), 1 / (1 - g), a[(size_t)y + 1], -g / (1 - g)); ++i; ++x; --j; --y; }
    P4 e; if (j < i) e = mix(a[(size_t)x - 1], 1, a[(size_t)y + 1], -1); else { const double f = (t - K(i)) / (K(i + p + 1) - K(i)); e = mix(P(i, w), 1, mix(a[(size_t)x + 1], f, a[(size_t)x - 1], 1 - f), -1); } far = std::max(far, std::sqrt(e[0] * e[0] + e[1] * e[1] + e[2] * e[2] + e[3] * e[3])); }
  return std::isfinite(far) ? far : 1e290; }
// The matrix from knots that become fewer to those they all are of. A row hangs on the few knots near it alone; those that stand as they stood when it was made keep it
class Fewer { const bool round; const int p; const Knots b; const int from, to; struct Kept { std::vector<double> t; int first = 0; Lin::Row r; }; std::vector<Kept> kept, tried; std::vector<char> anew; Knots a3; int M = 0, m = 0, was_ = 0; LeastWork work, good; std::vector<int> stood; const LeastSize size;
 public:
  Fewer(const Net& n, const Knots& was, bool r) : round(r), p(was.deg), b(r ? thrice(was) : was), from(r ? was.count() - p : 0), to(r ? 2 * from : was.count()), kept((size_t)(to - from)), tried(kept.size()), anew(kept.size(), 0), stood(kept.size(), 0), size(n) {}
  Net best(const Net& n, const Knots& k, double* off, double enough) { if (round) a3 = thrice(k); const Knots& a = round ? a3 : k; m = k.count(); M = m - p; const int c = a.count(); const double lo = b.lo(), hi = b.hi(); int s = p, z = p + 1, same = m;  // same: the points before the first one that a row has another number for, or that stood at another place. s: the last knot at or before the start of the row; z: the first at or after its end
    for (int i = from; i < to; ++i) { const size_t at = (size_t)(i - from); const double *x = b.t.data() + i + 1, m0 = std::max(lo, b.t[(size_t)i]), m1 = std::min(hi, b.t[(size_t)(i + p + 1)]); while (s + 1 < c && a.t[(size_t)s + 1] <= m0) ++s; while (z < c && a.t[(size_t)z] < m1) ++z;
      int s0 = s; while (s0 > p && !(a.t[(size_t)s0 + 1] > a.t[(size_t)s0])) --s0; const int s1 = std::max(s0, std::min(z - 1, c - 1)); const auto t0 = a.t.begin() + (s0 - p + 1), t1 = a.t.begin() + (s1 + p + 1);
      Kept& w = kept[at]; anew[at] = w.t.size() != (size_t)(t1 - t0) || !std::equal(t0, t1, w.t.begin()); Kept& o = anew[at] ? tried[at] : w; if (anew[at]) { o.t.assign(t0, t1); rowOf(a, x, s0, s1, o.r); o.first = o.r.first - s0; } o.r.first = s0 + o.first; if (round) o.r.first %= M; const int f = o.r.first, g = stood[at]; if (anew[at]) { same = std::min({same, f, g}); if (round && (f + (int)o.r.a.size() > M || g + (int)w.r.a.size() > was_)) same = 0; } else { if (f != g) same = std::min({same, f, g}); if (round && (f + (int)o.r.a.size() > M || g + (int)o.r.a.size() > was_) && M - f != was_ - g) same = 0; } }
    const size_t N = kept.size(); return leastOf(N + (round ? (size_t)p : 0), [&](size_t i) -> const Lin::Row& { if (i >= N) i %= N; return anew[i] ? tried[i].r : kept[i].r; }, m, n, k, round, off, work, &size, was_ ? &good : nullptr, round ? same : same - 1, enough); }
  void take() { for (size_t i = 0; i < kept.size(); ++i) { if (anew[i]) std::swap(kept[i], tried[i]); stood[i] = kept[i].r.first; } std::swap(good, work); was_ = round ? M : m; } };  // (what was asked last goes on)
// The knots whose going moves least go first, many at a time while that does; what is left is always the best for the points of n itself. off: how far that is from n
inline Net fewerNet(const Net& n, double tol, double* off) {
  Net r = n; const Space all = spaceOf(n); Space s = all; const Knots was = knotsOf(all); Net from = n; if (was.t != n.k.t) from = onto(n, all); double now = 0; std::vector<double> kept; size_t many = s.t.size(); Fewer F(from, was, all.round); std::vector<double> cost;  // (cost: of each place, while r stands)
  for (;;) { struct Try { size_t i; double cost; }; std::vector<Try> c; for (size_t i = s.round ? 0 : 1; i + 1 < s.t.size(); ++i) { if (std::find(kept.begin(), kept.end(), s.t[i]) != kept.end() || (s.round && i == 0 && s.m[0] < 2)) continue; if (cost.empty()) cost.assign(s.t.size(), -1); if (cost[i] < 0) cost[i] = apartAt(r, s.t[i], s.round); c.push_back({i, cost[i]}); } if (c.empty()) break;
    std::stable_sort(c.begin(), c.end(), [](const Try& a, const Try& b) { return a.cost < b.cost; }); std::vector<char> taken(s.t.size() + 1, 0); std::vector<size_t> go; for (const Try& x : c) { if (go.size() >= std::max<size_t>(1, many)) break; if (!go.empty() && (x.cost > tol || taken[x.i ? x.i - 1 : s.t.size() - 2] || taken[x.i + 1])) continue; go.push_back(x.i); taken[x.i] = 1; }
    Space z = s; for (size_t i : go) --z.m[i]; if (s.round) z.m.back() = z.m[0]; Space y; y.deg = z.deg; y.round = z.round; for (size_t i = 0; i < z.t.size(); ++i) if (z.m[i] > 0) { y.t.push_back(z.t[i]); y.m.push_back(z.m[i]); } double o = 1e300; Net q; if (!s.round || y.t.size() > (size_t)s.deg + 1) try { const Knots k = knotsOf(y); q = F.best(from, k, &o, tol); } catch (const FastError&) { o = 1e300; }
    if (o <= tol) { r = std::move(q); s = y; F.take(); cost.clear(); now = o; many = go.size() * 2; continue; } if (go.size() == 1) { kept.push_back(s.t[go[0]]); many = 1; } else many = go.size() / 2; }
  if (off) *off = now; return r; }

// ---- curves
inline Curve insertKnot(const Curve& c, double t, int times = 1) { return curveOf(insertedNet(netOf(c), t, times)); }
inline Curve part(const Curve& c, double a, double b) { return curveOf(partNet(netOf(c), a, b)); }
inline Curve extend(const Curve& c, double a, double b) { return curveOf(partNet(netOf(c), a, b, true)); }
inline Curve clamped(const Curve& c) { return curveOf(clampedNet(netOf(c))); }
inline Curve raise(const Curve& c, int deg) { if (deg > 24 || deg < c.k.deg) throw FastError("input", "the degree goes up, to 24 at most"); if (deg == c.k.deg) return c; Net n = netOf(c); while (n.k.deg < deg) n = raisedOnce(n); return curveOf(n); }
inline Curve reversed(const Curve& c) { return curveOf(reversedNet(netOf(c))); }
inline Curve onRange(Curve c, double a, double b) { netOf(c); rerange(c.k, a, b); return c; }
inline bool closed(const Curve& c) { return c.kind == Curve::BSpline && closed(netOf(c)); }
inline bool periodic(const Curve& c) { return c.kind == Curve::BSpline && periodic(netOf(c)); }
inline Curve seamAt(const Curve& c, double t) { return curveOf(seamNet(netOf(c), t)); }
inline size_t placeOf(const Net& n, double t, int times) { const Space s = spaceOf(n); t = snapped(n.k, t); for (size_t i = 0; i < s.t.size(); ++i) if (s.t[i] == t) { if (!s.round && (i == 0 || i + 1 == s.t.size())) break; if (times < 1 || s.m[i] < times) throw FastError("input", "a knot is not there so often"); return i; } throw FastError("input", "there is no knot to take away here"); }
inline Curve removeKnot(const Curve& c, double t, int times = 1, double* off = nullptr) { const Net n = netOf(c); return curveOf(lessKnot(n, placeOf(n, t, times), times, off)); }
inline Curve lower(const Curve& c, int deg, double* off = nullptr) { if (deg < 1 || deg > c.k.deg) throw FastError("input", "the degree goes down, to one at least"); Net n = netOf(c); double all = 0, o = 0; while (n.k.deg > deg) { n = lessDegree(n, &o); all += o; } if (off) *off = all; return curveOf(n); }
inline Curve fewer(const Curve& c, double tol, double* off = nullptr) { return curveOf(fewerNet(netOf(c), tol, off)); }

// ---- surfaces
template <class F> Surf along(const Surf& s, int dir, F f) { return surfOf(f(netOf(s, dir)), dir, s); }
inline Surf insertKnot(const Surf& s, int dir, double t, int times = 1) { return along(s, dir, [&](const Net& n) { return insertedNet(n, t, times); }); }
inline Surf partAlong(const Surf& s, int dir, double a, double b, bool on = false) { Surf r = along(s, dir, [&](const Net& n) { return partNet(n, a, b, on); }); const double T = dir ? s.kv.hi() - s.kv.lo() : s.ku.hi() - s.ku.lo(); if (std::fabs(b - a - T) > 1e-12 * T) (dir ? r.closedV : r.closedU) = false; return r; }
inline Surf part(const Surf& s, double u0, double u1, double v0, double v1) { return partAlong(partAlong(s, 0, u0, u1), 1, v0, v1); }
inline Surf extend(const Surf& s, double u0, double u1, double v0, double v1) { return partAlong(partAlong(s, 0, u0, u1, true), 1, v0, v1, true); }
inline Surf clamped(const Surf& s) { return along(along(s, 0, clampedNet), 1, clampedNet); }
inline Surf raise(const Surf& s, int degU, int degV) { if (degU < s.ku.deg || degV < s.kv.deg || degU > 24 || degV > 24) throw FastError("input", "the degree goes up, to 24 at most"); Surf r = s; for (int d = 0; d < 2; ++d) if ((d ? degV : degU) > (d ? s.kv.deg : s.ku.deg)) r = along(r, d, [&](Net n) { while (n.k.deg < (d ? degV : degU)) n = raisedOnce(n); return n; }); return r; }
inline Surf reversed(const Surf& s, int dir) { return along(s, dir, reversedNet); }
inline Surf swapped(const Surf& s) { const Net n = netOf(s, 0); Surf t = s; std::swap(t.ku, t.kv); std::swap(t.closedU, t.closedV); return surfOf(n, 1, t); }
inline Surf onRange(const Surf& s, int dir, double a, double b) { return along(s, dir, [&](Net n) { rerange(n.k, a, b); return n; }); }
inline Surf seamAt(const Surf& s, int dir, double t) { return along(s, dir, [&](const Net& n) { return seamNet(n, t); }); }
inline Surf removeKnot(const Surf& s, int dir, double t, int times = 1, double* off = nullptr) { return along(s, dir, [&](const Net& n) { return lessKnot(n, placeOf(n, t, times), times, off); }); }
inline Surf lower(const Surf& s, int degU, int degV, double* off = nullptr) { if (degU < 1 || degV < 1 || degU > s.ku.deg || degV > s.kv.deg) throw FastError("input", "the degree goes down, to one at least"); double all = 0, o = 0; Surf r = s; for (int d = 0; d < 2; ++d) r = along(r, d, [&](Net n) { while (n.k.deg > (d ? degV : degU)) { n = lessDegree(n, &o); all += o; } return n; }); if (off) *off = all; return r; }
inline Surf fewer(const Surf& s, double tol, double* off = nullptr) { double a = 0, b = 0; Surf r = along(s, 0, [&](const Net& n) { return fewerNet(n, 0.5 * tol, &a); }); r = along(r, 1, [&](const Net& n) { return fewerNet(n, tol - a, &b); }); if (off) *off = a + b; return r; }

// ---- alike
// all on the range 0 .. 1 with the same knots and one degree. eps: knots as near as that (of the range) are taken for one
inline void alikeNets(std::vector<Net>& n, double eps = 1e-9) {
  if (n.empty()) return; int deg = 1; for (Net& x : n) { x = clampedNet(x); rerange(x.k, 0, 1); deg = std::max(deg, x.k.deg); } for (Net& x : n) while (x.k.deg < deg) x = raisedOnce(x);
  std::vector<double> t; for (const Net& x : n) for (double k : x.k.t) t.push_back(k); std::sort(t.begin(), t.end()); std::vector<double> one; for (double k : t) if (one.empty() || k > one.back() + eps) one.push_back(k); if (1 - one.back() <= eps) one.back() = 1; else one.push_back(1);
  auto to = [&](double k) { const auto i = std::lower_bound(one.begin(), one.end(), k); if (i == one.end()) return one.back(); if (i == one.begin()) return *i; return *i - k <= k - *(i - 1) ? *i : *(i - 1); }; Space s; s.deg = deg; s.t = one; s.m.assign(one.size(), 0); for (Net& x : n) { for (double& k : x.k.t) k = to(k); const Space q = spaceOf(x); for (size_t i = 0; i < q.t.size(); ++i) { size_t j = 0; while (one[j] != q.t[i]) ++j; s.m[j] = std::max(s.m[j], std::min(q.m[i], deg)); } }
  const Knots k = knotsOf(s); for (Net& x : n) if (x.k.t != k.t) x = onto(x, k); bool rat = false; for (const Net& x : n) rat = rat || x.rat; for (Net& x : n) x.rat = rat; }
inline std::vector<Curve> alike(const std::vector<Curve>& c) { std::vector<Net> n; for (const Curve& x : c) n.push_back(netOf(x)); alikeNets(n); std::vector<Curve> r; for (const Net& x : n) { Curve q = curveOf(x); if (x.rat && q.w.empty()) q.w.assign(q.cp.size(), x.c[0][3]); r.push_back(q); } return r; }

}  // namespace nurbs
}  // namespace fb
