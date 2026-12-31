// geonel/volume.hpp — volume, area and box of a solid of the fast engine (core.hpp), in doubles.
//
//   volume(S)    area(S)    box(S)    measureSolid(S) -> all of them, and each face's own part
//
// The volume is a third of the integral of (x - c) . n over the faces, and every face's integral is taken along its
// edges only: with H(u, v) = the integral of the density from v0 to v at fixed u (a closed formula on a plane, a
// cylinder, a cone, a sphere, a torus; Gauss points a knot span on a B-spline surface) it is - oint H du. H is periodic in u, so a
// ring that goes round needs no seam. Which way the edges run says the sign: Face::flip is not used, only checked.
//   v0       a pole or an apex where the rings go round one (the face then reaches as far as there).
//   closed   on a sphere, a torus, a closed B-spline surface the rings say the face up to the whole surface; the
//            area in (u, v) decides.
//   turned   where a ring runs round in v (a piece of a torus): the same with u and v changed.
// An edge is taken in pieces of nine points (Chebyshev - Lobatto). The parameters come from Surf::nearest, followed
// along the edge; no derivative of the curve is needed (that of the interpolant is integrated). Five of the nine
// points give the error; a piece that is not good is halved.
// This is a second way to get at (u, v), apart from face.hpp on purpose: the two judge each other.
#pragma once
#include "par.hpp"
#include "core.hpp"
#include <array>
#include <type_traits>
#include <cstring>
#include <unordered_map>

namespace geonel {

namespace fvol {

inline void gauss(int n, std::vector<double>& x, std::vector<double>& w) {  // on [0, 1]
  x.assign((size_t)n, 0); w.assign((size_t)n, 0);
  for (int i = 0; i < n; ++i) { double z = std::cos(PI * (i + 0.75) / (n + 0.5)), d = 1;
    for (int it = 0; it < 50; ++it) { double p0 = 1, p1 = z; for (int k = 2; k <= n; ++k) { const double p2 = ((2 * k - 1) * z * p1 - (k - 1) * p0) / k; p0 = p1; p1 = p2; } if (n == 1) { p0 = 1; p1 = z; } d = n * (z * p1 - p0) / (z * z - 1); const double s = p1 / d; z -= s; if (std::fabs(s) < 1e-16) break; }
    x[(size_t)i] = 0.5 * (1 - z); w[(size_t)i] = 1 / ((1 - z * z) * d * d); } }
struct GaussTable { std::vector<double> x[24], w[24]; GaussTable() { for (int n = 1; n < 24; ++n) gauss(n, x[n], w[n]); } };
inline const GaussTable& gaussTable() { static const GaussTable g; return g; }

constexpr int NN = 9;
struct Rule {  // integral of H dU over a piece = sum W9[i][j] H_i U_j
  double x[NN], W9[NN][NN], W5[5][5], W3[3][3];
  static void weights(const double* t, int n, double* W) { std::vector<double> gx, gw; gauss(n + 1, gx, gw); for (int i = 0; i < n * n; ++i) W[i] = 0;
    for (size_t g = 0; g < gx.size(); ++g) { std::vector<double> L((size_t)n), D((size_t)n);
      for (int i = 0; i < n; ++i) { double l = 1, d = 0; for (int k = 0; k < n; ++k) if (k != i) { double q = 1 / (t[i] - t[k]); for (int m = 0; m < n; ++m) if (m != i && m != k) q *= (gx[g] - t[m]) / (t[i] - t[m]); d += q; l *= (gx[g] - t[k]) / (t[i] - t[k]); } L[(size_t)i] = l; D[(size_t)i] = d; }
      for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) W[i * n + j] += gw[g] * L[(size_t)i] * D[(size_t)j]; } }
  Rule() { double y[5]; for (int i = 0; i < NN; ++i) x[i] = 0.5 * (1 - std::cos(PI * i / (NN - 1))); for (int i = 0; i < 5; ++i) y[i] = x[2 * i]; weights(x, NN, &W9[0][0]); weights(y, 5, &W5[0][0]); const double z[3] = {y[0], y[2], y[4]}; weights(z, 3, &W3[0][0]); }
  double at(double ta, double tb, int i) const { return i == 0 ? ta : i == NN - 1 ? tb : ta < tb ? ta + (tb - ta) * x[i] : tb + (ta - tb) * x[NN - 1 - i]; }  // the same places whichever way the piece runs
};
inline const Rule& rule() { static const Rule r; return r; }

// the parameters of points on a surface, one after the other along an edge
// Is the surface folded along the knot that ends at t[last] of its direction d (0: u, 1: v), or does it only have the knots for it? The control points on either side of the line say it: a fold where the ways to
// the line and from it do not go on straight, in any row
inline bool foldedAt(const Surf& s, int d, int last) { const Knots &K = d ? s.kv : s.ku, &L = d ? s.ku : s.kv; const int n = K.count(), m = L.count(); int i = last - K.deg; const bool ends = i <= 0 || i >= n - 1; if (ends && !(d ? s.closedV : s.closedU)) return false; auto cp = [&](int a, int b) { return s.cp[d ? (size_t)b * (size_t)n + (size_t)a : (size_t)a * (size_t)m + (size_t)b]; };
  for (int b = 0; b < m; ++b) { const P3 x = (ends ? cp(n - 1, b) - cp(n - 2, b) : cp(i, b) - cp(i - 1, b)), y = ends ? cp(1, b) - cp(0, b) : cp(i + 1, b) - cp(i, b); const double l = norm(x) * norm(y); if (l > 0 && (norm(cross(x, y)) > 1e-7 * l || dot(x, y) < 0)) return true; if (!(l > 0) && norm(x) + norm(y) > 0) return true; }
  return false; }
struct Finder { const Surf& s; double eps; std::vector<double> fold[2];  // fold: the knots (of u, of v) along which the surface is folded
  Finder(const Surf& s_, double eps_) : s(s_), eps(eps_) { if (s.kind != Surf::BSpline) return; for (int d = 0; d < 2; ++d) { const Knots& K = d ? s.kv : s.ku; const bool turns = d ? s.closedV : s.closedU; for (size_t i = 0, j; i < K.t.size(); i = j) { for (j = i; j < K.t.size() && K.t[j] == K.t[i];) ++j; const double x = K.t[i]; if ((int)(j - i) >= K.deg && x < K.hi() && (x > K.lo() || (turns && x == K.lo())) && foldedAt(s, d, (int)j - 1)) fold[d].push_back(x); } } }
  UV at(const P3& p, const UV* hint) const { const UV q = nearest(p, hint); return fold[0].empty() && fold[1].empty() ? q : inFold(p, q); }
  // Outside a fold the nearest place is the fold itself, for a while: there the square is not smooth, and Newton steps from the one side to the other and back. So for a point beside the surface the folds on
  // either side of the foot are looked at, along each of them, and what is nearer is taken
  UV inFold(const P3& p, UV q) const { double d = dist(s.evalB(q.u, q.v, nullptr), p); if (d <= 1e-3 * eps) return q; const UV q0 = q;
    for (int w = 0; w < 2; ++w) { const std::vector<double>& F = fold[w]; if (F.empty()) continue; const Knots &K = w ? s.kv : s.ku, &L = w ? s.ku : s.kv; const bool turns = w ? s.closedV : s.closedU, on = w ? s.closedU : s.closedV; const double T = K.hi() - K.lo(), x = w ? q0.v : q0.u, n = turns ? T * std::floor((x - K.lo()) / T) : 0; const size_t i = (size_t)(std::upper_bound(F.begin(), F.end(), x - n) - F.begin());
      double k[2]; int m = 0; if (i > 0) k[m++] = F[i - 1] + n; else if (turns) k[m++] = F.back() + n - T; if (i < F.size()) k[m++] = F[i] + n; else if (turns) k[m++] = F[0] + n + T;
      for (int j = 0; j < m; ++j) { if (std::fabs(k[j] - x) > 0.5 * T) continue;  // (with one fold only the two are the same place, a turn apart)
        double y = w ? q0.u : q0.v; const double y0 = y; auto at = [&](double t) { return w ? UV{t, k[j]} : UV{k[j], t}; }; for (int it = 0; it < 20; ++it) { P3 D[5]; const UV a = at(y); const P3 e = s.evalB(a.u, a.v, D) - p; const P3& g = D[w ? 0 : 1]; const double g2 = dot(g, g), c = g2 + dot(e, D[w ? 2 : 4]), o = y; if (!(g2 > 0)) break; y -= dot(e, g) / (c > 0.1 * g2 ? c : g2); if (!on) y = std::min(std::max(y, L.lo()), L.hi()); if (std::fabs(y - o) <= 1e-14 * (L.hi() - L.lo())) break; }
        const UV a = at(y); const double z = dist(s.evalB(a.u, a.v, nullptr), p); if (z < d * (1 - 1e-12) && std::fabs(y - y0) <= 0.5 * (L.hi() - L.lo())) { d = z; q = a; } } }
    return q; }
  UV nearest(const P3& p, const UV* hint) const {
    if (s.kind != Surf::BSpline || !hint) return s.nearest(p, hint);
    auto close = [&](UV q) { if (s.closedU) q.u += s.periodU() * std::round((hint->u - q.u) / s.periodU()); if (s.closedV) q.v += s.periodV() * std::round((hint->v - q.v) / s.periodV()); return q; };
    UV q = *hint; double off = 1e300; s.newtonB(p, q, &off); if (off <= 0.5 * eps) return close(q); const double d = dist(s.evalB(q.u, q.v, nullptr), p); if (d <= eps || s.noneHalfAsNear(p, q, d)) return close(q);  // (the search may go all the way round: the turn is taken out)
    const UV r = s.nearest(p); return dist(s.evalB(r.u, r.v, nullptr), p) < 0.5 * d ? close(r) : close(q); } };

// the sides of a B-spline surface that are one point: 0 u = lo, 1 u = hi, 2 v = lo, 3 v = hi
inline void degenerateSides(const Surf& s, double eps, bool out[4]) {
  for (int i = 0; i < 4; ++i) out[i] = false;
  if (s.kind != Surf::BSpline) return;
  for (int k = 0; k < 4; ++k) { const Knots& K = k < 2 ? s.kv : s.ku; const double fix = k == 0 ? s.ku.lo() : k == 1 ? s.ku.hi() : k == 2 ? s.kv.lo() : s.kv.hi(); P3 a; bool same = true;
    for (int i = 0; i <= 8 && same; ++i) { const double t = K.lo() + (K.hi() - K.lo()) * i / 8.0; const P3 p = k < 2 ? s.evalB(fix, t, nullptr) : s.evalB(t, fix, nullptr); if (!i) a = p; else if (dist(a, p) > eps) same = false; }
    out[k] = same; } }

// Does a parameter lie at a knot (at: that one, on the same turn)? The surface may go on from there at another pace, as the wall over a line and an arc that meet smoothly: what is summed along a piece
// that ends there is taken from the side of the piece. From the other side, the error does not go away however finely the piece is cut (it was up to 3e-8 of the volume of a loft)
inline bool atKnot(const Knots& K, bool round, double a, double* at = nullptr) {
  const double T = K.hi() - K.lo(), n = round ? std::floor((a - K.lo()) / T) : 0; const double x = std::min(std::max(a - n * T, K.lo()), K.hi()); const size_t i = (size_t)K.span(x); for (size_t k : {i, i + 1}) if (std::fabs(x - K.t[k]) <= 1e-10 * T) { if (at) *at = K.t[k] + n * T; return true; } return false; }

// the density (x - c) . (Su x Sv) and |Su x Sv|, integrated in one direction
struct Form { static constexpr int N = 6, W = 3, LOOK[4] = {0, 3, 4, 5}; static double scale(int k, double size) { return k ? size : 1; }  // N: how many are integrated at once, the first W of them are not 0 over a whole closed surface; LOOK: those the refinement goes by, scale: to one unit
  const Surf& s; P3 D; P3 c; bool turned = false, wantArea = true; double from = 0;
  double dx = 0, dy = 0, dz = 0, k = 0;
  // B-spline: (x - c, 1) w of the control points, a: the fixed direction, b: the integrated one
  mutable int side = 0;  // at a knot of ka: the surface just after it (1) or before it (-1), which may go on at another pace; 0: as Knots::span has it
  Knots ka, kb; std::vector<std::array<double, 4>> h; double sign = 1; int gn = 4; mutable std::vector<std::vector<double>> whole_; struct Bit { int i = -1; double lo = 0, hi = 0; std::vector<double> w; }; mutable Bit bit_[4]; mutable int turn_ = 0;  // whole_: the basis at the Gauss points of a whole span, once it was asked for; bit_: of the pieces of spans asked for last (along a line of the surface it is the same one or two again and again)
  Form(const Surf& s_, const P3& c_, bool turned_, bool area) : s(s_), D(s_.f.o - c_), c(c_), turned(turned_), wantArea(area) {
    dx = dot(D, s.f.x); dy = dot(D, s.f.y); dz = dot(D, s.f.z); if (s.kind == Surf::Cone) k = std::tan(s.r2);
    if (s.kind == Surf::BSpline) { ka = turned ? s.kv : s.ku; kb = turned ? s.ku : s.kv; sign = turned ? -1 : 1; const int na = ka.count(), nb = kb.count(); h.resize((size_t)na * (size_t)nb);
      for (int i = 0; i < na; ++i) for (int j = 0; j < nb; ++j) { const size_t id = turned ? (size_t)j * (size_t)na + (size_t)i : (size_t)i * (size_t)nb + (size_t)j; const double w = s.w.empty() ? 1 : s.w[id]; const P3 q = (s.cp[id] - c) * w; h[(size_t)i * (size_t)nb + (size_t)j] = {q.x, q.y, q.z, w}; }
      gn = std::min(20, s.w.empty() ? (3 * kb.deg + 1) / 2 + (wantArea ? 8 : 0) : kb.deg + (wantArea ? 10 : 6));  // (the area element is a root of a polynomial)
    } }

  void sided(int x) const { side = x; }
  bool corner(double u, double v) const { return s.kind == Surf::BSpline && atKnot(ka, turned ? s.closedV : s.closedU, turned ? v : u); }  // may the two sides differ there
  // o[0]: of the density, o[1]: of the area element, o[2]: of 1, o[3..5]: of Su x Sv (in the frame of the surface; B-spline: as it is), at (u, v), integrated from `from`
  void at(double u, double v, double o[6]) const {
    if (s.kind == Surf::BSpline) { spline(turned ? v : u, turned ? u : v, o); return; }
    if (s.kind == Surf::Plane) { const double t = turned ? u - from : v - from; o[0] = dz * t; o[1] = o[2] = o[5] = t; o[3] = o[4] = 0; return; }
    double cu, su; cosSin(u, cu, su); const double De = dx * cu + dy * su;
    if (s.kind == Surf::Torus && turned) { double cv, sv; cosSin(v, cv, sv); const double m = s.r2, q = s.r + m * cv, t = u - from;
      o[0] = q * m * (cv * (dx * (su - std::sin(from)) - dy * (cu - std::cos(from))) + (dz * sv + s.r * cv + m) * t); o[1] = q * m * t; o[2] = t; o[3] = q * m * cv * (su - std::sin(from)); o[4] = -q * m * cv * (cu - std::cos(from)); o[5] = q * m * sv * t; return; }
    const double t = v - from; o[2] = t;
    if (s.kind == Surf::Cylinder) { o[0] = s.r * (De + s.r) * t; o[1] = s.r * t; o[3] = cu * o[1]; o[4] = su * o[1]; o[5] = 0; return; }
    if (s.kind == Surf::Cone) { const double iq = t * (s.r + 0.5 * k * (v + from)); o[0] = (De - k * dz + s.r) * iq; o[1] = std::fabs(iq) * std::sqrt(1 + k * k) * (t < 0 ? -1 : 1); o[3] = cu * iq; o[4] = su * iq; o[5] = -k * iq; return; }
    double sv, cv, s0, c0; cosSin(v, cv, sv); cosSin(from, c0, s0); const double i1 = sv - s0, icc = 0.5 * t + 0.5 * (sv * cv - s0 * c0), isc = 0.5 * (sv * sv - s0 * s0);  // integrals of cos, cos^2, sin cos
    if (s.kind == Surf::Sphere) { o[0] = s.r * s.r * (De * icc + dz * isc + s.r * i1); o[1] = s.r * s.r * i1; o[3] = s.r * s.r * cu * icc; o[4] = s.r * s.r * su * icc; o[5] = s.r * s.r * isc; return; }
    const double R = s.r, m = s.r2, A = De + R, is = c0 - cv; o[0] = m * (R * A * i1 + R * dz * is + R * m * t + m * A * icc + m * dz * isc + m * m * i1); o[1] = m * (R * t + m * i1); o[3] = m * cu * (R * i1 + m * icc); o[4] = m * su * (R * i1 + m * icc); o[5] = m * (R * is + m * isc); }

  void row(double a, std::vector<std::array<double, 8>>& r, int j0 = 0, int j1 = 1 << 30) const {  // the control points of the line at a, and of its derivative across
    const double T = ka.hi() - ka.lo(); if (turned ? s.closedV : s.closedU) a -= T * std::floor((a - ka.lo()) / T);
    a = std::min(std::max(a, ka.lo()), ka.hi()); int sa = ka.span(a); if (side) { const double near = 1e-10 * T; const bool round = turned ? s.closedV : s.closedU; const auto at = [&](int i) { return ka.t[(size_t)i]; };
      if (side > 0 && at(sa + 1) - a <= near) { if (sa + 1 < ka.count()) { a = at(sa + 1); sa = ka.span(a); } else if (round) { a = ka.lo(); sa = ka.span(a); } }
      else if (side < 0 && a - at(sa) <= near) { if (sa > ka.deg) { a = at(sa); --sa; while (sa > ka.deg && !(at(sa + 1) > at(sa))) --sa; } else if (round) { a = ka.hi(); sa = ka.span(a); } } }
    const int nb = kb.count(); j1 = std::min(j1, nb - 1); double B[3][26]; ka.basisTo<1>(sa, a, B); r.assign((size_t)nb, std::array<double, 8>{});
    for (int i = 0; i <= ka.deg; ++i) { const size_t base = (size_t)(sa - ka.deg + i) * (size_t)nb; for (int j = j0; j <= j1; ++j) for (int q = 0; q < 4; ++q) { r[(size_t)j][(size_t)q] += B[0][i] * h[base + (size_t)j][(size_t)q]; r[(size_t)j][(size_t)q + 4] += B[1][i] * h[base + (size_t)j][(size_t)q]; } } }
  void part(const std::vector<std::array<double, 8>>& r, double b0, double b1, double o[5]) const {  // b0 <= b1, in the range; o[2..4]: of Su x Sv
    const std::vector<double>&gx = gaussTable().x[gn], &gw = gaussTable().w[gn];
    for (int i = kb.deg; i < kb.count(); ++i) { const double lo = std::max(b0, kb.t[(size_t)i]), hi = std::min(b1, kb.t[(size_t)i + 1]); if (!(hi > lo)) continue;
      const bool all = lo == kb.t[(size_t)i] && hi == kb.t[(size_t)i + 1]; const int D1 = kb.deg + 1; const std::vector<double>* W = nullptr;
      auto fill = [&](std::vector<double>& w) { w.resize((size_t)(gn * 2 * D1)); for (int g = 0; g < gn; ++g) { double B[3][26]; kb.basisTo<1>(i, lo + (hi - lo) * gx[(size_t)g], B); for (int j = 0; j < D1; ++j) { w[(size_t)((2 * g) * D1 + j)] = B[0][j]; w[(size_t)((2 * g + 1) * D1 + j)] = B[1][j]; } } };
      if (all) { if (whole_.empty()) whole_.resize((size_t)kb.count()); std::vector<double>& w = whole_[(size_t)i]; if (w.empty()) fill(w); W = &w; }
      else { for (const Bit& x : bit_) if (x.i == i && x.lo == lo && x.hi == hi) { W = &x.w; break; } if (!W) { Bit& x = bit_[turn_]; turn_ = (turn_ + 1) % 4; x.i = i; x.lo = lo; x.hi = hi; fill(x.w); W = &x.w; } }
      for (int g = 0; g < gn; ++g) { const double *B0 = W->data() + 2 * g * D1, *B1 = B0 + D1; Pack4 A, X, Y;
        for (int j = 0; j <= kb.deg; ++j) { const double* const p = r[(size_t)(i - kb.deg + j)].data(); const Pack2 a = pack2(p[0], p[1]), b = pack2(p[2], p[3]); A.add(a, b, B0[j]); X.add(pack2(p[4], p[5]), pack2(p[6], p[7]), B0[j]); Y.add(a, b, B1[j]); }
        const double iw = 1 / A.w(), f = gw[(size_t)g] * (hi - lo); const P3 S = A.xyz() * iw, sa = (X.xyz() - S * X.w()) * iw, sb = (Y.xyz() - S * Y.w()) * iw;
        const P3 N = cross(sa, sb) * (sign * f); o[0] += dot(S, N); o[2] += N.x; o[3] += N.y; o[4] += N.z; if (wantArea) o[1] += norm(N); } } }
  void spline(double a, double b, double o[6]) const {
    static thread_local std::vector<std::array<double, 8>> r; o[2] = b - from; double b0 = from, b1 = b, sg = 1; if (b1 < b0) { std::swap(b0, b1); sg = -1; }
    if (turned ? s.closedU : s.closedV) row(a, r); else row(a, r, kb.span(std::min(std::max(b0, kb.lo()), kb.hi())) - kb.deg, kb.span(std::min(std::max(b1, kb.lo()), kb.hi())));
    const double lo = kb.lo(), hi = kb.hi(), T = hi - lo; double q[5] = {0, 0, 0, 0, 0};
    if (turned ? s.closedU : s.closedV) { const double n0 = std::floor((b0 - lo) / T), n1 = std::floor((b1 - lo) / T); b0 -= n0 * T; b1 -= n1 * T; const double n = std::min(1e6, n1 - n0);
      if (n <= 0) part(r, b0, b1, q); else { part(r, b0, hi, q); part(r, lo, b1, q); if (n > 1) { double w[5] = {0, 0, 0, 0, 0}; part(r, lo, hi, w); for (int i = 0; i < 5; ++i) q[i] += (n - 1) * w[i]; } } }
    else part(r, std::min(std::max(b0, lo), hi), std::min(std::max(b1, lo), hi), q);
    o[0] = sg * q[0]; o[1] = sg * q[1]; for (int i = 2; i < 5; ++i) o[i + 1] = sg * q[i]; }
  void whole(double o[3]) const {  // the whole surface
    o[0] = o[1] = o[2] = 0; if (s.kind == Surf::Sphere) { o[0] = 4 * PI * s.r * s.r * s.r; o[1] = 4 * PI * s.r * s.r; o[2] = TWO_PI * PI; return; }
    if (s.kind == Surf::Torus) { o[0] = 6 * PI * PI * s.r * s.r2 * s.r2; o[1] = 4 * PI * PI * s.r * s.r2; o[2] = TWO_PI * TWO_PI; return; }
    if (s.kind != Surf::BSpline) return;
    const std::vector<double>&gx = gaussTable().x[std::min(20, ka.deg + 6)], &gw = gaussTable().w[std::min(20, ka.deg + 6)]; std::vector<std::array<double, 8>> r;
    for (int i = ka.deg; i < ka.count(); ++i) { const double l = ka.t[(size_t)i], d = ka.t[(size_t)i + 1] - l; if (d > 0) for (size_t g = 0; g < gx.size(); ++g) { row(l + d * gx[g], r); double q[5] = {0, 0, 0, 0, 0}; part(r, kb.lo(), kb.hi(), q); o[0] += d * gw[g] * q[0]; o[1] += d * gw[g] * q[1]; } }
    o[2] = (ka.hi() - ka.lo()) * (kb.hi() - kb.lo()); }
};

struct Piece { const Edge* e = nullptr; double ta = 0, tb = 0; UV q[NN]; P3 x[NN]; bool bare = false; };  // x: the points of the edge, q: where they are on the surface; bare: only every other one was looked for
struct FaceMeasure { double vol3 = 0, area = 0, uv = 0; int turnsU = 0, turnsV = 0; bool ok = true; const char* why = ""; Box box; P3 n;
  double ulo = 0, uhi = 0, vlo = 0, vhi = 0; P3 rim; double strips = 0; double bare() const { return vol3 - strips; } };  // vol3: three times the face's part of the volume (from c), with the strips between its edges and the surface; strips: these alone, bare(): without them (what shows a gap: with them every gap is shut). n: the integral of the outer normal, rim: that of the strips (from c + d the volume is vol3 - d . (n + rim)). uv: the area in (u, v), more than 0 where flip and the rings agree

// what rounding leaves of a point of the surface, where it is far from the origin (a side drawn together to a point is not one closer than that)
inline double roundOff(const Surf& s) { double m = 0; for (const P3& p : s.cp) m = std::max({m, std::fabs(p.x), std::fabs(p.y), std::fabs(p.z)}); return 64 * 2.220446049250313e-16 * m; }
struct Tracer { const Surf& s; Finder find; bool deg[4]; double small; mutable Follow line; Tracer(const Surf& s_, double size, double noise = 0) : s(s_), find(s_, 1e-7 * size), small(1e-9 * size), line(s_) { degenerateSides(s, small + std::max(roundOff(s), noise), deg); }
  // at a pole: which of the two parameters says nothing there (0: neither, 1: u, 2: v)
  int pole(const UV& q) const {
    if (s.kind == Surf::Sphere) return std::fabs(std::cos(q.v)) * s.r <= small ? 1 : 0;
    if (s.kind == Surf::Cone) return std::fabs(s.r + q.v * std::tan(s.r2)) <= small ? 1 : 0;
    if (s.kind == Surf::BSpline) { const double eu = 1e-6 * s.periodU(), ev = 1e-6 * s.periodV(); if ((deg[2] && q.v - s.kv.lo() <= ev) || (deg[3] && s.kv.hi() - q.v <= ev)) return 1; if ((deg[0] && q.u - s.ku.lo() <= eu) || (deg[1] && s.ku.hi() - q.u <= eu)) return 2; }
    return 0; }
  // (the face on the other side of the edge runs the other way: it asks for the very same points, which are kept, Curve::Seen)
  // whole: the piece that p is a half of (0 or 1), found already: on a free form its ends and its middle are not looked for again
  void fill(Piece& p, const UV* hint, const Piece* whole = nullptr, int half = 0, bool bare = false) const {
    if (s.kind != Surf::BSpline || deg[0] || deg[1] || deg[2] || deg[3]) whole = nullptr;  // (where a side is one point, a parameter may say nothing)
    p.bare = bare && whole;
    const Rule& R = rule(); int pl[NN]; bool any = false; const UV* const from = hint; const bool plain = s.kind == Surf::BSpline && !(deg[0] || deg[1] || deg[2] || deg[3]);  // (plain: an edge straight over the parameters is followed, Follow)
    double ts[NN]; for (int i = 0; i < NN; ++i) { const double t = R.at(p.ta, p.tb, i); ts[i] = t; if (whole && (i == 0 || i == NN - 1)) { const int w = (half + (i ? 1 : 0)) * (NN / 2); p.q[i] = whole->q[w]; p.x[i] = whole->x[w]; hint = &p.q[i]; pl[i] = 0; continue; } if (p.bare && i % 2) continue;
      p.x[i] = p.e->c.eval(t); if (plain && line.c == &p.e->c && line.at(t, p.x[i], p.q[i])) { if (hint) { if (s.closedU) p.q[i].u += s.periodU() * std::round((hint->u - p.q[i].u) / s.periodU()); if (s.closedV) p.q[i].v += s.periodV() * std::round((hint->v - p.q[i].v) / s.periodV()); } hint = &p.q[i]; pl[i] = 0; continue; }
      if (plain && hint && line.is(*hint, p.x[i])) p.q[i] = *hint; else p.q[i] = find.at(p.x[i], hint); if (plain && line.c != &p.e->c) line.from(p.e->c, t, p.q[i]); hint = &p.q[i]; pl[i] = pole(p.q[i]); if (pl[i]) any = true; }
    if (p.bare) return;
    // a first point with more than one (u, v): in a strip of the surface drawn together to a line (a chain that stays at one point for a while). Followed from
    // the point before it, it may lie across the strip from the rest, and the piece jumps there, which the sum along it takes for smooth, however finely it
    // is cut. Where the first step is far longer than the others, the first point is found again from the second; the caller integrates the way along the strip.
    // Only where all the way between the two lies at that one point (the strip): a side of a surface no longer drawn together (a pole moved away) is left
    // as it is, and the sums tell it
    if (!pl[0] && !pl[1]) {
      auto step = [&](int i) { return (std::fabs(p.q[i].u - p.q[i - 1].u) + std::fabs(p.q[i].v - p.q[i - 1].v)) / (std::fabs(ts[i] - ts[i - 1]) + 1e-300); };
      double rest = 0; for (int i = 2; i < NN; ++i) rest = std::max(rest, step(i));
      const double jump = std::fabs(p.q[1].u - p.q[0].u) + std::fabs(p.q[1].v - p.q[0].v);
      if (step(1) > 8 * rest && jump > 1e-6 * (s.periodU() + s.periodV())) {
        const P3 a = p.e->c.eval(ts[0]); const UV b = find.at(a, &p.q[1]);
        const double nb = std::fabs(p.q[1].u - b.u) + std::fabs(p.q[1].v - b.v);
        bool one = nb < 0.5 * jump; for (int k = 0; k <= 8 && one; ++k) { const double w = k / 8.0; one = dist(s.eval(p.q[0].u + w * (b.u - p.q[0].u), p.q[0].v + w * (b.v - p.q[0].v)), a) <= find.eps; }
        if (one) p.q[0] = b; } }
    if (!any) return;
    // (all of it as good as in the pole: the parameter that says nothing there stays what it was before)
    { bool all = true; for (int i = 0; i < NN; ++i) all = all && pl[i] == pl[0]; if (all) { const double x = pl[0] == 1 ? (from ? from->u : p.q[0].u) : (from ? from->v : p.q[0].v); for (int i = 0; i < NN; ++i) (pl[0] == 1 ? p.q[i].u : p.q[i].v) = x; return; } }
    for (int i = 0; i < NN; ++i) if (pl[i]) { int j = i; while (j < NN && pl[j]) ++j; if (j == NN) { j = i; while (j >= 0 && pl[j]) --j; } if (j < 0) continue; if (pl[i] == 1) p.q[i].u = p.q[j].u; else p.q[i].v = p.q[j].v; pl[i] = 0; }
    // (after a pole the rest was followed from a parameter that said nothing: take the turns out)
    for (int i = 1; i < NN; ++i) { if (s.periodicU()) p.q[i].u += s.periodU() * std::round((p.q[i - 1].u - p.q[i].u) / s.periodU()); if (s.periodicV()) p.q[i].v += s.periodV() * std::round((p.q[i - 1].v - p.q[i].v) / s.periodV()); } }
  void rest(Piece& p) const { if (p.bare) for (int i = 1; i < NN; i += 2) { p.x[i] = p.e->c.eval(rule().at(p.ta, p.tb, i)); p.q[i] = find.at(p.x[i], &p.q[i - 1]); } p.bare = false; }
  // the places where the foot of an edge beside the surface comes to a knot across which the surface may bend (over the others its second derivatives go on), and where it leaves it: at a fold the feet stay for a
  // while. A sum over a piece with such a place in it may look settled and not be. at: feet known already, one after the other; t: increasing, cut there too
  void bends(const Edge& e, const std::vector<std::pair<double, UV>>& at, std::vector<double>& t) const { if (s.kind != Surf::BSpline) return; std::vector<double> kn[2]; for (int d = 0; d < 2; ++d) { const Knots& K = d ? s.kv : s.ku; const bool turns = d ? s.closedV : s.closedU; for (int i = 0, j; i < (int)K.t.size(); i = j) { for (j = i; j < (int)K.t.size() && K.t[(size_t)j] == K.t[(size_t)i];) ++j; const double x = K.t[(size_t)i]; if (j - i >= K.deg - 1 && x >= K.lo() && x < K.hi() && (turns || x > K.lo())) kn[d].push_back(x); } }
    if (kn[0].empty() && kn[1].empty()) return; const size_t was = t.size(); const double w = std::fabs(e.t1 - e.t0);
    for (size_t i = 0; i + 1 < at.size(); ++i) { const UV &a = at[i].second, &q = at[i + 1].second; for (int d = 0; d < 2; ++d) { const Knots& K = d ? s.kv : s.ku; const double T = K.hi() - K.lo(), x0 = d ? a.v : a.u, x1 = d ? q.v : q.u, eps = 1e-10 * T; const bool turns = d ? s.closedV : s.closedU; const double up = x1 > x0 ? 1 : -1, lo = std::min(x0, x1), hi = std::max(x0, x1); if (hi - lo <= eps || hi - lo > T) continue;
        const int n0 = turns ? (int)std::floor((lo - eps - K.lo()) / T) : 0, n1 = turns ? (int)std::floor((hi + eps - K.lo()) / T) : 0; for (int n = n0; n <= n1; ++n) for (double k : kn[d]) { const double z = k + n * T; if (z < lo - eps || z > hi + eps) continue;
          for (int out = 0; out < 2; ++out) { if (std::fabs((out ? x1 : x0) - z) <= eps) continue;  // (it ends there, or begins there)
            // (how far it is from coming to the knot, or past it: less than 0 at l, not at h. The straight line between the two says where next, every third time the middle)
            const double to = out ? eps : -eps, least = 1e-13 * w; auto far = [&](const UV& c) { return up * ((d ? c.v : c.u) - z) - to; }; double l = at[i].first, h = at[i + 1].first, fl = far(a), fh = far(q); UV b = a; if (!(fl < 0) || !(fh >= 0)) continue;
            for (int it = 0; it < 80 && std::fabs(h - l) > least; ++it) { double y = it % 3 == 2 || !(fh > fl) ? 0.5 : -fl / (fh - fl); const double g = 0.4 * least / std::fabs(h - l); y = std::min(std::max(y, g), 1 - g); const double m = l + y * (h - l); const UV c = find.at(e.c.eval(m), &b); const double x = far(c); if (x < 0) { l = m; fl = x; b = c; } else { h = m; fh = x; } } t.push_back(0.5 * (l + h)); } } } }
    if (t.size() == was) return; std::sort(t.begin(), t.end()); std::vector<double> k{t[0]}; for (double x : t) if (x > k.back() + 1e-12 * w) k.push_back(x); if (k.size() > 1) k.back() = t.back(); t.swap(k); }
  static int parts(const Edge& e) {
    const Curve& c = e.c; if (c.kind == Curve::Line) return 1; if (c.kind == Curve::Circle || c.kind == Curve::Ellipse) return std::max(1, (int)std::ceil((e.t1 - e.t0) / (0.5 * PI) - 1e-9));
    if (c.kind == Curve::Chain) return std::max(1, (int)std::ceil(e.t1 - e.t0 - 1e-9));  // (smooth only between two points)
    int n = 0; for (int i = c.k.deg; i < c.k.count(); ++i) if (c.k.t[(size_t)i + 1] > c.k.t[(size_t)i] && c.k.t[(size_t)i + 1] > e.t0 && c.k.t[(size_t)i] < e.t1) ++n;
    return std::max(e.v0 == e.v1 ? 4 : 2, std::min(c.k.deg == 1 ? 100000 : 12, n)); }
  static void cuts(const Edge& e, std::vector<double>& t, bool fine = false) {  // fine: at every knot as well
    const int n = parts(e); t.clear(); t.push_back(e.t0); std::vector<double> k;
    if (e.c.kind == Curve::Chain) { const double w = 1e-9 * (e.t1 - e.t0); for (double x = std::floor(e.t0) + 1; x < e.t1 - w; x += 1) if (x > e.t0 + w) t.push_back(x); t.push_back(e.t1); return; }  // (at every one of its points, where it has a corner: an edge may begin between two of them)
    if (e.c.kind == Curve::BSpline) { for (int i = e.c.k.deg; i <= e.c.k.count(); ++i) { const double x = e.c.k.t[(size_t)i]; if (x > e.t0 + 1e-9 * (e.t1 - e.t0) && x < e.t1 - 1e-9 * (e.t1 - e.t0) && (k.empty() || x > k.back())) k.push_back(x); }
      if (fine && (int)k.size() + 1 >= n) { t.insert(t.end(), k.begin(), k.end()); t.push_back(e.t1); return; }
      if ((int)k.size() + 1 >= n) { for (int i = 1; i < n; ++i) t.push_back(k[(size_t)((long long)i * (long long)k.size() / n)]); t.erase(std::unique(t.begin(), t.end()), t.end()); t.push_back(e.t1); return; } }
    for (int i = 1; i < n; ++i) { double x = e.t0 + (e.t1 - e.t0) * i / n; if (x > t.back() && x < e.t1) t.push_back(x); }
    t.push_back(e.t1); if (fine && !k.empty()) { t.insert(t.end(), k.begin(), k.end()); std::sort(t.begin(), t.end()); t.erase(std::unique(t.begin(), t.end(), [&](double a, double b) { return b - a <= 1e-9 * (e.t1 - e.t0); }), t.end()); t.back() = e.t1; } }
};

inline UV gapTo(const Surf& s, const UV& a, UV b) {  // b, next to a
  if (s.periodicU()) b.u += s.periodU() * std::round((a.u - b.u) / s.periodU());
  if (s.periodicV()) b.v += s.periodV() * std::round((a.v - b.v) / s.periodV());
  return b; }

// The interval of a . dir over the turn u0..u1 (e(u) = x cos u + y sin u)
inline void turnRange(double a, double b, double u0, double u1, double& lo, double& hi) {
  const double h = std::hypot(a, b), ph = std::atan2(b, a); if (u1 - u0 >= TWO_PI) { lo = -h; hi = h; return; }
  const double p = h * std::cos(u0 - ph), q = h * std::cos(u1 - ph); lo = std::min(p, q); hi = std::max(p, q);
  if (std::floor((u1 - ph) / TWO_PI) > std::floor((u0 - ph) / TWO_PI) || u0 == ph) hi = h;
  if (std::floor((u1 - ph - PI) / TWO_PI) > std::floor((u0 - ph - PI) / TWO_PI)) lo = -h; }
inline void patchBox(const Surf& s, double u0, double u1, double v0, double v1, Box& B) {
  if (s.kind == Surf::Plane) { for (double u : {u0, u1}) for (double v : {v0, v1}) B.add(s.eval(u, v)); return; }
  if (s.kind == Surf::BSpline) { const Knots&a = s.ku, &b = s.kv; const bool all = u0 < a.lo() || u1 > a.hi() || v0 < b.lo() || v1 > b.hi(); const int i0 = all ? 0 : a.span(u0) - a.deg, i1 = all ? a.count() - 1 : a.span(u1), j0 = all ? 0 : b.span(v0) - b.deg, j1 = all ? b.count() - 1 : b.span(v1);
    for (int i = i0; i <= i1; ++i) for (int j = j0; j <= j1; ++j) B.add(s.cp[(size_t)(i * b.count() + j)]); return; }
  double L[3], H[3]; const double o[3] = {s.f.o.x, s.f.o.y, s.f.o.z}, X[3] = {s.f.x.x, s.f.x.y, s.f.x.z}, Y[3] = {s.f.y.x, s.f.y.y, s.f.y.z}, Z[3] = {s.f.z.x, s.f.z.y, s.f.z.z};
  double q0, q1, z0, z1;  // the range of the distance from the axis, of the height
  if (s.kind == Surf::Cylinder || s.kind == Surf::Cone) { const double k = s.kind == Surf::Cone ? std::tan(s.r2) : 0; q0 = s.r + v0 * k; q1 = s.r + v1 * k; if (q0 > q1) std::swap(q0, q1); z0 = v0; z1 = v1; }
  else { const double R = s.kind == Surf::Torus ? s.r : 0, m = s.kind == Surf::Torus ? s.r2 : s.r; turnRange(m, 0, v0, v1, q0, q1); q0 += R; q1 += R; turnRange(0, m, v0, v1, z0, z1); }
  for (int c = 0; c < 3; ++c) { double a, b; turnRange(X[c], Y[c], u0, u1, a, b); const double p[4] = {q0 * a, q0 * b, q1 * a, q1 * b}, z[2] = {z0 * Z[c], z1 * Z[c]}; L[c] = o[c] + *std::min_element(p, p + 4) + std::min(z[0], z[1]); H[c] = o[c] + *std::max_element(p, p + 4) + std::max(z[0], z[1]); }
  B.add({L[0], L[1], L[2]}); B.add({H[0], H[1], H[2]}); }

// The same sphere with its poles away from the edges of the face: close by a pole the longitude turns at once.
inline Surf awayFromPoles(const Solid& S, const Face& F) {
  std::vector<P3> d; for (const Ring& r : F.rings) for (const Half& h : r.h) { const Edge& e = S.e[(size_t)h.e]; const int n = e.c.kind == Curve::Chain ? (int)e.c.pts.size() - 1 : 24; for (int i = 0; i <= n; ++i) d.push_back(unit((e.c.kind == Curve::Chain ? e.c.pts[(size_t)i] : e.c.eval(e.t0 + (e.t1 - e.t0) * i / n)) - F.s.f.o)); }
  auto far = [&](const P3& z) { double m = 1; for (const P3& x : d) m = std::min(m, 1 - std::fabs(dot(x, z))); return m; }; if (d.empty() || far(F.s.f.z) > 0.03) return F.s;
  P3 best = F.s.f.z; double b = far(best); for (int i = 0; i < 200 && b < 0.1; ++i) { const double z = (i + 0.5) / 200, q = std::sqrt(1 - z * z), a = i * 2.399963229728653; const P3 v = F.s.f.x * (q * std::cos(a)) + F.s.f.y * (q * std::sin(a)) + F.s.f.z * z; const double f = far(v); if (f > b) { b = f; best = v; } }
  Surf s = F.s; s.f.z = unit(best); s.f.x = unit(cross(std::fabs(dot(s.f.z, F.s.f.x)) < 0.8 ? F.s.f.x : F.s.f.y, s.f.z)); s.f.y = cross(s.f.z, s.f.x); return s; }

// An edge that does not lie on the surface: the face ends at the feet of its points, and between those and the edge a strip is missing. Its neighbour ends at the same edge,
// so with the strips the solid is shut, whatever the gaps: the volume hangs neither on c nor on how far a surface happens to reach past the edge (it is written wider than it was
// read, and was another solid by 1.5e-5 when read back: 0.007 of 1,200 all round a tube). n is that of the face alone: what is not shut is told by it.
// Lines from x(t) on the edge to its foot, d(t) = foot - x: three times the volume is - of ((x - c) x d) . (x + d / 2)' dt, the normal (x + d / 2)' x d dt
struct Strip { double v = 0; P3 n{0, 0, 0}; };  // three times the volume, the normal
inline Strip strip(const Piece& p, const P3& c, const P3* at) {  // at: the points of the surface at p.q
  const Rule& R = rule(); P3 d[NN], m[NN]; Strip r; for (int i = 0; i < NN; ++i) { d[i] = at[i] - p.x[i]; m[i] = p.x[i] + d[i] * 0.5; }
  for (int i = 0; i < NN; ++i) { P3 g{0, 0, 0}; for (int j = 1; j < NN; ++j) g = g + (m[j] - m[0]) * R.W9[i][j]; r.v -= dot(cross(p.x[i] - c, d[i]), g); r.n = r.n + cross(g, d[i]); }
  return r; }

// A plane with nothing but straight edges in it, to what rounding leaves: the sum over its corners. A line lies as near to a plane all along as it does at its ends, and between them the sum is that of a trapezium
inline bool polygon(const Solid& S, const Face& F, const P3& c, double size, FaceMeasure& M) { const Surf& s = F.s; if (s.kind != Surf::Plane) return false; for (const Ring& r : F.rings) for (const Half& h : r.h) if (S.e[(size_t)h.e].c.kind != Curve::Line) return false;
  const double close = 1e-13 * size; std::vector<UV> q; std::vector<size_t> ends; for (const Ring& r : F.rings) { if (r.h.empty()) continue; for (const Half& h : r.h) { const Edge& e = S.e[(size_t)h.e]; for (int k = 0; k < 2; ++k) { const P3 p = e.c.eval((k == 1) == h.rev ? e.t0 : e.t1), l = s.f.local(p); if (!(std::fabs(l.z) <= close) || !std::isfinite(l.x) || !std::isfinite(l.y)) return false; q.push_back({l.x, l.y}); } } ends.push_back(q.size()); }
  if (q.empty()) return false; M.ulo = M.vlo = 1e300; M.uhi = M.vhi = -1e300; for (const UV& x : q) { M.ulo = std::min(M.ulo, x.u); M.uhi = std::max(M.uhi, x.u); M.vlo = std::min(M.vlo, x.v); M.vhi = std::max(M.vhi, x.v); M.box.add(s.eval(x.u, x.v)); }
  const double from = 0.5 * (M.vlo + M.vhi); double a = 0; size_t i = 0; for (size_t end : ends) for (const size_t first = i; i < end; ++i) { const UV &x = q[i], &y = q[i + 1 < end ? i + 1 : first]; a -= (y.u - x.u) * (0.5 * (x.v + y.v) - from); }
  M.vol3 = dot(s.f.o - c, s.f.z) * a; M.n = s.f.z * a; M.area = std::fabs(a); M.uv = F.flip ? -a : a; if (!std::isfinite(M.vol3)) { M.ok = false; M.why = "not a number"; } return true; }

// The face F of S, moved by -o, as a solid of its own (the edges and vertices its rings tell of; two of its halves that are one edge stay one)
inline void shiftBack(Surf& s, const P3& o) { s.f.o = s.f.o - o; for (P3& p : s.cp) p = p - o; }
inline void shiftBack(Curve& c, const P3& o) { c.f.o = c.f.o - o; for (P3& p : c.cp) p = p - o; for (P3& p : c.pts) p = p - o; if (c.kind == Curve::Chain) { shiftBack(c.sa, o); shiftBack(c.sb, o); } }
inline Solid besideOrigin(const Solid& S, const Face& F, const P3& o) {
  Solid L; L.tol = S.tol; L.f.push_back(F); Face& G = L.f[0]; shiftBack(G.s, o); std::unordered_map<int, int> es, vs;
  auto vertex = [&](int v) { if (v < 0) return v; const auto k = vs.emplace(v, (int)L.v.size()); if (k.second) { L.v.push_back(S.v[(size_t)v]); L.v.back().p = L.v.back().p - o; } return k.first->second; };
  for (Ring& r : G.rings) { r.pole = vertex(r.pole); for (Half& h : r.h) { const auto k = es.emplace(h.e, (int)L.e.size()); if (k.second) { Edge e = S.e[(size_t)h.e]; e.v0 = vertex(e.v0); e.v1 = vertex(e.v1); shiftBack(e.c, o); L.e.push_back(std::move(e)); } h.e = k.first->second; } }
  return L; }

// one face. c: the point the volume is taken from; size: the size of the solid
// fine: how far it is refined, of the cube of the size
// FormT, all: other densities than those (moments.hpp); the integrals of all of them are given in `all`
// Far from the origin (more than 1e5 of its size) a face is measured moved next to it: out there the parameters of a place are no better than the rounding of its coordinates, and near a pole that is far too coarse.
// noise: what that rounding left in the points of the surface (they are moved without new error, and keep it)
template <class FormT = Form> inline FaceMeasure measureAnew(const Solid& S, const Face& F, const P3& c, double size, bool wantArea, double fine = 1e-13, double* all = nullptr, double noise = 0) {
  if (size > 0 && std::max({std::fabs(c.x), std::fabs(c.y), std::fabs(c.z)}) > 1e5 * size) { const Solid L = besideOrigin(S, F, c); FaceMeasure M = measureAnew<FormT>(L, L.f[0], P3{}, size, wantArea, fine, all, roundOff(F.s)); if (M.box.lo.x <= M.box.hi.x) { M.box.lo = M.box.lo + c; M.box.hi = M.box.hi + c; } return M; }
  if constexpr (std::is_same<FormT, Form>::value) { FaceMeasure M; if (!all && polygon(S, F, c, size, M)) return M; }
  constexpr int N = FormT::N;
  Surf turnedBall; if (F.s.kind == Surf::Sphere) turnedBall = awayFromPoles(S, F);
  const Surf& s = F.s.kind == Surf::Sphere ? turnedBall : F.s; FaceMeasure M; const double sgn = F.flip ? -1 : 1; Tracer T(s, size, noise); const Rule& R = rule();
  bool edges = false; for (const Ring& r : F.rings) if (!r.h.empty()) edges = true;
  auto fullBox = [&]() { if (s.kind == Surf::BSpline) { M.ulo = s.ku.lo(); M.uhi = s.ku.hi(); M.vlo = s.kv.lo(); M.vhi = s.kv.hi(); } else { M.ulo = 0; M.uhi = TWO_PI; M.vlo = s.kind == Surf::Sphere ? -0.5 * PI : 0; M.vhi = s.kind == Surf::Sphere ? 0.5 * PI : TWO_PI; } patchBox(s, M.ulo, M.uhi, M.vlo, M.vhi, M.box); };
  const bool shut = s.kind == Surf::Sphere || s.kind == Surf::Torus || (s.closedU && s.closedV) || (s.closedU && T.deg[2] && T.deg[3]) || (s.closedV && T.deg[0] && T.deg[1]);
  if (!edges) { if (!shut) { M.ok = false; M.why = "a face without edges on an open surface"; return M; }
    const FormT f(s, c, false, wantArea); double o[FormT::W]; f.whole(o); if (all) for (int i = 0; i < FormT::W; ++i) all[i] = o[i] * sgn; M.vol3 = sgn * o[0]; M.area = o[1]; M.uv = o[2]; fullBox(); return M; }

  // ---- the pieces, and how often each ring goes round
  std::vector<Piece> P; std::vector<std::pair<UV, UV>> gaps; std::vector<double> t; std::vector<std::pair<double, int>> starts; bool roundU = false, roundV = false, twice = true; std::unordered_map<int, int> uses;
  std::vector<char> loose; std::vector<P3> feet; const double close = std::max(1e-13 * size, 4 * roundOff(s)), least = std::max(1e-10 * size, close); constexpr bool shuts = std::is_same<FormT, Form>::value;  // loose: of every piece, how far its edge lies beside the surface (0: not at all, 1: by less than `least`: the strip is taken as it is, 2: farther, 3: farther, and the edge has knots); feet: the points of the surface at the feet
  for (const Ring& r : F.rings) { if (r.h.empty()) continue; const size_t first = P.size();
    for (const Half& h : r.h) { const Edge& e = S.e[(size_t)h.e]; ++uses[h.e]; Tracer::cuts(e, t, s.kind == Surf::Plane); if (h.rev) std::reverse(t.begin(), t.end()); const size_t p0 = P.size(), g0 = gaps.size();
      // (where the edge runs close by a pole the turn is quick: halved until it can be followed, or the way round it would be a guess)
      auto add = [&](auto&& self, double ta, double tb, int depth, const Piece* known) -> void { Piece p; if (known) p = *known; p.e = &e; p.ta = ta; p.tb = tb; const bool start = P.size() == first; UV hint; if (!start) hint = P.back().q[NN - 1]; if (!known) T.fill(p, start ? nullptr : &hint);
        if (depth < 18) { double j = 0; for (int i = 1; i < NN; ++i) { if (s.periodicU()) j = std::max(j, std::fabs(p.q[i].u - p.q[i - 1].u) / s.periodU()); if (s.periodicV()) j = std::max(j, std::fabs(p.q[i].v - p.q[i - 1].v) / s.periodV()); } if (j > 0.2) { const double m = 0.5 * (ta + tb); self(self, ta, m, depth + 1, nullptr); self(self, m, tb, depth + 1, nullptr); return; } }
        if (!start) { const UV b = gapTo(s, hint, p.q[0]); const double du = b.u - p.q[0].u, dv = b.v - p.q[0].v; if (du != 0 || dv != 0) for (UV& q : p.q) { q.u += du; q.v += dv; } if (b.u != hint.u || b.v != hint.v) gaps.push_back({hint, b}); }
        P.push_back(p); };
      for (size_t i = 0; i + 1 < t.size(); ++i) add(add, t[i], t[i + 1], 0, nullptr);
      if (shuts && !all) { auto off = [&]() { feet.resize(p0 * NN); double far = 0; for (size_t i = p0; i < P.size(); ++i) for (int k = 0; k < NN; ++k) { feet.push_back(s.eval(P[i].q[k].u, P[i].q[k].v)); far = std::max(far, dist(feet.back(), P[i].x[k])); } return far; };
        const double far = off(); const bool beside = far > least, spline = e.c.kind == Curve::BSpline;
        if (beside && s.kind == Surf::BSpline) { std::vector<std::pair<double, UV>> q; for (size_t i = p0; i < P.size(); ++i) for (int k = i > p0 ? 1 : 0; k < NN; ++k) q.push_back({rule().at(P[i].ta, P[i].tb, k), P[i].q[k]}); if (h.rev) std::reverse(t.begin(), t.end()); const size_t was = t.size(); T.bends(e, q, t); if (h.rev) std::reverse(t.begin(), t.end());
          if (t.size() > was) { const std::vector<Piece> old(P.begin() + (std::ptrdiff_t)p0, P.end()); P.resize(p0); gaps.resize(g0); size_t j = 0; for (size_t i = 0; i + 1 < t.size(); ++i) { while (j < old.size() && (h.rev ? old[j].ta > t[i] : old[j].ta < t[i])) ++j; add(add, t[i], t[i + 1], 0, j < old.size() && old[j].ta == t[i] && old[j].tb == t[i + 1] ? &old[j] : nullptr); } off(); } }
        loose.resize(P.size(), !beside ? far > close ? 1 : 0 : spline && s.kind != Surf::Plane ? 3 : 2); } }
    const UV a = P.back().q[NN - 1], b0 = P[first].q[0], b = gapTo(s, a, b0); if (a.u != b.u || a.v != b.v) gaps.push_back({a, b});
    const int wu = s.periodicU() ? (int)std::lround((b.u - b0.u) / s.periodU()) : 0, wv = s.periodicV() ? (int)std::lround((b.v - b0.v) / s.periodV()) : 0; M.turnsU += wu; M.turnsV += wv; if (wu) roundU = true; if (wv) { roundV = true; starts.push_back({b0.u, wv}); } }
  for (const auto& u : uses) if (u.second != 2) twice = false;
  M.ulo = M.vlo = 1e300; M.uhi = M.vhi = -1e300; for (const Piece& p : P) for (const UV& q : p.q) { if (!std::isfinite(q.u) || !std::isfinite(q.v)) { M.ok = false; M.why = "no parameters on the surface"; return M; } M.ulo = std::min(M.ulo, q.u); M.uhi = std::max(M.uhi, q.u); M.vlo = std::min(M.vlo, q.v); M.vhi = std::max(M.vhi, q.v); }
  const bool roundBoth = roundU && roundV; if (roundBoth && !(shut && s.periodicU() && s.periodicV())) { M.ok = false; M.why = "rings go round the surface both ways"; return M; }

  // ---- the direction, and where to integrate from
  bool turned = (roundV && !roundU) || (s.kind == Surf::BSpline && !roundU && s.closedV && (T.deg[0] || T.deg[1]));
  if (s.kind == Surf::BSpline && !roundU && !roundV && !s.closedU && !s.closedV && !T.deg[0] && !T.deg[1] && !T.deg[2] && !T.deg[3]) {  // free to choose: the way with fewer knot spans to go over (an edge along the way costs nothing)
    auto spans = [](const Knots& K, double a, double b) { int n = 0; for (int i = K.deg; i < K.count(); ++i) if (K.t[(size_t)i + 1] > K.t[(size_t)i] && K.t[(size_t)i + 1] > a && K.t[(size_t)i] < b) ++n; return n; };
    double nu = 0, nv = 0; for (const Piece& p : P) { double u0 = p.q[0].u, u1 = u0, v0 = p.q[0].v, v1 = v0; for (const UV& q : p.q) { u0 = std::min(u0, q.u); u1 = std::max(u1, q.u); v0 = std::min(v0, q.v); v1 = std::max(v1, q.v); } if (u1 - u0 > 1e-12 * s.periodU()) nu += 1; if (v1 - v0 > 1e-12 * s.periodV()) nv += 1; }
    turned = nv * (s.ku.deg + 1) * spans(s.ku, M.ulo, M.uhi) < 0.7 * nu * (s.kv.deg + 1) * spans(s.kv, M.vlo, M.vhi); }
  FormT f(s, c, turned, wantArea);
  const double w = sgn * (turned ? -M.turnsV : M.turnsU); f.from = turned ? 0.5 * (M.ulo + M.uhi) : 0.5 * (M.vlo + M.vhi);
  // (a cone from its tip, where nothing is lost as the edges run by it; but not from a tip far off when no ring goes round it: all that lies between would be taken off again, and the digits go with it, those of the moments first)
  if (s.kind == Surf::Sphere) { f.from = w > 0 ? 0.5 * PI : -0.5 * PI; if (w > 0) M.vhi = f.from; if (w < 0) M.vlo = f.from; }
  else if (s.kind == Surf::Cone) { const double k = std::tan(s.r2), tip = -s.r / k; if (w != 0 || std::max(M.vlo - tip, tip - M.vhi) <= 8 * size) { f.from = tip; if (w != 0) { M.vlo = std::min(M.vlo, f.from); M.vhi = std::max(M.vhi, f.from); } } }
  else if (s.kind == Surf::BSpline) { const Knots& K = turned ? s.ku : s.kv; const bool a = T.deg[turned ? 0 : 2], b = T.deg[turned ? 1 : 3]; if (a && b) f.from = w > 0 ? K.hi() : K.lo(); else if (a) f.from = K.lo(); else if (b) f.from = K.hi(); else if (w != 0 && !(turned ? s.closedU : s.closedV)) { M.ok = false; M.why = "a ring goes round an open surface once"; return M; }
    if (w != 0) { double &l = turned ? M.ulo : M.vlo, &h = turned ? M.uhi : M.vhi; l = std::min(l, f.from); h = std::max(h, f.from); } }
  else if (w != 0 && s.kind != Surf::Torus) { M.ok = false; M.why = "a ring goes round an open surface once"; return M; }

  // ---- along the edges
  double A[N] = {}; const double cube = size * size * size, span = turned ? (s.kind == Surf::Plane ? size : s.periodV()) : (s.kind == Surf::Plane ? size : s.periodU());
  auto straightOn = [&](const UV& a, const UV& b) { const double d = turned ? b.v - a.v : b.u - a.u; if (d == 0) return; double o[N], q[N] = {}; const int n = std::fabs(d) < 1e-3 * span ? 2 : 12; const std::vector<double>&gx = gaussTable().x[n], &gw = gaussTable().w[n];
    for (int g = 0; g < n; ++g) { f.at(a.u + (b.u - a.u) * gx[(size_t)g], a.v + (b.v - a.v) * gx[(size_t)g], o); for (int i = 0; i < N; ++i) q[i] += gw[(size_t)g] * o[i]; } for (int i = 0; i < N; ++i) A[i] += d * q[i]; };
  // (along the side of a free form that is drawn together to a point: a long way in one step, over knots of the surface, where the integral across has a corner)
  auto straight = [&](const UV& a, const UV& b) { const double x0 = turned ? a.v : a.u, x1 = turned ? b.v : b.u; if (s.kind != Surf::BSpline || std::fabs(x1 - x0) < 1e-3 * span) return straightOn(a, b);
    const Knots& K = turned ? s.kv : s.ku; const double T = K.hi() - K.lo(); std::vector<double> t; const bool turns = turned ? s.closedV : s.closedU; const int n0 = turns ? (int)std::floor((std::min(x0, x1) - K.lo()) / T) : 0, n1 = turns ? (int)std::floor((std::max(x0, x1) - K.lo()) / T) : 0; for (int n = n0; n <= n1; ++n) for (int i = K.deg; i <= K.count(); ++i) { const double f = (K.t[(size_t)i] + n * T - x0) / (x1 - x0); if (f > 1e-9 && f < 1 - 1e-9) t.push_back(f); } t.push_back(1); std::sort(t.begin(), t.end());
    UV p = a; double was = 0; for (double f : t) { if (f - was < 1e-9) continue; const UV q = f == 1 ? b : UV{a.u + f * (b.u - a.u), a.v + f * (b.v - a.v)}; straightOn(p, q); p = q; was = f; } };
  int budget = 20000;  // (fine at first, for a thin body in a large box; an edge with a kink or noise in it would use up all there is, and the edges after it would go unrefined: from then on a coarser aim)
  // what the refinement goes by; the area too, where it is asked for
  auto look = [&](auto&& g) { for (int k : FormT::LOOK) g(k); if (wantArea && FormT::W == 3) g(1); };
  struct End { UV q; double h[N]; int side = 0; };  // the values at an end of a piece, where they were asked for already
  auto halves = [&](const Piece& p, Piece& l, Piece& h, bool bare, double y = 0.5) { l = h = p; l.tb = h.ta = y == 0.5 ? 0.5 * (p.ta + p.tb) : p.ta + y * (p.tb - p.ta); const Piece* const known = y == 0.5 ? &p : nullptr; T.fill(l, &p.q[0], known, 0, bare); if (!known) { l.q[0] = p.q[0]; l.x[0] = p.x[0]; } { const UV b = gapTo(s, p.q[0], l.q[0]); const double du = b.u - l.q[0].u, dv = b.v - l.q[0].v; for (UV& q : l.q) { q.u += du; q.v += dv; } straight(p.q[0], b); }
    T.fill(h, &l.q[NN - 1], known, 1, bare); if (!known) { h.q[0] = l.q[NN - 1]; h.x[0] = l.x[NN - 1]; h.q[NN - 1] = p.q[NN - 1]; h.x[NN - 1] = p.x[NN - 1]; }  // (the ends stay the feet they were: where the feet leap, another one may be found)
    { const UV b = gapTo(s, l.q[NN - 1], h.q[0]); const double du = b.u - h.q[0].u, dv = b.v - h.q[0].v; for (UV& q : h.q) { q.u += du; q.v += dv; } straight(l.q[NN - 1], b); } straight(h.q[NN - 1], gapTo(s, h.q[NN - 1], p.q[NN - 1])); };
  // does a way over a free form cross a knot of it? The density is less smooth there than the sums take it for, and their difference says no more than it says
  auto crosses = [&](const UV* q) { if (s.kind != Surf::BSpline) return false; for (int d = 0; d < 2; ++d) { const Knots& K = d ? s.kv : s.ku; double x0 = 1e300, x1 = -1e300; for (int i = 0; i < NN; ++i) { const double x = d ? q[i].v : q[i].u; x0 = std::min(x0, x); x1 = std::max(x1, x); } const double T = K.hi() - K.lo(), e = std::max(1e-9 * T, 1e-4 * (x1 - x0)); if (x1 - x0 <= 2 * e) continue;
      if (d ? s.closedV : s.closedU) { const double n = T * std::floor((x0 + e - K.lo()) / T); x0 -= n; x1 -= n; if (x1 > K.hi() + e) return true; } const auto k = std::upper_bound(K.t.begin(), K.t.end(), x0 + e); if (k != K.t.end() && *k < x1 - e) return true; } return false; };
  // where along a piece its feet come to such a knot (0 to 1), the one nearest its middle; the middle, where they come to none, or leap over it. Halving would leave a piece with the knot in it every time, and among thousands
  // of them there is always one whose two sums are wrong by the same
  auto knotAt = [&](const Piece& p) { double best = 1, z = 0, most = 0; int at = 0, way = 0; auto of = [&](const UV& q) { return way ? q.v : q.u; };
    for (int d = 0; d < 2; ++d) { const Knots& K = d ? s.kv : s.ku; const double L = K.hi() - K.lo(), from = d ? p.q[0].v : p.q[0].u, to = d ? p.q[NN - 1].v : p.q[NN - 1].u; const bool turns = d ? s.closedV : s.closedU;
      for (int i = 1; i < NN; ++i) { const double a = d ? p.q[i - 1].v : p.q[i - 1].u, b = d ? p.q[i].v : p.q[i].u, lo = std::min(a, b), hi = std::max(a, b); if (hi - lo <= 1e-9 * L) continue; const double n0 = turns ? std::floor((lo - K.lo()) / L) : 0, n1 = turns ? std::floor((hi - K.lo()) / L) : 0;
        for (double n = n0; n <= n1; ++n) for (auto k = std::upper_bound(K.t.begin(), K.t.end(), lo - n * L); k != K.t.end() && *k + n * L < hi; ++k) { const double x = *k + n * L, least = std::min(std::fabs(x - from), std::fabs(to - x)), off = std::fabs(R.x[i - 1] + (R.x[i] - R.x[i - 1]) * (x - a) / (b - a) - 0.5); if (off < best && least > std::max(1e-9 * L, 1e-4 * std::fabs(to - from))) { best = off; z = x; at = i; way = d; most = std::max(2e-5 * least, 5e-10 * L); } } } }
    if (!at) return 0.5;
    double x0 = R.x[at - 1], x1 = R.x[at], f0 = of(p.q[at - 1]) - z, f1 = of(p.q[at]) - z; UV q = p.q[at - 1];
    for (int it = 0; it < 40; ++it) { const double m = x0 + (it % 3 == 2 ? 0.5 : std::min(std::max(-f0 / (f1 - f0), 1e-6), 1 - 1e-6)) * (x1 - x0); q = T.find.at(p.e->c.eval(p.ta + m * (p.tb - p.ta)), &q); const double x = of(q) - z; if (std::fabs(x) <= most) return m; if ((x < 0) == (f0 < 0)) { x0 = m; f0 = x; } else { x1 = m; f1 = x; } }
    return 0.5; };
  auto along = [&](auto&& self, const Piece& p, int depth, const End* e0, const End* e1) -> void {
    double U[NN], lo = 1e300, hi = -1e300; for (int i = 0; i < NN; ++i) { U[i] = turned ? p.q[i].v : p.q[i].u; lo = std::min(lo, U[i]); hi = std::max(hi, U[i]); }
    if (hi - lo <= 1e-13 * span) return;
    double H[NN][N], m[N] = {}; for (int i = 0; i < NN; ++i) { const End* const e = i == 0 ? e0 : i == NN - 1 ? e1 : nullptr; const int sd = i == 0 ? (U[NN - 1] > U[0] ? 1 : -1) : i == NN - 1 ? (U[NN - 1] > U[0] ? -1 : 1) : 0; if (e && (e->side == sd || !f.corner(p.q[i].u, p.q[i].v)) && e->q.u == p.q[i].u && e->q.v == p.q[i].v) std::copy(e->h, e->h + N, H[i]); else { f.sided(sd); f.at(p.q[i].u, p.q[i].v, H[i]); f.sided(0); } look([&](int k) { m[k] = std::max(m[k], std::fabs(H[i][k])); }); }
    double a9[N] = {}, a5[N] = {}, n5 = 0; for (int i = 0; i < NN; ++i) { double d = 0; for (int j = 0; j < NN; ++j) d += R.W9[i][j] * (U[j] - U[0]); for (int k = 0; k < N; ++k) a9[k] += d * H[i][k]; }
    for (int i = 0; i < 5; ++i) { double d = 0; for (int j = 0; j < 5; ++j) d += R.W5[i][j] * (U[2 * j] - U[0]); look([&](int k) { a5[k] += d * H[2 * i][k]; }); n5 += d * H[2 * i][2]; }
    const double aim = (budget > 19000 ? fine : std::max(fine, 1e-12)) * cube, d2 = std::fabs(a9[2] - n5), s2 = std::fabs(a9[2]) + 1e-300;
    bool good = true; look([&](int k) { const double z = FormT::scale(k, size), d1 = z * std::fabs(a9[k] - a5[k]), s1 = z * m[k] * (hi - lo) + 1e-300; good = good && std::min(d1, std::max(d1 * d1 / s1, 1e-2 * d1)) <= aim; });
    good = good && d2 <= 1e-3 * s2 + 1e-9 * span;
    const bool over = crosses(p.q); if ((good && !over) || depth >= 14 || --budget < 0) { for (int k = 0; k < N; ++k) A[k] += a9[k]; return; }
    Piece l, r; halves(p, l, r, false, over ? knotAt(p) : 0.5); End a, b, c1; auto put = [&](End& x, int i) { x.q = p.q[i]; std::copy(H[i], H[i] + N, x.h); x.side = i == 0 ? (U[NN - 1] > U[0] ? 1 : -1) : i == NN - 1 ? (U[NN - 1] > U[0] ? -1 : 1) : 0; }; put(a, 0); put(b, NN / 2); put(c1, NN - 1); self(self, l, depth + 1, &a, &b); self(self, r, depth + 1, &b, &c1); };
  // Along a line of a free form (the side it ends at, as an edge of what is extruded, lofted or swept mostly is) what is summed hangs on the parameter alone, not on the pace of the edge: from knot to knot then, in one go
  // over all the pieces that follow one another. Without weights the density is a polynomial there, of three times the degree less one, and Gauss is exact; with weights two rules tell how good it is, by the same aim as
  // above, and what they do not settle goes the way above. Only of an edge that lies on the surface, to what rounding leaves: the feet of one that runs beside it are held at the side of the surface where they are
  // looked at, and may leave it in between (NIST ftc_07, edges 6e-5 off: a face of a fillet was 2.3e-6 too large)
  const std::vector<P3>& at = feet;
  auto level = [&](size_t i, size_t& j) { if constexpr (!std::is_same<FormT, Form>::value) return false; else { if (s.kind != Surf::BSpline || all || wantArea) return false; const double flat = 1e-13 * (turned ? s.periodU() : s.periodV()); auto across = [&](const UV& q) { return turned ? q.u : q.v; }; const double a = across(P[i].q[0]); int way = 0;
    for (j = i; j < P.size(); ++j) { const Piece& p = P[j]; if (j > i && !(P[j - 1].q[NN - 1].u == p.q[0].u && P[j - 1].q[NN - 1].v == p.q[0].v)) break; bool ok = true; int w = way; for (int k = 0; k < NN && ok; ++k) { ok = std::fabs(across(p.q[k]) - a) <= flat && dist(at[j * NN + (size_t)k], p.x[k]) <= close; if (k) { const double d = turned ? p.q[k].v - p.q[k - 1].v : p.q[k].u - p.q[k - 1].u; if (w == 0) w = d > 0 ? 1 : -1; ok = ok && d * w > 0; } } if (!ok) break; way = w; }
    if (j == i) return false; const UV q0 = P[i].q[0], q1 = P[j - 1].q[NN - 1]; const Knots& K = f.ka; const double T = K.hi() - K.lo(), x0 = turned ? q0.v : q0.u, x1 = turned ? q1.v : q1.u, lo = std::min(x0, x1), hi = std::max(x0, x1); const bool turns = turned ? s.closedV : s.closedU; if (hi - lo <= 1e-13 * span) return true;
    std::vector<double> t{lo}; const int n0 = turns ? (int)std::floor((lo - K.lo()) / T) : 0, n1 = turns ? (int)std::floor((hi - K.lo()) / T) : 0; for (int n = n0; n <= n1; ++n) for (int k = K.deg; k <= K.count(); ++k) { const double x = K.t[(size_t)k] + n * T; if (x > t.back() + 1e-12 * T && x < hi - 1e-12 * T) t.push_back(x); } t.push_back(hi);
    const bool poly = s.w.empty() && 3 * K.deg <= 24; const int n = poly ? (3 * K.deg + 1) / 2 : 14, few = poly ? 0 : 9; double B[N] = {}; auto rule = [&](int m, double a0, double a1, double* o9, double* most) { const std::vector<double>&gx = gaussTable().x[m], &gw = gaussTable().w[m]; double o[N]; for (int g = 0; g < m; ++g) { const double x = a0 + (a1 - a0) * gx[(size_t)g], y = (x - x0) / (x1 - x0), z = across(q0) + y * (across(q1) - across(q0)); turned ? f.at(z, x, o) : f.at(x, z, o); for (int k = 0; k < N; ++k) { o9[k] += gw[(size_t)g] * (a1 - a0) * o[k]; if (most) most[k] = std::max(most[k], std::fabs(o[k])); } } };
    for (size_t k = 0; k + 1 < t.size(); ++k) { double a9[N] = {}, a5[N] = {}, m[N] = {}; rule(n, t[k], t[k + 1], a9, m); if (few) { rule(few, t[k], t[k + 1], a5, nullptr); bool good = true; look([&](int i) { const double z = FormT::scale(i, size), d1 = z * std::fabs(a9[i] - a5[i]), s1 = z * m[i] * (t[k + 1] - t[k]) + 1e-300; good = good && std::min(d1, std::max(d1 * d1 / s1, 1e-2 * d1)) <= fine * cube; }); if (!good) return false; } for (int i = 0; i < N; ++i) B[i] += a9[i]; }
    for (int i = 0; i < N; ++i) A[i] += x1 > x0 ? B[i] : -B[i]; return true; } };
  // An arc of a conic (a line, circle, ellipse, or one span of a spline of degree 2) on a plane or on a round surface, in one go. The conic lies in a plane, and so does what that plane cuts off a cylinder, an ellipse: two
  // conics of one plane that have five points in common are the same, so nine feet tell all of it, and there is nothing to halve. There v is a + b cos u + c sin u, and what is summed is a product of such, summed by formula;
  // the way between the ends does not come in. Likewise a line of a cone, torus or ball along u or v (a circle), by one rule of Gauss that is exact there to the last digits. Only of an edge on the surface to what rounding leaves
  auto conic = [&](size_t i) { if constexpr (!std::is_same<FormT, Form>::value) return false; else { const Piece& p = P[i]; if (s.kind == Surf::BSpline || all || feet.size() < (i + 1) * NN) return false; const Curve& C = p.e->c; const UV &q0 = p.q[0], &q1 = p.q[NN - 1]; P3 n;
    if (C.kind == Curve::Line) n = {}; else if (C.kind == Curve::Circle || C.kind == Curve::Ellipse) n = C.f.z;
    else if (C.kind == Curve::BSpline && C.k.deg == 2) { const double lo = std::min(p.ta, p.tb), hi = std::max(p.ta, p.tb); const int k = C.k.span(0.5 * (lo + hi)); if (lo < C.k.t[(size_t)k] || hi > C.k.t[(size_t)k + 1]) return false; const P3 &a = C.cp[(size_t)k - 2], g = C.cp[(size_t)k - 1] - a, h = C.cp[(size_t)k] - a; n = cross(g, h); const double l = norm(n); if (!(l > 1e-6 * norm(g) * norm(h))) return false; n = n * (1 / l); }
    else return false;
    for (int k = 0; k < NN; ++k) if (!(dist(feet[i * NN + (size_t)k], p.x[k]) <= close)) return false;
    double B[N] = {}; auto take = [&]() { for (int k = 0; k < N; ++k) { if (!std::isfinite(B[k])) return false; } for (int k = 0; k < N; ++k) A[k] += B[k]; return true; };
    // sums over a turn from x0 to x1, by the half of it and its middle: of 1, cos, sin, cos cos, cos sin, sin sin
    auto turn = [](double x0, double x1, double z[6]) { const double h = 0.5 * (x1 - x0), m = 0.5 * (x0 + x1), sh = std::sin(h), s2 = 0.5 * std::sin(2 * h); double cm, sm; cosSin(m, cm, sm); z[0] = 2 * h; z[1] = 2 * sh * cm; z[2] = 2 * sh * sm; const double c2 = cm * cm - sm * sm; z[3] = h + s2 * c2; z[4] = 2 * s2 * sm * cm; z[5] = h - s2 * c2; };
    if (s.kind == Surf::Plane) { if (C.kind != Curve::Circle && C.kind != Curve::Ellipse) return false; const double r2 = C.kind == Curve::Circle ? C.r : C.r2, r = C.r; if (!(std::max(std::fabs(r), std::fabs(r2)) <= 10 * size)) return false; const P3 o = C.f.o - s.f.o, x = C.f.x * r, y = C.f.y * r2; double z[6]; turn(p.ta, p.tb, z);  // u and v are such sums in the parameter of the edge
      const P3 &d = turned ? s.f.y : s.f.x, &e = turned ? s.f.x : s.f.y; const double e0 = dot(o, e) - f.from, e1 = dot(x, e), e2 = dot(y, e), d1 = dot(x, d), d2 = dot(y, d), t = d2 * (e0 * z[1] + e1 * z[3] + e2 * z[4]) - d1 * (e0 * z[2] + e1 * z[4] + e2 * z[5]);
      B[0] = f.dz * t; B[1] = B[2] = B[5] = t; return take(); }
    const double flat = close / std::max(s.r, 1e-300);
    if (s.kind == Surf::Cylinder && !turned) { const double nz = dot(n, s.f.z), nx = dot(n, s.f.x), ny = dot(n, s.f.y); if (!(std::fabs(nz) > 0.05) || !(s.r <= 10 * size)) return false;
      const double b = -s.r * nx / nz, c1 = -s.r * ny / nz, a = dot(n, (p.x[0] + p.x[NN / 2] + p.x[NN - 1]) * (1.0 / 3) - s.f.o) / nz; for (int k = 0; k < NN; ++k) { double cu, su; cosSin(p.q[k].u, cu, su); if (!(std::fabs(a + b * cu + c1 * su - p.q[k].v) <= close * (1 + 1 / std::fabs(nz)))) return false; }
      double z[6]; turn(q0.u, q1.u, z); const double e = a - f.from, t0 = e * z[0] + b * z[1] + c1 * z[2], tc = e * z[1] + b * z[3] + c1 * z[4], ts = e * z[2] + b * z[4] + c1 * z[5], r = s.r; B[0] = r * (f.dx * tc + f.dy * ts + r * t0); B[1] = r * t0; B[2] = t0; B[3] = r * tc; B[4] = r * ts; return take(); }
    if (C.kind == Curve::Line) return false;
    const double x0 = turned ? q0.v : q0.u, x1 = turned ? q1.v : q1.u, y0 = turned ? q0.u : q0.v, y1 = turned ? q1.u : q1.v; if (!(std::fabs(x1 - x0) <= 3)) return false; const double off = turned ? flat : s.kind == Surf::Cone || s.kind == Surf::Cylinder ? close : close / std::max(std::fabs(s.kind == Surf::Torus ? s.r2 : s.r), 1e-300);
    for (int k = 0; k < NN; ++k) if (!(std::fabs((turned ? p.q[k].u : p.q[k].v) - y0) <= off)) return false;
    const std::vector<double>&gx = gaussTable().x[14], &gw = gaussTable().w[14]; double o[N]; for (int g = 0; g < 14; ++g) { const double x = x0 + (x1 - x0) * gx[(size_t)g], y = y0 + (y1 - y0) * gx[(size_t)g]; turned ? f.at(y, x, o) : f.at(x, y, o); for (int k = 0; k < N; ++k) B[k] += gw[(size_t)g] * (x1 - x0) * o[k]; }
    return take(); } };
  // An edge beside its surface: the face up to the feet and the strip between feet and edge are summed over the same pieces, and these are halved until the two together are settled, the volume and the normal. Each by
  // itself hangs on where the feet are found, the two together do not; and what is left open of the normal is what the volume moves by when c does. depth: 24, for the feet may leap, and what lies in the last piece is lost
  // (far from the origin the points themselves are no better than their last digit: finer than what that makes of the sums there is nothing to look for)
  double blur = size; if (!P.empty()) blur += std::max({std::fabs(P[0].x[0].x), std::fabs(P[0].x[0].y), std::fabs(P[0].x[0].z)}); blur *= 8 * 2.220446049250313e-16 * size * size;
  const double sg = turned ? 1 : -1; auto aimed = [&]() { return std::max((budget > 10000 ? fine : std::max(fine, 1e-12)) * cube, blur); };
  // the density at nine places of a way over the surface (U: its parameter along), what it sums to there by nine and by five of them, and how large it is; e0, e1: what is known of its ends
  struct Nine { double U[NN], H[NN][N], a9[N] = {}, a5[N] = {}, m[N] = {}, len; int way; End end(const UV* q, int i) const { End x; x.q = q[i]; std::copy(H[i], H[i] + N, x.h); x.side = side(i); return x; } int side(int i) const { return U[i] == U[0] ? way : U[i] == U[NN - 1] ? -way : 0; } };
  auto nine = [&](const UV* q, Nine& B, const End* e0, const End* e1) { for (int i = 0; i < NN; ++i) B.U[i] = turned ? q[i].v : q[i].u; B.way = B.U[NN - 1] > B.U[0] ? 1 : -1; B.len = std::fabs(B.U[NN - 1] - B.U[0]);
    for (int i = 0; i < NN; ++i) { const int sd = B.side(i); const End* const e = i == 0 ? e0 : i == NN - 1 ? e1 : nullptr; if (e && e->q.u == q[i].u && e->q.v == q[i].v && (e->side == sd || !f.corner(q[i].u, q[i].v))) std::copy(e->h, e->h + N, B.H[i]); else { f.sided(sd); f.at(q[i].u, q[i].v, B.H[i]); f.sided(0); } for (int k = 0; k < N; ++k) B.m[k] = std::max(B.m[k], std::fabs(B.H[i][k])); }
    for (int i = 0; i < NN; ++i) { double e = 0; for (int j = 1; j < NN; ++j) e += R.W9[i][j] * (B.U[j] - B.U[0]); for (int k = 0; k < N; ++k) B.a9[k] += e * B.H[i][k]; }
    for (int i = 0; i < 5; ++i) { double e = 0; for (int j = 1; j < 5; ++j) e += R.W5[i][j] * (B.U[2 * j] - B.U[0]); for (int k = 0; k < N; ++k) B.a5[k] += e * B.H[2 * i][k]; } };
  // is that settled, together with strips whose two sums differ by v and n? plain: by the difference itself, for what may not be smooth there
  auto settled = [&](const Nine& B, double v, const P3& n, bool plain) { double z[N]; for (int k = 0; k < N; ++k) z[k] = sg * (B.a9[k] - B.a5[k]); const double aim = aimed(); auto small = [&](double d1, double s1) { return (plain ? d1 : std::min(d1, std::max(d1 * d1 / (s1 + 1e-300), 1e-2 * d1))) <= aim; };
    return small(std::fabs(z[0] + v), B.m[0] * B.len) && small(size * norm((s.kind == Surf::BSpline ? P3{z[3], z[4], z[5]} : s.f.x * z[3] + s.f.y * z[4] + s.f.z * z[5]) + n), size * std::max({B.m[3], B.m[4], B.m[5]}) * B.len) && (!wantArea || small(size * std::fabs(z[1]), size * B.m[1] * B.len)); };
  auto together = [&](auto&& self, const Piece& p, int depth, const P3* y, const End* e0, const End* e1, End* last) -> void {
    Nine B; nine(p.q, B, e0, e1); if (last) *last = B.end(p.q, NN - 1); double v9 = 0, v5 = 0; P3 d[NN], g[NN], r[NN], n9, n5; for (int i = 0; i < NN; ++i) { d[i] = (y ? y[i] : s.eval(p.q[i].u, p.q[i].v)) - p.x[i]; g[i] = p.x[i] + d[i] * 0.5; r[i] = cross(p.x[i] - c, d[i]); }
    for (int i = 0; i < NN; ++i) { P3 w; for (int j = 1; j < NN; ++j) w = w + (g[j] - g[0]) * R.W9[i][j]; v9 -= dot(r[i], w); n9 = n9 + cross(w, d[i]); }
    for (int i = 0; i < 5; ++i) { P3 w; for (int j = 1; j < 5; ++j) w = w + (g[2 * j] - g[0]) * R.W5[i][j]; v5 -= dot(r[2 * i], w); n5 = n5 + cross(w, d[2 * i]); }
    const bool over = crosses(p.q); if ((!over && settled(B, v9 - v5, n9 - n5, false)) || depth >= 24 || --budget < 0) { for (int k = 0; k < N; ++k) A[k] += B.a9[k]; M.strips += v9; M.rim = M.rim + n9; return; }
    Piece l, h; halves(p, l, h, false, over ? knotAt(p) : 0.5); const End a = B.end(p.q, 0), b = B.end(p.q, NN / 2), z = B.end(p.q, NN - 1); self(self, l, depth + 1, nullptr, &a, &b, nullptr); self(self, h, depth + 1, nullptr, &b, &z, nullptr); };
  // An edge with knots beside its surface: to cut at each of them is dear, for the density is itself a sum across the face. Instead of the feet, a smooth way over the surface through five of them (of the fourth degree in
  // the parameters): the face up to that way is summed over the piece, which knows nothing of the knots, and the strip from the way to the edge from knot to knot, which takes no more than points.
  // Both are cut where the way crosses a knot of the surface. With whatever way the
  // solid is shut. The volume between the two strips, to the way and to the feet, is half of how far the edge lies beside the surface, times how far the way misses the foot, times the length: it has to be below the
  // aim. Where it is not, or the way leaves the surface, the piece is halved, and more feet are looked for; what has no knot in it is summed as above, for there the feet may do what five of them do not tell
  std::vector<double> cut; struct Rung { P3 x, d; double off; };  // (of the strip: the edge, from there to the way, and twice the area that the way is wrong by)
  auto smooth = [&](auto&& self, Piece& p, int depth, const End* e0, const End* e1, End* last) -> void {
    const std::vector<double>& kn = p.e->c.k.t; const double w = p.tb - p.ta, lo = std::min(p.ta, p.tb), hi = std::max(p.ta, p.tb), e9 = 1e-9 * (p.e->t1 - p.e->t0); cut.assign(1, lo); for (auto k = std::upper_bound(kn.begin(), kn.end(), lo + e9); k != kn.end() && *k < hi - e9; ++k) if (*k > cut.back()) cut.push_back(*k);
    if (cut.size() == 1) { T.rest(p); together(together, p, depth, nullptr, e0, e1, last); return; } cut.push_back(hi); if (w < 0) std::reverse(cut.begin(), cut.end());
    UV k5[5]; for (int i = 0; i < 5; ++i) k5[i] = p.q[2 * i]; for (int o = 1; o < 5; ++o) for (int i = 4; i >= o; --i) { const double h = 1 / (R.x[2 * i] - R.x[2 * (i - o)]); k5[i] = {(k5[i].u - k5[i - 1].u) * h, (k5[i].v - k5[i - 1].v) * h}; }
    auto over = [&](double t) { const double y = (t - p.ta) / w; UV q = k5[4]; for (int i = 3; i >= 0; --i) { const double h = y - R.x[2 * i]; q = {k5[i].u + h * q.u, k5[i].v + h * q.v}; } return q; };
    const bool spline = s.kind == Surf::BSpline, sideU = spline && !s.closedU, sideV = spline && !s.closedV; const double aim = aimed(), eu = 1e-12 * s.periodU(), ev = 1e-12 * s.periodV(); double miss = 0, v = 0; P3 rn; bool good = true;
    auto rung = [&](double t) { Rung r; r.x = p.e->c.eval(t); UV q = over(t); bool free[2] = {true, true}; for (int d = 0; d < 2; ++d) if (d ? sideV : sideU) { const Knots& K = d ? s.kv : s.ku; double& x = d ? q.v : q.u; const double z = std::min(std::max(x, K.lo()), K.hi()), e = d ? ev : eu; if (std::fabs(z - x) > e) good = false; x = z; free[d] = z > K.lo() + e && z < K.hi() - e; }  // (at a side of the surface the foot is not square to it)
      P3 D[5]; r.d = (spline ? s.evalB1(q.u, q.v, D) : s.eval(q.u, q.v, D)) - r.x; double o = 0; for (int d = 0; d < 2; ++d) if (free[d]) o += std::fabs(dot(r.d, D[d])) / (norm(D[d]) + 1e-300); r.off = o * norm(r.d); return r; };
    auto span = [&](auto&& again, double ta, double tb, const Rung& a0, const Rung& a4, int deep) -> void { const Rung a[5] = {a0, rung(ta + (tb - ta) * R.x[2]), rung(0.5 * (ta + tb)), rung(ta + (tb - ta) * R.x[6]), a4}; P3 g[5], n5, n3; double v5 = 0, v3 = 0, l = 0, off = 0, far = 0; for (int i = 0; i < 5; ++i) { g[i] = a[i].x + a[i].d * 0.5; off = std::max(off, a[i].off); far = std::max(far, norm(a[i].d)); if (i) l += dist(a[i].x, a[i - 1].x); }
      for (int i = 0; i < 5; ++i) { P3 z; for (int j = 1; j < 5; ++j) z = z + (g[j] - g[0]) * R.W5[i][j]; v5 -= dot(cross(a[i].x - c, a[i].d), z); n5 = n5 + cross(z, a[i].d); } for (int i = 0; i < 3; ++i) { P3 z; for (int j = 1; j < 3; ++j) z = z + (g[2 * j] - g[0]) * R.W3[i][j]; v3 -= dot(cross(a[2 * i].x - c, a[2 * i].d), z); n3 = n3 + cross(z, a[2 * i].d); }
      const double most = far * l * size + 1e-300; auto small = [&](double d) { return std::min(d, std::max(d * d / most, 1e-2 * d)) <= aim; };
      if (small(std::fabs(v5 - v3)) && small(size * norm(n5 - n3))) { miss += 0.5 * off * l; v += v5; rn = rn + n5; return; } if (deep >= 6) { good = false; return; }
      const double m = 0.5 * (ta + tb); again(again, ta, m, a0, a[2], deep + 1); if (good) again(again, m, tb, a[2], a4, deep + 1); };
    // where the way crosses a knot of the surface: there the density and the points are less smooth than the sums take them for
    std::vector<double> at{0, 1}; if (spline) { auto cross = [&](int d, double z, double l, double h, double fl, double fh) { for (int it = 0; it < 80 && h - l > 1e-14; ++it) { const double g = 0.4e-14 / (h - l), m = l + (it % 3 == 2 ? 0.5 : std::min(std::max(-fl / (fh - fl), g), 1 - g)) * (h - l); const UV q = over(p.ta + w * m); const double x = (d ? q.v : q.u) - z; if ((x < 0) == (fl < 0)) { l = m; fl = x; } else { h = m; fh = x; } } at.push_back(0.5 * (l + h)); };
      UV a = p.q[0]; for (int i = 1; i < NN; ++i) { const UV b = i % 2 ? over(p.ta + w * R.x[i]) : p.q[i]; for (int d = 0; d < 2; ++d) { const Knots& K = d ? s.kv : s.ku; const double T = K.hi() - K.lo(), x0 = d ? a.v : a.u, x1 = d ? b.v : b.u, x = std::min(x0, x1), y = std::max(x0, x1); if (y - x <= 1e-9 * T) continue; const bool turns = d ? s.closedV : s.closedU; const double n1 = turns ? std::floor((y - K.lo()) / T) : 0;
          for (double n = turns ? std::floor((x - K.lo()) / T) : 0; n <= n1; ++n) for (auto k = std::upper_bound(K.t.begin(), K.t.end(), x - n * T); k != K.t.end() && *k + n * T < y; ++k) if (k == K.t.begin() || *k != *(k - 1)) cross(d, *k + n * T, R.x[i - 1], R.x[i], x0 - *k - n * T, x1 - *k - n * T); } a = b; }
      if (at.size() > 2) { std::sort(at.begin(), at.end()); size_t m = 1; for (size_t i = 1; i < at.size(); ++i) if (at[i] > at[m - 1] + 1e-9) at[m++] = at[i]; at.resize(m); at.back() = 1; const size_t was = cut.size(); for (size_t i = 1; i + 1 < m; ++i) cut.push_back(p.ta + w * at[i]); if (cut.size() > was) { if (w > 0) std::sort(cut.begin(), cut.end()); else std::sort(cut.begin(), cut.end(), std::greater<double>()); } } }
    if (good) { Rung a = rung(cut[0]); for (size_t i = 0; i + 1 < cut.size() && good && miss <= aim; ++i) { const Rung b = rung(cut[i + 1]); span(span, cut[i], cut[i + 1], a, b, 0); a = b; } good = good && miss <= aim; }
    if (!good) { if (depth >= 24 || --budget < 0) { T.rest(p); together(together, p, depth, nullptr, e0, e1, last); return; }
      Piece l, h; halves(p, l, h, true); End b; b.q.u = 1e300; self(self, l, depth + 1, e0, nullptr, &b); self(self, h, depth + 1, &b, e1, last); return; }
    M.strips += v; M.rim = M.rim + rn;
    auto stretch = [&](auto&& again, double y0, double y1, int deep, const End* a, const End* b, End* z) -> void { UV Q[NN]; for (int i = 0; i < NN; ++i) { const double x = y0 + (y1 - y0) * R.x[i]; Q[i] = x == 0 ? p.q[0] : x == 1 ? p.q[NN - 1] : over(p.ta + w * x); } Nine B; nine(Q, B, a, b); if (z) *z = B.end(Q, NN - 1);
      if (settled(B, 0, P3{}, crosses(Q)) || deep >= 24 || --budget < 0) { for (int k = 0; k < N; ++k) A[k] += B.a9[k]; return; } const End c0 = B.end(Q, 0), c1 = B.end(Q, NN / 2), c2 = B.end(Q, NN - 1); const double m = 0.5 * (y0 + y1); again(again, y0, m, deep + 1, &c0, &c1, nullptr); again(again, m, y1, deep + 1, &c1, &c2, nullptr); };
    End b0; for (size_t i = 0; i + 1 < at.size(); ++i) { End b1; stretch(stretch, at[i], at[i + 1], 0, i ? &b0 : e0, i + 2 == at.size() ? e1 : nullptr, &b1); b0 = b1; } if (last) *last = b0; };
  End tail; bool tailed = false; for (size_t i = 0; i < P.size();) { size_t j = i + 1; const int how = loose.empty() ? 0 : loose[i]; if (how >= 2) { const End from = tail; const End* const e0 = tailed ? &from : nullptr; tail.q.u = 1e300; if (how == 3) smooth(smooth, P[i], 0, e0, nullptr, &tail); else together(together, P[i], 0, &feet[i * NN], e0, nullptr, &tail); tailed = true; ++i; continue; }
    tailed = false; if (level(i, j)) i = j; else { if (loose.empty() || loose[i] != 0 || !conic(i)) along(along, P[i], 0, nullptr, nullptr); ++i; } }
  for (const auto& g : gaps) straight(g.first, g.second);
  // rings that go round both ways (as a thread): the integral across is not the same after a turn, so what a ring gives depends on where it
  // is begun. All are brought to one u: from its start to there, as often as it goes round in v, the integral over a whole turn of v
  if (roundBoth) for (const auto& q : starts) { const double u0 = q.first, u1 = starts[0].first; const int n = 1 + (int)(16 * std::fabs(u1 - u0) / s.periodU()); const std::vector<double>&gx = gaussTable().x[12], &gw = gaussTable().w[12]; double o[N];
      for (int k = 0; k < n; ++k) for (size_t g = 0; g < gx.size(); ++g) { f.at(u0 + (u1 - u0) * (k + gx[g]) / n, f.from + s.periodV(), o); for (int i = 0; i < N; ++i) A[i] += q.second * gw[g] * (u1 - u0) / n * o[i]; } }
  for (size_t i = 0; i < loose.size(); ++i) if (loose[i] == 1) { const Strip z = strip(P[i], c, &feet[i * NN]); M.strips += z.v; M.rim = M.rim + z.n; }
  for (double& a : A) a *= sg;

  // ---- a closed surface: the rings leave open how often the whole is in it
  if (shut) { double W[FormT::W]; f.whole(W); double n = 0; if (sgn * A[2] < -1e-6 * W[2]) n = std::ceil(-sgn * A[2] / W[2] - 1e-6); else if (sgn * A[2] > (1 + 1e-6) * W[2]) n = -std::floor(sgn * A[2] / W[2]); else if (twice && std::fabs(A[2]) <= 1e-6 * W[2]) n = 1;
      else if (!roundU && !roundV && std::fabs(A[2]) <= 1e-6 * W[2]) {  // a speck, or all but a speck: so small that the integral above, good to some 1e-9 of the whole, may not tell. The polygon of the points in (u, v) does
        double sh = 0; const UV o = P.empty() ? UV{} : P[0].q[0]; auto seg = [&](const UV& a, const UV& b) { sh += (a.u - o.u) * (b.v - o.v) - (b.u - o.u) * (a.v - o.v); }; for (const Piece& p : P) for (int i = 0; i + 1 < NN; ++i) seg(p.q[i], p.q[i + 1]); for (const auto& g : gaps) seg(g.first, g.second); if (sgn * sh < 0) n = 1; }
      else if (sgn * A[2] < -1e-9 * W[2]) n = 1;  // (the last: all but a speck)
    if (n != 0) { for (int i = 0; i < FormT::W; ++i) A[i] += sgn * n * W[i]; if (s.kind == Surf::Sphere) { M.vlo = -0.5 * PI; M.vhi = 0.5 * PI; M.ulo = 0; M.uhi = TWO_PI; } else if (s.kind == Surf::Torus) { M.ulo = M.vlo = 0; M.uhi = M.vhi = TWO_PI; } else { M.ulo = s.ku.lo() - s.periodU(); M.uhi = s.ku.hi(); M.vlo = s.kv.lo(); M.vhi = s.kv.hi(); } } }
  M.n = s.kind == Surf::BSpline ? P3{A[3], A[4], A[5]} : s.f.x * A[3] + s.f.y * A[4] + s.f.z * A[5];
  M.vol3 = A[0] + M.strips; M.area = std::fabs(A[1]); M.uv = sgn * A[2]; if (roundU) { M.ulo = 0; M.uhi = TWO_PI; if (s.kind == Surf::BSpline) { M.ulo = s.ku.lo(); M.uhi = s.ku.hi(); } } if (roundBoth) { M.vlo = s.kind == Surf::BSpline ? s.kv.lo() : 0; M.vhi = M.vlo + s.periodV(); }
  if (s.kind != Surf::Plane) patchBox(s, M.ulo, M.uhi, M.vlo, M.vhi, M.box); else for (const Piece& p : P) for (const UV& q : p.q) M.box.add(s.eval(q.u, q.v));
  if (!std::isfinite(M.vol3) || !std::isfinite(M.uv)) { M.ok = false; M.why = "not a number"; }
  if (all) for (int i = 0; i < N; ++i) all[i] = A[i];
  return M; }

// ---- the faces measured before. One operation asks for the same face over and over (the solid, its parts, the parts as they are
// written), from another point each time. While a Memo stands, a face with the same surface and the same edges is measured once:
// n takes the volume to another point. The key is what the face is made of, not where it is kept; what is changed is measured anew.
struct Key { unsigned long long a = 0, b = 0; bool operator==(const Key& k) const { return a == k.a && b == k.b; } };
struct Hash { unsigned long long a = 0x9e3779b97f4a7c15ull, b = 0xc2b2ae3d27d4eb4full;
  void word(unsigned long long x) { a = (a ^ x) * 0xff51afd7ed558ccdull; a ^= a >> 32; b = (b + x) * 0xc4ceb9fe1a85ec53ull; b ^= b >> 29; }
  void num(double x) { if (x == 0) x = 0; unsigned long long y; static_assert(sizeof y == sizeof x, "64 bits"); std::memcpy(&y, &x, sizeof y); word(y); }
  void p3(const P3& p) { num(p.x); num(p.y); num(p.z); }
  void nums(const std::vector<double>& v) { word(v.size()); for (double x : v) num(x); }
  void p3s(const std::vector<P3>& v) { word(v.size()); for (const P3& p : v) p3(p); }
  void frame(const Frame& f) { p3(f.o); p3(f.x); p3(f.y); p3(f.z); }
  void surf(const Surf& s) { word((unsigned long long)s.kind); if (s.kind != Surf::BSpline) { frame(s.f); num(s.r); num(s.r2); return; } word((unsigned long long)(s.ku.deg * 64 + s.kv.deg) * 4 + (s.closedU ? 2 : 0) + (s.closedV ? 1 : 0)); nums(s.ku.t); nums(s.kv.t); p3s(s.cp); nums(s.w); }
  void curve(const Curve& c) { word((unsigned long long)c.kind); if (c.kind == Curve::Chain) { p3s(c.pts); surf(c.sa); surf(c.sb); word(c.qa.size()); word(c.qb.size()); return; } if (c.kind == Curve::BSpline) { word((unsigned long long)c.k.deg); nums(c.k.t); p3s(c.cp); nums(c.w); return; } frame(c.f); num(c.r); num(c.r2); }
  Key key() const { return {a ^ (b >> 31), b ^ (a << 17)}; } };
// A solid whose faces are measured, and the file written of it, read again: the numbers of the file are rounded once more, other points of a circle
// begin it, a circle is written in two halves, the lengths are millimetres. Is a face that was read still that of the solid, in every number: the same
// surface, the same rings of the same curves the same way round, all to 1e-12 of the size? Then its volume was measured already. A face that is off by
// more in anything, or written with another curve (one fitted to a chain), is none of them, and is measured. A B-spline cut to its face or carried on
// past it is the same one where it is the same polynomial in every span. Nothing is taken from what the writer says: the numbers of the two are compared
class Twins { const double k, eps, thin = 1e-12;
  // a ring as it is run through, turned with the face: the pieces of one circle after another are one. o, z, r, r2, x: the carrier, run through counterclockwise about z; turn: how far
  struct Run { int kind = 0; P3 a, b, o, z, x; double r = 0, r2 = 0, turn = 0; const Curve* c = nullptr; double t0 = 0, t1 = 0; bool back = false, whole = false; };
  struct Shape { std::vector<std::vector<Run>> rings; std::vector<P3> poles; double at = 0; int n = 0; bool ok = true; };
  bool near(const P3& a, const P3& b) const { return dist(a, b) <= eps; }
  bool along(const P3& a, const P3& b) const { return dist(a, b) <= thin; }
  bool one(const Run& a, const Run& b) const { return a.kind == b.kind && near(a.o, b.o) && along(a.z, b.z) && std::fabs(a.r - b.r) <= eps && (a.kind == Curve::Circle || (std::fabs(a.r2 - b.r2) <= eps && (along(a.x, b.x) || along(a.x, b.x * -1.0)))); }
  Shape shape(const Solid& Q, const Face& F, double u) const { Shape R; P3 sum; for (const Ring& r : F.rings) { if (r.h.empty()) { if (r.pole >= 0) { R.poles.push_back(Q.v[(size_t)r.pole].p * u); sum = sum + R.poles.back(); } continue; }
      std::vector<Run> l; for (size_t i = 0; i < r.h.size(); ++i) { const Half& h = F.flip ? r.h[r.h.size() - 1 - i] : r.h[i]; const Edge& e = Q.e[(size_t)h.e]; const Curve& c = e.c; const bool back = h.rev != F.flip; Run x; x.kind = (int)c.kind; if (c.kind == Curve::Chain) { R.ok = false; return R; }
        x.c = &c; x.t0 = e.t0; x.t1 = e.t1; x.back = back; x.a = c.eval(back ? e.t1 : e.t0) * u; x.b = c.eval(back ? e.t0 : e.t1) * u;
        if (c.kind == Curve::Circle || c.kind == Curve::Ellipse) { x.o = c.f.o * u; x.z = cross(c.f.x, c.f.y) * (back ? -1.0 : 1.0); x.r = c.r * u; x.r2 = (c.kind == Curve::Circle ? c.r : c.r2) * u; x.x = c.f.x; if (c.kind == Curve::Ellipse && x.r2 > x.r) { std::swap(x.r, x.r2); x.x = c.f.y; } x.turn = e.t1 - e.t0; }
        if (!l.empty() && x.turn > 0 && l.back().turn > 0 && one(l.back(), x) && near(l.back().b, x.a)) { l.back().turn += x.turn; l.back().b = x.b; } else l.push_back(x); }
      if (l.size() > 1 && l[0].turn > 0 && l.back().turn > 0 && one(l.back(), l[0]) && near(l.back().b, l[0].a)) { l[0].a = l.back().a; l[0].turn += l.back().turn; l.pop_back(); }
      if (l.size() == 1 && l[0].turn > 0 && near(l[0].a, l[0].b)) { l[0].whole = true; sum = sum + l[0].o; } else for (const Run& x : l) sum = sum + x.a; R.n += (int)l.size(); R.rings.push_back(std::move(l)); }
    R.at = 0.5377 * sum.x + 0.6318 * sum.y + 0.5583 * sum.z; return R; }
  static bool knots(const Knots& a, const Knots& b, double thin) { if (a.deg != b.deg || a.t.size() != b.t.size()) return false; const double T = a.t.back() - a.t.front(); for (size_t i = 0; i < a.t.size(); ++i) if (!(std::fabs(a.t[i] - b.t[i]) <= thin * T)) return false; return true; }
  bool net(const std::vector<P3>& a, const std::vector<double>& wa, const std::vector<P3>& b, const std::vector<double>& wb) const { if (a.size() != b.size()) return false; for (size_t i = 0; i < a.size(); ++i) if (!near(a[i] * k, b[i])) return false;
    const double x = wa.empty() ? 1 : wa[0], y = wb.empty() ? 1 : wb[0]; for (size_t i = 0; i < a.size(); ++i) { const double p = wa.empty() ? 1 : wa[i], q = wb.empty() ? 1 : wb[i]; if (!(std::fabs(p * y - q * x) <= thin * std::fabs(q * x))) return false; } return true; }
  // b: a cut to a part of its range, or carried on past it, with the same parameters. The spans of b, each with that of a it lies in, and the basis of both at deg + 1 places of each
  struct Spans { int n = 0; std::vector<int> a, b; std::vector<double> A, B; };
  static bool spans(const Knots& a, const Knots& b, double thin, Spans& R) { if (a.deg != b.deg || a.deg > 25) return false; const double T = thin * (a.hi() - a.lo()); const int p = a.deg; double E[3][26];
    for (int i = p; i < b.count(); ++i) { const double lo = b.t[(size_t)i], hi = b.t[(size_t)i + 1]; if (!(hi > lo)) continue; const int s = a.span(0.5 * (lo + hi)); if ((lo < a.t[(size_t)s] - T && s > p && a.t[(size_t)s] > a.lo()) || (hi > a.t[(size_t)s + 1] + T && a.t[(size_t)s + 1] < a.hi())) return false;
      if (lo < a.lo() - (a.t[(size_t)s + 1] - a.t[(size_t)s]) || hi > a.hi() + (a.t[(size_t)s + 1] - a.t[(size_t)s])) return false; R.a.push_back(s - p); R.b.push_back(i - p); ++R.n;
      for (int k = 0; k <= p; ++k) { const double x = lo + (hi - lo) * (k + 0.5) / (p + 1); a.basisTo<0>(s, x, E); R.A.insert(R.A.end(), E[0], E[0] + p + 1); b.basisTo<0>(i, x, E); R.B.insert(R.B.end(), E[0], E[0] + p + 1); } }
    return R.n > 0; }
  // of the places x, y (indices into the spans) of the two nets: the same point, the weights in one and the same proportion (told by the first)
  bool cut(const Knots& au, const Knots* av, const std::vector<P3>& a, const std::vector<double>& wa, const Knots& bu, const Knots* bv, const std::vector<P3>& b, const std::vector<double>& wb) const { Spans U, V; if (!spans(au, bu, thin, U)) return false; if (av) { if (!spans(*av, *bv, thin, V)) return false; } else { V.n = 1; V.a = V.b = {0}; V.A = V.B = {1}; }
    const int p = au.deg, q = av ? av->deg : 0, na = av ? av->count() : 1, nb = bv ? bv->count() : 1; double by = 0; auto sum = [&](const std::vector<P3>& c, const std::vector<double>& w, int n, int i0, int j0, const double* X, const double* Y, double& z) { Pack4 h; for (int i = 0; i <= p; ++i) for (int j = 0; j <= q; ++j) { const size_t id = (size_t)((i0 + i) * n + j0 + j); const P3& g = c[id]; h.add(pack2(g.x, g.y), pack2(g.z, 1), w.empty() ? X[i] * Y[j] : X[i] * Y[j] * w[id]); } z = h.w(); return h.xyz() * (1 / z); };
    for (int s = 0; s < U.n; ++s) for (int t = 0; t < V.n; ++t) for (int x = 0; x <= p; ++x) for (int y = 0; y <= q; ++y) { const size_t f = (size_t)((s * (p + 1) + x) * (p + 1)), g = (size_t)((t * (q + 1) + y) * (q + 1)); double za, zb; const P3 pa = sum(a, wa, na, U.a[(size_t)s], V.a[(size_t)t], &U.A[f], &V.A[g], za), pb = sum(b, wb, nb, U.b[(size_t)s], V.b[(size_t)t], &U.B[f], &V.B[g], zb);
          if (by == 0) by = zb / za; if (!(za > 0) || !(zb > 0) || !near(pa * k, pb) || !(std::fabs(zb - by * za) <= thin * zb)) return false; }
    return true; }
  bool same(const Run& a, const Run& b) const { if (a.kind != b.kind || a.whole != b.whole) return false; if (!a.whole && (!near(a.a, b.a) || !near(a.b, b.b))) return false; if (a.kind == Curve::Line) return true; if (a.turn > 0) return one(a, b) && std::fabs(a.turn - b.turn) * a.r <= 4 * eps;
    return a.kind == Curve::BSpline && a.back == b.back && ((knots(a.c->k, b.c->k, thin) && net(a.c->cp, a.c->w, b.c->cp, b.c->w)) || cut(a.c->k, nullptr, a.c->cp, a.c->w, b.c->k, nullptr, b.c->cp, b.c->w)) && std::fabs(a.t0 - b.t0) + std::fabs(a.t1 - b.t1) <= 1e-10 * (a.c->k.hi() - a.c->k.lo()); }
  bool same(const Surf& a, const Surf& b) const { if (a.kind != b.kind) return false; if (a.kind == Surf::BSpline) return a.closedU == b.closedU && a.closedV == b.closedV && ((knots(a.ku, b.ku, thin) && knots(a.kv, b.kv, thin) && net(a.cp, a.w, b.cp, b.w)) || (!a.closedU && !a.closedV && cut(a.ku, &a.kv, a.cp, a.w, b.ku, &b.kv, b.cp, b.w)));
    const P3 d = b.f.o - a.f.o * k; if (a.kind == Surf::Sphere) return norm(d) <= eps && std::fabs(a.r * k - b.r) <= eps && dot(cross(a.f.x, a.f.y), a.f.z) * dot(cross(b.f.x, b.f.y), b.f.z) > 0; if (!along(a.f.z, b.f.z) || !(dot(cross(a.f.x, a.f.y), a.f.z) * dot(cross(b.f.x, b.f.y), b.f.z) > 0)) return false; const double h = dot(d, a.f.z), off = norm(d - a.f.z * h);
    switch (a.kind) { case Surf::Plane: return std::fabs(h) <= eps && off <= 1e12 * eps; case Surf::Cylinder: return off <= eps && std::fabs(h) <= 1e12 * eps && std::fabs(a.r * k - b.r) <= eps;
      case Surf::Cone: return off <= eps && std::fabs(a.r2 - b.r2) <= thin && std::fabs(a.r * k + h * std::tan(a.r2) - b.r) <= eps; case Surf::Torus: return norm(d) <= eps && std::fabs(a.r * k - b.r) <= eps && std::fabs(a.r2 * k - b.r2) <= eps; default: return false; } }
  struct At { const Solid* S; const Face* F; Shape s; }; std::vector<At> made; std::vector<std::pair<double, size_t>> order;
 public:
  // L: the solids as they were measured (they stay where they are); k: how long their unit is in that of what will be asked; size: of them all
  Twins(const std::vector<const Solid*>& L, double k_, double size) : k(k_), eps(1e-12 * size * k_) { for (const Solid* S : L) for (const Face& f : S->f) { Shape s = shape(*S, f, k); if (s.ok) { order.push_back({s.at, made.size()}); made.push_back({S, &f, std::move(s)}); } } std::sort(order.begin(), order.end()); }
  double unit() const { return k; }
  // the face that the face F of Q is, and its solid, or nothing
  std::pair<const Solid*, const Face*> of(const Solid& Q, const Face& F) const { const std::pair<const Solid*, const Face*> none{nullptr, nullptr}; bool any = false; for (const Ring& r : F.rings) any = any || !r.h.empty(); if (!any) return none; const Shape B = shape(Q, F, 1); if (!B.ok) return none; const double w = eps * (2 + 2 * B.n);
    for (auto i = std::lower_bound(order.begin(), order.end(), std::make_pair(B.at - w, (size_t)0)); i != order.end() && i->first <= B.at + w; ++i) { const At& w0 = made[i->second]; const Face& G = *w0.F; const Shape& A = w0.s; if (G.flip != F.flip || A.n != B.n || A.rings.size() != B.rings.size() || A.poles.size() != B.poles.size() || G.s.kind != F.s.kind || (F.s.kind != Surf::BSpline && !same(G.s, F.s))) continue;
      std::vector<char> had(B.rings.size() + B.poles.size(), 0); bool all = true; for (const P3& p : A.poles) { bool hit = false; for (size_t j = 0; j < B.poles.size() && !hit; ++j) if (!had[B.rings.size() + j] && near(p, B.poles[j])) hit = had[B.rings.size() + j] = 1; all = all && hit; }
      for (size_t x = 0; x < A.rings.size() && all; ++x) { const auto& a = A.rings[x]; bool hit = false; for (size_t j = 0; j < B.rings.size() && !hit; ++j) { const auto& b = B.rings[j]; if (had[j] || a.size() != b.size()) continue;
            for (size_t t = 0; t < b.size() && !hit; ++t) { bool g = true; for (size_t n = 0; n < a.size() && g; ++n) g = same(a[n], b[(n + t) % b.size()]); if (g) hit = had[j] = 1; } } all = hit; }
      if (all && (F.s.kind != Surf::BSpline || same(G.s, F.s))) return {w0.S, w0.F}; } return none; } };

// fine: how finely the faces are measured from here on (measureAnew). twins: of a solid measured already
struct Memo { struct At { FaceMeasure m; P3 c; double size, fine; }; double fine = 1e-13; const Twins* twins = nullptr; struct Of { size_t operator()(const Key& k) const { return (size_t)(k.a ^ k.b); } };
  std::unordered_map<Key, At, Of> seen; Memo* outer; const bool mine; static Memo*& now() { static thread_local Memo* m = nullptr; return m; }
  explicit Memo(bool apart = false) : outer(now()), mine(apart || !outer) { if (mine) now() = this; }  // (within another: that one goes on; apart: not before this one ends)
  ~Memo() { if (mine) now() = outer; }
  Memo(const Memo&) = delete; Memo& operator=(const Memo&) = delete; };

// the face as it looks along the normal of its surface: a face and its back are one
inline Key keyOf(const Solid& S, const Face& F) {
  Hash h; h.surf(F.s); unsigned long long a = 0, b = 0; size_t n = 0; for (const Ring& r : F.rings) { unsigned long long ra = r.h.size(), rb = r.h.size(); for (const Half& x : r.h) { const Edge& e = S.e[(size_t)x.e]; Hash q; q.curve(e.c); q.num(e.t0); q.num(e.t1); q.word((x.rev != F.flip ? 2 : 0) + (e.v0 == e.v1 ? 1 : 0)); const Key k = q.key(); ra += k.a; rb += k.b; ++n; } Hash q; q.word(ra); q.word(rb); a += q.a; b += q.b; }
  h.word(n); h.word(a); h.word(b); return h.key(); }

// what is measured of a face from c, from another point; and of a face k times as large
inline void from(FaceMeasure& m, const P3& was, const P3& c) { const P3 d = c - was; m.vol3 -= dot(d, m.n + m.rim); m.strips -= dot(d, m.rim); }
inline void larger(FaceMeasure& m, const Surf& s, double k) { m.vol3 *= k * k * k; m.strips *= k * k * k; m.area *= k * k; m.n = m.n * (k * k); m.rim = m.rim * (k * k); m.box.lo = m.box.lo * k; m.box.hi = m.box.hi * k; const double u = s.kind == Surf::Plane ? k : 1, v = s.kind == Surf::Plane || s.kind == Surf::Cylinder || s.kind == Surf::Cone ? k : 1; m.uv *= u * v; m.ulo *= u; m.uhi *= u; m.vlo *= v; m.vhi *= v; }
// (ahead: what measureAnew gives for it, if that is known already)
inline FaceMeasure measureFace(const Solid& S, const Face& F, const P3& c, double size, bool wantArea = false, FaceMeasure* ahead = nullptr) {
  Memo* const M = Memo::now(); if (!M || wantArea) return ahead ? std::move(*ahead) : measureAnew(S, F, c, size, wantArea);
  auto turned = [&](FaceMeasure m) { if (F.flip) { m.vol3 = -m.vol3; m.n = m.n * -1.0; m.rim = m.rim * -1.0; m.strips = -m.strips; m.turnsU = -m.turnsU; m.turnsV = -m.turnsV; } return m; };
  const Key k = keyOf(S, F); auto it = M->seen.find(k); auto good = [&] { return it != M->seen.end() && it->second.size <= 4 * size && it->second.fine <= M->fine; };
  if (!good() && !ahead && M->twins) { const double u = M->twins->unit(); const auto g = M->twins->of(S, F); if (g.first && g.first != &S) { const auto was = M->seen.find(keyOf(*g.first, *g.second)); if (was != M->seen.end()) { Memo::At a = was->second; larger(a.m, F.s, u); a.c = a.c * u; a.size *= u; M->seen[k] = a; it = M->seen.find(k); } } }
  if (good()) { FaceMeasure m = it->second.m; from(m, it->second.c, c); return turned(std::move(m)); }
  FaceMeasure m = ahead ? std::move(*ahead) : measureAnew(S, F, c, size, false, M->fine); if (m.ok) M->seen[k] = {turned(m), c, size, M->fine}; return m; }

// about how long measureAnew takes, in units of roughly a microsecond (only to share the work out: nothing depends on it)
inline double effort(const Solid& S, const Face& F) { double n = 1; for (const Ring& r : F.rings) for (const Half& h : r.h) { const Curve& c = S.e[(size_t)h.e].c; n += c.kind == Curve::Chain ? 0.5 * (double)c.pts.size() + 4 : c.kind == Curve::BSpline ? 4 + 0.5 * (double)c.cp.size() : c.kind == Curve::Line ? 0.5 : 2; } return n * (F.s.kind == Surf::BSpline ? 8 : F.s.kind == Surf::Plane ? 0.5 : 1.5); }

// the faces of a solid measured from one point, by several threads (par.hpp): at(i) is what measureFace(S, S.f[i], c, size, wantArea)
// gives, to the last bit, when the faces are asked for in order. Only measureAnew is done ahead; the Memo is asked and filled in at(),
// so that the order is that of a plain loop. With Known (the keys of the Memo at one time, and of what is measured since) the Memo is
// not looked at before at(): then the Ahead may be made on another thread than the one whose Memo it is, while that one goes on. What could not be done ahead (it threw) is done, and throws, in at().
struct Known { std::unordered_map<Key, double, Memo::Of> size; double fine = 1e-13; Known() { if (const Memo* const M = Memo::now()) fine = M->fine; if (const Memo* const M = Memo::now()) for (const auto& x : M->seen) size[x.first] = x.second.size; } };
class Ahead { const Solid& S; const P3 c; const double size; const bool area; std::vector<FaceMeasure> m; std::vector<char> have;
 public:
  Ahead(const Solid& S_, const P3& c_, double size_, bool wantArea = false, Known* known = nullptr) : S(S_), c(c_), size(size_), area(wantArea) {
    if (S.f.size() < 2 || par::threads() < 2) return; std::vector<std::pair<double, size_t>> w; double all = 0; for (size_t i = 0; i < S.f.size(); ++i) { w.push_back({-effort(S, S.f[i]), i}); all -= w.back().first; } if (all < 150) return;  // (waking a thread costs some 10 microseconds)
    Memo* const M = Memo::now(); const double fine = area ? 1e-13 : known ? known->fine : M ? M->fine : 1e-13; if ((M || known) && !area) { std::unordered_map<Key, char, Memo::Of> mine; size_t n = 0; for (size_t i = 0; i < w.size(); ++i) { const Key k = keyOf(S, S.f[i]); bool has; if (known) { const auto r = known->size.insert({k, size}); has = !r.second && r.first->second <= 4 * size; if (!has) r.first->second = size; } else { const auto it = M->seen.find(k); has = (it != M->seen.end() && it->second.size <= 4 * size && it->second.fine <= fine) || !mine.insert({k, 1}).second || (M->twins && M->twins->of(S, S.f[i]).first); } if (!has) w[n++] = w[i]; } w.resize(n); }
    if (w.size() < 2) return; std::sort(w.begin(), w.end()); m.resize(S.f.size()); have.assign(S.f.size(), 0);  // (the long ones first)
    par::each(w.size(), [&](size_t j) { const size_t i = w[j].second; try { m[i] = measureAnew(S, S.f[i], c, size, area, fine); have[i] = 1; } catch (...) {} }); }
  FaceMeasure at(size_t i) { return i < have.size() && have[i] ? measureFace(S, S.f[i], c, size, area, &m[i]) : measureFace(S, S.f[i], c, size, area); } };

// a scale and a middle for the sums, not the extent of the solid: of the vertices and 9 points of each edge (a twisted edge can bulge out between
// them, and a face can go beyond all of its edges). Its users take its size and middle only (docs/hardening/check.md, 2.7); a box that holds the
// solid is measureSolid().box
inline Box edgeBox(const Solid& S) { Box B; for (const Vertex& v : S.v) B.add(v.p); for (const Edge& e : S.e) for (int i = 0; i <= 8; ++i) B.add(e.c.kind == Curve::Chain ? e.c.pts[(size_t)std::lround(std::floor((e.c.pts.size() - 1) * i / 8.0))] : e.c.eval(e.t0 + (e.t1 - e.t0) * i / 8.0));
  for (const Face& f : S.f) { bool any = false; for (const Ring& r : f.rings) if (!r.h.empty()) any = true; if (any || (f.s.kind != Surf::Sphere && f.s.kind != Surf::Torus && f.s.kind != Surf::BSpline)) continue; if (f.s.kind == Surf::BSpline) for (const P3& p : f.s.cp) B.add(p); else { const double r = f.s.r + (f.s.kind == Surf::Torus ? f.s.r2 : 0); B.add(f.s.f.o + P3{r, r, r}); B.add(f.s.f.o - P3{r, r, r}); } }
  return B; }

}  // namespace fvol

struct SolidMeasure { double volume = 0, area = 0; Box box; bool ok = true; std::string why; std::vector<fvol::FaceMeasure> faces; };
inline SolidMeasure measureSolid(const Solid& S, bool wantArea = true) {
  SolidMeasure M; const Box b = fvol::edgeBox(S); if (S.f.empty()) return M; const P3 c = (b.lo + b.hi) * 0.5; const double size = b.size(); double v = 0;
  fvol::Ahead A(S, c, size, wantArea); for (size_t i = 0; i < S.f.size(); ++i) { fvol::FaceMeasure m = A.at(i); if (!m.ok && M.ok) { M.ok = false; M.why = "face " + std::to_string(i) + ": " + m.why; } v += m.vol3; M.area += m.area; if (m.box.lo.x <= m.box.hi.x) { M.box.add(m.box.lo); M.box.add(m.box.hi); } M.faces.push_back(std::move(m)); }
  M.volume = v / 3; return M; }
// not a number where a face cannot be measured
// without the strips between the edges and their surfaces: for a check that has to see a gap (a face left out, a part that does not close)
inline double bareVolume(const Solid& S) { const SolidMeasure M = measureSolid(S, false); if (!M.ok) return std::numeric_limits<double>::quiet_NaN(); double v = 0; for (const fvol::FaceMeasure& m : M.faces) v += m.bare() / 3; return v; }
inline double volume(const Solid& S) { const SolidMeasure M = measureSolid(S, false); return M.ok ? M.volume : std::numeric_limits<double>::quiet_NaN(); }
// the volume as measured from one point c. Where edges lie a little off their faces (files do that) the volume depends on
// the point; volumes that are compared or added up are measured from the same one
inline double volumeFrom(const Solid& S, fvol::Ahead& A) { double v = 0; for (size_t i = 0; i < S.f.size(); ++i) { const fvol::FaceMeasure m = A.at(i); if (!m.ok) return std::numeric_limits<double>::quiet_NaN(); v += m.vol3 / 3; } return v; }
inline double volumeFrom(const Solid& S, const P3& c, double size) { fvol::Ahead A(S, c, size); return volumeFrom(S, A); }
// the volume only as fine as it is asked for (of the cube of the size): to tell on which side of a bound it is
inline double roughVolume(const Solid& S, double fine) { const Box b = fvol::edgeBox(S); const P3 c = (b.lo + b.hi) * 0.5; double v = 0; for (const Face& f : S.f) { const fvol::FaceMeasure m = fvol::measureAnew(S, f, c, b.size(), false, std::max(fine, 1e-13)); if (!m.ok) return std::numeric_limits<double>::quiet_NaN(); v += m.vol3; } return v / 3; }
struct Middle { P3 c; double size = 0; };
inline Middle middle(std::initializer_list<const Solid*> L) { Box b; for (const Solid* s : L) { const Box q = fvol::edgeBox(*s); if (!s->f.empty()) { b.add(q.lo); b.add(q.hi); } } return {(b.lo + b.hi) * 0.5, b.size()}; }
inline double area(const Solid& S) { const SolidMeasure M = measureSolid(S, true); return M.ok ? M.area : std::numeric_limits<double>::quiet_NaN(); }
inline Box box(const Solid& S) { return measureSolid(S, false).box; }  // (holds the solid; on a curved face it may be larger than the face)

}  // namespace geonel
