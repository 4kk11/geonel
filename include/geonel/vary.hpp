// fast/fb_vary.hpp — a sheet moved along its normals by a distance that is another from place to place (Rhino: VariableOffsetSrf).
//
//   offsetVaried(S, options)     S: a sheet of one face. options.corner: the distances at the corners of the range of its surface (u0 v0, u1 v0, u0 v1, u1 v1), evenly between them;
//                                options.at: places with a distance of their own, which dies away smoothly towards the sides (and towards the others). solid: what lies between the two
//   variedDistance(u, v, options)   the distance by itself, u and v from 0 to 1
// The rule is that of Rhino 8 (Surface.VariableOffset, found out by asking it): each place has the weight h(u) h(v), h running from 0 at a side to 1 at the place by 6 t^5 - 15 t^4 + 10 t^3.
// Refused (FastError): input; gone: it bends more sharply than it is moved, or runs through itself; config: round a closed surface with two distances at one place; those of deformed and thicken
#pragma once
#include "fb_deform.hpp"
#include "fb_push.hpp"

namespace fb {

struct VaryOptions { std::array<double, 4> corner{1, 1, 1, 1}; struct At { P3 p; double d = 0; }; std::vector<At> at; bool solid = false; double tol = 0; };

namespace fvary {
inline double ease(double t) { t = std::min(1.0, std::max(0.0, t)); return t * t * t * (10 + t * (-15 + 6 * t)); }
inline double hump(double x, double at) { return x <= at ? (at > 0 ? ease(x / at) : 1) : (at < 1 ? ease((1 - x) / (1 - at)) : 1); }
struct Rule { std::array<double, 4> c; std::vector<std::array<double, 3>> h;  // u, v, how much
  double even(double u, double v) const { return (1 - v) * ((1 - u) * c[0] + u * c[1]) + v * ((1 - u) * c[2] + u * c[3]); }
  double operator()(double u, double v) const { double d = even(u, v); for (const auto& x : h) d += x[2] * hump(u, x[0]) * hump(v, x[1]); return d; } };
inline Rule rule(const std::array<double, 4>& c, const std::vector<std::array<double, 3>>& at) {  // at: u, v, the distance there
  Rule r; r.c = c; const size_t n = at.size(); std::vector<std::vector<double>> M(n, std::vector<double>(n + 1)); for (size_t i = 0; i < n; ++i) { for (size_t j = 0; j < n; ++j) M[i][j] = hump(at[i][0], at[j][0]) * hump(at[i][1], at[j][1]); M[i][n] = at[i][2] - r.even(at[i][0], at[i][1]); }
  for (size_t k = 0; k < n; ++k) { size_t b = k; for (size_t i = k; i < n; ++i) if (std::fabs(M[i][k]) > std::fabs(M[b][k])) b = i; std::swap(M[b], M[k]); if (!(std::fabs(M[k][k]) > 1e-9)) throw FastError("input", "two distances at one place"); for (size_t i = 0; i < n; ++i) if (i != k) { const double f = M[i][k] / M[k][k]; for (size_t j = k; j <= n; ++j) M[i][j] -= f * M[k][j]; } }
  for (size_t k = 0; k < n; ++k) r.h.push_back({at[k][0], at[k][1], M[k][n] / M[k][k]}); return r; }
}  // namespace fvary

// edges that are chains of points as smooth curves, for a chain runs at another speed between every two of its points
inline Solid smoothed(Solid S, double eps) {
  for (Edge& e : S.e) { if (e.c.kind != Curve::Chain) continue; std::vector<double> br; curveBreaks(e.c, e.t0, e.t1, br); if (br.size() > 9) { std::vector<double> z; for (size_t i = 0; i < 9; ++i) z.push_back(br[i * (br.size() - 1) / 8]); br = z; } const Surf& s = S.f[0].s; auto on = [&](double t) { const P3 p = e.c.eval(t); const UV q = s.nearest(p); return s.eval(q.u, q.v); }; Curve c; if (!fitCurve([&](double t, P3& p, P3& T) { p = on(t); const double u = std::max(e.t0, t - 1e-3), v = std::min(e.t1, t + 1e-3); T = unit(e.c.eval(v) - e.c.eval(u)); return true; }, br, eps, c)) throw FastError("input", "an edge that is no smooth curve"); e.c = c; e.t0 = c.k.lo(); e.t1 = c.k.hi(); e.tol = std::max(e.tol, 2 * eps); }
  return S; }

inline Solid offsetVaried(const Solid& in, const VaryOptions& O) {
  if (in.f.size() != 1) throw FastError("input", "a sheet of one face is expected"); const Solid S = O.solid ? smoothed(in, 0.1 * (O.tol > 0 ? O.tol : 1e-6 * boxOf(in).size())) : in;
  if (S.f.size() != 1 || !foff::isOpen(S)) throw FastError("input", "a sheet of one face is expected"); const Face& F = S.f[0]; const Surf s = F.s; const double size = boxOf(S).size(), tol = O.tol > 0 ? O.tol : 1e-6 * size; double u0, u1, v0, v1; bool ru = false, rv = false; if (s.kind == Surf::BSpline) { u0 = s.ku.lo(); u1 = s.ku.hi(); v0 = s.kv.lo(); v1 = s.kv.hi(); ru = s.periodicU(); rv = s.periodicV(); } else { const flocal::Bounds b = flocal::boundsOf(S, 0); u0 = b.u0; u1 = b.u1; v0 = b.v0; v1 = b.v1; ru = b.ru; rv = b.rv; }
  const auto& c = O.corner; double most = 0; for (double d : c) { if (!std::isfinite(d)) throw FastError("input", "a distance is missing"); most = std::max(most, std::fabs(d)); } if ((ru && (c[0] != c[1] || c[2] != c[3])) || (rv && (c[0] != c[2] || c[1] != c[3]))) throw FastError("config", "a closed surface has one distance where it closes");
  auto share = [&](const UV& q) { UV z = q; if (s.periodicU()) z.u += s.periodU() * std::round((0.5 * (u0 + u1) - z.u) / s.periodU()); if (s.periodicV()) z.v += s.periodV() * std::round((0.5 * (v0 + v1) - z.v) / s.periodV()); return UV{std::min(1.0, std::max(0.0, (z.u - u0) / (u1 - u0))), std::min(1.0, std::max(0.0, (z.v - v0) / (v1 - v0)))}; };
  std::vector<std::array<double, 3>> h; for (const auto& a : O.at) { if (!std::isfinite(a.d + norm(a.p))) throw FastError("input", "a distance is missing"); const UV q = s.nearest(a.p); if (dist(s.eval(q.u, q.v), a.p) > 0.01 * size) throw FastError("input", "a place beside the sheet"); const UV z = share(q); h.push_back({z.u, z.v, a.d}); most = std::max(most, std::fabs(a.d)); } if (!(most > 1e-9 * size)) throw FastError("miss", "nothing is moved"); const fvary::Rule r = fvary::rule(c, h);
  auto go = [&](const P3& p) { const UV q = s.nearest(p), z = share(q); const P3 o = s.eval(q.u, q.v), n = s.normal(q.u, q.v); return o + n * (r(z.u, z.v) * (F.flip ? -1 : 1) + dot(p - o, n)); };  // (what is beside the sheet goes along, so that it is a map of space)
  // does it bend more sharply than it is moved: the new normal has to look the old way everywhere
  for (int i = 1; i < 32; ++i) for (int j = 1; j < 32; ++j) { const double u = u0 + (u1 - u0) * i / 32, v = v0 + (v1 - v0) * j / 32, hu = 1e-4 * (u1 - u0), hv = 1e-4 * (v1 - v0); const P3 a = go(s.eval(u + hu, v)) - go(s.eval(u - hu, v)), b = go(s.eval(u, v + hv)) - go(s.eval(u, v - hv)); if (!(dot(cross(a, b), s.normal(u, v)) > 0)) throw FastError("gone", "the sheet bends more sharply than it is moved"); }
  SpaceMap m; m.at = go; DeformOptions o; o.tol = tol; Solid R = deformed(S, m, o); R.unit = S.unit; R.unitInMetres = S.unitInMetres; R.f[0].flip = [&] { const Surf& t = R.f[0].s; const Domain D = faceDomain(S, 0); UV q; P3 p; if (!D.inside(q, p)) return R.f[0].flip; const UV w = t.nearest(go(p)); return dot(t.normal(w.u, w.v), s.normal(q.u, q.v) * (F.flip ? -1 : 1)) < 0; }(); if (!O.solid) return R;
  // the two and the walls between them
  double lo = 1e300, hi = -1e300; for (int i = 0; i <= 32; ++i) for (int j = 0; j <= 32; ++j) { const double d = r(i / 32.0, j / 32.0); lo = std::min(lo, d); hi = std::max(hi, d); } if (lo <= 1e-9 * size && hi >= -1e-9 * size) throw FastError("gone", "the two sheets touch where the distance is nothing");
  const bool up = lo > 0; Solid B = foff::between(up ? S : R, up ? R : S, [&](int e, double k, P3& a, P3& b) { const P3 p = ftidy::along(S.e[(size_t)e], k), q = go(p); a = up ? p : q; b = up ? q : p; }, 0.1 * tol); B.unit = S.unit; B.unitInMetres = S.unitInMetres; return B; }

}  // namespace fb
