// fast/fb_bulge.hpp — the bulge of a sheet beside an edge, another one at every place of it (Rhino: EndBulge).
//
//   bulgeAlong(S, edge, k0, k1, keep, mid)     near that edge the sheet goes k0 times as far out at the start of the edge (as its curve runs), k1 at its end, evenly between, or by way of `mid` in
//                                              the middle (0: none). keep 1: it leaves the edge in the same directions, 2: and bends there as it did. (k0 = k1 without weights is bulgeSheet of fb_match.hpp)
//
// The rows of control points beside the edge are functions along it: c1 = c0 + k d, c2 by k d and k^2 dd (d, dd: the first two derivatives across the edge). A product with k is of a higher degree along
// the edge, so the degree goes up first (by 1 for keep 1, by 2 for keep 2; twice that with a middle): then the products are met exactly, not only at the control points, and the sheet stays tangent to
// what it was tangent to all along the edge.
// Refused (FastError): input; closed: an edge that closes on itself (its start is its end); and as bulgeSheet: fold, cross, joined, trimmed
#pragma once
#include "fb_match.hpp"

namespace fb {

inline Solid bulgeAlong(const Solid& A, int edge, double k0, double k1, int keep = 2, double mid = 0) {
  using namespace fmatch; if (!(k0 > 0) || !(k1 > 0) || !(mid >= 0) || !std::isfinite(k0 + k1 + mid) || keep < 1 || keep > 2) throw FastError("input", "a bulge above nothing, keeping 1 or 2"); if (edge < 0 || edge >= (int)A.e.size()) throw FastError("input", "no such edge"); if (A.e[(size_t)edge].v0 == A.e[(size_t)edge].v1) throw FastError("closed", "an edge that closes on itself has one bulge all round");
  int side; const Surf s0 = roomy(sideFirst(A, edge, side), keep, 1); const int up = mid > 0 ? 2 * keep : k0 != k1 ? keep : 0; if (s0.ku.deg + up > 24) throw FastError("input", "the degree along the edge is too high"); Surf s = nurbs::raise(s0, s0.ku.deg + up, s0.kv.deg); const Start z(s0.kv); const double lo = s0.ku.lo(), T = s0.ku.hi() - lo;
  // does the edge run as u does?
  const Edge& E = A.e[(size_t)edge]; const bool back = dist(E.c.eval(E.t0), s0.eval(lo, s0.kv.lo())) > dist(E.c.eval(E.t1), s0.eval(lo, s0.kv.lo())); auto k = [&](double t) { const double x = back ? 1 - t : t; return mid > 0 ? k0 * (2 * x - 1) * (x - 1) + mid * 4 * x * (1 - x) + k1 * x * (2 * x - 1) : k0 + (k1 - k0) * x; }; for (int i = 0; i <= 64; ++i) if (!(k(i / 64.0) > 1e-3 * std::max(k0, k1))) throw FastError("input", "between these three the bulge falls to nothing");
  // the points times their weights, and the weights, each as a function along the edge: a sheet with weights is that of four functions without, and what goes for one goes for all four
  const int nv = s0.kv.count(); const bool heavy = !s0.w.empty(); auto times = [&](const Surf& f, int i, int j) { const size_t q = (size_t)(i * nv + j); return f.w.empty() ? f.cp[q] : f.cp[q] * f.w[q]; }; Curve row[3], load[3]; for (int j = 0; j < 3; ++j) for (Curve* c : {&row[j], &load[j]}) { c->kind = Curve::BSpline; c->k = s0.ku; for (int i = 0; i < s0.ku.count(); ++i) c->cp.push_back(c == &row[j] ? times(s0, i, std::min(j, nv - 1)) : P3{heavy ? s0.w[(size_t)(i * nv + std::min(j, nv - 1))] : 1, 0, 0}); }
  std::vector<double> x; for (size_t i = 0; i + 1 < s.ku.t.size(); ++i) if (s.ku.t[i + 1] > s.ku.t[i]) for (int j = 0; j < 2 * s.ku.deg + 2; ++j) x.push_back(s.ku.t[i] + (s.ku.t[i + 1] - s.ku.t[i]) * j / (2 * s.ku.deg + 2)); x.push_back(s.ku.hi()); std::vector<P3> q;
  for (double t : x) for (const Curve* f : {row, load}) { const P3 c0 = f[0].eval(t), c1 = f[1].eval(t), c2 = f[2].eval(t); const double g = k((t - lo) / T); const P3 d = (c1 - c0) * (z.p / z.h1), dd = ((c2 - c1) * (1 / z.h2) - d * (1 / z.p)) * (z.p * (z.p - 1) / z.h1); q.push_back(z.second(c0, d * g)); q.push_back(keep == 2 ? z.third(c0, d * g, dd * (g * g)) : c2); }
  const nurbs::Net n = leastFit(s.ku, x, q, 4, false); for (int i = 0; i < s.ku.count(); ++i) for (int j = 0; j < keep; ++j) { const auto &h = n.c[(size_t)(i * 4 + j)], &m = n.c[(size_t)(i * 4 + 2 + j)]; const size_t at = (size_t)(i * nv + 1 + j); if (heavy) { if (!(m[0] > 0)) throw FastError("fold", "the surface turns over"); s.w[at] = m[0]; } const double v = heavy ? 1 / m[0] : 1; s.cp[at] = {h[0] * v, h[1] * v, h[2] * v}; }
  return finish(sideBack(s, side), true); }

}  // namespace fb
