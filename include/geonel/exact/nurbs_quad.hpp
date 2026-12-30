// nurbs_quad.hpp — the quadrature over a slab of a patch's arrangement (for the volumes, which are doubles for
// checking; no predicate uses them).
//
// A slab lies between two walls of the arrangement; the arcs of the cuts may have vertical tangents at the walls
// (their height behaves like a square root there, or like a fourth root where an arc touches the wall to higher
// order). The substitution x = a + (b - a) P(u), P(u) = u^4 (35 - 84 u + 70 u^2 - 20 u^3), P' = 140 u^3 (1 - u)^3,
// makes both kinds of root smooth in u.
#pragma once
#include "curved.hpp"
#include <algorithm>
#include <cmath>
#include <utility>
#include <vector>

namespace geonel::exact {
namespace nquad_detail {
// The integral over a slab of a vector of n functions, f(g, out) adding to
// out[0 .. n) their values at the fraction g of the slab (0 at the left wall, 1 at the right; the caller scales by the
// slab's width). Gauss-Kronrod (7, 15) on panels in u, a panel halved while the two rules differ by more than the
// tolerance: an arc can turn steeply in the middle of a slab, where the fixed rule above has few nodes (a cylinder's
// rim did: its turn round the axis came out 0.04 rad short, and the volume moved with the origin chosen on the axis).
// worst: the largest difference left where a panel could not be halved any more (the caller decides what to make of it).
// f also gets gc = 1 - g, computed without cancellation. The caller must place its node so that the distance from the
// nearer wall is right to many digits (slabNode below), not at the double a + (b - a) g: next to a wall that double
// keeps only a digit or two of the distance, and the rule's nodes there would not be where their weights assume (a
// known volume came out 2e-8 off that way).
// used: for every node of the panels that were kept, the number of the call of f that evaluated it (counted from 0)
// and its weight - for a caller that keeps what it computed at the nodes.
template <class F> inline std::vector<double> wallIntegrate(int n, F&& f, double* worst = nullptr, std::vector<std::pair<int, double>>* used = nullptr, double tol = 1e-7, int maxDepth = 14) {
  static const double xk[8] = {0.991455371120813, 0.949107912342759, 0.864864423359769, 0.741531185599394, 0.586087235467691, 0.405845151377397, 0.207784955007898, 0.0};
  static const double wk[8] = {0.022935322010529, 0.063092092629979, 0.104790010322250, 0.140653259715525, 0.169004726639267, 0.190350578064785, 0.204432940075298, 0.209482141084728};
  static const double wg[4] = {0.129484966168870, 0.279705391489277, 0.381830050505119, 0.417959183673469};  // at xk[1], xk[3], xk[5], xk[7]
  std::vector<double> total(n, 0.0), K(n), G(n), v(n); if (worst) *worst = 0;
  int calls = 0; std::pair<int, double> mine[15];
  struct Panel { double u0, u1; int depth; }; std::vector<Panel> todo{{0.0, 0.25, 0}, {0.25, 0.5, 0}, {0.5, 0.75, 0}, {0.75, 1.0, 0}};
  while (!todo.empty()) {
    const Panel p = todo.back(); todo.pop_back(); const double mid = 0.5 * (p.u0 + p.u1), half = 0.5 * (p.u1 - p.u0);
    std::fill(K.begin(), K.end(), 0.0); std::fill(G.begin(), G.end(), 0.0);
    for (int i = 0; i < 15; ++i) {
      const int j = i < 8 ? i : 14 - i; const double u = mid + (i < 8 ? -1 : 1) * xk[j] * half;
      const double uc = i < 8 ? (1 - mid) + xk[j] * half : (1 - mid) - xk[j] * half;  // 1 - u (1 - P(u) = P(1 - u))
      const double g = u * u * u * u * (35 + u * (-84 + u * (70 - 20 * u))), gc = uc * uc * uc * uc * (35 + uc * (-84 + uc * (70 - 20 * uc))), dg = 140 * u * u * u * uc * uc * uc;
      std::fill(v.begin(), v.end(), 0.0); f(g, gc, v); mine[i] = {calls++, wk[j] * half * dg};
      for (int c = 0; c < n; ++c) { K[c] += wk[j] * half * dg * v[c]; if (j % 2 == 1) G[c] += wg[j / 2] * half * dg * v[c]; }
    }
    double err = 0, size = 0; for (int c = 0; c < n; ++c) { err = std::max(err, std::fabs(K[c] - G[c])); size = std::max(size, std::fabs(K[c])); }
    const bool mayHalve = p.depth < maxDepth;
    if (err > tol * (1 + size) && mayHalve) { todo.push_back({p.u0, mid, p.depth + 1}); todo.push_back({mid, p.u1, p.depth + 1}); continue; }
    if (worst && err > tol * (1 + size)) *worst = std::max(*worst, err);
    for (int c = 0; c < n; ++c) total[c] += K[c];
    if (used) used->insert(used->end(), mine, mine + 15);
  }
  return total;
}
// A dyadic rational within 2^-199 of a wall (walls are algebraic numbers), and the node of a slab at the fraction g of its
// width (gc = 1 - g): a rational whose distance from the nearer wall is that fraction of the width to 15 digits.
inline Q wallRational(const AlgReal& w) {
  static const Q eps = Q(BigInt(1LL), BigInt::pow2(200));
  if (!w.isRational()) for (int i = 0; i < 2000 && cmp(w.hi() - w.lo(), eps) > 0; ++i) w.tighten();
  // a dyadic number (a multiple of 2^-208): the ends of the enclosure have denominators of thousands of bits after the
  // tightening, and every node of the slab would carry them into the exact root isolation (a ball on a torus took
  // minutes instead of a second)
  const Q m = (w.lo() + w.hi()) * Q::half();
  return Q(m.n * BigInt::pow2(208) / m.d, BigInt::pow2(208));
}
inline Q slabNode(const Q& A, const Q& B, double g, double gc) {
  const double width = (B - A).toDouble();
  return g <= gc ? A + Q::fromDouble(width * g) : B - Q::fromDouble(width * gc);
}
}  // namespace nquad_detail
}  // namespace geonel::exact
