// nurbs_edgeon.hpp — a side of a patch that lies in a plane (M5: a position the way through boxes used to refuse, first part)
//
// Parts made about common axes and base planes put the sides of their patches into each other's planes: the equator of
// an ellipsoid in the bottom of the body it stands on. For the curve of two patches this is the worst case - the
// curve IS the side, the system of equations is singular all along it - and the search of nurbs_ssi.hpp refuses it.
// Here it is told exactly, with rational arithmetic only (docs/M5_ENGINE.md, "the design of the first one"):
//
//   g(u, v) = n . N(u, v) - d W(u, v)   (N / W the patch; the plane n . X = d)
//
// is a polynomial whose Bernstein coefficients are g_ij = n . N_ij - d W_ij, straight from the control points.
//   * The side v = 0 lies in the plane exactly when g_i0 = 0 for all i.
//   * Then g = v h, and h has the Bernstein coefficients h_ij = g_i,j+1 * dv / (j + 1) (degree du x (dv - 1)).
//   * The patch crosses the plane along the side (does not touch it) when h(u, 0) keeps one sign: all h_i0 of one sign.
//   * A strip 0 <= v <= delta in which the patch meets the plane in the side only: h restricted to it (de Casteljau,
//     exact) has coefficients of one sign.
// The other three sides by symmetry (the patch is turned so that the side in question is v = 0).
// Used by nurbs_ssi.hpp (seamPair: the edge as a curve of its own kind, cut where it crosses the sides of the flat patch)
// and through it by booleanMany (nurbs_csg.hpp). Tests: tests_patch, testEdgeOnPlane and testEdgeInFlatFace.
#pragma once
#include "nurbs.hpp"

namespace geonel::exact {

struct SideOnPlane {
  bool on = false;        // the whole side lies in the plane
  int crossing = 0;       // +1 / -1: beside the side the patch lies on the side n . X > d / < d of the plane; 0: it touches the plane there (or h vanishes somewhere along the side)
  Q strip;                // crossing != 0: in the strip of this width beside the side (in the parameter across it) the patch meets the plane in the side only
};

namespace edgeon_detail {
// g_ij for the patch turned so that side k is j = 0, i running along it. Sides as nsolid_detail::side numbers them:
// 0: t = 0, 1: s = 1, 2: t = 1, 3: s = 0.
inline std::vector<std::vector<Q>> planeForm(const BezierPatch& P, int k, const V3& n, const Q& d, int& da, int& db) {
  const bool alongS = k == 0 || k == 2; da = alongS ? P.du : P.dv; db = alongS ? P.dv : P.du;
  std::vector<std::vector<Q>> g((size_t)da + 1, std::vector<Q>((size_t)db + 1));
  for (int i = 0; i <= da; ++i) for (int j = 0; j <= db; ++j) {
    const int jj = (k == 2 || k == 1) ? db - j : j;  // counted from the side
    const H4& h = alongS ? P.at(i, jj) : P.at(jj, i);
    g[(size_t)i][(size_t)j] = n[0] * h[0] + n[1] * h[1] + n[2] * h[2] - d * h[3];
  }
  return g;
}
inline int oneSign(const std::vector<Q>& v) { int s = 0; for (const Q& x : v) { const int t = x.sign(); if (t == 0) return 0; if (s == 0) s = t; else if (t != s) return 0; } return s; }
}  // namespace edgeon_detail

inline SideOnPlane sideOnPlane(const BezierPatch& P, int k, const V3& n, const Q& d) {
  using namespace edgeon_detail;
  SideOnPlane R; int da, db; const std::vector<std::vector<Q>> g = planeForm(P, k, n, d, da, db);
  if (db < 1) return R;
  for (int i = 0; i <= da; ++i) if (g[(size_t)i][0].sign() != 0) return R;
  for (const H4& h : P.h) if (h[3].sign() <= 0) return R;  // (the sign of g is the side of the plane only for positive weights)
  R.on = true;
  // h_ij = g_i,j+1 * db / (j + 1)
  std::vector<std::vector<Q>> h((size_t)da + 1, std::vector<Q>((size_t)db));
  for (int i = 0; i <= da; ++i) for (int j = 0; j < db; ++j) h[(size_t)i][(size_t)j] = g[(size_t)i][(size_t)j + 1] * Q((long long)db) / Q((long long)(j + 1));
  std::vector<Q> first; for (int i = 0; i <= da; ++i) first.push_back(h[(size_t)i][0]);
  const int sg = oneSign(first); if (sg == 0) return R;
  // the widest strip of 1, 1/2, 1/4, ... in which h keeps that sign: h over [0, delta] in the parameter across (de Casteljau in j, exact)
  Q delta(1);
  for (int tries = 0; tries < 40; ++tries, delta = delta * Q(BigInt(1), BigInt(2))) {
    bool ok = true;
    for (int i = 0; i <= da && ok; ++i) {
      std::vector<Q> row = h[(size_t)i], left;  // the coefficients of the left part [0, delta] of the row
      for (int lvl = db - 1; lvl >= 0; --lvl) { left.push_back(row[0]); for (int j = 0; j < lvl; ++j) row[(size_t)j] = row[(size_t)j] * (Q(1) - delta) + row[(size_t)j + 1] * delta; }
      for (const Q& x : left) if (x.sign() != sg) ok = false;
    }
    if (ok) { R.crossing = sg; R.strip = delta; return R; }
  }
  return R;
}

}  // namespace geonel::exact
