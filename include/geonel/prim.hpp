// fast/fb_prim.hpp — more simple solids of the fast B-rep, each in one call (Rhino: Tube, Pyramid, TruncatedPyramid, Ellipsoid, Paraboloid).
//
//   makeTube(f, r, inner, h)              round z of the frame f, from its origin up
//   makePyramid(f, n, r, top, h)          n sides, the corners r from the axis below and `top` above (0: a point); the first one along x of f
//   makeEllipsoid(f, a, b, c)             half axes a, b, c along x, y, z of f, its middle the origin. One free form with a seam, as a STEP file has it; all the same: a ball
//   makeParaboloid(f, focus, h, solid)    its tip the origin, its focus that far up z, h high; solid: with a lid, else a sheet
#pragma once
#include "fb_revolve.hpp"

namespace fb {

inline Solid makeTube(const Frame& f, double r, double inner, double h) {
  if (!(inner > 0) || !(r > inner) || !(h > 0) || !std::isfinite(r + h)) throw FastError("input", "a tube needs a radius, a smaller one inside and a height");
  return fastRevolve(linePath({f.at(inner, 0, 0), f.at(r, 0, 0), f.at(r, 0, h), f.at(inner, 0, h)}, true), f.o, f.z); }

inline Solid makePyramid(const Frame& f, int n, double r, double top, double h) {
  if (n < 3 || n > 100000 || !(r > 0) || !(top >= 0) || !(h > 0) || !std::isfinite(r + top + h)) throw FastError("input", "a pyramid needs three sides, a radius and a height");
  Solid S; auto at = [&](int i, double q, double z) { const double a = TWO_PI * i / n; return f.at(q * std::cos(a), q * std::sin(a), z); }; const bool tip = top == 0; for (int i = 0; i < n; ++i) S.v.push_back({at(i, r, 0), 0}); if (tip) S.v.push_back({f.at(0, 0, h), 0}); else for (int i = 0; i < n; ++i) S.v.push_back({at(i, top, h), 0});
  auto up = [&](int i) { return tip ? n : n + i % n; }; auto edge = [&](int a, int b) { S.e.push_back(lineEdge(a, b, S.v[(size_t)a].p, S.v[(size_t)b].p)); }; for (int i = 0; i < n; ++i) edge(i, (i + 1) % n); for (int i = 0; i < n; ++i) edge(i, up(i)); if (!tip) for (int i = 0; i < n; ++i) edge(up(i), up(i + 1));
  { Face b; b.s.f = f; b.flip = true; Ring q; for (int i = n - 1; i >= 0; --i) q.h.push_back({i, true}); b.rings = {q}; S.f.push_back(b); } if (!tip) { Face t; t.s.f = f; t.s.f.o = f.at(0, 0, h); Ring q; for (int i = 0; i < n; ++i) q.h.push_back({2 * n + i, false}); t.rings = {q}; S.f.push_back(t); }
  for (int i = 0; i < n; ++i) { const int j = (i + 1) % n; const P3 a = S.v[(size_t)i].p, b = S.v[(size_t)j].p, c = S.v[(size_t)up(i)].p; Face w; w.s = planeSurf(a, cross(b - a, c - a), b - a); Ring q; q.h = {{i, false}, {n + j, false}}; if (!tip) q.h.push_back({2 * n + i, true}); q.h.push_back({n + i, true}); w.rings = {q}; S.f.push_back(w); }
  return setTol(S); }

inline Solid makeEllipsoid(const Frame& f, double a, double b, double c) {
  if (!(a > 0) || !(b > 0) || !(c > 0) || !std::isfinite(a + b + c)) throw FastError("input", "an ellipsoid needs three radii"); if (a == b && b == c) return makeSphere(f, a);
  Solid S; Face F; Surf& t = F.s; t.kind = Surf::BSpline; t.closedU = true; t.ku.deg = t.kv.deg = 2; t.ku.t = {0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4}; t.kv.t = {0, 0, 0, 1, 1, 2, 2, 2}; const double q = std::sqrt(0.5); static const int X[9] = {1, 1, 0, -1, -1, -1, 0, 1, 1}, Y[9] = {0, 1, 1, 1, 0, -1, -1, -1, 0}, C[5] = {0, 1, 1, 1, 0}, Z[5] = {-1, -1, 0, 1, 1};
  for (int i = 0; i < 9; ++i) for (int j = 0; j < 5; ++j) { t.cp.push_back(f.at(a * C[j] * X[i], b * C[j] * Y[i], c * Z[j])); t.w.push_back((i % 2 ? q : 1) * (j % 2 ? q : 1)); }
  S.v = {{f.at(0, 0, -c), 0}, {f.at(0, 0, c), 0}}; Edge e; e.c.kind = Curve::Ellipse; e.c.f.o = f.o; e.c.f.x = f.x; e.c.f.y = f.z; e.c.f.z = cross(f.x, f.z); e.c.r = a; e.c.r2 = c; if (a == c) e.c.kind = Curve::Circle; e.t0 = -PI / 2; e.t1 = PI / 2; e.v0 = 0; e.v1 = 1; S.e = {e}; F.rings = {Ring{{{0, false}, {0, true}}, -1}}; S.f = {F}; S.tol = 1e-7 * 2 * norm(P3{a, b, c}); return S; }

inline Solid makeParaboloid(const Frame& f, double focus, double h, bool solid = true) {
  if (!(focus > 0) || !(h > 0) || !std::isfinite(focus + h)) throw FastError("input", "a paraboloid needs the distance of its focus and a height"); const double r = 2 * std::sqrt(focus * h);
  Path p = splinePath({f.o, f.at(0.5 * r, 0, 0), f.at(r, 0, h)}, 2); if (solid) p.push_back(linePath({f.at(r, 0, h), f.at(0, 0, h)})[0]); return fastRevolve(p, f.o, f.z); }

}  // namespace fb
