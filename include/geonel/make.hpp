// geonel/make.hpp — simple solids of the fast B-rep (tests, tools): box, cylinder, cone, ball, ring, prism over an outline
// of lines and arcs, prism over a free-form outline; moving a solid. `seam`: with the seam edges a STEP file would have.
#pragma once
#include "core.hpp"

namespace geonel {

inline Frame frameZ(const P3& o, const P3& z, const P3& xh = {1, 0, 0}) { Frame f; f.o = o; f.z = unit(z); P3 x = xh - f.z * dot(xh, f.z); if (norm(x) < 1e-6) { x = P3{0, 1, 0} - f.z * f.z.y; } f.x = unit(x); f.y = cross(f.z, f.x); return f; }
inline Curve lineCurve(const P3& a, const P3& b) { Curve c; c.kind = Curve::Line; c.f.o = a; c.f.x = unit(b - a); return c; }
inline Edge lineEdge(int v0, int v1, const P3& a, const P3& b) { Edge e; e.v0 = v0; e.v1 = v1; e.c = lineCurve(a, b); e.t0 = 0; e.t1 = dist(a, b); return e; }
inline Curve circleCurve(const Frame& f, double r) { Curve c; c.kind = Curve::Circle; c.f = f; c.r = c.r2 = r; return c; }
inline Surf planeSurf(const P3& o, const P3& n, const P3& xh = {1, 0, 0}) { Surf s; s.kind = Surf::Plane; s.f = frameZ(o, n, xh); return s; }
inline Box boxOf(const Solid& S) { Box b; for (const Vertex& v : S.v) b.add(v.p); for (const Edge& e : S.e) for (int i = 0; i <= 8; ++i) b.add(e.c.eval(e.t0 + (e.t1 - e.t0) * i / 8)); for (const Face& f : S.f) if (f.s.kind == Surf::Sphere || f.s.kind == Surf::Torus) { const double r = f.s.r + (f.s.kind == Surf::Torus ? f.s.r2 : 0); b.add(f.s.f.o - P3{r, r, r}); b.add(f.s.f.o + P3{r, r, r}); } else if (f.s.kind == Surf::BSpline) { bool edged = false; for (const Ring& g : f.rings) edged = edged || !g.h.empty(); if (!edged) for (const P3& p : f.s.cp) b.add(p); } return b; }  // (a closed free form without an edge: nothing else tells of it)
inline Solid& setTol(Solid& S) { S.tol = 1e-7 * boxOf(S).size(); return S; }

// the outline: corners in the plane (x, y), CCW; bulge[i] = tan(angle / 4) of the arc from corner i to i + 1 (0: straight, > 0: bulges out)
inline Solid makePrism(const Frame& f, const std::vector<std::array<double, 2>>& c, const std::vector<double>& bulge, double z0, double z1) {
  Solid S; const int n = (int)c.size(); for (int k = 0; k < 2; ++k) for (const auto& p : c) S.v.push_back({f.at(p[0], p[1], k ? z1 : z0), 0});
  auto arcOf = [&](int i, double z, bool& line, double& a0, double& a1, Frame& g, double& r, bool& cw) { const auto &p = c[(size_t)i], &q = c[(size_t)((i + 1) % n)]; const double b = bulge.empty() ? 0 : bulge[(size_t)i]; line = b == 0; if (line) return;
    const double dx = q[0] - p[0], dy = q[1] - p[1], L = std::hypot(dx, dy), h = (1 - b * b) / (4 * b); const double cx = 0.5 * (p[0] + q[0]) - h * dy, cy = 0.5 * (p[1] + q[1]) + h * dx; r = L * (1 + b * b) / (4 * std::fabs(b)); cw = b < 0; g = f; g.o = f.at(cx, cy, z);
    a0 = std::atan2(p[1] - cy, p[0] - cx); a1 = std::atan2(q[1] - cy, q[0] - cx); if (cw) std::swap(a0, a1); while (a1 <= a0) a1 += TWO_PI; };
  // edges: 0..n-1 bottom, n..2n-1 top, 2n..3n-1 upright; run[i]: does the edge run from corner i to i + 1
  std::vector<char> run((size_t)n, 1);
  for (int k = 0; k < 2; ++k) for (int i = 0; i < n; ++i) { bool line, cw; double a0, a1, r; Frame g; arcOf(i, k ? z1 : z0, line, a0, a1, g, r, cw); const int j = (i + 1) % n; if (line) S.e.push_back(lineEdge(k * n + i, k * n + j, S.v[(size_t)(k * n + i)].p, S.v[(size_t)(k * n + j)].p));
      else { Edge e; e.c = circleCurve(g, r); e.t0 = a0; e.t1 = a1; e.v0 = k * n + (cw ? j : i); e.v1 = k * n + (cw ? i : j); if (cw) run[(size_t)i] = 0; S.e.push_back(e); } }
  for (int i = 0; i < n; ++i) S.e.push_back(lineEdge(i, n + i, S.v[(size_t)i].p, S.v[(size_t)(n + i)].p));
  { Face b; b.s.f = f; b.s.f.o = f.at(0, 0, z0); b.flip = true; Ring r; for (int i = n - 1; i >= 0; --i) r.h.push_back({i, run[(size_t)i] != 0}); b.rings = {r}; S.f.push_back(b); }
  { Face t; t.s.f = f; t.s.f.o = f.at(0, 0, z1); Ring r; for (int i = 0; i < n; ++i) r.h.push_back({n + i, run[(size_t)i] == 0}); t.rings = {r}; S.f.push_back(t); }
  for (int i = 0; i < n; ++i) { bool line, cw = false; double a0, a1, r = 0; Frame g; arcOf(i, z0, line, a0, a1, g, r, cw); const int j = (i + 1) % n; Face F;
    if (line) { const P3 d = S.v[(size_t)j].p - S.v[(size_t)i].p; F.s = planeSurf(S.v[(size_t)i].p, cross(d, f.z), d); } else { F.s.kind = Surf::Cylinder; F.s.f = g; F.s.r = r; F.flip = cw; }
    Ring q; q.h = {{i, run[(size_t)i] == 0}, {2 * n + j, false}, {n + i, run[(size_t)i] != 0}, {2 * n + i, true}}; F.rings = {q}; S.f.push_back(F); }
  return setTol(S); }
inline Solid makeBox(const Frame& f, double a, double b, double c) { return makePrism(f, {{0, 0}, {a, 0}, {a, b}, {0, b}}, {}, 0, c); }
inline Solid makeBox(const P3& lo, const P3& hi) { Frame f; f.o = lo; return makeBox(f, hi.x - lo.x, hi.y - lo.y, hi.z - lo.z); }

// a cylinder or a cone frustum (r1 = 0: a full cone) from z = 0 to h
inline Solid makeCone(const Frame& f, double r0, double r1, double h, bool seam = false) {
  Solid S; const bool apex = r1 == 0; S.v.push_back({f.at(r0, 0, 0), 0}); S.v.push_back({f.at(r1, 0, h), 0});
  { Edge e; e.c = circleCurve(f, r0); e.t1 = TWO_PI; e.v0 = e.v1 = 0; S.e.push_back(e); }
  if (!apex) { Edge e; Frame g = f; g.o = f.at(0, 0, h); e.c = circleCurve(g, r1); e.t1 = TWO_PI; e.v0 = e.v1 = 1; S.e.push_back(e); }
  const int se = (int)S.e.size(); if (seam) S.e.push_back(lineEdge(0, 1, S.v[0].p, S.v[1].p));
  { Face b; b.s.f = f; b.flip = true; b.rings = {Ring{{{0, true}}, -1}}; S.f.push_back(b); }
  if (!apex) { Face t; t.s.f = f; t.s.f.o = f.at(0, 0, h); t.rings = {Ring{{{1, false}}, -1}}; S.f.push_back(t); }
  Face w; w.s.f = f; w.s.r = r0; if (r0 == r1) w.s.kind = Surf::Cylinder; else { w.s.kind = Surf::Cone; w.s.r2 = std::atan2(r1 - r0, h); }
  if (seam) { Ring r; r.h = {{0, false}, {se, false}}; if (!apex) r.h.push_back({1, true}); r.h.push_back({se, true}); w.rings = {r}; }
  else { w.rings = {Ring{{{0, false}}, -1}}; if (apex) { Ring p; p.pole = 1; w.rings.push_back(p); } else w.rings.push_back(Ring{{{1, true}}, -1}); }
  S.f.push_back(w); return setTol(S); }
inline Solid makeCylinder(const Frame& f, double r, double h, bool seam = false) { return makeCone(f, r, r, h, seam); }
inline Solid makeSphere(const Frame& f, double r, bool seam = false) {
  Solid S; Face F; F.s.kind = Surf::Sphere; F.s.f = f; F.s.r = r;
  if (seam) { S.v = {{f.at(0, 0, -r), 0}, {f.at(0, 0, r), 0}}; Edge e; Frame g; g.o = f.o; g.x = f.x; g.y = f.z; g.z = cross(g.x, g.y); e.c = circleCurve(g, r); e.t0 = -PI / 2; e.t1 = PI / 2; e.v0 = 0; e.v1 = 1; S.e.push_back(e); F.rings = {Ring{{{0, false}, {0, true}}, -1}}; }
  S.f.push_back(F); return setTol(S); }
inline Solid makeTorus(const Frame& f, double R, double r, bool seam = false) {
  Solid S; Face F; F.s.kind = Surf::Torus; F.s.f = f; F.s.r = R; F.s.r2 = r;
  if (seam) { S.v = {{f.at(R + r, 0, 0), 0}}; Edge a; a.c = circleCurve(f, R + r); a.t1 = TWO_PI; a.v0 = a.v1 = 0; Edge b; Frame g; g.o = f.at(R, 0, 0); g.x = f.x; g.y = f.z; g.z = cross(g.x, g.y); b.c = circleCurve(g, r); b.t1 = TWO_PI; b.v0 = b.v1 = 0; S.e = {a, b}; F.rings = {Ring{{{0, false}, {1, false}, {0, true}, {1, true}}, -1}}; }
  S.f.push_back(F); return setTol(S); }

// the block 0..a x 0..b with a free-form top z = h(x, y) (degree 3 x 3, one patch of 4 x 4 heights), bottom z = 0
inline Solid makeBumpy(const Frame& f, double a, double b, const std::array<double, 16>& h) {
  Solid S = makeBox(f, a, b, 1); Surf t; t.kind = Surf::BSpline; t.ku.deg = t.kv.deg = 3; t.ku.t = {0, 0, 0, 0, 1, 1, 1, 1}; t.kv.t = t.ku.t; for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) t.cp.push_back(f.at(a * i / 3, b * j / 3, h[(size_t)(4 * i + j)]));
  const int id[4] = {0, 12, 15, 3}; for (int k = 0; k < 4; ++k) S.v[(size_t)(4 + k)].p = t.cp[(size_t)id[k]];
  for (int k = 0; k < 4; ++k) { Edge& e = S.e[(size_t)(4 + k)]; e.c = Curve(); e.c.kind = Curve::BSpline; e.c.k = t.ku; const int p = id[k], q = id[(k + 1) % 4]; for (int i = 0; i < 4; ++i) e.c.cp.push_back(t.cp[(size_t)(p + (q - p) / 3 * i)]); e.t0 = 0; e.t1 = 1; S.e[(size_t)(8 + k)] = lineEdge(k, 4 + k, S.v[(size_t)k].p, S.v[(size_t)(4 + k)].p); }
  S.f[1].s = t; return setTol(S); }

// a rigid move and an even scale: x -> o + (x (m.x) + y (m.y) + z (m.z)) k
inline Solid moved(const Solid& S, const Frame& m, double k = 1) {
  auto P = [&](const P3& p) { return m.at(p.x * k, p.y * k, p.z * k); }; auto D = [&](const P3& p) { return m.x * p.x + m.y * p.y + m.z * p.z; }; auto F = [&](Frame& f) { f.o = P(f.o); f.x = D(f.x); f.y = D(f.y); f.z = D(f.z); };
  auto U = [&](Surf& s) { F(s.f); s.r *= k; if (s.kind == Surf::Torus) s.r2 *= k; for (P3& p : s.cp) p = P(p); };
  Solid R = S; R.tol *= k; for (Vertex& v : R.v) { v.p = P(v.p); v.tol *= k; }
  for (Edge& e : R.e) { F(e.c.f); e.c.r *= k; e.c.r2 *= k; if (e.c.kind == Curve::Line) { e.t0 *= k; e.t1 *= k; } for (P3& p : e.c.cp) p = P(p); for (P3& p : e.c.pts) p = P(p); U(e.c.sa); U(e.c.sb); e.tol *= k; }
  for (Face& f : R.f) U(f.s);
  for (Contact& c : R.contacts) { c.p = P(c.p); c.tol *= k; F(c.c.f); c.c.r *= k; c.c.r2 *= k; if (c.c.kind == Curve::Line) { c.t0 *= k; c.t1 *= k; } for (P3& p : c.c.cp) p = P(p); } return R; }

}  // namespace geonel
